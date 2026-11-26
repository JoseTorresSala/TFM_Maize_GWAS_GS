# ==============================================================================
# Script: 02_genotype_filtering_imputation.R
# TFM: Integración de GWAS en Predicción Genómica (Maíz)
# Autor: José Torres Sala
# Objetivo: Extracción de 2.500 muestras, filtrado de calidad e imputación con Beagle
# ==============================================================================

library(tidyverse)
library(readxl)

# 1. Configuración de carpetas y dependencias binarias
dir.create("tools", showWarnings = FALSE)
dir.create("data/processed/genotypes", recursive = TRUE, showWarnings = FALSE)

# 1.1. Descargar Beagle 5.4 si no existe localmente
beagle_jar <- "tools/beagle.jar"
if (!file.exists(beagle_jar)) {
  message("Descargando Beagle 5.4...")
  download.file(
    "https://faculty.washington.edu/browning/beagle/beagle.22Jul22.46e.jar",
    destfile = beagle_jar,
    mode = "wb"
  )
}

# 1.2. Descargar PLINK 1.9 si no existe localmente
plink_exe <- "tools/plink.exe"
if (!file.exists(plink_exe)) {
  message("Descargando PLINK 1.9 para Windows...")
  plink_zip <- "tools/plink_win64.zip"
  download.file(
    "https://s3.amazonaws.com/plink1-assets/plink_win64_20231211.zip",
    destfile = plink_zip,
    mode = "wb"
  )
  unzip(plink_zip, files = "plink.exe", exdir = "tools")
  unlink(plink_zip)
}

# 2. Mapeo de IDs exactos y lista de muestras para PLINK -----------------------
# El VCF usa 'DNASample:LibraryPrepID', omitiendo flowcell/lane de 'FullName'
meta_gbs <- read_excel("data/raw/AllZeaGBSv2.7_publicSamples_metadata20140411.xlsx") %>%
  select(FullName, DNASample) %>%
  filter(!is.na(FullName), !is.na(DNASample)) %>%
  mutate(VCF_ID = paste0(DNASample, ":", str_extract(FullName, "[^:]+$")))

pheno_clean <- read_csv("data/processed/phenotypes_clean_2500.csv", show_col_types = FALSE)

vcf_id_mapped <- pheno_clean %>%
  select(Z_Num, FullName, Family_Num, Family_Inbred_Name) %>%
  left_join(meta_gbs %>% select(FullName, VCF_ID), by = "FullName")

write_csv(vcf_id_mapped, "data/processed/id_mapping_nam_2500.csv")

# Exportar archivo --keep para PLINK (FID \t IID)
plink_keep_file <- "data/processed/plink_keep_samples.txt"
write.table(
  data.frame(FID = vcf_id_mapped$VCF_ID, IID = vcf_id_mapped$VCF_ID),
  file = plink_keep_file,
  row.names = FALSE,
  col.names = FALSE,
  quote = FALSE,
  sep = "\t"
)

# 3. Filtrado y extracción con PLINK -------------------------------------------
vcf_in <- "data/raw/ZeaGBSv27_publicSamples_raw_AGPv4-181023.vcf.gz"
vcf_filtered_prefix <- "data/processed/genotypes/nam_2500_filtered"

plink_cmd <- paste(
  plink_exe,
  "--vcf", vcf_in,
  "--double-id",
  "--allow-extra-chr",
  "--keep", plink_keep_file,
  "--biallelic-only strict",
  "--geno 0.60",
  "--maf 0.05",
  "--recode vcf-iid bgz",
  "--out", vcf_filtered_prefix,
  "--memory 6000"
)

message("Ejecutando extracción y filtrado en PLINK...")
if (system(plink_cmd) != 0) stop("Fallo en la ejecución de PLINK.")

# 4. Imputación genotípica con Beagle 5.4 ---------------------------------------
vcf_to_impute      <- paste0(vcf_filtered_prefix, ".vcf.gz")
vcf_imputed_prefix <- "data/processed/genotypes/nam_2500_imputed"

beagle_cmd <- paste(
  "java -Xmx8g -jar", beagle_jar,
  paste0("gt=", vcf_to_impute),
  paste0("out=", vcf_imputed_prefix),
  "impute=true",
  "nthreads=4",
  "seed=2026"
)

message("Ejecutando imputación con Beagle 5.4...")
start_time <- Sys.time()
if (system(beagle_cmd) != 0) stop("Fallo en la ejecución de Beagle.")
message("Imputación finalizada en: ", round(difftime(Sys.time(), start_time, units = "mins"), 2), " minutos.")

# 5. Control de calidad post-imputación ----------------------------------------
vcf_test_con <- gzfile(paste0(vcf_imputed_prefix, ".vcf.gz"), "rt")
first_lines <- character()
repeat {
  l <- readLines(vcf_test_con, n = 1)
  if (length(l) == 0) break
  if (!startsWith(l, "#")) {
    first_lines <- c(first_lines, l)
    if (length(first_lines) == 5) break
  }
}
close(vcf_test_con)

has_missing <- any(grepl("\\./\\.", first_lines))
cat("Presencia de datos perdidos ('./.') en variantes de prueba:", has_missing, "\n")
cat("Pipeline de genotipado completado con éxito.\n")