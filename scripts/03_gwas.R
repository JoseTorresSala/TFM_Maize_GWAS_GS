# ==============================================================================
# Script: 03_gwas.R
# TFM: Integración de GWAS en Predicción Genómica (Maíz)
# Autor: José Torres Sala
# Objetivo: Formateo rMVP, Kinship/PCA y GWAS (MLM y FarmCPU) para Oil y PH
# ==============================================================================

# 0. Carga de librerías --------------------------------------------------------
library(tidyverse)
library(rMVP)
library(bigmemory)

# 1. Configuración de rutas y directorios --------------------------------------
dir.create("results/gwas", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed/mvp", recursive = TRUE, showWarnings = FALSE)

vcf_file         <- "data/processed/genotypes/nam_2500_imputed.vcf.gz"
plink_bed_prefix <- "data/processed/genotypes/nam_2500_imputed_plink"
pheno_file       <- "data/processed/phenotypes_clean_2500.csv"
map_file         <- "data/processed/id_mapping_nam_2500.csv"
mvp_prefix       <- "data/processed/mvp/nam_2500_mvp"

# 2. Conversión del VCF imputado a formato binario rMVP ------------------------
# 2.1. VCF comprimido -> PLINK binario (.bed/.bim/.fam)
if (!file.exists(paste0(plink_bed_prefix, ".bed"))) {
  cat("Convirtiendo VCF imputado a formato binario PLINK...\n")
  cmd_vcf2bed <- paste(
    "tools/plink.exe",
    "--vcf", vcf_file,
    "--double-id",
    "--allow-extra-chr",
    "--make-bed",
    "--out", plink_bed_prefix,
    "--memory 6000"
  )
  system(cmd_vcf2bed)
}

# 2.2. PLINK binario -> Matrices binarias rMVP (.bin/.desc/.map/.ind)
if (!file.exists(paste0(mvp_prefix, ".geno.desc"))) {
  cat("Generando matrices rMVP desde binarios de PLINK...\n")
  MVP.Data(
    fileBed   = plink_bed_prefix,
    out       = mvp_prefix,
    type.geno = "char",
    threads   = 4
  )
  cat("Conversión a rMVP completada con éxito.\n")
} else {
  cat("Archivos binarios rMVP ya detectados en disco.\n")
}

# 3. Sincronización de fenotipos con orden genotípico --------------------------
pheno_raw  <- read_csv(pheno_file, show_col_types = FALSE)
id_mapping <- read_csv(map_file, show_col_types = FALSE)
geno_ids   <- read.table(paste0(mvp_prefix, ".geno.ind"), stringsAsFactors = FALSE)[, 1]

pheno_sync <- data.frame(VCF_ID = geno_ids) %>%
  left_join(id_mapping %>% select(Z_Num, VCF_ID), by = "VCF_ID") %>%
  left_join(pheno_raw %>% select(Z_Num, Oil, PH), by = "Z_Num") %>%
  select(Taxa = VCF_ID, Oil, PH)

write.table(
  pheno_sync,
  file      = "data/processed/mvp/phenotypes_mvp.txt",
  row.names = FALSE,
  sep       = "\t",
  quote     = FALSE
)
cat("Fenotipos alineados y guardados con", nrow(pheno_sync), "muestras.\n")

# 4. Carga de matrices y cálculo de Kinship (K) y PCA --------------------------
genotype <- attach.big.matrix(paste0(mvp_prefix, ".geno.desc"))
map      <- read.table(paste0(mvp_prefix, ".geno.map"), header = TRUE, stringsAsFactors = FALSE)
pheno    <- read.table("data/processed/mvp/phenotypes_mvp.txt", header = TRUE, stringsAsFactors = FALSE)

cat("Calculando matriz de parentesco genómico (VanRaden)...\n")
K <- MVP.K.VanRaden(M = genotype, cpu = 4, verbose = TRUE)

cat("Calculando componentes principales (PCA)...\n")
pca <- MVP.PCA(M = genotype, pcs.keep = 5)

# 5. Visualización de la estructura poblacional (PCA) --------------------------
pca_df <- as.data.frame(pca)
colnames(pca_df) <- paste0("PC", 1:ncol(pca_df))
pca_df$Family_Name <- pheno_raw$Family_Inbred_Name[match(pheno_sync$Taxa, id_mapping$VCF_ID)]

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Family_Name)) +
  geom_point(alpha = 0.7, size = 1.8) +
  theme_minimal() +
  labs(
    title = "Estructura Poblacional NAM (2.500 líneas)",
    x     = "PC1",
    y     = "PC2"
  ) +
  theme(legend.position = "none")

ggsave("results/gwas/pca_nam_2500.png", plot = p_pca, width = 7, height = 5, dpi = 300)

# 6. Ejecución de GWAS (MLM y FarmCPU) para Oil y PH ---------------------------
bonferroni_thresh <- 0.05 / nrow(map)

for (trait in c("Oil", "PH")) {
  cat("\n====================================================\n")
  cat("Iniciando GWAS (MLM y FarmCPU) para el rasgo:", trait, "\n")
  cat("====================================================\n")
  
  MVP(
    phe         = pheno[, c("Taxa", trait)],
    geno        = genotype,
    map         = map,
    K           = K,
    CV.MLM      = pca,
    CV.FarmCPU  = pca,
    method      = c("MLM", "FarmCPU"),
    maxLoop     = 10,
    p.threshold = bonferroni_thresh,
    threshold   = bonferroni_thresh,
    file.output = c("pmap", "plot"),
    outpath     = "results/gwas",
    ncpus       = 4,
    verbose     = TRUE
  )
}

cat("\n¡GWAS finalizado! Resultados exportados en results/gwas/\n")

# 7. Diagnóstico estadístico y extracción de SNPs significativos ---------------
calc_lambda <- function(p_values) {
  p_values <- p_values[!is.na(p_values) & p_values > 0 & p_values <= 1]
  chisq <- qchisq(1 - p_values, df = 1)
  median(chisq) / qchisq(0.5, df = 1)
}

# Cargar tablas de resultados
res_oil_mlm  <- read_csv("results/gwas/Oil.MLM.csv", show_col_types = FALSE)
res_oil_farm <- read_csv("results/gwas/Oil.FarmCPU.csv", show_col_types = FALSE)
res_ph_mlm   <- read_csv("results/gwas/PH.MLM.csv", show_col_types = FALSE)
res_ph_farm  <- read_csv("results/gwas/PH.FarmCPU.csv", show_col_types = FALSE)

# 7.1. Factor de inflación genómica (Lambda)
cat("\n=== FACTOR DE INFLACIÓN GENÓMICA (Lambda) ===\n")

