# ==============================================================================
# Script: 01_data_curation.R
# TFM: Integración de GWAS en Predicción Genómica (Maíz)
# Autor: José Torres Sala
# Objetivo: Inspección de archivos crudos y preparación de la muestra NAM (2.600)
# ==============================================================================

# 1. Cargar librerías necesarias
  library(tidyverse)
  library(readxl)
# ------------------------------------------------------------------------------
# 2. Carga y depuración de fenotipos (Grasa y Altura)
# ------------------------------------------------------------------------------

# 2.1. Cargar fenotipos de grasa (Cook et al., 2012)
pheno_oil <- read_excel(
  "data/raw/Cook_etal_2012_KernelComposition_BLUPs.xlsx", 
  sheet = 1
) %>%
  rename(Z_Num = Geno_Code) %>%
  filter(!is.na(Oil))

# 2.2. Cargar fenotipos de altura (Peiffer et al., 2014)
pheno_height <- read_excel(
  "data/raw/Peiffer2014Genetics_blupPhenos20150325.xlsx", 
  sheet = 1,
  na = c("", "NA", ".")
) %>%
  mutate(across(c(PH, EH, DTA, DTS), as.numeric)) %>%
  filter(!is.na(PH))

# 2.3. Intersección fenotípica (solo familias B73x de NAM)
pheno_both <- pheno_oil %>%
  inner_join(
    pheno_height %>% select(Z_Num, Family_Num, Family_Inbred_Name, PH, EH, DTA, DTS),
    by = "Z_Num"
  ) %>%
  filter(str_starts(Family_Inbred_Name, "B73x"))

cat("Líneas NAM con datos de Grasa y Altura:", nrow(pheno_both), "\n")

# ------------------------------------------------------------------------------
# 3. Carga de metadatos de genotipos (GBS v2.7) e intersección
# ------------------------------------------------------------------------------

meta_gbs <- read_excel(
  "data/raw/AllZeaGBSv2.7_publicSamples_metadata20140411.xlsx"
) %>%
  select(FullName, DNASample) %>%
  filter(!is.na(FullName), !is.na(DNASample)) %>%
  distinct(DNASample, .keep_all = TRUE) # Eliminar réplicas técnicas

# Intersección Fenotipo ∩ Genotipo
complete_pool <- pheno_both %>%
  inner_join(meta_gbs, by = c("Z_Num" = "DNASample"))

cat("Líneas con fenotipos completos Y genotipo disponible:", nrow(complete_pool), "\n")
cat("Número de familias representadas:", n_distinct(complete_pool$Family_Inbred_Name), "\n\n")

# Comprobar cuántas líneas disponibles tiene la familia con menor cobertura
min_lines <- complete_pool %>%
  count(Family_Inbred_Name) %>%
  pull(n) %>%
  min()

cat("Mínimo de líneas disponibles en una sola familia:", min_lines, "\n")

complete_pool %>%
  count(Family_Num, Family_Inbred_Name, sort = TRUE) %>%
  print(n = 30)
# ------------------------------------------------------------------------------
# 4. Exclusión de la familia residual y muestreo estratificado (2.500 líneas)
# ------------------------------------------------------------------------------

# 4.1. Filtrar las 25 familias con representación completa (excluyendo B73xMo17)
pool_25_families <- complete_pool %>%
  filter(Family_Inbred_Name != "B73xMo17")

cat("Líneas disponibles en las 25 familias seleccionadas:", nrow(pool_25_families), "\n")
cat("Número de familias a muestrear:", n_distinct(pool_25_families$Family_Inbred_Name), "\n")

# 4.2. Muestreo estratificado: exactamente 100 líneas por cada una de las 25 familias
set.seed(2026) # Semilla fija para máxima reproducibilidad

pheno_nam_2500 <- pool_25_families %>%
  group_by(Family_Inbred_Name) %>%
  slice_sample(n = 100) %>%
  ungroup()

cat("\nDimensiones finales del dataset (filas x columnas):", dim(pheno_nam_2500), "\n")
cat("Comprobación de balance (debe haber exactamente 100 en cada una):\n")
print(table(pheno_nam_2500$Family_Inbred_Name))

# ------------------------------------------------------------------------------
# 5. Exportación de artefactos limpios a data/processed/
# ------------------------------------------------------------------------------
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

# 5.1. Matriz fenotípica definitiva para modelos estadísticos (GWAS y GS)
write_csv(pheno_nam_2500, "data/processed/phenotypes_clean_2500.csv")

# 5.2. Lista de 'FullName' exactos para filtrar el VCF
writeLines(pheno_nam_2500$FullName, "data/processed/nam_2500_vcf_fullnames.txt")

# 5.3. Tabla de correspondencia de identificadores
write_csv(
  pheno_nam_2500 %>% select(Z_Num, FullName, Family_Num, Family_Inbred_Name),
  "data/processed/id_mapping_nam_2500.csv"
)

cat("\n¡Fase de curación completada con éxito!\n")
cat("Archivos listos en data/processed/:\n")
cat("  - phenotypes_clean_2500.csv\n")
cat("  - nam_2500_vcf_fullnames.txt\n")
cat("  - id_mapping_nam_2500.csv\n")
