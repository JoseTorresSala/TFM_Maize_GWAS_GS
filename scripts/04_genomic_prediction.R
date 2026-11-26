# ==============================================================================
# Script: 04_genomic_prediction.R
# TFM: Integración de GWAS en Predicción Genómica (Maíz NAM - 2.500 líneas)
# Autor: José Torres Sala
# Modelos: GBLUP (rrBLUP), BayesB (BGLR) y GWAS-assisted GBLUP
# Esquema: 5-fold CV repetida 3 veces (15 evaluaciones), estratificada por familia
# ==============================================================================

# ==============================================================================
# Script: 04_genomic_prediction.R
# TFM: Integración de GWAS en Predicción Genómica (Maíz NAM - 2.500 líneas)
# Modelos: GBLUP (rrBLUP), BayesB (BGLR) y GWAS-assisted GBLUP
# Esquema: 5-fold CV repetida 3 veces (15 evaluaciones), estratificada por familia
# ==============================================================================
# ==============================================================================
# Script: 04_genomic_prediction.R
# TFM: Integración de GWAS en Predicción Genómica (Maíz NAM - 2.500 líneas)
# Modelos: GBLUP (rrBLUP), BayesB (BGLR) y GWAS-assisted GBLUP
# Esquema: 5-fold CV repetida 3 veces (15 evaluaciones), estratificada por familia
# Métricas: Correlación de Pearson (r) y RMSE
# ==============================================================================

# 0. Carga de librerías --------------------------------------------------------
library(tidyverse)
library(rrBLUP)
library(BGLR)
library(bigmemory)

# 1. Configuración de rutas y directorios --------------------------------------
dir.create("results/genomic_prediction", recursive = TRUE, showWarnings = FALSE)

mvp_prefix <- "data/processed/mvp/nam_2500_mvp"
pheno_file <- "data/processed/mvp/phenotypes_mvp.txt"
map_raw    <- "data/processed/id_mapping_nam_2500.csv"
raw_p_file <- "data/processed/phenotypes_clean_2500.csv"

# 2. Carga y preparación de matrices genéticas y fenotipos ---------------------
cat("Cargando matrices genómicas y fenotípicas...\n")

geno_bm  <- attach.big.matrix(paste0(mvp_prefix, ".geno.desc"))
geno_ids <- read.table(paste0(mvp_prefix, ".geno.ind"), stringsAsFactors = FALSE)[, 1]
map      <- read.table(paste0(mvp_prefix, ".geno.map"), header = TRUE, stringsAsFactors = FALSE)
pheno    <- read.table(pheno_file, header = TRUE, stringsAsFactors = FALSE)

id_map   <- read_csv(map_raw, show_col_types = FALSE)
pheno_df <- read_csv(raw_p_file, show_col_types = FALSE)

family_info <- data.frame(Taxa = geno_ids) %>%
  left_join(id_map %>% select(Z_Num, VCF_ID), by = c("Taxa" = "VCF_ID")) %>%
  left_join(pheno_df %>% select(Z_Num, Family_Inbred_Name), by = "Z_Num") %>%
  mutate(Family = coalesce(Family_Inbred_Name, "Unknown"))

# Matriz genotípica: 2500 individuos x 46414 marcadores
cat("Cargando matriz genotípica en memoria (2500 x 46414)...\n")
M <- geno_bm[, ]
rownames(M) <- geno_ids
colnames(M) <- map$SNP

cat("Dimensiones de M:", nrow(M), "individuos x", ncol(M), "SNPs.\n")

# Imputación rápida y cálculo de parentesco G (VanRaden, 2008)
M <- A.mat(M, impute.method = "mean", return.imputed = TRUE)$imputed
rownames(M) <- geno_ids
colnames(M) <- map$SNP

cat("Calculando matriz G (VanRaden)...\n")
G <- A.mat(M)
rownames(G) <- geno_ids
colnames(G) <- geno_ids

# 3. Diseño de la Validación Cruzada y Funciones de Apoyo ----------------------
set.seed(2026)
n_reps   <- 3
n_folds  <- 5
traits   <- c("Oil", "PH")
cv_folds <- list()

for (r in 1:n_reps) {
  fold_assign <- family_info %>%
    group_by(Family) %>%
    mutate(Fold = sample(rep_len(1:n_folds, length.out = n()))) %>%
    ungroup() %>%
    pull(Fold)
  
  for (f in 1:n_folds) {
    cv_folds[[paste0("Rep", r, "_Fold", f)]] <- which(fold_assign == f)
  }
}

cat("Estructura de validación generada (", length(cv_folds), "particiones en total).\n")

# GWAS interno ultrarrápido y robusto (Sin Data Leakage)
run_internal_gwas <- function(y_train, M_train, top_n = 5) {
  y_cent  <- y_train - mean(y_train)
  means_m <- colMeans(M_train)
  sds_m   <- apply(M_train, 2, sd)
  
  valid_snps <- which(sds_m > 0 & !is.na(sds_m))
  covs <- colSums(sweep(M_train[, valid_snps, drop = FALSE], 2, means_m[valid_snps], "-") * y_cent)
  cors <- abs(covs / ((nrow(M_train) - 1) * sd(y_train) * sds_m[valid_snps]))
  
  top_snps <- names(sort(cors, decreasing = TRUE)[1:top_n])
  return(top_snps)
}

# 4. Bucle principal de evaluación de modelos -----------------------------------
results_list <- list()

for (tr in traits) {
  cat("\n=======================================================\n")
  cat("INICIANDO EVALUACIÓN PARA EL RASGO:", tr, "\n")
  cat("=======================================================\n")
  
  y_orig <- pheno[[tr]]
  names(y_orig) <- pheno$Taxa
  
  for (part_name in names(cv_folds)) {
    val_idx   <- cv_folds[[part_name]]
    train_idx <- setdiff(seq_len(nrow(M)), val_idx)
    
    # Vectores de validación para todos los modelos
    val_taxa <- pheno$Taxa[val_idx]
    obs_val  <- as.numeric(y_orig[val_idx])
    
    cat("Ejecutando:", part_name, "| Train:", length(train_idx), "| Test:", length(val_idx), "\n")
    
    # Vector fenotípico enmascarado para validación
    y_train <- y_orig
    y_train[val_idx] <- NA
    
    # --------------------------------------------------------------------------
    # MODELO 1: GBLUP de Referencia (rrBLUP)
    # --------------------------------------------------------------------------
    df_gblup <- data.frame(Taxa = pheno$Taxa, y = y_train)
    ans_gblup <- kin.blup(
      data  = df_gblup,
      geno  = "Taxa",
      pheno = "y",
      K     = G
    )
    
    pred_gblup <- as.numeric(ans_gblup$Mu + ans_gblup$g[val_taxa])
    r_gblup    <- cor(pred_gblup, obs_val, use = "complete.obs")
    rmse_gblup <- sqrt(mean((obs_val - pred_gblup)^2, na.rm = TRUE))
    
    # --------------------------------------------------------------------------
    # MODELO 2: GWAS-Assisted GBLUP (Sin Data Leakage)
    # --------------------------------------------------------------------------
    top_snps <- run_internal_gwas(
      y_train = y_orig[train_idx], 
      M_train = M[train_idx, , drop = FALSE], 
      top_n   = 5
    )
    
    M_top <- as.matrix(M[, top_snps, drop = FALSE])
    mode(M_top) <- "numeric"
    
    df_gwas_gblup <- data.frame(Taxa = pheno$Taxa, y = y_train)
    for (snp_name in top_snps) {
      df_gwas_gblup[[snp_name]] <- M_top[, snp_name]
    }
    
    ans_gwas_gblup <- kin.blup(
      data  = df_gwas_gblup,
      geno  = "Taxa",
      pheno = "y",
      K     = G,
      fixed = top_snps
    )
    
    beta_hat        <- as.numeric(ans_gwas_gblup$beta[top_snps, 1])
    mu_hat          <- ans_gwas_gblup$Mu
    X_val           <- M_top[val_idx, top_snps, drop = FALSE]
    
    pred_gwas_gblup <- as.numeric(mu_hat + (X_val %*% beta_hat) + ans_gwas_gblup$g[val_taxa])
    r_gwas_gblup    <- cor(pred_gwas_gblup, obs_val, use = "complete.obs")
    rmse_gwas_gblup <- sqrt(mean((obs_val - pred_gwas_gblup)^2, na.rm = TRUE))
    
    # --------------------------------------------------------------------------
    # MODELO 3: BayesB de Referencia (BGLR)
    # --------------------------------------------------------------------------
    ETA_bayes <- list(list(X = M, model = "BayesB"))
    
    sink(nullfile())
    ans_bayesb <- suppressWarnings(
      BGLR(
        y       = y_train,
        ETA     = ETA_bayes,
        nIter   = 6000,
        burnIn  = 1500,
        thin    = 5,
        saveAt  = "results/genomic_prediction/bglr_",
        verbose = FALSE
      )
    )
    sink()
    
    unlink(list.files("results/genomic_prediction", pattern = "^bglr_.*\\.dat$", full.names = TRUE))
    
    pred_bayesb <- as.numeric(ans_bayesb$yHat[val_idx])
    r_bayesb    <- cor(pred_bayesb, obs_val, use = "complete.obs")
    rmse_bayesb <- sqrt(mean((obs_val - pred_bayesb)^2, na.rm = TRUE))
    
    # --------------------------------------------------------------------------
    # Registro de métricas para la partición
    # --------------------------------------------------------------------------
    rep_num  <- gsub("_.*", "", part_name)
    fold_num <- gsub(".*_", "", part_name)
    
    results_list[[paste(tr, part_name, sep = "_")]] <- data.frame(
      Trait     = tr,
      Rep       = rep_num,
      Fold      = fold_num,
      Model     = c("GBLUP_Baseline", "BayesB_Baseline", "GWAS_GBLUP"),
      Pearson_r = c(r_gblup, r_bayesb, r_gwas_gblup),
      RMSE      = c(rmse_gblup, rmse_bayesb, rmse_gwas_gblup)
    )
  }
}

# 5. Consolidación de Métricas y Tablas Estadísticas ----------------------------
cv_results <- bind_rows(results_list)
write_csv(cv_results, "results/genomic_prediction/cv_detailed_results.csv")

summary_table <- cv_results %>%
  group_by(Trait, Model) %>%
  summarise(
    Mean_r    = mean(Pearson_r),
    SD_r      = sd(Pearson_r),
    Mean_RMSE = mean(RMSE),
    SD_RMSE   = sd(RMSE),
    .groups   = "drop"
  ) %>%
  mutate(
    `Pearson r (Mean ± SD)` = sprintf("%.4f ± %.4f", Mean_r, SD_r),
    `RMSE (Mean ± SD)`      = sprintf("%.4f ± %.4f", Mean_RMSE, SD_RMSE)
  )

cat("\n=======================================================\n")
cat("TABLA RESUMEN: PRECISIÓN DE PREDICCIÓN GENÓMICA (15 CVs)\n")
cat("=======================================================\n")
print(summary_table %>% select(Trait, Model, `Pearson r (Mean ± SD)`, `RMSE (Mean ± SD)`))

write_csv(summary_table, "results/genomic_prediction/genomic_prediction_summary.csv")

# 6. Visualización Gráfica para la Memoria --------------------------------------
p_cv <- ggplot(cv_results, aes(x = Model, y = Pearson_r, fill = Model)) +
  geom_boxplot(alpha = 0.8, outlier.shape = 21, outlier.fill = "white") +
  geom_jitter(width = 0.15, alpha = 0.5, size = 1.5) +
  facet_wrap(~Trait, scales = "free_y") +
  theme_bw(base_size = 12) +
  scale_fill_brewer(palette = "Set2") +
  labs(
    title    = "Capacidad Predictiva: Modelos Estándar vs. GWAS-Informed",
    subtitle = "5-fold Cross-Validation repetida 3 veces (Panel NAM 2.500 líneas)",
    x        = "Modelo",
    y        = "Precisión de predicción (r de Pearson)"
  ) +
  theme(
    legend.position = "none",
    axis.text.x     = element_text(angle = 20, hjust = 1, face = "bold"),
    strip.text      = element_text(face = "bold", size = 13)
  )

ggsave(
  "results/genomic_prediction/prediction_accuracy_comparison.png",
  plot   = p_cv,
  width  = 9,
  height = 6,
  dpi    = 300
)

cat("\nGráfico comparativo guardado en: results/genomic_prediction/prediction_accuracy_comparison.png\n")

# ==============================================================================
# ANÁLISIS ESTADÍSTICO Y GRÁFICOS COMPLEMENTARIOS (TFM)
# ==============================================================================
library(ggpubr) # Si no lo tienes: install.packages("ggpubr")

# Cargar resultados detallados generados
cv_results <- read_csv("results/genomic_prediction/cv_detailed_results.csv", show_col_types = FALSE)

# 1. Pruebas de significación estadística (ANOVA + Tukey HSD) ------------------
sink("results/genomic_prediction/statistical_tests.txt")
cat("=======================================================\n")
cat("TESTS ESTADÍSTICOS DE COMPARACIÓN ENTRE MODELOS\n")
cat("=======================================================\n\n")

for (tr in unique(cv_results$Trait)) {
  cat("-------------------------------------------------------\n")
  cat("Rasgo:", tr, "\n")
  cat("-------------------------------------------------------\n")
  
  sub_df <- cv_results %>% filter(Trait == tr)
  
  # ANOVA para Pearson r
  aov_r <- aov(Pearson_r ~ Model + factor(Rep), data = sub_df)
  cat("\nANOVA (Pearson r) controlando por Réplica:\n")
  print(summary(aov_r))
  
  cat("\nComparaciones Múltiples de Tukey (Pearson r):\n")
  print(TukeyHSD(aov_r, "Model"))
  
  # ANOVA para RMSE
  aov_rmse <- aov(RMSE ~ Model + factor(Rep), data = sub_df)
  cat("\nANOVA (RMSE) controlando por Réplica:\n")
  print(summary(aov_rmse))
  
  cat("\nComparaciones Múltiples de Tukey (RMSE):\n")
  print(TukeyHSD(aov_rmse, "Model"))
  cat("\n\n")
}
sink()

cat("Tests estadísticos exportados a: results/genomic_prediction/statistical_tests.txt\n")

# 2. Gráfico dual: Precisión (r) y Error (RMSE) con significación --------------
# Gráfico A: Pearson r con barras de error y p-valores comparativos
p_r <- ggplot(cv_results, aes(x = Model, y = Pearson_r, fill = Model)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.12, alpha = 0.6, size = 1.8, shape = 21, color = "black") +
  facet_wrap(~Trait, scales = "free_y") +
  stat_compare_means(method = "anova", label.y.npc = "bottom", size = 3.5) +
  scale_fill_brewer(palette = "Set2") +
  theme_bw(base_size = 11) +
  labs(
    title = "A) Precisión de Predicción (Correlación de Pearson)",
    x = NULL,
    y = "r (Observado vs. Predicho)"
  ) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 20, hjust = 1, face = "bold"),
    strip.text = element_text(face = "bold", size = 11)
  )

# Gráfico B: RMSE (menor valor indica mejor ajuste)
p_rmse <- ggplot(cv_results, aes(x = Model, y = RMSE, fill = Model)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.12, alpha = 0.6, size = 1.8, shape = 21, color = "black") +
  facet_wrap(~Trait, scales = "free_y") +
  stat_compare_means(method = "anova", label.y.npc = "top", size = 3.5) +
  scale_fill_brewer(palette = "Set2") +
  theme_bw(base_size = 11) +
  labs(
    title = "B) Error Cuadrático Medio de Predicción (RMSE)",
    x = "Modelo Evaluado",
    y = "RMSE"
  ) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 20, hjust = 1, face = "bold"),
    strip.text = element_text(face = "bold", size = 11)
  )

# Combinar ambos paneles verticalmente
p_combined <- ggarrange(p_r, p_rmse, ncol = 1, nrow = 2)

ggsave(
  "results/genomic_prediction/accuracy_and_rmse_panel.png",
  plot   = p_combined,
  width  = 8.5,
  height = 9.5,
  dpi    = 300
)

# 3. Gráfico de trayectorias por pliegue (Consistencia pareada) ----------------
# Crea un ID de pliegue único (ej. Rep1_Fold1) para trazar líneas entre modelos
p_paired <- cv_results %>%
  mutate(Fold_ID = paste(Rep, Fold, sep = "_")) %>%
  ggplot(aes(x = Model, y = Pearson_r, group = Fold_ID)) +
  geom_line(alpha = 0.25, color = "gray30") +
  geom_point(aes(color = Model), size = 2) +
  facet_wrap(~Trait, scales = "free_y") +
  scale_color_brewer(palette = "Set2") +
  theme_bw(base_size = 11) +
  labs(
    title    = "Consistencia de la Capacidad Predictiva entre Particiones Pareadas",
    subtitle = "Líneas grises conectan el mismo pliegue de validación a través de los tres modelos",
    x        = "Modelo",
    y        = "r de Pearson"
  ) +
  theme(
    legend.position = "none",
    axis.text.x     = element_text(angle = 20, hjust = 1, face = "bold"),
    strip.text      = element_text(face = "bold", size = 11)
  )

ggsave(
  "results/genomic_prediction/paired_fold_trajectories.png",
  plot   = p_paired,
  width  = 9,
  height = 5.5,
  dpi    = 300
)

cat("Gráficos adicionales generados:\n")
cat(" - results/genomic_prediction/accuracy_and_rmse_panel.png\n")
cat(" - results/genomic_prediction/paired_fold_trajectories.png\n")

# ------------------------------------------------------------------------------
# Gráfico Observado vs. Predicho (Ajuste fenotípico y sesgo)
# ------------------------------------------------------------------------------
# Tomamos como ejemplo las predicciones de la última partición para ilustrar
df_scatter <- data.frame(
  Taxa      = rep(val_taxa, 3),
  Observed  = rep(obs_val, 3),
  Predicted = c(pred_gblup, pred_bayesb, pred_gwas_gblup),
  Model     = factor(rep(c("GBLUP_Baseline", "BayesB_Baseline", "GWAS_GBLUP"), each = length(val_idx)),
                     levels = c("GBLUP_Baseline", "BayesB_Baseline", "GWAS_GBLUP"))
)

p_scatter <- ggplot(df_scatter, aes(x = Observed, y = Predicted, color = Model)) +
  geom_point(alpha = 0.5, size = 1.8) +
  geom_smooth(method = "lm", se = FALSE, linetype = "solid", linewidth = 1) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "black") + # Recta 1:1 ideal
  facet_wrap(~Model) +
  scale_color_brewer(palette = "Set2") +
  theme_bw(base_size = 11) +
  labs(
    title    = "Ajuste Fenotípico: Observado vs. Predicho (Ejemplo Validación Fold 5)",
    subtitle = "La línea discontinua negra representa la concordancia perfecta (1:1)",
    x        = "Fenotipo Observado",
    y        = "Valor Predicho"
  ) +
  theme(legend.position = "none", strip.text = element_text(face = "bold", size = 11))

ggsave("results/genomic_prediction/observed_vs_predicted_scatter.png",
       plot = p_scatter, width = 9.5, height = 4, dpi = 300)

# ------------------------------------------------------------------------------
# Heatmap de la Matriz G (Estructura de parentesco genómico)
# ------------------------------------------------------------------------------
png("results/genomic_prediction/genomic_relationship_matrix_G.png", width = 2000, height = 2000, res = 300)
heatmap(
  G[1:500, 1:500], # Muestra de 500 líneas para visualización rápida y nítida
  Rowv = NA, Colv = NA, 
  col = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  scale = "none",
  main = "Matriz de Parentesco Genómico G (VanRaden, Muestra 500 líneas NAM)",
  xlab = "Líneas NAM", ylab = "Líneas NAM"
)
dev.off()

cat("¡Script 04 finalizado con éxito!\n")

