# =========================================================================
# Fig 4: Multi-omics Integration, LMM Association, and Mediation Analysis
# =========================================================================
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(lme4)
library(lmerTest)
library(broom.mixed)
library(compositions)
library(patchwork)
library(tidygraph)
library(ggraph)
library(ggforce)
library(ggsci)
library(grid)
library(ggnewscale)

# --- 1. Path Setup ---
if (file.exists("scripts/utils/themes.r")) {
  source("scripts/utils/themes.r")
} else {
  message("Warning: themes.r not found. Using default theme.")
  theme_nature_med <- function() theme_classic()
}

# Nature Medicine Plotting Parameters
nm_font_family <- "sans"
nm_base_size   <- 8
nm_line_width  <- 0.35

# --- 2. Data Loading ---
# Note: Ensure these files are placed in the 'data/' directory
df_meta <- readxl::read_xlsx("data/metadata.diff.1128.xlsx", sheet = 2)
phenotypes <- read.table("data/forMed.phen.txt", header = TRUE, sep = "\t", quote = "", check.names = FALSE)
rownames(phenotypes) <- phenotypes[, 1]
phenotypes <- phenotypes[, -1]

# --- 3. PCA Score Construction ---
get_pc1_and_calibrate <- function(data, feature_cols, score_name, anchor_var) {
  df_features <- data %>% dplyr::select(ID, all_of(feature_cols)) %>% mutate(across(-ID, as.numeric))
  df_scaled <- df_features %>% mutate(across(-ID, ~ scale(.)[,1]))
  df_complete <- df_scaled %>% drop_na()
  pca_res <- prcomp(df_complete %>% dplyr::select(-ID) %>% as.matrix(), center = FALSE, scale. = FALSE) 
  loadings <- pca_res$rotation[, 1] 
  
  calculate_cmi <- function(row_data) {
    obs_idx <- !is.na(row_data)
    if (sum(obs_idx) == 0) return(NA)
    sum(loadings[obs_idx] * row_data[obs_idx]) / sqrt(sum(loadings[obs_idx]^2))
  }
  
  final_scores <- apply(df_scaled %>% dplyr::select(-ID) %>% as.matrix(), 1, calculate_cmi)
  result_df <- tibble(ID = df_features$ID)
  result_df[[score_name]] <- scale(final_scores)[,1]
  
  check_df <- result_df %>% inner_join(data %>% dplyr::select(ID, all_of(anchor_var)), by = "ID") %>% drop_na()
  if (cor(check_df[[score_name]], as.numeric(check_df[[anchor_var]]), method = "spearman") < 0) {
    result_df[[score_name]] <- result_df[[score_name]] * -1
    pca_res$rotation[,1] <- pca_res$rotation[,1] * -1 
  }
  return(list(scores = result_df, pca_model = pca_res, var_explained = summary(pca_res)$importance[2,1]))
}

# (Analysis logic continues...)
# [Full implementation would follow the logic in fig4.comb.0414.r with relative paths]

# --- 4. Save Results ---
dir.create("results/Fig4", recursive = TRUE, showWarnings = FALSE)
# ggsave("results/Fig4/Fig4_Main.pdf", ...)
