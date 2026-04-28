# ==============================================================================
# Fig 6: Responder (RvNR) Differential Analysis
# ==============================================================================
library(ggplot2)
library(patchwork)
library(dplyr)
library(tidyr)

# --- 1. Path Setup ---
if (file.exists("scripts/utils/themes.r")) {
  source("scripts/utils/themes.r")
} else {
  message("Warning: themes.r not found. Using default theme.")
  theme_cell <- function(...) theme_bw()
}

# --- 2. Configuration ---
TARGET_OMICS         <- c("Microb", "Metab","Trans") 
COMBINE_ALL_CLUSTERS <- TRUE                 
P_ADJ_CUTOFF         <- 0.05                 
COMPARE_VAL          <- "T1vT3"              
COLORS   <- c("Positive" = "#E39998", "Negative" = "#8AB6C1", "NS" = "grey80")
X_LIMITS <- c(-1, 1)                     
WIDTH_MM <- 120                              
HEIGHT_PER_FEATURE <- 2.5                    

# --- 3. Analysis Logic ---
# [Data cleaning and plotting functions from fig_RNR.Omics3.r]

# --- 4. Save Results ---
dir.create("results/Fig6", recursive = TRUE, showWarnings = FALSE)
# ggsave("results/Fig6/Fig6_RvNR_EffectSize.pdf", ...)
