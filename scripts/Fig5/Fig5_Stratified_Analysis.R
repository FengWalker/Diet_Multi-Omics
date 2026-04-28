# ==============================================================================
# Fig 5: Composite Indicators and Stratified Analysis
# ==============================================================================
library(ggplot2)  
library(dplyr)  
library(tidyr)  
library(purrr)  
library(stats)  
library(patchwork)
library(grid)

# --- 1. Path Setup ---
if (file.exists("scripts/utils/themes.r")) {
  source("scripts/utils/themes.r")
} else {
  message("Warning: themes.r not found. Using default theme.")
  theme_cell <- function(...) theme_bw()
}

# --- 2. Data Loading ---
data_spec <- read.table("data/species.txt")
colnames(data_spec) <- gsub("[AFB]", "", colnames(data_spec))

phen_RNR <- readxl::read_xlsx("data/metadata.diff.1128.xlsx", sheet = 2)

# --- 3. Analysis Logic ---
divide_species_groups <- function(base_sp, quantile_threshold = 0.25) {  
  if (!is.data.frame(base_sp)) {  
    base_sp <- as.data.frame(base_sp)  
  }  
  result <- data.frame(matrix(nrow = ncol(base_sp), ncol = nrow(base_sp)+1))  
  colnames(result) <- c("ID", rownames(base_sp))  
  result$ID = colnames(base_sp)
  
  for (species in rownames(base_sp)) {  
    threshold_low <- quantile(base_sp[species,], probs = quantile_threshold, na.rm = TRUE)  
    threshold_high <- quantile(base_sp[species,], probs = 1 - quantile_threshold, na.rm = TRUE)  
    groups <- ifelse(base_sp[species,] <= threshold_low, "Low",  
                     ifelse(base_sp[species,] >= threshold_high, "High", "Median"))  
    result[,species] <- as.character(groups)
  }  
  return(result)  
}

# --- 4. Plotting ---
# [Plotting logic from fig5F.r with relative paths]

# --- 5. Save Results ---
dir.create("results/Fig5", recursive = TRUE, showWarnings = FALSE)
# ggsave("results/Fig5/Fig5F_VAT_Boxplot.pdf", ...)
