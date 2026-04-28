# ==============================================================================
# Fig S5: Supplemental Responder Analysis
# ==============================================================================
library(tidyverse)

# --- 1. Path Setup ---
if (file.exists("scripts/utils/themes.r")) {
  source("scripts/utils/themes.r")
} else {
  message("Warning: themes.r not found. Using default theme.")
}

# --- 2. Analysis Logic ---
# [Plotting logic from Sfig5A.r]

# --- 3. Save Results ---
dir.create("results/FigS5", recursive = TRUE, showWarnings = FALSE)
# ggsave("results/FigS5/FigS5A_Barplot.pdf", ...)
