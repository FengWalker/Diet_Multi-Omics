# ==============================================================================
# Calculate Sample Count for PCA Scores
# ==============================================================================
# Description: This script calculates the number of samples used for each
#              composite metabolic score (Adiposity, IR, Lipids, Total Index).
# ==============================================================================

library(tidyverse)

# Load and clean phenotype data
phenotypes <- read.table("data/forMed.phen.txt", header = TRUE, sep = "\t", check.names = FALSE)
df_pooled <- phenotypes %>% filter(stage %in% c("T1", "T2", "T3")) %>%
  mutate(across(-c(ID, subject, group, stage), ~suppressWarnings(as.numeric(as.character(.))))) %>%
  mutate(TG_HDL = TG / HDL)

# Define clinical clusters
cols_adiposity <- c("BMI", "WHR", "VAT", "SAT")
cols_ir        <- c("HOMA-IR", "Fasting insulin", "Fasting C-peptide", "AIRI", "HIRI", "Insulin_AUC")
cols_lipids    <- c("TG", "TC", "TG_HDL")
cols_total     <- c("BMI", "WHR", "VAT", "SAT", "HOMA-IR", "TG")

# Function to calculate valid sample count
count_valid_samples <- function(data, feature_cols) {
  df_features <- data %>% select(ID, all_of(feature_cols))
  df_complete <- df_features %>% drop_na()
  return(nrow(df_complete))
}

# Calculate sample counts
result <- tibble(
  Score = c("Adiposity", "Insulin Resistance", "Lipids", "Total Index"),
  Sample_Count = c(
    count_valid_samples(df_pooled, cols_adiposity),
    count_valid_samples(df_pooled, cols_ir),
    count_valid_samples(df_pooled, cols_lipids),
    count_valid_samples(df_pooled, cols_total)
  )
)

# Print results
cat("Sample Count for Each PCA Score:\n")
print(result)

# Save to file
write.csv(result, "results/Fig4/Sample_Count_PCA_Scores.csv", row.names = FALSE)
cat("\nResults saved to results/Fig4/Sample_Count_PCA_Scores.csv\n")
