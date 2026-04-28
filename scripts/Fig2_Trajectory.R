# ==============================================================================
# Fig 2: Multi-omics Temporal Trajectory and Stability Analysis
# ==============================================================================
# Description: This script calculates the distance to centroid in NMDS space 
#              to evaluate the stability of microbiome, metabolome, and transcriptome.
# ==============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(tibble)
library(rstatix)

# --- 1. Path Setup (Using Relative Paths) ---
# It is recommended to run this script within an RProject environment 
# or set the working directory to the repository root.

# Load custom themes
if (file.exists("scripts/utils/themes.r")) {
  source("scripts/utils/themes.r")
} else {
  message("Warning: themes.r not found. Using default theme.")
  theme_cell <- function(...) theme_bw()
}

# Load data
data_path <- "data/Indev_trajectory.res.rds"
if (!file.exists(data_path)) {
  stop("Error: Input data not found at ", data_path, ". Please ensure the data file is placed in the 'data/' directory.")
}
inds <- readRDS(data_path)

# --- 2. Core Function Definitions ---

# 2.1 Calculate distance to centroid
.innerdist <- function(inds, omics) {
  coord_cols <- list("Microbiome" = c("NMDS3", "NMDS4"),
                     "Metabolome" = c("NMDS1", "NMDS2"),
                     "Transcriptome" = c("NMDS1", "NMDS2"))
  
  df <- inds$trajectory_results[[omics]]$raw_coords
  coord_col <- coord_cols[[omics]]
  
  result_df <- df %>%
    group_by(stage) %>% 
    mutate(
      dist_to_centroid_stage = {
        current_coords <- as.matrix(pick(all_of(coord_col)))
        centroid <- colMeans(current_coords, na.rm = TRUE)
        sqrt(rowSums(sweep(current_coords, 2, centroid, "-")^2))
      }
    ) %>%
    ungroup() %>%
    mutate(Omics = omics) %>% 
    select(id, subject, group, stage, dist_to_centroid_stage, Omics)
  
  return(result_df)
}

# 2.2 Robust paired statistical testing
calc_paired_stats_robust <- function(data, value_col, group_cols = c("Omics")) { 
  internal_calc <- function(subset_df, val_col) {
    wide_df <- subset_df %>%
      select(subject, stage, all_of(val_col)) %>%
      pivot_wider(names_from = stage, values_from = all_of(val_col))
    
    comps <- list(c("T1", "T2"), c("T1", "T3"))
    res_list <- list()
    
    max_y <- max(subset_df[[val_col]], na.rm = TRUE)
    step_y <- (max_y - min(subset_df[[val_col]], na.rm = TRUE)) * 0.1 
    current_y_pos <- max_y
    
    for (i in seq_along(comps)) {
      g1 <- comps[[i]][1]; g2 <- comps[[i]][2]
      if (g1 %in% names(wide_df) && g2 %in% names(wide_df)) {
        v1 <- wide_df[[g1]]; v2 <- wide_df[[g2]]
        complete_idx <- !is.na(v1) & !is.na(v2)
        if (sum(complete_idx) >= 3) { 
          w_test <- wilcox.test(v1[complete_idx], v2[complete_idx], paired = TRUE)
          current_y_pos <- current_y_pos + step_y
          res_list[[i]] <- tibble(group1 = g1, group2 = g2, p = w_test$p.value, y.position = current_y_pos)
        }
      }
    }
    bind_rows(res_list)
  }
  
  data %>%
    group_by(across(all_of(group_cols))) %>% 
    group_modify(~ internal_calc(.x, value_col)) %>%
    ungroup() %>%
    mutate(p.signif = case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns"))
}

# --- 3. Data Processing and Plotting ---

# Integrate multi-omics data
ffs <- bind_rows(
  .innerdist(inds, "Microbiome"),
  .innerdist(inds, "Metabolome"),
  .innerdist(inds, "Transcriptome")
) %>%
  mutate(stage = factor(stage, levels = c("T1", "T2", "T3")),
         Omics = factor(Omics, levels = c("Microbiome", "Metabolome", "Transcriptome")))

# 3.1 Plot overall trend (Fig 2 - Merged Groups)
stats_overall <- calc_paired_stats_robust(ffs, "dist_to_centroid_stage", "Omics")
df_summary <- ffs %>%
  group_by(Omics, stage) %>%
  summarise(mean_val = mean(dist_to_centroid_stage, na.rm = TRUE),
            sd_val = sd(dist_to_centroid_stage, na.rm = TRUE), .groups = 'drop') %>%
  mutate(stage_num = as.numeric(stage), lower = mean_val - sd_val, upper = mean_val + sd_val)

p_trend <- ggplot() + 
  geom_point(data = ffs, aes(x = stage, y = dist_to_centroid_stage, color = stage),
             position = position_jitter(width = 0.2), size = 1, alpha = 0.4) +
  geom_ribbon(data = df_summary, aes(x = stage_num, ymin = lower, ymax = upper, group = 1), fill = "gray20", alpha = 0.15) +
  geom_line(data = df_summary, aes(x = stage_num, y = mean_val, group = 1), color = "black", size = 0.8, linetype = "dashed") +
  geom_point(data = df_summary, aes(x = stage_num, y = mean_val), color = "black", size = 2) +
  stat_pvalue_manual(stats_overall, label = "p.signif") +
  facet_wrap(~ Omics, scales = "free_y") +
  scale_color_manual(values = c("T1" = "#E69F00", "T2" = "#56B4E9", "T3" = "#009E73")) + 
  theme_cell(base_size = 6) +
  labs(y = "Distance to centroid", x = "Stage")

# Save results
dir.create("results/Fig2", recursive = TRUE, showWarnings = FALSE)
ggsave("results/Fig2/Fig2_Distance_Overall.pdf", p_trend, width = 165, height = 60, units = "mm")
