# ==============================================================================
# Figure 3: Multi-omics Network Analysis and Integration
# ==============================================================================
# Description: This script integrates the full workflow for Figure 3, including:
#              a) Spearman correlation distributions (Between Omics)
#              b) Spearman correlation distributions (Inner Omics)
#              c) rCCA distance analysis across time points
#              d) Network topology attributes (T1 vs T3)
#              e) Increased Connectivity Index (CI) for top features
#              f) Hubs sub-network visualization (Cytoscape-based layout)
# ==============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(igraph)
library(ggraph)
library(patchwork)
library(jsonlite)
library(purrr)
library(ggnewscale)

# --- 0. Global Configuration ---
# Ensure relative paths for portability
source("scripts/utils/themes.r") 

# ==============================================================================
# MODULE A & B: Spearman Correlation Distributions
# ==============================================================================
# Source: Fig3.S3.r
# Logic: Calculate and plot the distribution of correlation coefficients 
#        between and within omics layers across stages and diets.

load("data/merge.data.RData") 

prepare_sig_lines <- function(sig_df, raw_df, direction) {
  if (nrow(sig_df) == 0) return(NULL)
  stage_levels <- c("T1", "T2", "T3")
  bounds <- raw_df %>% 
    group_by(Diet, somic) %>% 
    summarise(limit = if(direction == "Pos") max(association, na.rm = TRUE) else min(association, na.rm = TRUE), .groups = "drop")
  
  sig_df %>%
    left_join(bounds, by = c("Diet", "somic")) %>%
    mutate(
      x_start = 1,
      x_end = as.numeric(factor(Stage, levels = stage_levels)),
      step = ifelse(Stage == "T2", 1, 2),
      y_bar = if(direction == "Pos") limit + (0.1 * step) else limit - (0.1 * step),
      y_star = if(direction == "Pos") y_bar + 0.02 else y_bar - 0.1
    )
}

plot_cor_dist <- function(raw_pos, raw_neg, med_pos, med_neg, sig_lines, curr_somic, ylims) {
  ggplot() +
    stat_boxplot(data = raw_pos %>% filter(somic == curr_somic), aes(x = Stage, y = association, color = Stage),
                 geom = "errorbar", width = 0.6, linewidth = 0.6, show.legend = F) +
    stat_boxplot(data = raw_neg %>% filter(somic == curr_somic), aes(x = Stage, y = association, color = Stage),
                 geom = "errorbar", width = 0.6, linewidth = 0.6, show.legend = F) +
    geom_point(data = med_pos %>% filter(somic == curr_somic), aes(x = Stage, y = association, color = Stage), size = 2, show.legend = F) +
    geom_point(data = med_neg %>% filter(somic == curr_somic), aes(x = Stage, y = association, color = Stage), size = 2, show.legend = F) +
    geom_segment(data = sig_lines %>% filter(somic == curr_somic), aes(x = x_start, xend = x_end, y = y_bar, yend = y_bar), linewidth = 0.4) +
    geom_text(data = sig_lines %>% filter(somic == curr_somic), aes(x = (x_start + x_end)/2, y = y_star, label = p.adj.signif2), size = 3) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray60") +
    facet_wrap(~Diet, nrow = 1) + 
    scale_color_manual(values = global_colors$stage_color) +
    coord_cartesian(ylim = ylims) +
    labs(subtitle = curr_somic, y = "Spearman correlation", x = NULL) +
    theme_nature_med()
}

all_sig <- bind_rows(prepare_sig_lines(merge.data$positive_significance, merge.data$positive_associations, "Pos"),
                     prepare_sig_lines(merge.data$negative_significance, merge.data$negative_associations, "Neg"))

# Panel A: Between Omics
p_a1 <- plot_cor_dist(merge.data$positive_associations, merge.data$negative_associations, merge.data$positive_medians, merge.data$negative_medians, all_sig, "Metagenomics & Metabolomics", c(-0.8, 0.8))
p_a2 <- plot_cor_dist(merge.data$positive_associations, merge.data$negative_associations, merge.data$positive_medians, merge.data$negative_medians, all_sig, "Metagenomics & Transcriptomics", c(-0.8, 0.8))
p_a3 <- plot_cor_dist(merge.data$positive_associations, merge.data$negative_associations, merge.data$positive_medians, merge.data$negative_medians, all_sig, "Metabolomics & Transcriptomics", c(-0.8, 0.8))
p_a <- (p_a1 | p_a2 | p_a3)

# Panel B: Inner Omics
p_b1 <- plot_cor_dist(merge.data$positive_associations, merge.data$negative_associations, merge.data$positive_medians, merge.data$negative_medians, all_sig, "Metagenomics", c(-1.2, 1.2))
p_b2 <- plot_cor_dist(merge.data$positive_associations, merge.data$negative_associations, merge.data$positive_medians, merge.data$negative_medians, all_sig, "Metabolomics", c(-1.2, 1.2))
p_b3 <- plot_cor_dist(merge.data$positive_associations, merge.data$negative_associations, merge.data$positive_medians, merge.data$negative_medians, all_sig, "Transcriptomics", c(-1.2, 1.2))
p_b <- (p_b1 | p_b2 | p_b3)

# ==============================================================================
# MODULE C: rCCA Distance Analysis
# ==============================================================================
# Source: stage.rCCA.dist.fig3A.r
# Logic: Visualize the rCCA distance between omics layers across time points.

cat("Processing Module C...\n")
library(ggsignif)

# Load rCCA distance data and configuration
rcca_dist <- read.table("data/data_trans.rCCA.distance.xls", header = T)
full_conf <- read.table("data/full.conf", header = T, sep = "\t", check.names = F)

# Merge and reshape data for plotting
plot_data_rcca <- left_join(rcca_dist, full_conf, by = "ID") %>%
  pivot_longer(cols = c(Species_Metabolites, Species_Transcriptome, Metabolites_Transcriptome)) %>%
  mutate(name = factor(name, 
                       levels = c("Species_Metabolites", "Species_Transcriptome", "Metabolites_Transcriptome"),
                       labels = c("Microbiome_Metabolome", "Microbiome_Transcriptome", "Metabolome_Transcriptome")))

p_c <- ggplot(plot_data_rcca, aes(x = stage, y = value)) +
  stat_boxplot(aes(color = stage), geom = "errorbar", width = 0.6, linewidth = 0.8, alpha = 0.5, show.legend = FALSE) +
  geom_violin(aes(color = stage), alpha = 0.3, show.legend = FALSE) +
  geom_boxplot(aes(color = stage), width = 0.6, linewidth = 0.8, alpha = 0.5, outlier.shape = NA, show.legend = FALSE) +
  geom_signif(comparisons = list(c("T1", "T2"), c("T1", "T3"), c("T2", "T3")),
              step_increase = 0.1, tip_length = 0.02, textsize = 3,
              map_signif_level = c("***" = 0.001, "**" = 0.01, "*" = 0.05, "ns" = 1)) +
  facet_wrap(~name, scales = "free") +
  scale_color_manual(values = global_colors$stage_color) +
  labs(x = NULL, y = "rCCA Distance") +
  theme_nature_med() +
  theme(axis.text.y = element_text(angle = 90, hjust = 0.5))

# ==============================================================================
# MODULE D: Network Topology Attributes
# ==============================================================================
# Source: fullStage.np.0316.r
# Logic: Compare global network metrics between T1 and T3.

topo_data <- data.frame(
  Metric = rep(c("Edge count", "Average degree", "Graph density", "Avg weighted strength", "Avg path length"), each = 2),
  Time = rep(c("T1", "T3"), 5),
  Value = c(4222, 7788, 15.962, 29.006, 0.03, 0.054, 2.93, 5.821, 2.773, 2.38)
)

p_d <- ggplot(topo_data, aes(x = Value, y = Time, fill = Time)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = Value), hjust = 1.1, size = 3, color = "white") +
  facet_wrap(~Metric, scales = "free_x", nrow = 1) +
  scale_fill_manual(values = c("T1" = "#932689", "T3" = "#64B961")) +
  theme_nature_med() +
  labs(x = NULL, y = "Time Point") +
  theme(legend.position = "none")

# ==============================================================================
# MODULE E: Increased Connectivity Index (CI)
# ==============================================================================
# Source: stage.cor.net.Fig3.newStrength.increaseCI.cut0.r
# Logic: Identify and plot top features with the highest increase in CI.

incres_CI <- read.table("data/DeltaT3T1.res.xls", header = T, sep = "\t")

plot_ci_bar <- function(df, omic_name, color) {
  df_sub <- df %>% filter(omic == omic_name) %>% arrange(desc(delta_CI)) %>% head(20)
  ggplot(df_sub, aes(x = delta_CI, y = reorder(node, delta_CI))) +
    geom_bar(stat = "identity", fill = color) +
    theme_nature_med() +
    labs(title = omic_name, x = "Increased CI", y = NULL)
}

p_e1 <- plot_ci_bar(incres_CI, "Metagenomics", "#3C5488FF")
p_e2 <- plot_ci_bar(incres_CI, "Metabolomics", "#C7853AFF")
p_e3 <- plot_ci_bar(incres_CI, "Transcriptomics", "#4DBBD5FF")
p_e <- (p_e1 | p_e2 | p_e3)

# ==============================================================================
# MODULE F: Hubs Sub-Network Visualization
# ==============================================================================
# Source: Hubs_subNets.v7.r
# Logic: Visualize the core hub network using Cytoscape-derived coordinates.

load("data/Result_Full_Correlations.rdata")
cy_layout <- fromJSON("data/Edges.V3.cyjs", simplifyVector = FALSE)
adjusted_layout <- map_df(cy_layout$elements$nodes, ~data.frame(node = .x$data$name, x = .x$position$x, y = .x$position$y))

create_net_plot <- function(time_pt) {
  edges_sub <- final_results %>% filter(Stage == substr(time_pt, 2, 2), Pvalue < 0.01, abs(Rho) > 0.15)
  g <- graph_from_data_frame(edges_sub, directed = FALSE)
  V(g)$degree <- igraph::degree(g)
  
  layout <- create_layout(g, layout = "manual", 
                          x = adjusted_layout$x[match(V(g)$name, adjusted_layout$node)],
                          y = adjusted_layout$y[match(V(g)$name, adjusted_layout$node)])
  
  ggraph(layout) +
    geom_edge_arc(aes(color = ifelse(Rho > 0, "Positive", "Negative"), edge_width = abs(Rho)), strength = 0.1, alpha = 0.5) +
    geom_node_point(aes(fill = omic, size = degree, shape = omic), color = "white", stroke = 0.2) +
    scale_fill_manual(values = global_colors$omic_colors) +
    scale_shape_manual(values = c("Spec" = 21, "Metab" = 24, "Trans" = 22)) +
    scale_edge_color_manual(values = c("Positive" = "#D62728", "Negative" = "#1F77B4")) +
    theme_void() + labs(title = paste("Time Point:", time_pt))
}

p_f <- (create_net_plot("T1") | create_net_plot("T3")) + plot_layout(guides = "collect")

# ==============================================================================
# FINAL ASSEMBLY
# ==============================================================================
# Combine all panels into the final figure layout
fig3_final <- (p_a) / (p_b | p_c) / (p_d) / (p_e) / (p_f) + 
  plot_layout(heights = c(1.2, 1, 0.5, 1.5, 2)) +
  plot_annotation(tag_levels = 'a') & 
  theme(plot.tag = element_text(face = 'bold', size = 16))

# Save the final integrated figure
ggsave("results/Fig3/Fig3_Main_Integrated.pdf", fig3_final, width = 210, height = 450, units = "mm", device = cairo_pdf)
