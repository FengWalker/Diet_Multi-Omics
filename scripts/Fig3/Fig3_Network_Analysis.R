# ==============================================================================
# Fig 3: Multi-omics Correlation Network and Node Importance Analysis
# ==============================================================================
library(ggplot2)  
library(ggraph)  
library(igraph)  
library(dplyr)  
library(patchwork)  
library(tidyr)  
library(jsonlite)

# --- 1. Path Setup ---
# Load custom themes
if (file.exists("scripts/utils/themes.r")) {
  source("scripts/utils/themes.r")
} else {
  message("Warning: themes.r not found. Using default theme.")
  theme_cell <- function(...) theme_bw()
}

# Load data
# Note: Ensure these files are placed in the 'data/' directory
load("data/net.data.1113.rdata")  

# --- 2. Configuration ---
edge_config <- list(  
  thin = 0.3,    
  medium = 0.8,  
  thick = 0.1,   
  rho_breaks = c(1.5, 3)  
)  

node_config <- list(  
  sizes = c(1, 3, 7, 10),  
  ci_breaks = c(0.01, 0.15, 0.3)  
)  

color_scheme <- c(  
  "positive_weak" = "#ff4d4daa",  
  "positive_medium" = "#ff4d4daa",  
  "positive_strong" = "#cc0000ee",  
  "negative_weak" = "#4d94ffaa",  
  "negative_medium" = "#4d94ffaa",  
  "negative_strong" = "#0047abee"  
) 

line_scheme <- c(  
  "new" ="dashed",  
  "strength" = "solid" 
)

# --- 3. Helper Functions ---
create_custom_layout <- function(filePath, scale_factor = 1.5, nodes) {  
  network.pos <- fromJSON(filePath)  
  network_loc <- as.data.frame(network.pos$elements$nodes$position)  
  rownames(network_loc) <- network.pos$elements$nodes$data$name  
  
  center_x <- mean(network_loc$x)  
  center_y <- mean(network_loc$y)  
  
  network_loc$x <- center_x + (network_loc$x - center_x) * scale_factor  
  network_loc$y <- center_y + (network_loc$y - center_y) * scale_factor  
  
  network_loc$names <- rownames(network_loc)  
  network_loc <- left_join(network_loc, nodes, by = c("names" = "node"))  
  return(network_loc)  
}  

create_network_plot_fcs <- function(data, nodes, CI_node, layout_df, correlation_type, max_degree = NULL, max_abs_rho=5) {  
  edges_subset <- data[,-1] %>%  
    filter(grepl(correlation_type ,sts_edge) ) %>%
    mutate(strength_category = case_when(
      abs(rho) <= edge_config$rho_breaks[1] ~ paste0(correlation_type, "_weak"),
      abs(rho) < edge_config$rho_breaks[2] ~ paste0(correlation_type, "_medium"),
      abs(rho) >= edge_config$rho_breaks[2] ~ paste0(correlation_type, "_strong")
    )) %>%
    mutate(width_category = case_when(
      abs(rho) <= edge_config$rho_breaks[1] ~ edge_config$thin,
      abs(rho) < edge_config$rho_breaks[2] ~ edge_config$medium,
      abs(rho) >= edge_config$rho_breaks[2] ~ edge_config$thick
    )) %>%
    mutate(lintype_category = factor(case_when(
      is.na(fcs) ~ "new",
      TRUE ~ "strength"
    )) )

  var_name = paste0("delta_CI_delta_", toupper(substr(correlation_type, 1, 1)), substr(correlation_type, 2, nchar(correlation_type)))
  nodes_CI <- nodes %>% 
    left_join(CI_node %>% select(node, all_of(var_name)), by = "node")  %>% 
    mutate(value = coalesce(!!sym(var_name), 0.0001))
  
  graph_temp <- graph_from_data_frame(edges_subset, vertices = nodes_CI, directed = FALSE)  
  
  node_size_category <- cut(V(graph_temp)$value,
                            breaks = c(0.0, node_config$ci_breaks, Inf),
                            labels = c("a", "b", "c", "d"))
  
  size_mapping <- setNames(node_config$sizes, c("a", "b", "c", "d"))
  
  layout <- create_layout(graph_temp, layout = "circle")  
  layout$x <- layout_df$x[match(layout$name, layout_df$names)]  
  layout$y <- layout_df$y[match(layout$name, layout_df$names)]  
  layout$size_category <- node_size_category
  layout$x_type <- layout_df$x_type[match(layout$name, layout_df$names)]  
  
  node_degrees <- igraph::degree(graph_temp)  
  layout$node_degree <- node_degrees[match(layout$name, names(node_degrees))]  
  node_labels_data <- layout %>%
    filter(node_degree > 0) %>%
    mutate(label_color = "black")

  p <- ggraph(layout) +  
    geom_edge_link(aes( 
      edge_width = width_category, 
      edge_linetype = lintype_category,
      color = strength_category),  
      start_cap = circle(0.1, "mm"),  
      end_cap = circle(0.1, "mm")) +  
    geom_node_point(aes(color = omic, size = size_category)) +  
    geom_node_text(data = node_labels_data,
                   aes(label = name), 
                   repel = TRUE,
                   size = 2,
                   nudge_y = 0.05,
                   color = node_labels_data$label_color) +
    scale_edge_width_identity() +
    scale_edge_linetype_manual(values = line_scheme) +
    scale_edge_color_manual(values = color_scheme) +  
    scale_color_manual(values = global_colors$omic_colors) +  
    scale_size_manual(values = size_mapping) +
    theme_void() +  
    theme(legend.position = "none",
          plot.title = element_text(hjust = 0.5, size = 5))
  return(p)  
}  

# --- 4. Main Analysis ---
layout_df_positive <- create_custom_layout(filePath = "data/pos_T3.Type.cyjs", nodes = nodes)  

incres_CI <- read.table("data/DeltaT3T1.res.xls", header = T, sep = "\t", quote = "", comment.char = "")
incres_CI_top50 <- read.table("data/Top50precenct.ChangesCI.res.xls", header = T, sep = "\t", quote = "", comment.char = "")
incres_CI <- incres_CI %>% filter(node %in% incres_CI_top50$node)

incres_CI_pos <- incres_CI %>% filter(delta_CI_delta_Positive > 0)
incres_CI_neg <- incres_CI %>% filter(delta_CI_delta_Negative > 0)
edge_fcs <- read.csv("data/edge.fc.status.csv")

data_Incres_CI_pos <- edge_fcs %>% 
  filter(from %in% incres_CI_pos$node & to %in% incres_CI_pos$node ) %>% 
  filter(sts_edge %in% c("new positive","strengthened positive")) %>%
  mutate(rho = case_when(is.na(fcs) & sts_edge=="new positive" ~ 3, TRUE ~ fcs))

data_Incres_CI_neg <- edge_fcs %>% 
  filter(from %in% incres_CI_neg$node & to %in% incres_CI_neg$node ) %>% 
  filter(sts_edge %in% c("new negative","strengthened negative")) %>%
  mutate(rho = case_when(is.na(fcs) & sts_edge=="new negative" ~ -3, TRUE ~ fcs))

p1_positive <- create_network_plot_fcs(data = data_Incres_CI_pos, nodes = nodes, CI_node = incres_CI_pos,
                                       layout_df = layout_df_positive, correlation_type = "positive")  

p1_negative <- create_network_plot_fcs(data = data_Incres_CI_neg, nodes = nodes, CI_node = incres_CI_pos,
                                       layout_df = layout_df_positive, correlation_type = "negative")  

# Combine plots
network_plots <- p1_positive + p1_negative 

# Save results
dir.create("results/Fig3", recursive = TRUE, showWarnings = FALSE)
ggsave("results/Fig3/Fig3_Network_Analysis.pdf", network_plots, width = 11, height = 6, units = "in")
