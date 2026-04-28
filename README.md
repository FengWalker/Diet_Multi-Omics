# Diet_Mult-omics

This repository contains the analysis scripts and visualization code for the multi-omics study on dietary intervention.

## Project Structure

- `data/`: Contains the input data files (e.g., `.rds`, `.csv`, `.rdata`, `.xls`).
- `scripts/`:
  - `Fig2_Trajectory.R`: Analysis of multi-omics temporal trajectories and stability.
  - `Fig3/`: Multi-omics correlation network and node importance analysis.
  - `Fig4/`: Multi-omics integration, LMM association, and mediation analysis.
  - `Fig5/`: Composite indicators and stratified analysis.
  - `Fig6/`: Responder (RvNR) differential analysis.
  - `Fig7/`: Supplemental analysis and heatmaps.
  - `FigS3/`: Hub network analysis.
  - `FigS4/`: Supplemental multi-omics integration.
  - `FigS5/`: Supplemental responder analysis.
  - `utils/`:
    - `themes.r`: Global color definitions and ggplot2 themes (Nature Medicine style).
- `results/`: Output directory for generated figures and tables.

## Getting Started

1. Clone the repository.
2. Ensure you have the required R packages installed: `tidyverse`, `vegan`, `lme4`, `ggpubr`, `rstatix`, `ComplexHeatmap`, `ggraph`, `tidygraph`, etc.
3. Place the necessary data files in the `data/` directory.
4. Run the scripts from the root of the repository.

## Citation

If you use this code in your research, please cite the original paper.
