# P2-Altaic-mtDNA

This repository contains analysis code for mitochondrial DNA variation in
Altaic-speaking populations. It is organized as a set of reproducible modules
for mapping, haplogroup frequency analysis, interpolation, PCA, correlation
testing, AMOVA, molecular diversity, geographic/archaeological context
annotation, and pairwise haplogroup comparison.

## Repository Structure

| Directory | Purpose |
| --- | --- |
| `1-scatter-map/` | Sampling maps and pie-chart maps. |
| `2-frequency-plot/` | Haplogroup frequency table construction and barplots. |
| `3-IDW/` | IDW and kriging interpolation maps driven by `conf/config.yaml`. |
| `4-PCA/` | PCA calculation and visualization. |
| `5-correlation/` | Latitude/longitude versus haplogroup-frequency correlation plots. |
| `6-AMOVA/` | AMOVA pipeline with scenario-based configuration and cached reruns. |
| `7-molecular-diversity/` | Within-group and between-group diversity metrics from mtDNA VCF data. |
| `8-geo-arc-context-cat/` | Geographic influence and archaeological subsistence context annotation. |
| `9-pairewise-haplgroup-compare/` | Pairwise haplogroup frequency comparison and Manhattan-style plots. |

## Requirements

The code uses both Python and R. Exact environments are configured inside each
module, but common dependencies include:

- Python: `pandas`, `numpy`, `matplotlib`, `scikit-learn`, `plotly`, `pysam`,
  `PyYAML`, `scikit-allel`, `zarr`, `numcodecs`
- R: `tidyverse`, `ggplot2`, `sf`, `terra`, `scatterpie`, `ggnewscale`,
  `gstat`, `yaml`, `tidyplots`, `ggrepel`, `patchwork`, `ggpubr`, `ggExtra`
- External tools: `bash`, `Rscript`, and the configured Conda environments

