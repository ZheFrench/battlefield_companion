# Software environment

R packages called directly by the R scripts of this repository (`pipeline/` and `scripts/`), with the
versions installed in the two local environments where the scripts were run or tested.
Generated with `Rscript environment/export_packages.R <output.tsv>` (one TSV per R version).

- **R 4.6.1, Bioconductor 3.24**: conda environment `conda_bioc-devel_R-4.6.yml` (R, compilers and system
  libraries from conda-forge); R packages installed with BiocManager. Full list: `R-4.6_Bioc-3.24_packages.tsv`.
- **R 4.7.0 devel (2026-11-25), Bioconductor 3.25**: installed with rig; R packages installed with BiocManager.
  Full list: `R-4.7_Bioc-3.25_packages.tsv`.

The preprocessing pipeline (`pipeline/`, steps 1 to 5) was run on a remote server with an older R; packages
marked "—" are only used by those steps and are not installed in the local environments.

| Package | R 4.6 / Bioc 3.24 | R 4.7 / Bioc 3.25 | Source | Used by |
|---|---|---|---|---|
| anndata | — | — | pipeline, run on the server | pipeline/step-2c.R |
| Battlefield | 1.3.2 | 1.3.2 | Bioconductor (devel 1.3.2, local build) | NR1_C3_border_neighbourhood.R, NR2_C3_border_layers.R, R2_MT-ND1_trajectory.R, R2_trajectory_genes_supp.R, R2_trajectory_profiles.R, R2_trajectory_screen.R, R3_clusters.R, R4_C1_split.R, R5_differential_expression.R |
| Biobase | 2.73.2 | 2.75.0 | Bioconductor | pipeline/step-2c.R |
| BiocParallel | 1.47.0 | 1.49.0 | Bioconductor | pipeline/functions.R, pipeline/step-3.R |
| BisqueRNA | — | — | pipeline, run on the server | pipeline/step-2c.R |
| bluster | 1.23.1 | 1.25.0 | Bioconductor | pipeline (5) |
| circlize | 0.4.18 | 0.4.18 | CRAN | pipeline/step-13c-bmc.R, pipeline/step-2b.v2.R, pipeline/step-2c.R |
| colorspace | 2.1-4 | 2.1-4 | CRAN | pipeline (6) |
| ComplexHeatmap | 2.29.0 | 2.31.0 | Bioconductor | pipeline/step-13c-bmc.R, pipeline/step-2b.v2.R, pipeline/step-2c.R |
| config | — | — | pipeline, run on the server | pipeline/config.R |
| consensusOV | — | — | pipeline, run on the server | pipeline/step-2c.R |
| data.table | 1.18.6.1 | 1.18.6.1 | CRAN | pipeline (8) |
| devtools | — | — | pipeline, run on the server | pipeline/step-2b.v2.R |
| doParallel | 1.0.17 | 1.0.17 | CRAN | pipeline/step-3.R |
| dplyr | 1.2.1 | 1.2.1 | CRAN | pipeline (5) |
| edgeR | 4.99.16 | 5.1.0 | Bioconductor | R5_differential_expression.R |
| escheR | 1.13.0 | 1.15.0 | Bioconductor | pipeline/step-4.R, pipeline/step-5.R |
| extrafont | — | — | pipeline, run on the server | pipeline/step-13c-bmc.R, pipeline/step-2b.v2.R |
| forcats | 1.0.1 | 1.0.1 | CRAN | pipeline/step-5.R |
| fs | 2.1.0 | 2.1.0 | CRAN | pipeline (9) |
| furrr | 0.4.0 | 0.4.0 | CRAN | pipeline (8) |
| ggplot2 | 4.0.4 | 4.0.4 | CRAN | NR1_C3_border_neighbourhood.R, NR1_C3_workflow.R, NR2_C3_border_layers.R, R2_MT-ND1_trajectory.R, R2_trajectory_genes_supp.R, R2_trajectory_profiles.R, R3_clusters.R, R4_C1_split.R, pipeline (7) |
| ggpubr | 1.0.0 | 1.0.0 | CRAN | pipeline (7) |
| ggrepel | 0.9.8 | 0.9.8 | CRAN | pipeline/functions.R, pipeline/step-3.R |
| ggspavis | 1.19.1 | 1.21.0 | Bioconductor | pipeline (6) |
| ggtext | 0.2.0 | 0.2.0 | CRAN | pipeline/step-2c.R |
| glue | 1.8.1 | 1.8.1 | CRAN | pipeline (8) |
| gridExtra | 2.3.1 | 2.3.1 | CRAN | R2_trajectory_profiles.R, R4_C1_split.R |
| harmony | — | — | pipeline, run on the server | pipeline/step-13c-bmc.R, pipeline/step-2b.v2.R |
| here | 1.0.2 | 1.0.2 | CRAN | pipeline (9) |
| htmlwidgets | 1.6.4 | 1.6.4 | CRAN | NR1_C3_border_neighbourhood.R |
| igraph | 2.3.4 | 2.3.4 | CRAN | pipeline/step-4.R, pipeline/step-5.R |
| matrixStats | 1.5.0 | 1.5.0 | CRAN | pipeline/step-2c.R |
| MERINGUE | — | — | pipeline, run on the server | pipeline/functions.R, pipeline/step-3.R |
| pals | 1.10 | 1.10 | CRAN | pipeline/functions.R, pipeline/step-2c.R, pipeline/step-5.R |
| patchwork | 1.3.2 | 1.3.2 | CRAN | pipeline (6) |
| pheatmap | 1.0.13 | 1.0.13 | CRAN | pipeline/step-4.R, pipeline/step-5.R |
| plotly | 4.12.1 | 4.12.1 | CRAN | NR1_C3_border_neighbourhood.R |
| purrr | 1.2.2 | 1.2.2 | CRAN | pipeline/step-13c-bmc.R, pipeline/step-2b.v2.R, pipeline/step-2c.R |
| RANN | 2.6.3 | 2.6.3 | CRAN | pipeline/step-1.R, pipeline/step-13c-bmc.R |
| readr | 2.2.0 | 2.2.0 | CRAN | pipeline/step-2b.v2.R |
| reshape2 | 1.4.5 | 1.4.5 | CRAN | pipeline/step-2c.R |
| reticulate | 1.47.0 | 1.47.0 | CRAN | pipeline/step-2c.R |
| RhpcBLASctl | 0.23-42 | 0.23-42 | CRAN | pipeline/step-3.R, pipeline/step-4.R |
| scales | 1.4.0 | 1.4.0 | CRAN | pipeline/functions.R, pipeline/step-1.R, pipeline/step-2c.R |
| scater | 1.41.3 | 1.43.0 | Bioconductor | pipeline (6) |
| sceasy | — | — | pipeline, run on the server | pipeline/step-2c.R |
| scran | 1.41.1 | 1.43.0 | Bioconductor | pipeline (7) |
| scry | — | — | pipeline, run on the server | pipeline (5) |
| scuttle | 1.23.2 | 1.25.0 | Bioconductor | pipeline/step-1.R, pipeline/step-2a.R |
| SingleR | — | — | pipeline, run on the server | pipeline/step-2c.R |
| spacexr | — | — | pipeline, run on the server | pipeline/step-2c.R |
| SPARK | — | — | pipeline, run on the server | pipeline/step-3.R |
| SpatialExperiment | 1.23.0 | 1.25.0 | Bioconductor | NR1_C3_border_neighbourhood.R, NR2_C3_border_layers.R, R2_MT-ND1_trajectory.R, R2_trajectory_genes_supp.R, R2_trajectory_profiles.R, R2_trajectory_screen.R, R3_clusters.R, R4_C1_split.R, R5_differential_expression.R, pipeline (8) |
| stringr | 1.6.0 | 1.6.0 | CRAN | pipeline/step-2c.R |
| tidyr | 1.3.2 | 1.3.2 | CRAN | pipeline (4) |
| VisiumIO | 1.9.5 | 1.11.0 | Bioconductor | pipeline/step-1.R |
| withr | 3.0.3 | 3.0.3 | CRAN | pipeline (5) |
