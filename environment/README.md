# Software environment

The R scripts of this repository were tested in the two environments below. The table lists the R packages
they call directly, with the installed versions.

- **R 4.6.1, Bioconductor 3.24**: conda environment `conda_bioc-devel_R-4.6.yml` (R, compilers and system
  libraries from conda-forge); R packages installed with BiocManager.
- **R 4.7.0 devel (2026-11-25), Bioconductor 3.25**: installed with rig; R packages installed with BiocManager.

`export_packages.R` lists these packages with their installed versions in a TSV file, one per environment
(`R-4.6_Bioc-3.24_packages.tsv`, `R-4.7_Bioc-3.25_packages.tsv`).

| Package | R 4.6 / Bioc 3.24 | R 4.7 / Bioc 3.25 |
|---|---|---|
| Battlefield | 1.3.2 | 1.3.2 |
| Biobase | 2.73.2 | 2.75.0 |
| BiocParallel | 1.47.0 | 1.49.0 |
| BisqueRNA | 1.0.5 | not installed |
| bluster | 1.23.1 | 1.25.0 |
| circlize | 0.4.18 | 0.4.18 |
| colorspace | 2.1-4 | 2.1-4 |
| ComplexHeatmap | 2.29.0 | 2.31.0 |
| data.table | 1.18.6.1 | 1.18.6.1 |
| doParallel | 1.0.17 | 1.0.17 |
| dplyr | 1.2.1 | 1.2.1 |
| DropletUtils | 1.33.2 | 1.35.0 |
| edgeR | 4.99.16 | 5.1.0 |
| escheR | 1.13.0 | 1.15.0 |
| forcats | 1.0.1 | 1.0.1 |
| fs | 2.1.0 | 2.1.0 |
| furrr | 0.4.0 | 0.4.0 |
| ggplot2 | 4.0.4 | 4.0.4 |
| ggpubr | 1.0.0 | 1.0.0 |
| ggrepel | 0.9.8 | 0.9.8 |
| ggspavis | 1.19.1 | 1.21.0 |
| ggtext | 0.2.0 | 0.2.0 |
| glue | 1.8.1 | 1.8.1 |
| gridExtra | 2.3.1 | 2.3.1 |
| here | 1.0.2 | 1.0.2 |
| igraph | 2.3.4 | 2.3.4 |
| jsonlite | 2.0.0 | 2.0.0 |
| matrixStats | 1.5.0 | 1.5.0 |
| OSTA.data | 1.5.0 | 1.7.0 |
| pals | 1.10 | 1.10 |
| patchwork | 1.3.2 | 1.3.2 |
| pheatmap | 1.0.13 | 1.0.13 |
| purrr | 1.2.2 | 1.2.2 |
| RANN | 2.6.3 | 2.6.3 |
| readr | 2.2.0 | 2.2.0 |
| reshape2 | 1.4.5 | 1.4.5 |
| reticulate | 1.47.0 | 1.47.0 |
| RhpcBLASctl | 0.23-42 | 0.23-42 |
| scales | 1.4.0 | 1.4.0 |
| scater | 1.41.3 | 1.43.0 |
| scran | 1.41.1 | 1.43.0 |
| scuttle | 1.23.2 | 1.25.0 |
| semla | 1.4.2 | not installed |
| SpatialExperiment | 1.23.0 | 1.25.0 |
| stringr | 1.6.0 | 1.6.0 |
| tidyr | 1.3.2 | 1.3.2 |
| VisiumIO | 1.9.5 | 1.11.0 |
| withr | 3.0.3 | 3.0.3 |
