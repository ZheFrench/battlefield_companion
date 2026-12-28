# battlefield_companion

Scripts used to produce the analyses and figures of the article presenting
[Battlefield](https://bioconductor.org/packages/Battlefield), an R/Bioconductor package to define
and extract spatial spots from specific regions of sequencing-based spatial transcriptomics data
(cluster borders, intra-cluster layers, neighbourhoods and trajectories).

- Package: https://bioconductor.org/packages/Battlefield (source: https://github.com/ZheFrench/Battlefield)
- Processed data: Zenodo, DOI [https://doi.org/10.5281/zenodo.24565700]
- Raw data: GEO, [GSE263920](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263920)

## Contents

```
battlefield_companion/
├── config.example.R      paths to the data, to copy to config.R
├── pipeline/             processing of the Visium samples, from the raw data to the clusters
│   ├── BASH_command.sh   runs the steps below in order
│   ├── step-1.R          spot selection and quality control      -> step1.rds
│   ├── step-2a.R         size factors and log-normalisation      -> step2a-lognorm.rds
│   ├── step-3.R          highly variable genes                   -> step3-top_hvgs_*.tsv
│   ├── step-4.R          dimensionality reduction                -> step4-dimred.rds
│   ├── step-5.R          clustering                              -> step5-clust.rds
│   ├── step-2c.R         cell-type annotation with BisqueRNA     -> step2c-annotated.rds
│   ├── step-13c-bmc.R    (optional) spot selection statistics
│   ├── step-2b.v2.R      (optional) expression of chosen genes
│   ├── functions.R, config.R, config.yml
│   └── META/
│       ├── META.Cutoffs.tsv     per-sample quality-control thresholds and clustering parameters
│       └── META.Annotation.txt  cell-type marker genes used by BisqueRNA
└── scripts/              Battlefield analyses and figures of the article
```

| Script | Sample | Battlefield functions | Input |
|---|---|---|---|
| `scripts/NR1_C3_border_neighbourhood.R` | GSM8207499_NR1, cluster C3 | `select_border_spots()`, `split_clusters()`, `get_neighborhood_spots()` | `step2c-annotated.rds` |
| `scripts/NR2_C3_border_layers.R` | GSM8207500_NR2, cluster C3 | `select_border_spots()`, `split_clusters()`, `clean_orphans()`, `create_cluster_layers()`, `get_neighborhood_spots()` | `step5-clust.rds` |
| `scripts/R2_MT-ND1_trajectory.R` | GSM8207503_R2 | `build_similar_trajectories()` | `step5-clust.rds` |
| `scripts/R2_trajectory_screen.R` | GSM8207503_R2, all detected genes | `build_similar_trajectories()`, `add_trajectories_to_spe()`, `compare_gene_trends()` | `step5-clust.rds` |
| `scripts/R2_trajectory_profiles.R` | GSM8207503_R2, three genes chosen from the screen | `build_similar_trajectories()`, `add_trajectories_to_spe()` | `step5-clust.rds`, screen table |
| `scripts/R3_clusters.R` | GSM8207504_R3 | `select_border_spots()`, `clean_orphans()`, `split_clusters()` | `step5-clust.rds` |
| `scripts/R4_C1_split.R` | GSM8207505_R4, cluster C1 | `clean_orphans()`, `split_clusters()`, `add_split_to_spe()`, `select_border_spots()`, `get_neighborhood_spots()` | `step5-clust.rds` |
| `scripts/R5_trajectory_bumps.R` | GSM8207506_R5, clusters C1 (tumour) and C2 (stroma) | `clean_orphans()`, `create_cluster_layers()`, `build_similar_trajectories()`, `find_gene_bumps()` | `step5-clust.rds` |
| `scripts/R5_bump_controls.R` | GSM8207506_R5, controls of the bump genes: trajectory S along C2, and DCN, COL6A1 along T1 and T2 | `clean_orphans()`, `create_cluster_layers()`, `build_similar_trajectories()`, `find_gene_bumps()` | `step5-clust.rds` |
| `scripts/R5_differential_expression.R` | GSM8207506_R5, clusters C1 (tumour) and C2 (stroma) | `build_all_borders()`, then edgeR on all spots or on border spots only | `step5-clust.rds` |
| `scripts/semla_border_comparison.R` | the six samples above, all clusters | `select_border_spots()`, compared with semla `RegionNeighbors()` (inner, outer, inner and outer, directed pairs) | `step5-clust.rds` |
| `scripts/VisiumHD_colon.R` | Visium HD colorectal cancer, 8 µm bins (de Oliveira et al. 2025, patient P2), RCTD labels grouped into classes | `get_neighborhood_params()`, `clean_orphans()`, `select_border_spots()`, `select_core_spots()`, `create_cluster_layers()`, `build_one_trajectory()` | OSTA.data (see below) |

Each script writes one PNG image per figure panel in `figures/<sample>/`. Exceptions:
`R2_trajectory_screen.R` writes the screen table read by `R2_trajectory_profiles.R`, and
`R5_differential_expression.R` writes the two edgeR tables distributed on Zenodo, and `VisiumHD_colon.R` also
writes the assembled figure (`VisiumHD_colon.pdf`), `R5_bump_controls.R` writes the bump test results of
the genes shown (`figures/R5_bump_controls/R5_bump_controls.tsv`), and `semla_border_comparison.R` writes one table
(`figures/semla_comparison/semla_vs_battlefield.tsv`). `figures/` is not versioned.

## Requirements

- R (>= 4.6) and Bioconductor (>= 3.24)
- Battlefield (>= 1.3.2, Bioconductor devel):
  ```r
  if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("Battlefield")
  ```
- Scripts: SpatialExperiment, ggplot2, gridExtra, edgeR; for `VisiumHD_colon.R`, also OSTA.data,
  DropletUtils, scuttle, jsonlite and patchwork; for `semla_border_comparison.R`, semla (GitHub,
  `remotes::install_github("ludvigla/semla")`, tested with 1.4.2 under R 4.6). Tested versions of all packages:
  `environment/README.md`.
- Pipeline: in addition, VisiumIO, scuttle, scran, scater, scry, bluster, BiocParallel, future,
  furrr, data.table, dplyr, glue, config, here, fs, ggspavis, patchwork and BisqueRNA (step-2c).

## Reproducing the figures from the Zenodo data

1. Download the Zenodo archive and copy each folder `samples/<sample>/` (`step1.rds`,
   `step5-clust.rds`) to `pipeline/res_META/<sample>/`.
2. Copy `config.example.R` to `config.R` (the default paths match step 1).
3. NR1 only: add the cell-type annotation with step-2c, which writes
   `pipeline/res_META/GSM8207499_NR1/step2c-annotated.rds` (requires BisqueRNA):
   ```bash
   cd pipeline
   Rscript step-2c.R 1 1 1 "cell.type" "cluster"   # row 1 of META.Cutoffs.tsv = GSM8207499_NR1
   cd ..
   ```
4. Run the scripts from the repository root:
   ```bash
   Rscript scripts/NR1_C3_border_neighbourhood.R
   Rscript scripts/NR2_C3_border_layers.R
   Rscript scripts/R2_MT-ND1_trajectory.R
   Rscript scripts/R2_trajectory_screen.R      # before R2_trajectory_profiles.R
   Rscript scripts/R2_trajectory_profiles.R
   Rscript scripts/R3_clusters.R
   Rscript scripts/R4_C1_split.R
   Rscript scripts/R5_trajectory_bumps.R
   Rscript scripts/R5_bump_controls.R
   Rscript scripts/R5_differential_expression.R
   Rscript scripts/semla_border_comparison.R   # optional argument: folder of the samples
   ```

## Visium HD example (`scripts/VisiumHD_colon.R`)

This script does not use the Zenodo data. It uses the Visium HD human colorectal cancer dataset of
de Oliveira et al. (2025, patient P2), distributed by 10x Genomics
(https://www.10xgenomics.com/products/visium-hd-spatial-gene-expression/dataset-human-crc), as prepared
for the OSTA book (https://bioconductor.org/books/release/OSTA/pages/bkg-example-datasets.html, files on
https://osf.io/5n4q3). On the first run, the script downloads it with
`OSTA.data::OSTA.data_load("VisiumHD_HumanColon_Oliveira")` (about 900 MB, cached by BiocFileCache) and
unzips it to `data/VisiumHD_HumanColon_Oliveira/` (not versioned). Reading `tissue_positions.parquet` requires
arrow or nanoparquet; without them, a `tissue_positions.csv.gz` file placed next to it is read instead.
```bash
Rscript scripts/VisiumHD_colon.R
```

## Processing the samples again from the raw data (GEO)

1. Download the Space Ranger outputs of the samples from GEO (GSE263920) and place them in
   `pipeline/META/<sample>/outs/` (`filtered_feature_bc_matrix/` and `spatial/`).
2. Run the pipeline from `pipeline/`; `<start>` and `<end>` are rows of `META/META.Cutoffs.tsv`
   (1 = GSM8207499_NR1 ... 8 = GSM8207506_R5), processed in parallel (one worker per sample):
   ```bash
   cd pipeline
   bash BASH_command.sh 1 8
   ```
   The objects are written to `pipeline/res_META/<sample>/`.

Each step can also be run alone, for example `Rscript step-1.R 8 8 1` for GSM8207506_R5 only
(arguments: first row, last row, number of workers).

## Notes

- `semla_border_comparison.R`: semla multiplies a user-supplied `maxDist` by 1.2
  (`GetSpatialNetwork()`, semla 1.4.2); the script gives semla the Battlefield threshold divided by 1.2,
  so that both tools use the same distance.

- `estimate_spot_spacing()`, also called by `build_similar_trajectories()`, draws 1,000 random
  spots; the scripts set `set.seed(2026)` so that the selected spots are reproducible.
- [Results may vary slightly with the versions of the packages used (for example edgeR) between
  the initial figures and the revisions.]
