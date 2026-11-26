#!/usr/bin/env bash
# Processing of the Visium samples of GSE263920 (from the Space Ranger outputs on GEO).
# Usage: bash BASH_command.sh <start> <end>
#   <start> <end>: rows of META/META.Cutoffs.tsv (1 = GSM8207499_NR1 ... 8 = GSM8207506_R5)
# Raw data: META/<sample>/outs/ (filtered_feature_bc_matrix/ and spatial/), from GEO.
set -e

if [ "$#" -ne 2 ]; then
  echo "Usage: $0 <start> <end>"
  exit 1
fi
start=$1
end=$2
cores=$((end - start + 1))   # one worker per sample

# Spot selection and quality control -> step1.rds
Rscript step-1.R $start $end $cores
# (optional) spot selection statistics
#Rscript step-13c-bmc.R $start $end $cores

# Size factors and log-normalisation -> step2a-lognorm.rds
Rscript step-2a.R $start $end $cores
# (optional) expression of chosen genes
#Rscript step-2b.v2.R $start $end $cores "EPCAM" "" 0.98

# Highly variable genes -> step3-top_hvgs_*.tsv
Rscript step-3.R $start $end $cores

# Dimensionality reduction -> step4-dimred.rds
Rscript step-4.R $start $end $cores

# Clustering -> step5-clust.rds (column "cluster")
Rscript step-5.R $start $end $cores "cluster"

# Cell-type annotation with BisqueRNA -> step2c-annotated.rds (column "cell.type")
Rscript step-2c.R $start $end $cores "cell.type" "cluster"
