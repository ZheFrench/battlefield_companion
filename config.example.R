# Copy to config.R (not versioned) and adapt the paths if needed.
# By default:
#   - the processed objects from Zenodo (samples/<sample>/) are placed in
#     pipeline/res_META/<sample>/, where the pipeline also writes;
#   - the raw data from GEO (Space Ranger outputs) are in pipeline/META/<sample>/outs/.
res <- "pipeline/res_META"

# NR1: cell types are added by step-2c (BisqueRNA) to step5-clust.rds, see README
nr1_rds   <- file.path(res, "GSM8207499_NR1", "step2c-annotated.rds")
nr2_rds   <- file.path(res, "GSM8207500_NR2", "step5-clust.rds")
r2_rds    <- file.path(res, "GSM8207503_R2", "step5-clust.rds")
r3_rds    <- file.path(res, "GSM8207504_R3", "step5-clust.rds")
r4_rds    <- file.path(res, "GSM8207505_R4", "step5-clust.rds")
r5_rds    <- file.path(res, "GSM8207506_R5", "step5-clust.rds")
