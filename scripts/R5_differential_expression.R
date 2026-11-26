# R5 (GSM8207506): differential gene expression between the tumour cluster (C1)
# and the stromal cluster (C2), with edgeR (quasi-likelihood), using
#   1. all spots of the two clusters;
#   2. only the spots at the border between the two clusters, selected with
#      Battlefield (inner border of each cluster facing the other).
# Cleaned version of the scripts step-8.R and step-8-border.R: it starts from
# step5-clust.rds instead of an intermediate object. Writes in
# figures/R5_differential_expression/ the two tables distributed on Zenodo
# (same content; C1 = cluster1, C2 = cluster2 in the file names).
# Requires Battlefield >= 1.3.1. Run from the repository root:
#   Rscript scripts/R5_differential_expression.R
suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(Battlefield)
    library(edgeR)
})
source("config.R")
set.seed(2026)

out_dir <- file.path("figures", "R5_differential_expression")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

spe <- readRDS(r5_rds)
stopifnot(setequal(unique(spe$cluster), c("C1", "C2")))

# Border spots: spots of each cluster that have a spot of the other cluster
# among their 6 nearest neighbours, within 60 px (direct neighbours)
df <- data.frame(spot_id = colnames(spe),
                 x = spatialCoords(spe)[, 1], y = spatialCoords(spe)[, 2],
                 cluster = as.character(spe$cluster))
borders <- build_all_borders(df, max_dist = 60, k = 6, mode = "inner")
border_ids <- unique(borders$spot_id)

# edgeR quasi-likelihood test, C1 versus C2 (logFC > 0: higher in C1)
dge_c1_vs_c2 <- function(spe) {
    spe <- spe[!duplicated(rowData(spe)$Symbol), ]   # one row per gene symbol
    clusters <- factor(spe$cluster)
    design <- model.matrix(~0 + clusters)
    colnames(design) <- levels(clusters)
    # As scran::convertTo(type = "edgeR"), now defunct: counts, gene annotation,
    # and normalisation factors derived from the size factors
    y <- DGEList(counts(spe), genes = as.data.frame(rowData(spe))[, c("ID", "Symbol")])
    nf <- log(sizeFactors(spe) / y$samples$lib.size)
    y$samples$norm.factors <- exp(nf - mean(nf))
    y <- estimateDisp(y, design, robust = TRUE)
    fit <- glmQLFit(y, design, robust = TRUE)
    res <- topTags(glmQLFTest(fit, contrast = makeContrasts(C1 - C2, levels = design)),
                   n = nrow(y))$table
    res[, intersect(c("ID", "Symbol", "logFC", "logCPM", "PValue", "FDR"), colnames(res))]
}

whole <- dge_c1_vs_c2(spe)
border <- dge_c1_vs_c2(spe[, border_ids])
write.table(whole, file.path(out_dir, "R5_DGE_whole_clusters_cluster1_vs_cluster2_edgeR.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(border, file.path(out_dir, "R5_DGE_border_cluster1_vs_cluster2_edgeR.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

n_sig <- function(r) c(up = sum(r$FDR < 0.05 & r$logFC > 1.25),
                       down = sum(r$FDR < 0.05 & r$logFC < -1.25))
cat(sprintf("Border spots: %d (C1 %d, C2 %d)\n", length(border_ids),
            sum(df$cluster[df$spot_id %in% border_ids] == "C1"),
            sum(df$cluster[df$spot_id %in% border_ids] == "C2")))
cat("Whole clusters, |logFC| > 1.25 and FDR < 0.05:", n_sig(whole), "\n")
cat("Border only,    |logFC| > 1.25 and FDR < 0.05:", n_sig(border), "\n")
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
