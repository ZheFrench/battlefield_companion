# Border spots selected by Battlefield and by semla (RegionNeighbors), on the
# six samples of the article (reviewer, point 5).
# Both tools use the k nearest neighbours of each spot (self excluded), kept
# when closer than a maximal distance. They are run with the same k and the
# same distance, for every cluster, in the three modes:
#   semla inner / outer / inner_outer  vs  union over the other clusters of
#   Battlefield select_border_spots() inner / outer / both
# and for every directed pair A -> B:
#   Battlefield select_border_spots(A, B, "inner")  vs  semla inner(A) ∩ outer(B)
# Two distances: semla default (1.2 x the smallest nearest-neighbour distance,
# times 1.2 again inside semla) and 1.5 x the spot spacing
# (estimate_spot_spacing()), as in the other scripts.
# semla's spatial network is built with GetSpatialNetwork() on the spot
# coordinates (no Seurat object needed).
# Writes figures/semla_comparison/semla_vs_battlefield.tsv (one row per
# sample, setting, cluster or pair, and mode) and prints a summary.
# Input: step5-clust.rds of each sample (clusters only, so also for NR1), in
# <samples_dir>/<sample>/, by default pipeline/res_META (Zenodo layout).
# Requires Battlefield >= 1.3.1 and semla (GitHub ludvigla/semla). Run from the
# repository root:
#   Rscript scripts/semla_border_comparison.R [samples_dir]
suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(Battlefield)
    library(semla)
})
set.seed(2026)   # estimate_spot_spacing() draws random spots

out_dir <- file.path("figures", "semla_comparison")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
k <- 6
args <- commandArgs(TRUE)
samples_dir <- if (length(args)) args[1] else file.path("pipeline", "res_META")
ids <- c(NR1 = "GSM8207499_NR1", NR2 = "GSM8207500_NR2", R2 = "GSM8207503_R2",
         R3 = "GSM8207504_R3", R4 = "GSM8207505_R4", R5 = "GSM8207506_R5")
samples <- setNames(file.path(samples_dir, ids, "step5-clust.rds"), names(ids))
stopifnot(file.exists(samples))

jaccard <- function(a, b) if (length(union(a, b)) == 0) NA else
    length(intersect(a, b)) / length(union(a, b))
row <- function(...) data.frame(..., stringsAsFactors = FALSE)

res <- list()
for (s in names(samples)) {
    spe <- readRDS(samples[[s]])
    # semla does not accept blank spaces in labels: Battlefield is given the same labels
    df <- data.frame(spot_id = colnames(spe),
                     x = spatialCoords(spe)[, 1], y = spatialCoords(spe)[, 2],
                     cluster = gsub(" ", "_", as.character(spe$cluster)))
    cls <- sort(unique(df$cluster))
    xys <- data.frame(barcode = df$spot_id, x = df$x, y = df$y, sampleID = 1)
    nn1 <- min(RANN::nn2(as.matrix(df[, c("x", "y")]), k = 2)$nn.dists[, 2])
    settings <- c(semla_default = 1.44 * nn1, spacing_1.5 = 1.5 * estimate_spot_spacing(df))
    for (st in names(settings)) {
        md <- settings[[st]]
        # semla multiplies maxDist by 1.2, also when it is given
        # ((maxDist %||% default) * 1.2 in GetSpatialNetwork.default):
        # md / 1.2 gives the same threshold as Battlefield
        net <- GetSpatialNetwork(xys, nNeighbors = k, maxDist = md / 1.2)
        stopifnot(max(net[[1]]$distance) <= md)
        sem <- function(c, mode) {
            sp <- df$spot_id[df$cluster == c]
            suppressWarnings(RegionNeighbors(net, spots = sp, mode = mode))
        }
        bf <- function(c, i, mode) unique(select_border_spots(df, cluster = c, interface = i,
            mode = mode, k = k, max_dist = md)$spot_id)
        for (c in cls) {
            others <- setdiff(cls, c)
            for (m in list(c("inner", "inner"), c("outer", "outer"), c("both", "inner_outer"))) {
                b <- unique(unlist(lapply(others, bf, c = c, mode = m[1])))
                se <- sem(c, m[2])
                res[[length(res) + 1]] <- row(sample = s, setting = st, max_dist = md,
                    comparison = "cluster", region = c, mode = m[1],
                    n_battlefield = length(b), n_semla = length(se),
                    n_common = length(intersect(b, se)), jaccard = jaccard(b, se))
            }
            inner_c <- sem(c, "inner")
            for (i in others) {
                b <- bf(c, i, "inner")
                se <- intersect(inner_c, sem(i, "outer"))
                res[[length(res) + 1]] <- row(sample = s, setting = st, max_dist = md,
                    comparison = "pair", region = paste0(c, "->", i), mode = "inner",
                    n_battlefield = length(b), n_semla = length(se),
                    n_common = length(intersect(b, se)), jaccard = jaccard(b, se))
            }
        }
    }
    cat(s, "done\n")
}
res <- do.call(rbind, res)
write.table(res, file.path(out_dir, "semla_vs_battlefield.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)

# Summary: comparisons with at least one border spot
r <- res[res$n_battlefield + res$n_semla > 0, ]
r$identical <- r$n_battlefield == r$n_semla & r$n_common == r$n_battlefield
summ <- aggregate(cbind(n = 1, identical, spots_battlefield = n_battlefield,
                        spots_semla = n_semla, common = n_common) ~ setting + comparison + mode,
                  data = r, FUN = sum)
summ$min_jaccard <- aggregate(jaccard ~ setting + comparison + mode, data = r, FUN = min)$jaccard
print(summ, row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
