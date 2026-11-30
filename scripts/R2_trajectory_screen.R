# R2 (GSM8207503): genome-wide screen of the genes along the diagonal trajectory
# (same 240 spots as scripts/R2_MT-ND1_trajectory.R), to choose the genes shown in
# figures/R2_trajectory/ (top increasing and top decreasing).
# All genes detected (logcounts > 0) in at least 30% of the trajectory spots are
# tested in one call of compare_gene_trends() (reference MT-ND1), so the
# Benjamini-Hochberg adjustment covers every screened gene: no background draw
# is needed (n_background = 0) and the result does not depend on a seed.
# Writes figures/R2_trajectory/screen/R2_trajectory_screen.tsv.
# Requires Battlefield >= 1.3.2. Run from the repository root:
#   Rscript scripts/R2_trajectory_screen.R
suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(Battlefield)
})
source("config.R")
# estimate_spot_spacing(), also called inside build_similar_trajectories(),
# draws 1000 random spots: fix the seed so that the spots are reproducible
set.seed(2026)

reference <- "MT-ND1"
min_detected <- 0.3
out_dir <- file.path("figures", "R2_trajectory", "screen")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

spe <- readRDS(r2_rds)
sym <- rowData(spe)$Symbol
df <- data.frame(spot_id = colnames(spe), x = spatialCoords(spe)[, 1],
                 y = spatialCoords(spe)[, 2], cluster = as.character(spe$cluster))
um <- cbind(spe$array_col * 50, spe$array_row * 100 * sqrt(3) / 2)
M <- rbind(coef(lm(df$x ~ um))[2:3], coef(lm(df$y ~ um))[2:3])
px_um <- sqrt(abs(det(M)))
pitch <- 100 * px_um
u <- (df$x - min(df$x)) / pitch
v <- (max(df$y) - df$y) / pitch
i <- c(which.min(u + v), which.max(u + v))
A <- df[i[1], c("x", "y")]
B <- df[i[2], c("x", "y")]
len_px <- sqrt(sum((B - A)^2))
traj <- as.data.frame(build_similar_trajectories(df, A, B,
    top_n = ceiling(len_px / pitch) + 1, n_extra = 1, side = "both",
    lane_width_factor = 2.5))
stopifnot(nrow(traj) == 240)
spe <- add_trajectories_to_spe(spe, trajectory = traj)

# Genes detected in >= 30% of the trajectory spots, with a unique symbol
m <- match(traj$spot_id, colnames(spe))
L <- as.matrix(logcounts(spe)[, m])
dup <- sym[duplicated(sym)]
keep <- rowMeans(L > 0) >= min_detected & !is.na(sym) & !(sym %in% dup)
genes <- setdiff(sym[keep], reference)
res <- compare_gene_trends(spe, genes = genes, reference = reference,
                           feature_names = "Symbol", min_detected = min_detected,
                           n_background = 0, n_cores = 4)
write.table(res, file.path(out_dir, "R2_trajectory_screen.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
