# R2 (GSM8207503): MT-ND1 along a diagonal trajectory across the tissue.
# One image per panel in figures/R2_MT-ND1/, the figure legend (legend.md) and
# the mean curve (B_mean_curve.tsv).
#   A. MT-ND1 expression on the slide, with the three parallel lines of the
#      trajectory (build_similar_trajectories)
#   B. mean curve of MT-ND1 along the trajectory, with its 95% confidence band
# Reproduces proposal Q3 of the server script stepBattlefield-diagonal-extended.R
# (res_META/stepBattlefield/diagonal/final/GSM8207503_R2-MT-ND1-Q3-*).
# Requires Battlefield >= 1.3.1. Run from the repository root:
#   Rscript scripts/R2_MT-ND1_trajectory.R
suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(Battlefield)
    library(ggplot2)
})
source("config.R")
# estimate_spot_spacing(), also called inside build_similar_trajectories(),
# draws 1000 random spots: fix the seed so that the spots are reproducible
set.seed(2026)

# ---- Parameters ----------------------------------------------------------------
gene <- "MT-ND1"
n_extra <- 1               # one line on each side of the main line
lane_width_factor <- 2.5   # distance between lines, in spot spacings
span <- 0.8                # loess span of the mean curve
pt <- 2.5                  # spot size on a 2000 x 2000 px image
out_dir <- file.path("figures", "R2_MT-ND1")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# Trajectory colour (curve, outline of the trajectory spots): hot pink,
# visible on the viridis scale
traj_colour <- "#FF1493"

# ---- Data ------------------------------------------------------------------------
spe <- readRDS(r2_rds)
g <- which(rowData(spe)$Symbol == gene)
stopifnot(length(g) == 1)
df <- data.frame(spot_id = colnames(spe),
                 x = spatialCoords(spe)[, 1], y = spatialCoords(spe)[, 2],
                 cluster = as.character(spe$cluster),
                 expr = as.numeric(logcounts(spe)[g, ]))

# Pixels per µm, from the Visium array: columns 50 µm apart, rows 100 * sqrt(3) / 2 µm
um <- cbind(spe$array_col * 50, spe$array_row * 100 * sqrt(3) / 2)
M <- rbind(coef(lm(df$x ~ um))[2:3], coef(lm(df$y ~ um))[2:3])
px_um <- sqrt(abs(det(M)))
pitch <- 100 * px_um       # 100 µm between neighbouring spots, in px

# ---- Trajectory ----------------------------------------------------------------------
# From the bottom-left spot to the top-right spot of the tissue
u <- (df$x - min(df$x)) / pitch
v <- (max(df$y) - df$y) / pitch
i <- c(which.min(u + v), which.max(u + v))
A <- df[i[1], c("x", "y")]
B <- df[i[2], c("x", "y")]
len_px <- sqrt(sum((B - A)^2))
traj <- as.data.frame(build_similar_trajectories(df, A, B,
    top_n = ceiling(len_px / pitch) + 1, n_extra = n_extra, side = "both",
    lane_width_factor = lane_width_factor))
traj$distance_um <- traj$pos_on_seg * len_px / px_um
# Expression scaled 0-1 over the spots of the three lines
traj$expr_0_1 <- (traj$expr - min(traj$expr)) / diff(range(traj$expr))

# Mean curve: loess on the pooled spots of the three lines, pointwise 95% CI
fit <- loess(expr_0_1 ~ distance_um, traj, span = span)
curve <- data.frame(distance_um = seq(min(traj$distance_um), max(traj$distance_um),
                                      length.out = 200))
q <- predict(fit, curve, se = TRUE)
z <- qt(0.975, q$df)
curve$mean <- q$fit
curve$lo <- q$fit - z * q$se.fit
curve$hi <- q$fit + z * q$se.fit
write.table(curve, file.path(out_dir, "B_mean_curve.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)

# ---- A. Expression map and trajectory ------------------------------------------------
df$cap <- pmin(df$expr, quantile(df$expr, 0.98))
p <- ggplot(df, aes(x, y)) +
    geom_point(aes(fill = cap), shape = 21, colour = "white", stroke = 0.2, size = pt) +
    geom_point(data = traj, shape = 1, colour = traj_colour, stroke = 0.8, size = pt) +
    scale_fill_viridis_c(name = paste0(gene, "\n(logcounts)")) +
    scale_y_reverse() + coord_equal() + theme_minimal() +
    theme(axis.text = element_blank(), axis.title = element_blank(),
          text = element_text(size = 12, face = "bold"),
          plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
          legend.title = element_text(size = 16),
          legend.text = element_text(size = 15),
          legend.key.height = unit(12, "mm"), legend.key.width = unit(6, "mm")) +
    labs(title = sprintf("%s along the trajectory", gene))
ggsave(file.path(out_dir, "A_trajectory_map.png"), p, width = 2000, height = 2000,
       units = "px", dpi = 300, bg = "white")

# ---- B. Mean curve -------------------------------------------------------------------
p <- ggplot(curve, aes(distance_um, mean)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = traj_colour, alpha = 0.2) +
    geom_line(colour = traj_colour, linewidth = 1.3) +
    scale_x_continuous(breaks = seq(0, 10000, 2000)) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = NULL, y = gene) +
    # Size and text of the barplots, larger; distance (µm) in the legend
    theme_minimal(base_size = 11) +
    theme(plot.margin = margin(5, 14, 5, 5),
          axis.title = element_text(size = 15),
          axis.text = element_text(size = 14, colour = "grey15"),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          panel.grid.minor = element_blank())
ggsave(file.path(out_dir, "B_mean_curve.png"), p, width = 3.2, height = 2.3, dpi = 300,
       bg = "white")

# ---- Legend --------------------------------------------------------------------------
n_line <- table(traj$trajectory_id)
legend <- c(
    sprintf("# R2 (GSM8207503): %s along a diagonal trajectory", gene),
    "",
    "Panels: A_trajectory_map.png, B_mean_curve.png.",
    "",
    sprintf(paste("Battlefield %s. Distances in µm from the Visium array (100 µm between neighbouring spots;",
                  "%.2f px per µm)."), packageVersion("Battlefield"), px_um),
    "",
    sprintf(paste("**(A)** %s expression (logcounts, colour scale capped at the 98th percentile) on sample R2. A",
                  "trajectory runs from the bottom-left to the top-right spot of the tissue (%.0f µm).",
                  "`build_similar_trajectories()` selects the spots along the main line and along one parallel line",
                  "on each side, %.1f spot spacings apart (circled in pink, as the curve in B; %d spots: %s)."),
            gene, len_px / px_um, lane_width_factor, nrow(traj),
            paste(sprintf("%s %d", names(n_line), as.integer(n_line)), collapse = ", ")),
    "",
    sprintf(paste("**(B)** Mean curve of %s along the trajectory. Expression is scaled 0-1 (min-max over the spots",
                  "of the three lines) and plotted against the distance from the start of the trajectory (x axis, µm), after",
                  "projection of each spot on the main line. The curve is a loess fit (span %.1f) on the pooled",
                  "spots of the three lines; the band is the pointwise 95%% confidence interval (neighbouring spots",
                  "are not independent, so it is probably too narrow). The curve goes from %.2f at the start to",
                  "%.2f at the end."),
            gene, span, curve$mean[1], curve$mean[nrow(curve)]))
writeLines(legend, file.path(out_dir, "legend.md"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat(sprintf("%.0f um, %d spots, curve %.2f -> %.2f\n", len_px / px_um, nrow(traj),
            curve$mean[1], curve$mean[nrow(curve)]))
cat(df$spot_id[i], "\n")
