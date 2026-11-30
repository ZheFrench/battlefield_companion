# R2 (GSM8207503): three expression profiles along the same diagonal trajectory.
#   down, up : the significant genes (FDR < 0.05) with the largest decreasing and
#              increasing slope in the screen of scripts/R2_trajectory_screen.R
#              (run it first): MT-ND3 and S100A2
#   flat     : EPCAM (control gene)
# One image per panel in figures/R2_trajectory/:
#   a_map_<gene>.png    expression map with the trajectory spots circled in pink
#                       (build_similar_trajectories)
#   b_colData_table.png a few rows of colData(spe) after add_trajectories_to_spe(),
#                       spots on the trajectory only (trajectory_id not NA)
#   c_curve_<gene>.png  mean curve along the trajectory, 95% confidence band, with
#                       r_curve and FDR from the screen (compare_gene_trends,
#                       reference MT-ND1)
# Same trajectory and parameters as scripts/R2_MT-ND1_trajectory.R.
# Requires Battlefield >= 1.3.2. Run from the repository root:
#   Rscript scripts/R2_trajectory_profiles.R
suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(Battlefield)
    library(ggplot2)
    library(gridExtra)
})
source("config.R")
# estimate_spot_spacing(), also called inside build_similar_trajectories(),
# draws 1000 random spots: fix the seed so that the spots are reproducible
set.seed(2026)

# ---- Parameters ----------------------------------------------------------------
reference <- "MT-ND1"
flat_gene <- "EPCAM"
fdr_cutoff <- 0.05
screen_file <- file.path("figures", "R2_trajectory", "screen", "R2_trajectory_screen.tsv")
n_extra <- 1
lane_width_factor <- 2.5
span <- 0.8
pt <- 2.5
traj_colour <- "#FF1493"
out_dir <- file.path("figures", "R2_trajectory")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Genes, from the screen ------------------------------------------------------------
stopifnot(file.exists(screen_file))   # run scripts/R2_trajectory_screen.R first
screen <- read.delim(screen_file)
tested <- screen[screen$status == "tested", ]
sig_dec <- tested[tested$fdr_down < fdr_cutoff, ]
sig_inc <- tested[tested$fdr_up < fdr_cutoff, ]
genes <- c(down = sig_dec$gene[which.min(sig_dec$slope)], flat = flat_gene,
           up = sig_inc$gene[which.max(sig_inc$slope)])

# ---- Data and trajectory --------------------------------------------------------------
spe <- readRDS(r2_rds)
sym <- rowData(spe)$Symbol
stopifnot(all(genes %in% sym), !anyDuplicated(sym[sym %in% genes]))
df <- data.frame(spot_id = colnames(spe),
                 x = spatialCoords(spe)[, 1], y = spatialCoords(spe)[, 2],
                 cluster = as.character(spe$cluster))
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
    top_n = ceiling(len_px / pitch) + 1, n_extra = n_extra, side = "both",
    lane_width_factor = lane_width_factor))
traj$distance_um <- traj$pos_on_seg * len_px / px_um
stopifnot(nrow(traj) == 240)   # same spots as the main figure

# ---- Trajectories stored in the object -------------------------------------------------
spe <- add_trajectories_to_spe(spe, trajectory = traj)
cd <- as.data.frame(colData(spe))
cols <- c("cluster", "trajectory_id", "offset", "pos_on_seg", "dist_to_seg")
on_traj <- cd[!is.na(cd$trajectory_id), cols]
on_traj <- on_traj[order(on_traj$trajectory_id, on_traj$pos_on_seg), ]

# A few rows: start, middle and end of each line, plus "..." between lines
pick <- function(d) d[unique(round(c(1, nrow(d) / 2, nrow(d)))), ]
lines_order <- c("left_1", "main", "right_1")
shown <- lapply(lines_order, function(l) pick(on_traj[on_traj$trajectory_id == l, ]))
fmt <- function(d) data.frame(spot = rownames(d), cluster = d$cluster,
                              trajectory_id = d$trajectory_id,
                              offset = sprintf("%.1f", d$offset),
                              pos_on_seg = sprintf("%.3f", d$pos_on_seg),
                              dist_to_seg = sprintf("%.1f", d$dist_to_seg))
dots <- as.data.frame(as.list(setNames(rep("...", 6), names(fmt(on_traj[1, ])))))
tab <- do.call(rbind, lapply(shown, function(s) rbind(fmt(s), dots)))
# Colours: header grey; spot and cluster (already in colData) cornsilk; the four
# columns added by add_trajectories_to_spe() light pink (as the trajectory);
# "..." rows white. Cells are filled column by column.
col_fill <- c("#FFF8DC", "#FFF8DC", rep("#FFD6EB", 4))
cell_fill <- outer(tab$trajectory_id == "...", col_fill,
                   function(dots, fill) ifelse(dots, "white", fill))
head_fill <- "grey35"
th <- ttheme_default(base_size = 16,
    core = list(bg_params = list(fill = as.vector(cell_fill), col = "white", lwd = 2),
                fg_params = list(hjust = 1, x = 0.94, fontfamily = "mono",
                                 col = ifelse(tab$trajectory_id == "...", "grey45", "grey10"))),
    colhead = list(bg_params = list(fill = head_fill, col = "white", lwd = 2),
                   fg_params = list(fontface = "bold", col = "white", hjust = 1, x = 0.94)))
g <- tableGrob(tab, rows = NULL, theme = th)
g$widths <- g$widths + unit(2, "mm")
w <- grid::convertWidth(sum(g$widths), "in", valueOnly = TRUE) + 0.3
h <- grid::convertHeight(sum(g$heights), "in", valueOnly = TRUE) + 0.3
png(file.path(out_dir, "b_colData_table.png"), width = w, height = h,
    units = "in", res = 300, bg = "white")
grid::grid.draw(g)
invisible(dev.off())

# ---- Trend statistics, from the screen -------------------------------------------------
res <- screen[match(genes, screen$gene), ]
# FDR in the direction of the slope
res$fdr <- ifelse(res$slope < 0, res$fdr_down, res$fdr_up)
fmt_fdr <- function(p) if (p < 0.001) sprintf("%.1e", p) else as.character(signif(p, 2))

# ---- Maps and curves -------------------------------------------------------------------
m <- match(traj$spot_id, df$spot_id)
for (gene in genes) {
    e <- as.numeric(logcounts(spe)[match(gene, sym), ])

    d <- transform(df, cap = pmin(e, quantile(e, 0.98)))
    p <- ggplot(d, aes(x, y)) +
        geom_point(aes(fill = cap), shape = 21, colour = "white", stroke = 0.2, size = pt) +
        geom_point(data = traj, shape = 1, colour = traj_colour, stroke = 0.8, size = pt) +
        scale_fill_viridis_c(name = paste(gene, "(logcounts)"),
                             guide = guide_colourbar(title.position = "top", title.hjust = 0.5)) +
        scale_y_reverse() + coord_equal() + theme_minimal() +
        # Horizontal colour bar under the map
        theme(axis.text = element_blank(), axis.title = element_blank(),
              text = element_text(size = 14, face = "bold"),
              plot.title = element_text(size = 17, face = "bold", hjust = 0.5),
              legend.position = "bottom", legend.direction = "horizontal",
              legend.title = element_text(size = 18),
              legend.text = element_text(size = 16),
              legend.key.width = unit(22, "mm"), legend.key.height = unit(5, "mm")) +
        labs(title = sprintf("%s along the trajectory", gene))
    ggsave(file.path(out_dir, sprintf("a_map_%s.png", gene)), p, width = 2000,
           height = 2000, units = "px", dpi = 300, bg = "white")

    t <- data.frame(distance_um = traj$distance_um, e = e[m])
    t$e01 <- (t$e - min(t$e)) / diff(range(t$e))
    fit <- loess(e01 ~ distance_um, t, span = span)
    cu <- data.frame(distance_um = seq(min(t$distance_um), max(t$distance_um), length.out = 200))
    q <- predict(fit, cu, se = TRUE)
    z <- qt(0.975, q$df)
    cu$mean <- q$fit
    cu$lo <- q$fit - z * q$se.fit
    cu$hi <- q$fit + z * q$se.fit

    p <- ggplot(cu, aes(distance_um, mean)) +
        geom_ribbon(aes(ymin = lo, ymax = hi), fill = traj_colour, alpha = 0.2) +
        geom_line(colour = traj_colour, linewidth = 1.3) +
        scale_x_continuous(breaks = seq(0, 10000, 2000)) +
        annotate("text", x = mean(range(cu$distance_um)), y = 1.12, vjust = 1, size = 4.6,
                 label = with(res[res$gene == gene, ],
                              sprintf("r = %.2f   FDR = %s", r_curve, fmt_fdr(fdr)))) +
        scale_y_continuous(breaks = seq(0, 1, 0.25)) +
        coord_cartesian(ylim = c(0, 1.1)) +
        labs(x = NULL, y = gene) +
        theme_minimal(base_size = 11) +
        theme(plot.margin = margin(5, 14, 5, 5),
              axis.title = element_text(size = 15),
              axis.text = element_text(size = 14, colour = "grey15"),
              axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
              panel.grid.minor = element_blank())
    ggsave(file.path(out_dir, sprintf("c_curve_%s.png", gene)), p, width = 3.2,
           height = 2.3, dpi = 300, bg = "white")
}
