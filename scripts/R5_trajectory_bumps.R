# R5 (GSM8207506): genes with a bump of expression across the stroma (C2) along
# two trajectories, T1 and T2. One image per panel in figures/R5_bumps/:
#   A. zoom on C2, its border and intermediate layers (create_cluster_layers)
#      and the spots of the two trajectories (build_similar_trajectories)
#   B. mean curves of six bump genes along T2, with the FDR of the bump test
#   C. the same along T1
# Controls (trajectory along C2, DCN and COL6A1): scripts/R5_bump_controls.R
# Bump test: find_gene_bumps(), on each trajectory (Gaussian versus straight
# line on each of the three lines, Fisher, Benjamini-Hochberg).
# Requires Battlefield >= 1.3.2. Run from the repository root:
#   Rscript scripts/R5_trajectory_bumps.R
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
# Trajectories: start and end spots, picked on the slide with view_spots()
ends <- list(T1 = c("TGACCCAACTCACATT-1", "TAGTTTATTCTTGCTT-1"),
             T2 = c("TGGAAACGGAGTGAAC-1", "TATAAATCCACAAGCT-1"))
genes <- c("TAGLN", "SFRP1", "SULF2", "MYL9", "TIMP1", "MYLK")
min_size <- 50       # pieces of C1 and C2 of fewer spots are removed (clean_orphans)
q_layers <- 0.3      # intermediate_quantile of create_cluster_layers()
min_detected <- 0.2  # bump test: genes detected in >= 20% of the trajectory spots
min_width <- 100     # bump test: smallest width of the Gaussian, in µm (one spot step)
span <- 0.6          # loess span of the mean curves
out_dir <- file.path("figures", "R5_bumps")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cl_colours <- c(C1 = "#E6284B", C2 = "#3EB54D")    # tumour red, stroma green
traj_colours <- c(T1 = "#1F4FE0", T2 = "#FF1493")

# ---- Data ------------------------------------------------------------------------
spe <- readRDS(r5_rds)
stopifnot(setequal(unique(spe$cluster), c("C1", "C2")))
df <- data.frame(spot_id = colnames(spe),
                 x = spatialCoords(spe)[, 1], y = spatialCoords(spe)[, 2],
                 cluster = as.character(spe$cluster))
sym <- make.unique(as.character(rowData(spe)$Symbol))
spacing <- estimate_spot_spacing(df)
max_dist <- 1.5 * spacing                 # direct neighbours only

# ---- Layers of C2 ------------------------------------------------------------------
# Small pieces of C1 and C2 are removed first, so that the border of C2 faces
# the main piece of C1 only
d <- clean_orphans(df, "C1", min_size = min_size, max_dist = max_dist)
d <- clean_orphans(d, "C2", min_size = min_size, max_dist = max_dist)
layers <- create_cluster_layers(d, "C2", k = 6, max_dist = max_dist,
                                intermediate_quantile = q_layers)
df$layer <- layers$layer[match(df$spot_id, layers$spot_id)]
zone_ids <- df$spot_id[df$layer %in% c("border", "intermediate")]

# ---- Trajectories ------------------------------------------------------------------
# Pixels per µm, from the Visium array: columns 50 µm apart, rows 100 * sqrt(3) / 2 µm
um <- cbind(spe$array_col * 50, spe$array_row * 100 * sqrt(3) / 2)
M <- rbind(coef(lm(df$x ~ um))[2:3], coef(lm(df$y ~ um))[2:3])
px_um <- sqrt(abs(det(M)))
pitch <- 100 * px_um
build <- function(a, b) {
    set.seed(2026)
    A <- df[df$spot_id == a, c("x", "y")]
    B <- df[df$spot_id == b, c("x", "y")]
    len <- sqrt(sum((B - A)^2))
    t <- as.data.frame(build_similar_trajectories(df[, c("spot_id", "x", "y", "cluster")], A, B,
        top_n = ceiling(len / pitch) + 1, n_extra = 1, side = "both", lane_width_factor = 2.5))
    t$distance_um <- t$pos_on_seg * len / px_um
    t
}
traj <- lapply(ends, function(e) build(e[1], e[2]))

# ---- Bump test -------------------------------------------------------------------------
fdr <- sapply(names(traj), function(t) {
    s <- spe[, traj[[t]]$spot_id]
    s$trajectory_id <- traj[[t]]$trajectory_id
    s$distance_um <- traj[[t]]$distance_um
    res <- find_gene_bumps(s, position = "distance_um", min_detected = min_detected,
                           min_width = min_width, n_cores = 4)
    res$gene <- sym[match(res$gene, rownames(spe))]
    stopifnot(all(res$hit[match(genes, res$gene)]))
    signif(res$fdr[match(genes, res$gene)], 2)
})
rownames(fdr) <- genes
genes <- genes[order(apply(fdr, 1, max))]   # by the larger FDR of the two trajectories

# FDR label in plotmath: 1.2e-11 -> FDR = 1.2 x 10^-11
fdr_lab <- function(v) {
    e <- floor(log10(v))
    sprintf("FDR == %.1f %%*%% 10^%d", v / 10^e, e)
}

# ---- A. Zoom on C2 and the trajectories ---------------------------------------------
tr <- do.call(rbind, lapply(names(traj), function(t)
    cbind(traj[[t]][, c("x", "y", "trajectory_id", "pos_on_seg")], traj = t)))
tr <- tr[order(tr$traj, tr$trajectory_id, tr$pos_on_seg), ]
lay_pts <- rbind(data.frame(df[which(df$layer == "border"), c("x", "y")], layer = "C2 border"),
                 data.frame(df[which(df$layer == "intermediate"), c("x", "y")], layer = "C2 intermediate"))
# Top left of the slide: C2 and the trajectories, with a margin of 2 spot spacings
zx <- range(c(df$x[df$cluster == "C2" & df$y < 1200], tr$x)) + c(-2, 2) * spacing
zy <- range(c(df$y[df$cluster == "C2" & df$y < 1200], tr$y)) + c(-2, 2) * spacing
pt <- 5
p <- ggplot(df, aes(x, y)) +
    geom_point(aes(fill = cluster), shape = 21, colour = "transparent", size = pt, alpha = 0.45) +
    geom_point(data = lay_pts, aes(fill = layer), shape = 21, colour = "transparent", size = pt) +
    geom_point(data = tr, aes(colour = traj), shape = 1, size = pt, stroke = 0.8 * pt / 2.6) +
    scale_fill_manual(values = c(cl_colours, "C2 border" = "black", "C2 intermediate" = "grey55"),
                      breaks = c(names(cl_colours), "C2 border", "C2 intermediate"),
                      labels = c(paste0(names(cl_colours), " (", table(df$cluster)[names(cl_colours)], ")"),
                                 sprintf("C2 border (%d)", sum(lay_pts$layer == "C2 border")),
                                 sprintf("C2 intermediate (%d)", sum(lay_pts$layer == "C2 intermediate")))) +
    scale_colour_manual(values = traj_colours,
                        labels = sprintf("%s (3 lines, %d spots)", names(traj_colours),
                                         as.integer(table(tr$traj)[names(traj_colours)]))) +
    guides(fill = guide_legend(order = 1, override.aes = list(alpha = 0.7, size = 4)),
           colour = guide_legend(order = 2, override.aes = list(size = 3, stroke = 1))) +
    scale_y_reverse() + coord_equal(xlim = zx, ylim = rev(zy), expand = FALSE) +
    theme_void(base_size = 12) +
    labs(fill = "Cluster", colour = "Trajectory",
         title = sprintf("R5: C2 layers (q = %.2f) and trajectories (zoom)", q_layers)) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5))
ggsave(file.path(out_dir, "A_map_zoom.png"), p, width = 2300, height = 1900, units = "px",
       dpi = 300, bg = "white")

# ---- B, C. Mean curves along each trajectory -------------------------------------------
# Expression scaled 0-1 over the trajectory spots; points of the three lines,
# loess fit on the pooled spots with its pointwise 95% band; grey zone: spots of
# the trajectory in the border and intermediate layers of C2. Each panel is
# 300 x 300 px at 150 dpi
curve_panels <- function(t, file) {
    tr <- traj[[t]]
    lc <- as.matrix(logcounts(spe)[match(genes, sym), tr$spot_id, drop = FALSE])
    pts <- do.call(rbind, lapply(seq_along(genes), function(i) {
        y <- lc[i, ]
        data.frame(gene = genes[i], x = tr$distance_um, line = tr$trajectory_id,
                   y = (y - min(y)) / diff(range(y)))
    }))
    cur <- do.call(rbind, lapply(genes, function(g) {
        s <- pts[pts$gene == g, ]
        fit <- loess(y ~ x, s, span = span)
        nd <- data.frame(x = seq(min(s$x), max(s$x), length.out = 100))
        q <- predict(fit, nd, se = TRUE)
        z <- qt(0.975, q$df)
        data.frame(gene = g, x = nd$x, mean = q$fit, lo = q$fit - z * q$se.fit,
                   hi = q$fit + z * q$se.fit)
    }))
    pts$gene <- factor(pts$gene, genes)
    cur$gene <- factor(cur$gene, genes)
    z <- range(tr$distance_um[tr$spot_id %in% zone_ids])
    lab <- data.frame(gene = factor(genes, genes), lab = fdr_lab(fdr[genes, t]))
    p <- ggplot() +
        annotate("rect", xmin = z[1], xmax = z[2], ymin = -Inf, ymax = Inf, fill = "grey50", alpha = 0.2) +
        geom_point(data = pts, aes(x, y, shape = line), colour = "grey30", size = 1, alpha = 0.6) +
        geom_ribbon(data = cur, aes(x, ymin = lo, ymax = hi), fill = traj_colours[[t]], alpha = 0.2) +
        geom_line(data = cur, aes(x, mean), colour = traj_colours[[t]], linewidth = 1) +
        geom_text(data = lab, aes(x = Inf, y = Inf, label = lab), parse = TRUE, hjust = 1.05,
                  vjust = 1.3, size = 4.5 + 1 / .pt, colour = "grey15") +
        facet_wrap(~gene, ncol = 2) + coord_cartesian(ylim = c(-0.1, 1.15)) +
        scale_y_continuous(breaks = c(0, 0.5, 1)) +
        scale_shape_manual(values = c(left_1 = 1, main = 16, right_1 = 2)) +
        labs(x = "distance from A (µm)", y = "scaled expression (0-1)", shape = "line") +
        theme_minimal(base_size = 11) +
        theme(panel.grid = element_blank(), axis.line = element_line(colour = "grey40"),
              axis.ticks = element_line(colour = "grey40"), legend.position = "top",
              strip.text = element_text(size = 18, face = "bold"),
              axis.text.x = element_text(size = 16),
              axis.text.y = element_text(size = 16, angle = 45, hjust = 1),
              axis.title = element_text(size = 20),
              legend.text = element_text(size = 16), legend.title = element_text(size = 17)) +
        scale_x_continuous(breaks = c(0, 750, 1500)) +
        guides(shape = guide_legend(override.aes = list(size = 3.5, alpha = 1)))
    g <- ggplotGrob(p)
    side <- unit(300 / 150, "in")
    pn <- g$layout[grepl("^panel", g$layout$name), ]
    g$widths[unique(pn$l)] <- side
    g$heights[unique(pn$t)] <- side
    ggsave(file.path(out_dir, file), g, dpi = 150, bg = "white",
           width = grid::convertWidth(sum(g$widths), "in", valueOnly = TRUE),
           height = grid::convertHeight(sum(g$heights), "in", valueOnly = TRUE))
}
curve_panels("T2", "B_curves_T2.png")
curve_panels("T1", "C_curves_T1.png")
