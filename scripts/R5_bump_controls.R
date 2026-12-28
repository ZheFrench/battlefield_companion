# R5 (GSM8207506): controls for the bump genes of Figure 3 (Supplementary
# Figure 6: panels a, b = C, D below; c = A; d = B). Same settings as
# scripts/R5_trajectory_bumps.R. One image per panel in figures/R5_bump_controls/:
#   A. zoom on C2 with S, a trajectory (three lines) along the stroma band,
#      nearly perpendicular to T1 and T2 of Figure 3
#   B. the six bump genes of Figure 3 and two general stromal markers (DCN,
#      COL6A1) along S, with the FDR of the bump test
#   C, D. DCN and COL6A1 along T2 and T1 (no bump)
# Bump test: find_gene_bumps() on each trajectory, as for Figure 3.
# Requires Battlefield >= 1.3.2. Run from the repository root:
#   Rscript scripts/R5_bump_controls.R
suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(Battlefield)
    library(ggplot2)
})
source("config.R")
set.seed(2026)

# ---- Parameters ----------------------------------------------------------------
# Start and end spots, picked on the slide with view_spots()
ends <- list(T1 = c("TGACCCAACTCACATT-1", "TAGTTTATTCTTGCTT-1"),
             T2 = c("TGGAAACGGAGTGAAC-1", "TATAAATCCACAAGCT-1"),
             S  = c("CGGGAGTATACCGCCG-1", "GCACTCCCACAGTCCC-1"))
bump_genes <- c("TAGLN", "SFRP1", "SULF2", "MYL9", "TIMP1", "MYLK")
s_genes <- c("TAGLN", "SFRP1", "SULF2", "MYL9", "TIMP1", "MYLK", "DCN", "COL6A1")   # panel B
markers <- c("DCN", "COL6A1")
min_size <- 50; q_layers <- 0.3; min_detected <- 0.2; min_width <- 100; span <- 0.6
out_dir <- file.path("figures", "R5_bump_controls")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cl_colours <- c(C1 = "#E6284B", C2 = "#3EB54D")
traj_colours <- c(T1 = "#1F4FE0", T2 = "#FF1493", S = "#8E24AA")   # S: violet

# ---- Data, layers and trajectories (as in R5_trajectory_bumps.R) -------------------
spe <- readRDS(r5_rds)
stopifnot(setequal(unique(spe$cluster), c("C1", "C2")))
df <- data.frame(spot_id = colnames(spe),
                 x = spatialCoords(spe)[, 1], y = spatialCoords(spe)[, 2],
                 cluster = as.character(spe$cluster))
sym <- make.unique(as.character(rowData(spe)$Symbol))
stopifnot(all(c(bump_genes, markers) %in% sym))
spacing <- estimate_spot_spacing(df)
max_dist <- 1.5 * spacing
d <- clean_orphans(df, "C1", min_size = min_size, max_dist = max_dist)
d <- clean_orphans(d, "C2", min_size = min_size, max_dist = max_dist)
layers <- create_cluster_layers(d, "C2", k = 6, max_dist = max_dist,
                                intermediate_quantile = q_layers)
df$layer <- layers$layer[match(df$spot_id, layers$spot_id)]
zone_ids <- df$spot_id[df$layer %in% c("border", "intermediate")]

um <- cbind(spe$array_col * 50, spe$array_row * 100 * sqrt(3) / 2)
M <- rbind(coef(lm(df$x ~ um))[2:3], coef(lm(df$y ~ um))[2:3])
px_um <- sqrt(abs(det(M)))
pitch <- 100 * px_um
n_extra <- c(T1 = 1, T2 = 1, S = 1)   # three lines each
build <- function(a, b, n_extra) {
    set.seed(2026)
    A <- df[df$spot_id == a, c("x", "y")]
    B <- df[df$spot_id == b, c("x", "y")]
    len <- sqrt(sum((B - A)^2))
    t <- as.data.frame(build_similar_trajectories(df[, c("spot_id", "x", "y", "cluster")], A, B,
        top_n = ceiling(len / pitch) + 1, n_extra = n_extra, side = "both", lane_width_factor = 2.5))
    t$distance_um <- t$pos_on_seg * len / px_um
    t
}
traj <- lapply(names(ends), function(t) build(ends[[t]][1], ends[[t]][2], n_extra[[t]]))
names(traj) <- names(ends)
ang <- sapply(ends, function(e) {
    v <- unlist(df[df$spot_id == e[2], c("x", "y")] - df[df$spot_id == e[1], c("x", "y")])
    unname(atan2(v[2], v[1]) * 180 / pi)
})
for (t in names(traj)) cat(sprintf("%s: %d spots, %.0f µm, %.0f%% in C2, angle %.0f°\n", t,
    nrow(traj[[t]]), max(traj[[t]]$distance_um), 100 * mean(traj[[t]]$cluster == "C2"), ang[[t]]))

# ---- A. Zoom on C2 and S ---------------------------------------------------------
tr <- cbind(traj$S[, c("x", "y", "trajectory_id", "pos_on_seg")], traj = "S")
zx <- range(c(df$x[df$cluster == "C2" & df$y < 1200], tr$x)) + c(-2, 2) * spacing
zy <- range(c(df$y[df$cluster == "C2" & df$y < 1200], tr$y)) + c(-2, 2) * spacing
pt <- 5
p <- ggplot(df, aes(x, y)) +
    geom_point(aes(fill = cluster), shape = 21, colour = "transparent", size = pt, alpha = 0.45) +
    geom_point(data = tr, aes(colour = traj), shape = 16, size = pt) +
    scale_fill_manual(values = cl_colours) +
    scale_colour_manual(values = traj_colours["S"],
                        labels = sprintf("S (3 lines, %d spots)", nrow(tr))) +
    guides(fill = guide_legend(order = 1, override.aes = list(alpha = 0.7, size = 10)),
           colour = guide_legend(order = 2, override.aes = list(size = 10))) +
    scale_y_reverse() + coord_equal(xlim = zx, ylim = rev(zy), expand = FALSE) +
    theme_void(base_size = 12) +
    labs(fill = "Cluster", colour = "Trajectory") +
    theme(legend.position = "bottom", legend.box = "vertical",
          legend.title = element_text(size = 26, face = "bold"),
          legend.text = element_text(size = 24),
          legend.key.size = unit(12, "mm"))
ggsave(file.path(out_dir, "A_map_zoom.png"), p, width = 2000, height = 2300, units = "px",
       dpi = 300, bg = "white")

if (nzchar(Sys.getenv("MAP_ONLY"))) quit(save = "no")   # MAP_ONLY=1: panel A only

# ---- Bump test ------------------------------------------------------------------------
res <- lapply(names(traj), function(t) {
    s <- spe[, traj[[t]]$spot_id]
    s$trajectory_id <- traj[[t]]$trajectory_id
    s$distance_um <- traj[[t]]$distance_um
    r <- find_gene_bumps(s, position = "distance_um", min_detected = min_detected,
                         min_width = min_width, n_cores = 4)
    r$gene <- sym[match(r$gene, rownames(spe))]
    r$trajectory <- t
    r
})
names(res) <- names(traj)
tab <- do.call(rbind, lapply(res, function(r) r[match(c(bump_genes, markers), r$gene),
    c("trajectory", "gene", "status", "A_min", "mu_mean", "dAIC_min", "p", "fdr", "hit")]))
print(tab, row.names = FALSE)
write.table(tab, file.path(out_dir, "R5_bump_controls.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)
for (t in names(res)) cat(t, ":", sum(res[[t]]$hit), "bump genes of",
                          sum(res[[t]]$status == "tested"), "tested\n")

fdr_lab <- function(v) {
    e <- floor(log10(v))
    ifelse(v >= 0.01, sprintf("FDR == %.2f", v), sprintf("FDR == %.1f %%*%% 10^%d", v / 10^e, e))
}

# ---- B. Mean curves (as in R5_trajectory_bumps.R) ------------------------------------
curve_panels <- function(t, genes, file, zone = TRUE, breaks = c(0, 750, 1500), ncol = 2) {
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
    r <- res[[t]][match(genes, res[[t]]$gene), ]
    lab <- data.frame(gene = factor(genes, genes),
                      lab = fdr_lab(r$fdr))
    one_line <- length(unique(tr$trajectory_id)) == 1
    p <- ggplot()
    if (zone) {
        z <- range(tr$distance_um[tr$spot_id %in% zone_ids])
        p <- p + annotate("rect", xmin = z[1], xmax = z[2], ymin = -Inf, ymax = Inf,
                          fill = "grey50", alpha = 0.2)
    }
    p <- p +
        geom_point(data = pts, aes(x, y, shape = line), colour = "grey30", size = 1, alpha = 0.6,
                   show.legend = !one_line) +
        geom_ribbon(data = cur, aes(x, ymin = lo, ymax = hi), fill = traj_colours[[t]], alpha = 0.2) +
        geom_line(data = cur, aes(x, mean), colour = traj_colours[[t]], linewidth = 1) +
        geom_text(data = lab, aes(x = Inf, y = Inf, label = lab), parse = TRUE, hjust = 1.05,
                  vjust = 1.3, size = 4.5 + 1 / .pt, colour = "grey15") +
        facet_wrap(~gene, ncol = ncol) + coord_cartesian(ylim = c(-0.1, 1.15)) +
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
        scale_x_continuous(breaks = breaks) +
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
# S runs inside C2: no grey zone
curve_panels("S", s_genes, "B_curves_S.png", zone = FALSE, breaks = c(0, 1000, 2000), ncol = 4)
curve_panels("T2", markers, "C_markers_T2.png")
curve_panels("T1", markers, "D_markers_T1.png")
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
