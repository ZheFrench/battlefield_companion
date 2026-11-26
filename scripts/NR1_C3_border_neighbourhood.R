# NR1 (GSM8207499), cluster C3: one image per panel in figures/NR1_C3/, and
# the figure legend (legend.md).
#   A. clustering, with the outer border of C3 (select_border_spots)
#   B. one C3 zone, picked with view_spots(), and its outer border
#   C. cell types (BisqueRNA annotation of the pipeline) on the whole slide
#   D. neighbourhood of the zone (get_neighborhood_spots), coloured by cell type
#   E. cell-type composition of this neighbourhood
# Requires Battlefield >= 1.3.1. Run from the repository root:
#   Rscript scripts/NR1_C3_border_neighbourhood.R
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
target <- "C3"
k_border <- 6                    # hexagonal Visium grid: 6 direct neighbours
center <- "GTCGCGTAACCCGTTG-1"   # spot picked in the viewer (x = 1706, y = 1550)
nb_rings <- 2                    # neighbourhood: rings of spots around the zone
make_viewer <- FALSE             # TRUE: rewrite the viewer used to pick `center`
out_dir <- file.path("figures", "NR1_C3")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Colours of the pipeline (step5) and of stepBattlefield_NR2.R
cl_colors <- c(C1 = "#F0A0FF", C2 = "#0075DC", C3 = "#993F00", C4 = "#4C005C")
ct_colors <- c(
    "Cancer.cell" = "#009E73", "Fibroblast" = "#D1495B", "Lymphoid.cell" = "#2A78D6",
    "Myeloïd.cell" = "#EDA100", "Endothelial.cell" = "#4A3AA7", "Adipocyte" = "#E87BA4",
    "IFN-activated.cell" = "#00A0C8", "Dying.cell" = "#6B6B6B", "Undefined" = "#D9D9D9")

# ---- Data ------------------------------------------------------------------------
spe <- readRDS(nr1_rds)
df <- data.frame(spot_id = colnames(spe),
                 x = spatialCoords(spe)[, 1], y = spatialCoords(spe)[, 2],
                 cluster = as.character(spe$cluster),
                 cell_type = as.character(spe$cell.type))
df$cell_type[is.na(df$cell_type)] <- "Undefined"
spacing <- estimate_spot_spacing(df)
max_dist <- 1.5 * spacing                 # direct neighbours only
nb_dist <- (nb_rings + 0.5) * spacing     # neighbourhood radius

# Outer border of the spots labelled `label`: spots of every other label that
# touch them
outer_border <- function(d, label) {
    b <- do.call(rbind, lapply(setdiff(unique(d$cluster), label), function(i)
        select_border_spots(d, cluster = label, interface = i, mode = "outer",
                            k = k_border, max_dist = max_dist)))
    unique(b$spot_id)
}

# ---- Plot helpers ----------------------------------------------------------------
# Rendering of Battlefield-examples/figures/panel_B_clean_orphans.png:
# spots of size 3 on a 2000 x 2000 px image
pt <- 3
map_base <- function() {
    ggplot(df, aes(x, y)) + scale_y_reverse() + coord_equal() + theme_minimal() +
        theme(axis.text = element_blank(), axis.title = element_blank(),
              text = element_text(size = 12, face = "bold"),
              plot.title = element_text(size = 14, face = "bold", hjust = 0.5))
}
fill_legend <- guides(fill = guide_legend(override.aes = list(size = 4, colour = "white")))
# Clusters, plus the border spots in black
border_scale <- scale_fill_manual(values = c(cl_colors, "Outer border" = "black"),
                                  breaks = c(names(cl_colors), "Outer border"), name = NULL)
# Spots overlap at this size: draw the target cluster last so it stays visible
on_top <- function(d) d[order(d$cluster == target), ]
spots <- function(ids) df[df$spot_id %in% ids, ]
save_map <- function(p, file) {
    ggsave(file.path(out_dir, file), p, width = 2000, height = 2000, units = "px",
           dpi = 300, bg = "white")
}
# Zone spots in brown with a black outline, white cross on the picked spot
zone_layers <- function(zone_ids) {
    list(geom_point(data = spots(zone_ids), shape = 21, fill = cl_colors[[target]],
                    colour = "black", stroke = 0.5, size = pt),
         geom_point(data = spots(center), shape = 4, size = pt + 1, stroke = 1.2,
                    colour = "white"))
}
# Crop the map around `ids` and enlarge the spots accordingly
zoom_on <- function(p, ids, pad = 2) {
    zx <- range(spots(ids)$x) + c(-pad, pad) * spacing
    zy <- range(spots(ids)$y) + c(-pad, pad) * spacing
    side <- max(diff(zx), diff(zy)) / 2
    zx <- mean(zx) + c(-side, side); zy <- mean(zy) + c(-side, side)
    f <- diff(range(df$x)) / (2 * side) * 0.55
    p$layers <- lapply(p$layers, function(l) {
        if (!is.null(l$aes_params$size)) l$aes_params$size <- l$aes_params$size * f
        l })
    suppressMessages(p + coord_equal(xlim = zx, ylim = rev(zy), expand = FALSE))
}

# ---- A. Clustering and outer border of C3 ------------------------------------------
raw_ids <- outer_border(df, target)
p <- map_base() +
    geom_point(data = on_top(df[!df$spot_id %in% raw_ids, ]), aes(fill = cluster),
               shape = 21, colour = "white", size = pt) +
    geom_point(data = spots(raw_ids), aes(fill = "Outer border"), shape = 21,
               colour = "white", size = pt) +
    border_scale + fill_legend + labs(title = sprintf("Outer border of %s", target))
save_map(p, "A_outer_border.png")

# ---- B. One zone of C3 and its outer border ----------------------------------------
# Viewer used to pick `center`: C3 spots only, in the colours of the figures
if (make_viewer) {
    w <- plotly::plotly_build(view_spots(spe[, spe$cluster == target], color_by = "cluster",
                                         image_file = nr1_image, scale_factor = 1))
    for (i in seq_along(w$x$data)) {
        cl <- w$x$data[[i]]$name
        if (!is.null(cl) && cl %in% names(cl_colors))
            w$x$data[[i]]$marker$color <- cl_colors[[cl]]
    }
    htmlwidgets::saveWidget(w, file.path(out_dir, "viewer_NR1_clusters.html"),
                            selfcontained = TRUE)
    unlink(file.path(out_dir, "viewer_NR1_clusters_files"), recursive = TRUE)
}
# Contiguous pieces of C3, without size filter; the zone is the piece that
# holds the picked spot
stopifnot(df$cluster[df$spot_id == center] == target)
pieces <- split_clusters(df, target, min_size = 1, max_dist = max_dist)
n_pieces <- length(unique(pieces$cluster_split[pieces$cluster == target]))
zone_ids <- pieces$spot_id[pieces$cluster_split == pieces$cluster_split[pieces$spot_id == center]]
d <- df
d$cluster[d$spot_id %in% zone_ids] <- "zone"
border_ids <- outer_border(d, "zone")
p <- map_base() +
    geom_point(data = on_top(df[!df$spot_id %in% c(zone_ids, border_ids), ]),
               aes(fill = cluster), shape = 21, colour = "white", size = pt) +
    geom_point(data = spots(border_ids), aes(fill = "Outer border"), shape = 21,
               colour = "white", size = pt) +
    zone_layers(zone_ids) +
    border_scale + fill_legend + labs(title = sprintf("Outer border of one %s zone", target))
save_map(p, "B_zone_outer_border.png")

# ---- C. Cell types on the whole slide ----------------------------------------------
p <- map_base() +
    geom_point(aes(fill = cell_type), shape = 21, colour = "white", size = 2) +
    scale_fill_manual(values = ct_colors, name = "Cell type") + fill_legend +
    labs(title = "NR1 cell types (Bisque)")
save_map(p, "C_cell_types.png")

# ---- D. Neighbourhood of the zone --------------------------------------------------
# In cluster mode, k caps the total number of neighbours returned: use all
# spots and let max_dist set the radius
nb <- get_neighborhood_spots(d, cluster = "zone", k = nrow(d) - 1, max_dist = nb_dist)
nb_spots <- spots(nb$spot_id)
p <- map_base() +
    geom_point(data = df[!df$spot_id %in% c(zone_ids, nb$spot_id), ], shape = 21,
               fill = "grey88", colour = "white", size = pt) +
    geom_point(data = nb_spots, aes(fill = cell_type), shape = 21, colour = "white",
               size = pt) +
    zone_layers(zone_ids) +
    scale_fill_manual(values = ct_colors, name = "Cell type") + fill_legend +
    labs(title = sprintf("Neighbourhood of the %s zone", target))
save_map(zoom_on(p, c(zone_ids, nb$spot_id)), "D_neighbourhood_zone.png")

# ---- E. Cell-type composition of the neighbourhood ---------------------------------
comp <- as.data.frame(table(cell_type = nb_spots$cell_type), stringsAsFactors = FALSE)
comp$percent <- 100 * comp$Freq / sum(comp$Freq)
comp <- comp[order(-comp$percent), ]
comp$cell_type <- factor(comp$cell_type, rev(comp$cell_type))
comp$group <- sprintf("Around\nthe zone\n(n = %d)", nrow(nb_spots))
# Style of volcano-CERNA2-R5.R, larger text
p <- ggplot(comp, aes(group, percent, fill = cell_type)) +
    geom_col(width = 0.5, colour = "white", linewidth = 0.4) +
    scale_fill_manual(values = ct_colors, name = "Cell type") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "% of spots", title = sprintf("%s zone: cell types", target),
         subtitle = sprintf("Spots within %.0f px\nof the zone (%d rings)", nb_dist, nb_rings)) +
    theme_minimal(base_size = 11) +
    theme(plot.title.position = "plot",
          plot.title = element_text(face = "bold", hjust = 0.5),
          plot.subtitle = element_text(size = 11, hjust = 0.5),
          axis.title = element_text(size = 13),
          axis.text = element_text(size = 12, colour = "grey15"),
          axis.text.x = element_text(size = 11),
          legend.title = element_text(size = 13),
          legend.text = element_text(size = 12),
          legend.key.size = unit(5, "mm"),
          panel.grid.major.x = element_blank())
ggsave(file.path(out_dir, "E_neighbourhood_cell_types.png"), p, width = 3.2, height = 3,
       dpi = 300, bg = "white")
write.table(comp[, c("cell_type", "Freq", "percent")],
            file.path(out_dir, "E_neighbourhood_cell_types.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Legend --------------------------------------------------------------------------
n <- c(spots = nrow(df), target = sum(df$cluster == target), raw = length(raw_ids),
       zone = length(zone_ids), border = length(border_ids), nb = nrow(nb_spots))
raw_by <- table(df$cluster[df$spot_id %in% raw_ids])
legend <- c(
    sprintf("# NR1 (GSM8207499), cluster %s: outer border and neighbourhood of one zone", target),
    "",
    "Panels: A_outer_border.png, B_zone_outer_border.png, C_cell_types.png, D_neighbourhood_zone.png,",
    "E_neighbourhood_cell_types.png.",
    "",
    sprintf(paste("Visium sample NR1 (%d spots) was clustered (step-5 of the pipeline); cluster %s has %d spots.",
                  "Battlefield %s. Spot spacing: %.1f px; two spots are direct neighbours when closer than %.1f px",
                  "(1.5 spacings, k = %d)."),
            n[["spots"]], target, n[["target"]], packageVersion("Battlefield"), spacing,
            max_dist, k_border),
    "",
    sprintf(paste("**(A)** Clustering of the sample (spots coloured by cluster, C1 to C4) with the outer border of %s",
                  "overlaid in black. The outer border is selected with `select_border_spots(mode = \"outer\")`: spots of the",
                  "other clusters that have a %s spot among their direct neighbours (%d spots: %s)."),
            target, target, n[["raw"]],
            paste(sprintf("%d in %s", as.integer(raw_by), names(raw_by)), collapse = ", ")),
    "",
    sprintf(paste("**(B)** Outer border of one %s zone. A spot of %s (white cross, %s) was picked on the slide image",
                  "with the interactive viewer `view_spots()`, showing the %s spots only. %s was split into contiguous pieces with",
                  "`split_clusters()` (%d pieces, no size filter), and the piece that holds the chosen spot is kept",
                  "as the zone (%d spots, black outline). Its outer border, computed as in (A) on this zone only,",
                  "has %d spots (black)."),
            target, target, center, target, target, n_pieces, n[["zone"]], n[["border"]]),
    "",
    paste("**(C)** Dominant cell type of each spot, used for exploration only: cell type with the highest",
          "marker-based estimate from BisqueRNA (`MarkerBasedDecomposition`, step-2c of the pipeline; markers in",
          "META.Annotation.txt)."),
    "",
    sprintf(paste("**(D)** Neighbourhood of the zone, from `get_neighborhood_spots()`: spots within %.0f px of a",
                  "zone spot (`max_dist` = %.1f spot spacings, i.e. the two rings of spots around the zone;",
                  "%d spots), coloured by their cell type as in (C). Zone spots are brown with a black outline,",
                  "other spots grey. Close-up view."),
            nb_dist, nb_rings + 0.5, n[["nb"]]),
    "",
    sprintf("**(E)** Cell-type composition of this neighbourhood (%% of the %d spots): %s.",
            n[["nb"]], paste(sprintf("%s %.0f%%", comp$cell_type, comp$percent), collapse = ", ")))
writeLines(legend, file.path(out_dir, "legend.md"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
print(n)
