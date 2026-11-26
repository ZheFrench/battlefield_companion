# NR2 (GSM8207500), cluster C3: one image per panel in figures/NR2_C3/, and
# the figure legend (legend.md).
#   A. clustering, with the inner border of C3 facing C2 (select_border_spots),
#      without its small isolated pieces (clean_orphans)
#   B. layers of C3: border, intermediate and core (create_cluster_layers),
#      without the small isolated pieces of C3 (clean_orphans)
#   C. clusters of the spots around the border layer of B (get_neighborhood_spots)
# Requires Battlefield >= 1.3.1. Run from the repository root:
#   Rscript scripts/NR2_C3_border_layers.R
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
interface <- "C2"    # only the C3 spots in contact with C2
min_size <- 20       # pieces of fewer spots are removed by clean_orphans()
k_border <- 6        # hexagonal Visium grid: 6 direct neighbours
pt <- 2.5            # spot size on a 2000 x 2000 px image
nb_rings <- 2        # neighbourhood: rings of spots around the border layer
out_dir <- file.path("figures", "NR2_C3")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Colours of the pipeline (step5), as for NR1, and of the layers
cl_colors <- c(C1 = "#F0A0FF", C2 = "#0075DC", C3 = "#993F00", C4 = "#4C005C")
layer_colors <- c(border = "#E69F00", intermediate = "#56B4E9", core = "#CC3377")

# ---- Data ------------------------------------------------------------------------
spe <- readRDS(nr2_rds)
df <- data.frame(spot_id = colnames(spe),
                 x = spatialCoords(spe)[, 1], y = spatialCoords(spe)[, 2],
                 cluster = as.character(spe$cluster))
spacing <- estimate_spot_spacing(df)
max_dist <- 1.5 * spacing                 # direct neighbours only
nb_dist <- (nb_rings + 0.5) * spacing     # neighbourhood radius, in px
nb_um <- (nb_rings + 0.5) * 100           # same radius in µm (Visium spots 100 µm apart)

map_base <- function(title) {
    ggplot(df, aes(x, y)) +
        guides(fill = guide_legend(override.aes = list(size = 4, colour = "white"))) +
        scale_y_reverse() + coord_equal() + theme_minimal() +
        theme(axis.text = element_blank(), axis.title = element_blank(),
              text = element_text(size = 12, face = "bold"),
              plot.title = element_text(size = 14, face = "bold", hjust = 0.5)) +
        labs(title = title)
}
save_map <- function(p, file) {
    ggsave(file.path(out_dir, file), p, width = 2000, height = 2000, units = "px",
           dpi = 300, bg = "white")
}

# ---- A. Clustering and inner border of C3 facing C2 ---------------------------------
raw_ids <- unique(select_border_spots(df, cluster = target, interface = interface,
                                      mode = "inner", k = k_border,
                                      max_dist = max_dist)$spot_id)
# Border spots get their own label; contiguous border pieces of fewer than
# min_size spots are removed
d <- df
d$cluster[d$spot_id %in% raw_ids] <- "inner"
pieces <- split_clusters(d, "inner", min_size = 1, max_dist = max_dist)
n_pieces <- length(unique(pieces$cluster_split[d$cluster == "inner"]))
kept <- clean_orphans(d, "inner", min_size = min_size, max_dist = max_dist)
inner_ids <- kept$spot_id[kept$cluster == "inner"]
n_kept <- length(unique(pieces$cluster_split[pieces$spot_id %in% inner_ids]))

p <- map_base(sprintf("Inner border of %s facing %s", target, interface)) +
    geom_point(data = df[!df$spot_id %in% inner_ids, ], aes(fill = cluster), shape = 21,
               colour = "white", size = pt) +
    geom_point(data = df[df$spot_id %in% inner_ids, ], aes(fill = "Inner border"),
               shape = 21, colour = "white", size = pt) +
    scale_fill_manual(values = c(cl_colors, "Inner border" = "black"),
                      breaks = c(names(cl_colors), "Inner border"), name = NULL)
save_map(p, "A_inner_border.png")

# ---- B. Layers of C3 --------------------------------------------------------------------
# Layers are computed with all spots, then the small isolated pieces of C3 are
# removed (shown in grey with the other clusters)
layers <- create_cluster_layers(df, target_cluster = target, k = k_border, max_dist = max_dist)
layers <- clean_orphans(layers, target, min_size = min_size, max_dist = max_dist)
layers <- layers[layers$cluster == target, ]
n_orphans <- sum(df$cluster == target) - nrow(layers)
layer_n <- table(factor(layers$layer, names(layer_colors)))

p <- map_base(sprintf("Layers of %s", target)) +
    geom_point(data = df[!df$spot_id %in% layers$spot_id, ], shape = 21, fill = "grey88",
               colour = "white", size = pt) +
    geom_point(data = layers, aes(fill = layer), shape = 21, colour = "white", size = pt) +
    scale_fill_manual(values = layer_colors, breaks = names(layer_colors), name = NULL)
save_map(p, "B_layers.png")

# ---- C. Clusters around the border layer ----------------------------------------------
# Border layer spots get their own label. In cluster mode, k caps the total
# number of neighbours returned: use all spots and let max_dist set the radius.
# Only the spots of the other clusters are counted, not the C3 spots
border_ids <- layers$spot_id[layers$layer == "border"]
d <- df
d$cluster[d$spot_id %in% border_ids] <- "border"
nb <- get_neighborhood_spots(d, cluster = "border", k = nrow(d) - 1, max_dist = nb_dist)
nb_spots <- df[df$spot_id %in% nb$spot_id & df$cluster != target, ]
comp <- as.data.frame(table(cluster = nb_spots$cluster), stringsAsFactors = FALSE)
comp$percent <- 100 * comp$Freq / sum(comp$Freq)
comp <- comp[order(-comp$Freq), ]
comp$cluster <- factor(comp$cluster, rev(comp$cluster))
comp$group <- sprintf("Around the\nborder layer\n(~%.0f \u00b5m, n = %d)", nb_um, nrow(nb_spots))
# One horizontal stacked bar; text of panel E of NR1
p <- ggplot(comp, aes(group, Freq, fill = cluster)) +
    geom_col(width = 0.5, colour = "white", linewidth = 0.4) +
    scale_fill_manual(values = cl_colors, name = "Cluster") +
    scale_x_discrete(expand = expansion(add = 0.5)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "Number of spots") +
    theme_minimal(base_size = 11) +
    theme(plot.margin = margin(5, 5, 5, 5),
          axis.title = element_text(size = 13),
          axis.text = element_text(size = 12, colour = "grey15"),
          axis.text.y = element_text(size = 11),
          legend.title = element_text(size = 13),
          legend.text = element_text(size = 12),
          legend.key.size = unit(5, "mm"),
          panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank()) +
    coord_flip() + guides(fill = guide_legend(reverse = TRUE))
ggsave(file.path(out_dir, "C_border_neighbourhood.png"), p, width = 4.5, height = 1.8,
       dpi = 300, bg = "white")
write.table(comp[, c("cluster", "Freq", "percent")],
            file.path(out_dir, "C_border_neighbourhood.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Legend --------------------------------------------------------------------------
legend <- c(
    sprintf("# NR2 (GSM8207500), cluster %s: inner border facing %s, layers and neighbourhood of the border layer", target, interface),
    "",
    "Panels: A_inner_border.png, B_layers.png, C_border_neighbourhood.png.",
    "",
    sprintf(paste("Visium sample NR2 (%d spots) was clustered (step-5 of the pipeline); cluster %s has %d spots.",
                  "Battlefield %s. Spot spacing: %.1f px; two spots are direct neighbours when closer than %.1f px",
                  "(1.5 spacings, k = %d)."),
            nrow(df), target, sum(df$cluster == target), packageVersion("Battlefield"), spacing,
            max_dist, k_border),
    "",
    sprintf(paste("**(A)** Clustering of the sample (spots coloured by cluster, C1 to C4) with the inner border of %s",
                  "facing %s in black. `select_border_spots(mode = \"inner\")` selects the spots of %s that have a %s spot",
                  "among their direct neighbours (%d spots in %d contiguous pieces); `clean_orphans(min_size = %d)` then",
                  "removes the pieces of fewer than %d spots, leaving %d spots in %d pieces."),
            target, interface, target, interface, length(raw_ids), n_pieces, min_size,
            min_size, length(inner_ids), n_kept),
    "",
    sprintf(paste("**(B)** Layers of %s, from `create_cluster_layers()` (k = %d, default `intermediate_quantile` = 0.5),",
                  "computed with all spots; `clean_orphans(min_size = %d)` then removes the contiguous pieces of %s of fewer",
                  "than %d spots (%d spots, shown in grey with the other clusters). Border (%s spots touching another",
                  "cluster; %d spots), intermediate (%d) and core (%d). Spots touching a border spot are always",
                  "intermediate, so that core and border are never in contact."),
            target, k_border, min_size, target, min_size, n_orphans, target,
            layer_n[["border"]], layer_n[["intermediate"]], layer_n[["core"]]),
    "",
    sprintf(paste("**(C)** Number of spots of each other cluster around the border layer of (B) (yellow), from",
                  "`get_neighborhood_spots()`: spots of the other clusters within %.0f px (~%.0f \u00b5m) of a border layer",
                  "spot (`max_dist` = %.1f spot spacings, i.e. two rings of spots; %s spots are not counted; %d spots): %s."),
            nb_dist, nb_um, nb_rings + 0.5, target, nrow(nb_spots),
            paste(sprintf("%s %d (%.0f%%)", comp$cluster, comp$Freq, comp$percent), collapse = ", ")))
writeLines(legend, file.path(out_dir, "legend.md"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
