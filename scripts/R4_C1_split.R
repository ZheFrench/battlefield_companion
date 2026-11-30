# R4 (GSM8207505), cluster C1: one image per panel in figures/R4_C1/.
#   A. clustering of the pipeline (step5)
#   B. C1 split into its contiguous pieces (split_clusters), after removal of
#      its small isolated pieces (clean_orphans)
#   C. a few rows of colData(spe) after add_split_to_spe()
#   D. inner border of the largest piece of C1 (select_border_spots)
#   E. neighbourhood of the largest piece at two distances (get_neighborhood_spots)
# The largest piece (C1_1) has the same colour in B, D and E.
# Requires Battlefield >= 1.3.1. Run from the repository root:
#   Rscript scripts/R4_C1_split.R
suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(Battlefield)
    library(ggplot2)
    library(gridExtra)
})
source("config.R")
# estimate_spot_spacing() draws 1000 random spots: fix the seed so that the
# spacing, hence max_dist, is reproducible
set.seed(2026)

# ---- Parameters ----------------------------------------------------------------
target <- "C1"
min_size <- 10       # pieces of fewer spots: orphans, removed by clean_orphans()
k_border <- 6        # hexagonal Visium grid: 6 direct neighbours
nb_rings <- c(2, 4)  # neighbourhood: two distances, in rings of spots
pt <- 2.2            # spot size on a 2000 x 2000 px image
pt_a <- 2.8          # larger spots for the clustering (panel A) only
out_dir <- file.path("figures", "R4_C1")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Colours of the pipeline (step5), as for NR1 and NR2; pieces of C1 (C1_1 keeps
# its colour in every panel); inner border; neighbourhood rings
cl_colors <- c(C1 = "#F0A0FF", C2 = "#0075DC", C3 = "#993F00", C4 = "#4C005C")
piece_colors <- c(C1_1 = "#E69F00", C1_2 = "#009E73", C1_3 = "#D55E00")
border_colour <- "#B2182B"
ring_colours <- c("black", "grey50")
other_colour <- "grey88"

# ---- Data ------------------------------------------------------------------------
spe <- readRDS(r4_rds)
df <- data.frame(spot_id = colnames(spe),
                 x = spatialCoords(spe)[, 1], y = spatialCoords(spe)[, 2],
                 cluster = as.character(spe$cluster))
spacing <- estimate_spot_spacing(df)
max_dist <- 1.5 * spacing                 # direct neighbours only
nb_dist <- (nb_rings + 0.5) * spacing     # neighbourhood radii, in px
nb_um <- (nb_rings + 0.5) * 100           # same radii in µm (Visium spots 100 µm apart)

map_base <- function(title) {
    ggplot(df, aes(x, y)) +
        guides(fill = guide_legend(nrow = 2, byrow = TRUE,
                                   override.aes = list(size = 7, colour = "white"))) +
        scale_y_reverse() + coord_equal() + theme_minimal() +
        # Large legend under the map, so that the map keeps the full width
        theme(axis.text = element_blank(), axis.title = element_blank(),
              text = element_text(size = 12, face = "bold"),
              plot.title = element_text(size = 17, face = "bold", hjust = 0.5),
              legend.position = "bottom",
              legend.text = element_text(size = 20),
              legend.key.size = unit(10, "mm"),
              plot.margin = margin(2, 2, 2, 2)) +
        labs(title = title)
}
save_map <- function(p, file) {
    ggsave(file.path(out_dir, file), p, width = 2000, height = 2000, units = "px",
           dpi = 300, bg = "white")
}
# Map of a few groups of spots, with their size in the legend
group_map <- function(title, group, colours, labels = names(colours)) {
    n <- table(factor(group, names(colours)))
    map_base(title) +
        geom_point(aes(fill = group), shape = 21, colour = "white", size = pt) +
        scale_fill_manual(values = colours, breaks = names(colours), name = NULL,
                          labels = sprintf("%s (%d)", labels, as.integer(n)))
}

# ---- A. Clustering ---------------------------------------------------------------------
p <- map_base("Clustering") +
    geom_point(aes(fill = cluster), shape = 21, colour = "white", size = pt_a) +
    scale_fill_manual(values = cl_colors, name = NULL)
save_map(p, "A_clustering.png")

# ---- B. Pieces of C1 ---------------------------------------------------------------------
# Orphans (pieces of fewer than min_size spots) are removed, then the remaining
# pieces are named C1_1, C1_2, ... from largest to smallest
cleaned <- clean_orphans(df, target, min_size = min_size, max_dist = max_dist)
split <- split_clusters(cleaned, target, min_size = min_size, max_dist = max_dist)
pieces <- split[split$cluster == target, ]
piece_n <- table(pieces$cluster_split)
stopifnot(all(names(piece_n) %in% names(piece_colors)))
big <- names(piece_n)[1]
big_ids <- pieces$spot_id[pieces$cluster_split == big]

piece_grp <- ifelse(df$spot_id %in% pieces$spot_id,
                    pieces$cluster_split[match(df$spot_id, pieces$spot_id)], "Other")
p <- group_map(sprintf("Pieces of %s", target), piece_grp,
               c(piece_colors[names(piece_n)], Other = other_colour))
save_map(p, "B_C1_pieces.png")

# ---- C. Split stored in colData -----------------------------------------------------------
spe <- add_split_to_spe(spe, split)
cd <- as.data.frame(colData(spe))
cd$spot <- rownames(cd)
# Two spots per piece, two orphan spots of C1 (removed: NA) and two spots of
# another cluster (label unchanged), with "..." between groups
pick <- function(d, n = 2) d[seq_len(min(n, nrow(d))), ]
groups <- c(lapply(names(piece_n), function(p) pick(cd[cd$cluster_split %in% p, ])),
            list(pick(cd[cd$cluster == target & is.na(cd$cluster_split), ]),
                 pick(cd[cd$cluster == "C2", ])))
fmt <- function(d) data.frame(spot = d$spot, cluster = as.character(d$cluster),
                              cluster_split = ifelse(is.na(d$cluster_split), "NA",
                                                     d$cluster_split))
dots <- data.frame(spot = "...", cluster = "...", cluster_split = "...")
tab <- do.call(rbind, lapply(groups, function(g) rbind(fmt(g), dots)))
# As the table of R2: header grey; spot and cluster (already in colData)
# cornsilk; the column added by add_split_to_spe() light pink; "..." rows white.
# Cells are filled column by column
col_fill <- c("#FFF8DC", "#FFF8DC", "#FFD6EB")
cell_fill <- outer(tab$spot == "...", col_fill,
                   function(is_dots, fill) ifelse(is_dots, "white", fill))
th <- ttheme_default(base_size = 16,
    core = list(bg_params = list(fill = as.vector(cell_fill), col = "white", lwd = 2),
                fg_params = list(hjust = 1, x = 0.94, fontfamily = "mono",
                                 col = ifelse(tab$spot == "...", "grey45", "grey10"))),
    colhead = list(bg_params = list(fill = "grey35", col = "white", lwd = 2),
                   fg_params = list(fontface = "bold", col = "white", hjust = 1, x = 0.94)))
g <- tableGrob(tab, rows = NULL, theme = th)
g$widths <- g$widths + unit(2, "mm")
w <- grid::convertWidth(sum(g$widths), "in", valueOnly = TRUE) + 0.3
h <- grid::convertHeight(sum(g$heights), "in", valueOnly = TRUE) + 0.3
png(file.path(out_dir, "C_colData_table.png"), width = w, height = h, units = "in",
    res = 300, bg = "white")
grid::grid.draw(g)
invisible(dev.off())

# ---- D. Inner border of the largest piece ------------------------------------------------------
# select_border_spots() takes one interface cluster: all the spots that are not
# in the largest piece are labelled "other", so that the border faces any of them
d2 <- df[, c("spot_id", "x", "y")]
d2$cluster <- ifelse(d2$spot_id %in% big_ids, big, "other")
inner_ids <- unique(select_border_spots(d2, cluster = big, interface = "other", mode = "inner",
                                        k = k_border, max_dist = max_dist)$spot_id)
inner_grp <- ifelse(df$spot_id %in% inner_ids, "Inner border",
             ifelse(df$spot_id %in% big_ids, big, "Other"))
inner_colors <- setNames(c(piece_colors[[big]], border_colour, other_colour),
                         c(big, "Inner border", "Other"))
p <- group_map(sprintf("Inner border of %s", big), inner_grp, inner_colors,
               labels = c(paste0(big, ", inside"), "Inner border", "Other"))
save_map(p, "D_inner_border.png")

# ---- E. Neighbourhood of the largest piece at two distances --------------------------------
# The largest piece gets its own label; in cluster mode, k caps the number of
# neighbours returned: use all spots and let max_dist set the radius. Spots of
# the piece itself are not part of its neighbourhood
d <- df
d$cluster[d$spot_id %in% big_ids] <- big
nb_ids <- lapply(nb_dist, function(r)
    setdiff(get_neighborhood_spots(d, cluster = big, k = nrow(d) - 1, max_dist = r)$spot_id, big_ids))
ring_labels <- c(sprintf("0-%.0f µm", nb_um[1]), sprintf("%.0f-%.0f µm", nb_um[1], nb_um[2]))
nb_grp <- ifelse(df$spot_id %in% big_ids, big,
          ifelse(df$spot_id %in% nb_ids[[1]], ring_labels[1],
          ifelse(df$spot_id %in% nb_ids[[2]], ring_labels[2], "Other")))
nb_colors <- setNames(c(piece_colors[[big]], ring_colours, other_colour),
                      c(big, ring_labels, "Other"))
p <- group_map(sprintf("Neighbourhood of %s", big), nb_grp, nb_colors)
save_map(p, "E_neighbourhood.png")
