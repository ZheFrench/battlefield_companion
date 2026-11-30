# R3 (GSM8207504): one image per panel in figures/R3/. Borders are inner
# borders: spots of a cluster that touch another one.
#   A. clustering of the pipeline (step5), rerun with cluster.k = 20 and
#      cluster.res = 0.8 (pipeline/META/META.Cutoffs.tsv)
#   B. inner border of C2 facing C7 (select_border_spots), zoomed on the front
#   C. the same border, cleaned: small islands of C2 removed first, then the
#      small pieces of the border (clean_orphans)
#   D. inner border of the whole C8 facing C3: C8 is scattered, so its border is
#      scattered too
#   E. inner border of the largest piece of C8 (split_clusters) facing C3, zoomed;
#      pure and mixed border spots
# Requires Battlefield >= 1.3.1. Run from the repository root:
#   Rscript scripts/R3_clusters.R
suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(Battlefield)
    library(ggplot2)
})
source("config.R")
# estimate_spot_spacing() draws 1000 random spots: fix the seed so that the
# spacing, hence max_dist, is reproducible
set.seed(2026)

# ---- Parameters ----------------------------------------------------------------
pt <- 2.3                # spot size on a 2000 x 2000 px image (denser grid than R4)
k_border <- 6            # hexagonal Visium grid: 6 direct neighbours
pair1 <- c("C2", "C7")   # B: inner border of C2 facing C7
c2_min_size <- 5         # C: islands of C2 of fewer spots are removed first
min_size <- 3            # C: border pieces of fewer spots are removed (B, C: zoom on them)
pair2 <- c("C8", "C3")   # D-E: inner border of C8 (then of its largest piece) facing C3
zoom_margin1 <- 2        # B, C: rings of spots around the cleaned C2/C7 border
zoom_margin2 <- 6        # E: rings of spots around the largest piece of C8
out_dir <- file.path("figures", "R3")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Colours of the pipeline (step-5: pals::alphabet), as for the other samples
cl_colors <- c(C1 = "#F0A0FF", C2 = "#0075DC", C3 = "#993F00", C4 = "#4C005C", C5 = "#191919",
               C6 = "#005C31", C7 = "#2BCE48", C8 = "#FFCC99", C9 = "#808080")
pure_colour <- "black"
removed_colour <- "grey55"      # outline of border spots that touch only the facing cluster
mixed_colour <- "#E41A1C"   # outline of border spots that also touch a third cluster
other_colour <- "grey88"

# ---- Data ------------------------------------------------------------------------
spe <- readRDS(r3_rds)
df <- data.frame(spot_id = colnames(spe),
                 x = spatialCoords(spe)[, 1], y = spatialCoords(spe)[, 2],
                 cluster = as.character(spe$cluster))
stopifnot(all(df$cluster %in% names(cl_colors)))
spacing <- estimate_spot_spacing(df)
max_dist <- 1.5 * spacing                 # direct neighbours only

# ---- Plot helpers -----------------------------------------------------------------
# Large legend under the map, so that the map keeps the full width (as R4)
map_theme <- theme_minimal() +
    theme(axis.text = element_blank(), axis.title = element_blank(),
          text = element_text(size = 12, face = "bold"),
          plot.title = element_text(size = 17, face = "bold", hjust = 0.5),
          legend.position = "bottom",
          legend.text = element_text(size = 20),
          legend.key.size = unit(10, "mm"),
          plot.margin = margin(2, 2, 2, 2))
save_map <- function(p, file) {
    ggsave(file.path(out_dir, file), p, width = 2000, height = 2000, units = "px",
           dpi = 300, bg = "white")
}
# Square window around a set of spots, `margin` rings of spots around it
zoom_window <- function(ids, margin) {
    z <- df[df$spot_id %in% ids, ]
    half <- max(diff(range(z$x)), diff(range(z$y))) / 2 + margin * spacing
    c(mean(range(z$x)) + c(-half, half), mean(range(z$y)) + c(-half, half))
}
# Map of groups of spots (no counts in the key). `colours`:
# group -> colour, in key order (filled by column); groups in `top` are drawn
# last. `ring`: group -> fill; these spots keep this fill (their cluster colour)
# and get an outline of the group colour. `zoom`: c(xmin, xmax, ymin, ymax);
# only the spots in this window are drawn, larger in proportion.
group_map <- function(title, group, colours, labels, top = character(0), ring = NULL,
                      zoom = NULL, legend_rows = 3) {
    o <- order(group %in% top)
    d <- df[o, ]
    d$grp <- group[o]
    size <- pt
    if (!is.null(zoom)) {
        keep <- d$x >= zoom[1] & d$x <= zoom[2] & d$y >= zoom[3] & d$y <= zoom[4]
        d <- d[keep, ]
        size <- pt * diff(range(df$x)) / diff(zoom[1:2])
    }
    thin <- 0.06 * size                   # white edge, in proportion to the spot size
    fills <- colours
    edges <- setNames(rep("white", length(colours)), names(colours))
    strokes <- setNames(rep(thin, length(colours)), names(colours))
    if (!is.null(ring)) {
        fills[names(ring)] <- ring
        edges[names(ring)] <- colours[names(ring)]
        strokes[names(ring)] <- 0.28 * size
    }
    d$stroke <- strokes[d$grp]
    # The outline adds to the diameter: outlined spots are drawn smaller, so
    # that all spots keep the same outer size
    d$size <- size - (d$stroke - thin)
    ggplot(d, aes(x, y)) +
        geom_point(aes(fill = grp, colour = grp, stroke = I(stroke), size = I(size)), shape = 21) +
        scale_fill_manual(values = fills, breaks = names(colours), name = NULL,
                          labels = labels) +
        scale_colour_manual(values = edges, breaks = names(colours), guide = "none") +
        guides(fill = guide_legend(nrow = legend_rows, byrow = FALSE,
                                   override.aes = list(size = 7, colour = unname(edges),
                                                       stroke = unname(pmin(strokes, 2.2))))) +
        scale_y_reverse() + coord_equal() + map_theme + labs(title = title)
}
border_label <- function(kind, a, b) sprintf("%s border (%s–%s)", kind, a, b)

# ---- A. Clustering ---------------------------------------------------------------------
p <- ggplot(df, aes(x, y)) +
    geom_point(aes(fill = cluster), shape = 21, colour = "white", size = pt) +
    scale_fill_manual(values = cl_colors, name = NULL) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE,
                               override.aes = list(size = 7, colour = "white"))) +
    scale_y_reverse() + coord_equal() + map_theme + labs(title = "Clustering")
save_map(p, "A_clustering.png")

# ---- B. Inner border of C2 facing C7 -----------------------------------------------------------
# select_border_spots(mode = "inner") returns the spots of `cluster` that have
# at least one direct neighbour in `interface`; is_border_multiple flags those
# that also touch a third cluster
cl <- pair1[1]
itf <- pair1[2]
b_ids <- unique(select_border_spots(df, cluster = cl, interface = itf, mode = "inner",
                                    k = k_border, max_dist = max_dist)$spot_id)
# C (computed here, B and C share its zoom window): small islands of C2 (pieces
# of fewer than c2_min_size spots) are removed first, so that they are not taken
# as border; then the border pieces of fewer than min_size spots are removed
df_c2 <- clean_orphans(df, cl, min_size = c2_min_size, max_dist = max_dist)
islet_ids <- setdiff(df$spot_id, df_c2$spot_id)
csel2 <- select_border_spots(df_c2, cluster = cl, interface = itf, mode = "inner",
                             k = k_border, max_dist = max_dist)
db <- df_c2
db$cluster[db$spot_id %in% unique(csel2$spot_id)] <- "border"
kept <- clean_orphans(db, "border", min_size = min_size, max_dist = max_dist)
c_ids2 <- kept$spot_id[kept$cluster == "border"]
c_multi2 <- intersect(c_ids2, csel2$spot_id[csel2$is_border_multiple])
zoom1 <- zoom_window(c_ids2, zoom_margin1)
grp <- ifelse(df$spot_id %in% b_ids, "Border",
       ifelse(df$cluster %in% pair1, df$cluster, "Other"))
p <- group_map(sprintf("Inner border of %s facing %s (zoom)", cl, itf), grp,
               c(cl_colors[pair1], Other = other_colour, Border = pure_colour),
               labels = c(cl, itf, "Other", "Border"),
               top = "Border", zoom = zoom1)
save_map(p, "B_inner_border_C2_C7.png")

# ---- C. The same border, cleaned (pure and mixed) ---------------------------------------------
# Pure (black outline) and mixed (red outline) border spots, as in E; short
# labels on two rows, so that the map keeps its size
grp <- ifelse(df$spot_id %in% c_multi2, "Mixed",
       ifelse(df$spot_id %in% c_ids2, "Pure",
       ifelse(df$spot_id %in% c(b_ids, islet_ids), "Removed",
       ifelse(df$cluster %in% pair1, df$cluster, "Other"))))
p <- group_map(sprintf("Inner border of %s facing %s, cleaned (zoom)", cl, itf), grp,
               c(cl_colors[pair1], Pure = pure_colour, Mixed = mixed_colour,
                 Removed = removed_colour, Other = other_colour),
               labels = c(cl, itf, "Pure", "Mixed", "Removed", "Other"),
               top = c("Pure", "Mixed", "Removed"),
               ring = c(Pure = cl_colors[[cl]], Mixed = cl_colors[[cl]]), zoom = zoom1,
               legend_rows = 2)
save_map(p, "C_inner_border_C2_C7_cleaned.png")

# ---- D. Inner border of the whole C8 facing C3 ---------------------------------------------------
cl2 <- pair2[1]
itf2 <- pair2[2]
c_ids <- unique(select_border_spots(df, cluster = cl2, interface = itf2, mode = "inner",
                                    k = k_border, max_dist = max_dist)$spot_id)
grp <- ifelse(df$spot_id %in% c_ids, "Border",
       ifelse(df$cluster %in% pair2, df$cluster, "Other"))
p <- group_map(sprintf("Inner border of %s facing %s", cl2, itf2), grp,
               setNames(c(cl_colors[[cl2]], cl_colors[[itf2]], pure_colour, other_colour),
                        c(cl2, itf2, "Border", "Other")),
               labels = c(cl2, itf2, "Border", "Other"),
               top = c(cl2, "Border"), legend_rows = 2)
save_map(p, "D_inner_border_C8_C3.png")

# ---- E. Inner border of the largest piece of C8 facing C3 ------------------------------------
# split_clusters() names the pieces of C8 (touching spots) from largest to
# smallest; with min_size = 1 every piece is named, and the largest one is kept
split8 <- split_clusters(df, cl2, min_size = 1, max_dist = max_dist)
p8 <- sort(table(split8$cluster_split[df$cluster == cl2]), decreasing = TRUE)
big <- names(p8)[1]
big_ids <- split8$spot_id[split8$cluster_split == big]
# The largest piece gets its own label, so that only its spots are tested
d8 <- df
d8$cluster[d8$spot_id %in% big_ids] <- big
esel <- select_border_spots(d8, cluster = big, interface = itf2, mode = "inner",
                            k = k_border, max_dist = max_dist)
e_ids <- unique(esel$spot_id)
e_multi <- unique(esel$spot_id[esel$is_border_multiple])
grp <- ifelse(df$spot_id %in% e_multi, "Mixed",
       ifelse(df$spot_id %in% e_ids, "Pure",
       ifelse(df$spot_id %in% big_ids, big,
       ifelse(df$cluster == itf2, itf2, "Other"))))
colours <- setNames(c(cl_colors[[cl2]], cl_colors[[itf2]], other_colour, pure_colour, mixed_colour),
                    c(big, itf2, "Other", "Pure", "Mixed"))
p <- group_map(sprintf("Inner border of %s facing %s (zoom)", big, itf2), grp, colours,
               labels = c(paste0(big, ", inside"), itf2, "Other",
                          border_label("Pure", cl2, itf2), border_label("Mixed", cl2, itf2)),
               top = c(big, "Pure", "Mixed"),
               ring = c(Pure = cl_colors[[cl2]], Mixed = cl_colors[[cl2]]),
               zoom = zoom_window(big_ids, zoom_margin2))
save_map(p, "E_inner_border_C8_1_C3.png")
