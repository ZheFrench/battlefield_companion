# Visium HD example: Battlefield on 8 µm bins of a human colorectal cancer
# (de Oliveira et al. 2025, patient P2), as in the OSTA book, chapter
# "Workflow: Visium HD (binned)":
#   https://bioconductor.org/books/release/OSTA/pages/seq-workflow-visium-hd-bin.html
# The bins are labelled with the RCTD annotation shipped with the data
# (DeconLabel1, most frequent cell type of each bin), grouped into broad
# classes that play the role of clusters. Battlefield is then run, without
# any change, on the square 8 µm grid of a 1 mm x 1 mm window.
#   A. whole section, broad classes, with the zoom window (legend on the left, also for B)
#   B. zoom, with one trajectory from stroma into the tumor (build_one_trajectory)
#   C. zoom: inner border of Tumor facing Fibroblast (select_border_spots) and
#      as many core Tumor bins (select_core_spots)
#   D. zoom: layers of Tumor (create_cluster_layers)
#   E. expression of EPCAM and COL1A1 along the trajectory of B
# Coordinates are in µm (full-resolution pixels x microns_per_pixel).
# Data are downloaded by OSTA.data (~900 MB, cached by BiocFileCache).
# Reading tissue_positions.parquet needs arrow or nanoparquet; without them, a
# tissue_positions.csv.gz placed next to the parquet file is used.
# Requires Battlefield >= 1.3.1. Run from the repository root:
#   Rscript scripts/VisiumHD_colon.R
suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(DropletUtils)
    library(scuttle)
    library(Battlefield)
    library(ggplot2)
    library(jsonlite)
    library(OSTA.data)
})
set.seed(2026)

out_dir <- file.path("figures", "VisiumHD_colon")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
data_dir <- file.path("data", "VisiumHD_HumanColon_Oliveira")

# ---- Parameters ----------------------------------------------------------------
# Zoom window, in bins of the 8 µm grid (125 bins = 1 mm): chosen as the
# 1 mm window with the most balanced Tumor / Fibroblast content
zoom_rows <- c(275, 399)
zoom_cols <- c(175, 299)
target <- "Tumor"
interface <- "Fibroblast"
min_tumor <- 50      # Tumor pieces of fewer bins (0.003 mm2) are removed first
border_um <- 24.5    # inner border: Tumor bins within 3 bins (24 µm) of a Fibroblast bin
traj_width <- 24     # trajectory: bins within 24 µm (3 bins) of the segment
genes <- c("EPCAM", "COL1A1")
# Trajectory end points, as fractions of the zoom width and height (from the
# top left corner of the maps): from the stroma down into the tumor
traj_start <- c(0.45, 0.05)
traj_end <- c(0.45, 0.95)

# Broad classes of the 38 RCTD labels
classes <- list(
    Tumor = c("Tumor I", "Tumor II", "Tumor III", "Tumor IV", "Tumor V"),
    Fibroblast = c("CAF", "Fibroblast", "Myofibroblast", "Proliferating Fibroblast",
                   "Vascular Fibroblast"),
    `Smooth muscle` = c("vSM", "Smooth Muscle", "Pericytes", "Unknown III (SM)",
                        "SM Stress Response"),
    Endothelial = c("Endothelial", "Lymphatic Endothelial"),
    Myeloid = c("Macrophage", "Proliferating Macrophages", "Neutrophil", "cDC I",
                "mRegDC", "Mast", "pDC"),
    Lymphoid = c("Plasma", "CD4 T cell", "CD8 Cytotoxic T cell", "NK", "Mature B",
                 "Memory B", "Proliferating Immune II"),
    `Normal epithelium` = c("Goblet", "Enterocyte", "Epithelial", "Tuft", "Neuroendocrine"),
    Other = c("Enteric Glial", "Adipocyte"))
cl_colors <- c(Tumor = "#E7298A", Fibroblast = "#D95F02", `Smooth muscle` = "#7570B3",
               Endothelial = "#E6AB02", Myeloid = "#1B9E77", Lymphoid = "#66A61E",
               `Normal epithelium` = "#1F78B4", Other = "grey50")
layer_colors <- c(border = "#E69F00", intermediate = "#56B4E9", core = "#CC3377")

# ---- Data ------------------------------------------------------------------------
bin_dir <- file.path(data_dir, "binned_outputs", "square_008um")
if (!dir.exists(bin_dir)) {
    zip <- OSTA.data_load("VisiumHD_HumanColon_Oliveira")
    dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
    unzip(zip, exdir = data_dir)
}
read_positions <- function(dir) {
    pq <- file.path(dir, "tissue_positions.parquet")
    if (requireNamespace("arrow", quietly = TRUE)) return(as.data.frame(arrow::read_parquet(pq)))
    if (requireNamespace("nanoparquet", quietly = TRUE)) return(as.data.frame(nanoparquet::read_parquet(pq)))
    read.csv(file.path(dir, "tissue_positions.csv.gz"))
}
sce <- read10xCounts(file.path(bin_dir, "filtered_feature_bc_matrix.h5"), col.names = TRUE)
rownames(sce) <- make.unique(rowData(sce)$Symbol)
pos <- read_positions(file.path(bin_dir, "spatial"))
rownames(pos) <- pos$barcode
um_per_px <- fromJSON(file.path(bin_dir, "spatial", "scalefactors_json.json"))$microns_per_pixel
dec <- read.csv(file.path(bin_dir, "deconvolution.csv.gz"), row.names = 2)[, -1]

lab <- setNames(rep(names(classes), lengths(classes)), unlist(classes))
cd <- data.frame(spot_id = colnames(sce),
                 array_row = pos[colnames(sce), "array_row"],
                 array_col = pos[colnames(sce), "array_col"],
                 x = pos[colnames(sce), "pxl_col_in_fullres"] * um_per_px,
                 y = pos[colnames(sce), "pxl_row_in_fullres"] * um_per_px,
                 label = dec[colnames(sce), "DeconLabel1"])
cd$cluster <- unname(lab[cd$label])
stopifnot(all(is.na(cd$label) == is.na(cd$cluster)))   # every label has a class
cd <- cd[!is.na(cd$cluster), ]                            # bins without RCTD label

in_zoom <- cd$array_row >= zoom_rows[1] & cd$array_row <= zoom_rows[2] &
    cd$array_col >= zoom_cols[1] & cd$array_col <= zoom_cols[2]
df <- cd[in_zoom, c("spot_id", "x", "y", "cluster")]
rownames(df) <- NULL

nb <- get_neighborhood_params(df, square_connectivity = 8, verbose = FALSE)
stopifnot(nb$grid_type == "square")
# 8 µm labels are noisy: small isolated Tumor pieces are removed (their bins are
# no longer used), so that borders and layers follow the tumor tissue
n0 <- nrow(df)
df <- clean_orphans(df, target, min_size = min_tumor, max_dist = nb$radius)
cat(sprintf("clean_orphans: %d isolated %s bins removed\n", n0 - nrow(df), target))
cat(sprintf("Whole section: %d labelled bins; zoom: %d bins; grid step %.2f µm\n",
            nrow(cd), nrow(df), detect_grid_type(df, verbose = FALSE)$step))

# ---- Plot helpers -----------------------------------------------------------------
map_base <- function(d, title) {
    ggplot(d, aes(x, y)) +
        scale_y_reverse() + coord_equal() + theme_minimal() +
        theme(axis.text = element_blank(), axis.title = element_blank(),
              panel.grid = element_blank(),
              text = element_text(size = 22, face = "bold"),
              legend.text = element_text(size = 22),
              legend.key.size = unit(9, "mm"),
              plot.title = element_text(size = 28, face = "bold", hjust = 0.5)) +
        labs(title = title)
}
bins <- function(d, fill) geom_tile(data = d, aes(fill = {{ fill }}), width = 8, height = 8)
scale_bar <- function(d, len = 200) {
    h <- diff(range(d$y))
    x0 <- max(d$x) - len - 0.02 * h; y0 <- max(d$y) + 0.03 * h
    list(annotate("segment", x = x0, xend = x0 + len, y = y0, yend = y0, linewidth = 1.2),
         annotate("text", x = x0 + len / 2, y = y0 + 0.06 * h, label = sprintf("%d µm", len),
                  size = 7, fontface = "bold"))
}
panels <- list()
save_map <- function(p, file, w = 2000, h = 2000) {
    panels[[sub("_.*", "", file)]] <<- p
    ggsave(file.path(out_dir, file), p, width = w, height = h, units = "px", dpi = 300, bg = "white")
}

# ---- A. Whole section --------------------------------------------------------------
box <- with(df, data.frame(xmin = min(x) - 4, xmax = max(x) + 4, ymin = min(y) - 4, ymax = max(y) + 4))
p <- map_base(cd, "Visium HD, 8 µm bins") +
    geom_point(aes(colour = cluster), size = 0.02, shape = 15) +
    geom_rect(data = box, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              inherit.aes = FALSE, fill = NA, colour = "black", linewidth = 0.8) +
    scale_colour_manual(values = cl_colors, name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 5))) +
    scale_bar(cd, 1000) +
    theme(legend.position = "left")
save_map(p, "A_section.png", w = 3300)

# ---- B. Zoom, with a trajectory from stroma into the tumor ---------------------------
xy_of <- function(f) {
    p <- data.frame(x = min(df$x) + f[1] * diff(range(df$x)),
                    y = min(df$y) + f[2] * diff(range(df$y)))
    closest_spot(df, p$x, p$y)[, c("x", "y")]
}
p0 <- xy_of(traj_start)
p1 <- xy_of(traj_end)
traj <- build_one_trajectory(df, p0, p1, top_n = nrow(df), max_dist = traj_width)
traj$distance_um <- traj$pos_on_seg * sqrt((p1$x - p0$x)^2 + (p1$y - p0$y)^2)
cat(sprintf("Trajectory: %d bins over %.0f µm\n", nrow(traj), max(traj$distance_um)))
# Same colours as A: no legend
p <- map_base(df, "Zoom and trajectory") +
    bins(df, cluster) + scale_fill_manual(values = cl_colors, guide = "none") +
    annotate("segment", x = p0$x, y = p0$y, xend = p1$x, yend = p1$y, colour = "black",
             linewidth = 1.2, arrow = arrow(length = unit(4, "mm"), type = "closed")) +
    scale_bar(df)
save_map(p, "B_zoom_trajectory.png")

# ---- C. Inner border of Tumor facing Fibroblast, and matched core ----------------------
# A border of one bin is broken wherever a Tumor bin touches another class
# (endothelial, myeloid...): a border of 3 bins (about one to two cells) is
# continuous. k = 60 covers the 48 bins within 3 bins of a bin.
border <- select_border_spots(df, cluster = target, interface = interface, mode = "inner",
                              k = 60, max_dist = border_um)
core <- select_core_spots(df, border_df = border, cluster = target, interface = interface,
                          mode = "inner")
cat(sprintf("Inner border %s -> %s: %d bins; matched core: %d bins\n",
            target, interface, nrow(border), nrow(core)))
sel <- rbind(data.frame(spot_id = border$spot_id, group = "Inner border"),
             data.frame(spot_id = core$spot_id, group = "Matched core"))
sel <- merge(df, sel)
p <- map_base(df, sprintf("%s border facing %s", target, interface)) +
    bins(df[df$cluster == target & !df$spot_id %in% sel$spot_id, ], target) +
    bins(df[df$cluster != target, ], "Other bins") +
    bins(sel, group) +
    scale_fill_manual(values = c(Tumor = "#F4B6D2", "Other bins" = "grey90",
                                 "Inner border" = "black", "Matched core" = "#1F78B4"),
                      breaks = c("Inner border", "Matched core", target, "Other bins"),
                      name = NULL) +
    scale_bar(df) +
    guides(fill = guide_legend(nrow = 2)) +
    theme(legend.position = "top")
save_map(p, "C_border_core.png", h = 2300)

# ---- D. Layers of Tumor ----------------------------------------------------------------
layers <- create_cluster_layers(df, target_cluster = target, k = nb$k, max_dist = nb$radius)
layers <- layers[layers$cluster == target, ]
print(table(layers$layer))
p <- map_base(df, sprintf("Layers of %s", target)) +
    bins(df[!df$spot_id %in% layers$spot_id, ], "other bins") +
    bins(layers, layer) +
    scale_fill_manual(values = c(layer_colors, "other bins" = "grey90"),
                      breaks = c(names(layer_colors), "other bins"), name = NULL) +
    scale_bar(df) +
    guides(fill = guide_legend(nrow = 2)) +
    theme(legend.position = "top")
save_map(p, "D_layers.png", h = 2300)

# ---- E. Expression along the trajectory -------------------------------------------------
x <- sce[genes, df$spot_id]
x <- logNormCounts(x, size.factors = librarySizeFactors(sce[, df$spot_id]))
expr <- as.matrix(logcounts(x[, traj$spot_id]))
prof <- do.call(rbind, lapply(genes, \(g)
    data.frame(gene = g, distance_um = traj$distance_um, expr = expr[g, ], cluster = traj$cluster)))
p <- ggplot(prof, aes(distance_um, expr)) +
    geom_point(aes(colour = cluster), size = 1.5, alpha = 0.6,
               position = position_jitter(width = 0, height = 0.05)) +
    geom_smooth(method = "loess", formula = y ~ x, span = 0.3, colour = "black", se = TRUE) +
    facet_wrap(~gene, ncol = 1, scales = "free_y") +
    scale_colour_manual(values = cl_colors, name = NULL) +
    guides(colour = guide_legend(nrow = 2, override.aes = list(size = 5, alpha = 1))) +
    labs(x = "Distance along the trajectory (µm)", y = "log-normalized expression") +
    theme_bw(base_size = 12) +
    theme(strip.text = element_text(size = 22, face = "bold"),
          axis.text = element_text(size = 20),
          axis.title = element_text(size = 26),
          legend.text = element_text(size = 22),
          legend.key.size = unit(9, "mm"),
          legend.position = "top")
ggsave(file.path(out_dir, "E_trajectory_expression.png"), p, width = 8, height = 7, dpi = 300,
       bg = "white")
panels$E <- p

# ---- Assembled figure ----------------------------------------------------------------
# Same text sizes as the single panels
fig <- patchwork::wrap_plots(panels[c("A", "B", "C", "D", "E")],
                             design = "ABC\nDEE", widths = c(1.3, 1, 1)) +
    patchwork::plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(size = 30, face = "bold"))
ggsave(file.path(out_dir, "VisiumHD_colon.pdf"), fig, width = 28, height = 17, bg = "white")
ggsave(file.path(out_dir, "VisiumHD_colon.png"), fig, width = 28, height = 17, dpi = 150,
       bg = "white")

write.table(rbind(data.frame(spot_id = border$spot_id, roi = "inner_border"),
                  data.frame(spot_id = core$spot_id, roi = "matched_core"),
                  data.frame(spot_id = layers$spot_id, roi = paste0("layer_", layers$layer)),
                  data.frame(spot_id = traj$spot_id, roi = "trajectory")),
            file.path(out_dir, "VisiumHD_colon_rois.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
