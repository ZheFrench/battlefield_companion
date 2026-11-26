
suppressPackageStartupMessages({
library(SpatialExperiment)
library(glue)
library(ggplot2)
library(data.table)
library(colorspace)#https://colorspace.r-forge.r-project.org/articles/colorspace.html
library(pals) # Color palettes
library(igraph)
library(scran) # Feature selection (getTopHVGs)
library(scater) # Dimensionality reduction + plot
library(ggspavis)
library(escheR)
library(pheatmap)
library(bluster) # Clustering Methods Bioconductor
library(scry) # Small-Count Analysis Methods for High-Dimensional Data
library(patchwork)
library(escheR)
library(ggpubr)
library(dplyr)
library(tidyr)
library(forcats)
library(fs)
library(here)
library(furrr)
library(withr)

})

# Usage:
# Rscript step-5.R <start.idx> <end.idx> <num.workers> <col.cluster> [use.dimred]
# 
# Arguments:
#   - start.idx:      Sample index start (1-indexed, inclusive)
#   - end.idx:        Sample index end (1-indexed, inclusive)
#   - num.workers:    Number of parallel workers
#   - col.cluster:    Clustering descriptor (e.g., "cluster.fat", "cluster.slim")
#   - use.dimred:     Dimensionality reduction to use (default: "PCA")
#                     Can be "PCA", "PCA_alt.strat", or any other dimred name in reducedDimNames()
#
# Example:
#   Rscript step-5.R 1 9 9 "cluster.fat"                    # Uses default PCA
#   Rscript step-5.R 1 9 9 "cluster.fat" "PCA_alt.strat"    # Uses alternative PCA

#######################################################################################
#######################################################################################
#########################                                           ###################

#                                   Clustering & Clustering QC
#########################                                           ###################
#######################################################################################


source("config.R")
source("./functions.R")
#OpenBLAS Warning : Detect OpenMP Loop and this application may hang. Please rebuild the library with USE_OPENMP=1 option #2863
#sudo apt-get install libopenblas-base libopenmpi-dev

cfg   <- getOption("project.cfg")

step.name <- "step5"
use.dimred <- "PCA"
use.tsne <- "TSNE"


# Define fixed colors for clusters 1-36
# 'alphabet' only provides 26 distinct colors, so we cap it there and
# add 10 extra hardcoded colors on top for any clusters beyond 26
#pal <- pals::cols25(15) #watlington trubetskoy
#pal <- pals::trubetskoy(15) #watlington cols25
extra.colors <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E",
                   "#E6AB02", "#A6761D", "#666666", "#8DD3C7", "#FB8072")
pal <- c(unname(pals::alphabet(26)), extra.colors)
cluster_color_mapping <- setNames(
  pal,
  paste0("C", seq_along(pal))
)

base.dir <- glue("{cfg$paths$project_root}/{cfg$paths$input}/")
output.dir.name <- glue("{cfg$paths$project_root}/{cfg$paths$output}/")
file.cutoff <- glue("{cfg$threshold}")
tmp <- glue("{cfg$paths$tmp}")
graph.dir <- glue("{output.dir.name}{step.name}/")

# Create graph directory if it doesn't exist
if (!dir.exists(graph.dir)) {
  dir.create(graph.dir, recursive = TRUE)
}

print(base.dir)
print(output.dir.name)
print(file.cutoff)
print(tmp)

thresholds <- fread(glue ("{base.dir}{file.cutoff}"),sep="\t",data.table=F)
samples <- unname(thresholds$ID)

args = commandArgs(trailingOnly=TRUE)

start.idx.sample <- as.numeric(args[1]) 
end.idx.sample   <- as.numeric(args[2]) 
num.workers      <- as.numeric(args[3]) 
col.cluster      <- args[4]



size.png <- 1
size.pdf <- 1
#RNGkind("L'Ecuyer-CMRG")
#set.seed(123)
plan(multisession, workers = num.workers)  # adapte le nombre de workers

seed_map <- setNames(thresholds$seed.sample, thresholds$ID)

plots <- future_map(samples[start.idx.sample:end.idx.sample], function(x) {
   with_seed(seed_map[[as.character(x)]], {

    print(x)
    print(col.cluster)
    print(output.dir.name)
    path <- glue("{output.dir.name}{x}/")

    spe  <- readRDS(glue ("{path}step4-dimred.rds")) 
  
    cutoff.cluster <- col.cluster
    if (col.cluster == "cluster" &&
        !all(c("cluster.k", "cluster.res") %in% names(thresholds)) &&
        all(c("cluster.fat.k", "cluster.fat.res") %in% names(thresholds))) {
      cutoff.cluster <- "cluster.fat"
      message("Using cluster.fat.k/res cutoff columns for the generic cluster output")
    }
    cluster.k <- paste(cutoff.cluster, "k", sep=".")
    cluster.res <- paste(cutoff.cluster, "res", sep=".")
    print(cluster.k)
    print(cluster.res)

    k <- as.numeric(thresholds[thresholds$ID==x,cluster.k])
    res <- as.numeric(thresholds[thresholds$ID==x,cluster.res])
    percent.hvg <- as.numeric(thresholds[thresholds$ID==x,"percent.hvg"])
    if (length(k) != 1L || is.na(k) || !is.finite(k) || k < 1 || k != floor(k)) {
      stop(glue("Invalid {cluster.k} for sample {x}: expected a positive integer, got {paste(k, collapse=', ')}"))
    }
    if (length(res) != 1L || is.na(res) || !is.finite(res) || res <= 0) {
      stop(glue("Invalid {cluster.res} for sample {x}: expected a positive finite value, got {paste(res, collapse=', ')}"))
    }

    ################################
    #   Clustering   # 
    #######################s#########
    # Lower values typically yield fewer, larger clusters

    #k <- 20 # small k captures fine local structure, large k smooths over noise but may blur rare populations.
    # res <- 0.8 #Higher values → more, smaller clusters. Favors splitting.
    #Low (e.g., 0.2–0.5) The algorithm favors merging — it’s satisfied with large communities as long as they’re somewhat dense. “Let’s see the big picture.”
    #High (e.g., 1.0–2.0)    The algorithm favors splitting — it’s stricter about internal density, creating more, smaller clusters.

    clust.info <- bluster::clusterRows(reducedDim(spe, use.dimred),
        SNNGraphParam(k=k, cluster.fun="leiden", cluster.args=list(resolution=res)),
        full=TRUE)

    clusters <- clust.info$clusters

    spe[[col.cluster]] <- factor(paste0("C", clust.info$clusters))
    
    # Store graph object before clearing clust.info
    graph_obj <- clust.info$objects$graph
    clust.info <- NULL
    gc(verbose = FALSE)

  coords <- SpatialExperiment::spatialCoords(spe)
  ratio <- diff(range(coords[,1], na.rm = TRUE)) / diff(range(coords[,2], na.rm = TRUE))

  # Select colors from fixed palette for clusters that exist in this sample
  cluster_levels <- levels(spe[[col.cluster]])
  pal <- cluster_color_mapping[cluster_levels]

  # Check if we have at least 2 clusters for proper visualization
  if (length(cluster_levels) < 2) {
    warning(glue("Sample {x}: Only {length(cluster_levels)} cluster(s) found. Skipping detailed analysis."))
    p2.pdf <- ggplot() + theme_void() + ggtitle(glue("Sample {x}: Insufficient clusters"))
    p2.png <- p2.pdf
    spe[[paste0(col.cluster, "_labeled")]] <- NULL
    
    # Read HVG count for empty metrics
    hvg_file <- glue("{path}step3-top_hvgs_{percent.hvg}.tsv")
    n_hvgs <- if (file.exists(hvg_file)) {
      hvg_df <- fread(hvg_file, sep = "\t", data.table = FALSE)
      nrow(hvg_df) - 1
    } else {
      NA_integer_
    }
    
    # Return empty metrics for this sample
    patient_id <- sub("-.*", "", x)
    metrics_df <- data.frame(
      patient_id = patient_id,
      sample = x,
      col_cluster = col.cluster,
      cluster = NA_character_,
      size = NA_real_,
      n_hvgs = n_hvgs,
      silhouette_width = NA_real_,
      silhouette_sd = NA_real_,
      purity = NA_real_,
      purity_sd = NA_real_,
      rmsd = NA_real_
    )
    
    p_empty <- ggplot() + theme_void()
    return(list(plot1 = list(p2.pdf),
               plot2 = list(p2.pdf, p_empty, p_empty, p_empty, p_empty, p_empty, p_empty, p_empty),
               plot_r2 = list(p_empty),
               metrics = metrics_df))
  }

# Add cluster counts to legend for spatial plot with numeric ordering
    cluster_counts_tsne <- table(spe[[col.cluster]])
    cluster_nums <- as.numeric(gsub("[^0-9]", "", names(cluster_counts_tsne)))
    sorted_indices <- order(cluster_nums)
    cluster_labels_tsne <- paste0(names(cluster_counts_tsne)[sorted_indices], " (N=", cluster_counts_tsne[sorted_indices], ")")
    spe[[paste0(col.cluster, "_labeled")]] <- factor(
      spe[[col.cluster]],
      levels = names(cluster_counts_tsne)[sorted_indices],
      labels = cluster_labels_tsne
    )
  # Create palette subset: map only the labeled clusters that exist to their colors
  pal_labeled <- setNames(
    cluster_color_mapping[names(cluster_counts_tsne)[sorted_indices]],
    cluster_labels_tsne
  )
  print(pal_labeled)
  adaptive_size_png <- thresholds$size.spot[thresholds$ID == x]
  cat(sprintf("Sample %s — png size=%.3f\n", x, adaptive_size_png))
    #p2.pdf <- ggspavis::plotVisium(spe, image =FALSE, annotate = paste0(col.cluster, "_labeled"), pal = pal_labeled, point_size = size.pdf,legend_position = "right") +
    #coord_fixed(expand = TRUE)

    # CellType Colored  -- raw not taking account of cluster
    p2.png <- ggspavis::plotVisium(spe, sample_ids=NULL,image =FALSE, annotate = paste0(col.cluster, "_labeled"), pal = pal_labeled, point_size = adaptive_size_png,legend_position = "right") +
    coord_fixed(expand = TRUE) +
    #geom_point(shape = 21, size = size.png, stroke = 0.08, alpha = 1) +
    labs(fill = "Cluster") +
     guides(
 	  fill = guide_legend(
    ncol = 1,
    keyheight = unit(0.08, "in"),
    keywidth  = unit(0.08, "in"),
    override.aes = list(size = 1.5)
  )) +
theme(
  strip.text = element_blank(), # remove title of each facet
  legend.title = element_text(size = 7),
  legend.text = element_text(size = 7),
  legend.key.height = unit(0.08, "in"),
  legend.key.width  = unit(0.08, "in")
)
    #png(file=glue("{path}/step5-{col.cluster}.png"),res=300,width=base, height=base,units="in",  bg = "transparent")  
    #print(p2) 
    #dev.off()
    ggsave(
    glue("{path}/step5-{col.cluster}.png"),
      plot = p2.png,
      width = 4,
      height = 3,
      units = "in",
      dpi = 600,
      bg = "transparent"
  )
    spe[[paste0(col.cluster, "_labeled")]] <- NULL
    gc(verbose = FALSE)

    table(clusters)

    dataframe.geoloc <- as.data.frame(spatialCoords(spe))
    dataframe.geoloc$annot.1 <- spe[[col.cluster]]

    dataframe.geoloc$color.1 <- unname(pal[ dataframe.geoloc$annot.1])

    write.table(dataframe.geoloc,file= glue ("{path}/step5-tissue_positions.annotated-{col.cluster}.csv"), sep = "\t", row.names = FALSE)
    write.table(spatialCoords(spe),file= glue ("{path}/step5-coords-{col.cluster}.csv"), sep = "\t", row.names = TRUE,col.names=NA)
    write.table(spe[[col.cluster]],file= glue ("{path}/step5-clusters-{col.cluster}.csv"), sep = "\t")


    #######################################################################################
    ####################        Metrics, Quality Report                 ###################
    #######################################################################################


    sil <- bluster::approxSilhouette(reducedDim(spe, use.dimred), clusters)

    # The percentage of neighbors for each cell that belong to the same cluster.
    # Low purities are symptomatic of overclustering where cluster boundaries become more ambiguous
    pure <- bluster::neighborPurity(reducedDim(spe, use.dimred), clusters)

    #The root-mean-squared deviation (RMSD) for each cluster represents the dispersion of cells within each cluster
    rmsd <- bluster::clusterRMSD(reducedDim(spe, use.dimred), clusters)

    ratio <- bluster::pairwiseModularity(graph_obj, clusters, as.ratio=TRUE)
    
    # Cleanup graph object and collect garbage after metrics calculations
    graph_obj <- NULL
    gc(verbose = FALSE)

    # For graph-based methods, we can compute the cluster modularity within clusters and between pairs of clusters.
    # To compare two clusterings, the pairwiseRand() function computes the adjusted Rand index (ARI).
    # High ARIs indicate that the two clusterings are similar with respect to how they partition the 
    # observations, and an ARI of 1 means that the clusterings are identical
    #n=3
    #ari <-bluster::bootstrapStability(reducedDim(spe, use.dimred), clusters=clusters, 
    #    mode="index", BLUSPARAM=KmeansParam(centers=n))
    #print("Adjusted Rand Index (ARI)")
    #ari

    # Résumé global : Plus la silhouette moyenne est élevée, mieux c’est (clusters bien séparés).
    #boxplot(split(sil$width, clusters))
    #title(main = "approxSilhouette")
    # --- 1) Boxplot approxSilhouette ---
    df_sil <- data.frame(
    cluster = as.factor(clusters),
    width   = sil$width
    )
    # Convert cluster numbers to labeled format for colors
    df_sil$cluster <- factor(paste0("C", as.numeric(df_sil$cluster)),
                             levels = names(cluster_counts_tsne)[sorted_indices],
                             labels = cluster_labels_tsne)

    p_sil <- ggplot(df_sil, aes(x = cluster, y = width, fill = cluster)) +
    geom_boxplot() +
    scale_fill_manual(values = pal_labeled, guide = "none") +
    scale_x_discrete(labels = function(x) gsub("C(\\d+).*", "\\1", x)) +
    labs(title = "approxSilhouette", x = "Cluster", y = "Silhouette width") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))


    #best.choice <- ifelse(sil$width > 0, clusters, sil$other)
    #table(Assigned=clusters, Closest=best.choice)

    #boxplot(split(pure$purity, clusters))
    #title(main = "neighborPurity")
    # --- 2) Boxplot neighborPurity ---
    df_pur <- data.frame(
    cluster = as.factor(clusters),
    purity  = pure$purity
    )
    # Convert cluster numbers to labeled format for colors
    df_pur$cluster <- factor(paste0("C", as.numeric(df_pur$cluster)),
                             levels = names(cluster_counts_tsne)[sorted_indices],
                             labels = cluster_labels_tsne)

    p_pur <- ggplot(df_pur, aes(x = cluster, y = purity, fill = cluster)) +
    geom_boxplot() +
    scale_fill_manual(values = pal_labeled, guide = "none") +
    scale_x_discrete(labels = function(x) gsub("C(\\d+).*", "\\1", x)) +
    labs(title = glue("neighborPurity"), x = "Cluster", y = "Purity") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
        #barplot(rmsd) 
        #title(main = "clusterRMSD")
    # --- 3) Barplot clusterRMSD ---
    # rmsd peut être un vecteur nommé (recommandé) ou non
    df_rmsd <- data.frame(
    cluster = if (!is.null(names(rmsd)) && all(nzchar(names(rmsd))))
        factor(names(rmsd), levels = names(rmsd))
    else
        factor(seq_along(rmsd)),
    rmsd = as.numeric(rmsd)
    )
    # Convert cluster numbers to labeled format for colors
    df_rmsd$cluster <- factor(paste0("C", as.numeric(df_rmsd$cluster)),
                              levels = names(cluster_counts_tsne)[sorted_indices],
                              labels = cluster_labels_tsne)

    p_rmsd <- ggplot(df_rmsd, aes(x = cluster, y = rmsd, fill = cluster)) +
    geom_col(color = "grey50") +
    scale_fill_manual(values = pal_labeled, guide = "none") +
    scale_x_discrete(labels = function(x) gsub("C(\\d+).*", "\\1", x)) +
    labs(title = "clusterRMSD", x = "Cluster", y = "RMSD") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
    #par(mfrow = c(1, 1))
    #pheatmap(log10(ratio+1), cluster_cols=FALSE, cluster_rows=FALSE,
    #    col=rev(heat.colors(100)))
    #title(main = "pairwiseModularity")
    

    # Add cluster counts to legend for TSNE col.cluster with numeric ordering
    cluster_counts_tsne <- table(spe[[col.cluster]])
    cluster_nums <- as.numeric(gsub("[^0-9]", "", names(cluster_counts_tsne)))
    sorted_indices <- order(cluster_nums)
    cluster_labels_tsne <- paste0(names(cluster_counts_tsne)[sorted_indices], " (N=", cluster_counts_tsne[sorted_indices], ")")
    spe[[paste0(col.cluster, "_labeled")]] <- factor(
      spe[[col.cluster]],
      levels = names(cluster_counts_tsne)[sorted_indices],
      labels = cluster_labels_tsne
    )

    # Main dimensionality reduction plot with labeled clusters
    p_pca <- scater::plotReducedDim(spe, dimred=use.dimred, colour_by=paste0(col.cluster, "_labeled")) +
      scale_colour_manual(values = pal_labeled) +
      labs(colour = col.cluster) +
      theme(
        text = element_text(size = 11),
        legend.title = element_text(size = 11),
        legend.text = element_text(size = 11),
        legend.key.size = unit(0.25, "in"),
        legend.spacing.y = unit(0.1, "in")
      )

      ggsave(
    filename = glue("{path}/step5-{col.cluster}-pca.png"),
    plot = p_pca,
    width = 3.5,
    height = 3,
    units = "in",
    dpi = 600,
    bg = "transparent"
)
    
    gc(verbose = FALSE)


r2 <- scater::plotReducedDim(
  spe,
  dimred = use.tsne,
  colour_by = paste0(col.cluster, "_labeled")
) +
  scale_colour_manual(values = pal_labeled) +
  #ggtitle("TSNE - SNNGraphParam") +
  labs(colour = col.cluster) +
  theme(
    text = element_text(size = 11),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 11),
    legend.key.size = unit(0.25, "in"),
    legend.spacing.y = unit(0.1, "in")
  )

ggsave(
  filename = glue("{path}/step5-{col.cluster}-tsne.png"),
  plot = r2,
  width = 3.5,
  height = 3,
  units = "in",
  dpi = 600,
  bg = "transparent"
)

    gc(verbose = FALSE)

    spe[[paste0(col.cluster, "_labeled")]] <- NULL

    #r3 <- scater::plotReducedDim(spe, dimred="UMAP", colour_by="clust1")  + ggtitle("UMAP - KmeansParam")
    
    # Add cluster counts to legend for UMAP col.cluster with numeric ordering
    cluster_counts_umap <- table(spe[[col.cluster]])
    cluster_nums <- as.numeric(gsub("[^0-9]", "", names(cluster_counts_umap)))
    sorted_indices <- order(cluster_nums)
    cluster_labels_umap <- paste0(names(cluster_counts_umap)[sorted_indices], " (N=", cluster_counts_umap[sorted_indices], ")")
    spe[[paste0(col.cluster, "_labeled")]] <- factor(
      spe[[col.cluster]],
      levels = names(cluster_counts_umap)[sorted_indices],
      labels = cluster_labels_umap
    )
    #r4 <- scater::plotReducedDim(spe, dimred="UMAP", colour_by=paste0(col.cluster, "_labeled"))  + 
    #  ggtitle("UMAP - SNNGraphParam") +
    #  labs(colour = col.cluster)
    spe[[paste0(col.cluster, "_labeled")]] <- NULL

    #(r1 | r2) / (r3 |r4)

    #r5 <- scater::plotReducedDim(spe, dimred="UMAP", colour_by="sizeFactor")  + ggtitle("UMAP :: sizeFactor")
    r6 <- scater::plotReducedDim(spe, dimred=use.tsne, colour_by="sizeFactor")  + ggtitle(glue("{use.tsne} :: sizeFactor"))

    #r5 + r6
    
    # Cleanup: Collect garbage after all plot generation
    gc(verbose = FALSE)

    # Extract metrics data for consolidation
    # Get cluster sizes using numeric cluster IDs
    cluster_sizes <- data.frame(
      cluster = as.numeric(names(table(clusters))),
      size = as.numeric(table(clusters))
    )
    
    # Calculate mean and SD for silhouette width by cluster
    # Extract numeric cluster ID from labeled factor
    df_sil_numeric <- df_sil
    df_sil_numeric$cluster <- as.numeric(gsub("C(\\d+).*", "\\1", as.character(df_sil_numeric$cluster)))
    sil_stats <- aggregate(width ~ cluster, data = df_sil_numeric, FUN = function(x) c(mean(x), sd(x)))
    sil_stats <- data.frame(
      cluster = as.numeric(sil_stats$cluster),
      silhouette_width = sil_stats$width[, 1],
      silhouette_sd = sil_stats$width[, 2]  # Keep raw SD, not -log10
    )
    
    # Calculate mean and SD for purity by cluster
    # Extract numeric cluster ID from labeled factor
    df_pur_numeric <- df_pur
    df_pur_numeric$cluster <- as.numeric(gsub("C(\\d+).*", "\\1", as.character(df_pur_numeric$cluster)))
    pur_stats <- aggregate(purity ~ cluster, data = df_pur_numeric, FUN = function(x) c(mean(x), sd(x)))
    pur_stats <- data.frame(
      cluster = as.numeric(pur_stats$cluster),
      purity = pur_stats$purity[, 1],
      purity_sd = pur_stats$purity[, 2]  # Keep raw SD, not -log10
    )
    
    # Extract numeric cluster ID from df_rmsd labeled factor before merging
    df_rmsd_numeric <- df_rmsd
    df_rmsd_numeric$cluster <- as.numeric(gsub("C(\\d+).*", "\\1", as.character(df_rmsd_numeric$cluster)))
    
    # Merge all metrics by numeric cluster ID
    metrics_df <- merge(cluster_sizes, sil_stats, by = "cluster", all = TRUE)
    metrics_df <- merge(metrics_df, pur_stats, by = "cluster", all = TRUE)
    metrics_df <- merge(metrics_df, df_rmsd_numeric, by = "cluster", all = TRUE)
    
    # Convert numeric cluster to labeled cluster names (C1, C2, etc.)
    metrics_df$cluster <- paste0("C", metrics_df$cluster)
    
    metrics_df$sample <- x
    metrics_df$col_cluster <- col.cluster
    
    # Reorder columns: sample, col_cluster, cluster, size, then metrics with SD
    metrics_df <- metrics_df[, c("sample", "col_cluster", "cluster", "size", "silhouette_width", "silhouette_sd", "purity", "purity_sd", "rmsd")]

    # Add number of HVGs for this sample
    hvg_file <- glue("{path}step3-top_hvgs_{percent.hvg}.tsv")
    if (file.exists(hvg_file)) {
      hvg_df <- fread(hvg_file, sep = "\t", data.table = FALSE)
      n_hvgs <- nrow(hvg_df) - 1  # Minus 1 as requested
      metrics_df$n_hvgs <- n_hvgs
    } else {
      print(glue("Warning: HVG file not found for {x}: {hvg_file}"))
      metrics_df$n_hvgs <- NA_integer_
    }

    # Reorder columns with n_hvgs
    metrics_df <- metrics_df[, c("sample", "col_cluster", "cluster", "size", "n_hvgs", "silhouette_width", "silhouette_sd", "purity", "purity_sd", "rmsd")]

    # Extract Patient_ID from sample (part before first "-")
    patient_id <- sub("-.*", "", x)
    metrics_df$patient_id <- patient_id
    
    # Reorder columns with patient_id as first column
    metrics_df <- metrics_df[, c("patient_id", "sample", "col_cluster", "cluster", "size", "n_hvgs", "silhouette_width", "silhouette_sd", "purity", "purity_sd", "rmsd")]



    # Save metrics to TSV
    write.table(metrics_df,
      file = glue("{path}/step5-metrics-{col.cluster}.tsv"),
      sep = "\t",
      row.names = FALSE,
    )
    
    # Clear temporary metric objects before saveRDS
    hvg_df <- NULL
    gc(verbose = FALSE)

    saveRDS(spe, file = glue ("{path}step5-clust.rds"))

    # Clear SPE object from memory after saving
    spe <- NULL
    gc(verbose = FALSE)
    
    p_empty <- ggplot() + theme_void()

    # Prepare plot lists - include alternative plots if they exist
    #plot1_list <- list(p2.pdf)
    plot2_list <- list(p2.png, p_rmsd , p_sil, p_pur, p_pca , r2, p_empty, r6 )
    plot_r2_list <- list(r2)

    # Clean up plot objects and large dataframes before returning
    p2.pdf <- NULL
    p_pca <- NULL
    r2 <- NULL
    dataframe.geoloc <- NULL
    df_sil <- NULL
    df_pur <- NULL
    df_rmsd <- NULL
    df_sil_numeric <- NULL
    df_pur_numeric <- NULL
    df_rmsd_numeric <- NULL
    cluster_sizes <- NULL
    sil_stats <- NULL
    pur_stats <- NULL
    
    # Collect garbage before returning
    gc(verbose = FALSE)

    list(#plot1 = plot1_list,
         plot2 = plot2_list,
         #plot_r2 = plot_r2_list,
         metrics = metrics_df)

  })
},.progress=TRUE,.options = furrr::furrr_options(seed = FALSE))


# plot1  <- unlist(lapply(plots, `[[`, "plot1"), recursive = FALSE)

#  ggexport(
#    plotlist = plot1,
#    filename = glue ("{graph.dir}/Rplots-step5-{col.cluster}-plot1-{start.idx.sample}-{end.idx.sample}.pdf"),
#    nrow = 2,
#    ncol = 2,
#    res = 300
#  )

plotsRaw  <- unlist(lapply(plots, `[[`, "plot2"))
ggexport(
  plotlist = plotsRaw,
  filename = glue ("{graph.dir}/Rplots-step5-{col.cluster}-plot2-{start.idx.sample}-{end.idx.sample}.pdf"),
  nrow = 2,
  ncol = 2,
  res = 300
)

# # Export r2 plots separately
# plot_r2 <- unlist(lapply(plots, `[[`, "plot_r2"), recursive = FALSE)
# ggexport(
#   plotlist = plot_r2,
#   filename = glue("{graph.dir}/Rplots-step5-{use.dimred}-{col.cluster}-plot3-{start.idx.sample}-{end.idx.sample}.pdf"),
#   nrow = 2,
#   ncol = 2,
#   res = 300
# )

# Extract and consolidate all metrics
all_metrics <- do.call(rbind, lapply(plots, `[[`, "metrics"))
rownames(all_metrics) <- NULL

write.table(all_metrics,
  file = glue("{graph.dir}/step5-metrics-{col.cluster}-{start.idx.sample}-{end.idx.sample}.tsv"),
  sep = "\t",
  row.names = FALSE,
)

# Create boxplots for all metrics
plot_size <- ggplot(all_metrics, aes(x = "", y = size)) +
  geom_text(aes(label = gsub("C", "", cluster), color = sample),
            position = position_jitter(width = 0.2),
            size = 3,
            vjust = -0.5) +
  labs(title = "Cluster Size Distribution", x = "Cluster", y = "Size") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),       
        legend.text = element_text(size = 7),
        legend.key.size = unit(0.1, "in"),
        legend.spacing.y = unit(0.05, "in")) +
        guides(color = guide_legend(
  override.aes = list(label = "#", size = 3)
))

plot_sil_width <- ggplot(all_metrics, aes(x = "", y = silhouette_width)) +
  geom_text(aes(label = gsub("C", "", cluster), color = sample),
            position = position_jitter(width = 0.2),
            size = 3,
            vjust = -0.5) +
  labs(title = "Silhouette Width Distribution", x = "Cluster", y = "Silhouette Width") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),       
        legend.text = element_text(size = 7),
         legend.key.size = unit(0.1, "in"),
        legend.spacing.y = unit(0.05, "in")) +
        guides(color = guide_legend(
  override.aes = list(label = "#", size = 3)
))

plot_sil_sd <- ggplot(all_metrics, aes(x = "", y = silhouette_sd)) +
  geom_text(aes(label = gsub("C", "", cluster), color = sample),
            position = position_jitter(width = 0.2),
            size = 3,
            vjust = -0.5) +
  labs(title = "Silhouette SD (-log10) Distribution", x = "Cluster", y = "-log10(Silhouette SD)") +
  theme_bw()  +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),       
        legend.text = element_text(size = 7),
        legend.key.size = unit(0.1, "in"),
        legend.spacing.y = unit(0.05, "in")) +
        guides(color = guide_legend(
  override.aes = list(label = "#", size = 3)
))

plot_purity <- ggplot(all_metrics, aes(x = "", y = purity)) +
  geom_text(aes(label = gsub("C", "", cluster), color = sample),
            position = position_jitter(width = 0.2),
            size = 3,
            vjust = -0.5) +
  labs(title = "Purity Distribution", x = "Cluster", y = "Purity") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),       
        legend.text = element_text(size = 7),
        legend.key.size = unit(0.1, "in"),
        legend.spacing.y = unit(0.05, "in")) +
        guides(color = guide_legend(
  override.aes = list(label = "#", size = 3)
))

plot_purity_sd <- ggplot(all_metrics, aes(x = "", y = purity_sd)) +
  geom_text(aes(label = gsub("C", "", cluster), color = sample),
          position = position_jitter(width = 0.2),
          size = 3,
          vjust = -0.5) +
  labs(title = "Purity SD (-log10) Distribution", x = "Cluster", y = "-log10(Purity SD)") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),       
        legend.text = element_text(size = 7),
        legend.key.size = unit(0.1, "in"),
        legend.spacing.y = unit(0.05, "in")) +
        guides(color = guide_legend(
  override.aes = list(label = "#", size = 3)
))

plot_rmsd <- ggplot(all_metrics, aes(x = "", y = rmsd)) +
  geom_text(aes(label = gsub("C", "", cluster), color = sample),
            position = position_jitter(width = 0.2),
            size = 3,
            vjust = -0.5) +
  labs(title = "RMSD Distribution", x = "Cluster", y = "RMSD") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),       
        legend.text = element_text(size = 7),
         legend.key.size = unit(0.1, "in"),
        legend.spacing.y = unit(0.05, "in")) +
        guides(color = guide_legend(
  override.aes = list(label = "#", size = 3)
))

print("=======================PCA On Metrics=======================")
metrics_numeric <- all_metrics[, c("size", "silhouette_width", "silhouette_sd", "purity", "purity_sd", "rmsd")]
pca_columns <- c("silhouette_width", "purity", "rmsd")
pca_input <- metrics_numeric[, pca_columns, drop = FALSE]
finite_rows <- if (nrow(pca_input) > 0) {
  complete.cases(pca_input) & apply(pca_input, 1, function(row) all(is.finite(row)))
} else {
  logical()
}
pca_input <- pca_input[finite_rows, , drop = FALSE]
pca_row_indices <- which(finite_rows)
variable_columns <- vapply(pca_input, function(values) {
  length(unique(values)) > 1L && is.finite(stats::sd(values)) && stats::sd(values) > 0
}, logical(1))
pca_input <- pca_input[, variable_columns, drop = FALSE]

if (nrow(pca_input) >= 3L && ncol(pca_input) >= 2L) {
  pca_result <- prcomp(pca_input, scale. = TRUE)
  pca_data <- as.data.frame(pca_result$x)
  pca_data$col_cluster <- all_metrics$col_cluster[pca_row_indices]
  pca_data$sample <- all_metrics$sample[pca_row_indices]
  pca_data$cluster_label <- gsub("C", "", all_metrics$cluster[pca_row_indices])

  var_explained <- (pca_result$sdev^2 / sum(pca_result$sdev^2)) * 100
  pc1_var <- round(var_explained[1], 2)
  pc2_var <- round(var_explained[2], 2)

  plot_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = sample)) +
    geom_text(aes(label = cluster_label), size = 3) +
    labs(
      title = "PCA of Cluster Metrics",
      x = paste0("PC1 (", pc1_var, "%)"),
      y = paste0("PC2 (", pc2_var, "%)")
    ) +
    theme_bw() +
    theme(legend.position = "right",
          legend.text = element_text(size = 7),
          legend.key.size = unit(0.1, "in"),
          legend.spacing.y = unit(0.05, "in")) +
    guides(color = guide_legend(override.aes = list(label = "#", size = 3)))
} else {
  message("Skipping metrics PCA: fewer than 3 complete rows or fewer than 2 variable metrics")
  plot_pca <- ggplot() +
    annotate("text", x = 0, y = 0, label = "PCA unavailable: insufficient metric variation") +
    labs(title = "PCA of Cluster Metrics") +
    theme_void()
}

# Export all boxplots to PDF
#metrics_plots <- list(plot_size, plot_sil_width, plot_sil_sd, plot_purity, plot_purity_sd, plot_rmsd, plot_pca)
metrics_plots <- list(plot_size, plot_sil_width, plot_purity, plot_rmsd, plot_pca)

ggexport(
  plotlist = metrics_plots,
  filename = glue("{graph.dir}/Rplots-step5-metrics-{col.cluster}-{start.idx.sample}-{end.idx.sample}.pdf"),
  nrow = 2,
  ncol = 2,
  res = 300
)


