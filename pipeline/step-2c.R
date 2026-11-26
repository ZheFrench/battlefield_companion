suppressPackageStartupMessages({
library(SpatialExperiment)
library(glue)
library(ggplot2)
library(ggtext)
library(data.table)
library(colorspace)#https://colorspace.r-forge.r-project.org/articles/colorspace.html
library(scran) # Feature selection (getTopHVGs)
library(scater) # Dimensionality reduction + plot
library(ggspavis)
library(bluster) # Clustering Methods Bioconductor
library(scry) # Small-Count Analysis Methods for High-Dimensional Data
library(patchwork)
library(ggpubr)
library(circlize)
library(ComplexHeatmap)
library(purrr)
library(tidyr)
library(stringr)
library(anndata)
library(sceasy)
library(reticulate)
library(purrr)
library(scales)
library(matrixStats)
#use_virtualenv("R-4.4.1")
#py_install("scanpy")
#conda install anndata -c bioconda
#conda install scanpy -c bioconda
#conda install loompy  -c bioconda
#devtools::install_github("cellgeni/sceasy")
#install_tensorflow(extra_packages = "tensorflow-probability")
library(BisqueRNA)
library(SingleR)
#devtools::install_github("Irrationone/cellassign")
library(spacexr)# RCTD need reference
library(reshape2)
library(consensusOV)
#devtools::install_github("bhklab/consensusOV")
#library(biomaRt)
library(fs)
library(dplyr)
library(fs)
library(here)
library(furrr)
library(withr)
})
#######################################################################################
#######################################################################################
#########################                                           ###################

#                                 Cell Type Annotation


#########################                                           ###################
#######################################################################################
#######################################################################################

#https://lmweber.org/OSTA/pages/seq-workflow-visium-crc.html
#(bisqueRNA)PanglaoDB or CellMarker
#https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2023.1194745/full
#Other resources :
#https://omnideconv.org/immunedeconv/
#https://github.com/lmweber/deconvolution-papers
#https://github.com/ba306/immune-cell-signature-discovery-classiﬁcation-paper/blob/main/gene_lists_papers
#/all_immune_cell_signatures_curated.txt
#OpenBLAS Warning : Detect OpenMP Loop and this application may hang. Please rebuild the library with USE_OPENMP=1 option #2863
#sudo apt-get install libopenblas-base libopenmpi-dev

source("config.R")
source("./functions.R")
#OpenBLAS Warning : Detect OpenMP Loop and this application may hang. Please rebuild the library with USE_OPENMP=1 option #2863
#sudo apt-get install libopenblas-base libopenmpi-dev

cfg   <- getOption("project.cfg")

base.dir <- glue("{cfg$paths$project_root}/{cfg$paths$input}/")
output.dir.name <- glue("{cfg$paths$project_root}/{cfg$paths$output}/")
file.cutoff <- cfg$threshold
tmp <- cfg$paths$tmp
file.signature <- cfg$signature
print(file.signature)	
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
col.celltype 		 <- if(length(args) >= 4) args[4] else "cell.type"
col.cluster 		 <- if(length(args) >= 5) args[5] else "cluster"

plan(multisession, workers = num.workers)  # adapte le nombre de workers

# cell type and consensus annotated keep legend have no setted option

size.png <- 1.2
size.pdf <- 1.5

annotation <- fread(glue("{base.dir}/{file.signature}"),sep=",",data.table=F)

list <- as.list(annotation)
annotation.dataframe <- data.frame(stack(list))
annotation.dataframe <- annotation.dataframe[annotation.dataframe$values!="",] 
annotation.dataframe <- annotation.dataframe[,c("ind","values")] 
colnames(annotation.dataframe) <- c("CELLPOP","SYMBOL")
annotation.dataframe$CELLPOP <- as.character(annotation.dataframe$CELLPOP)
# Remove Spleen.Immune, Test and Red.Blood.Cell globally (not enough markers for reliable inference)
annotation.dataframe <- annotation.dataframe[annotation.dataframe$CELLPOP != "Spleen.Immune" & annotation.dataframe$CELLPOP != "Test" & annotation.dataframe$CELLPOP != "Red.Blood.Cell", ]

unique.celltypes <- unique(annotation.dataframe$CELLPOP)
N.cell.type <- length(unique.celltypes)

# Cell types tagged "#Cc" (patient/sample-specific clusters) always get a blue,
# so they're visually distinguishable at a glance from the "real" cell types below.
# See COLOR-PALETTE-TRUBETSKOY.md.
blues11 <- c("#000019", "#00002E", "#000043", "#000058", "#00006D", "#000082",
             "#000097", "#0000AC", "#0000C1", "#0000D6", "#0000EB")
is.blue.celltype <- grepl("#Cc", unique.celltypes, fixed = TRUE)
if (sum(is.blue.celltype) > length(blues11)) {
  stop(glue("Not enough colors in blues11 ({length(blues11)}) for {sum(is.blue.celltype)} '#Cc' cell types."))
}

# Define fixed colors for the remaining cell types
# 'alphabet' only provides 26 distinct colors, so we cap it there and
# add 10 extra hardcoded colors on top for any cell types beyond 26
extra.colors <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E",
                   "#E6AB02", "#A6761D", "#666666", "#8DD3C7", "#FB8072")
n.other.celltype <- N.cell.type - sum(is.blue.celltype)
pal.other <- c(unname(pals::alphabet(min(n.other.celltype, 26))), extra.colors)[1:n.other.celltype] #watlington trubetskoy
pal.other[pal.other == "#ffffff"] <- "#8a274a"

pal.celltype <- character(N.cell.type)
pal.celltype[is.blue.celltype]  <- blues11[seq_len(sum(is.blue.celltype))]
pal.celltype[!is.blue.celltype] <- pal.other

celltype_color_mapping <- setNames(
  c(pal.celltype, "#e2dbce"),
  c(unique.celltypes, "Undefined")
)

print(celltype_color_mapping)
seed_map <- setNames(thresholds$seed.sample, thresholds$ID)

future_walk(samples[start.idx.sample:end.idx.sample], function(x) {
	with_seed(seed_map[[as.character(x)]], {

		print(x)
		sample.dir <- x
		print(sample.dir)
		print(output.dir.name)
		path <- glue("{output.dir.name}{sample.dir}/")
		spe <- readRDS(glue ("{path}step5-clust.rds") )
		#spe <- readRDS(glue ("{path}step2a-lognorm.rds") )

		col.gene.name <- "Symbol"

		# Create a dataframe to pass to find.markers
		genes <- rownames(rowData(spe))
		class(genes)
		names(genes) <- rowData(spe)[[col.gene.name]]
		genes <- stack(genes)
		genes$ind <- as.character(genes$ind)  # <- make symbols character
		rownames(genes) <- genes[,1]

		matrix <- as.matrix(logcounts(spe))
		rownames(matrix) <- genes[,2]
		genes <- NULL  # No longer needed
		
		# Keep only first occurrence of duplicate symbols
		matrix <- matrix[!duplicated(rownames(matrix)), ]

		#annotation.dataframe[!annotation.dataframe$SYMBOL %in% rownames(matrix),"SYMBOL"]

		print("BisqueRNA...") # cell type proportions using PCA
		print("genes not taken in account : ")
		
		# Filter zero variance genes BEFORE creating ExpressionSet (like BisqueRNA does internally)
		gene_vars <- matrixStats::rowVars(matrix)
		indices <- (gene_vars != 0) & (!is.na(gene_vars))
		genes_filtered_count <- sum(!indices)
		if (genes_filtered_count > 0) {
		  cat(sprintf("Filtered %i zero variance genes.\n", genes_filtered_count))
		}
		matrix_filtered_for_bisque <- matrix[indices, , drop = FALSE]
		if (nrow(matrix_filtered_for_bisque) == 0) {
		  stop(glue("No genes left after filtering for sample {x}."))
		}
		
		#rownames(matrix[duplicated(rownames(matrix)),])
		#bulk.eset <- Biobase::ExpressionSet(assayData = matrix[!duplicated(rownames(matrix)),])
		bulk.eset <- Biobase::ExpressionSet(assayData = matrix_filtered_for_bisque)
		matrix <- NULL  # Free original matrix
		gc(verbose = FALSE)  # Force garbage collection after large matrix operations
		
		# First pass: filter Red.Blood.Cell and Follicular.DC for min_gene = 5 (only 2 genes)
	    #annotation.dataframe.filtered <- annotation.dataframe[annotation.dataframe$CELLPOP != "Red.Blood.Cell" , ]
		# Initialisation des poids (REQUIRED for BisqueRNA)
		annotation.dataframe$WEIGHT <- 1

		# [CUSTOM FILTERS DISABLED] Donner un poids plus important à MYH11 et CPLX3
		# annotation.dataframe$WEIGHT[annotation.dataframe$SYMBOL == "MYH11"] <- 2
		# annotation.dataframe$WEIGHT[annotation.dataframe$SYMBOL == "CPLX3"] <- 2

		#print(annotation.dataframe)

		#print(table(annotation.dataframe$CELLPOP))
		min_gene <- 5
		# Capture BisqueRNA output to extract percentage
		res <- BisqueRNA::MarkerBasedDecomposition(
		bulk.eset, 
		markers = annotation.dataframe,
		ct_col = "CELLPOP",
		w_col = "WEIGHT",
		gene_col="SYMBOL",
		weighted=TRUE,
		min_gene = min_gene,  
		unique_markers = FALSE
		)
		
		
		# Reproduce BisqueRNA calculation to extract clean gene counts and percentages
		bisque_quality_df <- data.frame(
		  cell_type = character(),
		  total.gene.sig = numeric(),
		  gene.used = numeric(),
		  gene.used.correlated = numeric(),
		  percentage.gene.used = numeric(),
		  percentage.gene.used.correlation = numeric(),
		  flip = logical(),
		  percentage.PC1 = numeric(),
		  stringsAsFactors = FALSE
		)
		
		# Use the same filtered matrix that was passed to BisqueRNA
		# (zero variance genes already removed above)
		
		# Get unique cell types from filtered annotation
		cell_types_filtered <- unique(annotation.dataframe$CELLPOP)

		# Collect per-spot PCA scores (marker genes only) for the QC plot below
		pca_plot_data <- list()
		pca_pct1_map <- list()
		# Exact genes BisqueRNA selected (the "ng" subset) per cell type, for median_expr below
		genes_used_list <- list()

		for (ct in cell_types_filtered) {
		  # Reproduce BisqueRNA::GetCTP() exactly (same gene order as annotation.dataframe,
		  # same weighted GetNumGenesWeighted() gene-count auto-selection).
		  # total.gene.sig = total signature size; gene.used = ng, the subset BisqueRNA
		  # actually used (matches its "Using N genes for cell type X" message).
		  tryCatch({
		    markers_ct <- annotation.dataframe[annotation.dataframe$CELLPOP == ct, , drop = FALSE]
		    ctm <- make.unique(as.character(markers_ct$SYMBOL))
		    common_markers <- intersect(ctm, rownames(matrix_filtered_for_bisque))

		    expr_ct_t <- t(matrix_filtered_for_bisque[common_markers, , drop = FALSE])

		    ctw <- markers_ct$WEIGHT
		    names(ctw) <- ctm
		    ctw <- ctw[common_markers]

		    # total.gene.sig = size of the global signature (all marker genes for this
		    # cell type found in the bulk matrix), independent of how many BisqueRNA uses
		    clen <- length(common_markers)
		    max_gene <- length(common_markers)
			
		    ng <- BisqueRNA:::GetNumGenesWeighted(expr_ct_t, ctw, min.gene = min_gene, max.gene = max_gene)
		    expr_ct_t <- expr_ct_t[, 1:ng, drop = FALSE]
		    ctw <- ctw[1:ng]
		    genes_used_list[[ct]] <- colnames(expr_ct_t)

		    pca_ret <- BisqueRNA:::EstimatePCACellTypeProportions(expr_ct_t, weighted = TRUE, w = ctw)
		    pc1 <- pca_ret$pcs[, 1]

		    # % of variance explained by PC1 (eigenvalue-based, same convention as the QC plot axes)
		    pct_pc1 <- round(pca_ret$sdev[1] / sum(pca_ret$sdev) * 100, 1)

		    # Calculate correlations with PC1
		    cors <- stats::cor(expr_ct_t, pc1)
		    n_pos <- sum(cors[, 1] > 0)

		    # Flip the sign of PC1 if negatively correlated with most genes (BisqueRNA logic)
		    flipped <- n_pos / length(cors[, 1]) < 0.5
		    if (flipped) {
		      pc1 <- pc1 * -1
		      cors <- stats::cor(expr_ct_t, pc1)
		      n_pos <- sum(cors[, 1] > 0)
		    }

		    # Percentage of the BisqueRNA-selected subset (nrow(cors) == ng) that correlates with PC1
		    pct <- as.integer(100 * round(n_pos / nrow(cors), 2))

		    bisque_quality_df <- rbind(bisque_quality_df,
		                                data.frame(cell_type = ct,
		                                          total.gene.sig = clen,
		                                          gene.used = ng,
		                                          gene.used.correlated = n_pos,
		                                          percentage.gene.used = as.integer(100 * round(ng / clen, 2)),
		                                          percentage.gene.used.correlation = pct,
		                                          flip = flipped,
		                                          percentage.PC1 = pct_pc1,
		                                          stringsAsFactors = FALSE))

		    # Store PC1/PC2 scores (same genes BisqueRNA used) for the QC plot
		    if (ncol(pca_ret$pcs) >= 2) {
		      var_exp <- pca_ret$sdev[1:2] / sum(pca_ret$sdev) * 100
		      df_ct <- data.frame(
		        PC1 = pc1,
		        PC2 = pca_ret$pcs[, 2],
		        mean_expr = rowMeans(expr_ct_t)
		      )

		      pca_pct1_map[[ct]] <- pct_pc1
		      pca_plot_data[[ct]] <- ggplot(df_ct, aes(x = PC1, y = PC2, color = mean_expr)) +
		        geom_point(size = 0.6, alpha = 0.7) +
		        colorspace::scale_color_continuous_sequential(palette = "Viridis", rev = FALSE, name = "Mean\nmarker\nexpr", limits = c(0, 6), oob = scales::squish) +
		        labs(
		          title = sprintf("%s (%i/%i)", ct, ng, clen),
		          x = sprintf("PC1 (%.0f%%)", var_exp[1]),
		          y = sprintf("PC2 (%.0f%%)", var_exp[2])
		        ) +
		        theme_minimal() +
		        theme(
		          plot.title = element_text(size = 7, face = "bold"),
		          axis.text = element_blank(),
		          axis.ticks = element_blank(),
		          axis.title = element_text(size = 6),
		          legend.title = element_text(size = 6),
		          legend.text = element_text(size = 5),
		          legend.key.height = unit(0.15, "in"),
		          legend.key.width  = unit(0.08, "in")
		        )
		    }
		  }, error = function(e) {
		    # Silent error handling
		  })
		}

		# Marker-gene PCA QC plot: PC1 vs PC2 per cell type, colored by mean marker expression
		if (length(pca_plot_data) > 0) {
		  # Order subplots by % variance explained by PC1 (descending)
		  pca_plot_data <- pca_plot_data[order(unlist(pca_pct1_map[names(pca_plot_data)]), decreasing = TRUE)]

		  p.marker.pca <- patchwork::wrap_plots(pca_plot_data) +
		    patchwork::plot_layout(guides = "collect") +
		    patchwork::plot_annotation(title = glue("Marker-gene PCA by cell type — {x}"))

		  ggsave(
		    glue("{path}/step2c-marker-pca.png"),
		    plot = p.marker.pca,
		    width = 8,
		    height = 6,
		    units = "in",
		    dpi = 300,
		    bg = "white"
		  )
		  p.marker.pca <- NULL
		}
		pca_plot_data <- NULL
		pca_pct1_map <- NULL

		# Order by percentage (descending)
		bisque_quality_df <- bisque_quality_df[order(bisque_quality_df$percentage.gene.used.correlation, decreasing = TRUE), ]
		rownames(bisque_quality_df) <- NULL
		
		print("BisqueRNA quality metrics (first pass - min_gene=5, reproduced):")
		print(bisque_quality_df)
		
	
		
		marker.based.estimates <- res$bulk.props
		marker.based.estimates <- as.data.frame(marker.based.estimates)
		# Simplify column names: A#1, A#2, A#3 -> A, B#1, B#2, B#3 -> B
		colnames(marker.based.estimates) <- sub("#.*", "", colnames(marker.based.estimates))
		
		# [CUSTOM FILTERS DISABLED] Exclude Undefined from results
		if ("Undefined" %in% colnames(marker.based.estimates)) {
		  marker.based.estimates <- marker.based.estimates[, colnames(marker.based.estimates) != "Undefined", drop = FALSE]
		}
		
		results <- t(marker.based.estimates)
		
		# Assign maximum proportion cell type (guaranteed to be a real cell type)
		new.labels <- colnames(results)[max.col(results)]
		spe[[col.celltype]] <- new.labels
		res <- NULL  # Free BisqueRNA result
		gc(verbose = FALSE)

		# Add median expression of marker genes for each cell type: once over the full
		# signature (total.gene.sig genes), once over only the genes BisqueRNA used (gene.used = ng)
		bisque_quality_df$median_expr <- NA
		bisque_quality_df$median_expr.gene.used <- NA
		bisque_quality_df$n_spots <- NA

		for (i in seq_len(nrow(bisque_quality_df))) {
		  ct <- bisque_quality_df$cell_type[i]
		  spots_with_ct <- which(new.labels == ct)

		  if (length(spots_with_ct) > 0) {
		    # Get marker genes for this cell type
		    genes_ct <- annotation.dataframe[
		      annotation.dataframe$CELLPOP == ct, "SYMBOL"
		    ]

		    # Filter expression matrix for these genes and spots
		    expr_subset <- matrix_filtered_for_bisque[
		      rownames(matrix_filtered_for_bisque) %in% genes_ct,
		      spots_with_ct,
		      drop = FALSE
		    ]

		    # Store number of spots
		    bisque_quality_df$n_spots[i] <- length(spots_with_ct)

		    # Calculate median expression across all genes (full signature) and spots
		    if (nrow(expr_subset) > 0) {
		      bisque_quality_df$median_expr[i] <- median(expr_subset)
		    }

		    # Same, restricted to the genes BisqueRNA actually used (gene.used = ng)
		    genes_used_ct <- genes_used_list[[ct]]
		    if (!is.null(genes_used_ct)) {
		      expr_subset_used <- matrix_filtered_for_bisque[
		        rownames(matrix_filtered_for_bisque) %in% genes_used_ct,
		        spots_with_ct,
		        drop = FALSE
		      ]
		      if (nrow(expr_subset_used) > 0) {
		        bisque_quality_df$median_expr.gene.used[i] <- median(expr_subset_used)
		      }
		    }
		  }
		}
		genes_used_list <- NULL
		print("BisqueRNA quality metrics (first pass - min_gene=5, reproduced):")
		print(bisque_quality_df)

		# [CUSTOM FILTERS DISABLED] Identify low-quality cell types based on multiple criteria
		# low_quality_mask <- (bisque_quality_df$gene.used.correlated < 5) |
		#                     (bisque_quality_df$median_expr.gene.used < 0.1) | # on pourrait utiliser la médiane de random
		#                     (bisque_quality_df$n_spots <= 1)
		# low_quality_celltypes <- bisque_quality_df$cell_type[low_quality_mask]
		low_quality_celltypes <- c()  # [CUSTOM FILTERS DISABLED: empty list]
		
		# Add set.NA column to track which cell types were marked as Undefined
		bisque_quality_df$set.NA <- FALSE  # [CUSTOM FILTERS DISABLED]
		
		# [CUSTOM FILTERS DISABLED] Replace low-quality annotations with "Undefined" in spe
		# if (length(low_quality_celltypes) > 0) {
		#  	spe[[col.celltype]][spe[[col.celltype]] %in% low_quality_celltypes] <- "Undefined"
		# }
		
		print("BisqueRNA quality metrics (first pass - min_gene=5, reproduced):")
		#print(bisque_quality_df)
		saveRDS(marker.based.estimates, file = glue ("{path}step2c-BisQueRNA-cellType.rds"))
		write.table(bisque_quality_df, file = glue ("{path}step2c-BisQueRNA-quality.tsv"), sep = "\t", row.names = FALSE)

		marker.based.estimates <- NULL
		results <- NULL  # Free first pass results
		gc(verbose = FALSE)

		# Create a summary table with cell type counts per cluster
		# Get all unique signatures from annotation (including Undefined)
		all_signatures <- c(unique(annotation.dataframe$CELLPOP), "Undefined")
		
		# Get patient ID from thresholds or extract from sample ID (part before first "-")
		patient_id <- thresholds$patient_id[thresholds$ID == x]
		if (length(patient_id) == 0) patient_id <- sub("-.*", "", x)  # Extract part before "-"
		
		# Initialize summary dataframe with fixed columns
		summary_df <- data.frame(
		  Patient_ID = character(),
		  Sample = character(),
		  Cluster = character(),
	  TotalClusterSize = integer(),  # Add true cluster size column
	  stringsAsFactors = FALSE
	)
	
	# Add columns for each signature (maintain order)
	for (sig in all_signatures) {
	  summary_df[[sig]] <- integer()
	}
	
	# Get unique clusters and iterate
	unique_clusters <- unique(spe[[col.cluster]])
	
	for (clust in sort(unique_clusters)) {
	  cluster_spots <- which(spe[[col.cluster]] == clust)
	  ct_vector <- spe[[col.celltype]][cluster_spots]
	  
	  # Count each signature and get total cluster size (before any filtering)
	  row_data <- list(
	    Patient_ID = patient_id, 
	    Sample = x, 
	    Cluster = as.character(clust),
	    TotalClusterSize = length(cluster_spots)  # True size of cluster
	  )
	  for (sig in all_signatures) {
	    row_data[[sig]] <- sum(ct_vector == sig)
	  }
	  summary_df <- rbind(summary_df, as.data.frame(row_data, stringsAsFactors = FALSE))
	}
	
	# Save summary as TSV
	write.table(summary_df, file = glue("{path}step2c-annotation-summary.tsv"), 
	            sep = "\t", row.names = FALSE, quote = FALSE)
	
	# Filter out low-quality cell types from summary_df for visualization and calculations
	# Only remove columns that actually exist in summary_df
	cols_to_remove <- intersect(low_quality_celltypes, colnames(summary_df))
	bisque_quality_df <- NULL  # Free quality dataframe before large operations
	
	# Create name mapping to restore original cell type names (e.g., "Fibroblast.FN1+" stays "Fibroblast.FN1+")
	# Maps make.names() transformed names back to original names
	name_mapping <- setNames(all_signatures, make.names(all_signatures))
	
	summary_df_filtered <- summary_df %>%
	  select(-all_of(cols_to_remove))
	summary_df <- NULL  # Free unfiltered summary after filtering
	summary_long <- summary_df_filtered %>%
	  pivot_longer(cols = -c(Patient_ID, Sample, Cluster, TotalClusterSize), 
	               names_to = "CellType", 
	               values_to = "Count") %>%
	  # Restore original CellType names (with +, etc.)
	  mutate(CellType = ifelse(CellType %in% names(name_mapping), 
	                            name_mapping[CellType],
	                            CellType)) %>%
	  mutate(Percentage = 100 * Count / TotalClusterSize)
	
	print(summary_long)

	# Export Patient_ID, Sample, Cluster, TotalClusterSize and % of each cell type (wide format)
	percent_summary <- summary_long %>%
	  select(Patient_ID, Sample, Cluster, TotalClusterSize, CellType, Percentage) %>%
	  pivot_wider(names_from = CellType, values_from = Percentage, values_fill = 0)

	# Majority cell type per cluster -- same fallback rule as the cluster_major_col plot below:
	# prefer the most common non-Undefined cell type; only report Undefined if nothing else is present.
	major_summary <- summary_long %>%
	  group_by(Patient_ID, Sample, Cluster) %>%
	  mutate(has_defined = any(CellType != "Undefined" & Count > 0)) %>%
	  filter(!has_defined | CellType != "Undefined") %>%
	  slice_max(Percentage, n = 1, with_ties = FALSE) %>%
	  ungroup() %>%
	  select(Patient_ID, Sample, Cluster, Major_CellType = CellType, Major_Percentage = Percentage)

	percent_summary <- percent_summary %>%
	  left_join(major_summary, by = c("Patient_ID", "Sample", "Cluster")) %>%
	  relocate(Major_CellType, Major_Percentage, .after = TotalClusterSize)

	write.table(percent_summary, file = glue("{path}step2c-annotation-percent-summary.tsv"),
	            sep = "\t", row.names = FALSE, quote = FALSE)

	major_summary <- NULL

	percent_summary <- NULL

	summary_long <- summary_long %>%
	  filter(Count > 0)
	# Save long format for inspection
	write.table(summary_long, file = glue("{path}step2c-summary-long.tsv"),
	            sep = "\t", row.names = FALSE, quote = FALSE)

	# Barplot: % cell type composition per cluster, stacked to 100%
	cluster_order <- unique(summary_long$Cluster)
	cluster_order <- cluster_order[order(as.numeric(gsub("[^0-9]", "", cluster_order)))]
	cluster_order_labels <- paste0("C", gsub("[^0-9]", "", cluster_order))
	summary_long$Cluster <- factor(summary_long$Cluster, levels = cluster_order, labels = cluster_order_labels)

	p.cluster.composition <- ggplot(summary_long, aes(x = Cluster, y = Percentage, fill = CellType)) +
		geom_col(position = "stack", width = 0.9) +
		scale_fill_manual(values = celltype_color_mapping) +
		labs(x = "Cluster", y = "% of spots", fill = "Cell type") +
		coord_flip() +
		theme_minimal() +
		theme(
			legend.title = element_text(size = 7),
			legend.text = element_text(size = 7),
			legend.key.height = unit(0.08, "in"),
			legend.key.width  = unit(0.08, "in")
		)

	ggsave(
	      glue("{path}/step2c-cluster-composition.png"),
	         plot = p.cluster.composition,
	         width = 4,
	         height = 3,
	         units = "in",
	         dpi = 600,
	         bg = "transparent"
	   )
	p.cluster.composition <- NULL  # Free plot after saving

	summary_df_filtered <- NULL  # Free filtered summary after use

	summary_long <- NULL  # Free long format

		# Create cluster_major column: majority cell type per cluster (plain argmax, no threshold)
		cluster_major <- character(ncol(spe))
		unique_clusters <- unique(spe[[col.cluster]])

		for (clust in unique_clusters) {
		  cluster_spots <- which(spe[[col.cluster]] == clust)
		  ct_vector <- spe[[col.celltype]][cluster_spots]

		  ct_counts <- table(ct_vector)
		  major_ct <- names(ct_counts)[which.max(ct_counts)]

		  cluster_major[cluster_spots] <- major_ct
		}

		# Add column to spe
		spe[[paste0(col.cluster, "_major")]] <- cluster_major
		
		#for (ct in colnames(results) ){
		#	col.score <- paste0("BisqueRNA_",ct)
		#	spe[[col.score]] <- results[,ct]
		#}
	
		# col.cluster <- "cluster.slim"
		# # Add cluster counts to legend for spatial plot with numeric ordering
		# cluster_counts_tsne <- table(spe[[ "cluster.slim"]])
		# print(cluster_counts_tsne)
		# cluster_nums <- as.numeric(gsub("cluster", "", names(cluster_counts_tsne)))
		# sorted_indices <- order(cluster_nums)
		# cluster_labels_tsne <- paste0(names(cluster_counts_tsne)[sorted_indices], " (N=", cluster_counts_tsne[sorted_indices], ")")
		# spe[[paste0(col.cluster, "_labeled")]] <- factor(
		# spe[[col.cluster]],
		# levels = names(cluster_counts_tsne)[sorted_indices],
		# labels = cluster_labels_tsne
		# )
		# # Create palette subset: map only the labeled clusters that exist to their colors
		# pal_labeled <- setNames(
		# 	cluster_color_mapping[names(cluster_counts_tsne)[sorted_indices]],
		# 	cluster_labels_tsne
		# )
		# print(pal_labeled)

	# 	print(names(colData(spe)))
	# 	# CellType Colored  -- raw not taking account of cluster
	# 	p.slim <- ggspavis::plotVisium(spe, image =FALSE, annotate = paste0("cluster.slim", "_labeled"),   
	# 	legend_position = "right", point_size = size.pdf ,pal=pal_labeled) +
	# 	coord_fixed(expand = TRUE) + 
   #  #geom_point(shape = 21, size = size.png, stroke = 0.08, alpha = 1) +
   #   theme(
   #   strip.text = element_blank(),
   #    #strip.text = element_text(margin = margin(0, 0, 0.5, 0, "lines"), size = 3),
   #    text = element_text(size = 11),
   #    legend.title = element_text(size = 11),
   #    legend.text = element_text(size = 11),
   #    legend.key.size = unit(0.25, "in"),
   #    legend.spacing.y = unit(0.1, "in")
   #  )

	adaptive_size_png <- thresholds$size.spot[thresholds$ID == x]
	cat(sprintf("Sample %s — png size=%.3f\n", x, adaptive_size_png))

	# Create palette subset: map only the labeled celltype
	celltype_counts <- table(spe[[col.celltype]])
	# Trier par ordre décroissant du nombre
	sorted_indices_ct <- order(celltype_counts, decreasing = TRUE)
	celltype_nums <- names(celltype_counts)[sorted_indices_ct]
	celltype_labels <- paste0(celltype_nums, " (N=", celltype_counts[celltype_nums], ")")
	celltype_labels <- highlight_labels_by_pattern(celltype_labels)
	spe[[paste0(col.celltype, "_labeled")]] <- factor(
		spe[[col.celltype]],
		levels = celltype_nums,
		labels = celltype_labels
	)
	pal_celltype_labeled <- setNames(
		celltype_color_mapping[celltype_nums],
		celltype_labels
	)
	
	p.celltype.pdf <- ggspavis::plotVisium(spe, image =FALSE, annotate = paste0(col.celltype, "_labeled"),
		legend_position = "right", point_size = size.pdf ,pal=pal_celltype_labeled) +
		#ggtitle(x) +
		coord_fixed(expand = TRUE) +
		labs(fill = "Major Cell Type per Spot") +
		guides(
		fill = guide_legend(
		ncol = 1,
		keyheight = unit(0.08, "in"),
		keywidth  = unit(0.08, "in"),
		override.aes = list(size = 1.5)
		)) +
		theme(
		legend.title = element_text(size = 7),
		legend.text = ggtext::element_markdown(size = 7),
		legend.key.height = unit(0.08, "in"),
		legend.key.width  = unit(0.08, "in")
		)

    	p.celltype.png <- ggspavis::plotVisium(spe,image =FALSE, annotate = paste0(col.celltype, "_labeled"),
		legend_position = "right", point_size = adaptive_size_png ,pal=pal_celltype_labeled) +
		#ggtitle(x) +
		coord_fixed(expand = TRUE) +
		labs(fill = "Major Cell Type per Spot") +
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
  legend.text = ggtext::element_markdown(size = 7),
  legend.key.height = unit(0.08, "in"),
  legend.key.width  = unit(0.08, "in")
)

 ggsave(
      glue("{path}/step2c-rawAnnotation.png"),
         plot = p.celltype.png,
         width = 4,
         height = 3,
         units = "in",
         dpi = 600,
         bg = "transparent"
   )
   p.celltype.png <- NULL  # Free PNG plot after saving
   
	# Plot cluster_major: for each cluster, show its major celltype and its %
	cluster_major_col <- paste0(col.cluster, "_major")
	unique_clusters <- unique(spe[[col.cluster]])
	
	# Build labels per cluster with cluster ID + celltype_major and its % in that cluster
	cluster_labels_map <- list()
	cluster_pct_map <- list()
	cluster_ct_map <- list()

	for (clust in sort(unique_clusters)) {
		cluster_spots <- which(spe[[col.cluster]] == clust)
		ct_vector <- spe[[col.celltype]][cluster_spots]
		
		# Get major celltype and its % — if the majority is Undefined, fall back to the
		# next most common non-Undefined cell type (if any spot in the cluster has one)
		ct_counts <- sort(table(ct_vector), decreasing = TRUE)
		ct_counts_defined <- ct_counts[names(ct_counts) != "Undefined"]
		fell_back_from_undefined <- length(ct_counts_defined) > 0 && names(ct_counts)[1] == "Undefined"
		if (length(ct_counts_defined) > 0) {
			major_ct <- names(ct_counts_defined)[1]
			major_count <- ct_counts_defined[1]
		} else {
			major_ct <- names(ct_counts)[1]
			major_count <- ct_counts[1]
		}
		major_pct <- 100 * major_count / length(ct_vector)

		# Extract cluster number only (remove "cluster" prefix if present)
		clust_num <- as.numeric(gsub("[^0-9]", "", as.character(clust)))

		# Create label for this cluster: C + number + celltype + % (* = fell back from Undefined majority)
		major_ct_display <- highlight_labels_by_pattern(major_ct)
		label_text <- paste0("C", clust_num, ":", major_ct_display, " (", round(major_pct, 1), "%)", if (fell_back_from_undefined) "*" else "")
		cluster_labels_map[[as.character(clust)]] <- label_text
		cluster_pct_map[[as.character(clust)]] <- major_pct
		cluster_ct_map[[as.character(clust)]] <- major_ct
	}

	# Create labeled column based on cluster
	cluster_major_labeled <- character(ncol(spe))
	for (i in seq_len(ncol(spe))) {
		clust_id <- spe[[col.cluster]][i]
		cluster_major_labeled[i] <- cluster_labels_map[[as.character(clust_id)]]
	}

	# Order legend entries by major_pct (descending)
	unique_major_cts <- unlist(cluster_labels_map)[order(unlist(cluster_pct_map), decreasing = TRUE)]
	spe[[paste0(cluster_major_col, "_labeled")]] <- factor(cluster_major_labeled, levels = unique_major_cts)

	# Color mapping for unique labels: raw celltype name per cluster, same order as unique_major_cts
	# (kept separate from the label text since the latter may carry HTML markup for highlighting)
	celltypes_for_colors <- unlist(cluster_ct_map)[order(unlist(cluster_pct_map), decreasing = TRUE)]
	pal_cluster_major_labeled <- setNames(
		celltype_color_mapping[celltypes_for_colors],
		unique_major_cts
	)
	
	p.celltype.maj.png <- ggspavis::plotVisium(spe, image =FALSE, annotate = paste0(cluster_major_col, "_labeled"),
		legend_position = "right", point_size = adaptive_size_png ,pal=pal_cluster_major_labeled) +
		coord_fixed(expand = TRUE) +
		labs(fill = "Major Cell Type per Cluster") +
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
	  legend.text = ggtext::element_markdown(size = 7),
	  legend.key.height = unit(0.08, "in"),
	  legend.key.width  = unit(0.08, "in")
	)

	ggsave(
	      glue("{path}/step2c-cluster-major.png"),
	         plot = p.celltype.maj.png,
	         width = 4,
	         height = 3,
	         units = "in",
	         dpi = 600,
         	 bg = "transparent"
	   )

    dataframe.geoloc <- as.data.frame(spatialCoords(spe))
    dataframe.geoloc$spot_id <- rownames(spatialCoords(spe))
    dataframe.geoloc$annot.1 <- spe[[col.celltype]]

    dataframe.geoloc$color.1 <- unname(celltype_color_mapping[dataframe.geoloc$annot.1])

    write.table(dataframe.geoloc,file= glue ("{path}/step2c-tissue_positions.annotated-cell.type.csv"), sep = "\t", row.names = FALSE)
    #write.table(spe[[col.cluster]],file= glue ("{path}/step2c-clusters-cell.type.csv"), sep = "\t")
    
    saveRDS(spe, file = glue ("{path}step2c-annotated.rds"))
    
    # Clean up before returning plots
    dataframe.geoloc <- NULL
    spe <- NULL
    matrix_filtered_for_bisque <- NULL
    bulk.eset <- NULL
    cluster_labels_map <- NULL
    cluster_pct_map <- NULL
    cluster_ct_map <- NULL
    pal_celltype_labeled <- NULL
    pal_cluster_major_labeled <- NULL
    gc(verbose = FALSE)  # Final cleanup before return

	#p.slim,
    # list(plot1 = list(p.celltype.pdf), plot_major = list(p.celltype.maj.png), plot_global = list(p.global.png), plot_global_maj = list(p.global.maj.png))

  })
},.progress=TRUE)

# plot1           <- unlist(lapply(plots, `[[`, "plot1"), recursive = FALSE)
# plot_major      <- unlist(lapply(plots, `[[`, "plot_major"), recursive = FALSE)
# plot_global     <- Filter(Negate(is.null), unlist(lapply(plots, `[[`, "plot_global"),     recursive = FALSE))
# plot_global_maj <- Filter(Negate(is.null), unlist(lapply(plots, `[[`, "plot_global_maj"), recursive = FALSE))
#
# # Easy way to export in one single pdf
# file_1  <- glue ("./{cfg$paths$output}/Rplots-step2c-rawAnnotation-{start.idx.sample}-{end.idx.sample}.pdf")
#
# ggexport(
#   plotlist = plot1,
#   filename = file_1,
#   nrow = 2,
#   ncol = 1
# )
#
# # Export cluster-major plots to PDF
# file_major <- glue ("./{cfg$paths$output}/Rplots-step2c-cluster-major-{start.idx.sample}-{end.idx.sample}.pdf")
#
# ggexport(
#   plotlist = plot_major,
#   filename = file_major,
#   nrow = 2,
#   ncol = 1
# )
#
# # Export global annotation plots to PDF
# if (length(plot_global) > 0) {
#   file_global <- glue("./{cfg$paths$output}/Rplots-step2c-globalAnnotation-{start.idx.sample}-{end.idx.sample}.pdf")
#   ggexport(plotlist = plot_global, filename = file_global, nrow = 2, ncol = 1)
# }
#
# # Export cluster-major-global plots to PDF
# if (length(plot_global_maj) > 0) {
#   file_global_maj <- glue("./{cfg$paths$output}/Rplots-step2c-cluster-major-global-{start.idx.sample}-{end.idx.sample}.pdf")
#   ggexport(plotlist = plot_global_maj, filename = file_global_maj, nrow = 2, ncol = 1)
# }
#
# stop()
# file2 <- "/data2/villemin/Nougaret/res_MROMIC/tmp/by_celltype/Adipocyte/Rplots-step13e-map-ADIPOQ.pdf"
# output <- glue("./{cfg$paths$output}/Rplots-test.pdf")
#
#
# #system2("pdfunite", args = c(file_1, file2, output))
#
# paths.subset <- paths[start.idx.sample:end.idx.sample]
#
# for (path in paths.subset) {
#
#         i <- which(paths.subset==path)
#         sample.dir <- gsub("/.*$","",gsub(output.dir.name,"",path))
#         print(sample.dir)
#
#         tryCatch({
#           pdf(glue ("./{cfg$paths$output}/{sample.dir}/Rplots-step6.pdf"),onefile = TRUE)
#           print(plot1[[i]])
#
#         }, finally = {
#           dev.off()
#         })
#
#         tryCatch({
#           png(file=glue ("./{cfg$paths$output}/{sample.dir}/step6-annotation.png"),res=600,width=2, height=2,units="in",  bg = "transparent")
#           print(plotfinal[[i]])
#         }, finally = {
#           dev.off()
#         })
# }
