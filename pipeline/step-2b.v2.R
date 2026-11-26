suppressPackageStartupMessages({

library(SpatialExperiment)
library(glue)
library(ggplot2)
library(data.table)
library(colorspace)#https://colorspace.r-forge.r-project.org/articles/colorspace.html
library(scran) # Feature selection (getTopHVGs)
library(scater) # Dimensionality reduction + plot
library(devtools)
library(bluster) # Clustering Methods Bioconductor
library(scry) # Small-Count Analysis Methods for High-Dimensional Data
library(patchwork)
library(ggpubr)
library(circlize)
library(ComplexHeatmap)
library(purrr)
library(tidyr)
library(harmony)
library(dplyr)
library(extrafont)
library(fs)
library(here)
})

# Load ggspavis from tools directory
devtools::load_all("./tools/ggspavis_1.18.0/ggspavis")
library(readr)
library(furrr)
source("config.R")
source("./functions.R")


#######################################################################################
#######################################################################################
#########################                                           ###################

#   Plot gene expression on spatial map for each sample and each gene of the signature
#########################                                           ###################
#########################                                           ###################
# Note : Must be run after step 2, to get log expression values..
#########################                                           ###################
#######################################################################################


cfg   <- getOption("project.cfg")

base.dir <- glue("{cfg$paths$project_root}/{cfg$paths$input}/")
output.dir.name <- glue("{cfg$paths$project_root}/{cfg$paths$output}/")
file.cutoff <- glue("{cfg$threshold}")
tmp <-cfg$paths$tmp
file.signature <- glue("{cfg$signature}")

print(base.dir)
print(output.dir.name)
print(file.cutoff)

thresholds <- fread(glue ("{base.dir}{file.cutoff}"),sep="\t",data.table=F)
samples <- unname(thresholds$ID)
annotation <- fread(glue("{base.dir}/{file.signature}"),sep=",",data.table=F)
file.cutoff <- cfg$threshold
file.signature <- cfg$signature
tmp <- cfg$paths$tmp

args = commandArgs(trailingOnly=TRUE)

start.idx.sample <- as.numeric(args[1])
end.idx.sample   <- as.numeric(args[2])
num.workers      <- as.numeric(args[3])

# Optional: Parse gene list argument (e.g., "GENE1,GENE2,GENE3")
gene_list <- NULL
if (length(args) >= 4 && args[4] != "") {
  gene_list <- unlist(strsplit(args[4], ","))
  gene_list <- trimws(gene_list)  # Remove whitespace
  print(paste("Filtering genes:", paste(gene_list, collapse=", ")))
}

# Optional: Parse column filter argument (e.g., "Macrophage.LYVE1+")
column_filter <- NULL
if (length(args) >= 5 && args[5] != "") {
  column_filter <- args[5]
  print(paste("Filtering to column:", column_filter))
}

# Optional: quantile used to cap expression before coloring (default 0.90, 1 = no capping)
cap_quantile <- 0.90
if (length(args) >= 6 && args[6] != "") {
  cap_quantile <- suppressWarnings(as.numeric(args[6]))
  if (is.na(cap_quantile) || cap_quantile <= 0 || cap_quantile > 1) {
    stop("cap_quantile (6th argument) must be in ]0,1], e.g. 0.90")
  }
}
print(glue("Color scale capped at quantile: {cap_quantile}"))

# Create suffix for filenames if column_filter is used
column_filter_suffix <- if (!is.null(column_filter)) glue("-{column_filter}") else ""

paths <-  paste(glue("{output.dir.name}"),samples,sep="")
paths <-  paste(paths,"/",sep="")

paths1 <-  paste(paths,"step2a-lognorm.rds",sep="")
paths1

#####################################################################################
############            PDF : Genes Per Samples        in tmp            ############    
#####################################################################################
plan(multisession, workers = num.workers)  # adapte le nombre de workers

# Créer une structure associant chaque gène à son cell type
genes_by_celltype <- as.list(annotation)
genes_by_celltype <- lapply(genes_by_celltype, function(x) x[x != "" & !is.na(x)])

# Filter by specific column if requested
if (!is.null(column_filter)) {
  if (column_filter %in% names(genes_by_celltype)) {
    genes_by_celltype <- list(genes_by_celltype[[column_filter]])
    names(genes_by_celltype) <- column_filter
    print(glue("Filtered to column: {column_filter}"))
  } else {
    warning(glue("Column '{column_filter}' not found in annotation. Available columns: {paste(names(genes_by_celltype), collapse=', ')}"))
    print("Available columns:")
    print(names(genes_by_celltype))
  }
}

if (!is.null(gene_list)) {
   annotated_genes <- unique(unlist(genes_by_celltype, use.names = FALSE))
   custom_genes <- setdiff(gene_list, annotated_genes)

   if (length(custom_genes) > 0) {
      if ("custom" %in% names(genes_by_celltype)) {
         genes_by_celltype[["custom"]] <- unique(c(genes_by_celltype[["custom"]], custom_genes))
      } else {
         genes_by_celltype[["custom"]] <- unique(custom_genes)
      }
      print(glue("Adding custom genes: {paste(genes_by_celltype[['custom']], collapse=', ')}"))
   }
}

# Créer un mapping : gène -> cell type
gene_to_celltype <- list()
for (cell_type in names(genes_by_celltype)) {
   for (gene in genes_by_celltype[[cell_type]]) {
      if (!(gene %in% names(gene_to_celltype))) {
         gene_to_celltype[[gene]] <- cell_type
      }
   }
}

# Récupérer tous les gènes uniques (tous les marqueurs)
all_genes <- unique(unlist(genes_by_celltype, use.names = FALSE))
all_genes <- all_genes[all_genes != "" & !is.na(all_genes)]

# Filtrer par liste si fournie
if (!is.null(gene_list)) {
   all_genes <- all_genes[all_genes %in% gene_list]
}

print(glue("\nTotal marker genes to process: {length(all_genes)}"))
print(glue("Genes: {paste(all_genes, collapse=', ')}"))

# Clean up large intermediate objects that are no longer needed
# but keep gene_to_celltype which is needed in future_map
rm(genes_by_celltype)
gc(verbose = FALSE)

#====================================================================================
# Process each sample in parallel with future_map
# PDFs are generated inside the loop (no spe.pool kept in memory)
#====================================================================================

print("\n=== CREATING PDFs WITH ALL MARKER GENES PER SAMPLE ===\n")

future_map(samples[start.idx.sample:end.idx.sample], function(x) {
   print(glue("Loading sample: {x}"))
   print(output.dir.name)
   # Load spe for this sample only (will be freed after processing)
   path <- glue("{output.dir.name}{x}/step2a-lognorm.rds")
   unik.spe <- readRDS(path)
   sample_id <- as.character(unique(unik.spe$sample_id))
   
   print(glue("\n=== Processing sample {sample_id} ==="))
   
   # Create suffix for this function context (cannot access global column_filter_suffix)
   local_suffix <- if (!is.null(column_filter)) glue("-{column_filter}") else ""
   
   # Chemin du dossier du sample
   sample_dir <- glue("{output.dir.name}{sample_id}")
   dir.create(sample_dir, showWarnings = FALSE, recursive = TRUE)
   
   # Vérifier quels gènes sont présents dans ce sample
   genes_in_sample <- c()
   for (gene in all_genes) {
      markers_ENSEMBL <- rownames(unik.spe[which(rowData(unik.spe)$Symbol == gene),])
      if (length(markers_ENSEMBL) > 0) {
         genes_in_sample <- c(genes_in_sample, gene)
      }
   }
   
   if (length(genes_in_sample) == 0) {
      print(glue("No marker genes found in sample {sample_id}"))
      return(glue("Skipped: {sample_id}"))
   }
   
   print(glue("Genes found in {sample_id}: {paste(genes_in_sample, collapse=', ')} ({length(genes_in_sample)} genes)"))
   
   # Generate plots in batches to save memory (4 plots per page)
   pdf_path <- glue("{sample_dir}/step2b-marker-genes{local_suffix}.pdf")
   print(glue("Creating PDF: {pdf_path}"))
   
   pdf(pdf_path, onefile = TRUE)
   
   plots_batch <- list()
   plot_count <- 0
   
   for (gene in genes_in_sample) {
      print(glue("  - Plotting {gene}"))
      gene_celltype <- gene_to_celltype[[gene]]
      plot <- plot_expression2_ppt("", unik.spe, gene, gene_celltype, cap_quantile = cap_quantile)
      plots_batch[[length(plots_batch) + 1]] <- plot
      plot_count <- plot_count + 1
      
      # Write batch of 4 plots per page and free memory
      if (length(plots_batch) == 4 || gene == genes_in_sample[length(genes_in_sample)]) {
         print(ggarrange(
            plotlist = plots_batch,
            ncol = 2, nrow = 2,
            common.legend = FALSE
         ))
         # Clear batch from memory
         plots_batch <- list()
         gc(verbose = FALSE)
      }
   }
   
   dev.off()
   
   print(glue("PDF saved: {pdf_path} ({plot_count} genes)"))
   
   # Cleanup: remove large objects from memory
   rm(unik.spe)
   gc(verbose = FALSE)
   
   # Return status (spe object is freed when this function returns)
   return(glue("Completed: {sample_id}"))
   
}, .options = furrr_options(globals = TRUE), .progress = TRUE)

print("\nAll samples processed!")

# Final cleanup
rm(gene_to_celltype, all_genes)
gc(verbose = FALSE)

