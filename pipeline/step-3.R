suppressPackageStartupMessages({
library(SpatialExperiment)
library(scran)
library(glue)
library(BiocParallel)
library(doParallel)
library(fs)
library(here)
library(data.table)
library(furrr)
library(ggplot2)
library(ggpubr)
library(withr)
library(MERINGUE)
library(SPARK)
library(BiocParallel)  # for BPPARAM backends
library(RhpcBLASctl)

})


source("config.R")
source("./functions.R")
#OpenBLAS Warning : Detect OpenMP Loop and this application may hang. Please rebuild the library with USE_OPENMP=1 option #2863
#sudo apt-get install libopenblas-base libopenmpi-dev
step.name <- "step3"

cfg   <- getOption("project.cfg")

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
hvg_props <- if ("percent.hvg" %in% names(thresholds)) {
    suppressWarnings(as.numeric(thresholds$percent.hvg))
} else {
    rep(NA_real_, nrow(thresholds))
}
hvg_props[is.na(hvg_props)] <- 0.2
if (any(!is.finite(hvg_props) | hvg_props <= 0 | hvg_props > 1)) {
    stop("percent.hvg must be between 0 and 1; missing values default to 0.2")
}

args = commandArgs(trailingOnly=TRUE)

start.idx.sample <- as.numeric(args[1]) 
end.idx.sample <- as.numeric(args[2]) 
num.workers <- as.numeric(args[3])

# Use the same number of workers as furrr multisession
#bp <- MulticoreParam(workers = num.workers, progressbar = TRUE)
#register(bp)  # Register globally for all BiocParallel calls

# Optional: Parse gene list argument (e.g., "GENE1,GENE2,GENE3")
gene_list <- NULL
if (length(args) >= 5 && args[5] != "") {
  gene_list <- unlist(strsplit(args[5], ","))
  gene_list <- trimws(gene_list)  # Remove whitespace
  print(paste("Filtering genes:", paste(gene_list, collapse=", ")))
}

# Limit OpenBLAS/MKL threads to 1 to avoid nested parallelization
#Sys.setenv(OPENBLAS_NUM_THREADS = 1)
#Sys.setenv(MKL_NUM_THREADS = 1)
#Sys.setenv(VECLIB_MAXIMUM_THREADS = 1)


# Désactiver le parallélisme dans BiocParallel par défaut
#if (requireNamespace('BiocParallel', quietly=TRUE)) {
#  print("register Bioc")
#  BiocParallel::register(BiocParallel::SerialParam())
#}
BLAS.cores <- 1  # Set the number of cores for BLAS

plan(multisession, workers = num.workers)  # adapte le nombre de workers

# Load the active cohort annotation BEFORE the loop (so it's accessible to all workers)
annotation_file <- glue("{base.dir}{cfg$signature}")
annotation <- fread(annotation_file, sep=",", data.table=F)
annotation_list <- as.list(annotation)
annotation_genes <- unlist(annotation_list, use.names = FALSE)
annotation_genes <- annotation_genes[annotation_genes != "" & !is.na(annotation_genes)]
annotation_genes <- unique(annotation_genes)

seed_map <- setNames(thresholds$seed.sample, thresholds$ID)

plots <- future_map(samples[start.idx.sample:end.idx.sample], function(x) {
   with_seed(seed_map[[as.character(x)]], {
    print(x)
    print(output.dir.name)
    path <- glue("{output.dir.name}{x}/")
    sample_index <- match(x, thresholds$ID)
    if (is.na(sample_index)) stop(glue("Sample {x} is missing from {file.cutoff}"))
    prop <- hvg_props[[sample_index]]
    #spe <- readRDS( glue ("{path}step2a-lognorm.rds"))
    spe <- readRDS( glue ("{path}step2a-lognorm.rds"))

    # not needed
    spe <- spe[, !colData(spe)$discard]

    # ===== BLAS THREADING =====
    RhpcBLASctl::blas_set_num_threads(BLAS.cores)
    print(glue("BLAS threads set to {BLAS.cores}"))
    print(glue("Verification (blas_get_num_procs): {RhpcBLASctl::blas_get_num_procs()}"))

    # fit mean-variance relationship
    # It runs on all cores by default
    # limitation doesn't work here BPARAM= SerialParam() doesn't work with future_map
    stats <- scran::modelGeneVar(spe)

    # visualize mean-variance relationship
    fit <- metadata(stats)

     df <- data.frame(
    mean = fit$mean,
    var  = fit$var
    )

    #plot(fit$mean, fit$var, 
    #    xlab = "mean of log-expression", ylab = "variance of log-expression")
    #curve(fit$trend(x), col = "dodgerblue", add = TRUE, lwd = 2)
    #file.rename("Rplots.pdf", glue ("{path}Rplots-step3-hvg.pdf"))
    all_hvgs <- scran::getTopHVGs(stats, prop = 1) # get all genes with variance above the fitted trend

    # select top HVGs library(scran)
    # tous les gènes avec variance biologique positive
    #all_hvgs <- scran::getTopHVGs(stats, prop = 1) # get all genes with variance above the fitted trend
    # Keep top 20% of all_hvgs
    top_hvgs <- all_hvgs[1:max(1, round(length(all_hvgs) * prop))]

    top_hvgs <- scran::getTopHVGs(stats, prop = prop) # get all genes with variance above the fitted trend
    print(length(top_hvgs))

    # Write HVGs in the order of top_hvgs
    hvg_data <- rowData(spe)[top_hvgs, c("ID","Symbol")]
  
    # Add annotation genes not in top_hvgs
    # Get symbols from top_hvgs
    top_hvgs_symbols <- rowData(spe)[top_hvgs,]$Symbol
    # Find annotation genes missing from top_hvgs
    missing_annot_genes <- setdiff(annotation_genes, top_hvgs_symbols)
    
    # Create a mapping of missing genes to their cell types
    missing_genes_mapping <- list()
    
    for (gene in missing_annot_genes) {
        cell_types <- c()
        for (col_name in colnames(annotation)) {
            if (gene %in% annotation[[col_name]]) {
                cell_types <- c(cell_types, col_name)
            }
        }
        if (length(cell_types) > 0) {
            missing_genes_mapping[[gene]] <- paste(cell_types, collapse = "; ")
        }
    }
    
    missing_genes_celltype <- data.frame(
        Symbol = names(missing_genes_mapping),
        CellTypes = unlist(missing_genes_mapping),
        stringsAsFactors = FALSE,
        row.names = NULL
    )

    # Get mean and variance for missing annotation genes
    missing_gene_indices <- which(rowData(spe)$Symbol %in% missing_annot_genes)
    df_missing <- data.frame(
        mean = fit$mean[missing_gene_indices],
        var = fit$var[missing_gene_indices],
        gene_type = "missing_annotation",
        symbol = rowData(spe)[missing_gene_indices,]$Symbol
    )
    
    # Add gene_type column to main df and get symbols for all genes
    df$gene_type <- "all_genes"
    df$symbol <- rowData(spe)$Symbol
    
    # Combine dataframes
    df_combined <- rbind(df, df_missing)
    
    # Add column to identify if gene is in top_hvgs
    df_combined$in_top_hvgs <- df_combined$symbol %in% top_hvgs_symbols
    
    # Filter by gene list if provided
    if (!is.null(gene_list)) {
      df_combined <- df_combined[df_combined$symbol %in% gene_list, ]
    }
    
    # Calculate dynamic cutoffs
    max_expr <- max(df_combined$mean)  # max log expression
    max_var <- max(df_combined$var)    # max variance
    yintercept_val <- quantile(df_combined$var, 0.99)  # 90th percentile cutoff
    #print(yintercept_val)
    # Add label for genes with high variance (>5) OR high mean expression (>7) 
    # For missing annotation genes (red points), only if expression > 1
    df_combined$label <- ifelse(
        ((df_combined$var > yintercept_val) | (df_combined$mean > 7)) & (df_combined$gene_type != "missing_annotation") |
        (df_combined$gene_type == "missing_annotation" & df_combined$mean > 1),
        df_combined$symbol, 
        ""
    )
    
    p <- ggplot(df_combined, aes(x = mean, y = var, color = gene_type)) +
    geom_point(alpha = 0.6) +
    stat_function(
        fun  = function(x) fit$trend(x),
        colour = "dodgerblue",
        linewidth = 1,
        inherit.aes = FALSE
    ) +
    geom_hline(yintercept = yintercept_val, linetype = "dashed", color = "green", linewidth = 0.8, alpha = 0.7) +
    geom_vline(xintercept = 7, linetype = "dashed", color = "green", linewidth = 0.8, alpha = 0.7) +
    scale_color_manual(values = c("all_genes" = "gray50", "missing_annotation" = "red")) +
    ggrepel::geom_text_repel(
        aes(label = label),
        size = 3,
        box.padding = 0.3,
        point.padding = 0.3,
        max.overlaps = Inf,
        inherit.aes = TRUE
    ) +
    labs(
        x = "mean of log-expression",
        y = "variance of log-expression",
        color = "Gene Type"
    ) + ggtitle(x) +
    theme_minimal()

    # Write missing annotation genes to file with cell types
    write.table(missing_genes_celltype,
        glue("{path}step3-missing_annot_genes_{prop}.tsv"),
        col.names = TRUE,
        row.names = FALSE,
        sep = "\t",
        quote = FALSE
    )
    
    # if (length(missing_annot_genes) > 0) {
    #     # Get the gene IDs for missing annotation genes
    #     missing_gene_ids <- rowData(spe)[rowData(spe)$Symbol %in% missing_annot_genes,]$ID
    #     missing_data <- rowData(spe)[missing_gene_ids, c("ID","Symbol")]
    #     hvg_data <- rbind(hvg_data, missing_data)
    # }
    
    write.table(hvg_data,
        glue ("{path}step3-top_hvgs_{prop}.tsv") ,
        col.names = TRUE,
        row.names = FALSE,
        sep = "\t",
        quote = FALSE
    )
    
    # Write all HVGs (above fitted trend)
    hvg_data_all <- rowData(spe)[all_hvgs, c("ID","Symbol")]
    write.table(hvg_data_all,
        glue ("{path}step3-top_hvgs_100.tsv") ,
        col.names = TRUE,
        row.names = FALSE,
        sep = "\t",
        quote = FALSE
    )

    print(assayNames(spe))

    spe <- NULL

    list(plot1 =  list(p))
 })
},.progress=TRUE,.options = furrr::furrr_options(seed = FALSE))

plot1  <- unlist(lapply(plots, `[[`, "plot1"), recursive = FALSE)


ggexport(
  plotlist = plot1,
  filename = glue ("{graph.dir}/Rplots-step3.{start.idx.sample}-{end.idx.sample}.pdf"),
  nrow = 1,
  ncol = 1
)


