suppressPackageStartupMessages({
library(SpatialExperiment)
library(glue)
library(ggplot2)
library(data.table)
library(colorspace)#https://colorspace.r-forge.r-project.org/articles/colorspace.html
library(igraph)
library(scran) # Feature selection (getTopHVGs)
library(scater) # Dimensionality reduction + plot
library(ggspavis)
library(escheR)
library(pheatmap)
library(bluster) # Clustering Methods Bioconductor
library(scry) # Small-Count Analysis Methods for High-Dimensional Data
library(patchwork)
library(fs)
library(here)
library(furrr)
library(ggpubr)
library(withr)
library(RhpcBLASctl)

})

# Usage:
# Rscript step-4.R <start.idx> <end.idx> <num.workers>
#
# Arguments:
#   - start.idx:       Sample index start (1-indexed, inclusive)
#   - end.idx:         Sample index end (1-indexed, inclusive)
#   - num.workers:     Number of parallel workers
#   (prop is read per-sample from the thresholds file, column percent.hvg)
#
# Example:
#   Rscript step-4.R 1 9 9              # Creates outputs: Rplots-step4.1-9.pdf, step4-dimred.rds

#######################################################################################
#######################################################################################
#########################                                           ###################

#                          Dimensionality Reduction
#########################                                           ###################
#######################################################################################


source("config.R")
source("./functions.R")
#OpenBLAS Warning : Detect OpenMP Loop and this application may hang. Please rebuild the library with USE_OPENMP=1 option #2863
#sudo apt-get install libopenblas-base libopenmpi-dev

cfg   <- getOption("project.cfg")

step.name <- "step4"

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
end.idx.sample <- as.numeric(args[2]) 
num.workers <- as.numeric(args[3])
# Build suffix string for output filenames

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

    # Un worker par sample (plan(multisession, workers=num.workers)) : chaque
    # worker doit se limiter à 1 thread BLAS pour scater::runPCA/runTSNE,
    # sinon num.workers process x un BLAS multi-thread chacun sursouscrit les cœurs.
    RhpcBLASctl::blas_set_num_threads(1)

    print(output.dir.name)
    prop <- as.numeric(thresholds[thresholds$ID==x,"percent.hvg"])
    print(prop)
    path <- glue("{output.dir.name}{x}/")

    #spe <- readRDS(glue ("{path}step2a-lognorm.rds") )
    spe <- readRDS(glue ("{path}step2a-lognorm.rds"))

    
    #colnames(rowData(spe))

    ################################
    #   Dimensionality Reduction   # 
    ################################

    top_hvgs <- fread(glue ("{path}step3-top_hvgs_{prop}.tsv"),sep="\t",data.table=F)

    # Keep only HVGs that are in the annotation
    hvgs_in_annotation_symbols <- intersect(top_hvgs$Symbol, annotation_genes)
    # Get the corresponding IDs for these symbols
    hvgs_in_annotation_ids <- top_hvgs$ID[top_hvgs$Symbol %in% hvgs_in_annotation_symbols]
    print(glue("Markers in HVGs: {length(hvgs_in_annotation_ids)}/{length(top_hvgs$Symbol)} ({round(100*length(hvgs_in_annotation_ids)/length(top_hvgs$Symbol), 2)}%)"))
    print(glue("Markers present in HVGs: {length(hvgs_in_annotation_symbols)}/{length(annotation_genes)} ({round(100*length(hvgs_in_annotation_symbols)/length(annotation_genes), 2)}%)"))

    # Rank genes based on deviance, to help identify the most biologically informative genes
    # copy in another object because in order genes !
    spe2 <-scry::devianceFeatureSelection(spe, assay="logcounts", sorted=TRUE)

    # spe2 <- scry::devianceFeatureSelection(spe, assay = "logcounts", sorted = TRUE)

    dev <- rowData(spe2)$binomial_deviance
    print(dev[1:10])
    df <- data.frame(
    rank     = seq_along(dev),
    deviance = dev
    )

    i1 <- ggplot(df, aes(x = rank, y = deviance)) +
    geom_line() +
    geom_vline(xintercept = length(top_hvgs$ID), linetype = "dashed", color = "red") +
    labs(
        x = "ranked genes",
        y = "binomial deviance",
        title = glue("{x} - Feature Selection with Deviance")
    ) + 
    theme_minimal()

    #plot(rowData(spe2)$binomial_deviance, type="l", xlab="ranked genes",#xlim=c(0,1000)
    #    ylab="binomial deviance", main="Feature Selection with Deviance")
    #abline(v=2000, lty=2, col="red")

    # Standard PCA on all HVGs
    spe <- scater::runPCA(spe, subset_row = top_hvgs$ID, ncomponents = 30, exprs_values="logcounts", name="PCA")

    # Alternative strategy PCA on annotated HVGs only
    #spe <- scater::runPCA(spe, subset_row = hvgs_in_annotation_ids, ncomponents = 30, exprs_values="logcounts", name="PCA_alt.strat")

    # tSNE on standard PCA
    spe <- scater::runTSNE(spe, dimred="PCA", n_dimred=30, name="TSNE")
    
    # tSNE on alternative PCA
    ##spe <- scater::runTSNE(spe, dimred="PCA_alt.strat", n_dimred=30, name="TSNE_alt.strat")
    #perplexity = 0.1)

    #dim(reducedDim(spe, "PCA"))
    #dim(reducedDim(spe, "UMAP"))
    #dim(reducedDim(spe, "TSNE"))

    # update column names for easier plotting
    #colnames(reducedDim(spe, "UMAP")) <- paste0("UMAP", 1:2)

    # Variance explained for standard PCA
    percent.var <- attr(reducedDim(spe, "PCA"), "percentVar")
    #plot(percent.var, log="y", xlab="PC", ylab="Variance explained (%)")
    df <- data.frame(
    PC  = seq_along(percent.var),
    var = percent.var
    )

    # i2 <- ggplot(df, aes(x = PC, y = var)) +
    # geom_point() +
    # geom_line() +
    # scale_y_log10() +
    # labs(
    #     x = "PC",
    #     y = "Variance explained (%)"
    # ) +
    # theme_minimal()
    
    # # Variance explained for alternative PCA
    # percent.var.alt <- attr(reducedDim(spe, "PCA_alt.strat"), "percentVar")
    # df_alt <- data.frame(
    # PC  = seq_along(percent.var.alt),
    # var = percent.var.alt
    # )

    # i2_alt <- ggplot(df_alt, aes(x = PC, y = var)) +
    # geom_point() +
    # geom_line() +
    # scale_y_log10() +
    # labs(
    #     x = "PC",
    #     y = "Variance explained (%)",
    #     title = "PCA_alt.strat (annotated HVGs only)"
    # ) +
    # theme_minimal()

    # a <- scater::plotReducedDim(spe, dimred="PCA") + ggtitle("PCA")

    # b <- scater::plotReducedDim(spe, dimred="UMAP") + ggtitle("UMAP")

    # c <- scater::plotReducedDim(spe, dimred="TSNE")  + ggtitle("TSNE")

    
    # ct <- c + theme(text=element_text(size=8), #family="Arial",
    #     axis.title.y = element_text(color = "#4d4d4d",size = 9),
    #     axis.title.x = element_text(color = "#4d4d4d",size = 9),
    #     axis.text.x=element_text(size=8),
    #     axis.text.y=element_text(size=8),legend.position="none",
    #     axis.line = element_line(colour = "black"),
    #     legend.key.size = unit(0.2, 'cm'), #change legend key size
    #     legend.key.height = unit(0.5, 'cm'), #change legend key height
    #     legend.key.width = unit(0.5, 'cm'), #change legend key width
    #     panel.background = element_blank(),
    #         panel.grid.major.x = element_blank(),
    #         panel.grid.minor.x = element_blank(),
    #         panel.grid.major.y = element_blank(),
    #         panel.grid.minor.y = element_blank(),
    #     legend.title = element_text(size=9), #change legend title font size
    #     legend.text = element_text(size=7)
    # ) 

  
    saveRDS(spe, file = glue ("{path}step4-dimred.rds"))
    spe <- NULL
    spe2 <- NULL
    p_empty <- ggplot() + theme_void()

    #file.rename("Rplots.pdf", glue ("{path}Rplots-step4-dimRed.pdf"))
    #list(plot1 =  list(i1,i2,a, b, ct))
    list(plot1 =  list(i1, p_empty))

 })
},.progress=TRUE,.options = furrr::furrr_options(seed = FALSE))

plot1  <- unlist(lapply(plots, `[[`, "plot1"), recursive = FALSE)
plot_alt <- unlist(lapply(plots, `[[`, "plot_alt"), recursive = FALSE)

# Export standard plots
ggexport(
  plotlist = plot1,
  filename = glue ("{graph.dir}/Rplots-step4.{start.idx.sample}-{end.idx.sample}.pdf"),
  nrow = 1,
  ncol = 2
)

