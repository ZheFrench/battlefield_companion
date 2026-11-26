suppressPackageStartupMessages({
library(VisiumIO)
library(dplyr)
library(glue)
library(scuttle)
library(SpatialExperiment)
library(ggspavis)
library(patchwork)
library(data.table)
library(scater)
library(RANN)
library(fs)
library(here)
library(furrr)
library(ggpubr)
library(scales)  # for scales::squish
})


args = commandArgs(trailingOnly=TRUE)

start.idx.sample <- as.numeric(args[1]) 
end.idx.sample <- as.numeric(args[2]) 
num.workers <- as.numeric(args[3]) 

source("config.R")
source("./functions.R")
#OpenBLAS Warning : Detect OpenMP Loop and this application may hang. Please rebuild the library with USE_OPENMP=1 option #2863
#sudo apt-get install libopenblas-base libopenmpi-dev

cfg   <- getOption("project.cfg")

step.name <- "step1"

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
#samples <- samples[1:3]


plan(multisession, workers = num.workers)  # adapte le nombre de workers



# GLOBAL FILE
thresholds <- fread(glue ("{base.dir}{file.cutoff}"),sep="\t",data.table=F)

#########################                                           ###################
#######################################################################################
#######################################################################################
paths <-  paste(glue("{output.dir.name}"),samples,sep="")
paths <-  paste(paths,"/",sep="")

#if(TRUE) {
#integrated.meta <-  purrr::map(paths[1:num.samples], function(x) {
#.options = furrr::furrr_options(seed = TRUE)



integrated.meta <- future_map(paths[start.idx.sample:end.idx.sample], function(x) {
        i <- which(paths==x)
        print(i)
        print(x)
        sample.dir <- gsub("/.*$","",gsub(output.dir.name,"",x))
        thres.sample <- thresholds[thresholds$ID==sample.dir,]
        print(glue(":: {sample.dir} ::"))
        print(base.dir)
        print(tmp)

        final.dir <- glue("{base.dir}/{sample.dir}/")
        vis <-
        VisiumIO::TENxVisium(
        spacerangerOut = final.dir, 
        processing = "filter", 
        images = "hires"
        )

        spe <- import(vis)


        ## nb de gènes détectés par cellul
        spe <- addPerCellQCMetrics(spe)
        # pfc <- scuttle::perCellQCMetrics(spe, threshold = 0)


        pfc <- scuttle::perCellQCMetrics(spe, threshold = 2)
        colData(spe)$detected.min3 <- pfc$detected

        pfc <- scuttle::perCellQCMetrics(spe, threshold = 4)
        colData(spe)$detected.min5 <- pfc$detected

        is_mito <- grepl("^MT-", rowData(spe)$Symbol, ignore.case = TRUE)
        table(is_mito)

        spe <- addPerCellQC(spe, subsets = list(mito = is_mito))
        par(mfrow = c(1, 1))

        scater1 <- scater::plotColData(spe, x = "sum", y="detected") +
        geom_vline(xintercept =  thres.sample$High_UMI_COUNTS, colour="red") +
        geom_vline(xintercept =  thres.sample$Low_UMI_COUNTS, colour="red") +
        geom_hline(yintercept =  thres.sample$`Nb. Genes`,linetype="dashed", colour="red")


        # select QC thresholds
        # select QC thresholds
        sum.plot1 <- ggplot(as.data.frame(colData(spe)[,]), aes(x = sum)) +
        geom_histogram(bins = 20) +
        labs(       
            x = "# UMI per Spot"
        )
        # select QC thresholds
        detected.plot1 <- ggplot(as.data.frame(colData(spe)[,]), aes(x = detected)) +
        geom_histogram(bins = 20) +
        labs(
            x = "# Genes per Spot"
        )
        # select QC thresholds
        subsets_mito_percent.plot1 <- ggplot(as.data.frame(colData(spe)[,]), aes(x = subsets_mito_percent)) +
        geom_histogram(bins = 20) +
        labs(
            x = "% Mito per Spot"
        )

        qc_lib_size <- colData(spe)$sum < as.numeric(thres.sample$Low_UMI_COUNTS) | colData(spe)$sum > as.numeric(thres.sample$High_UMI_COUNTS)

        colData(spe)$qc_lib_size <- qc_lib_size

        p0 <- ggspavis::plotVisium(spe, spots = FALSE) 

        p1 <- ggspavis::plotVisium(spe, annotate = "sum", 
        legend_position = "right",
        point_size=0.75,image=FALSE) +
        scale_fill_gradient(
        limits = c(thres.sample$Low_UMI_COUNTS,thres.sample$High_UMI_COUNTS),
        low   = "white",
        high  = "#CC0066", 
        oob   = squish   # <- this clamps values outside limits
        ) +
        guides(fill = guide_colorbar(title = "# UMI"))       

        qc_detected <- colData(spe)$detected < as.numeric(thres.sample$`Nb. Genes`)
        #table(qc_detected)
        colData(spe)$qc_detected <- qc_detected #highlight = "qc_detected",
        p2 <- ggspavis::plotVisium(spe, annotate = "detected", legend_position = "right" ,point_size=0.75,image=FALSE) +
        scale_fill_gradient(
        limits = c(thres.sample$`Nb. Genes`, 10000),
        low   = "white",
        high  = "#3CB371",
        oob   = squish   # <- this clamps values outside limits
        ) +
        guides(fill = guide_colorbar(title = "# Genes"))


        qc_mito <- colData(spe)$subsets_mito_percent > as.numeric(thres.sample$`Ribomal Percentage`)
        #table(qc_mito)
        colData(spe)$qc_mito <- qc_mito #highlight = "qc_mito",
        p3 <- ggspavis::plotVisium(spe, annotate = "subsets_mito_percent",point_size=0.75,image=FALSE, legend_position = "right") +
        scale_fill_gradient(
        limits = c(0,15),
        low   = "white",
        high  = "navy",
        oob   = squish   # <- this clamps values outside limits
        ) +
        guides(fill = guide_colorbar(title = "Percent Mito")) 

        discard <- qc_lib_size | qc_detected | qc_mito 
        colData(spe)$discard <- discard

        # Plot after quality low
        # a1 <- ggspavis::plotVisium(spe[, !colData(spe)$discard], annotate = "discard",point_size=0.75,image=TRUE,pal="viridis") 

        colData(spe)$qc_loneliness <- FALSE # initialize all to TRUE

        # FINAL DISCARDING IS DONE HERE
        spe <- polish.recursive(spe,k=7,padding=10)
      
        #a1bis <-ggspavis::plotVisium(spe[, !colData(spe)$discard],
        #annotate = "discard",point_size=0.75,image=TRUE,pal="viridis") 


        # ADDED LATELY FOR HARMONY INTEGRATION
        split <- regmatches(sample.dir, regexpr("-", sample.dir), invert = TRUE)
        p <- split[[1]][1]
        s <- split[[1]][2]

        spe$sample_id <- sample.dir
        spe$Patient <- p
        spe$Sample  <- s

        # Plot after quality low
        # a2 <-ggspavis::plotVisium(spe[, !colData(spe)$discard], annotate = "discard",point_size=0.75,image=TRUE,pal="black") 

        # store in object
        spesub <- spe[, !colData(spe)$discard]

        # check spatial pattern of discarded spots
        p4 <- ggspavis::plotVisium(spe, annotate = "discard",point_size=0.75,image=FALSE) 
        p4bis <- ggspavis::plotVisium(spesub, annotate = "discard",point_size=0.75,image=TRUE,pal="viridis") 

        # select QC thresholds
        sum.plot <- ggplot(as.data.frame(colData(spe)[!discard,]), aes(x = sum)) +
        geom_histogram(bins = 100) +
        labs(
            x = "# UMI per Spot"
        )
        detected.plot <- ggplot(as.data.frame(colData(spe)[!discard,]), aes(x = detected)) +
        geom_histogram(bins = 100) +
        labs(
            x = "# Genes per Spot"
        )
        detected.vs.sum <- scater::plotColData(spesub, x = "sum", y="detected") 


        path1 <- glue("{output.dir.name}/{sample.dir}/")
        dir.exists(path1) || dir.create(path1,recursive = TRUE)
        dir.tmp <- glue("{output.dir.name}{tmp}/")
        print(dir.tmp)
        dir.exists(dir.tmp) || dir.create(dir.tmp)

       #write.table(spatialCoords(spesub),file= glue ("{path1}step1-tissue_positions.csv"), sep = "\t", row.names = FALSE)

        # xy <- spatialCoords(spesub) * scaleFactors(spesub)
        # ys <- nrow(imgRaster(spesub)) - range(xy[, 2])
        # xs <- range(xy[, 1])
        # box <- geom_rect(
        #     xmin=xs[1], xmax=xs[2], ymin=ys[1], ymax=ys[2], 
        #     col="black", fill=NA, linetype=2, linewidth=2/3)
        
        box <- NULL  # Désactiver le rectangle pour le moment

        final <-   plotVisium(spesub, spots=FALSE, point_size=1) #+ plot_layout(nrow=1) & facet_null()
            # + plot_layout(nrow=1) & facet_null()

        # Check and remove duplicate colData columns before saving
        spe_cols <- colnames(colData(spe))
        col_duplicates <- spe_cols[duplicated(spe_cols)]
        if (length(col_duplicates) > 0) {
          print(glue("WARNING: Found duplicate colData columns in spe: {paste(col_duplicates, collapse=', ')}"))
          print(glue("Keeping first occurrence of each duplicate, removing: {paste(unique(col_duplicates), collapse=', ')}"))
          # Keep only first occurrence of each column
          spe_cols_unique <- spe_cols[!duplicated(spe_cols)]
          colData(spe) <- colData(spe)[, spe_cols_unique]
        }
  
        saveRDS(spe, file = glue("{path1}step1.rds"))
    
        # remove mitochondrial genes (n=12)
        #spesub <- spesub[!is_mito, ]

        # Check and remove duplicate colData columns before saving
        spesub_cols <- colnames(colData(spesub))
        col_duplicates_sub <- spesub_cols[duplicated(spesub_cols)]
        if (length(col_duplicates_sub) > 0) {
          print(glue("WARNING: Found duplicate colData columns in spesub: {paste(col_duplicates_sub, collapse=', ')}"))
          print(glue("Keeping first occurrence of each duplicate, removing: {paste(unique(col_duplicates_sub), collapse=', ')}"))
          # Keep only first occurrence of each column
          spesub_cols_unique <- spesub_cols[!duplicated(spesub_cols)]
          colData(spesub) <- colData(spesub)[, spesub_cols_unique]
        }

        saveRDS(spesub, file = glue("{path1}step1-filtration.rds"))
        spe <- NULL
        spesub <- NULL

        list(
        plotsRaw =  list(scater1,sum.plot1,detected.plot1,subsets_mito_percent.plot1),
        plots0 =  list(p0),
        plots0bis =  list(final),
        plots1  = list(p1),
        plots2 = list(p2),
        plots3 = list(p3),
        plots4 = list(p4),
        # plotsA1 = list(a1),
        # plotsA2 = list(a2),
        plotsSum = list(sum.plot),
        plotsDetected = list(detected.plot),
        plotsScater = list(detected.vs.sum),
        plotfinal = list(final)
        )

},.progress=TRUE)


plots0  <- unlist(lapply(integrated.meta, `[[`, "plots0"), recursive = FALSE)
plots0bis  <- unlist(lapply(integrated.meta, `[[`, "plots0bis"), recursive = FALSE)
plots1  <- unlist(lapply(integrated.meta, `[[`, "plots1"), recursive = FALSE)
plots2  <- unlist(lapply(integrated.meta, `[[`, "plots2"), recursive = FALSE)
plots3  <- unlist(lapply(integrated.meta, `[[`, "plots3"), recursive = FALSE)
plots4  <- unlist(lapply(integrated.meta, `[[`, "plots4"), recursive = FALSE)

# plotsA1  <- unlist(lapply(integrated.meta, `[[`, "plotsA1"), recursive = FALSE)
# plotsA2  <- unlist(lapply(integrated.meta, `[[`, "plotsA2"), recursive = FALSE)

plotsSum       <- unlist(lapply(integrated.meta, `[[`, "plotsSum"), recursive = FALSE)
plotsDetected  <- unlist(lapply(integrated.meta, `[[`, "plotsDetected"), recursive = FALSE)
plotsScater    <- unlist(lapply(integrated.meta, `[[`, "plotsScater"), recursive = FALSE)
plotfinal      <- unlist(lapply(integrated.meta, `[[`, "plotfinal"), recursive = FALSE)
    
plotsRaw  <- lapply(integrated.meta, `[[`, "plotsRaw")

paths.subset <- paths[start.idx.sample:end.idx.sample]

# Easy way to export in one single pdf
ggexport(
  plotlist = plots0bis,
  filename = glue ("{graph.dir}/Rplots-step1.WSI-{start.idx.sample}-{end.idx.sample}.pdf"),
  nrow = 2,
  ncol = 2,
  res = 300
)


for (path in paths.subset) {

        i <- which(paths.subset==path)
        sample.dir <- gsub("/.*$","",gsub(output.dir.name,"",path))
        print(sample.dir)
        
        tryCatch({
          pdf(glue ("./{cfg$paths$output}/{sample.dir}/Rplots-step1.pdf"),onefile = TRUE)
          print(plots0bis[[i]])
          #print(plotsA1[[i]] / plotsA2[[i]])
          print(plots3[[i]] + plots1[[i]]+ plots2[[i]]+ plots4[[i]])
          print(plotsRaw[[i]][[1]]+  plotsRaw[[i]][[2]] + plotsRaw[[i]][[3]] + plotsRaw[[i]][[4]])
          print(plotsSum[[i]])
          print(plotsDetected[[i]])
          print(plotsScater[[i]])
        }, finally = {
          dev.off()
        })
        
        tryCatch({
          png(file=glue ("./{cfg$paths$output}/{sample.dir}/step1-square.png"),res=600,width=2, height=2,units="in",  bg = "transparent")  
          print(plotfinal[[i]])
        }, finally = {
          dev.off()
        })
}

