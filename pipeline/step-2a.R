suppressPackageStartupMessages({
library(SpatialExperiment)
library(glue)
library(scuttle)
library(fs)
library(data.table)
library(here)
library(furrr)
library(withr)

})

source("config.R")
source("./functions.R")
#OpenBLAS Warning : Detect OpenMP Loop and this application may hang. Please rebuild the library with USE_OPENMP=1 option #2863
#sudo apt-get install libopenblas-base libopenmpi-dev

cfg   <- getOption("project.cfg")

step.name <- "step2"

base.dir <- glue("{cfg$paths$project_root}/{cfg$paths$input}/")
output.dir.name <- glue("{cfg$paths$project_root}/{cfg$paths$output}/")
file.cutoff <- glue("{cfg$threshold}")
tmp <- glue("{cfg$paths$tmp}")

graph.dir <- glue("{output.dir.name}{step.name}/")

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

plan(multisession, workers = num.workers)  # adapte le nombre de workers

seed_map <- setNames(thresholds$seed.sample, thresholds$ID)

future_walk(samples[start.idx.sample:end.idx.sample], function(x) {
   with_seed(seed_map[[as.character(x)]], {
    print(x)
    print(output.dir.name)
    path <- glue("{output.dir.name}{x}/")
    # step1.rds filtered on discard: same data as step1-filtration.rds (only
    # step1.rds is distributed)
    spe <- readRDS( glue ("{path}step1.rds"))
    spe <- spe[, !colData(spe)$discard]

    ## Calculate library size factors
    spe <- scuttle::computeLibraryFactors(spe)
    ## Have a look at the size factors
    # summary(sizeFactors(spe))
    # hist(sizeFactors(spe), breaks = 15)

    ## Calculate logcounts and store in the spe object
    spe <- scuttle::logNormCounts(spe)
    spe <- scuttle::logNormCounts(spe, transform="none")

    ## Check that a new assay has been added
    #assayNames(spe)

    saveRDS(spe, file = glue ("{path}step2a-lognorm.rds"))
    #file.rename("Rplots.pdf", glue ("{path}Rplots-step2-lognorm.pdf"))
 })
},.progress=TRUE,.options = furrr::furrr_options(seed = FALSE))

