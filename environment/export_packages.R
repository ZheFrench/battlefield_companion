# Lists the R packages called directly by the companion scripts (library(), requireNamespace(),
# pkg::), with their installed version.
# Usage, from the repository root: Rscript environment/export_packages.R <output.tsv>
out <- commandArgs(TRUE)[1]
files <- list.files(c("pipeline", "scripts"), pattern = "\\.R$", recursive = TRUE, full.names = TRUE)
files <- files[!grepl("(^|/)explore/", files)]
code <- unlist(lapply(files, readLines, warn = FALSE))
code <- sub("#.*$", "", code)
used <- unique(c(
    regmatches(code, regexpr("(?<=library\\()[A-Za-z0-9.]+", code, perl = TRUE)),
    unlist(regmatches(code, gregexpr("(?<=requireNamespace\\(\")[A-Za-z0-9.]+", code, perl = TRUE))),
    unlist(regmatches(code, gregexpr("[A-Za-z][A-Za-z0-9.]*(?=::)", code, perl = TRUE)))))
ip <- installed.packages()
base <- rownames(ip)[ip[, "Priority"] %in% "base"]
used <- setdiff(used, base)
pk <- sort(intersect(used, rownames(ip)))
res <- data.frame(package = pk, version = ip[pk, "Version"])
header <- c(paste("#", R.version.string),
            paste("# Bioconductor", as.character(BiocManager::version())),
            paste("# Exported", format(Sys.Date())))
writeLines(header, out)
suppressWarnings(write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE, append = TRUE))
cat(nrow(res), "packages written to", out, "\n")
