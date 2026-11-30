# Lists the R packages called directly by the companion scripts (library(), requireNamespace(),
# pkg::), with installed version and source.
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
missing <- setdiff(used, rownames(ip))
pk <- sort(intersect(used, rownames(ip)))
src <- vapply(pk, function(p) {
    d <- packageDescription(p)
    if (!is.null(d$RemoteType) && d$RemoteType == "github")
        return(paste0("GitHub ", d$RemoteUsername, "/", d$RemoteRepo, "@", substr(d$RemoteSha, 1, 7)))
    if (!is.null(d$Repository)) return(d$Repository)
    if (!is.null(d$git_url) && grepl("bioconductor", d$git_url))
        return("Bioconductor (git, not from the package repository)")
    if (!is.null(d$biocViews)) return("Bioconductor")
    "local or unknown"
}, "")
res <- data.frame(package = pk, version = ip[pk, "Version"], source = src)
header <- c(paste("#", R.version.string),
            paste("# Bioconductor", as.character(BiocManager::version())),
            paste("# Exported", format(Sys.Date())),
            if (length(missing)) paste("# Used by the scripts but not installed here:", paste(missing, collapse = " ")))
writeLines(header, out)
suppressWarnings(write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE, append = TRUE))
cat(nrow(res), "packages written to", out, "\n")
if (length(missing)) cat("Not installed:", missing, "\n")
