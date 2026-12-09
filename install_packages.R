# Install the R packages used by the analysis.
# Tested package versions are not pinned; record yours with sessionInfo()
# (every Rmd prints it at the end) or use renv::snapshot().

cran <- c("here", "rmarkdown", "knitr", "testthat", "remotes", "BiocManager",
          "ggplot2", "reshape2", "dplyr", "plyr", "stringr", "purrr", "gridExtra",
          "FactoMineR", "factoextra", "gplots", "pamr", "phangorn", "pvclust",
          "dendextend", "ggfortify", "scales")
bioc <- c("DESeq2", "limma", "edgeR", "ComplexHeatmap", "SummarizedExperiment",
          "BiocParallel", "GenomicRanges", "IRanges", "S4Vectors", "copynumber",
          "GenVisR")

install.packages(setdiff(cran, rownames(installed.packages())))
BiocManager::install(setdiff(bioc, rownames(installed.packages())), update = FALSE)

# Packages that may no longer be in the current CRAN / Bioconductor release.
if (!requireNamespace("RMThreshold", quietly = TRUE)) {
  tryCatch(install.packages("RMThreshold"),
           warning = function(w) remotes::install_version("RMThreshold", repos = "https://cloud.r-project.org"))
}
if (!requireNamespace("cellscape", quietly = TRUE)) {
  tryCatch(BiocManager::install("cellscape", update = FALSE),
           warning = function(w) remotes::install_github("shahcompbio/cellscape"))
}
