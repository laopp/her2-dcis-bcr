# General helpers shared by the analysis scripts.

#' Drop columns (or rows) by index, safely.
#'
#' `x[, -idx]` silently returns *zero* columns when `idx` is empty, which is a
#' classic R trap. These helpers behave like `x[, -idx]` when `idx` is non-empty
#' and return `x` unchanged when it is empty.
without_cols <- function(x, idx) x[, setdiff(seq_len(ncol(x)), idx), drop = FALSE]
without_rows <- function(x, idx) x[setdiff(seq_len(nrow(x)), idx), , drop = FALSE]

#' Indices of the samples belonging to one patient.
#'
#' The original code used `grep(patient_id, patients)`, which is a substring
#' match ("1" also matches "10", "11", ...). This uses exact matching and warns
#' if the two would differ, so any change from the original behaviour is visible.
patient_samples <- function(patients, patient_id) {
  patients <- as.character(patients)
  exact <- which(patients == patient_id)
  legacy <- grep(patient_id, patients)
  if (!identical(exact, legacy)) {
    warning(sprintf(
      "Patient '%s': exact match selects %d samples but the original grep() selected %d.",
      patient_id, length(exact), length(legacy)
    ))
  }
  exact
}

#' Read a count table whose first column(s) hold gene annotation.
#'
#' @param n_annot number of leading annotation columns to drop
#' @param name_col column holding gene names (made unique with make.names)
read_counts <- function(file, n_annot, name_col = 1) {
  x <- read.csv(file, header = TRUE)
  rownames(x) <- make.names(x[, name_col], unique = TRUE)
  x[, -seq_len(n_annot), drop = FALSE]
}

#' Centered expression matrix of the `n` most highly expressed genes, with
#' sample annotation columns prepended, ready for FactoMineR::PCA().
pca_input <- function(expr, annot, n = 2000) {
  select <- order(rowMeans(expr), decreasing = TRUE)[1:n]
  m <- expr[select, ]
  m <- m - rowMeans(m)
  cbind.data.frame(annot, t(m))
}

#' Shared theme used for the per-patient PCA plots.
pca_theme <- function(size = 15, axis_text = size) {
  ggplot2::theme(
    text = ggplot2::element_text(size = size),
    axis.title = ggplot2::element_text(size = size),
    axis.text.x = ggplot2::element_text(size = axis_text),
    axis.text.y = ggplot2::element_text(size = axis_text),
    legend.text = ggplot2::element_text(size = size),
    legend.title = ggplot2::element_text(size = size)
  )
}

#' One PCA plot per patient (samples coloured by HER2 group).
#'
#' @param m output of pca_input(); the first `n_sup` columns are annotations
#' @param patients patient label for each row of `m`
#' @return invisibly, a named list of ggplot objects (each is also printed)
plot_pca_by_patient <- function(m, patients, n_sup, patient_ids = unique(patients),
                                theme = pca_theme(), pointsize = 4,
                                add_ellipses = FALSE) {
  plots <- list()
  for (p in patient_ids) {
    idx <- patient_samples(patients, p)
    res.pca <- FactoMineR::PCA(m[idx, ], graph = FALSE, quali.sup = seq_len(n_sup))
    print(head(res.pca$eig[, 1:2]))
    g <- factoextra::fviz_pca_ind(res.pca, habillage = 2, cex = 0.7, label = "none",
                                  pointsize = pointsize, addEllipses = add_ellipses) +
      theme + ggplot2::labs(title = p)
    print(g) # plots inside a for loop are not drawn unless printed
    plots[[as.character(p)]] <- g
  }
  invisible(plots)
}

#' Order samples by an ordered factor (and optionally a second key) and return
#' the column order. Replaces the repeated `$id <- 1:n; ordered(); order()` idiom.
sample_order <- function(pdata, type_col, type_levels, by = NULL, by_levels = NULL) {
  key1 <- ordered(pdata[[type_col]], type_levels)
  if (is.null(by)) return(order(key1))
  key2 <- if (is.null(by_levels)) pdata[[by]] else ordered(pdata[[by]], by_levels)
  order(key1, key2)
}

#' Subtract the mean of reference columns from every row.
center_on_reference <- function(x, ref_cols) {
  x - rowMeans(x[, ref_cols, drop = FALSE])
}

#' DE results filtered the way the paper did: padj < 0.05 and |log2FC| > 0.7,
#' ordered by log2 fold change.
significant_genes <- function(res, padj = 0.05, lfc = 0.7) {
  message(sum(res$padj < padj, na.rm = TRUE), " genes with padj < ", padj)
  resSig <- res[which(res$padj < padj), ]
  resOrdered <- resSig[order(resSig$log2FoldChange), ]
  subset(resOrdered, log2FoldChange > lfc | log2FoldChange < -lfc)
}

#' Remove a batch effect from the VST matrix with limma, as in the paper.
batch_corrected_vst <- function(vsd, batch_col = "batch") {
  limma::removeBatchEffect(SummarizedExperiment::assay(vsd), vsd[[batch_col]])
}

#' Q3 + 1.5*IQR outlier threshold, used for the "recurrent CNV" cut-offs.
outlier_threshold <- function(x) unname(quantile(x, 0.75) + 1.5 * IQR(x))
