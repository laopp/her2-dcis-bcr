# Figure 2 helpers: expression summed in genomic bins, relative to the matched
# normal samples, drawn as one heatmap per chromosome.

#' Gene annotation (gene.name, Chr, Start, End with ";"-separated exon values)
#' -> one row per gene: chr, left (first start), right/end (last end).
parse_gene_annotations <- function(annot) {
  annot[] <- lapply(annot, as.character)
  out <- data.frame(
    chr = sapply(annot$Chr, function(string) {
      result <- unique(strsplit(string, ";")[[1]])
      stopifnot(length(result) == 1)
      result
    }),
    left = as.integer(sapply(annot$Start, function(string) strsplit(string, ";")[[1]][1])),
    right = as.integer(sapply(annot$End, function(string) tail(strsplit(string, ";")[[1]], 1))),
    row.names = rownames(annot),
    stringsAsFactors = FALSE
  )
  out$end <- out$right
  out
}

#' Raw counts (with the 4 annotation columns of HER2_batches_edata in front)
#' -> list(vsd = VST matrix, annot = gene positions), genes with no reads dropped.
prepare_counts <- function(counts, gene_annot, coldata) {
  stopifnot(nrow(counts) == nrow(gene_annot))
  counts.raw <- cbind(gene_annot, counts)
  rownames(counts.raw) <- make.names(counts.raw[, 1], unique = TRUE)
  expressed <- rowSums(counts.raw[, 5:ncol(counts.raw)]) > 0
  counts.filtered <- counts.raw[expressed, 5:ncol(counts.raw)]
  annotations <- counts.raw[expressed, 2:4]
  rownames(annotations) <- rownames(counts.filtered)

  dds <- run_deseq(counts.filtered, coldata, ~ type)
  list(vsd = vst_matrix(dds), annot = parse_gene_annotations(annotations))
}

#' Sum VST values of the genes whose end falls in each bin.
bin_expression <- function(vsd, annot, chr.lengths, bin.size) {
  bins <- lapply(chr.lengths, function(chr.length) {
    n.bin <- ceiling(chr.length / bin.size)
    # rownames are bin *centres*, which is how geom_tile places them
    matrix(0, nrow = n.bin, ncol = ncol(vsd),
           dimnames = list((1:n.bin - 1 / 2) * bin.size, colnames(vsd)))
  })
  for (i in seq_len(nrow(vsd))) {
    this.chr <- annot$chr[i]
    this.bin <- ceiling(annot$end[i] / bin.size)
    bins[[this.chr]][this.bin, ] <- bins[[this.chr]][this.bin, ] + vsd[i, ]
  }
  bins
}

#' Express each bin relative to the mean of the normal libraries and drop the
#' normal columns. Bins with no expressed genes become NA (drawn grey).
#'
#' REVIEW: the cohort-level code subtracted the single NL column; the patient
#' version (the "#OR" block) subtracted the mean of the NL columns but took NL
#' positions from the *unsorted* sample table while the columns had been sorted,
#' so it could average the wrong columns. Both cases are handled here by the
#' mean of the NL columns, identified on the sorted columns. With one NL column
#' this is identical to the cohort-level code.
scale_to_normal <- function(bins, is_normal) {
  lapply(bins, function(bin) {
    result <- bin - rowMeans(bin[, is_normal, drop = FALSE])
    result[rowMeans(bin) == 0, ] <- NA
    result[, !is_normal, drop = FALSE]
  })
}

plot_chr_heatmaps <- function(bins.scaled, chr_levels, library_levels, gene_end, file,
                              selected.chr = "chr17") {
  heatmap.frame <- reshape2::melt(bins.scaled)
  colnames(heatmap.frame) <- c("bin.start", "library", "relative.expression", "chr")
  heatmap.frame$chr <- factor(heatmap.frame$chr, levels = chr_levels)
  # reversed so that the first library is drawn at the top
  heatmap.frame$library <- factor(heatmap.frame$library, levels = rev(library_levels))

  pdf(file, width = 10, height = 1.8)
  on.exit(dev.off())
  for (chr in names(bins.scaled)) {
    g <- ggplot2::ggplot(heatmap.frame[heatmap.frame$chr == chr, ],
                ggplot2::aes(bin.start / 1e6, library, fill = relative.expression)) +
      ggplot2::geom_tile() +
      ggplot2::coord_cartesian(expand = FALSE) +
      ggplot2::scale_fill_gradient2(low = "slateblue4", mid = "white", high = "brown4", na.value = "lightgray") +
      ggplot2::theme(legend.position = "none", axis.title.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank()) +
      ggplot2::xlab("position (Mb)") +
      ggplot2::ggtitle(chr)
    # REVIEW: the cohort-level plot placed this line at gene_end / bin.size,
    # i.e. at twice ERBB2's position in Mb. Both plots now use Mb.
    if (chr == selected.chr) g <- g + ggplot2::geom_vline(xintercept = gene_end / 1e6, col = "red")
    print(g)
  }
  invisible(file)
}

gene_end_of <- function(annot, gene) {
  e <- annot$end[rownames(annot) == gene]
  e <- e[!is.na(e)] # it might be listed more than once
  stopifnot(length(e) == 1)
  e
}

#' Binned expression heatmaps for one set of libraries (one PDF, one page per
#' chromosome). `is_normal` marks the matched normal libraries.
genome_heatmap_pdf <- function(counts, coldata, gene_annot, chr.lengths, file,
                               is_normal = as.character(coldata$type) == "NL",
                               bin.size = 5e5, gene = "ERBB2") {
  prep <- prepare_counts(counts, gene_annot, coldata)
  bins <- bin_expression(prep$vsd, prep$annot, chr.lengths, bin.size)
  bins.scaled <- scale_to_normal(bins, is_normal)
  plot_chr_heatmaps(bins.scaled, names(chr.lengths), colnames(prep$vsd),
                    gene_end_of(prep$annot, gene), file)
}
