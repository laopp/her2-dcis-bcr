#!/usr/bin/env Rscript
# -----------------------------------------------------------------------------
# Figure 2: expression-based CNV heatmaps along the genome.
#
# Gene expression (VST) is summed in 0.5 Mb bins along each chromosome and
# shown relative to the matched normal (NL) samples, one heatmap row per
# library. Three outputs:
#   results/figure2/heatmap_by_chr.pdf                  cohort-level (edata1/pdata1)
#   results/figure2/<patient>_heatmap_by_chr.pdf        one per patient
#   results/figure2/HER2_amplicon_gene_heatmap.pdf      ERBB2 amplicon genes per patient
#
# Needs results/objects/dcis_batch4_integrated.rds from
# 01_her2_expression_analysis.Rmd (section 6).
#
# Run from the repository root:  Rscript analysis/02_figure2_expression_cnv_heatmaps.R
# -----------------------------------------------------------------------------

source(here::here("config.R"))
source(here::here("R", "utils.R"))

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(reshape2)
  library(gplots)
})

bin.size <- 5e5 # 0.5 Mb bins
selected.chr <- "chr17"
selected.gene <- "ERBB2"

# REVIEW: the original also loaded counts.RData, conditions.RData, rld.RData and
# gene_id.RData, defined chr.to.exclude <- c("chrY", "chrM") and never used any
# of them. They are dropped. Every chromosome in hg38_chrom_sizes.txt is drawn.

# ---- helpers -----------------------------------------------------------------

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

  dds <- DESeqDataSetFromMatrix(countData = counts.filtered, colData = coldata, design = ~ type)
  dds <- DESeq(dds, parallel = TRUE)
  list(vsd = assay(vst(dds, blind = FALSE)), annot = parse_gene_annotations(annotations))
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

plot_chr_heatmaps <- function(bins.scaled, chr_levels, library_levels, gene_end, file) {
  heatmap.frame <- melt(bins.scaled)
  colnames(heatmap.frame) <- c("bin.start", "library", "relative.expression", "chr")
  heatmap.frame$chr <- factor(heatmap.frame$chr, levels = chr_levels)
  # reversed so that the first library is drawn at the top
  heatmap.frame$library <- factor(heatmap.frame$library, levels = rev(library_levels))

  pdf(file, width = 10, height = 1.8)
  on.exit(dev.off())
  for (chr in names(bins.scaled)) {
    g <- ggplot(heatmap.frame[heatmap.frame$chr == chr, ],
                aes(bin.start / 1e6, library, fill = relative.expression)) +
      geom_tile() +
      coord_cartesian(expand = FALSE) +
      scale_fill_gradient2(low = "slateblue4", mid = "white", high = "brown4", na.value = "lightgray") +
      theme(legend.position = "none", axis.title.y = element_blank(), axis.ticks.y = element_blank()) +
      xlab("position (Mb)") +
      ggtitle(chr)
    # REVIEW: the cohort-level plot placed this line at gene_end / bin.size,
    # i.e. at twice ERBB2's position in Mb. Both plots now use Mb.
    if (chr == selected.chr) g <- g + geom_vline(xintercept = gene_end / 1e6, col = "red")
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

# ---- inputs ------------------------------------------------------------------

chr.lengths.table <- read.table(paths$hg38_chrom_sizes)
chr.lengths <- setNames(chr.lengths.table[, 2], chr.lengths.table[, 1])

# Gene names and coordinates (gene.name, Chr, Start, End).
# REVIEW: the count tables below are matched to these rows by position, so they
# must list the same genes in the same order as HER2_batches_edata.csv.
gene_annot <- read.csv(paths$her2_batches_edata)[, 2:5]

# ---- cohort-level heatmap ----------------------------------------------------

counts1 <- read.csv(paths$figure2_edata, header = TRUE)
pdata1 <- read.csv(paths$figure2_pdata, header = TRUE)
prep <- prepare_counts(counts1, gene_annot, pdata1)
stopifnot(length(grep("NL", colnames(prep$vsd))) >= 1)

bins <- bin_expression(prep$vsd, prep$annot, chr.lengths, bin.size)
bins.scaled <- scale_to_normal(bins, grepl("NL", colnames(prep$vsd)))
plot_chr_heatmaps(bins.scaled, names(chr.lengths), colnames(prep$vsd),
                  gene_end_of(prep$annot, selected.gene),
                  results_path("figure2", "heatmap_by_chr.pdf"))

# ---- one heatmap per patient -------------------------------------------------

obj <- readRDS(results_path("objects", "dcis_batch4_integrated.rds"))
old_699 <- intersect(which(obj$pdata_DCIS_2$patient == "699"), which(obj$pdata_DCIS_2$batch != "mibc4"))
edata_pp <- without_cols(obj$edata_DCIS_2, old_699)
pdata_pp <- without_rows(obj$pdata_DCIS_2, old_699)
write.csv(pdata_pp, results_path("figure2", "pdata_pp.csv"))

type_order <- c("NL", "DCIS_noamp", "DCIS_int", "DCIS_amp")
for (p in unique(pdata_pp$patient)) {
  id <- patient_samples(pdata_pp$patient, p)
  pdata <- pdata_pp[id, ]
  ord <- sample_order(pdata, "type", type_order)
  xx <- pdata[ord, ]
  xx$type <- as.character(xx$type)
  counts <- edata_pp[, id][, ord]

  prep <- prepare_counts(counts, gene_annot, xx)
  bins <- bin_expression(prep$vsd, prep$annot, chr.lengths, bin.size)
  bins.scaled <- scale_to_normal(bins, xx$type == "NL")
  plot_chr_heatmaps(bins.scaled, names(chr.lengths), colnames(prep$vsd),
                    gene_end_of(prep$annot, selected.gene),
                    results_path("figure2", paste0(p, "_heatmap_by_chr.pdf")))
}

# ---- HER2 amplicon gene heatmap ----------------------------------------------

edata_DCIS_4 <- obj$edata_DCIS_4
pdata_DCIS_4 <- obj$pdata_DCIS_4
dds <- DESeqDataSetFromMatrix(countData = edata_DCIS_4, colData = pdata_DCIS_4, design = ~ type)
dds <- DESeq(dds, parallel = TRUE)
vsd <- assay(vst(dds, blind = FALSE))

# Genes of the ERBB2 amplicon region on 17q12, chosen by row position.
# REVIEW: hard-coded rows; check that they cover the intended region.
HER2_AMPLICON_ROWS <- 45832:46093
amplicon <- edata_DCIS_4[HER2_AMPLICON_ROWS, ]
amplicon <- amplicon[rowSums(amplicon) > 0, ]
message("Amplicon genes: ", rownames(amplicon)[1], " ... ", rownames(amplicon)[nrow(amplicon)],
        " (", nrow(amplicon), " expressed genes)")

colramp <- colorRampPalette(c("blue", "black", "yellow"))(19)
type_order <- c("DCIS_noamp", "DCIS_int", "DCIS_amp")
pdf(results_path("figure2", "HER2_amplicon_gene_heatmap.pdf"), width = 10, height = 1.8)
for (p in unique(pdata_DCIS_4$patient)) {
  id <- patient_samples(pdata_DCIS_4$patient, p)
  pdata_p <- pdata_DCIS_4[id, ]
  pp <- vsd[rownames(vsd) %in% rownames(amplicon), id]
  pp <- center_on_reference(pp, which(pdata_p$type == "DCIS_noamp"))
  pp <- pp[, sample_order(pdata_p, "type", type_order)]
  heatmap.2(as.matrix(t(pp)), Rowv = FALSE, Colv = FALSE, dendrogram = "none", trace = "none",
            col = colramp, scale = "none", key = FALSE, labRow = NULL, keysize = 0.3,
            offsetCol = 0, cexCol = 0.4)
}
dev.off()
