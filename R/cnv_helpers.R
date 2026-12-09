# Helpers for inferring copy-number variants (CNVs) from Smart-3SEQ RNA data.
#
# Pipeline (per patient):
#   1. write_cnvkit_inputs()   per-sample gene count tables (original + noisy)
#   2. CNVkit (outside R)      -> one .cnr file per sample per run
#   3. cap_cnr_files()         floor bin log2 ratios at -3
#   4. call_cn_segments()      multipcf joint segmentation + discrete CN calls
#   5. filter_cn_with_noise()  keep calls reproduced in the noisy runs
#   6. phylogeny / frequency helpers below
#
# Every function reproduces the logic of the original scripts; where the
# original had a quirk that affects results it is preserved and marked REVIEW.

# ---- 1. CNVkit inputs --------------------------------------------------------

#' Remove genes with duplicated Ensembl IDs (keeps the first occurrence).
dedup_by_ensembl <- function(counts, ens_table) {
  dupid <- which(duplicated(ens_table$Geneid))
  list(counts = without_rows(counts, dupid), ens = without_rows(ens_table, dupid))
}

#' Write one two-column (gene id, count) table per sample for CNVkit.
write_cnvkit_inputs <- function(counts, gene_ids, sample_names, out_dir, prefix = "") {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  for (j in seq_len(ncol(counts))) {
    tt <- data.frame(gene_ids, counts[, j])
    write.table(tt, file.path(out_dir, paste0(prefix, sample_names[j], ".txt")),
                quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")
  }
}

#' Write the original counts plus one Gaussian-noise copy per entry of
#' `noise_runs` (named list of c(mean, sd)).
write_cnvkit_inputs_with_noise <- function(counts, gene_ids, sample_names, out_dir,
                                           noise_runs, seed = NULL) {
  write_cnvkit_inputs(counts, gene_ids, sample_names, out_dir)
  if (!is.null(seed)) set.seed(seed)
  for (run in names(noise_runs)) {
    p <- noise_runs[[run]]
    noisy <- RMThreshold::add.Gaussian.noise(counts, mean = p[["mean"]],
                                             stddev = p[["sd"]], symm = FALSE)
    write_cnvkit_inputs(noisy, gene_ids, sample_names, out_dir, prefix = paste0(run, "_"))
  }
}

# ---- 3. CNVkit output --------------------------------------------------------

#' Floor log2 ratios at `floor` and write <name>-locap3.cnr next to each file.
#' Already-capped files are skipped, so this is safe to re-run.
cap_cnr_files <- function(cnr_dir, floor = -3) {
  files <- list.files(cnr_dir, pattern = "\\.cnr$", full.names = TRUE)
  files <- files[!grepl("-locap3\\.cnr$", files)]
  for (f in files) {
    x <- read.table(f, header = TRUE, fill = TRUE)
    x$log2[which(x$log2 < floor)] <- floor
    write.table(x, sub("\\.cnr$", "-locap3.cnr", f),
                quote = FALSE, row.names = FALSE, col.names = TRUE, sep = "\t")
  }
  invisible(files)
}

#' Combine the log2 column of every *-locap3.cnr file in a folder into one table
#' (columns 1-4 = chromosome/start/end/gene of the first file).
read_cnr_log2 <- function(cnr_dir) {
  files <- list.files(cnr_dir, pattern = "locap3\\.cnr$", full.names = TRUE)
  stopifnot(length(files) >= 2)
  cnr <- lapply(files, read.table, header = TRUE, fill = TRUE)
  same_bins <- vapply(cnr, function(x) identical(x[, 1:3], cnr[[1]][, 1:3]), logical(1))
  if (!all(same_bins)) stop("CNVkit .cnr files do not share the same bins: ", cnr_dir)
  out <- cnr[[1]][, 1:4]
  for (i in seq_along(cnr)) out[[gsub(".cnr", "", basename(files[i]))]] <- cnr[[i]][, 5]
  attr(out, "bins") <- cnr
  out
}

#' Convert bin-level log2 ratios to copynumber::multipcf() input: each bin
#' becomes two probes at the 25th and 75th percentile of its start/end, and only
#' autosomes (chr 1-22) are kept.
cnr_to_logR <- function(cnr.log2) {
  percentile <- function(x, num) c(quantile(x, num))
  lower.pt <- round(apply(cnr.log2[, 2:3], 1, percentile, num = .25))
  higher.pt <- round(apply(cnr.log2[, 2:3], 1, percentile, num = .75))
  logRVals <- cnr.log2[rep(seq_len(nrow(cnr.log2)), each = 2), ]
  call.logR <- cbind(rep(cnr.log2[, 1], each = 2), c(rbind(lower.pt, higher.pt)),
                     logRVals[, 5:ncol(cnr.log2)])
  colnames(call.logR)[1:2] <- c("chr", "pos")
  call.logR[grep("^\\d+$", call.logR[, 1]), ]
}

# ---- 4. Segmentation and CN calls --------------------------------------------

#' Discretise segment log ratios into CN states (-2..2), assuming 50% purity.
#'   >= log2(2.5/2)              ->  2
#'   [log2(2.25/2), log2(2.5/2)) ->  1
#'   [log2(1.5/2),  log2(1.75/2))-> -1
#'   <  log2(1.5/2)              -> -2
#'   otherwise                   ->  0
discretize_cn <- function(v) {
  stopifnot(!anyNA(v))
  out <- rep(0, length(v))
  out[v >= log2(2.25 / 2) & v < log2(2.5 / 2)] <- 1
  out[v >= log2(2.5 / 2)] <- 2
  out[v < log2(1.75 / 2) & v >= log2(1.5 / 2)] <- -1
  out[v < log2(1.5 / 2)] <- -2
  out
}

#' Merge neighbouring segments that carry the same calls in every sample.
#'
#' rule = "adjacent" (MIBC script): same chromosome and end + 1 == next start.
#' rule = "same_arm" (HER2 script): same chromosome and arm, and
#'   `(abs(end + 1) - next_start) <= 1e6`.
#'   REVIEW: `abs()` wraps only `end + 1`, so for sorted segments the left side
#'   is always negative and the 1 Mb gap limit never applies: any two
#'   neighbouring segments on the same arm with identical calls are merged. The
#'   intent was probably `abs(end + 1 - next_start) <= 1e6`. Kept as published.
merge_adjacent_segments <- function(test, rule = c("same_arm", "adjacent")) {
  rule <- match.arg(rule)
  cn_cols <- 6:ncol(test)
  i <- 1
  while (i < nrow(test)) {
    same_calls <- all(test[i, cn_cols] == test[i + 1, cn_cols])
    same_chr <- test$chrom[i] == test$chrom[i + 1]
    joinable <- if (rule == "adjacent") {
      (test$end.pos[i] + 1) == test$start.pos[i + 1]
    } else {
      test$arm[i] == test$arm[i + 1] &
        (abs(test$end.pos[i] + 1) - test$start.pos[i + 1]) <= 1000000
    }
    if (same_calls & same_chr & joinable) {
      test$end.pos[i] <- test$end.pos[i + 1]
      test <- test[-(i + 1), ]
      i <- i - 1
    }
    i <- i + 1
  }
  test
}

#' Joint segmentation of all samples of one patient and discrete CN calls.
#'
#' @param cnr_dir folder with the *-locap3.cnr files of one run
#' @param merge_rule passed to merge_adjacent_segments()
#' @return multipcf table (chrom, arm, start.pos, end.pos, n.probes, samples...)
#'   with CN states in the sample columns
call_cn_segments <- function(cnr_dir, gamma = 20, min_length = 1e7,
                             merge_rule = c("same_arm", "adjacent")) {
  cnr.log2 <- read_cnr_log2(cnr_dir)
  call.logR <- cnr_to_logR(cnr.log2)
  call.wins <- copynumber::winsorize(data = call.logR, verbose = FALSE)
  test <- copynumber::multipcf(data = call.wins, gamma = gamma, verbose = FALSE)

  # Re-centre each sample on its median, since some samples shift overall.
  for (i in 6:ncol(test)) test[, i] <- test[, i] - median(test[, i])
  segment_logR <- test

  for (j in 6:ncol(test)) test[, j] <- discretize_cn(test[, j])

  # Remove segments shorter than 10 Mb, many of which are poorly called.
  index.rm <- which((test$end.pos - test$start.pos) < min_length)
  test <- test[!seq_len(nrow(test)) %in% index.rm, ]
  test <- merge_adjacent_segments(test, rule = merge_rule)

  attr(test, "bin_log2") <- attr(cnr.log2, "bins")
  attr(test, "segment_logR") <- segment_logR
  test
}

#' Histograms of bin-level and segment-level logR for one sample (QC).
plot_logR_distribution <- function(bin_log2, segment_logR) {
  title_for <- function(label, x) {
    sprintf("%s logR: mean=%s, median=%s", label,
            round(mean(x), 2), round(median(x), 2))
  }
  p1 <- ggplot2::ggplot() + ggplot2::aes(bin_log2) +
    ggplot2::geom_histogram(binwidth = 0.05, colour = "black", fill = "white") +
    ggplot2::xlab("logR") + ggplot2::ggtitle(title_for("bin", bin_log2))
  p2 <- ggplot2::ggplot() + ggplot2::aes(segment_logR) +
    ggplot2::geom_histogram(binwidth = 0.01, colour = "black", fill = "white") +
    ggplot2::xlab("logR") + ggplot2::ggtitle(title_for("segment", segment_logR))
  gridExtra::grid.arrange(p1, p2, nrow = 1)
}

# ---- 5. Noise-based filtering ------------------------------------------------

#' Project the calls of `other` onto the segments of `template`: for each
#' template segment, the length-weighted mean of overlapping calls.
#'
#' REVIEW: `signif(x, digits = 0)` is treated by R as `digits = 1`, so this
#' rounds to one *significant* digit rather than to an integer. A small partial
#' overlap (e.g. 0.04) therefore stays non-zero and counts as "called" in
#' filter_cn_with_noise(). Kept as published; `round(x)` may have been intended.
#' Also note `seg_length` is end - start while GRanges widths are end - start + 1.
project_calls <- function(template, other) {
  n_samples <- ncol(template) - 5
  out <- matrix(NA_real_, nrow(template), n_samples)
  for (i in seq_len(nrow(template))) {
    segment <- GenomicRanges::GRanges(
      seqnames = paste0("chr", as.character(template$chrom[i])),
      ranges = IRanges::IRanges(start = template$start.pos[i], end = template$end.pos[i])
    )
    seg_length <- template$end.pos[i] - template$start.pos[i]
    for (k in 6:ncol(template)) {
      segs <- other[which(other$chrom == template$chrom[i]), c(1:5, k)]
      if (nrow(segs) > 0) {
        segs <- GenomicRanges::GRanges(
          seqnames = paste0("chr", as.character(segs$chrom)),
          ranges = IRanges::IRanges(start = segs$start.pos, end = segs$end.pos),
          CN = segs[, ncol(segs)]
        )
        overlaps <- GenomicRanges::findOverlaps(segment, segs)
        widths <- GenomicRanges::width(GenomicRanges::pintersect(
          segment[S4Vectors::queryHits(overlaps)], segs[S4Vectors::subjectHits(overlaps)]
        ))
        out[i, k - 5] <- signif(sum(widths * segs$CN[S4Vectors::subjectHits(overlaps)]) / seg_length,
                                digits = 0)
      }
    }
  }
  out
}

#' Keep a call from the original run only if at least one noisy run also calls
#' it, with every non-zero call agreeing in direction (all gains or all losses).
#'
#' @param test_tables list: original run first, then the noisy runs (each a
#'   call_cn_segments() table)
#' @return cn.input table: segment columns 1-5 + filtered CN calls
filter_cn_with_noise <- function(test_tables) {
  orig <- test_tables[[1]]
  calls <- c(list(as.matrix(orig[, 6:ncol(orig)])),
             lapply(test_tables[-1], function(other) project_calls(orig, other)))

  keep_call <- function(to.compare) {
    nz <- to.compare[which(to.compare != 0)]
    if (to.compare[1] == 0) return(FALSE)
    length(nz) > 1 & (all(nz > 0) | all(nz < 0))
  }
  filtered <- matrix(0, nrow(orig), ncol(orig) - 5)
  for (i in seq_len(nrow(filtered))) {
    for (j in seq_len(ncol(filtered))) {
      to.compare <- vapply(calls, function(m) m[i, j], numeric(1))
      if (keep_call(to.compare)) filtered[i, j] <- calls[[1]][i, j]
    }
  }

  cn.input <- cbind(orig[, 1:5], filtered)
  colnames(cn.input)[6:ncol(cn.input)] <- clean_sample_names(colnames(orig)[6:ncol(orig)])
  cn.input
}

#' "X21873_DCIS1.locap3" -> "21873_DCIS1" (undo read.csv name mangling).
clean_sample_names <- function(x) {
  unname(sub("-locap3", "", gsub("\\.", "-", sub("X", "", x))))
}

#' Read the orig/noise test tables saved for one patient.
read_test_tables <- function(dir, patient_id, runs = CN_RUNS, suffix = ".csv") {
  lapply(runs, function(run) {
    x <- read.csv(file.path(dir, paste0(run, "_", patient_id, suffix)))
    x[, -1]
  })
}

#' Zero out CNVs that are called in only one sample (gains and losses counted
#' separately).
filter_singleton_cnvs <- function(cn.input) {
  cn.call <- cn.input[, -(1:5)]
  colnames(cn.call) <- sub("X", "", colnames(cn.call))
  for (i in seq_len(nrow(cn.call))) {
    if (length(which(cn.call[i, ] > 0)) == 1) cn.call[i, which(cn.call[i, ] > 0)] <- 0
    if (length(which(cn.call[i, ] < 0)) == 1) cn.call[i, which(cn.call[i, ] < 0)] <- 0
  }
  cbind(cn.input[, 1:5], cn.call)
}

# ---- 6. Phylogeny ------------------------------------------------------------

#' Long-format CNV table for cellscape (CN shifted to 0..4).
make_cellscape_cnv_data <- function(cn.input, tree.input) {
  tree.input <- tree.input + 2
  data.frame(single_cell_id = rep(rownames(tree.input), ncol(tree.input)),
             chr = rep(cn.input$chrom, each = nrow(tree.input)),
             start = rep(cn.input$start.pos, each = nrow(tree.input)),
             end = rep(cn.input$end.pos, each = nrow(tree.input)),
             copy_number = as.vector(tree.input))
}

#' Tree edges with tip numbers replaced by sample labels (cellscape format).
#'
#' @param root_tip optional tip label (e.g. the normal sample). The tree should
#'   already be rooted on it (see root_on_sample()); the tip is then made the
#'   top node of the cellscape tree, as in Suppl. Fig. 10, instead of a leaf
#'   hanging off an unlabelled root.
tree_edges <- function(tree, root_tip = NULL) {
  e <- tree$edge
  lab <- matrix(as.character(e), nrow(e))
  tip <- e <= length(tree$tip.label)
  lab[tip] <- tree$tip.label[e[tip]]
  edges <- data.frame(source = lab[, 1], target = lab[, 2], stringsAsFactors = FALSE)
  if (!is.null(root_tip)) {
    root_node <- setdiff(edges$source, edges$target)
    stopifnot(length(root_node) == 1)
    to_root_tip <- edges$source == root_node & edges$target == root_tip
    if (!any(to_root_tip)) stop("Tree is not rooted on '", root_tip, "'; use root_on_sample() first.")
    edges <- rbind(data.frame(source = root_tip, target = root_node, stringsAsFactors = FALSE),
                   edges[!to_root_tip, ])
  }
  edges
}

#' Root a tree on one sample (the outgroup), e.g. the matched normal.
root_on_sample <- function(tree, sample) {
  stopifnot(sample %in% tree$tip.label)
  ape::root(tree, outgroup = sample, resolve.root = TRUE)
}

#' Sample type for each sample, from a table with columns `sample` and `type`.
#' Samples whose type or name marks them as normal (NL) are labelled "Normal".
sample_types <- function(samples, sample_type_table) {
  type <- as.character(sample_type_table$type[match(samples, sample_type_table$sample)])
  is_normal <- grepl("^NL|normal", type, ignore.case = TRUE) |
    (is.na(type) & grepl("NL", samples))
  type[is_normal] <- "Normal"
  if (anyNA(type)) stop("No sample type for: ", paste(samples[is.na(type)], collapse = ", "))
  type
}

#' Colours used for sample types in Suppl. Fig. 10.
TYPE_COLOURS <- data.frame(clone_id = c("Normal", "DCIS_noamp", "DCIS_int", "DCIS_amp"),
                           colour = c("7d7c7e", "1daf4d", "1c95f3", "7720cd"))

#' Keep only segments on chromosomes up to `max_chrom` (chr1-15 for the trees
#' in the paper).
subset_chromosomes <- function(cn.input, max_chrom = 15) {
  cn.input[as.integer(as.character(cn.input$chrom)) <= max_chrom, ]
}

#' Interactive cellscape tree + CNV heatmap.
#'
#' Samples are coloured by `groups` (e.g. sample type, as in Suppl. Fig. 10).
#' If `groups` is NULL they are coloured by k-means cluster (k clusters), as in
#' the original script. Sample ids must not contain "." or the plot will not
#' render.
plot_cellscape_tree <- function(tree, tree.input, cnv_data, groups = NULL, k = 4,
                                seed = NULL, root_tip = NULL, ...) {
  if (any(grepl(".", rownames(tree.input), fixed = TRUE))) {
    warning("Sample ids contain '.', cellscape will not render them.")
  }
  if (is.null(groups)) {
    if (!is.null(seed)) set.seed(seed)
    groups <- kmeans(tree.input, k)$cluster
  }
  sc_annot <- data.frame(single_cell_id = rownames(tree.input), genotype = groups)
  cellscape::cellscape(cnv_data = cnv_data, tree_edges = tree_edges(tree, root_tip),
                       sc_annot = sc_annot, width = 1000, height = 500, ...)
}

#' 1 - cosine similarity between columns, as a `dist` object (for pvclust).
cosine_dist <- function(x) {
  x <- as.matrix(x)
  y <- t(x) %*% x
  res <- 1 - y / (sqrt(diag(y)) %*% t(sqrt(diag(y))))
  res <- as.dist(res)
  attr(res, "method") <- "cosine"
  res
}

# ---- 7. Arm-level frequencies -------------------------------------------------

#' Read every *cn.input.csv in a folder (sample names un-mangled).
read_cn_inputs <- function(dir, n_rows = NULL) {
  files <- list.files(dir, pattern = "cn\\.input\\.csv$", full.names = TRUE)
  out <- lapply(files, function(f) {
    x <- read.csv(f, header = TRUE, row.names = 1)
    colnames(x) <- sub("X", "", colnames(x))
    if (!is.null(n_rows)) x <- x[seq_len(n_rows), ]
    x
  })
  names(out) <- basename(files)
  out
}

#' Collapse segments to one row per chromosome arm; the CN of each arm is the
#' length-weighted mean of its segments, rounded half away from zero.
#'
#' REVIEW: the second loop stops at `j + 1 < nrow`, so the last two arms of each
#' table are never re-averaged (they keep the CN of their first segment). The
#' downstream code keeps only the first 27 rows, so this only matters if a
#' table has 28 or fewer arms. Kept as published.
collapse_to_arms <- function(cn) {
  comb <- cn
  j <- 1
  while (j < nrow(comb)) {
    if (comb$chrom[j] == comb$chrom[j + 1] & comb$arm[j] == comb$arm[j + 1]) {
      comb$end.pos[j] <- comb$end.pos[j + 1]
      comb <- comb[-(j + 1), ]
      j <- j - 1
    }
    j <- j + 1
  }
  round2 <- function(x, n) sign(x) * trunc(abs(x) * 10^n + 0.5) / 10^n
  j <- 1
  while (j + 1 < nrow(comb)) {
    if ((as.integer(rownames(comb)[j + 1]) - as.integer(rownames(comb)[j])) > 1) {
      begin <- which(rownames(cn) == rownames(comb)[j])
      end <- which(rownames(cn) == rownames(comb)[j + 1]) - 1
      seg_len <- as.matrix(cn[begin:end, 4] - cn[begin:end, 3])
      comb[j, 6:ncol(comb)] <- round2(
        crossprod(seg_len, as.matrix(cn[begin:end, 6:ncol(cn)])) / (cn[end, 4] - cn[begin, 3]), 0
      )
    }
    j <- j + 1
  }
  comb
}

#' Bind the columns of several arm-level tables for the given samples.
bind_samples <- function(cn_list, samples, n_rows = 27) {
  parts <- lapply(cn_list, function(x) x[seq_len(n_rows), colnames(x) %in% samples, drop = FALSE])
  out <- do.call(cbind, unname(parts))
  rownames(out) <- paste0(cn_list[[1]]$chrom[seq_len(n_rows)], cn_list[[1]]$arm[seq_len(n_rows)])
  out
}

#' Percentage of samples with a gain / loss on each arm.
cn_frequency <- function(cn) {
  data.frame(gain = round(rowSums(cn > 0) / ncol(cn) * 100, digits = 0),
             loss = round(rowSums(cn < 0) / ncol(cn) * 100, digits = 0))
}

#' Long table of non-zero arm frequencies (one row per arm x gain/loss).
cn_frequency_long <- function(freq) {
  long <- reshape2::melt(freq, measure.vars = c("gain", "loss"), value.name = "frequency")
  rownames(long) <- paste(rep(rownames(freq), 2), long$variable, sep = "_")
  long[long$frequency != 0, ]
}

#' Arm x sample CN matrix -> GenVisR::cnFreq() input.
#'
#' @param chr_arm data.frame with columns chromosome, start, end; one row per
#'   row of `cn` and in the same order. The original code used an object
#'   `chr_arm` that was never defined in these scripts; see data/README.md.
to_cnfreq_input <- function(cn, chr_arm) {
  stopifnot(nrow(chr_arm) == nrow(cn))
  data.frame(chromosome = rep(chr_arm$chromosome, times = ncol(cn)),
             start = rep(chr_arm$start, times = ncol(cn)),
             end = rep(chr_arm$end, times = ncol(cn)),
             segmean = as.vector(as.matrix(cn)),
             sample = rep(colnames(cn), each = nrow(cn)),
             stringsAsFactors = FALSE)
}

#' Histogram of arm-level CNV frequencies with the Q3 + 1.5*IQR cut-off and the
#' recurrent arms highlighted.
#'
#' @param published_cutoff value used for the paper's figure. The cut-off is also
#'   recomputed from the data and a warning is raised if they disagree.
#' @param highlights data.frame(x, label, colour) of arms to mark
plot_frequency_histogram <- function(freq_long, fill, title, published_cutoff,
                                     highlights = NULL, cutoff_label_x = published_cutoff) {
  computed <- outlier_threshold(freq_long$frequency)
  if (abs(computed - published_cutoff) > 0.01) {
    warning(sprintf("Q3 + 1.5*IQR from the data is %.3f; the published cut-off is %.3f.",
                    computed, published_cutoff))
  }
  g <- ggplot2::ggplot(freq_long, ggplot2::aes(x = frequency)) +
    ggplot2::geom_histogram(bins = 50, color = "black", fill = fill) +
    ggplot2::ggtitle(title) + ggplot2::xlab("frequency (%)") + ggplot2::ylab("number of CNVs") +
    ggplot2::geom_vline(xintercept = published_cutoff, linetype = "dashed", linewidth = 0.5, color = "#000000") +
    ggplot2::annotate("text", x = cutoff_label_x, y = 3, label = "\nQ3 + 1.5\u00D7IQR",
                      color = "black", angle = 90, size = 5)
  if (!is.null(highlights)) {
    for (r in seq_len(nrow(highlights))) {
      h <- highlights[r, ]
      if (isTRUE(h$line)) {
        g <- g + ggplot2::geom_vline(xintercept = h$x, linetype = "dashed", linewidth = 0.5, color = "#FC4E07")
      }
      g <- g + ggplot2::annotate("text", x = h$label_x, y = 3, label = paste0("\n", h$label),
                                 color = h$colour, angle = 90, size = 5)
    }
  }
  g + ggplot2::theme_classic() +
    ggplot2::theme(text = ggplot2::element_text(size = 20),
                   axis.title = ggplot2::element_text(size = 20),
                   axis.text.x = ggplot2::element_text(size = 20),
                   axis.text.y = ggplot2::element_text(size = 20),
                   plot.title = ggplot2::element_text(size = 20))
}

#' GenVisR gain/loss frequency plot of an arm x sample CN matrix, with the
#' recurrence cut-off (a fraction) drawn as dotted lines.
plot_arm_frequency <- function(cn, chr_arm, cutoff) {
  GenVisR::cnFreq(to_cnfreq_input(cn, chr_arm), genome = "hg38", CN_low_cutoff = -1, CN_high_cutoff = 1,
                  plotLayer = ggplot2::geom_hline(yintercept = c(cutoff, -cutoff), linetype = "dotted",
                                                  color = "red", linewidth = 1))
}
