# Loading and combining the Smart-3SEQ expression data sets, and the DESeq2
# steps shared by the analysis scripts.

# ---- DESeq2 ------------------------------------------------------------------

#' Build a DESeqDataSet and (by default) fit it.
run_deseq <- function(counts, coldata, design, fit = TRUE) {
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = design)
  if (fit) dds <- DESeq2::DESeq(dds, parallel = TRUE)
  dds
}

#' VST (blind = FALSE) as a plain matrix.
vst_matrix <- function(dds) SummarizedExperiment::assay(DESeq2::vst(dds, blind = FALSE))

# ---- data sets ---------------------------------------------------------------

#' HER2-positive patients, original sequencing batches (NL, EN, DCIS, ...).
load_her2_original_batches <- function() {
  edata <- read_counts(paths$her2_edata, n_annot = 4)
  pdata <- read.csv(paths$her2_pdata, header = TRUE, row.names = 1)
  pdata$patient <- as.character(pdata$patient)
  rownames(pdata) <- pdata$cap_name
  stopifnot(ncol(edata) == nrow(pdata))
  colnames(edata) <- rownames(pdata)
  list(edata = edata, pdata = pdata)
}

#' DCIS samples of the original batches, without patients 512 and 411.
dcis_original_batches <- function(orig) {
  idx <- grep("DCIS", orig$pdata$type)
  edata <- orig$edata[, idx]
  pdata <- orig$pdata[idx, ]
  list(edata = without_cols(edata, grep("512|411", colnames(edata))),
       pdata = without_rows(pdata, grep("512|411", pdata$patient)))
}

#' HER2-negative patients (DCIS_neg and their normals).
load_dcis_neg <- function() {
  edata <- read_counts(paths$dcis_neg_edata, n_annot = 4)
  pdata <- read.csv(paths$dcis_neg_pdata, header = TRUE, row.names = 1)
  rownames(pdata) <- pdata$cap_name
  colnames(edata) <- rownames(pdata)
  list(edata = edata, pdata = pdata)
}

#' The six-patient HER2 cohort used for the paper: NL + DCIS from the original
#' batches plus the batch-4 DCIS (patients 19-18246 and 17-699).
#'
#' Returns
#'   edata_DCIS_2 / pdata_DCIS_2  NL + DCIS, all batches
#'   edata_DCIS_4 / pdata_DCIS_4  DCIS only, without the old-batch copies of 699
#'   idx_DCIS_4                   columns of DCIS_2 that make up DCIS_4
#'
#' REVIEW: the original took the old-batch NL + DCIS from whatever `edata` /
#' `pdata` were in the session. They are loaded from HER2_edata_new_batches.csv,
#' the only table with a `type` column holding NL and DCIS samples.
build_her2_cohort <- function(orig) {
  edata_b4 <- read_counts(paths$batch4_raw_reads, n_annot = 2, name_col = 2)
  colnames(edata_b4) <- sub("X", "", colnames(edata_b4))
  pdata_b4 <- read.csv(paths$batch4_pdata, header = TRUE, row.names = 1)
  dated <- !is.na(pdata_b4$year)
  edata_b4 <- edata_b4[, dated]
  pdata_b4 <- pdata_b4[dated, ]
  idc <- grep("IDC", pdata_b4$type)
  edata_b4 <- without_cols(edata_b4, idc)
  colnames(edata_b4) <- without_rows(pdata_b4, idc)$cap_name

  index_ND <- grep("NL|DCIS", orig$pdata$type)
  edata_ND <- orig$edata[, index_ND]
  edata_ND <- without_cols(edata_ND, grep("512|411", colnames(edata_ND)))

  edata_DCIS_2 <- cbind(edata_ND, edata_b4)
  pdata_DCIS_2 <- read.csv(paths$pdata_dcis_2, header = TRUE, row.names = 1)
  stopifnot(ncol(edata_DCIS_2) == nrow(pdata_DCIS_2))

  idx_DCIS_3 <- grep("DCIS", pdata_DCIS_2$type)
  pdata_DCIS_3 <- pdata_DCIS_2[idx_DCIS_3, ]
  old_699 <- intersect(which(pdata_DCIS_3$patient == "699"), which(pdata_DCIS_3$batch != "mibc4"))
  idx_DCIS_4 <- idx_DCIS_3[setdiff(seq_along(idx_DCIS_3), old_699)]

  list(edata_DCIS_2 = edata_DCIS_2, pdata_DCIS_2 = pdata_DCIS_2,
       edata_DCIS_4 = edata_DCIS_2[, idx_DCIS_4], pdata_DCIS_4 = pdata_DCIS_2[idx_DCIS_4, ],
       idx_DCIS_4 = idx_DCIS_4)
}

#' Old-batch (b1/b2) samples of patient 699, which were re-sequenced in batch 4.
old_batch_699 <- function(pdata) {
  intersect(grep("699", pdata$patient), grep("b1|b2", pdata$batch))
}

#' Interferon-signalling genes from the pathway table.
interferon_genes <- function() {
  tt <- read.csv(paths$gene_pathway, header = TRUE)
  tt$Gene.symbol[tt$type == "interferon signaling"]
}

#' Rows of `x` for `genes`, columns ordered by `ord`, centred on the row mean.
centred_gene_matrix <- function(x, genes, ord) {
  m <- x[rownames(x) %in% genes, ord]
  m - rowMeans(m)
}
