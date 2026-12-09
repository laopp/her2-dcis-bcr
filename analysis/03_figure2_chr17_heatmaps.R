#!/usr/bin/env Rscript
# -----------------------------------------------------------------------------
# Figure 2: copy-number signal in the expression data.
#
# Expression (VST) is summed in 0.5 Mb bins along each chromosome, relative to
# the matched normal (NL) samples; one heatmap row per library.
#   results/figure2/heatmap_by_chr.pdf               all patients (edata1/pdata1)
#   results/figure2/<patient>_heatmap_by_chr.pdf     one per patient
#   results/figure2/HER2_amplicon_gene_heatmap.pdf   ERBB2 amplicon genes per patient
#   results/figure2/chr17q_gene_heatmap.pdf          17q genes per patient (original batches)
#
# Needs results/objects/expression_data.rds (analysis/01_prepare_expression_data.R).
# Run from the repository root:  Rscript analysis/03_figure2_chr17_heatmaps.R
# -----------------------------------------------------------------------------

source(here::here("config.R"))
source(here::here("R", "utils.R"))
source(here::here("R", "expression_helpers.R"))
source(here::here("R", "genome_heatmap_helpers.R"))
suppressPackageStartupMessages(library(gplots))

expr <- readRDS(results_path("objects", "expression_data.rds"))
chr.lengths.table <- read.table(paths$hg38_chrom_sizes)
chr.lengths <- setNames(chr.lengths.table[, 2], chr.lengths.table[, 1])

# Gene names and coordinates (gene.name, Chr, Start, End).
# REVIEW: count tables are matched to these rows by position, so they must list
# the same genes in the same order as HER2_batches_edata.csv.
edata_chr <- read.csv(paths$her2_batches_edata)
gene_annot <- edata_chr[, 2:5]

# ---- all patients --------------------------------------------------------------

counts1 <- read.csv(paths$figure2_edata, header = TRUE)
pdata1 <- read.csv(paths$figure2_pdata, header = TRUE)
genome_heatmap_pdf(counts1, pdata1, gene_annot, chr.lengths,
                   results_path("figure2", "heatmap_by_chr.pdf"),
                   is_normal = grepl("NL", colnames(counts1)))

# ---- one heatmap per patient -------------------------------------------------

cohort <- expr$cohort
old_699 <- intersect(which(cohort$pdata_DCIS_2$patient == "699"), which(cohort$pdata_DCIS_2$batch != "mibc4"))
edata_pp <- without_cols(cohort$edata_DCIS_2, old_699)
pdata_pp <- without_rows(cohort$pdata_DCIS_2, old_699)

for (p in unique(pdata_pp$patient)) {
  id <- patient_samples(pdata_pp$patient, p)
  ord <- sample_order(pdata_pp[id, ], "type", c("NL", "DCIS_noamp", "DCIS_int", "DCIS_amp"))
  xx <- pdata_pp[id, ][ord, ]
  xx$type <- as.character(xx$type)
  genome_heatmap_pdf(edata_pp[, id][, ord], xx, gene_annot, chr.lengths,
                     results_path("figure2", paste0(p, "_heatmap_by_chr.pdf")))
}

# ---- gene-level heatmaps per patient -------------------------------------------

colramp <- colorRampPalette(c("blue", "black", "yellow"))(19)
dcis_order <- c("DCIS_noamp", "DCIS_int", "DCIS_amp")

#' One heatmap per patient: genes relative to the patient's DCIS_noamp mean.
per_patient_gene_heatmaps <- function(x, pdata, file, transpose, ...) {
  pdf(file, width = 10, height = if (transpose) 1.8 else 7)
  on.exit(dev.off())
  for (p in unique(pdata$patient)) {
    id <- patient_samples(pdata$patient, p)
    pp <- center_on_reference(x[, id], which(pdata$type[id] == "DCIS_noamp"))
    pp <- pp[, sample_order(pdata[id, ], "type", dcis_order)]
    if (transpose) pp <- t(pp)
    heatmap.2(as.matrix(pp), Rowv = FALSE, Colv = FALSE, dendrogram = "none", trace = "none",
              col = colramp, scale = "none", ...)
  }
}

# ERBB2 amplicon (17q12), six-patient cohort.
# REVIEW: hard-coded row positions; the first and last gene are printed.
HER2_AMPLICON_ROWS <- 45832:46093
amplicon <- cohort$edata_DCIS_4[HER2_AMPLICON_ROWS, ]
amplicon <- amplicon[rowSums(amplicon) > 0, ]
message("Amplicon genes: ", rownames(amplicon)[1], " ... ", rownames(amplicon)[nrow(amplicon)])
vsd <- vst_matrix(run_deseq(cohort$edata_DCIS_4, cohort$pdata_DCIS_4, ~ type))
per_patient_gene_heatmaps(vsd[rownames(vsd) %in% rownames(amplicon), ], cohort$pdata_DCIS_4,
                          results_path("figure2", "HER2_amplicon_gene_heatmap.pdf"), transpose = TRUE,
                          key = FALSE, labRow = NULL, keysize = 0.3, offsetCol = 0, cexCol = 0.4)

# chr17q genes, DCIS of the original batches (rlog).
# REVIEW: chr17 genes are picked by row position from HER2_batches_edata.csv,
# assuming both tables list the same genes in the same order; the 17q cut-off
# assumes the rows are sorted by position.
dcis <- expr$dcis
if (!identical(make.names(edata_chr$gene.name, unique = TRUE), rownames(dcis$edata))) {
  warning("Gene order differs between HER2_batches_edata.csv and HER2_edata_new_batches.csv.")
}
chr17_genes <- rownames(dcis$edata)[grep("chr17", edata_chr$Chr)]
rl <- DESeq2::rlog(as.matrix(dcis$edata), blind = FALSE)
rownames(rl) <- rownames(dcis$edata)
rl <- rl[rowSums(rl != 0) > 0, ]
chr17_rowm <- rl[rownames(rl) %in% chr17_genes, ]
colnames(chr17_rowm) <- rownames(dcis$pdata)
edata_17 <- edata_chr[edata_chr$gene.name %in% rownames(chr17_rowm), ]
gene_start <- as.numeric(vapply(strsplit(as.character(edata_17$Start), ";", fixed = TRUE), `[`, character(1), 1))
chr17q_rowm <- chr17_rowm[min(which(gene_start >= 25100000)):nrow(chr17_rowm), ]
per_patient_gene_heatmaps(chr17q_rowm, dcis$pdata, results_path("figure2", "chr17q_gene_heatmap.pdf"),
                          transpose = FALSE, main = "chr17q gene heatmap")
