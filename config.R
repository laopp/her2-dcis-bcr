# -----------------------------------------------------------------------------
# Project configuration: every input and output path used by the analysis.
#
# By default inputs are read from <repo>/data and outputs go to <repo>/results.
# To keep the data elsewhere (for example a synced Google Drive folder), set
# environment variables before running, e.g. in ~/.Renviron:
#
#   HER2_DATA_DIR="C:/Users/<you>/Google Drive/HER2 project/repo-data"
#   HER2_RESULTS_DIR="C:/Users/<you>/her2-results"
#
# data/README.md maps each entry below to where the file lived originally.
# -----------------------------------------------------------------------------

DATA_DIR    <- Sys.getenv("HER2_DATA_DIR",    here::here("data"))
RESULTS_DIR <- Sys.getenv("HER2_RESULTS_DIR", here::here("results"))

data_path <- function(...) file.path(DATA_DIR, ...)

results_path <- function(...) {
  path <- file.path(RESULTS_DIR, ...)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path
}

results_dir <- function(...) {
  path <- file.path(RESULTS_DIR, ...)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}

paths <- list(
  # --- Smart-3SEQ expression data -------------------------------------------
  fish_vs_expression     = data_path("fish", "average_FISH.csv"),
  fish_probe_rates_dir   = data_path("fish", "probe_rates"),                   # <sample>_probe_rates.csv
  fish_vs_expression_pr  = data_path("fish", "probe_rates", "average_FISH.csv"),
  her2_edata             = data_path("expression", "HER2_edata_new_batches.csv"),
  her2_pdata             = data_path("expression", "HER2_pdata_new_batches.csv"),
  her2_batches_edata     = data_path("expression", "HER2_batches_edata.csv"),   # has gene.name/Chr/Start/End columns
  her2_batches_design    = data_path("expression", "HER2_batches_design.csv"),
  dcis_neg_edata         = data_path("expression", "DCIS_neg_edata.csv"),
  dcis_neg_pdata         = data_path("expression", "DCIS_neg_pdata.csv"),
  batch4_raw_reads       = data_path("expression", "batch4_raw_reads.csv"),
  batch4_pdata           = data_path("expression", "batch4_pdata.csv"),
  pdata_dcis_2           = data_path("expression", "pdata_DCIS_2_new_FISH_adj.csv"),
  batch_corrected_mat    = data_path("expression", "mat.csv"),
  idc_edata              = data_path("expression", "IDC_edata.csv"),
  pdata_dcis_2_idc       = data_path("expression", "pdata_DCIS_2_IDC_includ.csv"),
  pamr_input             = data_path("expression", "pamr.DCIS.txt"),
  figure2_edata          = data_path("expression", "edata1.csv"),
  figure2_pdata          = data_path("expression", "pdata1.csv"),

  # --- Annotation ------------------------------------------------------------
  gene_pathway           = data_path("annotation", "gene_pathway.csv"),
  hg38_chrom_sizes       = data_path("annotation", "hg38_chrom_sizes.txt"),
  ens_table              = data_path("annotation", "ENStable.csv"),
  chr_arm                = data_path("annotation", "chr_arm.csv"),             # see data/README.md

  # --- CNV inference (HER2 cohort) ---------------------------------------------
  cnv_her2_edata         = data_path("cnv", "her2_old_batches", "edata.csv"),
  cnv_her2_pdata         = data_path("cnv", "her2_old_batches", "pdata.csv"),
  cnvkit_her2_dir        = data_path("cnv", "her2_old_batches", "cnvkit"),     # <patient>/<run>/*.cnr
  cn_input_dir           = data_path("cnv", "cn_input"),                       # *_cn.input.csv + sample.type.csv
  segments_percent       = data_path("cnv", "cn_input", "segments_percent.csv"),
  master_test_table_dir  = data_path("cnv", "master_test_table"),
  her2_neg_test_table    = data_path("cnv", "her2_neg_test_table"),            # *cn.input.csv + sample.type.csv

  # --- CNV inference (microinvasion / MIBC cohort) ----------------------------
  mibc_edata             = data_path("cnv", "mibc", "edata_order.csv"),
  mibc_pdata             = data_path("cnv", "mibc", "pdata_order.csv"),
  cnvkit_mibc_dir        = data_path("cnv", "mibc", "cnvkit")                  # <patient>/<run>/*.cnr
)

# Noise settings used to make the perturbed count tables for CNVkit. A CNV call
# is kept only if it is reproduced in at least one perturbed run (see
# filter_cn_with_noise() in R/cnv_helpers.R).
NOISE_RUNS <- list(
  noise_0_1      = c(mean = 0,   sd = 1),
  noise_pt5_1pt5 = c(mean = 0.5, sd = 1.5)
)
CN_RUNS <- c("orig", names(NOISE_RUNS))

# Seed for the stochastic steps (Gaussian noise, pratchet, kmeans, pvclust).
# The original runs were not seeded, so reruns reproduce the method, not the
# exact random draws behind the published figures.
SEED <- 20191024
