#!/usr/bin/env Rscript
# -----------------------------------------------------------------------------
# Step 1: load and combine the Smart-3SEQ expression data.
#
# Writes results/objects/expression_data.rds, which the figure scripts read:
#   orig     HER2-positive patients, original batches (all tissue types)
#   dcis     DCIS of the original batches, without patients 512 and 411
#   neg      HER2-negative patients (DCIS_neg + normals)
#   cohort   the six-patient cohort used in the paper (adds batch 4)
#   mat      batch-corrected VST of cohort$edata_DCIS_2 used for the paper
#
# Run from the repository root:  Rscript analysis/01_prepare_expression_data.R
# -----------------------------------------------------------------------------

source(here::here("config.R"))
source(here::here("R", "utils.R"))
source(here::here("R", "expression_helpers.R"))

orig <- load_her2_original_batches()
cohort <- build_her2_cohort(orig)

# limma::removeBatchEffect() on the VST of cohort$edata_DCIS_2 (design
# ~ patient.id + type), saved during the original analysis.
mat <- as.matrix(read.csv(paths$batch_corrected_mat, header = TRUE, row.names = 1))
stopifnot(ncol(mat) == nrow(cohort$pdata_DCIS_2))

saveRDS(list(orig = orig, dcis = dcis_original_batches(orig), neg = load_dcis_neg(),
             cohort = cohort, mat = mat),
        results_path("objects", "expression_data.rds"))
