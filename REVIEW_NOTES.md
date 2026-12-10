# Code review notes

What changed between the original scripts used for the paper and this
repository, and what is worth a second look. Each item is also marked
`REVIEW:` at the matching line in the code.

The scripts could not be run end-to-end because the data are not in the
repository. All scripts parse. The CNV and FISH helpers were checked against
the original loop code on random data and give identical results
(`tests/test_helpers_match_original.R`).

Original file → new script(s):

| Original | Now |
|---|---|
| `HER2 sketch.Rmd` | `01_prepare_expression_data.R` (loading), `02` (FISH vs. expression), `03` (chr17q heatmaps), `04` (Figure 3), `06` (CNV counts, Figure 4a-b); PAM classifier removed (not in the paper) |
| `cnv_HER2.R` | `03_figure2_chr17_heatmaps.R` |
| `CNV prediction in RNA data.Rmd` | `05_cnv_calling_phylogeny.Rmd`, `06` (Figure 4d), `07` (Figure 5b) |
| `FISH probability.Rmd` | `02_fish_her2_status.Rmd` |
| `phylogeny reconstruction_mibc.Rmd` | removed (microinvasion cohort, not in the paper); its `cnv_data` construction is reused in 05 |

## A. Fixes that may change an output — please check

The original code would fail at these points or silently use the wrong
samples, so the figures were probably made by running chunks interactively.

| # | Where now | Original | Now |
|---|---|---|---|
| A1 | `R/expression_helpers.R` `build_her2_cohort()` | old-batch NL + DCIS taken from whatever `edata`/`pdata` were in the session | loaded from `HER2_edata_new_batches.csv`, with a sample-count check |
| A2 | 04 PCA per patient (Fig. 3a) | `m` from all NL + DCIS columns of `mat`, labels from the DCIS-only table | `mat` subset to the same DCIS samples |
| A3 | 04 Suppl. Fig. 7a | indexed a matrix holding different samples (the DCIS_neg set) | batch-corrected VST of the DCIS + IDC data set |
| A4 | 04 Suppl. Fig. 7a | genes selected with `rownames(tt)` (row numbers → no genes) | interferon gene symbols (the published figure shows them) |
| A5 | 04 Suppl. Fig. 7a | `DCIS_amp` → `DCIS_tamp` on an ordered factor gave `NA`; DCIS_int and IDC_noamp samples included | renaming dropped; only DCIS_noamp, DCIS_amp and IDC_amp, as in the published figure |
| A6 | 03 per-patient heatmaps | NL columns taken from the unsorted sample table after sorting | NL columns identified on the sorted columns |
| A7 | 03 all-patient heatmap | ERBB2 line drawn at twice its position | both plots use Mb |
| A8 | 03 | only the first patient (21873) plotted | all patients |
| A9 | 05 | `cnv_data` undefined; `trees[i]` used a leftover `i` | `cnv_data` built as in the microinvasion script; `params$tree_index` |
| A10 | 05 | always read `512_master_cn.input.csv` | `<patient>_master_cn.input.csv` if present, else the §3 table |
| A11 | 05 Suppl. Fig. 10 | trees on all chromosomes, coloured by k-means | chr1-15 (paper Methods), rooted on the normal sample, coloured by type |
| A12 | 06, 07 | `chr_arm` never defined; `cn.noamp2` never created | `chr_arm` from `data/annotation/chr_arm.csv` |
| A13 | 06, 07 | GenVisR input columns named `variable`, `CNV`, ... | documented `cnFreq` columns |
| A17 | 04 Suppl. Fig. 6 | PCA coloured by batch | coloured by patient, as published |
| A16 | all | `grep(patient, patients)` substring match ("1" matches "10") | exact match, warning if it selects different samples |

## B. Kept as published, but worth a second look

**CNV calling (`R/cnv_helpers.R`)**

* B1. `signif(x, digits = 0)` in the noise projection is treated by R as
  `digits = 1`, not rounding to an integer, so a small partial overlap (say
  0.04) still counts as a supporting call. `round(x)` may have been intended.
* B2. In the HER2 merge rule `(abs(end + 1) - next_start) <= 1e6`, `abs()`
  wraps only `end + 1`, so the 1 Mb gap limit never applies.
* B4. In the noise projection `seg_length` is `end - start`; GRanges widths are
  `end - start + 1`.
* B5. `collapse_to_arms()` (07) never re-averages the last two rows of a table
  (only matters for tables with 28 or fewer arms).
* B6. The Q3 + 1.5×IQR cut-offs (38.5, 50.25, 45.875 %) are hard-coded; the
  code recomputes them and warns if they differ.

**Expression**

* B7. 04: `round(2^VST)` is used as counts for DESeq2.
* B8. 04: the DE results come from `dds` (NL + DCIS, not batch-corrected), not
  from the batch-corrected `dds_mat`. The paper's Methods also mention an lme4
  mixed model, which is not in these scripts.
* B9. 03: chr17 genes are picked by row position from `HER2_batches_edata.csv`
  (warning if the gene order differs); the 17q cut-off assumes sorted rows.
* B10. 03: the ERBB2 amplicon is hard-coded rows `45832:46093`.
* B11. 03: count tables are joined to gene coordinates by position.
* B12. 06: `segments_percent.csv` rows 19-36 are hard-coded.
* B19. `significant_genes()` keeps |log2FC| > 0.7, as the original code did,
  but the paper's Methods say > 0.75. Genes with |log2FC| between 0.7 and
  0.75 are in the code's lists and not in the paper's definition.

**FISH (02)**

* B13. Cells are kept if green + red > 2, which also removes cells with exactly
  2 signals (the comment said "less than 2").
* B14. The marginal-probability loop leaves signal 10 at 0 and overwrites
  signal 9 with the "small number for zeros". Suppl. Table 1's `Inf` at 9 and
  10 signals comes from this; the amp class is unaffected.
* B15. Reference names with "-" (e.g. `15615-g39_DCIS8`) never match the
  file-based names, and `02216_aa14_DCIS1` looks like a typo, so those regions
  are left out of the reference distributions. The script lists them.
* B16. Patient prefixes `02484` / `00699` are zero-padded, unlike the reference
  lists; the script stops if a patient matches no files.
* B17. Duplicate regions are found with a substring match ("DCIS1" also
  matches "DCIS10"-"DCIS19"); the script warns when that happens.

**Randomness**

* B18. Noise tables, `pratchet` and `pvclust` were not seeded in the
  original runs. `SEED` in `config.R` makes new runs repeatable.

## C. Still open

Nothing.

## D. Checked against the supplementary material

Matches the code: the CNV workflow in Suppl. Fig. 5 (50% purity, gain ≥ 2.25 /
loss ≤ 1.75, two noise runs, ≥ 2 of 3), Suppl. Table 1 (see B14), the region
labels in Suppl. Fig. 4, the interferon genes in Suppl. Fig. 7a (A4), and the
recurrent-arm labels in Figures 4d and 5b.

## E. Removed: code not used in the paper

* `phylogeny reconstruction_mibc.Rmd` (DCIS-with-microinvasion cohort), with
  its "exactly adjacent" segment-merge rule and data paths.
* The PAM classifier (pamr) of DCIS_neg vs. HER2-positive DCIS and its gene
  heatmap. It is not Figure 5a (different genes; also shows EN, DCIS_int and
  DCIS_amp), so the HER2-negative expression data are no longer loaded.
* Colouring trees by k-means cluster (the paper colours by sample type).
* Diagnostic plots with no figure: per-patient `plotFreq` and the pre-filter
  `plotAberration` (05), the plain `plot.phylo` tree (05; cellscape draws the
  published tree), the bin/segment logR histograms, and the CNV-frequency
  histograms (06, 07). The Q3 + 1.5*IQR cut-offs those histograms showed are
  still computed and checked against the published values
  (`recurrence_cutoff()`).

* DCIS vs. IDC comparison on the HER2_batches data (PCA per patient, DE
  IDC_amp vs. IDC_noamp), and the related design file.
* PCA and DE on the original batches only (superseded by the six-patient
  cohort in 04).
* Interferon-gene heatmaps with the DCIS_neg samples and the early
  original-batch version.
* limma/edgeR batch correction ("does not work well").
* The four-block version of the IDC interferon heatmap (the published Suppl.
  Fig. 7a is the single clustered heatmap).
* UPGMA and NJ trees and their cellscape plots (the paper uses maximum
  parsimony).
* A second FISH-vs-expression plot from an older `average_FISH.csv`.
* The posterior "direct computation" check in the FISH script (B14 explains
  the difference).

## F. Clean-up with no effect on results

* Paths in `config.R` (relative, overridable by environment variables); no
  `setwd()`.
* Missing `library()` calls added; syntax error `m[index, ]p` fixed; plots in
  loops are `print()`ed; Rmd boilerplate removed.
* Repeated code moved to `R/`: data loading and DESeq2 steps, FISH tables and
  plots, genome heatmaps, CNV calling, noise filter, trees, arm frequencies,
  per-patient PCA and gene heatmaps.
* `x[, -idx]` with a possibly empty `idx` (drops every column) replaced by
  `without_cols()` / `without_rows()`.
* pvclust labels coloured by sample type instead of a hard-coded vector for
  one patient.
* Small fixes: full paths from `list.files()`, re-running `.cnr` capping is
  safe, `element_text(20)` → `size = 20`, "×" label encoding, `size` →
  `linewidth`, unused objects and `View()` removed, LF/UTF-8 line endings.
