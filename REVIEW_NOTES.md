# Code review notes

What changed between the original scripts used for the paper and the
cleaned-up versions, grouped by how much each change can affect results.
Each item is also marked `REVIEW:` at the matching line in the code.

The cleaned-up scripts could not be run end-to-end because the data are not
in the repository. All scripts parse. The CNV helpers in `R/cnv_helpers.R`
were checked against the original loop code on 25 random data sets and give
identical results (`tests/test_helpers_match_original.R`).

## A. Please check: fixes that may change an output

The original code would either fail at these points or silently use the wrong
samples. Most likely the figures were made by running chunks interactively,
in an order that worked. Please compare each item with the published figure.

| # | Script / section | Original | Now |
|---|---|---|---|
| A1 | 01 §2 DE | `results(dds, contrast = c("type", "DCIS_amp", "DCIS_no_amp"))`: `dds` undefined, level spelled differently from everywhere else | `dds_DCIS` and `"DCIS_noamp"` |
| A2 | 01 §6 batch 4 | old-batch NL+DCIS taken from whatever `edata`/`pdata` were in the session (at that point the DCIS/IDC table, which has no NL) | reloaded from `HER2_edata_new_batches.csv`, with a check that the sample count matches `pdata_DCIS_2` |
| A3 | 01 §6 PCA per patient | `m` built from all columns of `mat` (NL+DCIS), labels from `pdata_DCIS_4` (DCIS only): rows and labels misaligned | `mat` subset to the `pdata_DCIS_4` samples |
| A4 | 01 §6 heatmap with DCIS_neg | columns of the full NL+DCIS+neg matrix ordered by an index computed on the DCIS-only subset | matrix subset to the same DCIS samples before ordering |
| A5 | 01 §6 ISG heatmap with IDC | used `mat`, which at that point held the DCIS_neg matrix (different samples), with the IDC sample table | batch-corrected VST recomputed for the IDC data set |
| A6 | 01 §6 ISG heatmap with IDC | genes selected with `rownames(tt)` (row numbers, so no genes match) | `tt$Gene.symbol` |
| A7 | 01 §6 ISG heatmap | `DCIS_amp` renamed to `DCIS_tamp` on an ordered factor, giving `NA`; the legend lists `DCIS_amp` | renaming dropped |
| A8 | 02 per patient | the "#OR" normalisation took NL positions from the *unsorted* sample table after sorting the columns | NL columns identified on the sorted columns |
| A9 | 02 cohort plot | red ERBB2 line at `gene_end / bin.size` while the x axis is `bin.start / bin.size / 2`, so the line was drawn at twice ERBB2's position | both plots use Mb |
| A10 | 02 per patient | only the first patient (21873) was plotted | all patients, one PDF each |
| A11 | 03 cellscape | `cnv_data` undefined in the HER2 script | built as in the MIBC script |
| A12 | 03 bab tree | `trees[i]` used a leftover `i` | `tree_index <- 1` (set it to the tree used in the paper) |
| A13 | 03 singleton filter | always read `512_master_cn.input.csv`, whatever the patient | reads `<patient>_master_cn.input.csv` if it exists, otherwise the table from §3 |
| A14 | 03 §5 | `chr_arm` never defined; `cn.noamp2` never created | `chr_arm` read from `data/annotation/chr_arm.csv`; `cn.noamp2` built like `cn.amp2` |
| A15 | 03 §5-6 | GenVisR input columns named `variable`, `CNV`, ... | documented `cnFreq` columns: `chromosome, start, end, segmean, sample` |
| A16 | 04 noise | only the mean 0 / sd 1 set was generated (in a variable named `table_noise_pt5_1pt5`), but §3 also reads `noise_pt5_1pt5` tables | both noise sets are generated |
| A17 | 04 QC histogram | "segment logR" histogram drawn after the logR had been replaced by CN states | uses the median-centred segment logR |
| A18 | 03 clone colours | 8 clone ids for 4 colours (recycled) | 4 ids for k = 4 |
| A19 | all | `grep(patient, patients)` substring match ("1" matches "10") | exact match, with a warning if it selects different samples than `grep` |

## B. Kept as published, but worth a second look

These affect results, so they were left alone and only flagged.

**CNV calling (R/cnv_helpers.R)**

* B1. `signif(x, digits = 0)` in the noise projection is treated by R as
  `digits = 1` (one significant digit), not rounding to an integer. A small
  partial overlap (say 0.04) stays non-zero and counts as a supporting call in
  the noise filter. `round(x)` may have been intended. *(project_calls)*
* B2. In the HER2 segment-merging rule `(abs(end + 1) - next_start) <= 1e6`,
  `abs()` wraps only `end + 1`, so the 1 Mb gap limit never applies: any
  neighbouring segments on the same arm with the same calls are merged. The
  intent was probably `abs(end + 1 - next_start) <= 1e6`. *(merge_adjacent_segments)*
* B3. The HER2 and MIBC scripts merge segments differently: same arm with any
  gap (B2) vs. exactly adjacent, any arm. Both are kept via `merge_rule`.
* B4. In the noise projection `seg_length` is `end - start`, but GRanges widths
  are `end - start + 1`.
* B5. `collapse_to_arms()` (HER2-negative section) never re-averages the last
  two rows of a table. This only matters if a table has 28 or fewer arms,
  because only the first 27 rows are kept.
* B6. The Q3 + 1.5×IQR cut-offs (38.5, 50.25, 45.875 %) are hard-coded. The
  code now recomputes them and warns if they differ.

**Expression (01, 02)**

* B7. 01 §6: `round(2^VST)` is used as counts for DESeq2. VST is not exactly
  log2 counts, so this is not a standard approach.
* B8. 01 §6: the DCIS_amp vs. DCIS_noamp results come from `dds` (NL+DCIS,
  not batch-corrected) rather than from `dds_mat` (batch-corrected, DCIS only).
  Check which one the paper reports.
* B9. 01 §5: chr17 genes are picked by row position from a different table
  (`HER2_batches_edata.csv`), which assumes both tables list the same genes in
  the same order (a warning is raised if not). The 17q cut-off also assumes the
  rows are sorted by position.
* B10. 02: the ERBB2 amplicon genes are hard-coded rows `45832:46093`. The
  script prints the first and last gene so they can be checked.
* B11. 02: the count tables are joined to gene coordinates by position.
* B12. 01 §6: the ISG heatmap blocks are fixed sample counts (1-39, 40-84,
  85-89, 90-97). A check stops the script if there are not 97 samples.
* B13. 01 §7: `segments_percent.csv` rows 19-36 are hard-coded.

**FISH (05)**

* B14. Cells are kept if green + red > 2. The comment said "remove cells with
  less than 2", but `> 2` also removes cells with exactly 2 signals.
* B15. The marginal probability loop is offset by one row, which happens to
  match how it is used, but signal 10 is never filled (stays 0, so its
  posterior is NaN), and the line meant to add a tiny value "to zeros"
  overwrites signal 9 instead. The script now also computes the marginal
  directly and prints the signals where the posterior differs.
* B16. Reference sample names containing "-" (e.g. `15615-g39_DCIS8`,
  `21873_b52-DCIS3`) can never match, because `make.names()` turns "-" into "."
  in the file-based names. `02216_aa14_DCIS1` looks like a typo. Those
  reference regions are silently left out of the noamp/amp reference
  distributions. The script now warns and lists them.
* B17. Patient prefixes `02484` and `00699` are zero-padded, while the
  reference lists use `2484_` and `699_`. The script stops with a clear message
  if a patient matches no files.
* B18. Duplicate regions are found with `grepl(name, ...)`, a substring match
  ("DCIS1" also matches "DCIS10"-"DCIS19"), and only names that occur exactly
  twice are merged. The script warns when this picks up extra columns.
* B19. The HER2-group label lists in the PCA chunk differ from the lists in
  the notes above it (p2, p3, p10). The code version is kept, with a check
  that each list has one label per region.

**Randomness**

* B20. The noise tables, `pratchet`, `kmeans` and `pvclust` were not seeded,
  so the published trees and clusters cannot be reproduced exactly. A seed
  (`SEED` in `config.R`) is now set for new runs.

## D. Checked against the published supplementary material

Compared with Additional file 1 (supplementary figures and tables). No code
was changed as a result; these are notes for you to confirm.

**Matches the code**

* Suppl. Fig. 5 (CNV workflow): 50% purity, gain ≥ 2.25 / loss ≤ 1.75 copies,
  two Gaussian-noise runs, keep calls seen in ≥ 2 of 3 runs. This is what
  `discretize_cn()` and `filter_cn_with_noise()` do (the code uses `< 1.75`
  for loss, a boundary-only difference).
* Suppl. Table 1 (FISH posterior) shows `Inf` for amp at 9 and 10 signals.
  That is exactly what the marginal-probability quirk in B15 produces, so the
  published table came from this code. The class assignments (amp) are not
  affected.
* Suppl. Fig. 4 (FISH PCA) has 7 regions for patient 2 and DCIS_int regions
  for patient 3. This matches the label lists in the code, not the ones in the
  notes (B19), so keeping the code version was right.
* Suppl. Fig. 7a shows interferon-stimulated genes, which supports fix A6
  (`tt$Gene.symbol`; the original `rownames(tt)` would select no genes).
* Figure 4d / 5b labels (1q+ 53%, 8p- 39%, 6q- 67%, 11q- 67%) match the
  hard-coded annotations in script 03.

**Differs from the code as written**

* D1. Suppl. Fig. 10 trees and heatmaps show chromosomes 1-15 only (the paper's
  Methods also say only chr1-15 were used for phylogeny). Script 03 builds the
  trees from every row of `cn.input`. Elsewhere the code keeps `[1:27, ]`,
  which is the 27 arms of chr1-15, so the trees were probably built from a
  table cut to those rows.
* D2. Suppl. Fig. 10 colours the samples by type (Normal / DCIS_noamp /
  DCIS_amp) and includes the normal sample as the root. `plot_cellscape_tree()`
  colours by k-means cluster (k = 4), as in the original script.
* D3. Suppl. Fig. 6 colours the PCA by patient. The code calls
  `plotPCA(..., intgroup = "batch")`.
* D4. Suppl. Fig. 7a has three groups (DCIS_noamp, DCIS_amp, IDC_amp) in one
  heatmap with clustered rows. The code's type order also includes DCIS_int and
  IDC_noamp, and the four-block version has an IDC_noamp block (columns 85-89).
  The published version looks like the single-heatmap `ht` with IDC_noamp (and
  possibly DCIS_int) samples removed.

## C. Clean-up with no effect on results

* Hard-coded Windows/Mac paths and `setwd()` replaced by `config.R`
  (`here::here()` relative paths, overridable with environment variables).
* Missing `library()` calls added (DESeq2, FactoMineR, factoextra, gplots,
  pamr, limma, edgeR, dplyr, ComplexHeatmap, reshape2, ggplot2, purrr, ...).
* Syntax error `m[index, ]p` (01) fixed.
* The analysis that sat inside 01's `include = FALSE` setup chunk (so none of
  its plots showed) was split into normal chunks.
* Plots made inside `for` loops are now `print()`ed, so they appear when knitted.
* Per-patient plot titles use the patient id instead of fixed "p1" / "case1" /
  "case3" / "patient 4".
* Rmd template boilerplate removed (`summary(cars)`, `plot(pressure)`).
* Duplicated code turned into functions: CNVkit input writing, .cnr capping,
  segmentation and CN calling, the noise filter, tree-edge relabelling and
  cellscape plotting, the arm-frequency tables, the per-patient PCA, and the
  Figure 2 binning and plotting.
* `x[, -idx]` with a possibly empty `idx` (which drops *every* column)
  replaced by `without_cols()` / `without_rows()`.
* `list.files(path = ...)` now returns full paths (the original then read the
  files relative to the working directory). `.cnr` capping skips files that
  are already capped, so re-running it no longer makes `-locap3-locap3` files.
* `n.segs.15` indexed the first file for every patient (`cn.input[[1]]`) and
  passed a stray second argument to `which()`. This column is not plotted.
* FISH per-sample table looked up `$X.green` after renaming it to `green`
  (all zeros). This table is not used further.
* `element_text(20)` set the font *family*, not the size. Now `size = 20`.
* Mis-encoded "Q3 + 1.5�IQR" label fixed (×). `size` → `linewidth` for lines
  (ggplot2 ≥ 3.4). The duplicate `scale_fill_hue()` before
  `scale_fill_manual()` was removed.
* Unused `load()` of four `.RData` files, the unused `chr.to.exclude`, `View()`
  and the dead `#OR`/`melt` re-run in 02 removed. The unused `mat2` in
  01 §6 (DCIS_neg) removed.
* The exploratory limma batch correction ("does not work well") and the
  superseded early interferon heatmap are kept but set to `eval = FALSE`.
* CRLF line endings and Latin-1 encoding converted to LF / UTF-8.
