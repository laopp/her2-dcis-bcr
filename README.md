# Transcriptome and genome evolution during HER2-amplified breast neoplasia

Analysis code for:

> Lu P, Foley J, Zhu C, *et al.* Transcriptome and genome evolution during
> HER2-amplified breast neoplasia. *Breast Cancer Research* 23, 73 (2021).
> [doi:10.1186/s13058-021-01451-6](https://doi.org/10.1186/s13058-021-01451-6) ·
> [PubMed 34266469](https://pubmed.ncbi.nlm.nih.gov/34266469/)

## Research question

When are oncogenic drivers acquired as a breast lesion progresses, and how do
they change what the lesion becomes? HER2 (ERBB2) amplification is a good model
for this. It is acquired in ductal carcinoma in situ (DCIS), before invasion,
and its copy number can be measured cell by cell under the microscope. In some
patients, HER2-amplified and non-amplified DCIS ducts sit side by side in the
same breast. Comparing them shows what the tissue looked like just before and
just after the amplification.

The study asks:

1. What changes in the transcriptome when a DCIS duct gains HER2 amplification?
2. Which other copy-number changes (CNVs) come before HER2 amplification, and
   which come after it?
3. Do amplified and non-amplified ducts from the same patient share an
   ancestor, and how do subclones relate to each other?
4. How does non-amplified DCIS from HER2-positive patients differ from DCIS in
   patients who are HER2-negative?

## Study design

* **Patients.** 25 patients with HER2-positive invasive cancer were screened by
  HER2 immunohistochemistry. Six of them had HER2-negative DCIS foci mixed with
  HER2-overexpressing DCIS, and these six were studied in depth.
* **HER2 status per duct.** HER2 FISH signals were counted per cell. Ducts were
  classified as non-amplified (`DCIS_noamp`), intermediate (`DCIS_int`) or
  amplified (`DCIS_amp`) with a Bayesian classifier on the signal
  distributions (script 02, Supplementary Figures 2-4).
* **Expression.** About 500 cells per duct were laser-capture microdissected
  from FFPE sections and profiled with Smart-3SEQ 3' RNA sequencing. That gives
  93 samples from the six patients (6 normal, 38 DCIS_noamp, 7 DCIS_int,
  42 DCIS_amp), plus HER2-amplified invasive carcinoma (`IDC_amp`) from five
  patients.
* **Controls.** 30 DCIS ducts (`DCIS_neg`) from 10 ER-positive, HER2-negative
  patients.
* **Copy number.** CNVs were inferred from the RNA data (CNVkit on expression,
  multi-sample segmentation, filtered by consistency under added noise; scripts
  05-07). Low-pass
  whole-genome sequencing of matched samples from four patients was used to
  validate the calls.

## Key findings

* ERBB2 expression tracks the HER2 FISH signal per region (Figure 1d). The
  inferred CNVs show recurrent 17q gains around ERBB2, often with TOP2A
  (Figure 2).
* Patient is the main source of expression variation. Within each patient,
  amplified and non-amplified ducts separate. HER2-amplified DCIS
  up-regulates proliferation and interferon-stimulated genes (Figure 3).
* HER2-amplified DCIS carries more CNVs than non-amplified DCIS from the same
  patient. 1q gain and 8p loss are already present in non-amplified ducts, so
  they can precede HER2 amplification. Phylogenies show distinct amplified and
  intermediate subclones (Figure 4).
* Compared with HER2-negative patients' DCIS, non-amplified DCIS from
  HER2-positive patients keeps extracellular-matrix and PI3K-Akt genes
  expressed. DCIS from HER2-negative patients most often loses 6q and 11q
  (Figure 5).

See the paper for full results and statistics.

## How the code is organized

The scripts run in numeric order: data preparation first, then one script per
figure in paper order. Shared code lives in `R/`. Places where the code was
ambiguous, or where a fix could change a result, are marked `REVIEW:` in the
code and listed in [REVIEW_NOTES.md](REVIEW_NOTES.md).

```
config.R                     input/output paths, noise settings, random seed
install_packages.R           installs the R packages below
R/utils.R                    general helpers (PCA, sample ordering, DE filtering, ...)
R/expression_helpers.R       loading and combining the expression data, DESeq2 steps
R/fish_helpers.R             FISH signal tables, Bayesian posterior, density plots
R/genome_heatmap_helpers.R   binned-expression heatmaps along the genome (Figure 2)
R/cnv_helpers.R              CNV calling from RNA, noise filter, trees, arm frequencies
analysis/                    the analysis scripts, below
tests/                       checks that the helpers reproduce the original code
data/                        input data, not tracked (see data/README.md)
results/                     outputs, not tracked
```

| Script | Paper | What it does |
|---|---|---|
| `01_prepare_expression_data.R` | | Loads and combines the Smart-3SEQ data sets (original batches, batch 4, HER2-negative patients) and the batch-corrected matrix; saves `results/objects/expression_data.rds` |
| `02_fish_her2_status.Rmd` | Fig. 1d; Suppl. Figs. 2-4; Suppl. Table 1 | FISH vs. ERBB2 expression; signal/cell distributions; Bayesian probability of a cell being amplified; PCA of per-region distributions |
| `03_figure2_chr17_heatmaps.R` | Fig. 2 | Expression in 0.5 Mb bins relative to matched normal, per chromosome and per patient; ERBB2-amplicon and 17q gene heatmaps |
| `04_figure3_expression.Rmd` | Fig. 3; Suppl. Figs. 6, 7a | Batch correction, PCA per patient, DE DCIS_amp vs. DCIS_noamp, interferon-stimulated genes |
| `05_cnv_calling_phylogeny.Rmd` | Fig. 4c; Suppl. Figs. 5, 10 | Per patient: CNVkit input, multi-sample segmentation, noise filter, CNV calls, phylogeny |
| `06_figure4_cnv_burden.Rmd` | Fig. 4a, 4b, 4d | CNVs per DCIS group, unique vs. shared CNVs, arm-level CNV frequencies |
| `07_figure5_her2_negative.Rmd` | Fig. 5b | CNV frequencies in HER2-negative DCIS; also a PAM classifier vs. HER2-negative DCIS that is not in the paper |
| `08_mibc_cnv_phylogeny.Rmd` | | The same CNV workflow for the DCIS-with-microinvasion cohort |

Not produced by this code: Fig. 5a (ECM genes from DE of DCIS_noamp vs. DCIS_neg
and ToppFun), Suppl. Fig. 1 (FISH image analysis), the ISG
scores in Suppl. Figs. 7b and 8, the WGS side of Suppl. Fig. 9, Suppl. Fig. 11
(MYC) and the cBioPortal views in Suppl. Figs. 13-14. Heatmaps marked "drawn
with ClustVis" are exported as matrices for [ClustVis](https://biit.cs.ut.ee/clustvis/).

### Data flow

```
data/expression ──> 01 ──> expression_data.rds ──> 03, 04, 06, 07
data/fish ─────────> 02
CNVkit .cnr ──────> 05 (per patient) ──> <patient>_cn.input.csv ──> 06
data/cnv/her2_neg_test_table ──> 07
```

CNVkit runs outside R. Script 05 writes its input tables (section 1) and reads
its `.cnr` output (section 2).

## Running

1. Install the packages: `Rscript install_packages.R`
2. Put the data in `data/` (see [data/README.md](data/README.md)), or set
   `HER2_DATA_DIR` / `HER2_RESULTS_DIR` in `~/.Renviron`.
3. From the repository root:

```r
source("analysis/01_prepare_expression_data.R")
rmarkdown::render("analysis/02_fish_her2_status.Rmd")
source("analysis/03_figure2_chr17_heatmaps.R")
rmarkdown::render("analysis/04_figure3_expression.Rmd")
for (p in c("21873", "15615", "2484", "699", "2216", "18246")) {
  rmarkdown::render("analysis/05_cnv_calling_phylogeny.Rmd", params = list(patient_id = p),
                    output_file = paste0("05_cnv_", p, ".html"))
}
rmarkdown::render("analysis/06_figure4_cnv_burden.Rmd")
rmarkdown::render("analysis/07_figure5_her2_negative.Rmd")
```

Script 05 skips the slow CNVkit-prep and segmentation steps unless
`run_cnvkit_prep = TRUE` / `run_segmentation = TRUE` is passed in `params`.

To check the helpers against the original code:
`Rscript tests/test_helpers_match_original.R`

## R packages

CRAN: here, rmarkdown, knitr, ggplot2, reshape2, dplyr, plyr, stringr, purrr,
gridExtra, scales, FactoMineR, factoextra, gplots, pamr, phangorn, pvclust,
dendextend, ggfortify, RMThreshold.
Bioconductor: DESeq2, limma, edgeR, ComplexHeatmap, SummarizedExperiment,
BiocParallel, GenomicRanges, IRanges, S4Vectors, copynumber, GenVisR, cellscape.
External: [CNVkit](https://cnvkit.readthedocs.io/).

RMThreshold and cellscape may not be in current CRAN / Bioconductor releases.
`install_packages.R` falls back to the CRAN archive and GitHub for them.
Package versions used for the paper were not recorded. Each Rmd ends with
`sessionInfo()` so new runs are documented.

## Reproducibility notes

* The noise tables, `pratchet`, `kmeans` and `pvclust` are random. The
  original runs were not seeded, so reruns reproduce the method, not the exact
  random draws. `SEED` in `config.R` makes new runs repeatable.
* The DE in the code uses DESeq2; the paper's Methods also describe a linear
  mixed model (lme4) for DCIS_noamp vs. DCIS_amp, which is not in these scripts.
