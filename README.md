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
  distributions (script 05, Supplementary Figures 2, 3 and 4).
* **Expression.** About 500 cells per duct were laser-capture microdissected
  from FFPE sections and profiled with Smart-3SEQ 3' RNA sequencing. That gives
  93 samples from the six patients (6 normal, 38 DCIS_noamp, 7 DCIS_int,
  42 DCIS_amp), plus HER2-amplified invasive carcinoma (`IDC_amp`) from five
  patients.
* **Controls.** 30 DCIS ducts (`DCIS_neg`) from 10 ER-positive, HER2-negative
  patients.
* **Copy number.** CNVs were inferred from the RNA data (CNVkit on expression,
  multi-sample segmentation, filtered by consistency under added noise). Low-pass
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

The scripts follow the questions above. Paths, package loading and clear coding
errors have been fixed. Places where the code was ambiguous, or where a fix
could change a result, are marked `REVIEW:` in the code and listed in
[REVIEW_NOTES.md](REVIEW_NOTES.md).

## Layout

```
config.R                 all input/output paths, noise settings, random seed
install_packages.R       installs the R packages below
R/utils.R                shared helpers (PCA, sample ordering, DE filtering, ...)
R/cnv_helpers.R          CNV-from-RNA pipeline (CNVkit input, multipcf, noise filter, trees)
analysis/                the five analysis scripts, run in numeric order
tests/                   checks that the refactored helpers match the original code
data/                    input data, not tracked (see data/README.md)
results/                 outputs, not tracked
```

## Scripts

| Script | Paper figure | What it does | Main outputs |
|---|---|---|---|
| `analysis/01_her2_expression_analysis.Rmd` | Figure 3 (PCA, differential expression); CNV counts (Figure 4) | Smart-3SEQ processing and wrangling: FISH vs. ERBB2 expression, DESeq2/VST, PCA per patient, DE HER2-amp vs. non-amp DCIS, PAM classifier, chr17q and interferon-gene heatmaps, batch-4 integration and batch correction, DCIS vs. IDC, number of CNVs per DCIS group | heatmap matrices for ClustVis (`results/heatmaps/`), `results/objects/dcis_batch4_integrated.rds`, CNV-count plots |
| `analysis/02_figure2_expression_cnv_heatmaps.R` | Figure 2 | Expression in 0.5 Mb bins relative to matched normal, per chromosome, cohort-level and per patient; ERBB2 amplicon gene heatmap | `results/figure2/*.pdf` |
| `analysis/03_cnv_calling_phylogeny_her2.Rmd` | Figures 4 and 5b | CNV calling from RNA (CNVkit + multipcf) with noise-based filtering, phylogenies (pratchet, bab, UPGMA, NJ, cellscape, pvclust), arm-level CNV frequencies in amp / non-amp / HER2-negative DCIS | `results/cnv/cn_input/<patient>_cn.input.csv`, tree and frequency plots |
| `analysis/04_cnv_calling_phylogeny_mibc.Rmd` | supplementary (to confirm) | The same CNV workflow for the DCIS-with-microinvasion cohort | `results/cnv/mibc_cn_input/`, trees |
| `analysis/05_fish_signal_distribution.Rmd` | Supplementary Figures 2, 3 and 4 | HER2 FISH signals/cell: reference distributions, Bayesian posterior of amplification, per-patient densities, PCA of per-region distributions | `results/fish/density_plot.pdf`, `results/fish/pca_plot.pdf` |

Figure mapping: Figure 2 = script 02, Figure 3 = script 01 (PCA and
differential expression), Figures 4 and 5b = script 03. Script 01 section 7
draws the CNV-count plots for Figure 4 from script 03's output.

Supplementary material (from the paper's Additional file 1):

| Item | Content | Script |
|---|---|---|
| Suppl. Fig. 1 | FISH image analysis pipeline (segmentation, signal counting) | not in this repo |
| Suppl. Fig. 2 | ERBB2 signal/cell density, reference DCIS_noamp vs. DCIS_amp | 05 |
| Suppl. Fig. 3 | ERBB2 signal/cell density per region, per patient | 05 |
| Suppl. Fig. 4 | PCA of per-region FISH signal distributions, per patient | 05 |
| Suppl. Fig. 5 | CNV-from-RNA workflow (CNVkit, multi-sample segmentation, noise filter) | 03 / 04 (`R/cnv_helpers.R`) |
| Suppl. Fig. 6 | PCA of all samples after batch correction, coloured by patient | 01 section 6 |
| Suppl. Fig. 7a | Interferon-stimulated gene heatmap, DCIS and IDC | 01 section 6 |
| Suppl. Fig. 7b, 8 | ISG scores (singscore), TCGA comparison | not in this repo |
| Suppl. Fig. 9 | Smart-3SEQ vs. WGS copy-number comparison | Smart-3SEQ side: 03; WGS (QDNAseq): not in this repo |
| Suppl. Fig. 10 | Phylogenies and CNV heatmaps per patient (cellscape) | 03 |
| Suppl. Fig. 11 | MYC expression | not in this repo |
| Suppl. Fig. 12b | Phylogenies with IDC samples | 03 (IDC samples added to the input) |
| Suppl. Fig. 13, 14 | TCGA copy-number views from cBioPortal | not code |
| Suppl. Fig. 15 | CNV calls in HER2-negative DCIS per patient | 03 helpers on the HER2-negative tables |
| Suppl. Table 1 | Posterior probability non-amplified / amplified by signals/cell | 05 |

### Dependencies between scripts

```
05 (FISH)    independent
01 section 6 -> results/objects/dcis_batch4_integrated.rds -> 02
03 / 04      CNVkit .cnr -> segment tables -> *_cn.input.csv -> 01 section 7, 03 sections 5-6
```

CNVkit runs outside R. Scripts 03 and 04 write its input tables (section 1)
and read its `.cnr` output (section 2).

## Running

1. Install the packages: `Rscript install_packages.R`
2. Put the data in `data/` (see [data/README.md](data/README.md)), or set
   `HER2_DATA_DIR` / `HER2_RESULTS_DIR` in `~/.Renviron`.
3. From the repository root:

```r
rmarkdown::render("analysis/01_her2_expression_analysis.Rmd")
source("analysis/02_figure2_expression_cnv_heatmaps.R")
for (p in c("21873", "15615", "2484", "699", "2216", "18246")) {
  rmarkdown::render("analysis/03_cnv_calling_phylogeny_her2.Rmd",
                    params = list(patient_id = p),
                    output_file = paste0("03_cnv_", p, ".html"))
}
rmarkdown::render("analysis/04_cnv_calling_phylogeny_mibc.Rmd")
rmarkdown::render("analysis/05_fish_signal_distribution.Rmd")
```

Scripts 03 and 04 skip the slow CNVkit-prep and segmentation steps unless
`run_cnvkit_prep = TRUE` / `run_segmentation = TRUE` is passed in `params`.

To check the helpers: `Rscript tests/test_helpers_match_original.R`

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
* Heatmaps for the paper were drawn with [ClustVis](https://biit.cs.ut.ee/clustvis/)
  from the matrices that script 01 writes to `results/heatmaps/`.
