# Input data

The data are not in this repository. Put them here (or point `HER2_DATA_DIR`
at another folder, see `config.R`) using the layout below. The right-hand
column shows where each file lived in the original working folders, so you
can copy them across.

Abbreviations: `G:` = `Google Drive/`, `HP` = `G:/HER2 project/`,
`B4` = `HP/HER2 paper/102419/include new batch4 data/`,
`MP` = `G:/DCIS microinvasion/CNV analysis/permutation test/multipcf/`.

| Path under `data/` | Used by | Original location |
|---|---|---|
| `fish/average_FISH.csv` | 01 | `HP/HER2 FISH counting image_051120/average_FISH.csv` |
| `fish/probe_rates/*_probe_rates.csv` | 05 | `HP/HER2 FISH counting image_051120/probe_rates/` |
| `fish/probe_rates/average_FISH.csv` | 05 | same folder (has a `HER2.FISH` column) |
| `expression/HER2_edata_new_batches.csv` | 01 | `HP/HER2 paper/102419/` |
| `expression/HER2_pdata_new_batches.csv` | 01 | `HP/HER2 paper/102419/` |
| `expression/HER2_batches_edata.csv` | 01, 02 | `HP/HER2_batchs/data_files/edata.csv` |
| `expression/HER2_batches_design.csv` | 01 | `HP/HER2_batchs/data_files/design.file.csv` |
| `expression/DCIS_neg_edata.csv` | 01 | `HP/Her2_neg_low/DCIS_neg_noamp_103018/data_file/edata.csv` |
| `expression/DCIS_neg_pdata.csv` | 01 | `HP/Her2_neg_low/DCIS_neg_noamp_103018/data_file/pdata.csv` |
| `expression/pamr.DCIS.txt` | 01 | `HP/HER2 paper/102419/pamr.DCIS.txt` |
| `expression/batch4_raw_reads.csv` | 01 | `G:/DCIS microinvasion/MIBC_batch2_101519/data/200207.raw_reads.csv` |
| `expression/batch4_pdata.csv` | 01 | `G:/DCIS microinvasion/MIBC_batch2_101519/data/pdata_batch4.csv` |
| `expression/pdata_DCIS_2_new_FISH_adj.csv` | 01 | `B4/` |
| `expression/mat.csv` | 01 | `B4/` |
| `expression/IDC_edata.csv` | 01 | `B4/` |
| `expression/pdata_DCIS_2_IDC_includ.csv` | 01 | `B4/` |
| `expression/edata1.csv`, `expression/pdata1.csv` | 02 | working folder of `cnv_HER2.R` |
| `annotation/gene_pathway.csv` | 01 | `HP/HER2 paper/102419/` |
| `annotation/hg38_chrom_sizes.txt` | 02 | `MP/HER2 project/HER2_old batches/` |
| `annotation/ENStable.csv` | 03, 04 | `G:/DCIS microinvasion/CNV analysis/permutation test/import-rna/` |
| `annotation/chr_arm.csv` | 03 | **not in the original scripts**, see below |
| `cnv/her2_old_batches/edata.csv`, `pdata.csv` | 03 | `MP/HER2 project/HER2_old batches/` |
| `cnv/her2_old_batches/cnvkit/<patient>/<run>/*.cnr` | 03 | CNVkit output (working folder) |
| `cnv/cn_input/*_cn.input.csv`, `sample.type.csv`, `segments_percent.csv` | 01, 03 | `B4/cn.input/` |
| `cnv/master_test_table/<patient>_master_cn.input.csv` | 03 | `MP/HER2 project/master.test.table/` |
| `cnv/her2_neg_test_table/*cn.input.csv`, `sample.type.csv` | 03 | `MP/HER2_neg samples/test.table/` |
| `cnv/mibc/edata_order.csv`, `pdata_order.csv` | 04 | `G:/DCIS microinvasion/CNV analysis/20180124 data files_microinvasion/` |
| `cnv/mibc/cnvkit/<patient>/<run>/*.cnr` | 04 | CNVkit output (working folder) |

`<run>` is `orig`, `noise_0_1` or `noise_pt5_1pt5`.

Section 2 of scripts 03 and 04 writes segment tables to
`results/cnv/test_table/` and `results/cnv/mibc_test_table/`. To start from the
tables used for the paper, copy them there from
`MP/HER2 project/HER2_old batches/test.table/<run>_<patient>.csv` and
`/Volumes/common/exome.complete/AP24/RNA_expression_breast/mibc_project/test.table/<run>_<patient>.locap3.csv`.

## `annotation/chr_arm.csv`

The arm-level frequency plots (script 03, sections 5 and 6) use an object
`chr_arm` that was created interactively and is not in any of the scripts. It
needs one row per arm, in the same order as the first 27 rows of the
`*cn.input.csv` tables, with the columns `chromosome`, `start` and `end` (hg38).
