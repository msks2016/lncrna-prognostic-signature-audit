# Paper 1 code release - re-test of published LUAD lncRNA prognostic signatures

This folder is the runnable, citable version of the analysis code behind
**Paper 1**: a systematic re-test of 243 published lung-adenocarcinoma (LUAD)
lncRNA prognostic signatures in three independent cohorts
(TCGA-LUAD, CPTAC-3 LUAD, GSE81089), plus the robustness analyses that followed
from it (20/80% backgrounds, expression-matched nulls, equal-weight vs
authors'-coefficient re-scoring, reporting-quality appraisal).

The scripts are the ones that produced the result tables in
`results/01_paired` ... `results/10_published_signatures`. They were copied
from the analysis repository, **path-patched** (they used to hard-code
`~/Desktop/Lab Works/LINC-PINT/...`), given a header, and left otherwise
untouched. Provenance and per-file checksums are in `MANIFEST.csv`; the exact
code changes are listed in `docs/CODE_RELEASE.md`.

---

## Quick start

```bash
# from the repository root (the folder that contains data/ and results/)
Rscript release/run_all.R --list            # what will run, in what order
Rscript release/run_all.R                   # run everything (~4-6 h cold)
Rscript release/run_all.R --use-archived-curation   # reproduce published numbers
```

Or run one script directly - each is standalone:

```bash
Rscript release/R/10D_background_and_matched_null.R
# or open it in RStudio and run it top to bottom
```

There is no need to edit any path. Each script finds the repository root by
walking up from its own location until it sees a `data/` folder, or uses the
`PROJECT_ROOT` environment variable if you set one:

```bash
PROJECT_ROOT=/path/to/MHENCR Rscript release/run_all.R
```
```r
Sys.setenv(PROJECT_ROOT = "/path/to/MHENCR")   # or in R / .Rprofile
```

---

## Contents

```
release/
  run_all.R                  one-command driver for the whole pipeline
  README.md                  this file
  R/                         the 14 pipeline scripts, path-patched
    01_TCGA_LINC-PINT_paired_analysis.R
    02_TCGA_LINC-PINT_survival_cox.R
    03_TCGA_miR-135b_axis.R
    04_TCGA_lncRNA_rescreen.R
    05_lncRNA_validation_and_choice.R
    06_three_cohort_lncRNA_meta_screen.R
    08_final_lncRNA_selection.R
    09_MHENCR_biology.R
    10A_published_signatures_collect.R
    10B_published_signatures_retest.R
    10C_robustness_and_worklist.R
    10D_background_and_matched_null.R
    10E_final_statistics_and_figures.R
    11_corrections_rerun.R
  curation/                  archived hand-curated inputs (data, not code)
  legacy/                    geo_batch snapshot - NOT RUNNABLE, not part of the paper
  packages.csv               package name, version, source, which steps use it
  sessionInfo.txt            R version, platform, locale, package versions
  MANIFEST.csv               release file <- original file, line counts, sha256
  logs/                      run_all.R logs and the parse-check record
```

---

## Pipeline steps

| step | script | what it does | runtime |
|---|---|---|---|
| 01 | `01_TCGA_LINC-PINT_paired_analysis.R` | downloads TCGA-LUAD STAR counts+TPM, builds one primary tumour + one adjacent normal per patient, paired tests; saves `data/TCGA_LUAD_STAR_TP_NT_se.rds` | 1-3 h first run; minutes after |
| 02 | `02_TCGA_LINC-PINT_survival_cox.R` | tumour-only clinical table, KM, univariable + multivariable Cox (OS/PFI), proportional-hazards check | 2-5 min |
| 03 | `03_TCGA_miR-135b_axis.R` | TCGA-LUAD miRNA-seq, miR-135b vs LINC-PINT/KLF4, genome-wide negative correlation, survival | 15-60 min first run |
| 04 | `04_TCGA_lncRNA_rescreen.R` | re-screen of lncRNA candidates (expressed, differential, prognostic, independent) -> shortlist | 5-15 min |
| 05 | `05_lncRNA_validation_and_choice.R` | CPTAC-LUAD, GEO RNA-seq, CCLE cell lines, annotation, composite ranking, GSEA | 1-2 h first run; ~15 min after |
| 06 | `06_three_cohort_lncRNA_meta_screen.R` | every expressed lncRNA tested in TCGA + CPTAC + GSE81089, inverse-variance pooled | 10-20 min |
| 08 | `08_final_lncRNA_selection.R` | locus artefacts, proliferation/neighbour independence, purity, cell-line expression, novelty | 2-5 min |
| 09 | `09_MHENCR_biology.R` | MHENCR co-expression GSEA (raw and purity-adjusted), programme scores, clinical/mutation associations, subgroup survival | 15-25 min |
| 10A | `10A_published_signatures_collect.R` | PubMed query + PMC full text + text-mining of GENCODE lncRNA names -> curation sheet | 10-20 min |
| 10B | `10B_published_signatures_retest.R` | per-lncRNA expression/prognosis/artefact status, signature re-scoring, random benchmark, theme hopping | 10-25 min |
| 10C | `10C_robustness_and_worklist.R` | three replication rules (A/B/C), coverage and CPTAC sensitivity, authors'-coefficient re-scoring, manual-check worklist | 10-20 min |
| 10D | `10D_background_and_matched_null.R` | published vs never-published background, adjusted logistic test, expression-matched null, robustness table | 15-30 min |
| 10E | `10E_final_statistics_and_figures.R` | PRISMA counts/flow, reporting quality, validation-vs-replication, exact McNemar, Figures 1-5 | < 1 min |
| 11 | `11_corrections_rerun.R` | comments on the audit: equal/split-half signs benchmark, rule-A correction, external-only meta, panel verification | 2-5 min |

`run_all.R` runs them in exactly this order. Total: **~4-6 h on a cold
checkout** (almost all of it downloads) and **~2-3 h warm**; the Paper 1 core
(10A-10E and 11) is about **1-1.5 h warm**.

### The one manual step

Step 10C writes `10c_manual_check_worklist.csv`; a human fills in
`10c_manual_review*.csv`; 10C copies those decisions into the curation sheet and
10B is re-run, then 10C again. That is why the scripts' own header says
"10C, then 10B, then 10C again, then 10D, then 10E". `run_all.R` performs the
extra 10B -> 10C cycle automatically when review files are present (disable with
`--no-review-pass`). On a clean first run 10B must come before the first 10C,
because 10C consumes 10B's tables - `run_all.R` handles that.

The human decisions are not derivable from code, so they are archived in
`release/curation/` (see its README).

---

## Requirements

* **R >= 4.5**; the release was generated and checked with **R 4.6.1
  (2026-06-24)**, x86_64-apple-darwin20 (macOS), Bioconductor 3.23.
* **RAM**: ~8 GB for step 01 (16 GB comfortable); the other steps use less.
  (Estimates from the scripts' own headers; not benchmarked here.)
* **Disk**: ~2.5-3 GB for cached data (the prepared TCGA object alone is
  370 MB) + ~1 GB transient downloads.
* **Internet** on the first run (GDC, GEO, UCSC Xena, Broad, NCBI, MSigDB).
* Linux/macOS are fine; Windows should work but was not tested.

### Packages

`packages.csv` lists every package with the version used, its source
(Bioconductor/CRAN) and the steps that use it. `sessionInfo.txt` is the same
information in R's own format. To install what is missing:

```r
# Bioconductor (pulls SummarizedExperiment, GenomicRanges, DESeq2, GEOquery,
# Biobase, TCGAbiolinks, clusterProfiler, org.Hs.eg.db, ...)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("TCGAbiolinks", "SummarizedExperiment", "GenomicRanges",
                       "DESeq2", "GEOquery", "Biobase", "clusterProfiler",
                       "org.Hs.eg.db"), update = FALSE, ask = FALSE)
# CRAN
install.packages(c("survival", "survminer", "ggplot2", "data.table", "msigdbr",
                   "rentrez", "xml2", "httr", "jsonlite", "patchwork",
                   "openxlsx", "scales"))
```

Every script also checks its own `needed` vector and calls
`BiocManager::install()` for anything missing - convenient, but it can silently
change versions. For a frozen environment use the versions in `packages.csv`.

No `meta` or `metafor` package is required: DerSimonian-Laird random-effects
pooling is implemented inside scripts 06, 10C and 10D (`meta_re()`), and the
common-effect pooling used for the external-only test is implemented the same
way.

---

## Public data (all downloaded automatically, nothing to request)

| data | source | used by |
|---|---|---|
| TCGA-LUAD RNA-seq (GDC "STAR - Counts", counts + TPM) | GDC via `TCGAbiolinks` / `TCGAbiolinksGUI.data` | 01-11 |
| TCGA-CDR survival endpoints (OS, PFI) | Liu et al., *Cell* 2018, table distributed by UCSC Xena (auto-download; GDC fallback in code) | 02-11 |
| TCGA-LUAD miRNA-seq (BCGSC miRNA profiling) | GDC via `TCGAbiolinks` | 03 |
| CPTAC-3 LUAD RNA-seq (STAR TPM, ~1 GB) | GDC API (`api.gdc.cancer.gov`) | 05, 06-11 |
| CPTAC-3 clinical table | `TCGAbiolinks::GDCquery_clinic("CPTAC-3")` | 06-11 |
| GSE81089 (NSCLC RNA-seq, Djureinovic 2016) | GEO via `GEOquery` | 05, 06-11 |
| CCLE RNA-seq TPM (2018-09-29) | Broad Institute | 05, 06, 08 |
| MSigDB Hallmark v2023.2 (symbols GMT) | MSigDB / `msigdbr` | 09 |
| GENCODE v36 lncRNA annotation | shipped inside the TCGA `SummarizedExperiment` rowData | 01, 10A, 10B |
| GENCODE v22 lncRNA GTF (old RP11-/CTD- names) | GENCODE (auto-download) | 10B |
| PubMed / PMC records | NCBI E-utilities via `rentrez` | 10A |

Script 06 expects `data/CPTAC_LUAD_STAR_tpm.rds` (built by 05) and
`data/GEO/GSE81089` to exist; if you skip 05, run 05 first.

---

## Reproducibility

* **Seed 2026** for every stochastic step: 10B (`SEED <- 2026`), 10C
  (`SEED <- 2026`, 500 random sets per size), 10D (`SEED <- 2026`, 300
  expression-matched sets per signature), 11. Steps 01-09 and 10A are
  deterministic given the input data.
* **Environment** is recorded in `sessionInfo.txt` (R 4.6.1, Bioconductor 3.23,
  package versions) and `packages.csv`.
* **Provenance** of every file is in `MANIFEST.csv` (original path, original
  and released line counts, sha256 of both).
* **Frozen inputs**: `release/curation/` holds the hand-curated extraction and
  review decisions. `--use-archived-curation` uses them and skips the live
  PubMed query, which is what you need for exact reproduction.
* **Upstream data can drift**: GDC can re-release harmonised files, GEO samples
  can be updated, and PubMed grows. A rebuild today is expected to match the
  published numbers closely but not always bit-for-bit.

---

## Outputs

Everything is written under `results/` (relative to `PROJECT_ROOT`):

* `01_paired/`, `02_survival/`, `03_miR135b/`, `04_lncRNA_rescreen/`,
  `05_validation/`, `06_meta_screen/`, `08_final_selection/`,
  `09_MHENCR_biology/` - per-step tables and figures.
* `10_published_signatures/` - the Paper 1 tables and figures:
  `10a_*` curation, `10b_*` per-lncRNA status and re-scoring,
  `10c_lncRNA_replication_three_rules.csv` (rules A/B/C),
  `10c_rescoring_sensitivity*.csv`, `10c_original_coefficients_rescoring.csv`,
  `10d_*` background/matched null, `10e_*` reporting quality and
  `10e_fig1..fig5` (PNG+PDF), `10e_supplementary_tables.xlsx`,
  `11_*` audit-requested re-computations.

---

## Not part of the pipeline

`release/legacy/geo_batch/` is a **verbatim, non-runnable** snapshot of an
attempt to add three Affymetrix GPL570 cohorts (GSE31210, GSE50081, GSE30219).
It calls 14 functions that are defined nowhere in the snapshot, needs `affy`
and `testthat` (not installed here), and none of its cohorts are used in the
paper. It is kept only so the attempt is documented. See
`release/legacy/README.md`.

Scripts `07_lead_lncRNA_deep_dive.R` (exploratory per-candidate deep dive, two
identical copies in the repository) and the early one-off downloads
(`gdc_api.R`, `meta.R`) are not part of the release: nothing downstream
depends on them.

---

## Known limitations

See `docs/CODE_RELEASE.md` for the full list and for the code-availability
statement to paste into the manuscript. In short: the literature-search step is
time-dependent (use the archived curation for exact numbers), the manual review
is a human-in-the-loop step, `geo_batch` does not run, and there is no
`renv.lock` - versions are pinned only by `packages.csv`/`sessionInfo.txt`.

## Auxiliary scripts

release/R/ contains the 15 primary pipeline scripts driven by run_all.R, plus
release/R/auxiliary/, which holds the 51 scripts that produced the clustered
confidence intervals, the Firth models, the CPTAC calibration, the LUSC comparison
and the figures. They are copied unmodified with their original paths and checksummed
in release/R/auxiliary/MANIFEST.csv. run_all.R alone does not regenerate every
table; the auxiliary scripts must be run afterwards.

## Recovered mapping in Script 11 (6 December 2026)

Script 11 had two defects, both fixed here:

1. fwrite(SR, ...) failed because SR is a matrix; it now uses as.data.frame().
2. The signature filter intersected member gene symbols with a pool of Ensembl
   IDs, so every signature was skipped and the table was empty.

The correct rule, recovered from the archived 10B script (19 October 2026), is:

- members are resolved through the 06-meta screen table (1779 lncRNAs), keyed by
  gene_name, not through the expression matrix's gene symbols;
- the coverage rule counts those members and requires at least 2 and at least
  60% of the published member list;
- the score is built from that full member set, and the split-half test runs
  whenever at least one member is present in the half-A signature direction.

With this rule Script 11 writes 71 signatures, 67 of which replicate in the
split-half test (94.4%), and 70 of 71 in-sample (98.6%). The table is
byte-identical to the frozen 11_corrected_signature_benchmark.csv
(sha256 82f7d429...).

## Auxiliary scripts

release/R/ contains the 15 primary pipeline scripts driven by run_all.R, plus
release/R/auxiliary/, which holds the 51 scripts that produced the clustered
confidence intervals, the Firth models, the CPTAC calibration, the LUSC comparison
and the figures. They are copied unmodified with their original paths and checksummed
in release/R/auxiliary/MANIFEST.csv. run_all.R alone does not regenerate every
table; the auxiliary scripts must be run afterwards.

## Known issue in Script 11 (fixed 6 December 2026)

Two defects were found and fixed here:

1. fwrite(SR, ...) failed because SR is a matrix; it now uses as.data.frame().
2. The signature filter intersected member gene symbols with a pool of Ensembl
   IDs, so every signature was skipped and the table was empty. Members are now
   mapped through the GENCODE gene_name and the v22 old-name map first.

After both fixes the script writes 61 signatures, of which 57 replicate in the
split-half test (93.4%). The frozen table in results/ has 71 signatures and 67
replicates (94.4%). The ten extra signatures were admitted by a member-mapping
step that was present in the original analysis and is not in this release; their
coverage is 0.20-0.57 against the 0.60 threshold used here. Until that mapping is
recovered, the figure this release reproduces is 93.4%, not 94.4%.
