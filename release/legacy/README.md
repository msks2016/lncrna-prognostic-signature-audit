# release/legacy - NOT RUNNABLE, NOT PART OF THE PUBLISHED PIPELINE

**Status: archived for transparency only. Do not try to run it.**
Nothing in `release/R/` or `release/run_all.R` imports or executes anything in
this folder. The Paper 1 results in the manuscript are produced only by
`release/R/` (steps 01-11).

## What this is

`legacy/geo_batch/` is a verbatim snapshot of the working folder `geo_batch/`
from the analysis repository (byte-identical; see `geo_batch_SHA256.txt`).
It was an attempt to build additional Affymetrix GPL570 cohorts
(GSE31210, GSE50081, GSE30219) from raw CEL files, and to add a sensitivity
analysis on top of them.

## Why it cannot run

Three scripts under `scripts/` call **18 functions that are defined nowhere** in
the snapshot (14 distinct names, 0 definitions; `geo_batch/R/load_data.R` is the
only module file and it defines 14 *different* helper functions):

| Missing function | Called at |
|---|---|
| `load_config` | 19_cohort_qc.R:4, 34_sensitivity.R:5 |
| `read_star_gene_table` | 19_cohort_qc.R:13 |
| `collapse_probes` | 12_cohort_gpl570.R:58 |
| `finalise_cohort` | 12_cohort_gpl570.R:62 |
| `check_cohort` | 12_cohort_gpl570.R:63, 19_cohort_qc.R:22 |
| `reverse_km_median` | 12_cohort_gpl570.R:68, 19_cohort_qc.R:29 |
| `record_number` | 19_cohort_qc.R:42, 19_cohort_qc.R:43 |
| `load_cohorts` | 34_sensitivity.R:9 |
| `build_pairs` | 34_sensitivity.R:16, 34_sensitivity.R:51 |
| `transport_bootstrap` | 34_sensitivity.R:17 |
| `expression_matched_null` | 34_sensitivity.R:57 |
| `classify_h1` | 34_sensitivity.R:63 |
| `collapse_stage` | (called by the cohort builders) |
| `strip_version` | (called by the cohort builders) |

The scripts do `for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)`,
so they load every module in `R/` - and the missing definitions are never loaded.

Two independent reasons the environment cannot run it either:

* `affy` (needed to read CEL files) is **not installed** in the environment that
  produced the paper's results.
* `testthat` (needed for `tests/testthat/`) is **not installed**.

All six R files *do* parse cleanly (`parse(file=...)` returns no error). The
failure is at run time, not syntax - which is exactly why the existing
`testthat` suite can pass while the pipeline cannot run: the tests only cover
`stage_from_tnm()`, `make_clin_geo()` and the TPM rescaling helpers in
`R/load_data.R`, none of which call the 14 missing functions.

## Relationship to the published analysis

The three cohorts this code was meant to add are **not used anywhere** in the
paper, the manuscript, or `release/R/`. The three independent cohorts used in
Paper 1 are TCGA-LUAD, CPTAC-LUAD and GSE81089, and those are handled in
`release/R/06_three_cohort_lncRNA_meta_screen.R`.

## Recommendation

Do **not** cite or advertise this folder in the Code availability statement.
If the GPL570 sensitivity analysis is ever needed, it has to be written from
scratch (the 14 functions above are not recoverable from this snapshot) and it
should be a separate repository with its own tests. Keeping the snapshot here
is the honest option: it documents what was attempted without claiming it works.

## Reproducing this folder

It is a copy: `rsync -a --exclude '.DS_Store' geo_batch/ release/legacy/geo_batch/`
from the repository root. The original `geo_batch/` folder is untouched.
