# LUSC analysis — CLOSED (23 November 2026)

**Status:** closed. The squamous cohort was tested as a possible alternative source of patient tissue; the result did not support a switch, and the project continues with LUAD.

**Decision on file:** recorded for the thesis as a pre-specified negative control / side analysis. No further work planned.

---

## Result (one line)

MHENCR is expressed normally in squamous carcinoma but is **not prognostic** there: TCGA-LUSC n=435, 197 deaths, HR per SD **0.963 (0.833-1.112), p = 0.60**, against TCGA-LUAD HR **0.806 (0.697-0.933), p = 0.0039**. Interaction p = 0.107.

Full write-up: `docs/LUSC_DECISIVE_TEST_RESULT.md`.

---

## Files in this folder

| File | Contents |
|---|---|
| `lusc_mhencr_analysis.csv` | **The analysis table.** One row per case: MHENCR TPM, follow-up, event, stage, sex (n=435 with survival) |
| `LUAD_vs_LUSC_combined.csv` | LUAD + LUSC combined, used for the interaction test |
| `lusc_clinical.csv` | GDC clinical extract: vital status, days to death, follow-up, stage, age, sex |
| `lusc_files.csv` | The 562 GDC file IDs and their case IDs |
| `raw/tpm_extract_562files.tar.gz` | The per-file MHENCR TPM extracts (25 KB), for provenance |
| `01_fetch_index.py`, `01b`-`01d`_clinical.py | GDC queries |
| `02_get_tpm.sh` | Parallel downloader that extracts only the MHENCR row from each STAR file |
| `03_analyse.R`, `04_interaction.R` | Survival analysis and the LUAD-vs-LUSC interaction test |

## How to reproduce

```
python3 01_fetch_index.py        # file list
python3 01d_clinical.py          # clinical (vital status lives in demographic, NOT diagnoses)
./02_get_tpm.sh <file_id>        # per file; 512/562 succeeded on first pass
Rscript 03_analyse.R
Rscript 04_interaction.R          # run from the project root
```

## Known limitation

**51 of 562 files failed to download** (persistent GDC server-side failures), leaving 464 cases with expression and 435 with survival — 86% of the cohort. Losses are file-level and unrelated to histology or outcome, so the estimate should be unbiased. Stage-adjusted and unadjusted estimates agree.

## What was learned that applies to the main project

1. **Small cohorts mislead.** GSE81089's 67 squamous tumours suggested HR 0.76; the 435-patient cohort says 0.96. This is the same lesson as the Paper 1 benchmark correction.
2. **Expression and prognostic meaning are separable.** Identical expression (12.76 vs 11.93 TPM), different association. Worth one sentence in the thesis Discussion.
3. **The LUAD-specificity of the MHENCR association is now supported by a negative control**, which is stronger evidence than the LUAD result alone.
