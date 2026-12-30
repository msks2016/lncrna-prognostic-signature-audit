# release/curation - archived human-curated inputs (DATA, not code)

These CSVs are **data**, not source code. They are the hand-curated inputs that
the automated pipeline consumes, archived here so that the Paper 1 numbers can
be regenerated exactly, years later, without depending on a live PubMed query.

## Files

| File | Produced by | Role |
|---|---|---|
| `10a_curation_sheet.csv` | 10A, then edited by hand / by 10C's review import | one row per retrieved paper; `check_signature` holds the curated (or corrected) lncRNA list, or `exclude` |
| `10a_paper_lncRNA_long.csv` | 10A | one row per paper x lncRNA as first extracted |
| `10a_lncRNA_recurrence.csv` | 10A | how many papers use each lncRNA |
| `10c_manual_review.csv` | human | manual review, batch 1 |
| `10c_manual_review_part2.csv` | human | manual review, batch 2 |
| `10c_manual_review_part3.csv` | human | Scopus/Web of Science-only records (has a `found_in` column) |
| `scopus_wos_deduplication_log.csv` | human | every Scopus/WoS record and its duplicate status; used by 10E for the PRISMA counts |

Row counts (data rows): `10a_curation_sheet.csv` 429 (243 included, 186 excluded);
`10a_paper_lncRNA_long.csv` 1,533; `10a_lncRNA_recurrence.csv` 730;
`10c_manual_review.csv` 100; `10c_manual_review_part2.csv` 219;
`10c_manual_review_part3.csv` 110; `scopus_wos_deduplication_log.csv` 757.
Checksums are in `SHA256SUMS.txt` in this folder.

## How to use them

* **Normal run** (`Rscript release/run_all.R`): 10A re-queries PubMed/PMC and
  writes a fresh `10a_*.csv` into `results/10_published_signatures/`. The
  manual-review CSVs are imported by 10C. Because PubMed grows, a re-run today
  will not return the same record set as the 2026-10-17 search recorded here.
* **Exact reproduction** (`Rscript release/run_all.R --use-archived-curation`):
  these files are copied into `results/10_published_signatures/` and step 10A
  is skipped. This is the mode that reproduces the published numbers.

## Provenance

Copied with `cp -p` from the analysis repository at
`results/10_published_signatures/` on 2026-11-14. The originals are unmodified;
`SHA256SUMS.txt` was computed after copying. These files are the versions that
were present when the Paper 1 tables and figures were last generated
(10a_curation_sheet.csv 2026-10-19 15:39; 10c_manual_review.csv 2026-10-19 15:14;
10c_manual_review_part2.csv 2026-10-19 01:02; 10c_manual_review_part3.csv
2026-10-19 15:14; scopus_wos_deduplication_log.csv 2026-10-19 15:14; the two
10a lists 2026-10-17 19:12).