# Resolution of reconciliation findings R-5 and R-6 — 30 December 2026

This note records how the two findings that prevented full regeneration were
resolved. It supersedes the corresponding entries in RECONCILIATION_FINDINGS.md
(5 December 2026).

## R-5 — signature-level benchmark (resolved; regenerates byte-identically)

Cause. The canonical copy of Script 11 (results/10_published_signatures/11_corrections_rerun.R)
resolved member gene symbols against a pool of Ensembl IDs, so no member ever matched
and the signature loop was skipped; the empty matrix was then passed to fwrite().
The release copy (release/R/11_corrections_rerun.R) already carried a corrected mapping
as of 6 December 2026, but the two copies had drifted apart.

Fix applied (30 December 2026):
1. Canonical and release copies of Script 11 now use the same member resolution:
   published gene symbols are mapped to Ensembl IDs through the 06-meta screen
   table (1,779 lncRNAs), with at least 2 members and at least 60% coverage.
2. fwrite() writes as.data.frame(SR).
3. The final sections of Script 11 now write 11_ruleA_corrected.csv,
   11_external_only_meta.csv and 11_identifier_audit.csv in the archived schema
   (ported from 11c_audit_and_fixups.R), so the complete 11-series no longer
   depends on running that auxiliary script afterwards.

Verification. `Rscript release/R/11_corrections_rerun.R` (R 4.6.1, seed 2026)
completed and wrote all five 11-series tables. All five are byte-identical to the
archived files in results/10_published_signatures/:

| File | Result |
|---|---|
| 11_corrected_random_benchmark.csv | identical (11 sizes x 1,000 draws) |
| 11_corrected_signature_benchmark.csv | identical (71 signatures; 67/71 = 94.4% split-half; 70/71 = 98.6% in sample) |
| 11_ruleA_corrected.csv | identical (912 rows) |
| 11_external_only_meta.csv | identical (912 rows) |
| 11_identifier_audit.csv | identical (15 rows; 7 material) |

The signature benchmark hash is 82f7d4295e50f3df20c8be7d46133e2b3cc04643e83256fbcb7a07afbdd51219,
matching the archived file and the release README.

## R-6 — coefficient re-scoring for PMID 38519942 (resolved by current-curation outputs)

Cause. The archived 10c_original_coefficients_rescoring.csv predates the addition
of this paper's Ensembl-ID member list to the manual review. With the current
curation, 33 of 33 terms map (n_used = 33) and the signature is scored
(TCGA HR 1.57, p = 1.5e-9); the archived row had n_used = 0.

Effect. A single row of the "vs equal weights, S1" comparison changes:
n_pairs 141 -> 142; equal-weight replication 62.4% -> 62.7%; authors'-model
replication 44.7% -> 45.1%. The main-analysis row cited in the manuscript
(46 pairs; 71.7% vs 54.3%) is unchanged, and no manuscript text reports the
141-pair value.

Action. results/10_published_signatures/10c_original_coefficients_rescoring.csv,
results/10_published_signatures/10e_coefficients_vs_equal_weights.csv and
Supplementary Table S6 were updated to the current-curation values. No manuscript
text changed.

## Residual differences that are not defects

- The database-search step (10A) was not re-run offline; the archived curation
  sheet was used, so the rerun's 10c_extraction_accuracy.csv has 319 rows rather
  than 429. A full run starting at 10A restores the 429-row table.
- PDF figures differ because the PDF metadata embeds a creation timestamp.
- The xlsx supplementary bundle differs because zip entry timestamps are embedded.
- 10E figure files are written by plotting devices and are not bit-stable across
  runs even when their inputs are identical.

## What can now be claimed

All analysis tables that carry the reported numbers regenerate byte-identically
from the released code and the archived curation/data: the 10B measurement and
resubstitution tables, the 10D background/null tables, the 11-series tables
(including the 71-signature split-half benchmark), and the 10E reporting and
validation tables. The remaining non-identical files are the offline search-derived
extraction-accuracy table and rendering containers (PDF/xlsx/figure output).
