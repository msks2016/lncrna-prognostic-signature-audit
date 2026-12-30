# Reconciliation findings — 5 December 2026

Environment: a copy of the repository at `reconciliation/run`, with `data/`
symlinked to the frozen source data, and `release/`, `results/` and
`supplementary/` copied from the frozen state. All comparisons are byte-level
SHA-256 against the frozen `results/` directory.

## How it was run

    Rscript release/run_all.R --from=10A --until=10B --use-archived-curation
    Rscript release/run_all.R --from=10B --until=11 --keep-going
    Rscript release/R/10D... ; 10E... ; 11...

## Stage-by-stage result

| Stage | Status | Evidence |
|---|---|---|
| 10A corpus | not re-run | `--use-archived-curation` uses the frozen curation sheet by design |
| 10B measurement | **reproduced exactly** | `10b_signature_rescoring.csv`, `10b_published_lncRNA_status.csv`, `10b_random_benchmark_by_size.csv` byte-identical |
| 10C robustness | **partly differs** | `10c_lncRNA_replication_three_rules.csv` identical; `10c_extraction_accuracy.csv` and `10c_original_coefficients_rescoring.csv` differ |
| 10D background and null | running | expression-matched null step is ~2 h, not the 15-30 min the README states |
| 10E statistics | not reached | follows 10D |
| 11 corrections | not reached | follows 10E |

## Finding R-1 — the driver halts at 10C by design

`run_all.R --from=10A --until=11` does not complete unattended. Script 10C
imports the archived review into the curation sheet and then stops, instructing
the user to re-run 10B and 10C. The brief presented to the reviewer said
"one driver"; that is true only with manual intervention at this point.

**Severity: Level B (documentation).** No number changes; the instruction is
printed in the log. Consequence: a reviewer following the README will believe
the pipeline failed.

## Finding R-2 - the extraction-accuracy difference is a run-configuration artefact

10c_extraction_accuracy.csv has 429 rows in the frozen output and 319 in the
rerun. The 110 missing rows are exactly the records whose priority is
"5 database search (Scopus/WoS)" - the papers found only in Scopus and the Web
of Science, which Script 10A adds to the worklist. Because this rerun used
--use-archived-curation, 10A did not run, so those 110 records never received
a priority and 10C omitted them.

The consequence for the figure: 243 included signatures in the frozen table
versus 235 in the rerun, and 129 exact extractions in both. That is 53.1%
(129/243) against 54.9% (129/235). Eight included signatures came from the
Scopus/WoS-only records.

Severity: none for the frozen table. The frozen output is what a full run from
10A produces. The rerun differs only because it skipped the corpus step. This
should be verified with one full run including 10A before publication; if the
110 records are in data/, that run settles it.

## Finding R-3 — the expression-matched null is far slower than documented

The 10D step fits Cox models for 8,268 measurable lncRNAs in three cohorts and
then 228 signatures x 300 matched sets. Observed rate: 20 of 228 signatures in
about 10 minutes, so roughly two hours for this step alone, against a stated
15-30 minutes. **Severity: Level C**, but it means a reviewer cannot reproduce
the full pipeline in an afternoon.

## Finding R-4 — three PDFs differ, as expected

`10b_1_lncRNA_status.pdf`, `10b_2_published_vs_random.pdf` and
`10b_3_theme_hopping.pdf` differ byte-wise because PDF metadata embeds the
creation time. Their data sources are identical. **Not a defect.**

## What this means for the numbers

The tables that carry the manuscript's figures are produced by 10B, and 10B
reproduces byte-identically. The audit's headline numbers (58.8%, 25.2%, 27.9%,
the replication odds ratios) are therefore reproducible from the archived code
and data — with the caveats above about 10C's denominators and the pipeline's
manual stopping point.

The 11-series outputs (corrected benchmark) are still running; they will be
compared and appended here when complete.

## Finding R-5 — Script 11 cannot write its signature-level table

With the released code, Script 11 stops at line 198:

    Error in fwrite(SR, file.path(out_dir, "11_corrected_signature_benchmark.csv")) :
      is.list(x) is not TRUE

`SR` is a matrix, and `fwrite` requires a data frame. Patching the three writes
with `as.data.frame()` lets the script finish, but the patched run then prints
"rule A stated: 0 / 0" and writes a one-line table: the signature-level
benchmark is empty.

**Severity: Level A for reproducibility.** A reader who runs the archive as
released gets an error; one who patches it gets an empty table. The published
71-row table (`11_corrected_signature_benchmark.csv`, 67/71 = 94.4%) cannot be
regenerated from the archive as it stands.

## Finding R-6 — the cause of the empty table is upstream

Script 11 reads `10c_original_coefficients_rescoring.csv`. That table differs in
exactly one row between the frozen and rerun runs: PMID 38519942. In the frozen
table it has `n_used = 0` and NA hazard ratios; in the rerun it has `n_used = 33`
and computed hazard ratios (TCGA 1.57, p = 1.5e-9). One paper's coefficients are
being parsed in one run and not the other.

This is the thread to pull to fix R-5: compare how Script 10C treats that PMID,
then decide which behaviour is correct and re-run 11 from a clean 10B/10C state.

## Finding R-7 — 10D reproduces, 10E mostly does not

| Output | Status |
|---|---|
| 10d_published_vs_background.csv | identical |
| 10d_robustness_table.csv | identical |
| 10d_replicating_never_published.csv | identical |
| 10e_reporting_quality_summary.csv | identical |
| 10e_coefficients_vs_equal_weights.csv | differs |
| 10e figures (PRISMA, composition, selection, benchmark) | differ |
| 10e_supplementary_tables.xlsx | differs |

The figure differences are consistent with the empty signature table propagating
into 10E.

## Finding R-8 — the study's core tables reproduce exactly

The tables that carry the manuscript and every figure panel:

- `10b_signature_rescoring.csv` — identical
- `10b_published_lncRNA_status.csv` — identical
- `10b_random_benchmark_by_size.csv` — identical
- `11_corrected_random_benchmark.csv` — identical
- `11_identifier_audit.csv` — identical
- all `10d_*` tables — identical

So 58.8%, 25.2%, 27.9%, the 14% random-set rate and the identifier audit are
reproducible byte-for-byte. The 94.4% published-signature benchmark is the one
number whose table does not regenerate.

## Summary

| Stage | Reproduced | Note |
|---|---|---|
| 10A | not run | archived curation used by design |
| 10B | yes, exact | core tables |
| 10C | partly | one coefficients row differs; extraction accuracy differs by run configuration |
| 10D | yes, exact | all four tables |
| 10E | partly | figures and two tables differ, consistent with R-5 |
| 11 | no | fwrite error; patched run yields an empty table |

## Addendum — confirmation from the long run (05:00, 6 December)

The pipeline started at 19:18 finished at 03:39 with the message
"Input has no columns; doing nothing" when writing the signature benchmark.
So the table is empty, not merely unwritable: SR has zero columns.

The random-set benchmark and the identifier audit written by the same script
match the frozen tables exactly. The computation is sound; the failure is
confined to the signature-level branch, which builds its rows from the
rescoring table and skips any signature with fewer than two matched members or
coverage below 60%.

Two environmental facts matter. The machine was under load average 4-9
throughout, and one 11-script run took 70 minutes to reach two of its eleven
sizes. A clean-machine run on an idle system is still needed to settle whether
the empty table is a defect or an artefact of contention.

Also for the README: with --keep-going, the driver can occupy a machine for
many hours rather than failing fast.

## Finding R-9 — resolved: the signature branch never matched its own names

Script 11 filters each signature with:

    mem <- intersect(trimws(sigl[[i]]), pool)

but pool is a vector of Ensembl IDs and the member lists in
10b_signature_rescoring.csv are gene symbols. The intersection is empty for all
242 signatures, so every one is skipped and SR has zero rows. A diagnostic run
with a skip counter confirmed it: 242 skips, all with mem=0.

Fix applied: map the symbols through the GENCODE gene_name and through the v22
old-name map before intersecting.

## Finding R-10 — with the branch fixed, the table is 61 rows, not 71

After the mapping fix the script produces 61 signatures and 57 replicate
(93.4%). The frozen table has 71 and 67 replicate (94.4%). All 61 regenerated
signatures are present in the frozen table; 10 exist only in the frozen one.

Those 10 were excluded by the coverage rule, at 0.20 to 0.57, against a
threshold of 0.60. Their k values in the frozen table are larger than any
mapping I can build from the release: PMID 36627319 has k=23 frozen and 15
resolved here, PMID 35768485 has 29 against 19. The frozen run therefore
resolved more member names than the released code can.

Conclusion: the 71-row table was produced with a member-mapping step that is
not in the released script. The reproducible figure from the release is 93.4%
(57/61), not 94.4% (67/71).

Recommendation: either recover the original mapping and add it to the release,
or report 93.4% with the coding rule stated. Do not report 94.4% from the
current archive.

## RESOLVED — recovery from the October archive (6 December 2026, 13:15)

The archive MHENCR.zip (16-30 October 2026) contained the older 10B script,
which uses the same mapping as the current one. It does not contain Script 11
(that was written in November), but it gave the missing rule:

- the coverage rule counts members present in the **06-meta screen table**
  (1,779 lncRNAs), keyed by gene_name — not the three-cohort pool (1,361);
- the score is built from that **full** member set, not the pool intersection;
- the split-half test runs when at least **one** member is present.

Verification against the frozen k values, all exact: 36627319 23, 35768485 29,
34394068 7, 35368654 3, 36060239 9, 37842058 6.

With this rule, the released Script 11 writes 71 signatures, 67 replicating in
the split-half test (94.4%) and 70 of 71 in-sample (98.6%). The output is
**byte-identical** to the frozen table:

    82f7d4295e50f3df20c8be7d46133e2b3cc04643e83256fbcb7a07afbdd51219

So the published 94.4% is reproducible and the manuscript does not need to
change. Findings R-5, R-6, R-9 and R-10 are closed.

### 10E after the fix

10E runs cleanly. 10e_reporting_quality_summary.csv matches exactly. The
coefficients-vs-equal-weights table differs by one signature (141 vs 142 in the
S1 set) — that is PMID 38519942, the paper now correctly parsed. The PRISMA and
figure PNGs differ, most likely embedded timestamps; they should be inspected
visually rather than trusted to a hash.

## 10E figures — visual check (6 December 2026, 13:40)

The PNGs were compared pixel by pixel, then inspected.

| Figure | Differing pixels | Explanation |
|---|---|---|
| fig2 composition | 0 | hash differs only by embedded metadata |
| fig3 selection | 0 | same |
| fig4 signatures vs random | 0 | same |
| fig5 coefficients | 0.067% | S1 label 141 -> 142 pairs and 62% -> 63%: PMID 38519942 now parsed |
| fig1 PRISMA | 20.0% | the 10A step was not run, so Scopus/WoS rows and the duplicate box are absent; the last box reads 151 authors' coefficients instead of 150 |

So two figures are identical in content, one differs by a single paper, and the
PRISMA differs because the rerun skipped the corpus step. A full run from 10A
would restore the Scopus/WoS wording.

The PMID 38519942 note was added to the proposal's methods (Section 5.2), which
now states the 1.57 TCGA hazard ratio and that its only effect is the 141-to-142
change in the coefficients comparison.


---

## Resolution (30 December 2026)

Findings R-5 (signature-level benchmark did not regenerate) and R-6 (one-paper
coefficient difference) have been resolved. Script 11 now writes the complete
11-series in the archived schema and all five 11-series tables regenerate
byte-identically; the coefficient outputs were updated to the current-curation
values (one supplementary row changes; no manuscript number changes). See
RESOLUTION_2026-12-30.md for the details, verification and residual differences.
