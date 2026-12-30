# Reconciliation folder

Created 5 December 2026 to test whether the frozen analysis reproduces from the
released code and the archived data.

| File | What it is |
|---|---|
| RUN/ | Working copy: release/, results/, supplementary/, data/ (symlinked) |
| output_comparison.csv | 339 files compared by SHA-256 against the frozen results |
| RECONCILIATION_FINDINGS.md | What reproduced, what did not, and why |
| RUN/pipeline_tail.log | Live log of the 10D-11 steps |

## Status at the time of writing

- 10B: reproduced byte-identically.
- 10C: replication rules identical; extraction-accuracy and coefficient tables differ.
- 10D: running (expression-matched null, roughly two hours).
- 10E and 11: queued after 10D.

## How to finish the comparison

When the tail pipeline completes:

    python3 tools/reconcile_compare.py
    # then append the 10d/10e/11 rows to RECONCILIATION_FINDINGS.md

The comparison script compares every file under results/ by SHA-256 and writes
output_comparison.csv with status identical / DIFFERS / missing / new.
