# Supplementary Table S33. Search strings, execution dates, limiters and eligibility criteria

## Databases and dates

| Database | Interface / field | First run | Records | Re-execution | Records |
|---|---|---|---|---|---|
| PubMed | [tiab] | 17 October 2026 | 319 | 14 November 2026 | 319 (same set, PMID by PMID) |
| Scopus | TITLE-ABS-KEY(...) | 19 October 2026 | 376 | 15 November 2026 | 376 (same set) |
| Web of Science Core Collection | TS=(...), all editions | 19 October 2026 | 381 | 15 November 2026 | 384 (two new records, both excluded) |

Limiters: none (no date, language or document-type limit). The counts reported in the manuscript (1,079 records; 650 duplicates removed; 429 unique records) are those of the 14-15 November 2026 re-execution. An update search on 29 December 2026 returned no new eligible signature.

## Provenance of the strings

- PubMed: the string below is the one in the archived search script (release/R/10A_published_signatures_collect.R), and the 17 October 2026 search returned 319 records.
- Scopus and Web of Science: the original query strings and exports were not archived. The strings below were reconstructed from the same three concept blocks as the PubMed string (field tags TITLE-ABS-KEY and TS) and re-executed on 15 November 2026; they returned 376 and 384 records, the yields recorded for the search. They are therefore reported as reconstructed and re-executed strings, not as verbatim copies of the original queries.

## Strings

PubMed:

    ("lung adenocarcinoma"[tiab] OR LUAD[tiab]) AND (lncRNA[tiab] OR lncRNAs[tiab] OR "long non-coding RNA"[tiab] OR "long noncoding RNA"[tiab] OR "long non-coding RNAs"[tiab] OR "long noncoding RNAs"[tiab]) AND (signature[tiab] OR "risk model"[tiab] OR "prognostic model"[tiab] OR "risk score"[tiab] OR "risk signature"[tiab])

Scopus (Advanced document search):

    TITLE-ABS-KEY("lung adenocarcinoma" OR "lung adenocarcinomas" OR LUAD) AND TITLE-ABS-KEY(lncRNA OR lncRNAs OR "long non-coding RNA" OR "long noncoding RNA" OR "long non-coding RNAs" OR "long noncoding RNAs") AND TITLE-ABS-KEY(signature OR signatures OR "risk model" OR "risk models" OR "prognostic model" OR "prognostic models" OR "risk score" OR "risk scores" OR "risk signature" OR "risk signatures")

Web of Science Core Collection (Advanced search, topic field):

    TS=("lung adenocarcinoma" OR "lung adenocarcinomas" OR LUAD) AND TS=(lncRNA OR lncRNAs OR "long non-coding RNA" OR "long noncoding RNA" OR "long non-coding RNAs" OR "long noncoding RNAs") AND TS=(signature OR signatures OR "risk model" OR "risk models" OR "prognostic model" OR "prognostic models" OR "risk score" OR "risk scores" OR "risk signature" OR "risk signatures")

## Eligibility criteria

Inclusion: original research; LUAD-specific; a prognostic score or model built from at least two named lncRNAs; member transcripts identifiable from the paper or its supplementary material.

Exclusion after full-text assessment (total 179; Fig. 1): no prognostic lncRNA signature (n = 51); not an lncRNA-only signature (n = 47); not LUAD-specific or other disease (n = 47); review, database, notice or duplicate (n = 24); signature list not available (n = 6); conference abstract only (n = 4). These sum to 179. Of the 243 included signatures, 242 were analysable: one signature mapped to fewer than two lncRNAs. That signature accounts for the difference between the 243 included and 242 analysed signatures and is not an exclusion reason.
