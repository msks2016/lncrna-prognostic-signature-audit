
suppressPackageStartupMessages({library(data.table)})
setwd("/Users/apple/Desktop/DSH/MHENCR")
S  <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
A  <- fread("results/10_published_signatures/10a_curation_sheet.csv", colClasses="character")
S2 <- fread("supplementary/S2_signature_rescoring.csv", colClasses="character")
cat("10b rows:", nrow(S), "| S2 rows:", nrow(S2), "| unique pmids in 10b:", uniqueN(S$pmid), "\n")
cat("10a rows:", nrow(A), "| unique pmids in 10a:", uniqueN(A$pmid), "\n")
cat("pmids in 10b not in 10a:", sum(!S$pmid %in% A$pmid), "\n")
cat("pmids in 10a not in 10b:", sum(!A$pmid %in% S$pmid), "\n\n")
# signature-level join (242 rows)
j <- merge(S[, .(pmid)], A[, .(pmid, signature_source)], by="pmid", all.x=TRUE)
cat("joined rows:", nrow(j), "\n"); print(table(j$signature_source, useNA="ifany"))
ft <- j$signature_source == "full text (results, tables, figures)"
cat(sprintf("\nSIGNATURE-LEVEL (n=%d): full text %d (%.1f%%) | abstract %d (%.1f%%) | abstract-only %d | not found %d | no extraction %d\n",
  nrow(j), sum(ft,na.rm=TRUE), 100*mean(ft,na.rm=TRUE),
  sum(j$signature_source=="abstract",na.rm=TRUE), 100*mean(j$signature_source=="abstract",na.rm=TRUE),
  sum(j$signature_source=="abstract only, no names",na.rm=TRUE),
  sum(j$signature_source=="not found in full text",na.rm=TRUE),
  sum(j$signature_source=="Scopus/WoS record: no automatic extraction",na.rm=TRUE)))
cat(sprintf("abstract-family (abstract + abstract-only) = %d (%.1f%%)\n",
  sum(j$signature_source %in% c("abstract","abstract only, no names"), na.rm=TRUE),
  100*mean(j$signature_source %in% c("abstract","abstract only, no names"), na.rm=TRUE)))
# reporting appraisal I1
R <- fread("supplementary/S14_reporting_appraisal_scored.csv", colClasses="character")
cat("\nS14 columns:\n"); print(names(R))
