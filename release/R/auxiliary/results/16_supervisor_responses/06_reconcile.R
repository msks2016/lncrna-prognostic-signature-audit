
suppressPackageStartupMessages({library(data.table)})
setwd("/Users/apple/Desktop/DSH/MHENCR/results/10_published_signatures")
A <- fread("10a_curation_sheet.csv", colClasses="character")
S <- fread("10b_signature_rescoring.csv", colClasses="character")
R <- fread("../../supplementary/S14_reporting_appraisal_scored.csv", colClasses="character")
cat("curation sheet rows:", nrow(A), "| rescoring rows:", nrow(S), "| appraisal rows:", nrow(R), "\n\n")

cat("=== provenance among the 242 analysable signatures ===\n")
m <- merge(unique(S[, .(pmid)]), A[, .(pmid, signature_source)], by="pmid", all.x=TRUE)
print(table(m$signature_source, useNA="ifany"))
n <- nrow(m)
cat(sprintf("\n  full text           : %d / %d = %.1f%%\n", sum(m$signature_source=="full text (results, tables, figures)", na.rm=TRUE), n, 100*mean(m$signature_source=="full text (results, tables, figures)", na.rm=TRUE)))
cat(sprintf("  full text, of the 243 included (not 242): %.1f%%\n", 100*119/243))

cat("\n=== reporting appraisal item I1 ===\n")
i1 <- names(R)[grepl("^I1|member", names(R), ignore.case=TRUE)][1]
cat("I1 column:", i1, "\n"); print(table(R[[i1]], useNA="ifany"))

cat("\n=== candidate denominators for the 48% figure ===\n")
for (lab in c("abstract only, no names","not found in full text")) {
  cat(sprintf("  %-28s among 242: %d (%.1f%%)   among 313: %d (%.1f%%)\n", lab,
      sum(m$signature_source==lab, na.rm=TRUE), 100*mean(m$signature_source==lab, na.rm=TRUE),
      sum(A$signature_source==lab, na.rm=TRUE), 100*mean(A$signature_source==lab, na.rm=TRUE)))
}
cat(sprintf("  any non-full-text among 242: %d (%.1f%%)\n", sum(m$signature_source!="full text (results, tables, figures)", na.rm=TRUE), 100*mean(m$signature_source!="full text (results, tables, figures)", na.rm=TRUE)))
