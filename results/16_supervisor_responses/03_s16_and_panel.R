
suppressPackageStartupMessages({library(data.table)})
setwd("/Users/apple/Desktop/DSH/MHENCR")
out <- "results/16_supervisor_responses"

A <- fread("results/10_published_signatures/10a_curation_sheet.csv", colClasses="character")
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
B <- fread("results/10_published_signatures/10b_published_lncRNA_status.csv")
S[, testable := testable %in% TRUE][, beats := beats_random %in% TRUE]
S <- merge(S, A[, .(pmid, signature_source)], by="pmid", all.x=TRUE)
S[, ft := signature_source == "full text (results, tables, figures)"]

uses <- rbindlist(lapply(seq_len(nrow(S)), function(i){
  m <- trimws(strsplit(S$members[i], ";\\s*")[[1]]); m <- m[m != ""]
  data.table(pmid=S$pmid[i], lncRNA=m, ft=S$ft[i])
}))
st <- B[, .(lncRNA, status, low = status == "1 not expressed in LUAD (median TPM < 1)", clean = status == "6 replicates, clean")]
u <- merge(uses, st, by="lncRNA", all.x=TRUE)
u[, low := low %in% TRUE][, clean := clean %in% TRUE]

row <- function(lab, sig_subset, use_subset) {
  data.table(subset = lab,
    signatures = uniqueN(S$pmid[sig_subset]),
    uses = nrow(use_subset),
    pct_below_1tpm = round(100*mean(use_subset$low), 1),
    pct_clean = round(100*mean(use_subset$clean), 1),
    testable = sum(S$testable[sig_subset]),
    pct_testable = round(100*mean(S$testable[sig_subset]), 1),
    beats_random = sum(S$beats[sig_subset] & S$testable[sig_subset], na.rm=TRUE),
    pct_beats = round(100*mean(S$beats[sig_subset][S$testable[sig_subset]], na.rm=TRUE), 1))
}
s16 <- rbind(
  row("All signatures", rep(TRUE, nrow(S)), u),
  row("Full-text-verified member lists only", S$ft %in% TRUE, u[ft %in% TRUE]),
  row("Abstract-derived member lists only", S$ft %in% FALSE, u[ft %in% FALSE]))
cat("=== Table S16: sensitivity to member-list provenance ===\n"); print(s16)
fwrite(s16, file.path(out, "TableS16_memberlist_sensitivity.csv"))

## ---------- TPM-band panel ----------
P <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv")
P <- P[!is.na(id) & id != ""]
art <- fread("results/10_published_signatures/11_identifier_audit.csv")
bad <- toupper(art$lncRNA)
P <- P[!(toupper(lncRNA) %in% bad)]
P[, band := fifelse(median_TPM < 0.5, "B1 <0.5",
            fifelse(median_TPM < 1, "B2 0.5-1",
            fifelse(median_TPM < 5, "B3 1-5", "B4 >=5")))]
P[, clean := status_10B == "6 replicates, clean"]
cat("has status_10B:", "status_10B" %in% names(P), "
")
setorder(P, band, -n_signatures, -clean)
panel <- P[, head(.SD, 3), by = band][order(band, -n_signatures)]
cat("\n=== TPM-band panel (3 per band, ranked by recurrence) ===\n")
print(panel[, .(band, lncRNA, n_signatures, median_TPM = round(median_TPM,2), frac_detected = round(frac_detected,2), status_10B)])
fwrite(panel, file.path(out, "panel_TPM_band_selection.csv"))
cat("\nband sizes in the published set:\n"); print(P[, .N, by = band][order(band)])
