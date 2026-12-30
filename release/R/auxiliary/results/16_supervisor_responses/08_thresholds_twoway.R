
suppressPackageStartupMessages({library(data.table)})
setwd("/Users/apple/Desktop/DSH/MHENCR"); out <- "results/16_supervisor_responses"
R <- fread("supplementary/S14_reporting_appraisal_scored.csv", colClasses="character")
cat("=== I1 (member list verified in the paper) ===\n"); print(table(R$I1, useNA="ifany"))
cat(sprintf("I1 = yes: %d / %d = %.1f%%\n", sum(R$I1=="yes",na.rm=TRUE), nrow(R), 100*mean(R$I1=="yes",na.rm=TRUE)))

P <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv")
u <- fread(file.path(out, "uses_with_source_and_status.csv"))
st <- P[, .(lncRNA, median_TPM, frac_detected)]
u <- merge(u, st, by="lncRNA", all.x=TRUE)
cat("\n=== TPM-threshold sensitivity (share of uses) ===\n")
th <- data.table(threshold = c(0.1,0.5,1,5))
th[, share := sapply(threshold, function(t) 100*mean(u$median_TPM < t, na.rm=TRUE))]
th[, n_below := sapply(threshold, function(t) sum(u$median_TPM < t, na.rm=TRUE))]
print(th)
fwrite(th, file.path(out, "tpm_threshold_sensitivity.csv"))

cat("\n=== which cohort/summary defines TPM ===\n")
cat("TCGA-LUAD STAR counts, GENCODE v36, tpm_unstranded; per-lncRNA summary = MEDIAN across primary tumours.\n")
cat("median of per-lncRNA medians across all published lncRNAs:", round(median(P$median_TPM, na.rm=TRUE), 2), "TPM\n")
cat("mean TPM across published lncRNAs:", round(mean(P$median_TPM, na.rm=TRUE), 2), "TPM\n")

## two-way cluster bootstrap: lncRNA and signature
set.seed(2026)
ids  <- unique(u$lncRNA); sigs <- unique(u$pmid); B <- 2000
res <- data.table(b=1:B, lnc=NA_real_, sig=NA_real_, two=NA_real_)
for (b in 1:B) {
  p1 <- sample(ids, length(ids), replace=TRUE)
  d1 <- u[lncRNA %in% p1]; res$lnc[b] <- 100*mean(d1$low, na.rm=TRUE)
  p2 <- sample(sigs, length(sigs), replace=TRUE)
  d2 <- u[pmid %in% p2];  res$sig[b] <- 100*mean(d2$low, na.rm=TRUE)
  d3 <- u[lncRNA %in% p1 & pmid %in% p2]
  res$two[b] <- if (nrow(d3)) 100*mean(d3$low, na.rm=TRUE) else NA_real_
}
q <- function(v) round(quantile(v, c(.025,.975), na.rm=TRUE), 1)
cat("\n=== clustering dimension comparison ===\n")
cat(sprintf("  lncRNA only   : %.1f%% (%.1f-%.1f)\n", 100*mean(u$low), q(res$lnc)[1], q(res$lnc)[2]))
cat(sprintf("  signature only: %.1f%% (%.1f-%.1f)\n", 100*mean(u$low), q(res$sig)[1], q(res$sig)[2]))
cat(sprintf("  two-way       : %.1f%% (%.1f-%.1f)\n", 100*mean(u$low), q(res$two)[1], q(res$two)[2]))

## BCa for the lncRNA bootstrap
lo <- res$lnc; th0 <- 100*mean(u$low)
z0 <- qnorm(mean(lo < th0))
jack <- sapply(ids, function(id) 100*mean(u[lncRNA != id]$low, na.rm=TRUE))
d <- jack; dbar <- mean(d)
num <- sum((dbar-d)^3); den <- 6*(sum((dbar-d)^2))^1.5
a <- if (den == 0) 0 else num/den
al <- c(.025,.975); zq <- qnorm(al)
adj <- pnorm(z0 + (z0+zq)/(1-a*(z0+zq)))
bca <- quantile(lo, adj, na.rm=TRUE)
cat(sprintf("  BCa (lncRNA)  : %.1f%% (%.1f-%.1f)  [z0=%.2f, a=%.4f]\n", th0, bca[1], bca[2], z0, a))
cat("  distinct lncRNAs in the corpus:", length(ids), "| distinct signatures:", length(sigs), "\n")
writeLines(capture.output(sessionInfo()), file.path(out,"sessionInfo_clustering.txt"))
