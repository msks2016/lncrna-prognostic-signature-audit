
suppressPackageStartupMessages(library(data.table))
set.seed(2026)
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
C <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv")
tpm <- setNames(as.numeric(C$median_TPM), C$lncRNA)

mem <- strsplit(S$members, "[;,]")
ntot <- sum(lengths(mem))
cat("uses:", ntot, "\n")

# per-lncRNA aggregates (fast)
all_m <- unlist(mem); all_m <- trimws(all_m); all_m <- all_m[nzchar(all_m)]
u <- data.table(lncRNA = all_m)
u[, tpm := tpm[lncRNA]]
agg <- u[, .(n = .N, below = sum(tpm < 1, na.rm = TRUE), miss = sum(is.na(tpm))), by = lncRNA]
cat("lncRNAs with uses:", nrow(agg), "| below:", sum(agg$below), "| missing:", sum(agg$miss), "\n")
obs <- sum(agg$below) / (sum(agg$n) - sum(agg$miss))
cat("observed (missing excluded):", sprintf("%.4f", obs), "\n")

B <- 2000
idx <- matrix(sample(nrow(agg), nrow(agg) * B, replace = TRUE), ncol = B)
num <- colSums(matrix(agg$below[idx], ncol = B))
den <- colSums(matrix(agg$n[idx] - agg$miss[idx], ncol = B))
res <- num / den
cat("95% CI:", sprintf("%.4f", quantile(res, .025)), "-", sprintf("%.4f", quantile(res, .975)), "\n")
cat("imputed variant (missing counted below):", sprintf("%.4f", sum(agg$below + agg$miss)/sum(agg$n)), "\n")
