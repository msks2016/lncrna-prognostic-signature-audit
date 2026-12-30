
suppressPackageStartupMessages({library(data.table)})
setwd("/Users/apple/Desktop/DSH/MHENCR"); out <- "results/16_supervisor_responses"
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
S[, testable := testable %in% TRUE][, repl := replicates_externally %in% TRUE][, ext := external %in% TRUE]
d <- S[testable == TRUE]
ft <- function(t) { f <- fisher.test(t); sprintf("OR %.2f (%.2f-%.2f), p = %.4f", as.numeric(f$estimate), f$conf.int[1], f$conf.int[2], f$p.value) }
t1 <- table(exposed = d$ext, replicates = d$repl)
cat("=== A. text-mined external flag (10b 'external'), n =", sum(t1), "===\n"); print(t1); cat(ft(t1), "\n")
cat(sprintf("  rates: %.1f%% vs %.1f%%\n", 100*t1[2,2]/sum(t1[2,]), 100*t1[1,2]/sum(t1[1,])))
t2 <- matrix(c(18,1,23,17), 2, byrow=TRUE, dimnames=list(c("ext","no"),c("repl","no")))
cat("\n=== B. strict external_public_LUAD (Main, as reported in 10e), n = 59 ===\n"); print(t2); cat(ft(t2), "\n")
cat(sprintf("  rates: %.1f%% vs %.1f%%\n", 100*18/19, 100*23/40))
t3 <- matrix(c(46,12,95,59), 2, byrow=TRUE, dimnames=list(c("ext","no"),c("repl","no")))
cat("\n=== C. strict external_public_LUAD, S1 (n = 212) ===\n"); print(t3)
cat(ft(t3), "\n"); cat(sprintf("  rates: %.1f%% vs %.1f%%\n", 100*46/58, 100*95/154))

## threshold table with cluster CIs
u <- fread(file.path(out, "uses_with_source_and_status.csv"))
P <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv")
u <- merge(u, P[, .(lncRNA, median_TPM)], by="lncRNA", all.x=TRUE)
ids <- unique(u$lncRNA); set.seed(2026); B <- 2000
th <- data.table()
for (t in c(0.1,0.5,1,5)) {
  obs <- 100*mean(u$median_TPM < t, na.rm=TRUE)
  bs <- numeric(B)
  for (b in 1:B) { p1 <- sample(ids, length(ids), replace=TRUE); bs[b] <- 100*mean(u[lncRNA %in% p1]$median_TPM < t, na.rm=TRUE) }
  ci <- quantile(bs, c(.025,.975), na.rm=TRUE)
  naive <- obs + c(-1,1)*1.96*100*sqrt((obs/100)*(1-obs/100)/sum(!is.na(u$median_TPM)))
  th <- rbind(th, data.table(threshold_tpm=t, n_uses_below=sum(u$median_TPM < t, na.rm=TRUE),
                             share_pct=round(obs,1), ci_clustered=sprintf("%.1f-%.1f", ci[1], ci[2]),
                             ci_naive=sprintf("%.1f-%.1f", naive[1], naive[2])))
}
cat("\n=== TPM threshold sensitivity with clustered CIs ===\n"); print(th)
fwrite(th, file.path(out, "TableS18_tpm_thresholds.csv"))
