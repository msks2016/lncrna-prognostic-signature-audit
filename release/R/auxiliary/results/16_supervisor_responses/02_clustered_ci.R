
suppressPackageStartupMessages({library(data.table)})
setwd("/Users/apple/Desktop/DSH/MHENCR")
out <- "results/16_supervisor_responses"; dir.create(out, showWarnings=FALSE, recursive=TRUE)

wilson <- function(x, n, z = 1.96) {
  p <- x/n; d <- 1 + z^2/n
  c(lo = (p + z^2/(2*n) - z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/d,
    hi = (p + z^2/(2*n) + z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/d)
}
u <- fread(file.path(out, "uses_with_source_and_status.csv"))
u[, clean := status == "6 replicates, clean"]
ids <- unique(u$lncRNA)
set.seed(2026); B <- 2000
boot <- data.table(b = seq_len(B), low = NA_real_, clean = NA_real_)
for (b in seq_len(B)) {
  pick <- sample(ids, length(ids), replace = TRUE)
  idx <- unlist(lapply(pick, function(id) which(u$lncRNA == id)), use.names = FALSE)
  d <- u[idx]
  boot$low[b] <- 100*mean(d$low, na.rm=TRUE)
  boot$clean[b] <- 100*mean(d$clean, na.rm=TRUE)
}
cluster_ci <- function(v) quantile(v, c(.025,.975), na.rm=TRUE)
naive_se <- function(p, n) sqrt(p*(1-p)/n)
ci <- data.table(
  metric = c("uses below 1 TPM", "uses replicating cleanly (status 6)"),
  point = c(100*mean(u$low), 100*mean(u$clean)),
  n = c(nrow(u), nrow(u)),
  naive_lo = 100*(c(mean(u$low), mean(u$clean)) - 1.96*naive_se(c(mean(u$low), mean(u$clean)), nrow(u))),
  naive_hi = 100*(c(mean(u$low), mean(u$clean)) + 1.96*naive_se(c(mean(u$low), mean(u$clean)), nrow(u))),
  cluster_lo = c(cluster_ci(boot$low)[1], cluster_ci(boot$clean)[1]),
  cluster_hi = c(cluster_ci(boot$low)[2], cluster_ci(boot$clean)[2]))
ci[, deff := (cluster_hi - cluster_lo)/(naive_hi - naive_lo)]
cat("=== cluster-robust CIs (resampling lncRNAs, B=2000) ===\n")
num <- c("point","naive_lo","naive_hi","cluster_lo","cluster_hi","deff")
ci[, (num) := lapply(.SD, function(x) round(as.numeric(x), 2)), .SDcols = num]
print(ci)
fwrite(ci, file.path(out, "clustered_CIs.csv"))

## signature-level Wilson CIs
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
S[, testable := testable %in% TRUE][, beats := beats_random %in% TRUE]
n_sig <- nrow(S); nt <- sum(S$testable); nb <- sum(S$beats & S$testable)
sigci <- data.table(
  metric = c("signatures testable in 3 cohorts", "testable signatures beating 95% of random sets"),
  x = c(nt, nb), n = c(n_sig, nt), point = c(100*nt/n_sig, 100*nb/nt),
  lo = c(100*wilson(nt,n_sig)[1], 100*wilson(nb,nt)[1]),
  hi = c(100*wilson(nt,n_sig)[2], 100*wilson(nb,nt)[2]))
cat("\n=== signature-level proportions (Wilson) ===\n")
sn <- c("point","lo","hi")
sigci[, (sn) := lapply(.SD, function(x) round(as.numeric(x), 2)), .SDcols = sn]
print(sigci)
fwrite(sigci, file.path(out, "signature_level_CIs.csv"))
