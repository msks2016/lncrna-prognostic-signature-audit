
suppressPackageStartupMessages({library(data.table)})
setwd("/Users/apple/Desktop/DSH/MHENCR"); out <- "results/16_supervisor_responses"
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
S[, testable := testable %in% TRUE][, repl := replicates_externally %in% TRUE][, ext := external %in% TRUE]
d <- S[testable == TRUE]
cat("testable signatures:", nrow(d), "| external-validation exposed:", sum(d$ext), "\n")
tab <- table(exposed = d$ext, replicates = d$repl); print(tab)
or0 <- fisher.test(tab)$estimate; p0 <- fisher.test(tab)$p.value
cat(sprintf("\nMain external-validation 2x2: OR %.2f, Fisher p = %.4f\n", or0, p0))

## leave-one-signature-out jackknife
jk <- rbindlist(lapply(seq_len(nrow(d)), function(i){
  t2 <- table(exposed = d$ext[-i], replicates = d$repl[-i])
  if (nrow(t2) < 2 || ncol(t2) < 2) return(data.table(OR=NA_real_, p=NA_real_))
  ft <- tryCatch(fisher.test(t2), error=function(e) NULL)
  if (is.null(ft)) data.table(OR=NA_real_, p=NA_real_) else data.table(OR=as.numeric(ft$estimate), p=ft$p.value)
}))
cat(sprintf("jackknife over signatures: OR range %.2f-%.2f (median %.2f); max p = %.4f; share p<0.05: %.0f%%\n",
    min(jk$OR,na.rm=TRUE), max(jk$OR,na.rm=TRUE), median(jk$OR,na.rm=TRUE), max(jk$p,na.rm=TRUE),
    100*mean(jk$p < 0.05, na.rm=TRUE)))

## leave-one-paper-out
jk2 <- rbindlist(lapply(unique(d$pmid), function(pm){
  t2 <- table(exposed = d[pmid != pm]$ext, replicates = d[pmid != pm]$repl)
  if (nrow(t2) < 2 || ncol(t2) < 2) return(data.table(OR=NA_real_, p=NA_real_))
  ft <- tryCatch(fisher.test(t2), error=function(e) NULL)
  if (is.null(ft)) data.table(OR=NA_real_, p=NA_real_) else data.table(OR=as.numeric(ft$estimate), p=ft$p.value)
}))
cat(sprintf("jackknife over papers   : OR range %.2f-%.2f; max p = %.4f; share p<0.05: %.0f%%\n",
    min(jk2$OR,na.rm=TRUE), max(jk2$OR,na.rm=TRUE), max(jk2$p,na.rm=TRUE), 100*mean(jk2$p < 0.05, na.rm=TRUE)))

## permutation test on the exposure
set.seed(2026); obs <- or0; n <- nrow(d); B <- 10000
perm <- numeric(B)
for (b in 1:B) {
  e <- sample(d$ext)
  t3 <- table(exposed=e, replicates=d$repl)
  perm[b] <- if (any(dim(t3) < 2)) NA_real_ else as.numeric(fisher.test(t3)$estimate)
}
cat(sprintf("permutation p (10,000) = %.4f\n", mean(abs(log(perm)) >= abs(log(obs)), na.rm=TRUE)))

## corrected cluster CI for the clean share using the %in% method
u <- fread(file.path(out, "uses_with_source_and_status.csv"))
u[, clean := status == "6 replicates, clean"]
ids <- unique(u$lncRNA); set.seed(2026); B2 <- 2000; cb <- numeric(B2); lb <- numeric(B2)
for (b in 1:B2) {
  p1 <- sample(ids, length(ids), replace=TRUE); dd <- u[lncRNA %in% p1]
  cb[b] <- 100*mean(dd$clean, na.rm=TRUE); lb[b] <- 100*mean(dd$low, na.rm=TRUE)
}
cat(sprintf("\nCorrected cluster CIs: below 1 TPM %.1f%% (%.1f-%.1f); clean %.1f%% (%.1f-%.1f)\n",
    100*mean(u$low), quantile(lb,.025), quantile(lb,.975), 100*mean(u$clean), quantile(cb,.025), quantile(cb,.975)))
