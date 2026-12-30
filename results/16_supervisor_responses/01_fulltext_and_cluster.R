
suppressPackageStartupMessages({library(data.table)})
setwd("/Users/apple/Desktop/DSH/MHENCR")
out <- "results/16_supervisor_responses"; dir.create(out, showWarnings=FALSE, recursive=TRUE)

A <- fread("results/10_published_signatures/10a_curation_sheet.csv", colClasses="character")
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
B <- fread("results/10_published_signatures/10b_published_lncRNA_status.csv")

S[, testable := testable %in% TRUE]
S[, beats_random := beats_random %in% TRUE]
S <- merge(S, A[, .(pmid, signature_source)], by="pmid", all.x=TRUE)
S[, fulltext := signature_source == "full text (results, tables, figures)"]
cat("signatures total:", nrow(S), "| full-text sourced:", sum(S$fulltext, na.rm=TRUE), "\n")

## use-level table
uses <- rbindlist(lapply(seq_len(nrow(S)), function(i){
  m <- trimws(strsplit(S$members[i], ";\\s*")[[1]]); m <- m[m != ""]
  data.table(pmid=S$pmid[i], lncRNA=m, fulltext=S$fulltext[i], testable=S$testable[i])
}))
st <- B[, .(lncRNA, status, low = status == "1 not expressed in LUAD (median TPM < 1)")]
u <- merge(uses, st, by="lncRNA", all.x=TRUE)
u[, low := low %in% TRUE]
cat("member slots:", nrow(u), "| matched to a status:", sum(!is.na(u$status)), "\n")
fwrite(u, file.path(out, "uses_with_source_and_status.csv"))

share <- function(d) 100*mean(d$low, na.rm=TRUE)
cat(sprintf("\n=== (A) share of uses below 1 TPM ===\n"))
cat(sprintf("  all signatures            : %.1f%%  (n uses = %d)\n", share(u), nrow(u)))
cat(sprintf("  full-text sourced only    : %.1f%%  (n uses = %d)\n", share(u[fulltext %in% TRUE]), nrow(u[fulltext %in% TRUE])))
cat(sprintf("  abstract sourced only    : %.1f%%  (n uses = %d)\n", share(u[fulltext %in% FALSE]), nrow(u[fulltext %in% FALSE])))

## signature-level
cat(sprintf("\n=== (A) signatures beating 95%% of random sets ===\n"))
cat(sprintf("  all testable             : %.1f%%  (%d/%d)\n", 100*mean(S$beats_random[S$testable]), sum(S$beats_random & S$testable, na.rm=TRUE), sum(S$testable)))
cat(sprintf("  full-text, testable      : %.1f%%  (%d/%d)\n",
    100*mean(S$beats_random[S$testable & S$fulltext %in% TRUE]),
    sum(S$beats_random & S$testable & S$fulltext %in% TRUE, na.rm=TRUE), sum(S$testable & S$fulltext %in% TRUE)))

## === (B) cluster bootstrap, resampling lncRNAs ===
set.seed(2026)
ids <- unique(u$lncRNA); Bn <- 2000
boot <- numeric(Bn)
for (b in seq_len(Bn)) {
  pick <- sample(ids, length(ids), replace = TRUE)
  d <- u[lncRNA %in% pick]
  d <- d[order(match(lncRNA, pick))]
  boot[b] <- 100*mean(d$low, na.rm=TRUE)
}
cat(sprintf("\n=== (B) cluster bootstrap by lncRNA, share below 1 TPM ===\n"))
cat(sprintf("  point estimate %.1f%%  95%% CI %.1f-%.1f  (naive CI assumes independence)\n",
            share(u), quantile(boot,.025,na.rm=TRUE), quantile(boot,.975,na.rm=TRUE)))
naive <- 100*mean(u$low, na.rm=TRUE); nn <- sum(!is.na(u$low))
se <- sqrt(naive*(100-naive)/nn)*100/100
cat(sprintf("  naive binomial 95%% CI   %.1f-%.1f\n", naive-1.96*se, naive+1.96*se))

## design effect
cat(sprintf("  ratio of cluster SE to naive SE (design effect sqrt): %.2f\n",
    (quantile(boot,.975,na.rm=TRUE)-quantile(boot,.025,na.rm=TRUE))/(2*1.96) / se))
fwrite(data.table(stat=c("share_all","share_fulltext","ci_lo","ci_hi","naive_se"),
                  value=c(share(u), share(u[fulltext %in% TRUE]),
                          quantile(boot,.025,na.rm=TRUE), quantile(boot,.975,na.rm=TRUE), se)),
       file.path(out, "cluster_bootstrap_summary.csv"))
