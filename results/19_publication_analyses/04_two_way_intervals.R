
suppressPackageStartupMessages({library(data.table); library(lme4)})
set.seed(2026)

S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
S[, testable := testable %in% TRUE]
S[, beats := beats_random %in% TRUE]

# anchor transcript: the member shared with the most other signatures
memlist <- strsplit(S$members, "[;,]")
names(memlist) <- S$pmid
allm <- trimws(unlist(memlist)); allm <- allm[nzchar(allm)]
freq <- sort(table(allm), decreasing=TRUE)
T <- S[testable == TRUE]
anchor <- vapply(seq_len(nrow(T)), function(i) {
  m <- trimws(memlist[[T$pmid[i]]])
  m <- m[m %in% names(freq)]
  # the member with the largest global frequency
  if (!length(m)) return(NA_character_)
  m[which.max(as.integer(freq[m]))]
}, character(1))
T[, anchor := anchor]
cat("anchors:\n"); print(head(sort(table(T$anchor), decreasing=TRUE), 6))

# cluster bootstrap over anchor transcripts
cl <- split(seq_len(nrow(T)), ifelse(is.na(T$anchor), paste0("single", seq_len(nrow(T))), T$anchor))
B <- 5000
bs <- replicate(B, {
  pick <- sample(names(cl), length(cl), replace=TRUE)
  idx <- unlist(cl[pick], use.names=FALSE)
  mean(T$beats[idx])
})
cat("\nbeats random: point", sprintf("%.1f%%", 100*mean(T$beats)),
    "| anchor-cluster bootstrap 95% CI", sprintf("%.1f-%.1f%%", 100*quantile(bs,.025), 100*quantile(bs,.975)), "\n")

# two-way: also resample papers? (one signature per pmid mostly)
cat("duplicated pmid:", sum(duplicated(T$pmid)), "\n")

# mixed model ICC with anchor random intercept
m <- glmer(beats ~ 1 + (1 | anchor), data=T, family=binomial)
vc <- VarCorr(m)$anchor[1]
tau2 <- as.numeric(vc)
icc <- tau2 / (tau2 + pi^2/3)
mbar <- mean(table(ifelse(is.na(T$anchor), paste0("s", seq_len(nrow(T))), T$anchor)))
deff <- 1 + (mbar - 1) * icc
cat(sprintf("ICC (anchor): %.3f | mean cluster %.1f | DEFF %.2f\n", icc, mbar, deff))

# adjusted CI for 27.9% using effective n
n <- nrow(T); p <- mean(T$beats)
neff <- n / deff
z <- qnorm(0.975)
se <- sqrt(p*(1-p)/neff)
cat(sprintf("design-effect adjusted 95%% CI: %.1f-%.1f%%\n", 100*(p-z*se), 100*(p+z*se)))

# testable proportion 61/242, cluster by anchor across all signatures
anch2 <- vapply(seq_len(nrow(S)), function(i) {
  m <- trimws(memlist[[S$pmid[i]]]); m <- m[m %in% names(freq)]
  if (!length(m)) NA_character_ else m[which.max(as.integer(freq[m]))]
}, character(1))
cl2 <- split(seq_len(nrow(S)), ifelse(is.na(anch2), paste0("s", seq_len(nrow(S))), anch2))
bs2 <- replicate(B, {
  pick <- sample(names(cl2), length(cl2), replace=TRUE)
  idx <- unlist(cl2[pick], use.names=FALSE)
  mean(S$testable[idx])
})
cat("\ntestable 61/242 =", sprintf("%.1f%%", 100*mean(S$testable)),
    "| anchor-cluster bootstrap CI", sprintf("%.1f-%.1f%%", 100*quantile(bs2,.025), 100*quantile(bs2,.975)), "\n")

out <- data.table(
  statistic=c("beats random among testable (17/61)", "testable in all three cohorts (61/242)"),
  point=c(100*mean(T$beats), 100*mean(S$testable)),
  paper_bootstrap_lo=c(16.4, 19.8), paper_bootstrap_hi=c(39.3, 31.0),
  anchor_cluster_lo=c(100*quantile(bs,.025), 100*quantile(bs2,.025)),
  anchor_cluster_hi=c(100*quantile(bs,.975), 100*quantile(bs2,.975)),
  icc=icc, deff=deff)
fwrite(out, "results/19_publication_analyses/04_two_way_intervals.csv")
cat("\nsaved\n")
