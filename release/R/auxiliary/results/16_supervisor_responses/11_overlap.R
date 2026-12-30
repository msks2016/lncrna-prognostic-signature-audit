
suppressPackageStartupMessages(library(data.table))
setwd("/Users/apple/Desktop/DSH/MHENCR")
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
S[, testable := testable %in% TRUE]
mk <- function(d) {
  mem <- strsplit(d$members, ";\\s*")
  mem <- lapply(mem, function(x) unique(toupper(trimws(x[nzchar(x)]))))
  n <- length(mem)
  idx <- list()
  for (i in seq_len(n)) for (g in mem[[i]]) idx[[g]] <- c(idx[[g]], i)
  deg <- integer(n); jac <- c()
  for (g in names(idx)) { v <- idx[[g]]; if (length(v) > 1) for (a in 1:(length(v)-1)) for (b in (a+1):length(v)) deg[v[a]] <- deg[v[a]]+1 }
  for (g in names(idx)) { v <- idx[[g]]; if (length(v) > 1) for (a in 1:(length(v)-1)) for (b in (a+1):length(v)) {
     inter <- length(intersect(mem[[v[a]]], mem[[v[b]]])); uni <- length(union(mem[[v[a]]], mem[[v[b]]]))
     jac <- c(jac, inter/uni) } }
  sizes <- sapply(idx, length)
  list(n=n, deg=deg, jac=jac, top=sort(sizes, decreasing=TRUE)[1:5])
}
for (lab in c("all 242", "the 61 testable")) {
  d <- if (lab == "all 242") S else S[testable == TRUE]
  r <- mk(d)
  cat("===", lab, "| signatures:", r$n, "\n")
  cat("  signatures sharing >=1 transcript with another:", sum(r$deg > 0), "of", r$n, "\n")
  cat("  median degree (partners):", median(r$deg), "| range:", min(r$deg), "-", max(r$deg), "\n")
  cat("  pairs sharing >=1 transcript:", length(r$jac), "| median Jaccard:", round(median(r$jac),3), "| max:", round(max(r$jac),3), "\n")
  cat("  most widely shared transcripts:", paste(names(r$top), r$top, sep=" x", collapse=", "), "\n\n")
}
