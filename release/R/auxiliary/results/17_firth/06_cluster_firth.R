
.libPaths(c("/Users/apple/Desktop/DSH/MHENCR/Rlibs", .libPaths()))
suppressPackageStartupMessages({library(data.table); library(logistf)})
setwd("/Users/apple/Desktop/DSH/MHENCR"); out <- "results/17_firth"
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
S[, testable := testable %in% TRUE][, y := replicates_externally %in% TRUE]
S[, x := external %in% TRUE][, nm := as.numeric(n_members)]
d <- S[testable == TRUE]
m0 <- logistf(y ~ x + nm, data = d)
cat(sprintf("Main Firth (adjusted for size): OR %.2f (%.2f-%.2f)\n", exp(coef(m0)[2]), exp(m0$ci.lower[2]), exp(m0$ci.upper[2])))

## connected components of shared lncRNAs
memb <- strsplit(d$members, ";\\s*")
n <- nrow(d); parent <- seq_len(n)
find <- function(i) { while (parent[i] != i) { parent[i] <<- parent[parent[i]]; i <- parent[i] }; i }
union <- function(a,b) { ra <- find(a); rb <- find(b); if (ra != rb) parent[rb] <<- ra }
idx <- list()
for (i in seq_len(n)) for (g in memb[[i]]) if (nzchar(g)) idx[[g]] <- c(idx[[g]], i)
for (g in names(idx)) { v <- idx[[g]]; if (length(v) > 1) for (j in 2:length(v)) union(v[1], v[j]) }
comp <- vapply(seq_len(n), find, numeric(1))
cat("connected components of shared lncRNAs:", length(unique(comp)), "| largest component sizes:", paste(head(sort(table(comp), decreasing=TRUE),5), collapse=","), "\n")

boot <- function(cluster, B = 400) {
  uc <- unique(cluster); res <- matrix(NA_real_, B, 2)
  set.seed(2026)
  for (b in 1:B) {
    pick <- sample(uc, length(uc), replace = TRUE)
    rows <- unlist(lapply(pick, function(c) which(cluster == c)), use.names = FALSE)
    dd <- d[rows]
    if (sum(dd$y) < 5 || length(unique(dd$x)) < 2) next
    mm <- tryCatch(logistf(y ~ x, data = dd), error = function(e) NULL)
    if (!is.null(mm)) res[b, ] <- c(exp(coef(mm)[2]), exp(mm$ci.lower[2]))
  }
  res <- res[complete.cases(res), ]
  cat(sprintf("  bootstrap replicates %d | OR 2.5-97.5%%: %.2f-%.2f | lower bound > 1 in %.1f%% of fits\n",
      nrow(res), quantile(res[,1],.025), quantile(res[,1],.975), 100*mean(res[,2] > 1)))
  data.table(lo_or = quantile(res[,1],.025), hi_or = quantile(res[,1],.975), pct_lower_gt1 = 100*mean(res[,2] > 1))
}
cat("\ncluster bootstrap of the Firth fit (Main, n=61):\n")
cat("by paper:\n");     b1 <- boot(d$pmid)
cat("by shared-lncRNA component:\n"); b2 <- boot(comp)

cat("\nsize vs replication (exploratory):\n")
d[, q := cut(nm, quantile(nm, 0:4/4), include.lowest = TRUE)]
print(d[, .(n=.N, replicated=round(100*mean(y),1)), by=q][order(q)])
cat("\nrandom null is matched on k = n_measured per signature (11_corrections_rerun.R line 101-103).\n")
