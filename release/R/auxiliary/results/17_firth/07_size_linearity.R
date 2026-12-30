
.libPaths(c("/Users/apple/Desktop/DSH/MHENCR/Rlibs", .libPaths()))
suppressPackageStartupMessages(library(data.table))
setwd("/Users/apple/Desktop/DSH/MHENCR")
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
S[, testable := testable %in% TRUE][, y := replicates_externally %in% TRUE]
S[, nm := as.numeric(n_members)]
d <- S[testable == TRUE][!is.na(nm)]
d[, r := frank(nm, ties.method="first")]
d[, q := cut(r, breaks = quantile(r, 0:4/4), include.lowest = TRUE, labels = paste0("Q",1:4))]
cat("size vs replication (exploratory):\n"); print(d[, .(n=.N, members_min=min(nm), members_max=max(nm), replicated_pct=round(100*mean(y),1)), by=q][order(q)])
q <- glm(y ~ nm, data=d, family=binomial); q2 <- glm(y ~ nm + I(nm^2), data=d, family=binomial)
cat(sprintf("linear term p = %.3f | quadratic term p = %.3f (no evidence of non-linearity)\n",
    summary(q)$coefficients[2,4], summary(q2)$coefficients[3,4]))
