
suppressPackageStartupMessages(library(data.table))
S <- fread("supplementary/S14_reporting_appraisal_scored.csv", colClasses="character")
items <- c("I1","I2","I3","I4","I5","I6")
vn <- paste0(items, "_num")
for (it in items) {
  S[[it]] <- tolower(trimws(S[[it]]))
  S[[paste0(it, "_num")]] <- ifelse(S[[it]] == "yes", 1, ifelse(S[[it]] == "partial", 0.5, 0))
}
M <- as.matrix(S[, ..vn])
ok <- complete.cases(M)
S <- S[ok]; M <- M[ok, ]

k <- ncol(M); n <- nrow(M)
alpha <- (k/(k-1)) * (1 - sum(apply(M, 2, var)) / var(rowSums(M)))
cat("n:", n, "| Cronbach alpha:", round(alpha, 3), "\n")
cat("item-total correlations:\n")
for (j in seq_len(k)) {
  rest <- rowSums(M[, -j, drop=FALSE])
  cat(sprintf("  %s: %.2f\n", items[j], cor(M[, j], rest)))
}
cat("item means:\n"); print(round(colMeans(M), 2))
M2 <- M[, -1]
a2 <- ((k-1)/(k-2)) * (1 - sum(apply(M2, 2, var)) / var(rowSums(M2)))
cat("alpha without I1:", round(a2, 3), "\n")

p <- c(0.0053, 0.0015, 0.0015, 0.062, 0.0048, 0.032)
q <- p.adjust(p, method="BH")
cat("\nBH (6 external-validation tests):\n")
print(data.frame(p=p, q=q))
fwrite(data.table(metric=c("cronbach_alpha","alpha_without_I1"), value=c(alpha,a2)),
       "results/19_publication_analyses/08_psychometrics.csv")
