
suppressPackageStartupMessages(library(data.table))
set.seed(2026)
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
S[, testable := testable %in% TRUE]
S[, beats := beats_random %in% TRUE]
cat("signatures:", nrow(S), "| testable:", sum(S$testable), "| beats random among testable:", sum(S$testable & S$beats), "\n\n")

boot_prop <- function(x, B=5000) {
  x <- x[!is.na(x)]; n <- length(x); obs <- mean(x)
  bs <- replicate(B, mean(sample(x, n, replace=TRUE)))
  c(obs=obs, lo=quantile(bs,0.025), hi=quantile(bs,0.975))
}
cat("Testable 61/242 (paper bootstrap):\n"); print(round(boot_prop(S$testable),3))
T <- S[testable == TRUE]
cat("\n17/61 beats random (paper bootstrap):\n"); print(round(boot_prop(T$beats),3))

# hub-drop sensitivity: signatures containing LINC01116
has_hub <- grepl("LINC01116", T$members)
cat("\nsignatures containing LINC01116:", sum(has_hub), "of", nrow(T), "\n")
cat("beats random among non-hub:", sprintf("%d/%d = %.1f%%\n", sum(T$beats & !has_hub), sum(!has_hub), 100*mean(T$beats[!has_hub])))
cat("beats random among hub:", sprintf("%d/%d = %.1f%%\n", sum(T$beats & has_hub), sum(has_hub), 100*mean(T$beats[has_hub])))

# 94.4% fraction
X <- fread("results/10_published_signatures/11_corrected_signature_benchmark.csv")
cat("\nbenchmark n:", nrow(X), "| significant:", sum(X$split_half_p < 0.05), "=", sprintf("%.1f%%\n", 100*mean(X$split_half_p<0.05)))

# 59 vs 61
cat("\namong testable: ext_HR non-missing:", sum(!is.na(suppressWarnings(as.numeric(T$ext_HR)))), "| TCGA_HR non-missing:", sum(!is.na(suppressWarnings(as.numeric(T$TCGA_HR)))), "\n")
cat("both non-missing:", sum(!is.na(suppressWarnings(as.numeric(T$ext_HR))) & !is.na(suppressWarnings(as.numeric(T$TCGA_HR)))), "\n")
