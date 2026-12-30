
.libPaths(c("/Users/apple/Desktop/DSH/MHENCR/Rlibs", .libPaths()))
suppressPackageStartupMessages({library(data.table); library(logistf)})
setwd("/Users/apple/Desktop/DSH/MHENCR"); out <- "results/17_firth"
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
num <- function(x) suppressWarnings(as.numeric(x)); lg <- function(x) x %in% c("TRUE","True","true")
S[, nm := num(n_members)]
S[, nme := num(n_measured)]
S[, ext_p := num(ext_p)]
S[, ext_HR := num(ext_HR)]
S[, cov := nme/nm]
S[, outcome_s1 := lg(testable) & ext_p < 0.05 & ext_HR > 1]
S[, outcome_main := lg(replicates_externally)]
S1 <- S[cov >= 0.5]
cat("S1 reconstruction: n =", nrow(S1), "| outcome yes =", sum(S1$outcome_s1, na.rm=TRUE), "\n")
cat("target was n=212, 58 with outcome; 46 of 58 exposed\n")
print(table(exposed = S1$external %in% "TRUE", outcome = S1$outcome_s1))
cat("\nMain: n =", sum(lg(S$testable)), "| outcome yes =", sum(S$outcome_main[lg(S$testable)]), "\n")
cat("coverage threshold check - n at cov>=0.5:", sum(S$cov >= 0.5, na.rm=TRUE), "| >=0.6:", sum(S$cov >= 0.6, na.rm=TRUE), "\n")
