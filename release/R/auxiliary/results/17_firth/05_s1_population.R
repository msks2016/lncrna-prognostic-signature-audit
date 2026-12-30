
suppressPackageStartupMessages(library(data.table))
setwd("/Users/apple/Desktop/DSH/MHENCR")
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
num <- function(x) suppressWarnings(as.numeric(x)); lg <- function(x) x %in% c("TRUE","True","true")
S[, nme := num(n_measured)]
S[, ext_p := num(ext_p)]
S[, ext_HR := num(ext_HR)]
S[, o_s1 := ext_p < 0.05 & ext_HR > 1]
S[, o_main := lg(replicates_externally)]
for (k in c(1,2,3)) cat("n_measured >= ", k, ": n = ", sum(S$nme >= k, na.rm=TRUE), " outcome yes = ", sum(S$o_s1[S$nme >= k], na.rm=TRUE), "\n", sep="")
cat("\nagreement between o_s1 and o_main among testable:", sum(S$o_s1 == S$o_main, na.rm=TRUE), "of", sum(!is.na(S$o_s1) & !is.na(S$o_main)), "\n")
cat("\n2x2 for n_measured>=2:\n"); print(table(exposed = S$external %in% "TRUE" & S$nme >= 2, outcome = S$o_s1[S$nme >= 2]))
