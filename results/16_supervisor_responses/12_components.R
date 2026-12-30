
suppressPackageStartupMessages(library(data.table))
setwd("/Users/apple/Desktop/DSH/MHENCR")
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
S[, testable := testable %in% TRUE]
d <- S[testable == TRUE]
mem <- lapply(strsplit(d$members, ";\\s*"), function(x) unique(toupper(trimws(x[nzchar(x)]))))
n <- length(mem)
idx <- list(); for (i in seq_len(n)) for (g in mem[[i]]) idx[[g]] <- c(idx[[g]], i)
# union-find
parent <- seq_len(n)
find <- function(i) { while (parent[i] != i) { parent[i] <<- parent[parent[i]]; i <- parent[i] }; i }
uni <- function(a,b) { ra <- find(a); rb <- find(b); if (ra != rb) parent[rb] <<- ra }
for (g in names(idx)) { v <- idx[[g]]; if (length(v) > 1) for (j in 2:length(v)) uni(v[1], v[j]) }
comp <- sapply(seq_len(n), find)
cat("n =", n, "| components:", length(unique(comp)), "| sizes:", paste(sort(table(comp), decreasing=TRUE), collapse=","), "\n")
deg <- sapply(seq_len(n), function(i) { partners <- unique(unlist(idx[unlist(mem[i])])); length(setdiff(partners, i)) })
cat("signatures with >=1 partner:", sum(deg > 0), "| isolated:", sum(deg == 0), "\n")
cat("isolated rows (pmid):", paste(d$pmid[deg == 0], collapse=", "), "\n")
cat("median partners:", median(deg), "| max:", max(deg), "\n")
