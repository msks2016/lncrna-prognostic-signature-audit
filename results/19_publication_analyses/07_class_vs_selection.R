
suppressPackageStartupMessages(library(data.table))
set.seed(2026)
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
C <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv")
tpm <- setNames(as.numeric(C$median_TPM), C$lncRNA)
mem <- strsplit(S$members, "[;,]")
u <- trimws(unlist(mem)); u <- u[nzchar(u)]
cat("uses:", length(u), "| observed below 1 TPM:", sprintf("%.1f%%", 100*mean(tpm[u] < 1, na.rm=TRUE)), "\n")

# background: published lncRNAs measured in three cohorts
meas <- C$lncRNA[C$measurable %in% TRUE]
cat("measured published lncRNAs:", length(meas),
    "| below 1 TPM:", sprintf("%.1f%%", 100*mean(tpm[meas] < 1, na.rm=TRUE)), "\n")

# permutation: replace each signature's members by a random draw of the same size from the measured set
sizes <- lengths(lapply(mem, function(x) trimws(x)[nzchar(trimws(x))]))
B <- 1000
res <- numeric(B)
for (b in seq_len(B)) {
  r <- vapply(sizes, function(k) {
    d <- sample(meas, k, replace=FALSE)
    mean(tpm[d] < 1, na.rm=TRUE)
  }, numeric(1))
  res[b] <- sum(r * sizes) / sum(sizes)
}
cat("random-draw expectation:", sprintf("%.1f%%", 100*mean(res)),
    "| 2.5-97.5%:", sprintf("%.1f-%.1f%%", 100*quantile(res,.025), 100*quantile(res,.975)), "\n")
cat("observed vs random p (lower):", mean(res <= mean(tpm[u]<1, na.rm=TRUE)), "\n")

# coding gene comparator: random coding genes of the same signature sizes
d_cod <- fread("results/19_publication_analyses/01_coding_genes_cov.csv")
cod <- d_cod$med[d_cod$med > 0]
cat("coding genes:", length(cod), "| below 1 TPM:", sprintf("%.1f%%", 100*mean(cod < 1)), "\n")

out <- data.table(
  comparison = c("Observed signature uses", "Random draw from measured lncRNAs (size-matched)",
                 "Random draw from coding genes (size-matched)", "Prognostic coding genes (TCGA p<0.05)"),
  pct_below_1tpm = c(100*mean(tpm[u] < 1, na.rm=TRUE), 100*mean(res), 100*mean(cod < 1),
                     100*mean(d_cod$med[d_cod$med>0 & !is.na(d_cod$cox_p) & d_cod$cox_p < 0.05] < 1))
)
print(out)
fwrite(out, "results/19_publication_analyses/07_class_vs_selection.csv")
