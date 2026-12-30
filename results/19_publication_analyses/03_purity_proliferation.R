
suppressPackageStartupMessages({library(SummarizedExperiment); library(data.table)})
strip <- function(x) sub("\\..*$", "", x)

se <- readRDS("data/TCGA_LUAD_STAR_TP_NT_se.rds")
rd <- as.data.frame(rowData(se))
cl <- fread("data/TCGA_LUAD_tumor_clinical_expression.csv")
tum <- cl$barcode
X <- assay(se, "tpm_unstrand")[, tum, drop=FALSE]
nm <- as.character(rd$gene_name)
C <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv")
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
u <- trimws(unlist(strsplit(S$members, "[;,]"))); u <- u[nzchar(u)]
pub <- C$lncRNA
idx <- match(pub, nm)

# purity
purity <- as.numeric(cl$purity); names(purity) <- tum
cat("purity available:", sum(!is.na(purity)), "of", length(purity), "\n")

# proliferation score: mean z of 11 genes
PROLIF <- c("MKI67","TOP2A","CCNB1","CDK1","BUB1","PLK1","AURKA","CENPF","TPX2","KIF2C","MCM10")
pidx <- match(PROLIF, nm); pidx <- pidx[!is.na(pidx)]
P <- log2(X[pidx, , drop=FALSE] + 1)
Z <- t(scale(t(P)))
prolif <- colMeans(Z, na.rm=TRUE)

med_all <- apply(X[idx, , drop=FALSE], 1, median, na.rm=TRUE)
names(med_all) <- pub

hi <- !is.na(purity) & purity >= 0.7
cat("high-purity tumours (>=0.7):", sum(hi), "\n")
med_hi <- apply(X[idx, hi, drop=FALSE], 1, median, na.rm=TRUE); names(med_hi) <- pub

# Covariate adjustment: for each gene, regress log2(TPM+1) on the covariate across
# tumours, subtract the fitted slope effect from every tumour (adjusting all tumours
# to the mean covariate), take the median of the adjusted values, and back-transform.
# NOTE: the previous version returned intercept + slope*mean(x), which for OLS with an
# intercept equals mean(y) exactly and therefore adjusted nothing.
adj_median <- function(y, x) {
  ly <- log2(y + 1)
  ok <- is.finite(ly) & is.finite(x)
  if (sum(ok) < 30 || sd(x[ok]) == 0) return(NA_real_)
  b <- coef(lm(ly[ok] ~ x[ok]))[2]
  ya <- ly[ok] - b * (x[ok] - mean(x[ok]))
  2^median(ya, na.rm=TRUE) - 1
}
med_padj <- apply(X[idx, , drop=FALSE], 1, function(y) adj_median(y, purity)); names(med_padj) <- pub
med_prolif <- apply(X[idx, , drop=FALSE], 1, function(y) adj_median(y, prolif)); names(med_prolif) <- pub

lowrate <- function(m) 100 * mean(m[u] < 1, na.rm=TRUE)
out <- data.table(
  analysis = c("Primary (all tumours)", "High purity (>=0.7)", "Purity-adjusted", "Proliferation-adjusted"),
  n_tumours = c(sum(!is.na(purity)), sum(hi), sum(!is.na(purity)), length(prolif)),
  pct_below_1tpm = c(lowrate(med_all), lowrate(med_hi), lowrate(med_padj), lowrate(med_prolif)),
  median_tpm = c(median(med_all[u], na.rm=TRUE), median(med_hi[u], na.rm=TRUE),
                 median(med_padj[u], na.rm=TRUE), median(med_prolif[u], na.rm=TRUE))
)
print(out)
fwrite(out, "results/19_publication_analyses/03_purity_proliferation.csv")

# per-lncRNA values for a figure/table
fwrite(data.table(lncRNA=pub, median_all=med_all, median_high_purity=med_hi,
                  median_purity_adjusted=med_padj, median_prolif_adjusted=med_prolif),
       "results/19_publication_analyses/03_purity_proliferation_by_gene.csv")
