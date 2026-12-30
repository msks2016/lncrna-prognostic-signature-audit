
suppressPackageStartupMessages({library(SummarizedExperiment); library(data.table); library(survival)})
strip <- function(x) sub("\\..*$", "", x)

se <- readRDS("data/TCGA_LUAD_STAR_TP_NT_se.rds")
rd <- as.data.frame(rowData(se))
cl <- fread("data/TCGA_LUAD_tumor_clinical_expression.csv")
tum <- cl$barcode
X <- assay(se, "tpm_unstrand")[, tum, drop=FALSE]
gene_id <- strip(rownames(se)); gene_name <- as.character(rd$gene_name); gene_type <- as.character(rd$gene_type)

med <- apply(X, 1, median, na.rm=TRUE)
d <- data.table(id=gene_id, name=gene_name, type=gene_type, med=med)

ok <- is.finite(cl$OS) & is.finite(cl$OS_months) & cl$OS_months > 0 & !is.na(cl$OS)
OS <- cl$OS[ok]; OSm <- cl$OS_months[ok]
cat("tumours:", ncol(X), "| with survival:", sum(ok), "| events:", sum(OS==1, na.rm=TRUE), "\n")

cod <- which(d$type == "protein_coding" & d$med > 0)
pvals <- rep(NA_real_, length(cod))
for (j in seq_along(cod)) {
  v <- log2(X[cod[j], ok] + 1)
  if (sd(v, na.rm=TRUE) == 0) next
  z <- (v - mean(v, na.rm=TRUE)) / sd(v, na.rm=TRUE)
  fit <- try(survival::coxph(survival::Surv(OSm, OS) ~ z), silent=TRUE)
  if (!inherits(fit, "try-error")) pvals[j] <- summary(fit)$coefficients[1, 5]
}
d_cod <- d[cod]; d_cod[, cox_p := pvals]
prog <- d_cod[!is.na(cox_p) & cox_p < 0.05]

C <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv")
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
u <- trimws(unlist(strsplit(S$members, "[;,]"))); u <- u[nzchar(u)]
tpm <- setNames(as.numeric(C$median_TPM), C$lncRNA)

pool_ids <- C[measurable %in% TRUE]
cat("published lncRNAs below 1 TPM:", sprintf("%.1f%%", 100*mean(C$median_TPM < 1, na.rm=TRUE)),
    "| measurable pool:", nrow(pool_ids), "below 1 TPM:", sprintf("%.1f%%", 100*mean(pool_ids$median_TPM < 1, na.rm=TRUE)), "\n")

out <- data.table(
  group = c("Published lncRNA signature members (uses)", "Published lncRNAs (unique)",
            "Measured lncRNAs (three-cohort pool)", "All protein-coding genes",
            "Prognostic protein-coding genes (TCGA p<0.05)"),
  n = c(length(u), nrow(C), nrow(pool_ids), nrow(d_cod), nrow(prog)),
  pct_below_1tpm = c(100*mean(tpm[u] < 1, na.rm=TRUE), 100*mean(C$median_TPM < 1, na.rm=TRUE),
                     100*mean(pool_ids$median_TPM < 1, na.rm=TRUE),
                     100*mean(d_cod$med < 1, na.rm=TRUE), 100*mean(prog$med < 1, na.rm=TRUE)),
  median_tpm = c(median(tpm[u], na.rm=TRUE), median(C$median_TPM, na.rm=TRUE),
                 median(pool_ids$median_TPM, na.rm=TRUE), median(d_cod$med, na.rm=TRUE), median(prog$med, na.rm=TRUE))
)
print(out)
dir.create("results/19_publication_analyses", showWarnings=FALSE)
fwrite(out, "results/19_publication_analyses/01_coding_control_summary.csv")
fwrite(d_cod[, .(id, name, med, cox_p)], "results/19_publication_analyses/01_coding_genes_cov.csv")
