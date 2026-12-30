
suppressPackageStartupMessages({library(SummarizedExperiment); library(data.table); library(matrixStats)})
setwd("/Users/apple/Desktop/DSH/MHENCR")
se <- readRDS("data/TCGA_LUAD_STAR_TP_NT_se.rds")
rd <- as.data.table(as.data.frame(rowData(se)))
tpm <- assay(se, "tpm_unstrand")
rd[, id := sub("\\..*$", "", gene_id)]
med_tcga <- data.table(id = rd$id, type = rd$gene_type, tcga = rowMedians(as.matrix(tpm), na.rm=TRUE))
med_tcga <- med_tcga[!duplicated(id)]
c <- readRDS("data/CPTAC_LUAD_STAR_tpm.rds")
med_cp <- data.table(id = sub("\\..*$","",rownames(c$tpm)), cptac = apply(c$tpm, 1, median, na.rm=TRUE))
med_cp <- med_cp[!duplicated(id)]
m <- merge(med_tcga, med_cp, by="id")[tcga > 0 & cptac > 0]
m[, ratio := cptac/tcga]
cat("genes compared:", nrow(m), "\n")
for (t in c("protein_coding","lncRNA")) {
  s <- m[type == t]
  cat(sprintf("%-15s n=%5d | median TCGA %.2f | median CPTAC %.2f | median ratio %.2f\n",
      t, nrow(s), median(s$tcga), median(s$cptac), median(s$ratio)))
}
cat(sprintf("\nall genes: median ratio %.2f (IQR %.2f-%.2f) | Spearman %.3f\n",
    median(m$ratio), quantile(m$ratio,.25), quantile(m$ratio,.75), cor(m$tcga, m$cptac, method="spearman")))
