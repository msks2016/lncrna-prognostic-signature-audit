
suppressPackageStartupMessages({library(SummarizedExperiment); library(data.table)})
setwd("/Users/apple/Desktop/DSH/MHENCR")
out <- "results/14_paper2_supporting"; dir.create(out, showWarnings = FALSE, recursive = TRUE)
se <- readRDS("data/TCGA_LUAD_STAR_TP_NT_se.rds")
nm <- as.character(as.data.frame(rowData(se))$gene_name)
tum <- read.csv("data/TCGA_LUAD_tumor_clinical_expression.csv")
tpm <- assay(se, "tpm_unstrand")[, tum$col_index]; rownames(tpm) <- nm
tpm <- tpm[!duplicated(rownames(tpm)), , drop = FALSE]
L <- log2(tpm + 1)
mods <- list(
  epithelial_tumour = c("EPCAM","KRT8","KRT18","KRT19","CDH1"),
  normal_lung       = c("SFTPB","NAPSA","AGER","SFTPC","CLDN18"),
  immune            = c("PTPRC","CD3D","CD3E","CD2","CD19","MS4A1","CD68","LYZ","CSF1R"),
  stromal           = c("COL1A1","COL1A2","COL3A1","DCN","ACTA2","PDGFRB","FAP"),
  endothelial       = c("PECAM1","VWF","CLDN5","CDH5"))
present <- lapply(mods, function(g) intersect(g, rownames(L)))
print(sapply(present, length))
z <- function(m){ mu<-rowMeans(m,na.rm=TRUE); s<-apply(m,1,sd,na.rm=TRUE); s[!is.finite(s)|s==0]<-NA; (m-mu)/s }
sc <- sapply(present, function(g) colMeans(z(L[g,,drop=FALSE]), na.rm=TRUE))
mh <- as.numeric(L["MHENCR",])
res <- data.table(module = colnames(sc))
res$rho <- sapply(colnames(sc), function(m) cor(mh, sc[,m], method="spearman", use="complete.obs"))
res$p   <- sapply(colnames(sc), function(m) suppressWarnings(cor.test(mh, sc[,m], method="spearman"))$p.value)
res$n_markers <- sapply(present, length)
setorder(res, rho); print(res)
fwrite(res, file.path(out,"MHENCR_celltype_modules_TCGA.csv"))
ind <- intersect(unique(unlist(present)), rownames(L))
ir <- data.table(marker = ind)
ir$rho <- sapply(ind, function(g) cor(mh, as.numeric(L[g,]), method="spearman", use="complete.obs"))
ir$p   <- sapply(ind, function(g) suppressWarnings(cor.test(mh, as.numeric(L[g,]), method="spearman"))$p.value)
ir <- ir[order(-abs(ir$rho))]
print(head(ir, 10))
fwrite(ir, file.path(out,"MHENCR_marker_correlations_TCGA.csv"))
cat("\nmedian MHENCR TPM:", round(median(expm1(mh)),2), "\\n")
