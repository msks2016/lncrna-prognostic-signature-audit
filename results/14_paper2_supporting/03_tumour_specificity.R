
suppressPackageStartupMessages({library(SummarizedExperiment); library(data.table)})
setwd("/Users/apple/Desktop/DSH/MHENCR"); out <- "results/14_paper2_supporting"
se <- readRDS("data/TCGA_LUAD_STAR_TP_NT_se.rds")
nm <- as.character(as.data.frame(rowData(se))$gene_name)
tpm <- assay(se, "tpm_unstrand"); rownames(tpm) <- nm
tpm <- tpm[!duplicated(rownames(tpm)), , drop = FALSE]
cat("genes:", nrow(tpm), "| samples:", ncol(tpm), "| MHENCR present:", "MHENCR" %in% rownames(tpm), "\n")
cn <- colnames(tpm)
code <- substr(cn, 14, 15)
is_tum <- code == "01"; is_norm <- code == "11"
cat("tumour:", sum(is_tum), "| normal:", sum(is_norm), "| other:", sum(!is_tum & !is_norm), "\n")
mh_t <- as.numeric(tpm["MHENCR", is_tum]); mh_n <- as.numeric(tpm["MHENCR", is_norm])
cat(sprintf("MHENCR median TPM  tumour %.2f (n=%d)  normal %.2f (n=%d)\n",
            median(mh_t,na.rm=TRUE), sum(!is.na(mh_t)), median(mh_n,na.rm=TRUE), sum(!is.na(mh_n))))
cat(sprintf("  detected in %.0f%% of tumours, %.0f%% of normals; Wilcoxon p = %.3g\n",
            100*mean(mh_t>0,na.rm=TRUE), 100*mean(mh_n>0,na.rm=TRUE),
            suppressWarnings(wilcox.test(mh_t, mh_n))$p.value))
cl <- fread("results/07_MHENCR/6_cell_lines_CCLE.csv")
cat(sprintf("\nCCLE LUAD lines: n=%d, median %.2f TPM, range %.2f-%.2f, >1 TPM in %d/%d\n",
            nrow(cl), median(cl$lncRNA_TPM), min(cl$lncRNA_TPM), max(cl$lncRNA_TPM),
            sum(cl$lncRNA_TPM>1), nrow(cl)))
print(cl[order(lncRNA_TPM), .(cell_line, MHENCR_TPM = lncRNA_TPM)])
fwrite(data.table(compartment=c("TCGA tumour","TCGA normal","CCLE LUAD cell lines"),
                  median_TPM=c(median(mh_t,na.rm=TRUE), median(mh_n,na.rm=TRUE), median(cl$lncRNA_TPM))),
       file.path(out,"MHENCR_tumour_normal_celllines.csv"))
