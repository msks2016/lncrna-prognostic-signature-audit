
suppressPackageStartupMessages(library(data.table))
setwd("/Users/apple/Desktop/DSH/MHENCR")
c <- readRDS("data/CPTAC_LUAD_STAR_tpm.rds")
tpm <- c$tpm; meta <- c$meta
cat("tpm dim:", paste(dim(tpm), collapse=" x "), "| rownames:", paste(head(rownames(tpm),2), collapse=", "), "\n")
tum <- meta$sample_type == "Primary Tumor" & meta$file_id %in% colnames(tpm)
cat("primary tumours matched:", sum(tum), "\n")
M <- tpm[, colnames(tpm)[match(meta$file_id[tum], colnames(tpm))], drop=FALSE]
med <- apply(M, 1, median, na.rm=TRUE)
cp <- data.table(id = sub("\\..*$", "", rownames(M)), cptac_tpm = as.numeric(med))

P <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv")
P <- merge(P, cp, by="id", all.x=TRUE)
cat("published lncRNAs:", nrow(P), "| with CPTAC value:", sum(is.finite(P$cptac_tpm)), "\n")

u <- fread("results/16_supervisor_responses/uses_with_source_and_status.csv")
u <- merge(unique(u[, .(lncRNA)]), P[, .(lncRNA, median_TPM, cptac_tpm)], by="lncRNA", all.x=TRUE)
uu <- fread("results/16_supervisor_responses/uses_with_source_and_status.csv")
uu <- merge(uu, P[, .(lncRNA, median_TPM, cptac_tpm)], by="lncRNA", all.x=TRUE)

cat(sprintf("\nTCGA uses below 1 TPM: %.1f%% (n=%d)\n", 100*mean(uu$median_TPM < 1, na.rm=TRUE), sum(is.finite(uu$median_TPM))))
cat(sprintf("CPTAC uses below 1 TPM: %.1f%% (n=%d)\n", 100*mean(uu$cptac_tpm < 1, na.rm=TRUE), sum(is.finite(uu$cptac_tpm))))
cat(sprintf("CPTAC uses below 0.5 TPM: %.1f%% | below 5 TPM: %.1f%%\n",
    100*mean(uu$cptac_tpm < 0.5, na.rm=TRUE), 100*mean(uu$cptac_tpm < 5, na.rm=TRUE)))
cat(sprintf("Spearman TCGA vs CPTAC median TPM: rho = %.3f\n",
    cor(P$median_TPM, P$cptac_tpm, method="spearman", use="complete.obs")))
cat(sprintf("CPTAC median TPM across published lncRNAs: %.2f (IQR %.2f-%.2f)\n",
    median(P$cptac_tpm, na.rm=TRUE), quantile(P$cptac_tpm, .25, na.rm=TRUE), quantile(P$cptac_tpm, .75, na.rm=TRUE)))
