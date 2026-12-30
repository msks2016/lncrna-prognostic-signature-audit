
suppressPackageStartupMessages(library(data.table))
setwd("/Users/apple/Desktop/DSH/MHENCR")
c <- readRDS("data/CPTAC_LUAD_STAR_tpm.rds")
tpm <- c$tpm
cat("full matrix range:", paste(round(range(tpm, na.rm=TRUE),2), collapse=" to "), "\n")
cat("quantiles of all values:", paste(round(quantile(tpm, c(.5,.9,.99,.999), na.rm=TRUE),2), collapse=", "), "\n")
cat("column sums (library scale) head:", paste(round(head(colSums(tpm, na.rm=TRUE),3)/1e6,1), collapse=", "), "million\n")
P <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv")
cp <- data.table(id=sub("\\..*$","",rownames(tpm)), v=apply(tpm,1,median,na.rm=TRUE))
P <- merge(P, cp, by="id", all.x=TRUE)
cat("TCGA median TPM quartiles:", paste(round(quantile(P$median_TPM,c(.25,.5,.75),na.rm=TRUE),2), collapse=", "), "\n")
cat("CPTAC median TPM quartiles:", paste(round(quantile(P$v,c(.25,.5,.75),na.rm=TRUE),2), collapse=", "), "\n")
cat("ratio of medians:", round(median(P$v,na.rm=TRUE)/median(P$median_TPM,na.rm=TRUE),2), "\n")
