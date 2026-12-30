
suppressPackageStartupMessages({library(SummarizedExperiment); library(data.table)})
setwd("/Users/apple/Desktop/DSH/MHENCR")
se <- readRDS("data/TCGA_LUAD_STAR_TP_NT_se.rds")
cat("assays:", paste(assayNames(se), collapse=", "), "\n")
cat("rowData cols:", paste(head(names(rowData(se)), 8), collapse=", "), "\n")
