
suppressPackageStartupMessages(library(data.table))
setwd("/Users/apple/Desktop/DSH/MHENCR")
c <- readRDS("data/CPTAC_LUAD_STAR_tpm.rds")
cat("elements:", paste(names(c), collapse=", "), "\n")
cat("meta cols:", paste(names(c$meta), collapse=", "), "\n")
cat("meta rows:", nrow(c$meta), "\n")
m <- c$mat
cat("matrix class:", class(m)[1], "dim:", paste(dim(m), collapse=" x "), "\n")
cat("rownames head:", paste(head(rownames(m),3), collapse=", "), "\n")
cat("sample type table:\n"); print(table(c$meta$sample_type, useNA="ifany"))
