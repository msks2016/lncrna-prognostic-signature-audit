
suppressPackageStartupMessages({library(data.table)})
setwd("/Users/apple/Desktop/DSH/MHENCR")
out <- "results/14_paper2_supporting"

hdr <- fread("/tmp/mh/umi_header.txt", header = FALSE, sep = "\t")
barcodes <- as.character(unlist(hdr[1, -1]))
cat("barcodes in matrix:", length(barcodes), "\n")

g <- fread("/tmp/mh/cells_lines.tsv", header = FALSE, sep = "\t")
cat("gene rows captured:", nrow(g), ":", paste(g[[1]], collapse = ", "), "\n")
G <- as.matrix(g[, -1, with = FALSE]); rownames(G) <- g[[1]]; colnames(G) <- barcodes
cat("matrix:", nrow(G), "genes x", ncol(G), "cells\n")

ann <- fread("/tmp/mh/GSE131907_annot.txt.gz")
cat("annotation cells:", nrow(ann), "\n")
k <- match(barcodes, ann$Index)
cat("annotation matched:", sum(!is.na(k)), "of", length(k), "(", round(100*mean(!is.na(k)),1), "%)\n")
ann <- ann[k]

tab <- function(gene, by) {
  v <- as.numeric(G[gene, ]); ok <- !is.na(v) & !is.na(by)
  dt <- data.table(by = by[ok], v = v[ok])
  dt[, .(n_cells = .N, detected = sum(v > 0), pct_detected = round(100*mean(v > 0), 2),
         mean_umi_pos = round(mean(v[v > 0]), 2)), by = by][order(-n_cells)]
}

cat("\n=== MHENCR by refined cell type ===\n")
t1 <- tab("MHENCR", ann$Cell_type.refined); print(t1[1:15])
fwrite(t1, file.path(out, "MHENCR_GSE131907_by_celltype.csv"))

cat("\n=== MHENCR by sample origin (normal vs tumour) ===\n")
t2 <- tab("MHENCR", ann$Sample_Origin); print(t2)
fwrite(t2, file.path(out, "MHENCR_GSE131907_by_origin.csv"))

cat("\n=== control genes: detection % by cell type ===\n")
for (g2 in intersect(c("EPCAM","PTPRC","COL1A1","KRT8","CDH1","DCN","PECAM1"), rownames(G))) {
  tt <- tab(g2, ann$Cell_type.refined)
  top <- tt[order(-pct_detected)][1:3]
  cat(sprintf("%-8s top cell types: %s\n", g2,
      paste(sprintf("%s %.0f%%", top$by, top$pct_detected), collapse = " | ")))
}
cat("\nGAPDH detection overall:", round(100*mean(as.numeric(G["GAPDH",]) > 0), 1), "%\n")
cat("MHENCR detection overall:", round(100*mean(as.numeric(G["MHENCR",]) > 0), 1), "%\n")
