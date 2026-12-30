
suppressPackageStartupMessages({library(data.table)})
setwd("/Users/apple/Desktop/DSH/MHENCR"); out <- "results/16_supervisor_responses"
P <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv")
P <- P[!is.na(id) & id != ""]
art <- fread("results/10_published_signatures/11_identifier_audit.csv")
P <- P[!(toupper(lncRNA) %in% toupper(art$lncRNA))]
P[, band := fifelse(median_TPM < 0.5, "B1 <0.5 TPM",
            fifelse(median_TPM < 1, "B2 0.5-1 TPM",
            fifelse(median_TPM < 5, "B3 1-5 TPM", "B4 >=5 TPM")))]
setorder(P, band, -n_signatures)
sel <- rbind(P[band == "B1 <0.5 TPM"][1:3],
             P[band == "B2 0.5-1 TPM"][1:3],
             P[band == "B3 1-5 TPM"][1:3],
             P[band == "B4 >=5 TPM"][1:2], P[lncRNA == "MHENCR"])
sel[, role := fifelse(lncRNA == "MHENCR", "hypothesis gene (forced)", "band-ranked by recurrence")]
sel[, expected_tissue := fifelse(median_TPM < 1, "late Cq or undetected", "detected")]
cc <- fread("data/CCLE_RNAseq_rsem_genes_tpm_20180929.txt.gz")
cc[, id := sub("\\..*$","",gene_id)]
lines <- c("A549_LUNG","NCIH1299_LUNG","NCIH1975_LUNG","NCIH358_LUNG")
ccs <- cc[id %in% sel$id, c("id", lines), with = FALSE]
setnames(ccs, lines, c("A549","H1299","H1975","H358"))
sel <- merge(sel, ccs, by = "id", all.x = TRUE)
sel[, cell_min := pmin(A549, H1299, H1975, H358, na.rm = TRUE)]
sel[, expected_cells := fifelse(is.na(cell_min), "not in CCLE",
                         fifelse(cell_min >= 2, "detected in all 4", "low/absent in >=1 line"))]
print(sel[, .(band, lncRNA, n_signatures, medTPM = round(median_TPM,3), frac_det = round(frac_detected,2),
              cell_min = round(cell_min,2), expected_cells, expected_tissue, role)])
fwrite(sel, file.path(out, "panel_final_TPM_bands.csv"))
cat("\nreserves (4th-5th in each band):\n")
for (b in unique(P$band)) { rr <- P[band == b][4:5]; cat(" ", b, ":", paste(rr$lncRNA, collapse=", "), "\n") }
