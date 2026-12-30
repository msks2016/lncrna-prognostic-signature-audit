
suppressPackageStartupMessages({library(data.table)})
setwd("/Users/apple/Desktop/DSH/MHENCR"); out <- "results/10_published_signatures"
R <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv")
ccle <- fread("data/CCLE_RNAseq_rsem_genes_tpm_20180929.txt.gz")
ccle[, id := sub("\\..*$","",gene_id)]
lung <- grep("_LUNG$", names(ccle), value = TRUE)
cc <- ccle[, c("id", lung), with = FALSE][!duplicated(id)]
m <- merge(R[frac_detected == 0 & !is.na(id) & id != "",
             .(lncRNA, ensembl_id = id, n_signatures, median_TPM, frac_detected)], cc,
           by.x = "ensembl_id", by.y = "id", all.x = TRUE)
m[, ccle_lung_median := apply(.SD, 1, function(v) if (all(is.na(v))) NA_real_ else median(v, na.rm = TRUE)), .SDcols = lung]
m[, ccle_lung_max := apply(.SD, 1, function(v) if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE)), .SDcols = lung]
m[, tcga_detected := 0L]
m[, artefact := fifelse(!is.na(ccle_lung_median) & ccle_lung_median > 1,
                        "likely quantification/annotation artefact",
                fifelse(is.na(ccle_lung_median), "cannot adjudicate (no CCLE probe)",
                        "consistent with genuine absence"))]
m[lncRNA == "LINC00941", c("artefact","corrected_id","corrected_tcga_median_TPM","note") := list(
   "confirmed annotation split",
   "ENSG00000285517 (named AC010198.2 in GENCODE v36; same Havana gene OTTHUMG00169309)",
   20.0,
   "reads quantified under the second model; detected in 595/599 tumours")]
setorder(m, -n_signatures)
fwrite(m, file.path(out, "11_identifier_audit.csv"))
cat("identifier audit rows:", nrow(m), "| material:", sum(m$artefact == "likely quantification/annotation artefact"), "\n")

Rall <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv")
res6 <- fread("results/06_meta_screen/three_cohort_meta_all_lncRNAs.csv"); res6 <- res6[!duplicated(res6$gene_name)]
Rall <- merge(Rall, res6[, .(lncRNA = gene_name, rep06 = replicated, TCGA_multi_p2 = TCGA_multi_p)], by = "lncRNA", all.x = TRUE)
Rall[, ruleA_stated := rep06 %in% TRUE]
Rall[, ruleA_10B := rule_A_strict %in% TRUE]
fwrite(Rall[, .(lncRNA, ensembl_id = id, n_signatures, median_TPM, frac_detected, meta_p,
                TCGA_p, TCGA_multi_p = TCGA_multi_p2, ruleA_stated, ruleA_10B, rule_B_moderate, rule_C_lenient)],
       file.path(out, "11_ruleA_corrected.csv"))
cat("rule A file rows:", nrow(Rall), "| stated:", sum(Rall$ruleA_stated), "| implemented:", sum(Rall$ruleA_10B), "\n")
cat("rows with no Ensembl ID:", sum(is.na(Rall$id) | Rall$id == ""), "\n")

se_of <- function(hr, p) abs(log(hr)) / qnorm(1 - p/2)
ehr <- ep <- rep(NA_real_, nrow(Rall))
for (i in seq_len(nrow(Rall))) {
  b <- c(log(Rall$CPTAC_HR[i]), log(Rall$GEO_HR[i]))
  s <- c(se_of(Rall$CPTAC_HR[i], Rall$CPTAC_p[i]), se_of(Rall$GEO_HR[i], Rall$GEO_p[i]))
  ok <- is.finite(b) & is.finite(s) & s > 0; if (sum(ok) < 2) next
  w <- 1/s[ok]^2; bf <- sum(w*b[ok])/sum(w); sf <- sqrt(1/sum(w))
  ehr[i] <- exp(bf); ep[i] <- 2*pnorm(-abs(bf/sf))
}
ext <- data.table(lncRNA = Rall$lncRNA, ensembl_id = Rall$id, status_10B = Rall$status_10B,
                  n_signatures = Rall$n_signatures, TCGA_HR = Rall$TCGA_HR, TCGA_p = Rall$TCGA_p,
                  CPTAC_p = Rall$CPTAC_p, GEO_p = Rall$GEO_p, meta_p = Rall$meta_p,
                  ext_only_HR = ehr, ext_only_p = ep)
fwrite(ext, file.path(out, "11_external_only_meta.csv"))
cat("external-only rows:", nrow(ext), "| poolable:", sum(!is.na(ext$ext_only_p)), "\n")

low <- Rall[median_TPM < 1 & rule_C_lenient %in% TRUE]
cat("low-expressed rule-C replicators:", nrow(low), "| clean among them:", sum(low$ruleA_stated, na.rm=TRUE), "\n")
cat("replicated genome-wide:", sum(res6$replicated %in% TRUE), "| published:", sum(Rall$ruleA_stated),
    "| never published:", sum(res6$replicated %in% TRUE) - sum(Rall$ruleA_stated), "\n")
