
suppressPackageStartupMessages({library(SummarizedExperiment); library(data.table); library(survival)})
setwd("/Users/apple/Desktop/DSH/MHENCR")
# LUAD
se <- readRDS("data/TCGA_LUAD_STAR_TP_NT_se.rds")
nm <- as.character(as.data.frame(rowData(se))$gene_name)
tpm <- assay(se, "tpm_unstrand"); rownames(tpm) <- nm
tpm <- tpm[!duplicated(rownames(tpm)), , drop = FALSE]
tum <- read.csv("data/TCGA_LUAD_tumor_clinical_expression.csv")
lu <- data.table(barcode = colnames(tpm)[tum$col_index],
                 t = as.numeric(tum$OS_months), e = as.numeric(tum$OS),
                 tpm = as.numeric(tpm["MHENCR", tum$col_index]), hist = "LUAD")
lu <- lu[is.finite(t) & t > 0 & is.finite(e)]
# LUSC
ls2 <- fread("results/15_lusc/lusc_mhencr_analysis.csv")
ls2 <- ls2[, .(barcode = case_id, t, e, tpm, hist = "LUSC")]
both <- rbind(lu, ls2, fill = TRUE)
both[, x := log2(tpm + 1)]
cat("LUAD:", nrow(lu), "deaths", sum(lu$e==1), " median TPM", round(median(lu$tpm),2), "\n")
cat("LUSC:", nrow(ls2), "deaths", sum(ls2$e==1), " median TPM", round(median(ls2$tpm, na.rm=TRUE),2), "\n")
cat("\neach cohort, per SD:\n")
for (h in c("LUAD","LUSC")) {
  s <- both[hist == h]
  cf <- summary(coxph(Surv(t,e) ~ scale(x), data = s))$coefficients
  cat(sprintf("  %s: HR %.3f (%.3f-%.3f), p = %.4f, events %d\n", h, exp(cf[1,1]),
      exp(cf[1,1]-1.96*cf[1,3]), exp(cf[1,1]+1.96*cf[1,3]), cf[1,5], sum(s$e)))
}
both[, hist := factor(hist, levels = c("LUAD","LUSC"))]
fit <- coxph(Surv(t,e) ~ scale(x) * hist, data = both)
cf <- summary(fit)$coefficients
cat("\ninteraction test (difference in effect between histologies):\n")
print(round(cf, 4))
cat(sprintf("\nLR test for interaction p = %.4f\n", anova(fit)[["Pr(>|Chi|)"]][3]))
cat(sprintf("MHENCR expression: LUAD median %.2f TPM vs LUSC %.2f TPM (Wilcoxon p = %s)\n",
    median(both$tpm[both$hist=="LUAD"]), median(both$tpm[both$hist=="LUSC"], na.rm=TRUE),
    format.pval(wilcox.test(tpm ~ hist, data = both)$p.value, digits = 3)))
fwrite(both, "results/15_lusc/LUAD_vs_LUSC_combined.csv")
