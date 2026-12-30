###############################################################################
##  CODE RELEASE COPY - Paper 1 (re-test of published LUAD lncRNA signatures)
##  Pipeline step 03 of 14  |  execute via:  Rscript release/run_all.R
##  CANONICAL SOURCE: lncRNA/03_TCGA_miR-135b_axis.R
##  INPUTS  : data/TCGA_LUAD_STAR_TP_NT_se.rds; tumor table; TCGA miRNA-seq (download)
##  OUTPUTS : results/03_miR135b/
##  CHANGED : this header and the PROJECT_ROOT path block only. No analysis
##            code, threshold or output filename was modified.
##  PATHS   : set PROJECT_ROOT (env var) or run from the repository root.
###############################################################################
###############################################################################
# Script 03 - Does the miR-135b arm hold up in TCGA-LUAD?
#
# Needs: Script 01 dataset + Script 02 tumor table (both in the data folder).
# Downloads: TCGA-LUAD miRNA-seq (BCGSC miRNA Profiling, ~560 small files).
#
# What this script does
#   1. miR-135b in tumor vs adjacent normal (paired + unpaired)
#   2. In matched tumors (same patient has RNA-seq + miRNA-seq):
#        miR-135b vs LINC-PINT and miR-135b vs KLF4, raw and purity-adjusted
#   3. Genome-wide: which genes are most negatively correlated with miR-135b
#        - if data/miR-135b-5p_targets.txt exists (one gene symbol per line,
#          e.g. your 80 miRTarBase targets), validated targets are flagged and
#          tested as a group
#   4. miR-135b and survival: KM (median split) + multivariable Cox
#
# miRNA level: precursor hsa-mir-135b (log2 RPM + 1). In TCGA miRNA-seq most
# hsa-mir-135b reads come from the 5p arm, so this is a good proxy for
# miR-135b-5p. Set RUN_MATURE <- TRUE to also quantify mature miR-135b-5p
# (MIMAT0000758) from isoform files (~700 MB extra download).
#
# Run time: download 15-60 min the first time, then ~5 min.
# HOW TO RUN: press Cmd+Shift+Enter (runs the whole file in order).
###############################################################################


#### STEP 0. Settings ##########################################################

## ---- PROJECT ROOT (patched for the code release) ---------------------------
## The original script hard-coded the author's private absolute path; that line
## has been replaced by the block below. Nothing else in the analysis changed.
## PROJECT_ROOT is read from the environment, or discovered by walking up from
## this script's own location until a folder containing data/ is found.
PROJECT_ROOT <- Sys.getenv("PROJECT_ROOT", unset = "")
if (!nzchar(PROJECT_ROOT)) {
  .args <- commandArgs(trailingOnly = FALSE)
  .file <- sub("^--file=", "", .args[grep("^--file=", .args)])
  PROJECT_ROOT <- if (length(.file)) dirname(normalizePath(.file[1], mustWork = FALSE)) else getwd()
}
if (!nzchar(PROJECT_ROOT) || !dir.exists(PROJECT_ROOT)) PROJECT_ROOT <- getwd()
PROJECT_ROOT <- normalizePath(PROJECT_ROOT, mustWork = FALSE)
while (!dir.exists(file.path(PROJECT_ROOT, "data")) && dirname(PROJECT_ROOT) != PROJECT_ROOT) {
  PROJECT_ROOT <- dirname(PROJECT_ROOT)
}
if (!dir.exists(file.path(PROJECT_ROOT, "data"))) {
  stop("Cannot find the repository root (a folder containing data/).\n",
       "Run from inside the repository, or set PROJECT_ROOT, e.g.\n",
       "  Sys.setenv(PROJECT_ROOT = '/full/path/to/MHENCR')   # in R\n",
       "  PROJECT_ROOT=/full/path/to/MHENCR Rscript release/run_all.R   # in a shell")
}
project_dir <- PROJECT_ROOT
search_root <- PROJECT_ROOT   # was the parent folder; bounded to the repo on purpose
RUN_MATURE  <- FALSE

locate <- function(fname) {
  all <- list.files(search_root, recursive = TRUE, full.names = TRUE)
  hit <- all[basename(all) == fname]
  if (length(hit) == 0) stop("Could not find ", fname, " inside ", search_root,
                             "\nRun Scripts 01 and 02 first.")
  hit[which.max(file.mtime(hit))]
}
se_name <- "TCGA_LUAD_STAR_TP_NT_se.rds"
if (!file.exists(file.path(project_dir, "data", se_name))) {
  project_dir <- dirname(dirname(locate(se_name)))
  message("Using project folder: ", project_dir)
}
setwd(project_dir)
if (!file.exists("data/TCGA_LUAD_tumor_clinical_expression.csv")) {
  stop("data/TCGA_LUAD_tumor_clinical_expression.csv not found. Run Script 02 first.")
}
out_dir <- "results/03_miR135b"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
options(timeout = 3600, stringsAsFactors = FALSE)


#### STEP 1. Packages ##########################################################

needed <- c("TCGAbiolinks", "SummarizedExperiment", "survival", "survminer",
            "ggplot2", "data.table")
missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing_pkgs, update = FALSE, ask = FALSE)
}
suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(survival)
  library(survminer)
  library(ggplot2)
})


#### STEP 2. Download and prepare miRNA-seq (skipped if already saved) #########

mi_file <- "data/TCGA_LUAD_miRNA_precursor_RPM.rds"
if (file.exists(mi_file)) {
  rpm <- readRDS(mi_file)
} else {
  q_mi <- GDCquery(project = "TCGA-LUAD",
                   data.category = "Transcriptome Profiling",
                   data.type = "miRNA Expression Quantification",
                   workflow.type = "BCGSC miRNA Profiling",
                   sample.type = c("Primary Tumor", "Solid Tissue Normal"))
  # If this stops with a network error, run the GDCdownload line again (it resumes)
  GDCdownload(q_mi, method = "api", directory = "data/GDCdata", files.per.chunk = 50)
  mi <- GDCprepare(q_mi, directory = "data/GDCdata")
  mi <- as.data.frame(mi)
  rpm_cols <- grep("^reads_per_million_miRNA_mapped_", colnames(mi), value = TRUE)
  rpm <- as.matrix(mi[, rpm_cols])
  rownames(rpm) <- mi[[1]]
  colnames(rpm) <- sub("^reads_per_million_miRNA_mapped_", "", rpm_cols)
  saveRDS(rpm, mi_file)
}
cat("miRNA matrix:", nrow(rpm), "precursors x", ncol(rpm), "samples\n")

mir_id <- "hsa-mir-135b"
if (!mir_id %in% rownames(rpm)) stop(mir_id, " not found in the miRNA data.")

mi_samples <- data.frame(barcode = colnames(rpm),
                         patient = substr(colnames(rpm), 1, 12),
                         code    = substr(colnames(rpm), 14, 15))
mi_samples$group <- ifelse(mi_samples$code == "01", "Tumor",
                    ifelse(mi_samples$code == "11", "Normal", NA))
mi_samples <- mi_samples[!is.na(mi_samples$group), ]
mi_samples <- mi_samples[order(mi_samples$barcode), ]
mi_samples <- mi_samples[!duplicated(paste(mi_samples$patient, mi_samples$group)), ]
mi_samples$mir135b <- log2(as.numeric(rpm[mir_id, mi_samples$barcode]) + 1)


#### STEP 2b (optional). Mature miR-135b-5p from isoform files #################

if (RUN_MATURE) {
  mat_file <- "data/TCGA_LUAD_miR-135b-5p_mature_RPM.rds"
  if (file.exists(mat_file)) {
    mature <- readRDS(mat_file)
  } else {
    q_iso <- GDCquery(project = "TCGA-LUAD",
                      data.category = "Transcriptome Profiling",
                      data.type = "Isoform Expression Quantification",
                      workflow.type = "BCGSC miRNA Profiling",
                      sample.type = c("Primary Tumor", "Solid Tissue Normal"))
    GDCdownload(q_iso, method = "api", directory = "data/GDCdata", files.per.chunk = 50)
    res   <- getResults(q_iso)
    all_f <- list.files("data/GDCdata", recursive = TRUE, full.names = TRUE)
    paths <- all_f[match(res$file_name, basename(all_f))]
    mature <- vapply(seq_along(paths), function(i) {
      if (is.na(paths[i])) return(NA_real_)
      x <- data.table::fread(paths[i], showProgress = FALSE)
      sum(x$reads_per_million_miRNA_mapped[grepl("MIMAT0000758", x$miRNA_region)])
    }, numeric(1))
    names(mature) <- res$cases
    saveRDS(mature, mat_file)
  }
  mi_samples$mir135b_5p_mature <- log2(as.numeric(mature[mi_samples$barcode]) + 1)
}


#### STEP 3. miR-135b tumor vs normal ##########################################

cols <- c(Normal = "#4C72B0", Tumor = "#C44E52")
pp <- intersect(mi_samples$patient[mi_samples$group == "Tumor"],
                mi_samples$patient[mi_samples$group == "Normal"])
tv <- setNames(mi_samples$mir135b[mi_samples$group == "Tumor"],  mi_samples$patient[mi_samples$group == "Tumor"])[pp]
nv <- setNames(mi_samples$mir135b[mi_samples$group == "Normal"], mi_samples$patient[mi_samples$group == "Normal"])[pp]
p_pair  <- wilcox.test(tv, nv, paired = TRUE, exact = FALSE)$p.value
p_unp   <- wilcox.test(mir135b ~ group, data = mi_samples, exact = FALSE)$p.value
de_tab  <- data.frame(miRNA = mir_id, n_pairs = length(pp),
                      median_normal = median(nv), median_tumor = median(tv),
                      median_paired_log2_diff = median(tv - nv),
                      pairs_higher_in_tumor = sum(tv > nv), paired_wilcoxon_p = p_pair,
                      n_tumor_all = sum(mi_samples$group == "Tumor"),
                      n_normal_all = sum(mi_samples$group == "Normal"), unpaired_wilcoxon_p = p_unp)
write.csv(de_tab, file.path(out_dir, "miR-135b_tumor_vs_normal.csv"), row.names = FALSE)

pd <- mi_samples[mi_samples$patient %in% pp, ]
pd$group <- factor(pd$group, levels = c("Normal", "Tumor"))
p1 <- ggplot(pd, aes(group, mir135b)) +
  geom_line(aes(group = patient), colour = "grey75", linewidth = 0.3) +
  geom_boxplot(aes(fill = group), width = 0.35, alpha = 0.35, outlier.shape = NA) +
  geom_point(aes(colour = group), size = 1.6) +
  scale_colour_manual(values = cols) + scale_fill_manual(values = cols) +
  labs(title = "miR-135b, TCGA-LUAD paired samples",
       subtitle = sprintf("n = %d pairs | paired Wilcoxon p = %s\nhigher in tumor in %d of %d pairs",
                          length(pp), formatC(p_pair, format = "e", digits = 2), sum(tv > nv), length(pp)),
       x = NULL, y = "log2(RPM + 1)") +
  theme_classic(base_size = 12) + theme(legend.position = "none")
ggsave(file.path(out_dir, "miR-135b_paired.pdf"), p1, width = 4.5, height = 5)
ggsave(file.path(out_dir, "miR-135b_paired.png"), p1, width = 4.5, height = 5, dpi = 300)


#### STEP 4. Matched tumors: miR-135b vs LINC-PINT and KLF4 #####################

tum <- read.csv("data/TCGA_LUAD_tumor_clinical_expression.csv")
tum$sex     <- factor(tum$sex, levels = c("female", "male"))
tum$stage2  <- factor(tum$stage2, levels = c("I-II", "III-IV"))
tum$smoking <- factor(tum$smoking, levels = c("never", "ever"))

mt <- mi_samples[mi_samples$group == "Tumor", ]
tum$mir135b <- mt$mir135b[match(tum$patient, mt$patient)]
if (RUN_MATURE) tum$mir135b_5p_mature <- mt$mir135b_5p_mature[match(tum$patient, mt$patient)]
tm <- tum[!is.na(tum$mir135b), ]
cat("Tumors with both RNA-seq and miRNA-seq:", nrow(tm), "\n")

partial_spearman <- function(x, y, z) {
  ok <- complete.cases(x, y, z); n <- sum(ok)
  ex <- resid(lm(rank(x[ok]) ~ rank(z[ok])))
  ey <- resid(lm(rank(y[ok]) ~ rank(z[ok])))
  r  <- cor(ex, ey)
  c(rho = r, p = 2 * pt(-abs(r * sqrt((n - 3) / (1 - r^2))), n - 3), n = n)
}
cor_row <- function(a, b, label) {
  raw <- cor.test(tm[[a]], tm[[b]], method = "spearman", exact = FALSE)
  adj <- partial_spearman(tm[[a]], tm[[b]], tm$purity)
  data.frame(comparison = label, n = sum(complete.cases(tm[[a]], tm[[b]])),
             rho_raw = unname(raw$estimate), p_raw = raw$p.value,
             rho_purity_adjusted = unname(adj["rho"]), p_purity_adjusted = unname(adj["p"]))
}
mir_cols <- c("mir135b", if (RUN_MATURE) "mir135b_5p_mature")
cor_tab <- do.call(rbind, unlist(lapply(mir_cols, function(m) list(
  cor_row(m, "LINC_PINT", paste(m, "vs LINC-PINT")),
  cor_row(m, "KLF4",      paste(m, "vs KLF4")),
  cor_row(m, "purity",    paste(m, "vs tumor purity")))), recursive = FALSE))
write.csv(cor_tab, file.path(out_dir, "Correlations_miR-135b_LINC-PINT_KLF4.csv"), row.names = FALSE)

for (g in c("LINC_PINT", "KLF4")) {
  r <- cor_tab[cor_tab$comparison == paste("mir135b vs", sub("_", "-", g)), ]
  ps <- ggplot(tm, aes(mir135b, .data[[g]])) +
    geom_point(alpha = 0.5, size = 1.2, colour = "#4C72B0") +
    geom_smooth(method = "lm", colour = "#C44E52") +
    labs(title = paste("miR-135b vs", sub("_", "-", g), "in TCGA-LUAD tumors"),
         subtitle = sprintf("Spearman rho = %.2f (p = %s); purity-adjusted rho = %.2f",
                            r$rho_raw, formatC(r$p_raw, format = "e", digits = 1), r$rho_purity_adjusted),
         x = "miR-135b log2(RPM + 1)", y = paste(sub("_", "-", g), "log2(TPM + 1)")) +
    theme_classic(base_size = 11)
  ggsave(file.path(out_dir, paste0("Scatter_miR-135b_vs_", g, ".png")), ps, width = 5.5, height = 5, dpi = 300)
  ggsave(file.path(out_dir, paste0("Scatter_miR-135b_vs_", g, ".pdf")), ps, width = 5.5, height = 5)
}


#### STEP 5. Genome-wide: genes most negatively correlated with miR-135b #######

se  <- readRDS(file.path("data", se_name))
tpm <- assay(se, "tpm_unstrand")[, tm$col_index]
gn  <- as.character(rowData(se)$gene_name)
gt  <- if ("gene_type" %in% colnames(rowData(se))) as.character(rowData(se)$gene_type) else NA
keep <- apply(tpm, 1, median) >= 1                     # expressed genes only
expr <- log2(tpm[keep, ] + 1)

rho <- as.numeric(cor(t(expr), rank(tm$mir135b), method = "spearman"))
n   <- nrow(tm)
pv  <- 2 * pt(-abs(rho * sqrt((n - 2) / (1 - rho^2))), n - 2)
gw  <- data.frame(gene_id = rownames(expr), gene_name = gn[keep], gene_type = gt[keep],
                  rho_with_mir135b = rho, p = pv, fdr = p.adjust(pv, "BH"))
gw  <- gw[order(gw$rho_with_mir135b), ]

target_file <- "data/miR-135b-5p_targets.txt"
target_test <- NULL
if (file.exists(target_file)) {
  targets <- unique(trimws(readLines(target_file)))
  targets <- targets[targets != ""]
  gw$validated_target <- gw$gene_name %in% targets
  wt <- wilcox.test(gw$rho_with_mir135b[gw$validated_target],
                    gw$rho_with_mir135b[!gw$validated_target], exact = FALSE)
  target_test <- data.frame(n_targets_expressed = sum(gw$validated_target),
                            median_rho_targets = median(gw$rho_with_mir135b[gw$validated_target]),
                            median_rho_other_genes = median(gw$rho_with_mir135b[!gw$validated_target]),
                            wilcoxon_p = wt$p.value)
  write.csv(gw[gw$validated_target, ], file.path(out_dir, "miR-135b_validated_targets_correlation.csv"),
            row.names = FALSE)
  write.csv(target_test, file.path(out_dir, "miR-135b_targets_group_test.csv"), row.names = FALSE)
}
write.csv(gw, file.path(out_dir, "miR-135b_genome_wide_correlation.csv"), row.names = FALSE)


#### STEP 6. miR-135b and survival ##############################################

km_cols <- c("#C44E52", "#4C72B0")
run_km <- function(d, var, endpoint, label) {
  tcol <- paste0(endpoint, "_months")
  d <- d[!is.na(d[[endpoint]]) & !is.na(d[[tcol]]) & d[[tcol]] > 0 & !is.na(d[[var]]), ]
  if (nrow(d) < 30 || sum(d[[endpoint]]) < 10) return(NULL)
  dd <- data.frame(time = d[[tcol]], event = d[[endpoint]],
                   group = factor(ifelse(d[[var]] > median(d[[var]]), "High", "Low"),
                                  levels = c("Low", "High")))
  fit <- surv_fit(Surv(time, event) ~ group, data = dd)
  hr  <- summary(coxph(Surv(time, event) ~ group, data = dd))$conf.int[1, c(1, 3, 4)]
  lr  <- 1 - pchisq(survdiff(Surv(time, event) ~ group, data = dd)$chisq, 1)
  p <- ggsurvplot(fit, data = dd, pval = TRUE, risk.table = TRUE, palette = km_cols,
                  legend.labs = c("Low", "High"), legend.title = "miR-135b",
                  xlab = "Time (months)", ylab = paste(endpoint, "probability"),
                  title = sprintf("miR-135b, %s (%s)", endpoint, label),
                  subtitle = sprintf("High vs Low: HR %.2f (95%% CI %.2f-%.2f), n = %d",
                                     hr[1], hr[2], hr[3], nrow(dd)),
                  ggtheme = theme_classic(base_size = 12), risk.table.height = 0.25)
  stem <- file.path(out_dir, paste0("KM_", var, "_", endpoint, "_", gsub("[^A-Za-z0-9]", "", label)))
  png(paste0(stem, ".png"), width = 6, height = 6.5, units = "in", res = 300); print(p); dev.off()
  pdf(paste0(stem, ".pdf"), width = 6, height = 6.5, onefile = FALSE); print(p); dev.off()
  data.frame(variable = var, endpoint = endpoint, cohort = label, n = nrow(dd), events = sum(dd$event),
             HR_high_vs_low = hr[1], lower95 = hr[2], upper95 = hr[3], logrank_p = lr)
}
km_tab <- do.call(rbind, list(run_km(tm, "mir135b", "OS", "all stages"),
                              run_km(tm, "mir135b", "PFI", "all stages"),
                              run_km(tm[tm$stage2 %in% "I-II", ], "mir135b", "OS", "stage I-II"),
                              run_km(tm[tm$stage2 %in% "I-II", ], "mir135b", "PFI", "stage I-II")))
write.csv(km_tab, file.path(out_dir, "KM_miR-135b.csv"), row.names = FALSE)

use_smoking <- mean(!is.na(tm$smoking)) >= 0.7
cox_tab <- list()
for (e in c("OS", "PFI")) {
  tcol <- paste0(e, "_months")
  d <- tm[!is.na(tm[[e]]) & !is.na(tm[[tcol]]) & tm[[tcol]] > 0, ]
  if (nrow(d) < 30) next
  d$time <- d[[tcol]]; d$event <- d[[e]]
  d$mir135b_per_SD <- as.numeric(scale(d$mir135b))
  d$age_per_10y    <- d$age / 10
  d$purity_per_0.1 <- d$purity * 10
  adj_all <- c("age_per_10y", "sex", "stage2", if (use_smoking) "smoking", "purity_per_0.1")
  adj     <- adj_all[vapply(adj_all, function(v) mean(!is.na(d[[v]])) >= 0.5, logical(1))]
  for (f in list(univariable = "Surv(time, event) ~ mir135b_per_SD",
                 multivariable = paste("Surv(time, event) ~", paste(c("mir135b_per_SD", adj), collapse = " + ")))) {
    s <- summary(coxph(as.formula(f), data = d))
    cox_tab[[length(cox_tab) + 1]] <- data.frame(
      endpoint = e, model = ifelse(grepl("\\+", f), "multivariable", "univariable"),
      term = rownames(s$conf.int), HR = s$conf.int[, 1], lower95 = s$conf.int[, 3],
      upper95 = s$conf.int[, 4], p = s$coefficients[, 5], n = s$n, events = s$nevent, row.names = NULL)
  }
}
cox_tab <- do.call(rbind, cox_tab)
write.csv(cox_tab, file.path(out_dir, "Cox_miR-135b.csv"), row.names = FALSE)


#### STEP 7. Key results #######################################################

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("\n================ KEY RESULTS (Script 03) ================\n")
cat("\n-- miR-135b tumor vs normal --\n");          print(de_tab, digits = 3, row.names = FALSE)
cat("\n-- Correlations in matched tumors --\n");     print(cor_tab, digits = 3, row.names = FALSE)
cat("\n-- 15 genes most NEGATIVELY correlated with miR-135b --\n")
print(head(gw[, c("gene_name", "gene_type", "rho_with_mir135b", "fdr")], 15), digits = 3, row.names = FALSE)
cat("\nKLF4 rank among", nrow(gw), "expressed genes (1 = most negative):",
    which(gw$gene_name == "KLF4"), "\n")
if (!is.null(target_test)) { cat("\n-- Validated targets vs other genes --\n"); print(target_test, digits = 3) }
cat("\n-- KM, median split --\n");                 print(km_tab, digits = 3, row.names = FALSE)
cat("\n-- Cox, miR-135b per SD --\n")
print(cox_tab[cox_tab$term == "mir135b_per_SD", ], digits = 3, row.names = FALSE)
cat("\nAll outputs are in:", file.path(getwd(), out_dir), "\n")
