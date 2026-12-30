###############################################################################
##  CODE RELEASE COPY - Paper 1 (re-test of published LUAD lncRNA signatures)
##  Pipeline step 04 of 14  |  execute via:  Rscript release/run_all.R
##  CANONICAL SOURCE: lncRNA/04_TCGA_lncRNA_rescreen.R
##  INPUTS  : data/TCGA_LUAD_STAR_TP_NT_se.rds; tumor table; optional results/03_miR135b/
##  OUTPUTS : results/04_lncRNA_rescreen/lncRNA_rescreen_shortlist.csv
##  CHANGED : this header and the PROJECT_ROOT path block only. No analysis
##            code, threshold or output filename was modified.
##  PATHS   : set PROJECT_ROOT (env var) or run from the repository root.
###############################################################################
###############################################################################
# Script 04 - Rigorous re-screen of lncRNA candidates in TCGA-LUAD
#
# Repeats the original "223 lncRNA" selection, but with the corrected inputs:
#   paired tumor-vs-normal DESeq2 (TCGA normals, no GTEx)  -> from Script 01
#   survival with PFI + OS, multivariable Cox incl. purity  -> clinical from Script 02
#
# Filters (all thresholds are in STEP 0 and can be changed):
#   F1 expressed:      median TPM in tumors >= MIN_TPM (detectable by qRT-PCR)
#   F2 differential:   paired DESeq2 padj < 0.05 and |log2FC| >= MIN_LFC
#   F3 prognostic:     univariable Cox (continuous) FDR < 0.10 for OS or PFI
#   F4 independent:    multivariable Cox (age, sex, stage, purity [+smoking]) p < 0.05
#   F5 concordant:     down in tumor + protective (HR < 1), or up + risk (HR > 1)
#   Tier 1 = F1-F5 AND median-split KM p < 0.05 (robust to cutpoint)
#   Tier 2 = F1-F5 only
#
# Optional extras (used if available):
#   - correlation with miR-135b (if Script 03 has been run)
#   - correlation with KLF4
#   - PubMed hit counts for novelty (needs internet; package rentrez)
#
# Run time: ~5-15 minutes. No large downloads.
# HOW TO RUN: press Cmd+Shift+Enter.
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

MIN_TPM      <- 1      # F1
MIN_LFC      <- 1      # F2 (2-fold)
COX_FDR      <- 0.10   # F3
RUN_PUBMED   <- TRUE   # novelty counts for Tier 1-2 candidates (skipped if offline)

locate <- function(fname) {
  all <- list.files(search_root, recursive = TRUE, full.names = TRUE)
  hit <- all[basename(all) == fname]
  if (length(hit) == 0) stop("Could not find ", fname, " inside ", search_root)
  hit[which.max(file.mtime(hit))]
}
se_name <- "TCGA_LUAD_STAR_TP_NT_se.rds"
if (!file.exists(file.path(project_dir, "data", se_name))) {
  project_dir <- dirname(dirname(locate(se_name)))
  message("Using project folder: ", project_dir)
}
setwd(project_dir)
de_file <- "results/01_paired/DESeq2_paired_tumor_vs_normal_all_genes.csv"
if (!file.exists(de_file)) de_file <- locate("DESeq2_paired_tumor_vs_normal_all_genes.csv")
if (!file.exists("data/TCGA_LUAD_tumor_clinical_expression.csv")) stop("Run Script 02 first.")
out_dir <- "results/04_lncRNA_rescreen"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
options(stringsAsFactors = FALSE)


#### STEP 1. Packages ##########################################################

needed <- c("SummarizedExperiment", "survival", "ggplot2", if (RUN_PUBMED) "rentrez")
missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing_pkgs, update = FALSE, ask = FALSE)
}
suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(survival)
  library(ggplot2)
})


#### STEP 2. Load data and define the lncRNA universe ##########################

se  <- readRDS(file.path("data", se_name))
rd  <- as.data.frame(rowData(se))
if (!"gene_type" %in% colnames(rd)) stop("rowData has no gene_type column; send this message to Claude.")

tum <- read.csv("data/TCGA_LUAD_tumor_clinical_expression.csv")
tum$sex     <- factor(tum$sex, levels = c("female", "male"))
tum$stage2  <- factor(tum$stage2, levels = c("I-II", "III-IV"))
tum$smoking <- factor(tum$smoking, levels = c("never", "ever"))

de  <- read.csv(de_file)
tpm <- assay(se, "tpm_unstrand")[, tum$col_index]

lnc <- data.frame(gene_id = rownames(se), gene_name = as.character(rd$gene_name),
                  gene_type = as.character(rd$gene_type))
lnc <- lnc[lnc$gene_type == "lncRNA", ]
lnc$median_TPM_tumor <- apply(tpm[lnc$gene_id, , drop = FALSE], 1, median)
lnc <- merge(lnc, de[, c("gene_id", "log2FoldChange", "padj")], by = "gene_id", all.x = TRUE)
names(lnc)[names(lnc) == "log2FoldChange"] <- "paired_log2FC"
names(lnc)[names(lnc) == "padj"]           <- "paired_padj"

lnc$F1_expressed   <- lnc$median_TPM_tumor >= MIN_TPM
lnc$F2_DE          <- !is.na(lnc$paired_padj) & lnc$paired_padj < 0.05 & abs(lnc$paired_log2FC) >= MIN_LFC
cand <- lnc[lnc$F1_expressed & lnc$F2_DE, ]

cat("\nlncRNAs in GENCODE v36:", nrow(lnc),
    "\nF1 expressed (median TPM >=", MIN_TPM, "):", sum(lnc$F1_expressed),
    "\nF1 + F2 paired DE (padj < 0.05, |log2FC| >=", MIN_LFC, "):", nrow(cand),
    "  [down:", sum(cand$paired_log2FC < 0), "| up:", sum(cand$paired_log2FC > 0), "]\n")
if (nrow(cand) == 0) stop("No candidates passed F1-F2. Try MIN_LFC <- 0.58 (1.5-fold).")


#### STEP 3. Survival models for every candidate ###############################

use_smoking <- mean(!is.na(tum$smoking)) >= 0.7
adj_all <- c("age_per_10y", "sex", "stage2", if (use_smoking) "smoking", "purity_per_0.1")
tum$age_per_10y    <- tum$age / 10
tum$purity_per_0.1 <- tum$purity * 10
adj <- adj_all[vapply(adj_all, function(v) mean(!is.na(tum[[v]])) >= 0.5, logical(1))]
cat("Multivariable adjustment:", paste(adj, collapse = ", "), "\n")

surv_stats <- function(x, endpoint) {
  tcol <- paste0(endpoint, "_months")
  ok <- !is.na(tum[[endpoint]]) & !is.na(tum[[tcol]]) & tum[[tcol]] > 0 & !is.na(x)
  d  <- tum[ok, ]
  d$time <- d[[tcol]]; d$event <- d[[endpoint]]
  d$z    <- as.numeric(scale(x[ok]))
  d$hi   <- as.numeric(x[ok] > median(x[ok]))
  out <- c(uni_HR = NA, uni_p = NA, multi_HR = NA, multi_p = NA, km_HR = NA, km_p = NA)
  try({
    u <- summary(coxph(Surv(time, event) ~ z, data = d))
    out[c("uni_HR", "uni_p")] <- c(u$conf.int[1, 1], u$coefficients[1, 5])
    m <- summary(coxph(as.formula(paste("Surv(time, event) ~", paste(c("z", adj), collapse = " + "))), data = d))
    out[c("multi_HR", "multi_p")] <- c(m$conf.int["z", 1], m$coefficients["z", 5])
    k <- summary(coxph(Surv(time, event) ~ hi, data = d))
    out["km_HR"] <- k$conf.int[1, 1]
    out["km_p"]  <- 1 - pchisq(survdiff(Surv(time, event) ~ hi, data = d)$chisq, 1)
  }, silent = TRUE)
  out
}

message("Running survival models for ", nrow(cand), " candidates ...")
for (e in c("OS", "PFI")) {
  res <- t(vapply(cand$gene_id, function(g) surv_stats(log2(tpm[g, ] + 1), e), numeric(6)))
  colnames(res) <- paste0(e, "_", colnames(res))
  cand <- cbind(cand, res)
  cand[[paste0(e, "_uni_fdr")]] <- p.adjust(cand[[paste0(e, "_uni_p")]], "BH")
}


#### STEP 4. Apply filters F3-F5 and assign tiers ##############################

concord <- function(lfc, hr) (lfc < 0 & hr < 1) | (lfc > 0 & hr > 1)

ep_pass <- function(e) {
  f3 <- !is.na(cand[[paste0(e, "_uni_fdr")]]) & cand[[paste0(e, "_uni_fdr")]] < COX_FDR
  f4 <- !is.na(cand[[paste0(e, "_multi_p")]]) & cand[[paste0(e, "_multi_p")]] < 0.05
  f5 <- !is.na(cand[[paste0(e, "_multi_HR")]]) & concord(cand$paired_log2FC, cand[[paste0(e, "_multi_HR")]])
  km <- !is.na(cand[[paste0(e, "_km_p")]]) & cand[[paste0(e, "_km_p")]] < 0.05 &
        concord(cand$paired_log2FC, cand[[paste0(e, "_km_HR")]])
  list(core = (f3 & f4 & f5) %in% TRUE, km = km %in% TRUE)
}
os <- ep_pass("OS"); pfi <- ep_pass("PFI")
cand$pass_OS  <- os$core
cand$pass_PFI <- pfi$core
cand$tier <- ifelse((os$core & os$km) | (pfi$core & pfi$km), "Tier 1",
             ifelse(os$core | pfi$core, "Tier 2", ""))


#### STEP 5. Optional: correlation with KLF4 and miR-135b ######################

klf4_id <- rownames(se)[which(rd$gene_name == "KLF4")[1]]
klf4    <- log2(tpm[klf4_id, ] + 1)
cand$rho_KLF4 <- vapply(cand$gene_id, function(g)
  cor(log2(tpm[g, ] + 1), klf4, method = "spearman"), numeric(1))

mi_file <- "data/TCGA_LUAD_miRNA_precursor_RPM.rds"
if (file.exists(mi_file)) {
  rpm <- readRDS(mi_file)
  mt  <- colnames(rpm)[substr(colnames(rpm), 14, 15) == "01"]
  mt  <- mt[!duplicated(substr(mt, 1, 12))]
  mir <- log2(as.numeric(rpm["hsa-mir-135b", mt]) + 1)[match(tum$patient, substr(mt, 1, 12))]
  cand$rho_mir135b <- vapply(cand$gene_id, function(g)
    suppressWarnings(cor(log2(tpm[g, ] + 1), mir, method = "spearman", use = "complete.obs")), numeric(1))
} else {
  message("miRNA data not found (run Script 03 first) - miR-135b correlation skipped.")
}


#### STEP 6. Optional: PubMed counts for shortlisted candidates ################

short <- cand$tier != ""
if (RUN_PUBMED && any(short) && requireNamespace("rentrez", quietly = TRUE)) {
  message("Counting PubMed papers for ", sum(short), " shortlisted lncRNAs ...")
  pm <- function(term) tryCatch(rentrez::entrez_search("pubmed", term, retmax = 0)$count,
                                error = function(e) NA)
  cand$pubmed_any <- NA; cand$pubmed_lung <- NA
  for (i in which(short)) {
    g <- cand$gene_name[i]
    cand$pubmed_any[i]  <- pm(sprintf('"%s"[tiab]', g)); Sys.sleep(0.4)
    cand$pubmed_lung[i] <- pm(sprintf('"%s"[tiab] AND (lung[tiab] OR NSCLC[tiab] OR LUAD[tiab])', g)); Sys.sleep(0.4)
  }
}


#### STEP 7. Save, rank and plot ###############################################

cand$best_multi_p <- pmin(cand$OS_multi_p, cand$PFI_multi_p, na.rm = TRUE)
cand <- cand[order(cand$tier == "", cand$tier, cand$best_multi_p), ]
write.csv(cand, file.path(out_dir, "lncRNA_rescreen_all_candidates.csv"), row.names = FALSE)
write.csv(cand[cand$tier != "", ], file.path(out_dir, "lncRNA_rescreen_shortlist.csv"), row.names = FALSE)

# Where does LINC-PINT fall?
pint <- lnc[lnc$gene_name == "LINC-PINT", c("gene_name", "median_TPM_tumor", "paired_log2FC", "paired_padj",
                                             "F1_expressed", "F2_DE")]

pd <- cand
pd$label <- ifelse(pd$tier != "", pd$gene_name, NA)
pd$tier_plot <- ifelse(pd$tier == "", "not shortlisted", pd$tier)
p <- ggplot(pd, aes(paired_log2FC, OS_multi_HR, colour = tier_plot)) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey50") +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_point(alpha = 0.7, size = 1.6) +
  geom_text(aes(label = label), size = 2.6, vjust = -0.8, show.legend = FALSE, na.rm = TRUE) +
  scale_y_log10() +
  scale_colour_manual(values = c("Tier 1" = "#C44E52", "Tier 2" = "#DD8452", "not shortlisted" = "grey70")) +
  labs(title = "lncRNA re-screen, TCGA-LUAD",
       subtitle = sprintf("%d expressed, paired-DE lncRNAs; %d Tier 1, %d Tier 2",
                          nrow(pd), sum(pd$tier == "Tier 1"), sum(pd$tier == "Tier 2")),
       x = "Paired DESeq2 log2FC (tumor vs normal)", y = "Multivariable OS hazard ratio per SD (log)",
       colour = NULL) +
  theme_classic(base_size = 11)
ggsave(file.path(out_dir, "lncRNA_rescreen_overview.png"), p, width = 7, height = 5.5, dpi = 300)
ggsave(file.path(out_dir, "lncRNA_rescreen_overview.pdf"), p, width = 7, height = 5.5)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

cat("\n================ KEY RESULTS (Script 04) ================\n")
cat("Candidates tested (F1 + F2):", nrow(cand),
    "| Tier 1:", sum(cand$tier == "Tier 1"), "| Tier 2:", sum(cand$tier == "Tier 2"), "\n")
show <- intersect(c("gene_name", "tier", "median_TPM_tumor", "paired_log2FC", "paired_padj",
                    "OS_multi_HR", "OS_multi_p", "OS_km_p", "PFI_multi_HR", "PFI_multi_p", "PFI_km_p",
                    "rho_KLF4", "rho_mir135b", "pubmed_any", "pubmed_lung"), colnames(cand))
cat("\n-- Shortlist (top 25) --\n")
print(head(cand[cand$tier != "", show], 25), digits = 3, row.names = FALSE)
cat("\n-- LINC-PINT for reference --\n"); print(pint, digits = 3, row.names = FALSE)
cat("\nAll outputs are in:", file.path(getwd(), out_dir), "\n")
