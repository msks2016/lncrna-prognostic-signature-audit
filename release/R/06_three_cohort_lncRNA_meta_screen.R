###############################################################################
##  CODE RELEASE COPY - Paper 1 (re-test of published LUAD lncRNA signatures)
##  Pipeline step 06 of 14  |  execute via:  Rscript release/run_all.R
##  CANONICAL SOURCE: lncRNA/06_three_cohort_lncRNA_meta_screen(2).R
##  INPUTS  : se.rds; tumor table; data/CPTAC_LUAD_STAR_tpm.rds; data/CPTAC3_clinical.rds; data/GEO/GSE81089/
##  OUTPUTS : results/06_meta_screen/three_cohort_meta_all_lncRNAs.csv (+ _REPLICATED)
##  CHANGED : this header and the PROJECT_ROOT path block only. No analysis
##            code, threshold or output filename was modified.
##  PATHS   : set PROJECT_ROOT (env var) or run from the repository root.
###############################################################################
###############################################################################
# Script 06 - Replication-first screen: three-cohort survival meta-analysis
#
# Instead of discovering in TCGA and then checking a short list, this script
# tests EVERY expressed lncRNA in all three cohorts at once and keeps only
# those whose prognostic effect replicates:
#   TCGA-LUAD (n ~500)  +  CPTAC-LUAD (n ~220)  +  GSE81089 adenocarcinomas
#
# Needs: Scripts 01, 02 and 05 (all data are already downloaded; only the
# CPTAC clinical table is fetched once, ~2-10 min, then cached).
#
# Criteria for a "replicated" lncRNA
#   R1  expressed: median TPM >= 1 in TCGA tumours
#   R2  pooled random-effects meta-analysis of OS (HR per SD), FDR < 0.05
#   R3  same direction of effect in every cohort with data (>= 2 cohorts)
#   R4  independent in TCGA: multivariable OS p < 0.05 (age, sex, stage,
#       smoking, purity)
# Then annotated for: tumour vs normal in 3 cohorts, expression in lung cell
# lines (CCLE), neighbouring gene, PubMed counts (novelty).
#
# Run time: ~10-20 minutes.  HOW TO RUN: Cmd+Shift+Enter.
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
MIN_TPM        <- 1
GEO_ID         <- "GSE81089"
GEO_ADENO_CODE <- NA     # NA = detect from marker genes (NKX2-1, NAPSA vs KRT5, TP63)
RUN_PUBMED     <- TRUE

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
for (f in c("data/CPTAC_LUAD_STAR_tpm.rds", "data/TCGA_LUAD_tumor_clinical_expression.csv")) {
  if (!file.exists(f)) stop(f, " not found. Run Scripts 02 and 05 first.")
}
de_file <- "results/01_paired/DESeq2_paired_tumor_vs_normal_all_genes.csv"
if (!file.exists(de_file)) de_file <- locate("DESeq2_paired_tumor_vs_normal_all_genes.csv")
out_dir <- "results/06_meta_screen"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
options(timeout = 3600, stringsAsFactors = FALSE)


#### STEP 1. Packages ##########################################################

needed <- c("SummarizedExperiment", "GenomicRanges", "TCGAbiolinks", "survival", "ggplot2",
            "data.table", "GEOquery", "Biobase", if (RUN_PUBMED) "rentrez")
missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing_pkgs, update = FALSE, ask = FALSE)
}
suppressPackageStartupMessages({
  library(SummarizedExperiment); library(GenomicRanges); library(survival); library(ggplot2)
})
strip <- function(x) sub("\\..*$", "", x)

cox_one <- function(x, time, event) {
  na3 <- c(beta = NA_real_, se = NA_real_, p = NA_real_)
  x <- as.numeric(x); time <- as.numeric(time); event <- as.numeric(event)
  ok <- is.finite(x) & is.finite(time) & is.finite(event) & time > 0
  ok[is.na(ok)] <- FALSE
  if (sum(ok) < 30 || sum(event[ok]) < 10) return(na3)
  s <- sd(x[ok])
  if (!is.finite(s) || s == 0) return(na3)      # constant or undefined expression: skip gene
  z <- (x[ok] - mean(x[ok])) / s
  f <- tryCatch(suppressWarnings(coxph(Surv(time[ok], event[ok]) ~ z)), error = function(e) NULL)
  if (is.null(f)) return(na3)
  cf <- summary(f)$coefficients
  if (!is.finite(cf[1, "se(coef)"]) || cf[1, "se(coef)"] > 10) return(na3)   # non-converged fit
  c(beta = cf[1, "coef"], se = cf[1, "se(coef)"], p = cf[1, "Pr(>|z|)"])
}
meta_re <- function(b, s) {          # DerSimonian-Laird random-effects meta-analysis
  ok <- !is.na(b) & !is.na(s) & s > 0; b <- b[ok]; s <- s[ok]; k <- length(b)
  if (k < 2) return(c(k = k, beta = NA, se = NA, p = NA, I2 = NA))
  w  <- 1 / s^2; bf <- sum(w * b) / sum(w); Q <- sum(w * (b - bf)^2)
  t2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w)))
  wr <- 1 / (s^2 + t2); br <- sum(wr * b) / sum(wr); sr <- sqrt(1 / sum(wr))
  c(k = k, beta = br, se = sr, p = 2 * pnorm(-abs(br / sr)), I2 = if (Q > 0) max(0, (Q - (k - 1)) / Q) else 0)
}


#### STEP 2. Cohort 1: TCGA ####################################################

se  <- readRDS(file.path("data", se_name))
rd  <- as.data.frame(rowData(se))
tum <- read.csv("data/TCGA_LUAD_tumor_clinical_expression.csv")
tum$sex     <- factor(tum$sex, levels = c("female", "male"))
tum$stage2  <- factor(tum$stage2, levels = c("I-II", "III-IV"))
tum$smoking <- factor(tum$smoking, levels = c("never", "ever"))
tum$age_per_10y <- tum$age / 10; tum$purity_per_0.1 <- tum$purity * 10
adj <- c("age_per_10y", "sex", "stage2", if (mean(!is.na(tum$smoking)) >= 0.7) "smoking", "purity_per_0.1")
tpm_t <- assay(se, "tpm_unstrand")[, tum$col_index]

uni <- which(rd$gene_type == "lncRNA" & apply(tpm_t, 1, median) >= MIN_TPM)
U   <- data.frame(gene_id = rownames(se)[uni], gene_name = as.character(rd$gene_name[uni]))
X_tcga <- log2(tpm_t[uni, , drop = FALSE] + 1)
cat("\nExpressed lncRNAs tested (median TCGA tumour TPM >=", MIN_TPM, "):", nrow(U), "\n")


#### STEP 3. Cohort 2: CPTAC ###################################################

cptac <- readRDS("data/CPTAC_LUAD_STAR_tpm.rds")
cm <- cptac$meta
lg <- log2(cptac$tpm + 1)
rows_c <- match(U$gene_id, rownames(lg))
rows_c[is.na(rows_c)] <- match(strip(U$gene_id[is.na(rows_c)]), strip(rownames(lg)))

tum_f <- cm$sample_type == "Primary Tumor"; nor_f <- cm$sample_type == "Solid Tissue Normal"
case_mean <- function(fsel) {        # genes x cases, averaging files of the same case
  sub <- lg[rows_c[!is.na(rows_c)], fsel, drop = FALSE]
  s <- t(rowsum(t(sub), group = cm$case[fsel], na.rm = TRUE))
  n <- as.numeric(table(cm$case[fsel])[colnames(s)])
  out <- matrix(NA_real_, nrow(U), ncol(s), dimnames = list(U$gene_id, colnames(s)))
  out[!is.na(rows_c), ] <- sweep(s, 2, n, "/"); out
}
X_cptac_t <- case_mean(tum_f); X_cptac_n <- case_mean(nor_f)

clin_file <- "data/CPTAC3_clinical.rds"
if (file.exists(clin_file)) clin <- readRDS(clin_file) else {
  message("Fetching CPTAC-3 clinical data (one time) ...")
  clin <- TCGAbiolinks::GDCquery_clinic("CPTAC-3", "clinical"); saveRDS(clin, clin_file)
}
mc <- match(colnames(X_cptac_t), clin$submitter_id)
c_ev <- ifelse(tolower(clin$vital_status[mc]) == "dead", 1, ifelse(tolower(clin$vital_status[mc]) == "alive", 0, NA))
c_tt <- ifelse(c_ev == 1, suppressWarnings(as.numeric(clin$days_to_death[mc])),
               suppressWarnings(as.numeric(clin$days_to_last_follow_up[mc]))) / 30.44
cat("CPTAC tumours:", ncol(X_cptac_t), "| with OS:", sum(!is.na(c_ev) & !is.na(c_tt) & c_tt > 0),
    "| deaths:", sum(c_ev == 1 & c_tt > 0, na.rm = TRUE), "\n")


#### STEP 4. Cohort 3: GEO GSE81089 (adenocarcinomas) ##########################

gse <- GEOquery::getGEO(GEO_ID, GSEMatrix = TRUE, destdir = "data/GEO")[[1]]
pd  <- Biobase::pData(gse)
ef  <- list.files(file.path("data/GEO", GEO_ID), pattern = "FPKM", full.names = TRUE)[1]
if (is.na(ef)) stop("GEO FPKM file not found in data/GEO/", GEO_ID, " (run Script 05 first)")
ex  <- data.table::fread(ef, data.table = FALSE)
gmat <- as.matrix(ex[, vapply(ex, is.numeric, logical(1)), drop = FALSE])
rownames(gmat) <- strip(as.character(ex[[1]])); gmat <- log2(gmat + 1)
tn  <- grep("normal", grep(":ch1$", colnames(pd), value = TRUE), ignore.case = TRUE, value = TRUE)[1]
mm  <- match(colnames(gmat), trimws(as.character(pd[[tn]])))
if (mean(is.na(mm)) > 0.5) stop("GEO expression columns could not be matched to the sample table")
pd2 <- pd[mm, ]
ids <- trimws(as.character(pd2[[tn]]))
g_norm <- grepl("N$", ids); g_pid <- sub("[TN]$", "", ids)
g_hist <- trimws(as.character(pd2[["histology:ch1"]]))
g_ev   <- suppressWarnings(as.numeric(as.character(pd2[["dead:ch1"]])))
g_tt   <- as.numeric(as.Date(trimws(pd2[["vital date:ch1"]]), format = "%Y-%m-%d") -
                     as.Date(trimws(pd2[["surgery date:ch1"]]), format = "%Y-%m-%d")) / 30.44

# identify the adenocarcinoma code from marker genes
mk <- c(NKX2_1 = "ENSG00000136352", NAPSA = "ENSG00000131400", KRT5 = "ENSG00000186081", TP63 = "ENSG00000073282")
codes <- names(which(table(g_hist[!g_norm]) >= 20))
mk_tab <- t(sapply(codes, function(cd) sapply(mk, function(id)
  if (id %in% rownames(gmat)) median(gmat[id, !g_norm & g_hist %in% cd], na.rm = TRUE) else NA)))
mk_tab <- data.frame(code = codes, n = as.integer(table(g_hist[!g_norm])[codes]), round(mk_tab, 2))
mk_tab$adeno_score <- with(mk_tab, NKX2_1 + NAPSA - KRT5 - TP63)
cat("\nGEO histology codes and marker expression (log2 FPKM+1):\n"); print(mk_tab, row.names = FALSE)
adeno_code <- if (!is.na(GEO_ADENO_CODE)) GEO_ADENO_CODE else mk_tab$code[which.max(mk_tab$adeno_score)]
if (length(adeno_code) == 0 || is.na(adeno_code)) {      # fallback: most frequent code
  adeno_code <- mk_tab$code[which.max(mk_tab$n)]
  message("Marker-based detection failed; using the most frequent histology code: ", adeno_code)
}
cat("Adenocarcinoma code used:", adeno_code, "\n")
g_sel <- !g_norm & g_hist %in% adeno_code
rows_g <- match(strip(U$gene_id), rownames(gmat))
cat("GEO adenocarcinomas:", sum(g_sel), "| deaths:", sum(g_ev[g_sel] == 1 & g_tt[g_sel] > 0, na.rm = TRUE), "\n")


#### STEP 5. Survival in each cohort + meta-analysis ###########################

message("Fitting Cox models for ", nrow(U), " lncRNAs in 3 cohorts ...")
cols <- c("TCGA_beta", "TCGA_se", "TCGA_p", "CPTAC_beta", "CPTAC_se", "CPTAC_p",
          "GEO_beta", "GEO_se", "GEO_p", "TCGA_multi_HR", "TCGA_multi_p", "TCGA_PFI_HR", "TCGA_PFI_p")
R <- matrix(NA_real_, nrow(U), length(cols), dimnames = list(NULL, cols))
d0 <- tum; d0$time <- d0$OS_months; d0$event <- d0$OS
f_multi <- as.formula(paste("Surv(time, event) ~ z +", paste(adj, collapse = " + ")))
for (i in seq_len(nrow(U))) {
  x <- X_tcga[i, ]
  R[i, 1:3] <- cox_one(x, tum$OS_months, tum$OS)
  pf <- cox_one(x, tum$PFI_months, tum$PFI); R[i, "TCGA_PFI_HR"] <- exp(pf["beta"]); R[i, "TCGA_PFI_p"] <- pf["p"]
  d0$z <- as.numeric(scale(x))
  m <- tryCatch(summary(coxph(f_multi, data = d0[!is.na(d0$time) & d0$time > 0, ]))$coefficients,
                error = function(e) NULL)
  if (!is.null(m)) { R[i, "TCGA_multi_HR"] <- exp(m["z", "coef"]); R[i, "TCGA_multi_p"] <- m["z", "Pr(>|z|)"] }
  if (!is.na(rows_c[i])) R[i, 4:6] <- cox_one(X_cptac_t[i, ], c_tt, c_ev)
  if (!is.na(rows_g[i])) R[i, 7:9] <- cox_one(gmat[rows_g[i], g_sel], g_tt[g_sel], g_ev[g_sel])
  if (i %% 250 == 0) message("  ", i, " / ", nrow(U))
}
M <- t(vapply(seq_len(nrow(U)), function(i)
  meta_re(R[i, c("TCGA_beta", "CPTAC_beta", "GEO_beta")], R[i, c("TCGA_se", "CPTAC_se", "GEO_se")]),
  numeric(5)))
colnames(M) <- c("n_cohorts", "meta_beta", "meta_se", "meta_p", "meta_I2")
res <- cbind(U, as.data.frame(R), as.data.frame(M))
res$TCGA_HR <- exp(res$TCGA_beta); res$CPTAC_HR <- exp(res$CPTAC_beta); res$GEO_HR <- exp(res$GEO_beta)
res$meta_HR <- exp(res$meta_beta)
res$meta_fdr <- p.adjust(res$meta_p, "BH")
sg <- sign(as.matrix(res[, c("TCGA_beta", "CPTAC_beta", "GEO_beta")]))
res$n_same_direction <- apply(sg, 1, function(v) { v <- v[!is.na(v)]; if (!length(v)) 0 else max(sum(v > 0), sum(v < 0)) })
res$consistent <- res$n_cohorts >= 2 & res$n_same_direction == res$n_cohorts
res$replicated <- res$meta_fdr < 0.05 & res$consistent & !is.na(res$TCGA_multi_p) & res$TCGA_multi_p < 0.05 &
                  sign(log(res$TCGA_multi_HR)) == sign(res$meta_beta)
res$replicated[is.na(res$replicated)] <- FALSE
cat("\nlncRNAs passing R2 (meta FDR < 0.05):", sum(res$meta_fdr < 0.05, na.rm = TRUE),
    "| + R3 consistent:", sum(res$meta_fdr < 0.05 & res$consistent, na.rm = TRUE),
    "| + R4 independent (REPLICATED):", sum(res$replicated), "\n")


#### STEP 6. Annotation: tumour vs normal, cell lines, neighbours #############

# tumour vs normal in 3 cohorts
de <- read.csv(de_file)
res$TCGA_paired_log2FC <- de$log2FoldChange[match(res$gene_id, de$gene_id)]
res$TCGA_paired_padj   <- de$padj[match(res$gene_id, de$gene_id)]
cp <- intersect(colnames(X_cptac_t), colnames(X_cptac_n))
gp <- intersect(g_pid[!g_norm], g_pid[g_norm])
res$CPTAC_paired_log2diff <- NA; res$CPTAC_paired_p <- NA; res$GEO_paired_log2diff <- NA; res$GEO_paired_p <- NA
for (i in which(res$meta_fdr < 0.2)) {
  if (!is.na(rows_c[i]) && length(cp) >= 10) {
    dd <- X_cptac_t[i, cp] - X_cptac_n[i, cp]
    res$CPTAC_paired_log2diff[i] <- median(dd, na.rm = TRUE)
    res$CPTAC_paired_p[i] <- suppressWarnings(wilcox.test(dd, exact = FALSE)$p.value)
  }
  if (!is.na(rows_g[i]) && length(gp) >= 5) {
    tv <- gmat[rows_g[i], !g_norm][match(gp, g_pid[!g_norm])]; nv <- gmat[rows_g[i], g_norm][match(gp, g_pid[g_norm])]
    res$GEO_paired_log2diff[i] <- median(tv - nv, na.rm = TRUE)
    res$GEO_paired_p[i] <- suppressWarnings(wilcox.test(tv, nv, paired = TRUE, exact = FALSE)$p.value)
  }
}
res$TCGA_median_TPM <- apply(tpm_t[res$gene_id, , drop = FALSE], 1, median)

# cell lines (CCLE, cached by Script 05)
ccle_file <- "data/CCLE_RNAseq_rsem_genes_tpm_20180929.txt.gz"
res$CCLE_lung_median_TPM <- NA; res$CCLE_lines_TPM_ge1 <- NA
if (file.exists(ccle_file)) {
  hdr  <- names(data.table::fread(ccle_file, nrows = 0)); lung <- grep("_LUNG$", hdr, value = TRUE)
  cc   <- data.table::fread(ccle_file, select = c(hdr[1], lung), data.table = FALSE)
  cr   <- match(strip(res$gene_id), strip(cc[[1]])); cmat <- as.matrix(cc[, lung])
  ok   <- !is.na(cr)
  res$CCLE_lung_median_TPM[ok] <- apply(cmat[cr[ok], , drop = FALSE], 1, median)
  res$CCLE_lines_TPM_ge1[ok]   <- rowSums(cmat[cr[ok], , drop = FALSE] >= 1)
}

# neighbouring protein-coding gene with the strongest co-expression (TCGA)
rr <- rowRanges(se); pc <- which(rd$gene_type == "protein_coding")
res$top_neighbour <- NA; res$top_neighbour_rho <- NA
for (i in which(res$replicated)) {
  gi <- match(res$gene_id[i], rownames(se))
  js <- pc[subjectHits(findOverlaps(rr[gi], rr[pc], maxgap = 100000L, ignore.strand = TRUE))]
  if (!length(js)) next
  rh <- vapply(js, function(j) suppressWarnings(cor(X_tcga[i, ], log2(tpm_t[j, ] + 1), method = "spearman")), 1)
  if (any(!is.na(rh))) { k <- which.max(abs(rh)); res$top_neighbour[i] <- rd$gene_name[js[k]]; res$top_neighbour_rho[i] <- round(rh[k], 2) }
}


#### STEP 7. Novelty (PubMed) and ranking ######################################

res <- res[order(!res$replicated, res$meta_p), ]
res$pubmed_any <- NA; res$pubmed_lung <- NA
if (RUN_PUBMED && requireNamespace("rentrez", quietly = TRUE)) {
  for (i in which(res$replicated)) {
    g <- res$gene_name[i]
    res$pubmed_any[i]  <- tryCatch(rentrez::entrez_search("pubmed", sprintf('"%s"[tiab]', g), retmax = 0)$count, error = function(e) NA); Sys.sleep(0.4)
    res$pubmed_lung[i] <- tryCatch(rentrez::entrez_search("pubmed", sprintf('"%s"[tiab] AND (lung[tiab] OR NSCLC[tiab] OR LUAD[tiab])', g), retmax = 0)$count, error = function(e) NA); Sys.sleep(0.4)
  }
}

# Independence from the neighbouring gene, for novel replicated lncRNAs:
# TCGA multivariable Cox with lncRNA + neighbour + covariates; CPTAC Cox with lncRNA + neighbour
res$indep_neighbour_TCGA_HR <- NA; res$indep_neighbour_TCGA_p <- NA
res$indep_neighbour_CPTAC_HR <- NA; res$indep_neighbour_CPTAC_p <- NA
f_both <- as.formula(paste("Surv(time, event) ~ lnc + nbr +", paste(adj, collapse = " + ")))
for (i in which(res$replicated & !is.na(res$top_neighbour) & (is.na(res$pubmed_lung) | res$pubmed_lung <= 2))) {
  nb_id <- rownames(se)[match(res$top_neighbour[i], rd$gene_name)]
  ui    <- match(res$gene_id[i], U$gene_id)
  d1 <- tum; d1$time <- d1$OS_months; d1$event <- d1$OS
  d1$lnc <- as.numeric(scale(X_tcga[ui, ])); d1$nbr <- as.numeric(scale(log2(tpm_t[nb_id, ] + 1)))
  m1 <- tryCatch(summary(coxph(f_both, data = d1[!is.na(d1$time) & d1$time > 0, ]))$coefficients, error = function(e) NULL)
  if (!is.null(m1)) { res$indep_neighbour_TCGA_HR[i] <- exp(m1["lnc", "coef"]); res$indep_neighbour_TCGA_p[i] <- m1["lnc", "Pr(>|z|)"] }
  nr <- match(nb_id, rownames(lg)); if (is.na(nr)) nr <- match(strip(nb_id), strip(rownames(lg)))
  if (!is.na(rows_c[ui]) && !is.na(nr)) {
    nbv <- tapply(lg[nr, tum_f], cm$case[tum_f], mean)[colnames(X_cptac_t)]
    ok  <- !is.na(c_tt) & !is.na(c_ev) & c_tt > 0 & !is.na(X_cptac_t[ui, ]) & !is.na(nbv)
    d2  <- data.frame(time = c_tt[ok], event = c_ev[ok], lnc = as.numeric(scale(X_cptac_t[ui, ok])),
                      nbr = as.numeric(scale(nbv[ok])))
    m2  <- tryCatch(summary(coxph(Surv(time, event) ~ lnc + nbr, data = d2))$coefficients, error = function(e) NULL)
    if (!is.null(m2)) { res$indep_neighbour_CPTAC_HR[i] <- exp(m2["lnc", "coef"]); res$indep_neighbour_CPTAC_p[i] <- m2["lnc", "Pr(>|z|)"] }
  }
}

write.csv(res, file.path(out_dir, "three_cohort_meta_all_lncRNAs.csv"), row.names = FALSE)
write.csv(res[res$replicated, ], file.path(out_dir, "three_cohort_meta_REPLICATED.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))


#### STEP 8. Key results #######################################################

cat("\n================ KEY RESULTS (Script 06) ================\n")
cat("Tested:", nrow(res), "| replicated:", sum(res$replicated), "\n")
show_a <- c("gene_name", "meta_HR", "meta_p", "meta_fdr", "meta_I2", "TCGA_HR", "TCGA_p", "CPTAC_HR", "CPTAC_p",
            "GEO_HR", "GEO_p", "TCGA_multi_HR", "TCGA_multi_p", "TCGA_PFI_HR", "TCGA_PFI_p")
show_b <- c("gene_name", "TCGA_median_TPM", "TCGA_paired_log2FC", "TCGA_paired_padj", "CPTAC_paired_log2diff",
            "CPTAC_paired_p", "GEO_paired_log2diff", "GEO_paired_p", "CCLE_lung_median_TPM", "CCLE_lines_TPM_ge1",
            "top_neighbour", "top_neighbour_rho", "pubmed_any", "pubmed_lung")
rep_rows <- head(res[res$replicated, ], 40)
cat("\n-- Replicated lncRNAs: survival in each cohort --\n"); print(rep_rows[, show_a], digits = 3, row.names = FALSE)
cat("\n-- Replicated lncRNAs: expression, cell lines, novelty --\n"); print(rep_rows[, show_b], digits = 3, row.names = FALSE)
nov <- res[res$replicated & (is.na(res$pubmed_lung) | res$pubmed_lung <= 2), ]
cat("\n-- NOVEL replicated lncRNAs (<= 2 lung papers): independence from neighbour, cell lines --\n")
print(nov[, c("gene_name", "meta_HR", "meta_p", "n_cohorts", "TCGA_multi_p", "CPTAC_HR", "CPTAC_p", "GEO_HR", "GEO_p",
              "top_neighbour", "top_neighbour_rho", "indep_neighbour_TCGA_p", "indep_neighbour_CPTAC_p",
              "TCGA_median_TPM", "CCLE_lung_median_TPM", "CCLE_lines_TPM_ge1", "TCGA_paired_log2FC", "pubmed_lung")],
      digits = 3, row.names = FALSE)
ref <- res[res$gene_name %in% c("LINC-PINT", "AL353150.1", "SH3BP5-AS1", "AL135999.3", "AC092071.1"), show_a]
cat("\n-- Reference lncRNAs --\n"); print(ref, digits = 3, row.names = FALSE)
cat("\nAll outputs are in:", file.path(getwd(), out_dir), "\n")
