###############################################################################
##  CODE RELEASE COPY - Paper 1 (re-test of published LUAD lncRNA signatures)
##  Pipeline step 10D of 14  |  execute via:  Rscript release/run_all.R
##  CANONICAL SOURCE: results/10_published_signatures/10D_background_and_matched_null.R
##  INPUTS  : 06 meta; 10b_*.csv; 10c_lncRNA_replication_three_rules.csv
##  OUTPUTS : results/10_published_signatures/10d_*.csv
##  CHANGED : this header and the PROJECT_ROOT path block only. No analysis
##            code, threshold or output filename was modified.
##  PATHS   : set PROJECT_ROOT (env var) or run from the repository root.
###############################################################################
###############################################################################
# Script 10D - Compared with what? Genome-wide background + matched null
#
# Script 10C counted how many published lncRNAs replicate, but a reviewer will
# ask: "compared with what?". This script answers that:
#   D1  Background: replication rate of published vs never-published lncRNAs,
#       genome-wide (every lncRNA detected in >= 50% of TCGA tumours), for
#       expressed and low-expressed lncRNAs, under every replication rule
#   D2  The fair test: among lncRNAs ALREADY significant in TCGA, does being
#       published predict independent replication in CPTAC + GEO? Adjusted
#       for TCGA effect strength and expression level
#   D3  Low-expressed published lncRNAs that pass rule C: the same locus and
#       proliferation checks Script 10B applied to the expressed ones
#   D4  S3, an expression-matched random benchmark: random lncRNAs drawn from
#       the same expression decile as each signature member, genome-wide
#   D5  One robustness table for the paper: 10B main, S1, S2, S3
#
# Needs: outputs of Scripts 06, 10B and 10C. No new downloads (GEO is cached).
# Run time: ~15-30 min (D4 is the slow step).  HOW TO RUN: Cmd+Shift+Enter.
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
GEO_ADENO_CODE <- "2"
DETECT_FRAC <- 0.5      # "measurable" = TPM > 0 in at least half of TCGA tumours (as in 10C)
MIN_COV     <- 0.5      # signature coverage for S3 (as in 10C S1)
N_MATCHED   <- 300      # expression-matched random sets per signature
N_BINS      <- 10       # expression deciles for matching
PROLIF <- c("MKI67", "TOP2A", "CCNB1", "CDK1", "BUB1", "PLK1", "AURKA", "CENPF", "TPX2", "KIF2C", "MCM10")
SEED <- 2026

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
find_file <- function(rel) if (file.exists(rel)) rel else locate(basename(rel))
out_dir <- "results/10_published_signatures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
options(stringsAsFactors = FALSE)
set.seed(SEED)


#### STEP 1. Packages and helpers ##############################################

needed <- c("SummarizedExperiment", "GenomicRanges", "survival", "data.table", "GEOquery", "Biobase", "ggplot2")
missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing_pkgs, update = FALSE, ask = FALSE)
}
suppressPackageStartupMessages({ library(SummarizedExperiment); library(GenomicRanges); library(survival); library(ggplot2) })
strip  <- function(x) sub("\\..*$", "", x)
lt     <- function(p) !is.na(p) & p < 0.05
pz     <- function(b, s) 2 * pnorm(-abs(b / s))
zrow   <- function(m) { mu <- rowMeans(m, na.rm = TRUE); s <- apply(m, 1, sd, na.rm = TRUE); s[!is.finite(s) | s == 0] <- NA; (m - mu) / s }
splitn <- function(s) if (is.na(s) || !nzchar(s)) character(0) else trimws(unlist(strsplit(s, "[;,]")))
pct    <- function(x) ifelse(is.na(x), "", sprintf("%.0f%%", 100 * x))
save_plot <- function(p, name, w = 7, h = 5) {
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h)
}
# Cox per SD (optionally adjusted for one covariate): beta and se, NA if it cannot be fitted
cox_bs <- function(time, event, x, covar = NULL) {
  na2 <- c(beta = NA_real_, se = NA_real_)
  d <- data.frame(time = as.numeric(time), event = as.numeric(event), x = as.numeric(x))
  if (!is.null(covar)) d$cv <- as.numeric(covar)
  d <- d[rowSums(!is.finite(as.matrix(d))) == 0, , drop = FALSE]
  d <- d[d$time > 0, , drop = FALSE]
  s <- if (nrow(d) > 1) sd(d$x) else NA
  if (nrow(d) < 30 || sum(d$event) < 10 || !is.finite(s) || s == 0) return(na2)
  d$x <- as.numeric(scale(d$x))
  if (!is.null(covar)) {
    sc <- sd(d$cv); if (!is.finite(sc) || sc == 0) return(na2)
    d$cv <- as.numeric(scale(d$cv))
  }
  f <- if (is.null(covar)) Surv(time, event) ~ x else Surv(time, event) ~ x + cv
  fit <- tryCatch(suppressWarnings(coxph(f, data = d, model = FALSE)), error = function(e) NULL)
  if (is.null(fit)) return(na2)
  b <- unname(fit$coefficients[1]); se <- sqrt(fit$var[1, 1])
  if (!is.finite(b) || !is.finite(se) || se > 10) return(na2)
  c(beta = b, se = se)
}
bs_p <- function(b) if (any(is.na(b))) NA_real_ else pz(b[["beta"]], b[["se"]])
meta_fe <- function(B) {            # fixed-effect pooling (rows = cohorts with beta, se)
  B <- B[stats::complete.cases(B), , drop = FALSE]
  if (!nrow(B)) return(c(beta = NA, se = NA, z = NA, p = NA))
  w <- 1 / B[, "se"]^2; b <- sum(w * B[, "beta"]) / sum(w); s <- sqrt(1 / sum(w))
  c(beta = b, se = s, z = b / s, p = 2 * pnorm(-abs(b / s)))
}
meta_re <- function(B) {            # DerSimonian-Laird random effects, as in Scripts 06 and 10C
  B <- B[stats::complete.cases(B), , drop = FALSE]; k <- nrow(B)
  if (k < 2) return(c(k = k, beta = NA, p = NA))
  w <- 1 / B[, "se"]^2; bf <- sum(w * B[, "beta"]) / sum(w); Q <- sum(w * (B[, "beta"] - bf)^2)
  t2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w))); wr <- 1 / (B[, "se"]^2 + t2)
  br <- sum(wr * B[, "beta"]) / sum(wr); sr <- sqrt(1 / sum(wr))
  c(k = k, beta = br, p = 2 * pnorm(-abs(br / sr)))
}
COL_PUB <- "#2a78d6"; COL_OTHER <- "#eb6834"; COL_3 <- "#1baf7a"


#### STEP 2. Inputs ############################################################

ST   <- read.csv(find_file("results/10_published_signatures/10b_published_lncRNA_status.csv"))
RS   <- read.csv(find_file("results/10_published_signatures/10b_signature_rescoring.csv"))
RBs  <- read.csv(find_file("results/10_published_signatures/10b_random_benchmark_by_size.csv"))
R10c <- read.csv(find_file("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv"))
SENS <- read.csv(find_file("results/10_published_signatures/10c_rescoring_sensitivity.csv"))
res6 <- read.csv(find_file("results/06_meta_screen/three_cohort_meta_all_lncRNAs.csv")); res6 <- res6[!duplicated(res6$gene_name), ]

se  <- readRDS(file.path("data", se_name)); rd <- as.data.frame(rowData(se)); rr <- rowRanges(se)
tum <- read.csv(find_file("data/TCGA_LUAD_tumor_clinical_expression.csv"))
tpm_t <- assay(se, "tpm_unstrand")[, tum$col_index]
id36 <- strip(rownames(se)); nm36 <- as.character(rd$gene_name); lnc36 <- rd$gene_type == "lncRNA"
lnc_id <- function(n) vapply(n, function(x) { k <- which(nm36 == x & lnc36)[1]; if (is.na(k)) NA_character_ else id36[k] }, "")

# genome-wide universe: every lncRNA detected in >= DETECT_FRAC of TCGA tumours
li <- which(lnc36 & !duplicated(id36))
TP <- as.matrix(tpm_t[li, , drop = FALSE]); rownames(TP) <- id36[li]
det <- rowMeans(TP > 0, na.rm = TRUE); det[!is.finite(det)] <- 0
keep <- det >= DETECT_FRAC
TP <- TP[keep, , drop = FALSE]
U <- data.frame(id = rownames(TP), lncRNA = nm36[li][keep], frac_detected = det[keep],
                median_TPM = apply(TP, 1, median, na.rm = TRUE), frac_TPM_ge1 = rowMeans(TP >= 1, na.rm = TRUE))
pub_ids <- lnc_id(ST$lncRNA)
U$published    <- U$id %in% pub_ids
U$n_signatures <- ST$n_signatures[match(U$id, pub_ids)]; U$n_signatures[is.na(U$n_signatures)] <- 0
U$expressed    <- U$id %in% strip(res6$gene_id)
U$class        <- ifelse(U$expressed, "expressed", "low")
Xt <- log2(TP + 1); Xt[!is.finite(Xt)] <- NA
U$mean_log2TPM <- rowMeans(Xt, na.rm = TRUE)

# CPTAC: one value per case
cptac <- readRDS(find_file("data/CPTAC_LUAD_STAR_tpm.rds")); cm <- cptac$meta
lg <- as.matrix(log2(cptac$tpm + 1)); lg_ids <- strip(rownames(lg))
tum_f <- cm$sample_type == "Primary Tumor"; tum_f[is.na(tum_f)] <- FALSE
case_means <- function(ids) {
  r <- match(ids, lg_ids); ok <- !is.na(r); grp <- cm$case[tum_f]
  sub <- lg[r[ok], tum_f, drop = FALSE]
  s <- rowsum(t(ifelse(is.na(sub), 0, sub)), grp); n <- rowsum(t(1 * !is.na(sub)), grp)
  out <- matrix(NA_real_, length(ids), nrow(s), dimnames = list(ids, rownames(s)))
  out[ok, ] <- t(s / n); out
}
Xc <- case_means(U$id); cases <- colnames(Xc); Xc[!is.finite(Xc)] <- NA
clin <- readRDS(find_file("data/CPTAC3_clinical.rds")); mc <- match(cases, clin$submitter_id)
c_ev <- ifelse(tolower(clin$vital_status[mc]) == "dead", 1, ifelse(tolower(clin$vital_status[mc]) == "alive", 0, NA))
c_tt <- ifelse(c_ev == 1, suppressWarnings(as.numeric(clin$days_to_death[mc])),
               suppressWarnings(as.numeric(clin$days_to_last_follow_up[mc]))) / 30.44

# GEO GSE81089 adenocarcinomas
gse <- GEOquery::getGEO("GSE81089", GSEMatrix = TRUE, destdir = "data/GEO")[[1]]; pdat <- Biobase::pData(gse)
ex  <- data.table::fread(list.files("data/GEO/GSE81089", pattern = "FPKM", full.names = TRUE)[1], data.table = FALSE)
gmat <- as.matrix(ex[, vapply(ex, is.numeric, logical(1))]); rownames(gmat) <- strip(as.character(ex[[1]])); gmat <- log2(gmat + 1)
gmat <- gmat[!duplicated(rownames(gmat)), , drop = FALSE]
tn  <- grep("normal", grep(":ch1$", colnames(pdat), value = TRUE), ignore.case = TRUE, value = TRUE)[1]
pd2 <- pdat[match(colnames(gmat), trimws(as.character(pdat[[tn]]))), ]
g_sel <- !grepl("N$", trimws(as.character(pd2[[tn]]))) & trimws(as.character(pd2[["histology:ch1"]])) %in% GEO_ADENO_CODE
g_ev <- suppressWarnings(as.numeric(as.character(pd2[["dead:ch1"]])))[g_sel]
g_tt <- (as.numeric(as.Date(trimws(pd2[["vital date:ch1"]]), format = "%Y-%m-%d") -
                    as.Date(trimws(pd2[["surgery date:ch1"]]), format = "%Y-%m-%d")) / 30.44)[g_sel]
Xg <- matrix(NA_real_, nrow(U), sum(g_sel), dimnames = list(U$id, NULL))
okg <- U$id %in% rownames(gmat); Xg[okg, ] <- gmat[U$id[okg], g_sel, drop = FALSE]; Xg[!is.finite(Xg)] <- NA

# proliferation score (TCGA, CPTAC), as in Script 10B
p_ids    <- id36[match(PROLIF, nm36)]; p_ids <- p_ids[!is.na(p_ids)]
prolif_t <- colMeans(zrow(log2(as.matrix(tpm_t[match(p_ids, id36), ]) + 1)), na.rm = TRUE)
prolif_c <- colMeans(zrow(case_means(p_ids)), na.rm = TRUE)

cat("Cohorts: TCGA", ncol(Xt), "| CPTAC", ncol(Xc), "| GEO adeno", ncol(Xg),
    "| measurable lncRNAs genome-wide:", nrow(U), "(published:", sum(U$published), ")\n")


#### STEP 3. D1: every measurable lncRNA in three cohorts ######################

message("Cox models for ", nrow(U), " measurable lncRNAs in three cohorts (a few minutes) ...")
M <- matrix(NA_real_, nrow(U), 6, dimnames = list(U$id, c("TCGA_beta", "TCGA_se", "CPTAC_beta", "CPTAC_se", "GEO_beta", "GEO_se")))
for (i in seq_len(nrow(U))) {
  id <- U$id[i]
  M[i, ] <- c(cox_bs(tum$OS_months, tum$OS, Xt[id, ]), cox_bs(c_tt, c_ev, Xc[id, ]), cox_bs(g_tt, g_ev, Xg[id, ]))
  if (i %% 2000 == 0) message("  ", i, " / ", nrow(U))
}
U <- cbind(U, M)
U$TCGA_p <- pz(U$TCGA_beta, U$TCGA_se); U$CPTAC_p <- pz(U$CPTAC_beta, U$CPTAC_se); U$GEO_p <- pz(U$GEO_beta, U$GEO_se)

ext <- t(apply(M[, 3:6, drop = FALSE], 1, function(v) meta_fe(rbind(c(beta = v[[1]], se = v[[2]]), c(beta = v[[3]], se = v[[4]])))))
U$ext_HR <- exp(ext[, "beta"]); U$ext_p <- ext[, "p"]
mr <- t(apply(M, 1, function(v) meta_re(rbind(c(beta = v[[1]], se = v[[2]]), c(beta = v[[3]], se = v[[4]]), c(beta = v[[5]], se = v[[6]])))))
U$meta_HR <- exp(mr[, "beta"]); U$meta_p <- mr[, "p"]
U$same_direction <- apply(M, 1, function(v) {
  b <- v[c(1, 3, 5)][is.finite(v[c(1, 3, 5)]) & is.finite(v[c(2, 4, 6)])]
  length(b) >= 2 && length(unique(sign(b))) == 1
})
same_as_tcga <- function(b) is.finite(b) & is.finite(U$TCGA_beta) & sign(b) == sign(U$TCGA_beta)

U$rule_A <- U$id %in% strip(res6$gene_id[res6$replicated %in% TRUE])
U$rule_B <- lt(U$meta_p) & U$same_direction & mr[, "k"] >= 2
U$rule_C <- lt(U$TCGA_p) & ((lt(U$CPTAC_p) & same_as_tcga(U$CPTAC_beta)) | (lt(U$GEO_p) & same_as_tcga(U$GEO_beta)))
U$independent <- lt(U$TCGA_p) & lt(U$ext_p) & same_as_tcga(log(U$ext_HR))   # TCGA + pooled CPTAC/GEO, same direction

# consistency check with Script 10C (published lncRNAs should agree ~100%)
k10 <- match(U$id[U$published], R10c$id)
agree_B <- mean(U$rule_B[U$published] == as.logical(R10c$rule_B_moderate[k10]), na.rm = TRUE)
agree_C <- mean(U$rule_C[U$published] == as.logical(R10c$rule_C_lenient[k10]), na.rm = TRUE)

enrich <- function(flag, sub) {
  pub <- U$published[sub]; f <- flag[sub]
  ft <- fisher.test(table(factor(pub, c(TRUE, FALSE)), factor(f, c(TRUE, FALSE))))
  data.frame(published_n = sum(pub), published_rate = mean(f[pub]), other_n = sum(!pub), other_rate = mean(f[!pub]),
             odds_ratio = unname(ft$estimate), p = ft$p.value)
}
rules <- list("A strict (FDR < 0.05, all cohorts agree)" = U$rule_A, "B pooled, includes TCGA" = U$rule_B,
              "C lenient" = U$rule_C, "Independent: TCGA + pooled CPTAC/GEO" = U$independent)
subs  <- list(expressed = U$expressed, low = !U$expressed, all = rep(TRUE, nrow(U)))
grid  <- expand.grid(rule = names(rules), class = names(subs), stringsAsFactors = FALSE)
grid  <- grid[!(grid$rule == "A strict (FDR < 0.05, all cohorts agree)" & grid$class != "expressed"), ]
D1 <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) cbind(grid[i, ], enrich(rules[[grid$rule[i]]], subs[[grid$class[i]]]))))
rownames(D1) <- NULL
write.csv(D1, file.path(out_dir, "10d_published_vs_background.csv"), row.names = FALSE)

never_pub <- U[U$rule_A & !U$published, c("lncRNA", "id", "median_TPM", "meta_HR", "meta_p")]
write.csv(never_pub[order(never_pub$meta_p), ], file.path(out_dir, "10d_replicating_never_published.csv"), row.names = FALSE)


#### STEP 4. D2: among TCGA-significant lncRNAs, does "published" add anything? #

T2 <- U[lt(U$TCGA_p) & is.finite(U$ext_p), ]
T2$tcga_absz <- abs(T2$TCGA_beta / T2$TCGA_se); T2$log_tpm <- log2(T2$median_TPM + 0.01)
ft2 <- fisher.test(table(factor(T2$published, c(TRUE, FALSE)), factor(T2$independent, c(TRUE, FALSE))))
gl  <- tryCatch(glm(independent ~ published + tcga_absz + log_tpm, family = binomial, data = T2), error = function(e) NULL)
co  <- if (!is.null(gl) && "publishedTRUE" %in% rownames(summary(gl)$coefficients)) summary(gl)$coefficients["publishedTRUE", ] else rep(NA, 4)
D2 <- data.frame(tcga_significant = nrow(T2), of_which_published = sum(T2$published),
                 replicate_if_published = mean(T2$independent[T2$published]), replicate_if_not = mean(T2$independent[!T2$published]),
                 crude_OR = unname(ft2$estimate), crude_p = ft2$p.value,
                 adjusted_OR = exp(co[1]), adj_OR_low = exp(co[1] - 1.96 * co[2]), adj_OR_high = exp(co[1] + 1.96 * co[2]), adjusted_p = co[4])
rownames(D2) <- NULL
write.csv(D2, file.path(out_dir, "10d_published_given_TCGA_significance.csv"), row.names = FALSE)


#### STEP 5. D3: low-expressed published lncRNAs passing rule C, checked ######

pc     <- which(rd$gene_type == "protein_coding")
pc_chr <- as.character(seqnames(rr))[pc]; pc_str <- as.character(strand(rr))[pc]; pc_s <- start(rr)[pc]; pc_e <- end(rr)[pc]
same_strand_inside <- function(gi) {
  chr <- as.character(seqnames(rr))[gi]; st <- as.character(strand(rr))[gi]; s <- start(rr)[gi]; e <- end(rr)[gi]
  any(pc_chr == chr & pc_str == st & pc_s <= e & pc_e >= s)
}
D3 <- U[!U$expressed & U$published & U$rule_C, c("lncRNA", "id", "n_signatures", "median_TPM", "frac_TPM_ge1", "TCGA_p", "CPTAC_p", "GEO_p", "meta_HR")]
D3$inside_coding_gene_same_strand <- vapply(match(D3$id, id36), function(g) if (is.na(g)) NA else same_strand_inside(g), NA)
D3$TCGA_p_adj_prolif <- NA_real_; D3$CPTAC_p_adj_prolif <- NA_real_
for (j in seq_len(nrow(D3))) {
  id <- D3$id[j]
  D3$TCGA_p_adj_prolif[j]  <- bs_p(cox_bs(tum$OS_months, tum$OS, Xt[id, ], prolif_t))
  D3$CPTAC_p_adj_prolif[j] <- bs_p(cox_bs(c_tt, c_ev, Xc[id, ], prolif_c))
}
D3$status <- ifelse(D3$inside_coding_gene_same_strand %in% TRUE, "inside a coding gene",
             ifelse(!lt(D3$TCGA_p_adj_prolif) & !lt(D3$CPTAC_p_adj_prolif), "explained by proliferation", "clean (lenient rule)"))
D3 <- D3[order(D3$status, -D3$n_signatures), ]
write.csv(D3, file.path(out_dir, "10d_low_expressed_replicators_checked.csv"), row.names = FALSE)


#### STEP 6. D4: S3, expression-matched random benchmark #######################

sgn <- setNames(sign(U$TCGA_beta), U$id); sgn[!is.finite(sgn)] <- 0
pool <- U$id[sgn != 0 & rowSums(!is.na(Xc)) >= 30 & rowSums(!is.na(Xg)) >= 30]
ml   <- U$mean_log2TPM[match(pool, U$id)]
brks <- unique(quantile(ml, seq(0, 1, length.out = N_BINS + 1), na.rm = TRUE))
pool_bin  <- setNames(cut(ml, brks, include.lowest = TRUE, labels = FALSE), pool)
bins_list <- split(pool, pool_bin)
draw_matched <- function(ids) {
  b <- pool_bin[ids]
  unlist(lapply(split(seq_along(b), b), function(ix) { cand <- bins_list[[as.character(b[ix[1]])]]; cand[sample.int(length(cand), length(ix))] }), use.names = FALSE)
}
Zt <- zrow(Xt[pool, , drop = FALSE]); Zc <- zrow(Xc[pool, , drop = FALSE]); Zg <- zrow(Xg[pool, , drop = FALSE])
score_of <- function(Z, ids) colMeans(Z[ids, , drop = FALSE] * sgn[ids], na.rm = TRUE)
test_ids <- function(ids) {
  bt <- cox_bs(tum$OS_months, tum$OS, score_of(Zt, ids))
  m  <- meta_fe(rbind(cox_bs(c_tt, c_ev, score_of(Zc, ids)), cox_bs(g_tt, g_ev, score_of(Zg, ids))))
  c(TCGA_HR = exp(bt[["beta"]]), TCGA_p = bs_p(bt), ext_HR = exp(m[["beta"]]), ext_z = m[["z"]], ext_p = m[["p"]])
}
main <- RS[RS$tier %in% c("high", "medium"), ]
sig_ids <- lapply(main$members, function(s) intersect(unique(na.omit(lnc_id(splitn(s)))), pool))
ok_sig  <- which(lengths(sig_ids) >= 2 & lengths(sig_ids) / main$n_members >= MIN_COV)
message("S3: ", length(ok_sig), " testable signatures x ", N_MATCHED, " expression-matched random sets (slowest step) ...")
S3 <- do.call(rbind, lapply(seq_along(ok_sig), function(j) {
  ids <- sig_ids[[ok_sig[j]]]; obs <- test_ids(ids)
  rz  <- t(vapply(seq_len(N_MATCHED), function(r) test_ids(draw_matched(ids))[c("TCGA_p", "ext_HR", "ext_z", "ext_p")], numeric(4)))
  if (j %% 20 == 0) message("  ", j, " / ", length(ok_sig))
  data.frame(pmid = main$pmid[ok_sig[j]], k = length(ids), t(obs),
             random_percentile = mean(rz[, "ext_z"] >= obs[["ext_z"]], na.rm = TRUE),
             random_TCGA_sig = mean(lt(rz[, "TCGA_p"])), random_replicates = mean(lt(rz[, "ext_p"]) & rz[, "ext_HR"] > 1, na.rm = TRUE),
             random_median_ext_z = median(rz[, "ext_z"], na.rm = TRUE))
}))
write.csv(S3, file.path(out_dir, "10d_S3_expression_matched_detail.csv"), row.names = FALSE)


#### STEP 7. D5: one robustness table ##########################################

s3_row <- data.frame(analysis = "S3 expression-matched random sets, 50% coverage, CPTAC+GEO", testable = nrow(S3),
  TCGA_significant = mean(lt(S3$TCGA_p) & S3$TCGA_HR > 1), replicates_externally = mean(lt(S3$ext_p) & S3$ext_HR > 1, na.rm = TRUE),
  beats_95pct_random = mean(S3$random_percentile < 0.05, na.rm = TRUE),
  random_TCGA_significant = mean(S3$random_TCGA_sig), random_replicates_externally = mean(S3$random_replicates, na.rm = TRUE),
  median_ext_z_published = median(S3$ext_z, na.rm = TRUE), median_ext_z_random = median(S3$random_median_ext_z, na.rm = TRUE))
ROB <- SENS
if (all(c("TCGA_sig", "ext_replicates") %in% names(RBs))) {      # fill the 10B random columns
  ROB$random_TCGA_significant[1] <- mean(RBs$TCGA_sig); ROB$random_replicates_externally[1] <- mean(RBs$ext_replicates)
}
ROB <- rbind(ROB, s3_row)
write.csv(ROB, file.path(out_dir, "10d_robustness_table.csv"), row.names = FALSE)


#### STEP 8. Plots #############################################################

d1p <- D1[D1$class != "all", ]
pd1 <- rbind(data.frame(rule = d1p$rule, class = d1p$class, group = "Published", rate = d1p$published_rate),
             data.frame(rule = d1p$rule, class = d1p$class, group = "Never published", rate = d1p$other_rate))
pd1$class <- factor(ifelse(pd1$class == "expressed", "Expressed (median TPM >= 1)", "Low (median TPM < 1)"))
pd1$rule  <- factor(pd1$rule, rev(names(rules)))
save_plot(ggplot(pd1, aes(x = 100 * rate, y = rule, fill = group)) +
  geom_col(position = position_dodge(0.8), width = 0.72) +
  geom_text(aes(label = sprintf("%.0f%%", 100 * rate)), position = position_dodge(0.8), hjust = -0.15, size = 3, colour = "#52514e") +
  facet_wrap(~ class) + scale_fill_manual(values = c("Published" = COL_PUB, "Never published" = COL_OTHER)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(x = "lncRNAs that replicate (%)", y = NULL, fill = NULL,
       title = "Published LUAD lncRNAs vs every other measurable lncRNA") +
  theme_classic(base_size = 11) + theme(legend.position = "bottom"), "10d_1_published_vs_background", w = 10, h = 4.5)

labs4 <- c("10B main", "S1 50% coverage", "S2 CPTAC only", "S3 expression-matched")
mets  <- c("Published signatures replicate externally", "Random sets replicate externally", "Published signatures beat 95% of random sets")
pdr <- data.frame(analysis = factor(rep(labs4, 3), labs4), metric = factor(rep(mets, each = 4), mets),
                  value = 100 * c(ROB$replicates_externally, ROB$random_replicates_externally, ROB$beats_95pct_random))
save_plot(ggplot(pdr[!is.na(pdr$value), ], aes(x = analysis, y = value, fill = metric)) +
  geom_col(position = position_dodge(0.82), width = 0.76) +
  geom_text(aes(label = sprintf("%.0f%%", value)), position = position_dodge(0.82), vjust = -0.4, size = 3, colour = "#52514e") +
  scale_fill_manual(values = setNames(c(COL_PUB, COL_OTHER, COL_3), mets)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = "% of signatures or random sets", fill = NULL, title = "Signature re-scoring across four analyses") +
  theme_classic(base_size = 11) + theme(legend.position = "bottom", legend.direction = "vertical"), "10d_2_robustness", w = 8, h = 5)


#### KEY RESULTS ###############################################################

cat("\n\nKEY RESULTS (Script 10D)\n========================\n")
cat("Measurable lncRNAs genome-wide:", nrow(U), "| expressed:", sum(U$expressed), "| low:", sum(!U$expressed),
    "| published among them:", sum(U$published), "(", sum(U$published & U$expressed), "expressed,", sum(U$published & !U$expressed), "low )\n")
cat("Check against Script 10C, published lncRNAs: rule B agreement", pct(agree_B), "| rule C agreement", pct(agree_C), "\n")

cat("\n-- D1: replication rate, published vs never-published lncRNAs --\n")
d1o <- D1; d1o$published_rate <- pct(d1o$published_rate); d1o$other_rate <- pct(d1o$other_rate)
d1o$odds_ratio <- round(d1o$odds_ratio, 1); d1o$p <- signif(d1o$p, 2)
print(d1o, row.names = FALSE, right = FALSE)
cat("   Genome-wide rule-A replicators already used in >= 1 published signature:", sum(U$rule_A & U$published), "of", sum(U$rule_A),
    "| never published:", nrow(never_pub), "\n")

cat("\n-- D2: among lncRNAs significant in TCGA, does being published predict independent replication? --\n")
cat("   TCGA-significant lncRNAs:", D2$tcga_significant, "(published:", D2$of_which_published, ")\n")
cat("   Replicate independently (CPTAC+GEO pooled p < 0.05, same direction): published", pct(D2$replicate_if_published),
    "vs not published", pct(D2$replicate_if_not), "\n")
cat("   Crude OR", round(D2$crude_OR, 2), "(p", signif(D2$crude_p, 2), ") | adjusted for TCGA strength + expression: OR",
    round(D2$adjusted_OR, 2), sprintf("(95%% CI %.2f-%.2f, p %s)", D2$adj_OR_low, D2$adj_OR_high, signif(D2$adjusted_p, 2)), "\n")

cat("\n-- D3: low-expressed published lncRNAs passing rule C:", nrow(D3), "--\n")
print(table(D3$status))
cat("   median TPM of the clean ones:", signif(median(D3$median_TPM[D3$status == "clean (lenient rule)"]), 2),
    "| share of tumours with TPM >= 1 (median):", pct(median(D3$frac_TPM_ge1[D3$status == "clean (lenient rule)"])), "\n")
top3 <- D3[D3$status == "clean (lenient rule)", c("lncRNA", "n_signatures", "median_TPM", "frac_TPM_ge1", "meta_HR")]
if (nrow(top3)) { top3$median_TPM <- signif(top3$median_TPM, 2); top3$frac_TPM_ge1 <- pct(top3$frac_TPM_ge1); top3$meta_HR <- round(top3$meta_HR, 2)
  print(head(top3[order(-top3$n_signatures), ], 10), row.names = FALSE, right = FALSE) }

cat("\n-- D4/D5: signature re-scoring, all analyses --\n")
pr <- ROB
for (v in c("TCGA_significant", "replicates_externally", "beats_95pct_random", "random_TCGA_significant", "random_replicates_externally")) pr[[v]] <- pct(pr[[v]])
pr$median_ext_z_published <- round(pr$median_ext_z_published, 2); pr$median_ext_z_random <- round(pr$median_ext_z_random, 2)
print(pr, row.names = FALSE, right = FALSE)
cat("\nFiles are in:", normalizePath(out_dir), "\n")
