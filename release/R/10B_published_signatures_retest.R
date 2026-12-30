###############################################################################
##  CODE RELEASE COPY - Paper 1 (re-test of published LUAD lncRNA signatures)
##  Pipeline step 10B of 14  |  execute via:  Rscript release/run_all.R
##  CANONICAL SOURCE: results/10_published_signatures/10B_published_signatures_retest.R
##  INPUTS  : se.rds; tumor table; CPTAC; results/06_meta_screen/; 10a_curation_sheet.csv
##  OUTPUTS : results/10_published_signatures/10b_published_lncRNA_status.csv (+ rescoring, benchmark)
##  CHANGED : this header and the PROJECT_ROOT path block only. No analysis
##            code, threshold or output filename was modified.
##  PATHS   : set PROJECT_ROOT (env var) or run from the repository root.
###############################################################################
###############################################################################
# Script 10B - Do published LUAD lncRNA signatures hold up?
#
# Uses Script 10A's list of published signatures and asks, for every
# lncRNA and every signature:
#   L1  Is the lncRNA expressed in LUAD (TCGA median TPM >= 1)?
#   L2  Is it prognostic in TCGA, and does it replicate across TCGA, CPTAC
#       and GSE81089 (Script 06 meta-analysis)?
#   L3  Is it artefact-prone (inside a protein-coding gene on the same
#       strand) or mainly a proliferation marker?
#   S1  Re-scoring: each signature rebuilt as an equal-weight score
#       (directions from TCGA) and tested in CPTAC and GSE81089
#   S2  Benchmark: the same test on random lncRNA sets of each size
#   T1  Theme hopping: the same lncRNA reused under different themes
# Old RP11-/CTD- style names (GENCODE v22, used by older TCGA papers) are
# mapped to current names through their stable Ensembl IDs.
#
# Manual corrections: in 10a_curation_sheet.csv, column check_signature =
# "ok", "exclude", or the corrected lncRNA names separated by ";". Corrections
# are applied automatically; re-run after correcting.
#
# Needs: outputs of Scripts 01, 02, 05, 06 and 10A. Downloads once (~10 MB):
# the GENCODE v22 lncRNA annotation, for old names.
# Run time: ~10-25 min (the random benchmark is the slow step).
# HOW TO RUN: Cmd+Shift+Enter.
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
N_RANDOM     <- 1000     # random lncRNA sets per signature size
MIN_COVERAGE <- 0.6      # a signature is testable if >= 60% of its lncRNAs are measured
MAX_SIG      <- 15
SEED         <- 2026
V22_URL <- "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_22/gencode.v22.long_noncoding_RNAs.gtf.gz"
PROLIF  <- c("MKI67", "TOP2A", "CCNB1", "CDK1", "BUB1", "PLK1", "AURKA", "CENPF", "TPX2", "KIF2C", "MCM10")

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
options(stringsAsFactors = FALSE, timeout = 1200)
set.seed(SEED)


#### STEP 1. Packages and helpers ##############################################

needed <- c("SummarizedExperiment", "GenomicRanges", "survival", "ggplot2", "data.table", "GEOquery", "Biobase")
missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing_pkgs, update = FALSE, ask = FALSE)
}
suppressPackageStartupMessages({ library(SummarizedExperiment); library(GenomicRanges); library(survival); library(ggplot2) })
strip <- function(x) sub("\\..*$", "", x)
lt    <- function(p) !is.na(p) & p < 0.05
zrow  <- function(m) { mu <- rowMeans(m, na.rm = TRUE); s <- apply(m, 1, sd, na.rm = TRUE); s[!is.finite(s) | s == 0] <- NA; (m - mu) / s }
save_plot <- function(p, name, w = 7, h = 5) {
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h)
}
# Cox per SD: beta and se (NA when it cannot be fitted)
cox_bs <- function(time, event, x, covar = NULL) {
  na2 <- c(beta = NA_real_, se = NA_real_)
  d <- data.frame(time = as.numeric(time), event = as.numeric(event), x = as.numeric(x))
  if (!is.null(covar)) d$cv <- as.numeric(covar)
  d <- d[stats::complete.cases(d) & d$time > 0, , drop = FALSE]
  if (nrow(d) < 30 || sum(d$event) < 10 || sd(d$x) == 0) return(na2)
  d$x <- as.numeric(scale(d$x)); if (!is.null(covar)) d$cv <- as.numeric(scale(d$cv))
  f <- if (is.null(covar)) Surv(time, event) ~ x else Surv(time, event) ~ x + cv
  fit <- tryCatch(suppressWarnings(coxph(f, data = d)), error = function(e) NULL)
  if (is.null(fit)) return(na2)
  cf <- summary(fit)$coefficients
  if (!is.finite(cf["x", "se(coef)"]) || cf["x", "se(coef)"] > 10) return(na2)
  c(beta = cf["x", "coef"], se = cf["x", "se(coef)"])
}
bs_p  <- function(b) if (any(is.na(b))) NA_real_ else 2 * pnorm(-abs(b[["beta"]] / b[["se"]]))
meta2 <- function(b1, b2) {          # fixed-effect pooling of two cohorts
  B <- rbind(b1, b2); B <- B[stats::complete.cases(B), , drop = FALSE]
  if (!nrow(B)) return(c(beta = NA, se = NA, z = NA, p = NA))
  w <- 1 / B[, "se"]^2; b <- sum(w * B[, "beta"]) / sum(w); s <- sqrt(1 / sum(w))
  c(beta = b, se = s, z = b / s, p = 2 * pnorm(-abs(b / s)))
}


#### STEP 2. Cohorts ###########################################################

se  <- readRDS(file.path("data", se_name)); rd <- as.data.frame(rowData(se)); rr <- rowRanges(se)
tum <- read.csv(find_file("data/TCGA_LUAD_tumor_clinical_expression.csv"))
tpm_t <- assay(se, "tpm_unstrand")[, tum$col_index]
id36  <- strip(rownames(se)); nm36 <- as.character(rd$gene_name); lnc36 <- rd$gene_type == "lncRNA"

res6 <- read.csv(find_file("results/06_meta_screen/three_cohort_meta_all_lncRNAs.csv"))
res6 <- res6[!duplicated(res6$gene_name), ]
cat("Expressed lncRNAs tested in Script 06:", nrow(res6), "| replicated:", sum(res6$replicated), "\n")

# TCGA log2 TPM of the expressed lncRNAs (rows = stripped Ensembl IDs)
e_ids <- strip(res6$gene_id)
Xt <- log2(as.matrix(tpm_t[match(e_ids, id36), , drop = FALSE]) + 1); rownames(Xt) <- e_ids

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
Xc <- case_means(e_ids); cases <- colnames(Xc)
clin <- readRDS(find_file("data/CPTAC3_clinical.rds")); mc <- match(cases, clin$submitter_id)
c_ev <- ifelse(tolower(clin$vital_status[mc]) == "dead", 1, ifelse(tolower(clin$vital_status[mc]) == "alive", 0, NA))
c_tt <- ifelse(c_ev == 1, suppressWarnings(as.numeric(clin$days_to_death[mc])),
               suppressWarnings(as.numeric(clin$days_to_last_follow_up[mc]))) / 30.44

# GEO GSE81089 adenocarcinomas
gse <- GEOquery::getGEO("GSE81089", GSEMatrix = TRUE, destdir = "data/GEO")[[1]]; pd <- Biobase::pData(gse)
ex  <- data.table::fread(list.files("data/GEO/GSE81089", pattern = "FPKM", full.names = TRUE)[1], data.table = FALSE)
gmat <- as.matrix(ex[, vapply(ex, is.numeric, logical(1))]); rownames(gmat) <- strip(as.character(ex[[1]])); gmat <- log2(gmat + 1)
gmat <- gmat[!duplicated(rownames(gmat)), , drop = FALSE]
tn  <- grep("normal", grep(":ch1$", colnames(pd), value = TRUE), ignore.case = TRUE, value = TRUE)[1]
pd2 <- pd[match(colnames(gmat), trimws(as.character(pd[[tn]]))), ]
g_norm <- grepl("N$", trimws(as.character(pd2[[tn]])))
g_sel  <- !g_norm & trimws(as.character(pd2[["histology:ch1"]])) %in% GEO_ADENO_CODE
g_ev <- suppressWarnings(as.numeric(as.character(pd2[["dead:ch1"]])))[g_sel]
g_tt <- (as.numeric(as.Date(trimws(pd2[["vital date:ch1"]]), format = "%Y-%m-%d") -
                    as.Date(trimws(pd2[["surgery date:ch1"]]), format = "%Y-%m-%d")) / 30.44)[g_sel]
Xg <- matrix(NA_real_, length(e_ids), sum(g_sel), dimnames = list(e_ids, NULL))
okg <- e_ids %in% rownames(gmat); Xg[okg, ] <- gmat[e_ids[okg], g_sel, drop = FALSE]
cat("Cohorts: TCGA", ncol(Xt), "| CPTAC", ncol(Xc), "| GEO adeno", ncol(Xg), "\n")

# proliferation score (TCGA, CPTAC)
p_ids  <- id36[match(PROLIF, nm36)]; p_ids <- p_ids[!is.na(p_ids)]
prolif_t <- colMeans(zrow(log2(as.matrix(tpm_t[match(p_ids, id36), ]) + 1)), na.rm = TRUE)
prolif_c <- colMeans(zrow(case_means(p_ids)), na.rm = TRUE)


#### STEP 3. Name mapping (current names + old GENCODE v22 names) ##############

v22_file <- "data/gencode.v22.long_noncoding_RNAs.gtf.gz"
if (!file.exists(v22_file)) try(download.file(V22_URL, v22_file, mode = "wb", quiet = TRUE), silent = TRUE)
v22map <- character(0)
if (file.exists(v22_file)) {
  con <- gzfile(v22_file, "r"); gl <- character(0)
  repeat { x <- readLines(con, n = 200000); if (!length(x)) break; gl <- c(gl, x[grepl("\tgene\t", x, fixed = TRUE)]) }
  close(con)
  v22map <- setNames(strip(sub('.*gene_id "([^"]+)".*', "\\1", gl)), toupper(sub('.*gene_name "([^"]+)".*', "\\1", gl)))
  cat("GENCODE v22 lncRNA names loaded for old-name mapping:", length(v22map), "\n")
} else message("GENCODE v22 file not available: old RP11-style names will stay unmapped")
cur_up <- toupper(nm36)
map_name <- function(x) {
  x <- trimws(x); x <- x[nzchar(x)]
  vapply(x, function(n) {
    if (grepl("^ENSG[0-9]+", toupper(n))) {                   # Ensembl gene IDs (some papers list these instead of names)
      k <- match(strip(toupper(n)), id36); return(if (!is.na(k) && lnc36[k]) nm36[k] else NA_character_)
    }
    k <- which(cur_up == toupper(n) & lnc36)[1]
    if (!is.na(k)) return(nm36[k])
    e <- v22map[toupper(n)]
    if (!is.na(e)) { k <- match(e, id36); if (!is.na(k)) return(nm36[k]) }
    NA_character_
  }, character(1), USE.NAMES = FALSE)
}
splitn <- function(s) if (is.na(s) || !nzchar(s)) character(0) else trimws(unlist(strsplit(s, "[;,]")))


#### STEP 4. Signatures (automatic extraction + manual corrections) ############

cur <- read.csv(find_file("results/10_published_signatures/10a_curation_sheet.csv"), colClasses = "character")
sig <- list(); skipped <- c(no_names = 0, excluded = 0, under_2_mapped = 0)
for (i in seq_len(nrow(cur))) {
  r <- cur[i, ]; chk <- trimws(ifelse(is.na(r$check_signature), "", r$check_signature))
  if (tolower(chk) == "exclude") { skipped["excluded"] <- skipped["excluded"] + 1; next }
  if (nzchar(chk) && tolower(chk) != "ok") { raw <- splitn(chk); tier <- "high"; src <- "manual"
  } else if (isTRUE(as.numeric(r$n_signature_lncRNAs) >= 2)) {
    raw <- splitn(r$signature_lncRNAs)
    tier <- if (r$confidence == "high" || tolower(chk) == "ok") "high" else if (r$confidence == "medium") "medium" else "low"
    src <- r$signature_source
  } else {
    old <- splitn(r$old_or_unmapped_names)
    if (length(old) >= 2 && length(old) <= MAX_SIG) { raw <- old; tier <- "medium"; src <- "old names mapped (v22)"
    } else { skipped["no_names"] <- skipped["no_names"] + 1; next }
  }
  mem <- unique(na.omit(map_name(raw)))
  if (length(mem) < 2) { skipped["under_2_mapped"] <- skipped["under_2_mapped"] + 1; next }
  sig[[length(sig) + 1]] <- list(pmid = r$pmid, year = r$year, theme = r$theme, tier = tier, source = src,
                                 external = r$uses_external_cohort, members = mem)
}
S <- data.frame(pmid = vapply(sig, `[[`, "", "pmid"), year = vapply(sig, `[[`, "", "year"),
                theme = vapply(sig, `[[`, "", "theme"), tier = vapply(sig, `[[`, "", "tier"),
                source = vapply(sig, `[[`, "", "source"), external = vapply(sig, `[[`, "", "external"),
                n_members = vapply(sig, function(s) length(s$members), 1),
                members = vapply(sig, function(s) paste(s$members, collapse = "; "), ""))
L <- do.call(rbind, lapply(sig, function(s) data.frame(pmid = s$pmid, theme = s$theme, tier = s$tier, lncRNA = s$members)))
main <- S$tier %in% c("high", "medium")
cat("Signatures usable:", nrow(S), "(main analysis, high+medium:", sum(main), ") | skipped:",
    paste(names(skipped), skipped, sep = " = ", collapse = ", "), "\n")


#### STEP 5. Every published lncRNA: expressed? prognostic? replicated? clean? #

pc     <- which(rd$gene_type == "protein_coding")
pc_chr <- as.character(seqnames(rr))[pc]; pc_str <- as.character(strand(rr))[pc]; pc_s <- start(rr)[pc]; pc_e <- end(rr)[pc]
same_strand_inside <- function(gi) {
  chr <- as.character(seqnames(rr))[gi]; st <- as.character(strand(rr))[gi]; s <- start(rr)[gi]; e <- end(rr)[gi]
  any(pc_chr == chr & pc_str == st & pc_s <= e & pc_e >= s)
}
lncs <- sort(unique(L$lncRNA[L$tier %in% c("high", "medium")]))
ST <- data.frame(lncRNA = lncs)
ST$n_signatures <- vapply(lncs, function(l) length(unique(L$pmid[L$lncRNA == l & L$tier %in% c("high", "medium")])), 1)
ST$n_themes     <- vapply(lncs, function(l) length(setdiff(unique(L$theme[L$lncRNA == l & L$tier %in% c("high", "medium")]), "other")), 1)
k6 <- match(ST$lncRNA, res6$gene_name)
ST$expressed <- !is.na(k6)
ST$TCGA_HR <- res6$TCGA_HR[k6]; ST$TCGA_p <- res6$TCGA_p[k6]
ST$CPTAC_HR <- res6$CPTAC_HR[k6]; ST$CPTAC_p <- res6$CPTAC_p[k6]; ST$GEO_HR <- res6$GEO_HR[k6]; ST$GEO_p <- res6$GEO_p[k6]
ST$meta_HR <- res6$meta_HR[k6]; ST$meta_fdr <- res6$meta_fdr[k6]; ST$replicated <- res6$replicated[k6] %in% TRUE
gi <- match(ST$lncRNA, nm36)
ST$inside_coding_gene_same_strand <- vapply(gi, function(g) if (is.na(g)) NA else same_strand_inside(g), NA)
message("Proliferation checks for ", sum(ST$replicated), " replicated published lncRNAs ...")
ST$TCGA_p_adj_prolif <- NA_real_; ST$CPTAC_p_adj_prolif <- NA_real_
for (j in which(ST$replicated)) {
  id <- strip(res6$gene_id[k6[j]])
  ST$TCGA_p_adj_prolif[j]  <- bs_p(cox_bs(tum$OS_months, tum$OS, Xt[id, ], prolif_t))
  ST$CPTAC_p_adj_prolif[j] <- bs_p(cox_bs(c_tt, c_ev, Xc[id, ], prolif_c))
}
ST$status <- ifelse(!ST$expressed, "1 not expressed in LUAD (median TPM < 1)",
             ifelse(!lt(ST$TCGA_p), "2 not prognostic in TCGA",
             ifelse(!ST$replicated, "3 TCGA only, fails replication",
             ifelse(ST$inside_coding_gene_same_strand %in% TRUE, "4 replicates, but inside a coding gene",
             ifelse(!lt(ST$TCGA_p_adj_prolif) & !lt(ST$CPTAC_p_adj_prolif), "5 replicates, explained by proliferation",
                    "6 replicates, clean")))))
ST <- ST[order(-ST$n_signatures, ST$lncRNA), ]
write.csv(ST, file.path(out_dir, "10b_published_lncRNA_status.csv"), row.names = FALSE)

uses <- merge(L[L$tier %in% c("high", "medium"), ], ST[, c("lncRNA", "status")], by = "lncRNA")


#### STEP 6. Re-score every signature in CPTAC and GEO #########################

sgn_all <- setNames(sign(res6$TCGA_beta), e_ids); sgn_all[is.na(sgn_all)] <- 0
Zt <- zrow(Xt); Zc <- zrow(Xc); Zg <- zrow(Xg)
pool <- unique(e_ids[sgn_all != 0 & rowSums(!is.na(Xc)) >= 30 & rowSums(!is.na(Xg)) >= 30])
cat("lncRNAs measured in all three cohorts (pool for scores and random sets):", length(pool), "\n")
score_of <- function(Z, ids) colMeans(Z[ids, , drop = FALSE] * sgn_all[ids], na.rm = TRUE)
test_set <- function(ids) {
  bt <- cox_bs(tum$OS_months, tum$OS, score_of(Zt, ids))
  bc <- cox_bs(c_tt, c_ev, score_of(Zc, ids)); bg <- cox_bs(g_tt, g_ev, score_of(Zg, ids))
  m  <- meta2(bc, bg)
  c(TCGA_HR = exp(bt[["beta"]]), TCGA_p = bs_p(bt), CPTAC_HR = exp(bc[["beta"]]), CPTAC_p = bs_p(bc),
    GEO_HR = exp(bg[["beta"]]), GEO_p = bs_p(bg), ext_HR = exp(m[["beta"]]), ext_z = m[["z"]], ext_p = m[["p"]])
}
message("Re-scoring ", nrow(S), " signatures ...")
RS <- do.call(rbind, lapply(seq_len(nrow(S)), function(i) {
  mem_ids <- strip(res6$gene_id[match(sig[[i]]$members, res6$gene_name)]); mem_ids <- mem_ids[!is.na(mem_ids)]
  use <- intersect(mem_ids, pool)
  ok  <- length(use) >= 2 && length(use) / S$n_members[i] >= MIN_COVERAGE
  out <- if (ok) test_set(use) else setNames(rep(NA_real_, 9), c("TCGA_HR", "TCGA_p", "CPTAC_HR", "CPTAC_p", "GEO_HR", "GEO_p", "ext_HR", "ext_z", "ext_p"))
  data.frame(S[i, ], n_measured = length(use), testable = ok, t(out))
}))
RS$replicates_externally <- RS$testable & lt(RS$ext_p) & RS$ext_HR > 1


#### STEP 7. Random lncRNA sets: the benchmark #################################

sizes <- sort(unique(RS$n_measured[RS$testable & RS$tier %in% c("high", "medium")]))
message("Random benchmark: ", N_RANDOM, " sets x ", length(sizes), " sizes (slowest step) ...")
RB <- do.call(rbind, lapply(sizes, function(k) {
  z <- t(vapply(seq_len(N_RANDOM), function(r) test_set(sample(pool, k))[c("TCGA_p", "ext_HR", "ext_z", "ext_p")], numeric(4)))
  data.frame(k = k, TCGA_p = z[, 1], ext_HR = z[, 2], ext_z = z[, 3], ext_p = z[, 4])
}))
RS$random_percentile <- NA_real_
for (i in which(RS$testable & RS$n_measured %in% sizes)) {
  rz <- RB$ext_z[RB$k == RS$n_measured[i]]
  RS$random_percentile[i] <- mean(rz >= RS$ext_z[i], na.rm = TRUE)   # share of random sets doing as well or better
}
RS$beats_random <- !is.na(RS$random_percentile) & RS$random_percentile < 0.05
write.csv(RS, file.path(out_dir, "10b_signature_rescoring.csv"), row.names = FALSE)
RBs <- aggregate(cbind(TCGA_sig = lt(TCGA_p), ext_replicates = lt(ext_p) & ext_HR > 1) ~ k, data = RB, FUN = mean)
write.csv(RBs, file.path(out_dir, "10b_random_benchmark_by_size.csv"), row.names = FALSE)


#### STEP 8. Plots #############################################################

st_tab <- as.data.frame(table(ST$status)); names(st_tab) <- c("status", "lncRNAs")
st_tab$uses <- as.integer(table(factor(uses$status, levels = st_tab$status)))
st_tab$label <- sub("^[0-9] ", "", st_tab$status)
save_plot(ggplot(st_tab, aes(x = uses, y = reorder(label, -as.integer(substr(status, 1, 1))))) +
  geom_col(fill = "#4C72B0") + geom_text(aes(label = sprintf("%d uses (%d lncRNAs)", uses, lncRNAs)), hjust = -0.05, size = 3) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.45))) +
  labs(title = "What published LUAD lncRNA signatures are made of",
       subtitle = "Each use of a lncRNA in a published signature, by what our three-cohort test found",
       x = "Uses in published signatures", y = NULL) + theme_classic(base_size = 11), "10b_1_lncRNA_status", w = 9, h = 4)
tt <- RS[RS$testable & RS$tier %in% c("high", "medium"), ]
bench <- rbind(data.frame(set = "Published signatures", ext_z = tt$ext_z),
               data.frame(set = "Random lncRNA sets (same sizes)", ext_z = RB$ext_z))
save_plot(ggplot(bench, aes(ext_z, fill = set)) + geom_density(alpha = 0.45, colour = NA) +
  geom_vline(xintercept = qnorm(0.975), linetype = 2, colour = "grey40") +
  scale_fill_manual(values = c("Published signatures" = "#C44E52", "Random lncRNA sets (same sizes)" = "grey60")) +
  labs(title = "External validation: published signatures vs random lncRNA sets",
       subtitle = "z of the pooled CPTAC + GSE81089 hazard ratio; dashed line = p 0.05",
       x = "External z (higher = stronger risk association)", y = "Density", fill = NULL) +
  theme_classic(base_size = 11) + theme(legend.position = "bottom"), "10b_2_published_vs_random", w = 7, h = 5)
top <- head(ST[ST$n_signatures >= 5, ], 20)
if (nrow(top)) save_plot(ggplot(top, aes(n_themes, reorder(lncRNA, n_themes), fill = sub("^[0-9] ", "", status))) +
  geom_col() + labs(title = "The same lncRNAs reappear under different themes",
                    subtitle = "Most-reused lncRNAs: number of distinct signature themes (cuproptosis, immune ...)",
                    x = "Distinct themes", y = NULL, fill = "Three-cohort test") +
  theme_classic(base_size = 11) + theme(legend.position = "bottom", legend.direction = "vertical"), "10b_3_theme_hopping", w = 8, h = 7)


#### STEP 9. Key results #######################################################

cat("\n================ KEY RESULTS (Script 10B) ================\n")
cat("Signatures used:", nrow(S), "| main (high+medium):", sum(main), "| from old names:", sum(S$source == "old names mapped (v22)"),
    "| manual corrections:", sum(S$source == "manual"), "\n")
cat("Distinct published lncRNAs (main):", nrow(ST), "| total uses:", nrow(uses), "\n")
cat("\n-- What the published lncRNAs are (distinct lncRNAs and uses) --\n"); print(st_tab[, c("status", "lncRNAs", "uses")], row.names = FALSE, right = FALSE)
cat(sprintf("\nShare of uses that replicate cleanly: %.0f%%\n", 100 * mean(uses$status == "6 replicates, clean")))
cat("\n-- Most-reused lncRNAs (>= 8 signatures) --\n")
print(ST[ST$n_signatures >= 8, c("lncRNA", "n_signatures", "n_themes", "TCGA_HR", "meta_HR", "status")], digits = 3, row.names = FALSE, right = FALSE)
cat("\n-- Signature re-scoring (main analysis) --\n")
cat("Testable (>= 60% of lncRNAs measured in all cohorts):", nrow(tt), "of", sum(main), "\n")
cat(sprintf("Significant in TCGA (their own data): %.0f%% | replicate externally (CPTAC+GEO, p < 0.05): %.0f%% | beat 95%% of random sets: %.0f%%\n",
            100 * mean(lt(tt$TCGA_p) & tt$TCGA_HR > 1), 100 * mean(tt$replicates_externally), 100 * mean(tt$beats_random)))
cat(sprintf("Random lncRNA sets, same procedure: significant in TCGA %.0f%% | replicate externally %.0f%%\n",
            100 * mean(lt(RB$TCGA_p)), 100 * mean(lt(RB$ext_p) & RB$ext_HR > 1, na.rm = TRUE)))
cat(sprintf("Median external z: published %.2f vs random %.2f (Wilcoxon p = %s)\n", median(tt$ext_z, na.rm = TRUE),
            median(RB$ext_z, na.rm = TRUE), signif(suppressWarnings(wilcox.test(tt$ext_z, RB$ext_z))$p.value, 3)))
cat("By external cohort use in the original paper (TRUE = authors used GEO/CPTAC/ICGC):\n")
print(aggregate(cbind(replicates = replicates_externally, beats_random = beats_random) ~ external, data = tt, FUN = mean), digits = 2)
cat("\n-- Our candidates --\n")
print(ST[ST$lncRNA %in% c("MHENCR", "AC092718.4", "LINC-PINT"), c("lncRNA", "n_signatures", "status")], row.names = FALSE, right = FALSE)
cat("\nFiles and figures are in:", file.path(getwd(), out_dir), "\n")
