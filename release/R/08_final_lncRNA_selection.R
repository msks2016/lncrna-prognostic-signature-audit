###############################################################################
##  CODE RELEASE COPY - Paper 1 (re-test of published LUAD lncRNA signatures)
##  Pipeline step 08 of 14  |  execute via:  Rscript release/run_all.R
##  CANONICAL SOURCE: lncRNA/08_final_lncRNA_selection.R
##  INPUTS  : se.rds; results/06_meta_screen/three_cohort_meta_REPLICATED.csv; CPTAC; CCLE
##  OUTPUTS : results/08_final_selection/final_selection_69_lncRNAs.csv
##  CHANGED : this header and the PROJECT_ROOT path block only. No analysis
##            code, threshold or output filename was modified.
##  PATHS   : set PROJECT_ROOT (env var) or run from the repository root.
###############################################################################
###############################################################################
# Script 08 - Final lncRNA selection: remove locus artefacts and passengers
#
# Script 07 showed that AC092718.4 lies INSIDE the CENPN gene on the same
# strand, so its signal cannot be separated from CENPN. This script checks
# all 69 replicated lncRNAs from Script 06 for the same problems at once:
#   Q1  Locus: does it overlap a protein-coding gene on the SAME strand
#       (excluded), or is it intergenic / divergent / antisense (kept)?
#   Q2  Is its prognostic value independent of the proliferation score and of
#       its co-expressed neighbour, in TCGA and in CPTAC?
#   Q3  Is it made by tumour cells (positive correlation with purity) rather
#       than by stroma or immune cells?
#   Q4  Is it expressed in common LUAD lab cell lines (CCLE)?
#   Q5  Novelty (PubMed counts from Script 06; manual check follows).
# Output: a ranked table and genome-browser links for the top candidates.
#
# Needs: outputs of Scripts 01, 02, 05 and 06 (no new downloads).
# Run time: ~2-5 minutes.  HOW TO RUN: Cmd+Shift+Enter.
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

DIV_DIST      <- 5000    # divergent: opposite-strand protein-coding TSS within 5 kb
READTHRU_DIST <- 10000   # same-strand gene ending <= 10 kb upstream: possible read-through
UPSTREAM_DIST <- 2000    # same-strand gene starting <= 2 kb downstream: possible alternative start
LAB_LINES     <- c("A549", "NCIH1299", "NCIH1975", "PC14", "NCIH460", "HCC827", "CALU3",
                   "NCIH358", "NCIH23", "NCIH1650", "NCIH441", "HCC4006")   # PC14 = PC-9 in CCLE
LAB_MIN_TPM   <- 2       # "expressed" in a cell line
LAB_MIN_LINES <- 3       # must be expressed in at least this many lab lines
PROLIF <- c("MKI67", "TOP2A", "CCNB1", "CDK1", "BUB1", "PLK1", "AURKA", "CENPF", "TPX2", "KIF2C", "MCM10")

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
out_dir <- "results/08_final_selection"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
options(stringsAsFactors = FALSE)


#### STEP 1. Packages ##########################################################

needed <- c("SummarizedExperiment", "GenomicRanges", "survival", "data.table")
missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing_pkgs, update = FALSE, ask = FALSE)
}
suppressPackageStartupMessages({
  library(SummarizedExperiment); library(GenomicRanges); library(survival)
})
strip <- function(x) sub("\\..*$", "", x)
lt    <- function(p) !is.na(p) & p < 0.05
sp    <- function(a, b) suppressWarnings(cor(a, b, method = "spearman", use = "complete.obs"))

# Cox model: HR per SD of the lncRNA, optionally adjusted for one covariate
cox_lnc <- function(time, event, lnc, covar = NULL) {
  d <- data.frame(time = as.numeric(time), event = as.numeric(event), lnc = as.numeric(lnc))
  if (!is.null(covar)) d$cov <- as.numeric(covar)
  d <- d[stats::complete.cases(d) & d$time > 0, , drop = FALSE]
  if (nrow(d) < 30 || sum(d$event) < 10 || sd(d$lnc) == 0) return(c(HR = NA, p = NA))
  d$lnc <- as.numeric(scale(d$lnc))
  if (!is.null(covar)) d$cov <- as.numeric(scale(d$cov))
  f <- if (is.null(covar)) Surv(time, event) ~ lnc else Surv(time, event) ~ lnc + cov
  fit <- tryCatch(suppressWarnings(coxph(f, data = d)), error = function(e) NULL)
  if (is.null(fit)) return(c(HR = NA, p = NA))
  cf <- summary(fit)$coefficients
  if (!is.finite(cf["lnc", "se(coef)"]) || cf["lnc", "se(coef)"] > 10) return(c(HR = NA, p = NA))
  c(HR = exp(cf["lnc", "coef"]), p = cf["lnc", "Pr(>|z|)"])
}


#### STEP 2. Load TCGA, CPTAC, CCLE and the Script 06 list #####################

se    <- readRDS(file.path("data", se_name))
rd    <- as.data.frame(rowData(se)); rr <- rowRanges(se)
tum   <- read.csv(find_file("data/TCGA_LUAD_tumor_clinical_expression.csv"))
tpm_t <- assay(se, "tpm_unstrand")[, tum$col_index]
lx    <- function(id) log2(as.numeric(tpm_t[id, ]) + 1)

res <- read.csv(find_file("results/06_meta_screen/three_cohort_meta_REPLICATED.csv"))
gi_all <- match(res$gene_id, rownames(se))
if (any(is.na(gi_all))) stop("Some Script 06 gene IDs were not found in the TCGA object")
cat("\nReplicated lncRNAs from Script 06:", nrow(res), "\n")

# CPTAC tumours (one value per case)
cptac  <- readRDS(find_file("data/CPTAC_LUAD_STAR_tpm.rds"))
cm     <- cptac$meta
lg     <- as.matrix(log2(cptac$tpm + 1)); lg_ids <- strip(rownames(lg))
tum_f  <- cm$sample_type == "Primary Tumor"; tum_f[is.na(tum_f)] <- FALSE
cases  <- sort(unique(cm$case[tum_f]))
cmean  <- function(id) {
  r <- match(strip(id), lg_ids)
  if (is.na(r)) return(rep(NA_real_, length(cases)))
  v <- tapply(as.numeric(lg[r, tum_f]), cm$case[tum_f], function(z) mean(z, na.rm = TRUE))
  as.numeric(v[cases])
}
clin <- readRDS(find_file("data/CPTAC3_clinical.rds"))
mc   <- match(cases, clin$submitter_id)
c_ev <- ifelse(tolower(clin$vital_status[mc]) == "dead", 1, ifelse(tolower(clin$vital_status[mc]) == "alive", 0, NA))
c_tt <- ifelse(c_ev == 1, suppressWarnings(as.numeric(clin$days_to_death[mc])),
               suppressWarnings(as.numeric(clin$days_to_last_follow_up[mc]))) / 30.44
cat("CPTAC tumours:", length(cases), "| deaths:", sum(c_ev == 1 & c_tt > 0, na.rm = TRUE), "\n")

# proliferation score = mean z-score of 11 cell-cycle genes
p_ids <- rownames(se)[match(PROLIF, rd$gene_name)]; p_ids <- p_ids[!is.na(p_ids)]
prolif_tcga  <- colMeans(t(scale(t(log2(as.matrix(tpm_t[p_ids, ]) + 1)))), na.rm = TRUE)
Pc           <- sapply(p_ids, cmean)
prolif_cptac <- rowMeans(scale(Pc), na.rm = TRUE)

# CCLE: expression in common LUAD lab cell lines
lab_tab <- matrix(NA_real_, nrow(res), length(LAB_LINES), dimnames = list(NULL, LAB_LINES))
ccle_file <- tryCatch(find_file("data/CCLE_RNAseq_rsem_genes_tpm_20180929.txt.gz"), error = function(e) NA)
if (!is.na(ccle_file)) {
  hdr  <- names(data.table::fread(ccle_file, nrows = 0))
  labc <- paste0(LAB_LINES, "_LUNG"); have <- labc %in% hdr
  cc   <- data.table::fread(ccle_file, select = c(hdr[1], labc[have]), data.table = FALSE)
  cr   <- match(strip(res$gene_id), strip(cc[[1]])); ok <- !is.na(cr)
  lab_tab[ok, have] <- as.matrix(cc[cr[ok], labc[have], drop = FALSE])
} else message("CCLE file not found: the cell-line criterion will be skipped")


#### STEP 3. Locus classification against protein-coding genes ################

pc     <- which(rd$gene_type == "protein_coding")
pc_chr <- as.character(seqnames(rr))[pc]; pc_str <- as.character(strand(rr))[pc]
pc_s   <- start(rr)[pc]; pc_e <- end(rr)[pc]; pc_name <- as.character(rd$gene_name[pc])
pc_tss <- ifelse(pc_str == "+", pc_s, pc_e)

classify <- function(gi) {
  chr <- as.character(seqnames(rr))[gi]; st <- as.character(strand(rr))[gi]
  s <- start(rr)[gi]; e <- end(rr)[gi]; tss <- if (st == "+") s else e
  onc  <- pc_chr == chr
  ov   <- onc & pc_s <= e & pc_e >= s
  same <- ov & pc_str == st                                   # inside / overlapping, same strand
  anti <- ov & pc_str != st                                   # overlapping, opposite strand
  divg <- onc & pc_str != st & abs(pc_tss - tss) <= DIV_DIST  # head-to-head promoter pair
  if (st == "+") {
    rt  <- onc & pc_str == "+" & pc_e < s & (s - pc_e) <= READTHRU_DIST
    up5 <- onc & pc_str == "+" & pc_s > e & (pc_s - e) <= UPSTREAM_DIST
  } else {
    rt  <- onc & pc_str == "-" & pc_s > e & (pc_s - e) <= READTHRU_DIST
    up5 <- onc & pc_str == "-" & pc_e < s & (s - pc_e) <= UPSTREAM_DIST
  }
  dist <- ifelse(onc, pmax(0, pmax(pc_s - e, s - pc_e)), Inf); nn <- which.min(dist)
  cls <- if (any(same)) "sense_overlapping" else if (any(divg)) "divergent" else
         if (any(anti)) "antisense_overlapping" else if (any(rt)) "downstream_same_strand" else
         if (any(up5)) "upstream_same_strand" else if (min(dist) <= 10000) "nearby_other" else "intergenic"
  hit <- if (any(same)) same else if (any(divg)) divg else if (any(anti)) anti else
         if (any(rt)) rt else if (any(up5)) up5 else seq_along(pc) == nn
  list(class = cls, partner = paste(unique(pc_name[hit]), collapse = ";"),
       nearest_pc = pc_name[nn], nearest_pc_kb = round(min(dist) / 1000, 1),
       span_kb = round((e - s + 1) / 1000, 2), chr = chr, start = s, end = e, strand = st)
}


#### STEP 4. Test every replicated lncRNA ######################################

message("Testing ", nrow(res), " lncRNAs ...")
out <- vector("list", nrow(res))
for (i in seq_len(nrow(res))) {
  id  <- res$gene_id[i]; loc <- classify(gi_all[i])
  x_t <- lx(id); x_c <- cmean(id)
  nb  <- res$top_neighbour[i]
  nb_id <- if (is.na(nb) || nb == "") NA else rownames(se)[match(nb, rd$gene_name)]
  na2 <- c(HR = NA, p = NA)
  a_t <- cox_lnc(tum$OS_months, tum$OS, x_t)
  p_t <- cox_lnc(tum$OS_months, tum$OS, x_t, prolif_tcga)
  n_t <- if (is.na(nb_id)) na2 else cox_lnc(tum$OS_months, tum$OS, x_t, lx(nb_id))
  a_c <- cox_lnc(c_tt, c_ev, x_c)
  p_c <- cox_lnc(c_tt, c_ev, x_c, prolif_cptac)
  n_c <- if (is.na(nb_id)) na2 else cox_lnc(c_tt, c_ev, x_c, cmean(nb_id))
  labv <- lab_tab[i, ]
  out[[i]] <- data.frame(
    gene_name = res$gene_name[i], role = ifelse(res$meta_HR[i] > 1, "oncogenic", "protective"),
    locus_class = loc$class, partner = loc$partner, nearest_pc = loc$nearest_pc,
    nearest_pc_kb = loc$nearest_pc_kb, span_kb = loc$span_kb,
    chr = loc$chr, start = loc$start, end = loc$end, strand = loc$strand,
    TCGA_rho_prolif = sp(x_t, prolif_tcga), TCGA_rho_purity = sp(x_t, tum$purity),
    CPTAC_rho_prolif = sp(x_c, prolif_cptac),
    TCGA_HR = a_t[["HR"]], TCGA_p = a_t[["p"]],
    TCGA_HR_adj_prolif = p_t[["HR"]], TCGA_p_adj_prolif = p_t[["p"]],
    TCGA_HR_adj_nbr = n_t[["HR"]], TCGA_p_adj_nbr = n_t[["p"]],
    CPTAC_HR = a_c[["HR"]], CPTAC_p = a_c[["p"]],
    CPTAC_HR_adj_prolif = p_c[["HR"]], CPTAC_p_adj_prolif = p_c[["p"]],
    CPTAC_HR_adj_nbr = n_c[["HR"]], CPTAC_p_adj_nbr = n_c[["p"]],
    lab_lines_ge2 = sum(labv >= LAB_MIN_TPM, na.rm = TRUE),
    A549_TPM = labv[["A549"]], PC9_TPM = labv[["PC14"]], H1299_TPM = labv[["NCIH1299"]],
    H1975_TPM = labv[["NCIH1975"]])
}
sel  <- do.call(rbind, out)
keep <- intersect(c("meta_HR", "meta_p", "GEO_HR", "GEO_p", "TCGA_multi_p", "TCGA_paired_log2FC",
                    "TCGA_paired_padj", "TCGA_median_TPM", "CCLE_lung_median_TPM", "top_neighbour",
                    "top_neighbour_rho", "pubmed_any", "pubmed_lung"), names(res))
sel  <- cbind(sel, res[, keep])


#### STEP 5. Exclusions, flags and score #######################################

no_nbr <- is.na(sel$top_neighbour) | sel$top_neighbour == ""
sel$de_consistent <- lt(sel$TCGA_paired_padj) & sign(sel$TCGA_paired_log2FC) == sign(log(sel$meta_HR))
sel$de_consistent[is.na(sel$de_consistent)] <- FALSE
txt <- function(m) { m[is.na(m)] <- FALSE; apply(m, 1, function(r) paste(colnames(m)[r], collapse = "; ")) }

ex <- cbind(
  "inside a protein-coding gene (same strand)" = sel$locus_class == "sense_overlapping",
  "already studied in lung (check manually)"   = !is.na(sel$pubmed_lung) & sel$pubmed_lung > 2,
  "low in lab cell lines" = if (is.na(ccle_file)) rep(FALSE, nrow(sel)) else sel$lab_lines_ge2 < LAB_MIN_LINES)
sel$exclude_reason <- txt(ex)
sel$eligible <- sel$exclude_reason == ""

fl <- cbind(
  "possible read-through of upstream gene"        = sel$locus_class == "downstream_same_strand",
  "possible alternative start of downstream gene" = sel$locus_class == "upstream_same_strand",
  "prognosis explained by proliferation"          = !lt(sel$TCGA_p_adj_prolif) & !lt(sel$CPTAC_p_adj_prolif),
  "prognosis overlaps neighbour"                  = !no_nbr & !lt(sel$TCGA_p_adj_nbr) & !lt(sel$CPTAC_p_adj_nbr),
  "higher in stroma/immune cells"                 = !is.na(sel$TCGA_rho_purity) & sel$TCGA_rho_purity < -0.2,
  "short locus (<1 kb)"                           = sel$span_kb < 1)
sel$flags <- txt(fl)

# score 0-9: independence (4), clean locus, tumour vs normal, GEO, novelty, cell lines
sel$score <- lt(sel$TCGA_p_adj_prolif) + lt(sel$CPTAC_p_adj_prolif) +
  (no_nbr | lt(sel$TCGA_p_adj_nbr)) + (no_nbr | lt(sel$CPTAC_p_adj_nbr)) +
  (sel$locus_class %in% c("intergenic", "divergent", "antisense_overlapping")) +
  sel$de_consistent + lt(sel$GEO_p) + (is.na(sel$pubmed_lung) | sel$pubmed_lung == 0) +
  (sel$lab_lines_ge2 >= 8)
sel <- sel[order(!sel$eligible, -sel$score, sel$meta_p), ]
sel$ucsc <- sprintf("https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=%s:%d-%d",
                    sel$chr, as.integer(sel$start) - 20000L, as.integer(sel$end) + 20000L)
write.csv(sel, file.path(out_dir, "final_selection_69_lncRNAs.csv"), row.names = FALSE)


#### STEP 6. Key results #######################################################

el <- sel[sel$eligible, ]
cat("\n================ KEY RESULTS (Script 08) ================\n")
cat("\n-- Locus class of the", nrow(sel), "replicated lncRNAs --\n"); print(table(sel$locus_class))
cat("\nEligible:", nrow(el), "| excluded:", sum(!sel$eligible), "\n")

cat("\n-- TOP eligible: survival independence (p values; adj = adjusted) --\n")
print(head(el[, c("gene_name", "role", "locus_class", "partner", "span_kb", "meta_HR", "meta_p", "GEO_p",
                  "TCGA_p_adj_prolif", "CPTAC_p_adj_prolif", "TCGA_p_adj_nbr", "CPTAC_p_adj_nbr", "score")], 15),
      digits = 3, row.names = FALSE)
cat("\n-- TOP eligible: biology, cell lines, novelty --\n")
print(head(el[, c("gene_name", "TCGA_rho_prolif", "TCGA_rho_purity", "de_consistent", "TCGA_paired_log2FC",
                  "TCGA_median_TPM", "lab_lines_ge2", "A549_TPM", "PC9_TPM", "H1299_TPM", "H1975_TPM",
                  "pubmed_lung")], 15), digits = 3, row.names = FALSE)
cat("\n-- TOP eligible: warning flags --\n")
print(head(el[, c("gene_name", "flags")], 15), row.names = FALSE, right = FALSE)

cat("\n-- Excluded --\n")
print(sel[!sel$eligible, c("gene_name", "role", "locus_class", "partner", "exclude_reason")],
      row.names = FALSE, right = FALSE)

cat("\n-- Previous finalists --\n")
print(sel[sel$gene_name %in% c("AC092718.4", "AC091057.1", "AL109811.2", "MHENCR"),
          c("gene_name", "locus_class", "partner", "TCGA_p_adj_prolif", "CPTAC_p_adj_prolif",
            "TCGA_p_adj_nbr", "CPTAC_p_adj_nbr", "score", "exclude_reason")], digits = 3, row.names = FALSE)

cat("\n-- Genome-browser links for the top 5 eligible (open each one) --\n")
for (k in seq_len(min(5, nrow(el)))) cat(el$gene_name[k], ":", el$ucsc[k], "\n")
cat("\nFull table:", file.path(getwd(), out_dir, "final_selection_69_lncRNAs.csv"), "\n")
