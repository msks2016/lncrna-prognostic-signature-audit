###############################################################################
##  CODE RELEASE COPY - Paper 1 (re-test of published LUAD lncRNA signatures)
##  Pipeline step 09 of 14  |  execute via:  Rscript release/run_all.R
##  CANONICAL SOURCE: lncRNA/09_MHENCR_biology.R
##  INPUTS  : se.rds; tumor table; CPTAC; data/GEO/GSE81089/; data/h.all.v2023.2.Hs.symbols.gmt
##  OUTPUTS : results/09_MHENCR_biology/
##  CHANGED : this header and the PROJECT_ROOT path block only. No analysis
##            code, threshold or output filename was modified.
##  PATHS   : set PROJECT_ROOT (env var) or run from the repository root.
###############################################################################
###############################################################################
# Script 09 - MHENCR: what does it mark, and in which patients?
#
# Decides which phenotype the wet lab should test. Five questions:
#   Q1  Which pathways go with MHENCR in TCGA once tumour purity is removed?
#       (raw and purity-adjusted co-expression GSEA, Hallmark + GO BP)
#   Q2  Which of those also hold in lung cancer CELL LINES (CCLE, no stroma)?
#       Pathways enriched in both = a tumour-cell program.
#   Q3  Hallmark program scores vs MHENCR in TCGA (purity-adjusted), CPTAC, GEO
#   Q4  Clinical associations: T, N, M stage, smoking, CPTAC stage,
#       EGFR / KRAS / TP53 / STK11 / KEAP1 mutation
#   Q5  Survival in subgroups (OS and PFI) with interaction tests
#
# Needs: outputs of Scripts 01, 02, 05, 06 (CCLE file from Script 05).
# Downloads (one time, cached): MSigDB Hallmark file (~0.1 MB), TCGA clinical
# table (~1 min), TCGA somatic mutations (~5-10 min; set RUN_MUTATIONS <- FALSE
# to skip).
# Run time: ~15-25 minutes.  HOW TO RUN: Cmd+Shift+Enter.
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
LEAD           <- "MHENCR"
NEIGHBOUR      <- "GMEB2"
GEO_ADENO_CODE <- "2"
RUN_MUTATIONS  <- TRUE
MIN_TPM        <- 1      # genes used for co-expression: median TPM >= 1
NE_MAX         <- 3      # CCLE: drop neuroendocrine (SCLC-like) lines above this score
MUT_GENES      <- c("EGFR", "KRAS", "TP53", "STK11", "KEAP1")
HALLMARKS_SHOW <- c("EPITHELIAL_MESENCHYMAL_TRANSITION", "ANGIOGENESIS", "APICAL_JUNCTION", "HYPOXIA",
                    "GLYCOLYSIS", "OXIDATIVE_PHOSPHORYLATION", "G2M_CHECKPOINT", "E2F_TARGETS",
                    "TNFA_SIGNALING_VIA_NFKB", "INTERFERON_GAMMA_RESPONSE", "KRAS_SIGNALING_UP", "TGF_BETA_SIGNALING")
HALLMARK_URL   <- "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2023.2.Hs/h.all.v2023.2.Hs.symbols.gmt"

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
out_dir <- file.path("results", paste0("09_", LEAD, "_biology"))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
options(timeout = 3600, stringsAsFactors = FALSE)


#### STEP 1. Packages ##########################################################

needed <- c("SummarizedExperiment", "survival", "ggplot2", "data.table", "clusterProfiler", "org.Hs.eg.db",
            "GEOquery", "Biobase", "TCGAbiolinks")
missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing_pkgs, update = FALSE, ask = FALSE)
}
suppressPackageStartupMessages({ library(SummarizedExperiment); library(survival); library(ggplot2) })
strip <- function(x) sub("\\..*$", "", x)
save_plot <- function(p, name, w = 6, h = 5) {
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h)
}
# Spearman correlation, and partial Spearman adjusted for one covariate (ranks residualised)
scor <- function(x, y) {
  ok <- complete.cases(x, y); if (sum(ok) < 10) return(c(rho = NA, p = NA, n = sum(ok)))
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  c(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok))
}
pcor <- function(x, y, z) {
  ok <- complete.cases(x, y, z); if (sum(ok) < 10) return(c(rho = NA, p = NA, n = sum(ok)))
  X <- cbind(1, rank(z[ok]))
  ct <- cor.test(qr.resid(qr(X), rank(x[ok])), qr.resid(qr(X), rank(y[ok])))
  c(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok))
}


#### STEP 2. Hallmark gene sets ################################################

H <- NULL
gmt <- "data/h.all.v2023.2.Hs.symbols.gmt"
if (!file.exists(gmt)) try(download.file(HALLMARK_URL, gmt, quiet = TRUE), silent = TRUE)
if (file.exists(gmt) && file.size(gmt) > 10000) {
  l <- strsplit(readLines(gmt), "\t")
  H <- setNames(lapply(l, function(x) x[-(1:2)]), vapply(l, `[`, "", 1))
}
if (is.null(H)) {                                   # fallback: msigdbr package (old or new interface)
  if (!requireNamespace("msigdbr", quietly = TRUE)) install.packages("msigdbr")
  h <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"), error = function(e) NULL)
  if (is.null(h) || !nrow(h)) h <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", category = "H"), error = function(e) NULL)
  if (!is.null(h) && nrow(h)) H <- split(h$gene_symbol, h$gs_name)
}
if (is.null(H)) message("Hallmark gene sets unavailable: Hallmark parts will be skipped (GO BP still runs)") else
  cat("Hallmark gene sets loaded:", length(H), "\n")
H_t2g <- if (!is.null(H)) data.frame(term = rep(names(H), lengths(H)), gene = unlist(H, use.names = FALSE)) else NULL


#### STEP 3. Load TCGA, CPTAC, GEO, CCLE #######################################

se  <- readRDS(file.path("data", se_name)); rd <- as.data.frame(rowData(se))
gid <- function(sym) { i <- which(rd$gene_name == sym); if (!length(i)) stop(sym, " not found"); rownames(se)[i[1]] }
L_id <- gid(LEAD)
tpm_all <- assay(se, "tpm_unstrand")
tum <- read.csv(find_file("data/TCGA_LUAD_tumor_clinical_expression.csv"))
tum$sex     <- factor(tum$sex, levels = c("female", "male"))
tum$stage2  <- factor(tum$stage2, levels = c("I-II", "III-IV"))
tum$smoking <- factor(tum$smoking, levels = c("never", "ever"))
tum$L <- log2(tpm_all[L_id, tum$col_index] + 1)

pc     <- which(rd$gene_type == "protein_coding")
sym_pc <- as.character(rd$gene_name[pc]); id_pc <- strip(rownames(se)[pc])
sym2id <- setNames(id_pc[!duplicated(sym_pc)], sym_pc[!duplicated(sym_pc)])
keep_t <- apply(tpm_all[pc, tum$col_index], 1, median) >= MIN_TPM
Xt <- log2(as.matrix(tpm_all[pc[keep_t], tum$col_index]) + 1); rownames(Xt) <- id_pc[keep_t]
sym_t <- sym_pc[keep_t]
cat("TCGA tumours:", ncol(Xt), "| expressed protein-coding genes:", nrow(Xt), "\n")

# CPTAC: one value per case (mean over files, ignoring missing values)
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
cL <- case_means(strip(L_id))[1, ]; cases <- names(cL)
clin <- readRDS(find_file("data/CPTAC3_clinical.rds")); mc <- match(cases, clin$submitter_id)

# GEO GSE81089 adenocarcinomas
gse <- GEOquery::getGEO("GSE81089", GSEMatrix = TRUE, destdir = "data/GEO")[[1]]; pd <- Biobase::pData(gse)
ex  <- data.table::fread(list.files("data/GEO/GSE81089", pattern = "FPKM", full.names = TRUE)[1], data.table = FALSE)
gmat <- as.matrix(ex[, vapply(ex, is.numeric, logical(1))]); rownames(gmat) <- strip(as.character(ex[[1]])); gmat <- log2(gmat + 1)
tn  <- grep("normal", grep(":ch1$", colnames(pd), value = TRUE), ignore.case = TRUE, value = TRUE)[1]
pd2 <- pd[match(colnames(gmat), trimws(as.character(pd[[tn]]))), ]
ids <- trimws(as.character(pd2[[tn]])); g_norm <- grepl("N$", ids)
g_sel <- !g_norm & trimws(as.character(pd2[["histology:ch1"]])) %in% GEO_ADENO_CODE
gL <- if (strip(L_id) %in% rownames(gmat)) gmat[strip(L_id), ] else rep(NA_real_, ncol(gmat))

# CCLE lung lines, neuroendocrine (SCLC-like) lines removed
ccle_file <- find_file("data/CCLE_RNAseq_rsem_genes_tpm_20180929.txt.gz")
hdr  <- names(data.table::fread(ccle_file, nrows = 0)); lung <- grep("_LUNG$", hdr, value = TRUE)
cc   <- data.table::fread(ccle_file, select = c(hdr[1], lung), data.table = FALSE)
cid  <- strip(cc[[1]]); cmat <- log2(as.matrix(cc[, lung]) + 1); rownames(cmat) <- cid
cmat <- cmat[!duplicated(cid), , drop = FALSE]
ne_ids <- sym2id[c("INSM1", "ASCL1", "NEUROD1", "CHGA")]; ne_ids <- ne_ids[!is.na(ne_ids) & ne_ids %in% rownames(cmat)]
ne_score <- colMeans(cmat[ne_ids, , drop = FALSE])
cm2 <- cmat[, ne_score <= NE_MAX, drop = FALSE]
if (!strip(L_id) %in% rownames(cm2)) stop(LEAD, " not found in the CCLE file")
l_ccle <- cm2[strip(L_id), ]
ids_c  <- intersect(id_pc, rownames(cm2)); ids_c <- ids_c[apply(cm2[ids_c, , drop = FALSE], 1, median) >= 1]
sym_c  <- sym_pc[match(ids_c, id_pc)]
cat("CCLE lung lines:", ncol(cmat), "| neuroendocrine removed:", sum(ne_score > NE_MAX),
    "| used:", ncol(cm2), "| genes:", length(ids_c), "\n")


#### STEP 4. Co-expression: TCGA raw, TCGA purity-adjusted, CCLE ##############

message("Computing co-expression ...")
r_raw <- as.numeric(cor(t(Xt), tum$L, method = "spearman"))
okp   <- !is.na(tum$purity) & !is.na(tum$L)
Xq    <- cbind(1, rank(tum$purity[okp]))
Rg    <- qr.resid(qr(Xq), apply(t(Xt[, okp]), 2, rank))
r_adj <- as.numeric(cor(Rg, qr.resid(qr(Xq), rank(tum$L[okp]))))
r_cl  <- as.numeric(cor(t(cm2[ids_c, , drop = FALSE]), l_ccle, method = "spearman"))
cat("TCGA tumours with purity:", sum(okp), "\n")

mk_list <- function(r, sym) {
  d <- data.frame(s = sym, r = r)
  d <- d[!is.na(d$r) & !is.na(d$s) & d$s != "", ]; d <- d[order(-abs(d$r)), ]; d <- d[!duplicated(d$s), ]
  sort(setNames(d$r, d$s), decreasing = TRUE)
}
gl_raw <- mk_list(r_raw, sym_t); gl_adj <- mk_list(r_adj, sym_t); gl_cl <- mk_list(r_cl, sym_c)
write.csv(data.frame(gene = sym_t, rho_TCGA_raw = r_raw, rho_TCGA_purity_adj = r_adj),
          file.path(out_dir, "1a_coexpression_TCGA.csv"), row.names = FALSE)
write.csv(data.frame(gene = sym_c, rho_CCLE = r_cl), file.path(out_dir, "1b_coexpression_CCLE.csv"), row.names = FALSE)

gsea_H <- function(gl) {
  if (is.null(H_t2g)) return(NULL)
  tryCatch(as.data.frame(clusterProfiler::GSEA(gl, TERM2GENE = H_t2g, minGSSize = 15, maxGSSize = 500,
           pvalueCutoff = 1, eps = 0, seed = TRUE, verbose = FALSE)),
           error = function(e) { message("Hallmark GSEA failed: ", conditionMessage(e)); NULL })
}
gsea_GO <- function(gl) {
  tryCatch(as.data.frame(clusterProfiler::gseGO(gl, OrgDb = "org.Hs.eg.db", keyType = "SYMBOL", ont = "BP",
           minGSSize = 15, maxGSSize = 500, pvalueCutoff = 1, eps = 0, seed = TRUE, verbose = FALSE)),
           error = function(e) { message("GO GSEA failed: ", conditionMessage(e)); NULL })
}
message("GSEA: Hallmark x3 ...")
gH_raw <- gsea_H(gl_raw); gH_adj <- gsea_H(gl_adj); gH_cl <- gsea_H(gl_cl)
message("GSEA: GO BP x2 (slowest step) ...")
gG_adj <- gsea_GO(gl_adj); gG_cl <- gsea_GO(gl_cl)

pick_cols <- function(d, tag, key = "ID") {
  if (is.null(d) || !nrow(d)) return(NULL)
  setNames(d[, c(key, "Description", "NES", "p.adjust")], c(key, "Description", paste0("NES_", tag), paste0("FDR_", tag)))
}
merge_all <- function(lst, key = "ID") {
  lst <- Filter(Negate(is.null), lst); if (!length(lst)) return(NULL)
  Reduce(function(a, b) merge(a, b[, setdiff(names(b), "Description")], by = key, all = TRUE), lst)
}
flag_intrinsic <- function(d, a, b) {
  if (is.null(d) || !all(paste0(c("NES_", "FDR_"), rep(c(a, b), each = 2)) %in% names(d))) return(d)
  fa <- d[[paste0("FDR_", a)]]; fb <- d[[paste0("FDR_", b)]]; na <- d[[paste0("NES_", a)]]; nb <- d[[paste0("NES_", b)]]
  f <- !is.na(fa) & fa < 0.05 & !is.na(fb) & fb < 0.05 & sign(na) == sign(nb)
  f[is.na(f)] <- FALSE
  d$tumour_cell_program <- f
  d
}
H_tab <- flag_intrinsic(merge_all(list(pick_cols(gH_raw, "TCGA_raw"), pick_cols(gH_adj, "TCGA_adj"), pick_cols(gH_cl, "CCLE"))),
                        "TCGA_adj", "CCLE")
G_tab <- flag_intrinsic(merge_all(list(pick_cols(gG_adj, "TCGA_adj"), pick_cols(gG_cl, "CCLE"))), "TCGA_adj", "CCLE")
if (!is.null(H_tab)) { H_tab$Hallmark <- sub("^HALLMARK_", "", H_tab$ID)
  if ("NES_TCGA_adj" %in% names(H_tab)) H_tab <- H_tab[order(H_tab$NES_TCGA_adj), ]
  write.csv(H_tab, file.path(out_dir, "2a_GSEA_Hallmark_TCGA_raw_adj_CCLE.csv"), row.names = FALSE) }
if (!is.null(G_tab)) write.csv(G_tab, file.path(out_dir, "2b_GSEA_GO_BP_TCGA_adj_CCLE.csv"), row.names = FALSE)

if (!is.null(H_tab) && all(c("NES_TCGA_adj", "NES_CCLE") %in% names(H_tab))) {
  hp <- H_tab[!is.na(H_tab$NES_TCGA_adj) & !is.na(H_tab$NES_CCLE), ]
  hp$group <- ifelse(hp$tumour_cell_program, "FDR < 0.05 in both, same direction", "other")
  save_plot(ggplot(hp, aes(NES_TCGA_adj, NES_CCLE, colour = group)) +
    geom_hline(yintercept = 0, colour = "grey80") + geom_vline(xintercept = 0, colour = "grey80") +
    geom_point(size = 2) + geom_text(data = hp[hp$tumour_cell_program, ], aes(label = Hallmark), size = 2.5,
                                     vjust = -0.7, check_overlap = TRUE, show.legend = FALSE) +
    scale_colour_manual(values = c("FDR < 0.05 in both, same direction" = "#C44E52", other = "grey60")) +
    labs(title = paste(LEAD, "co-expression: tumours vs cancer cell lines"),
         subtitle = "Hallmark GSEA; NES < 0 = higher when MHENCR is low",
         x = "NES, TCGA tumours (purity-adjusted)", y = "NES, CCLE lung cancer lines", colour = NULL) +
    theme_classic(base_size = 11) + theme(legend.position = "bottom"), "2c_Hallmark_TCGA_vs_CCLE", w = 7, h = 6)
}


#### STEP 5. Hallmark program scores in 3 cohorts ##############################

hs_tab <- NULL
if (!is.null(H)) {
  hall_use <- intersect(paste0("HALLMARK_", HALLMARKS_SHOW), names(H))
  set_ids  <- lapply(H[hall_use], function(g) unique(na.omit(sym2id[g])))
  score <- function(E, g) {
    g <- intersect(g, rownames(E)); if (length(g) < 10) return(rep(NA_real_, ncol(E)))
    colMeans(t(scale(t(E[g, , drop = FALSE]))), na.rm = TRUE)
  }
  Ec <- case_means(unique(unlist(set_ids)))[, cases, drop = FALSE]
  Eg <- gmat[, g_sel, drop = FALSE]
  hs_tab <- do.call(rbind, lapply(hall_use, function(h) {
    a <- pcor(tum$L, score(Xt, set_ids[[h]]), tum$purity)
    b <- scor(cL, score(Ec, set_ids[[h]]))
    g <- scor(gL[g_sel], score(Eg, set_ids[[h]]))
    data.frame(Hallmark = sub("^HALLMARK_", "", h), TCGA_rho_purity_adj = a[["rho"]], TCGA_p = a[["p"]],
               CPTAC_rho = b[["rho"]], CPTAC_p = b[["p"]], GEO_rho = g[["rho"]], GEO_p = g[["p"]])
  }))
  write.csv(hs_tab, file.path(out_dir, "3a_Hallmark_scores_3_cohorts.csv"), row.names = FALSE)
  hl <- rbind(data.frame(Hallmark = hs_tab$Hallmark, cohort = "TCGA (purity-adj)", rho = hs_tab$TCGA_rho_purity_adj, p = hs_tab$TCGA_p),
              data.frame(Hallmark = hs_tab$Hallmark, cohort = "CPTAC", rho = hs_tab$CPTAC_rho, p = hs_tab$CPTAC_p),
              data.frame(Hallmark = hs_tab$Hallmark, cohort = "GSE81089", rho = hs_tab$GEO_rho, p = hs_tab$GEO_p))
  hl$cohort <- factor(hl$cohort, levels = c("TCGA (purity-adj)", "CPTAC", "GSE81089"))
  hl$Hallmark <- factor(hl$Hallmark, levels = rev(hs_tab$Hallmark))
  hl$lab <- ifelse(is.na(hl$rho), "", sprintf("%.2f%s", hl$rho, ifelse(!is.na(hl$p) & hl$p < 0.05, "*", "")))
  save_plot(ggplot(hl, aes(cohort, Hallmark, fill = rho)) + geom_tile(colour = "white") + geom_text(aes(label = lab), size = 3) +
    scale_fill_gradient2(low = "#4C72B0", mid = "white", high = "#C44E52", limits = c(-0.6, 0.6), oob = scales::squish) +
    labs(title = paste(LEAD, "vs Hallmark program scores"), subtitle = "Spearman rho; * p < 0.05", x = NULL, y = NULL) +
    theme_minimal(base_size = 11), "3b_Hallmark_scores_heatmap", w = 6.5, h = 5.5)
}


#### STEP 6. Clinical associations #############################################

pick <- function(df, pat) { k <- grep(pat, names(df), value = TRUE); if (length(k)) as.character(df[[k[1]]]) else rep(NA_character_, nrow(df)) }
assoc <- function(x, g, label) {
  g <- factor(g); ok <- !is.na(x) & !is.na(g); x <- x[ok]; g <- droplevels(g[ok])
  if (nlevels(g) < 2) return(NULL)
  p <- if (nlevels(g) == 2) wilcox.test(x ~ g, exact = FALSE)$p.value else kruskal.test(x ~ g)$p.value
  data.frame(variable = label, p = p,
             groups = paste(sprintf("%s n=%d median %.2f", levels(g), as.integer(table(g)), tapply(x, g, median)), collapse = " | "))
}
clin_t_file <- "data/TCGA_LUAD_GDC_clinical.rds"
cl_t <- tryCatch({ if (file.exists(clin_t_file)) readRDS(clin_t_file) else {
  x <- TCGAbiolinks::GDCquery_clinic("TCGA-LUAD", "clinical"); saveRDS(x, clin_t_file); x } },
  error = function(e) { message("TCGA clinical download failed: ", conditionMessage(e)); NULL })
Tg <- Ng <- Mg <- rep(NA_character_, nrow(tum))
if (!is.null(cl_t)) {
  mt <- match(tum$patient, cl_t$submitter_id)
  Ts <- pick(cl_t, "ajcc_pathologic_t$")[mt]; Ns <- pick(cl_t, "ajcc_pathologic_n$")[mt]; Ms <- pick(cl_t, "ajcc_pathologic_m$")[mt]
  Tg <- ifelse(grepl("^T1", Ts), "T1", ifelse(grepl("^T2", Ts), "T2", ifelse(grepl("^T[34]", Ts), "T3-T4", NA)))
  Ng <- ifelse(grepl("^N0", Ns), "N0", ifelse(grepl("^N[123]", Ns), "N1-N3", NA))
  Mg <- ifelse(grepl("^M0", Ms), "M0", ifelse(grepl("^M1", Ms), "M1", NA))
}
stg <- function(s) { s <- toupper(gsub("STAGE\\s*", "", toupper(s))); ifelse(grepl("^III|^IV", s), "III-IV", ifelse(grepl("^I", s), "I-II", NA)) }
c_stage <- stg(pick(clin, "ajcc_pathologic_stage$")[mc])
c_N <- pick(clin, "ajcc_pathologic_n$")[mc]; c_N <- ifelse(grepl("^N0", c_N), "N0", ifelse(grepl("^N[123]", c_N), "N1-N3", NA))

# somatic mutations (TCGA, open-access masked MAF)
mut <- NULL; mut_file <- "data/TCGA_LUAD_mutation_status.csv"
if (RUN_MUTATIONS) mut <- tryCatch({
  if (file.exists(mut_file)) read.csv(mut_file) else {
    q <- TCGAbiolinks::GDCquery(project = "TCGA-LUAD", data.category = "Simple Nucleotide Variation", access = "open",
                                data.type = "Masked Somatic Mutation",
                                workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking")
    TCGAbiolinks::GDCdownload(q)
    maf <- as.data.frame(TCGAbiolinks::GDCprepare(q))
    nonsyn <- c("Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del",
                "In_Frame_Ins", "Splice_Site", "Translation_Start_Site", "Nonstop_Mutation")
    pat <- substr(maf$Tumor_Sample_Barcode, 1, 12); allp <- sort(unique(pat))
    m <- data.frame(patient = allp)
    for (g in MUT_GENES) m[[g]] <- allp %in% unique(pat[maf$Hugo_Symbol == g & maf$Variant_Classification %in% nonsyn])
    write.csv(m, mut_file, row.names = FALSE); m
  } }, error = function(e) { message("Mutation step skipped: ", conditionMessage(e)); NULL })
mut_status <- list()
if (!is.null(mut)) { mm <- match(tum$patient, mut$patient)
  for (g in MUT_GENES) mut_status[[g]] <- ifelse(is.na(mm), NA, ifelse(mut[[g]][mm], "mutant", "wild-type")) }

clin_tab <- do.call(rbind, c(list(
  assoc(tum$L, Tg, "TCGA T stage"), assoc(tum$L, Ng, "TCGA lymph-node status"), assoc(tum$L, Mg, "TCGA distant metastasis"),
  assoc(tum$L, tum$stage2, "TCGA stage I-II vs III-IV"), assoc(tum$L, tum$smoking, "TCGA smoking"),
  assoc(tum$L, tum$sex, "TCGA sex"), assoc(cL, c_stage, "CPTAC stage I-II vs III-IV"), assoc(cL, c_N, "CPTAC lymph-node status")),
  lapply(names(mut_status), function(g) assoc(tum$L, mut_status[[g]], paste("TCGA", g, "mutation")))))
if (!is.null(clin_tab)) write.csv(clin_tab, file.path(out_dir, "4a_clinical_associations.csv"), row.names = FALSE)

nd <- data.frame(L = tum$L, g = factor(Ng, levels = c("N0", "N1-N3")))[!is.na(Ng), ]
if (nrow(nd) > 20) save_plot(ggplot(nd, aes(g, L)) + geom_boxplot(fill = "#4C72B0", alpha = 0.3, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 0.7, alpha = 0.5) +
  labs(title = paste(LEAD, "and lymph-node metastasis (TCGA)"), x = NULL, y = "log2(TPM + 1)") +
  theme_classic(base_size = 11), "4b_TCGA_lymph_node", w = 4, h = 4.5)


#### STEP 7. Survival in subgroups (OS and PFI) ################################

tum$zL <- as.numeric(scale(tum$L))
splits <- list(Stage = tum$stage2, Smoking = tum$smoking, Sex = tum$sex,
               Age = factor(ifelse(tum$age >= 65, "65+", "<65"), levels = c("<65", "65+")))
for (g in intersect(c("EGFR", "KRAS", "TP53", "STK11"), names(mut_status)))
  splits[[g]] <- factor(mut_status[[g]], levels = c("wild-type", "mutant"))
sub_cox <- function(time, event, sel) {
  sel <- sel & !is.na(sel)
  d <- data.frame(time = time, event = event, z = tum$zL)[sel, ]; d <- d[complete.cases(d) & d$time > 0, ]
  if (nrow(d) < 20 || sum(d$event) < 10) return(c(HR = NA, lo = NA, hi = NA, p = NA, n = nrow(d), events = sum(d$event)))
  s <- summary(coxph(Surv(time, event) ~ z, data = d))
  c(HR = s$conf.int[1, 1], lo = s$conf.int[1, 3], hi = s$conf.int[1, 4], p = s$coefficients[1, 5], n = s$n, events = s$nevent)
}
int_p <- function(time, event, g) {
  d <- data.frame(time = time, event = event, z = tum$zL, g = g); d <- d[complete.cases(d) & d$time > 0, ]
  if (nlevels(droplevels(d$g)) < 2 || sum(d$event) < 20) return(NA)
  s <- tryCatch(summary(coxph(Surv(time, event) ~ z * g, data = d))$coefficients, error = function(e) NULL)
  k <- if (is.null(s)) integer(0) else grep(":", rownames(s)); if (!length(k)) NA else s[k[1], "Pr(>|z|)"]
}
fr <- list()
for (ep in c("OS", "PFI")) {
  tt <- tum[[paste0(ep, "_months")]]; ev <- tum[[ep]]
  fr[[length(fr) + 1]] <- data.frame(endpoint = ep, split = "All", level = "all patients", t(sub_cox(tt, ev, rep(TRUE, nrow(tum)))), p_interaction = NA)
  for (s in names(splits)) { pint <- int_p(tt, ev, splits[[s]])
    for (lv in levels(splits[[s]])) fr[[length(fr) + 1]] <- data.frame(endpoint = ep, split = s, level = lv,
                                                                        t(sub_cox(tt, ev, splits[[s]] == lv)), p_interaction = pint) }
}
fr <- do.call(rbind, fr); rownames(fr) <- NULL
write.csv(fr, file.path(out_dir, "5a_subgroup_survival.csv"), row.names = FALSE)
fp <- fr[!is.na(fr$HR), ]
fp$label <- sprintf("%s: %s", fp$split, fp$level)
fp$label <- factor(fp$label, levels = rev(unique(fp$label)))
save_plot(ggplot(fp, aes(HR, label)) + geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.25, orientation = "y") + geom_point(size = 2, colour = "#4C72B0") +
  scale_x_log10() + facet_wrap(~ endpoint) +
  labs(title = paste(LEAD, "in TCGA subgroups (HR per SD)"), x = "Hazard ratio (log scale)", y = NULL) +
  theme_classic(base_size = 10), "5b_subgroup_forest", w = 8, h = 0.25 * length(unique(fp$label)) + 1.5)


#### STEP 8. Key results #######################################################

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("\n================ KEY RESULTS (Script 09):", LEAD, "================\n")
cat("TCGA tumours:", ncol(Xt), "(with purity:", sum(okp), ") | CPTAC:", length(cases), "| GEO adeno:", sum(g_sel),
    "| CCLE lines used:", ncol(cm2), "\n")
if (!is.null(H_tab)) {
  cat("\n-- Hallmark GSEA (NES < 0 = higher when MHENCR is low); rows with FDR < 0.05 anywhere --\n")
  fcols <- intersect(c("FDR_TCGA_raw", "FDR_TCGA_adj", "FDR_CCLE"), names(H_tab))
  show <- H_tab[apply(H_tab[, fcols, drop = FALSE] < 0.05, 1, any, na.rm = TRUE), ]
  print(show[, intersect(c("Hallmark", "NES_TCGA_raw", "FDR_TCGA_raw", "NES_TCGA_adj", "FDR_TCGA_adj", "NES_CCLE", "FDR_CCLE",
                           "tumour_cell_program"), names(show))], digits = 3, row.names = FALSE)
}
if (!is.null(G_tab) && "tumour_cell_program" %in% names(G_tab)) {
  gi <- G_tab[G_tab$tumour_cell_program, ]; gi$mean_NES <- (gi$NES_TCGA_adj + gi$NES_CCLE) / 2
  cat("\n-- GO BP terms enriched in BOTH tumours (purity-adj) and cell lines: n =", nrow(gi), "--\n")
  cat("   Higher when MHENCR is LOW (top 12):\n")
  print(head(gi[gi$mean_NES < 0, ][order(gi$mean_NES[gi$mean_NES < 0]), c("Description", "NES_TCGA_adj", "NES_CCLE")], 12), digits = 3, row.names = FALSE)
  cat("   Higher when MHENCR is HIGH (top 12):\n")
  print(head(gi[gi$mean_NES > 0, ][order(-gi$mean_NES[gi$mean_NES > 0]), c("Description", "NES_TCGA_adj", "NES_CCLE")], 12), digits = 3, row.names = FALSE)
}
if (!is.null(hs_tab)) { cat("\n-- Hallmark program scores vs MHENCR (Spearman) --\n"); print(hs_tab, digits = 2, row.names = FALSE) }
cat("\n-- Clinical associations --\n"); print(clin_tab, digits = 3, row.names = FALSE, right = FALSE)
cat("\n-- Survival in subgroups (HR per SD) --\n")
print(fr[, c("endpoint", "split", "level", "HR", "lo", "hi", "p", "n", "events", "p_interaction")], digits = 3, row.names = FALSE)
if (!is.null(H_tab) && "tumour_cell_program" %in% names(H_tab)) {
  neg <- H_tab$Hallmark[H_tab$tumour_cell_program & H_tab$NES_TCGA_adj < 0]
  pos <- H_tab$Hallmark[H_tab$tumour_cell_program & H_tab$NES_TCGA_adj > 0]
  cat("\n-- Tumour-cell programs (Hallmark, FDR < 0.05 in tumours AND cell lines) --\n")
  cat("   Up when MHENCR is low :", if (length(neg)) paste(neg, collapse = ", ") else "none", "\n")
  cat("   Up when MHENCR is high:", if (length(pos)) paste(pos, collapse = ", ") else "none", "\n")
}
cat("\nFigures and tables are in:", file.path(getwd(), out_dir), "\n")
