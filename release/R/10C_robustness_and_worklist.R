###############################################################################
##  CODE RELEASE COPY - Paper 1 (re-test of published LUAD lncRNA signatures)
##  Pipeline step 10C of 14  |  execute via:  Rscript release/run_all.R
##  CANONICAL SOURCE: results/10_published_signatures/10C_robustness_and_worklist.R
##  INPUTS  : 10b_*.csv; 06 meta; 10a curation; 10c_manual_review*.csv (optional, hand-filled)
##  OUTPUTS : results/10_published_signatures/10c_lncRNA_replication_three_rules.csv (+ worklist)
##  CHANGED : this header and the PROJECT_ROOT path block only. No analysis
##            code, threshold or output filename was modified.
##  PATHS   : set PROJECT_ROOT (env var) or run from the repository root.
###############################################################################
###############################################################################
# Script 10C - Robustness of the Paper 1 findings + manual-check worklist
#
# Answers the criticisms reviewers will raise about Script 10B:
#   R1  "Low-expressed lncRNAs were never tested": every published lncRNA
#       detectable in >= 50% of tumours is tested, whatever its level
#   R2  "Your replication rule is too strict": three definitions
#         A strict   = Script 06 (meta FDR < 0.05, all cohorts agree,
#                      TCGA multivariable p < 0.05; expressed lncRNAs only)
#         B moderate = 3-cohort meta p < 0.05 and all cohorts agree
#         C lenient  = TCGA p < 0.05 and CPTAC or GEO p < 0.05, same direction
#   R3  "Only 70 signatures were testable": re-scoring with 50% coverage,
#       low-expressed members allowed, and a CPTAC-only version, each with
#       its own random benchmark
#   R4  "Equal weights are not the authors' model": signatures with published
#       coefficients are re-scored with the authors' own model (single
#       lncRNAs "NAME:coef" and lncRNA-pair models "A|B:coef")
#   R5  "How accurate is the automatic extraction?": 10A vs the review
# It also creates 10c_manual_check_worklist.csv (all retrieved papers: the
# testable signatures, 30 random papers, the remaining signatures and the
# other retrieved papers). The review goes in one or more files named
# 10c_manual_review*.csv in results/10_published_signatures (for example
# 10c_manual_review.csv and 10c_manual_review_part2.csv): every run imports
# all of them into the worklist and the curation sheet. Edit the review
# files, not the worklist; keep one row per paper across all files.
# Papers found only through Scopus / Web of Science (10c_manual_review_part3.csv,
# rows with a "found_in" value) are added to the curation sheet and the
# worklist (priority 5); papers not in PubMed are keyed by "doi:<doi>".
# Order after a change: 10C, then 10B, then 10C again, then 10D, then 10E.
#
# Needs: outputs of Scripts 01, 02, 05, 06, 10A and 10B, plus (optional)
# 10c_manual_review.csv in results/10_published_signatures. No new downloads.
# Run time: ~10-20 min.  HOW TO RUN: Cmd+Shift+Enter.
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
N_RANDOM      <- 500      # random sets per size for each sensitivity benchmark
MIN_COV_SENS  <- 0.5      # coverage for the sensitivity re-scoring
DETECT_FRAC   <- 0.5      # "measurable" = TPM > 0 in at least half of TCGA tumours
N_CHECK_RANDOM <- 30      # random papers added to the worklist
REVIEW_PATTERN <- "^10c_manual_review.*[.]csv$"   # review file(s) in results/10_published_signatures (e.g. 10c_manual_review.csv, 10c_manual_review_part2.csv)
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
options(stringsAsFactors = FALSE)
set.seed(SEED)


#### STEP 1. Packages and helpers ##############################################

needed <- c("SummarizedExperiment", "survival", "data.table", "GEOquery", "Biobase", "ggplot2")
missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing_pkgs, update = FALSE, ask = FALSE)
}
suppressPackageStartupMessages({ library(SummarizedExperiment); library(survival); library(ggplot2) })
strip <- function(x) sub("\\..*$", "", x)
lt    <- function(p) !is.na(p) & p < 0.05
zrow  <- function(m) { mu <- rowMeans(m, na.rm = TRUE); s <- apply(m, 1, sd, na.rm = TRUE); s[!is.finite(s) | s == 0] <- NA; (m - mu) / s }
splitn <- function(s) if (is.na(s) || !nzchar(s)) character(0) else trimws(unlist(strsplit(s, "[;,]")))
pct   <- function(x) ifelse(is.na(x), "", sprintf("%.0f%%", 100 * x))
# record key: the PMID when the paper is in PubMed, otherwise "doi:<doi>" (Scopus / Web of Science records)
rec_key <- function(pmid, doi, paper_id) {
  pmid <- trimws(as.character(pmid)); pmid[is.na(pmid)] <- ""
  doi <- tolower(trimws(sub("^https?://(dx\\.)?doi\\.org/", "", as.character(doi)))); doi[is.na(doi)] <- ""
  ifelse(nzchar(pmid), pmid, ifelse(nzchar(doi), paste0("doi:", doi), paste0("paper_", trimws(paper_id))))
}
pm_link <- function(k) ifelse(grepl("^[0-9]+$", k), paste0("https://pubmed.ncbi.nlm.nih.gov/", k, "/"), "")
# theme from the title, as in Script 10A
THEMES <- c("cuproptosis", "ferroptosis", "pyroptosis", "necroptosis", "disulfidptosis", "alkaliptosis", "anoikis",
            "panoptosis", "autophagy", "senescence", "lactylation", "lactate", "palmitoylation", "ubiquitin",
            "glycosylation", "m6a", "n6-methyladenosine", "m5c", "m7g", "m1a", "rna modification", "methylation",
            "hypoxia", "glycolysis", "metaboli", "mitochondri", "endoplasmic reticulum", "oxidative stress",
            "copper", "iron", "dna damage", "genomic instability", "stemness", "epithelial-mesenchymal", "emt",
            "angiogenesis", "circadian", "aging", "smoking", "exosom", "inflammat", "t cell", "nk cell",
            "macrophage", "immunogenic", "immune", "microenvironment")
get_theme <- function(title) {
  t <- tolower(title); k <- which(vapply(THEMES, function(w) grepl(paste0("\\b", w), t, perl = TRUE), logical(1)))
  if (length(k)) sub("metaboli", "metabolism", sub("mitochondri", "mitochondria", sub("exosom", "exosome",
     sub("inflammat", "inflammation", THEMES[k[1]])))) else "other"
}
clean_txt <- function(x) {   # typographic hyphens / minus signs / non-breaking spaces -> plain ASCII
  for (ch in c("‐", "‑", "‒", "–", "—", "−")) x <- gsub(ch, "-", x, fixed = TRUE)
  trimws(gsub(" ", " ", x, fixed = TRUE))
}
cox_bs <- function(time, event, x) {
  na2 <- c(beta = NA_real_, se = NA_real_)
  d <- data.frame(time = as.numeric(time), event = as.numeric(event), x = as.numeric(x))
  d <- d[is.finite(d$time) & is.finite(d$event) & is.finite(d$x) & d$time > 0, , drop = FALSE]   # drops NA, NaN and Inf
  s <- if (nrow(d) > 1) sd(d$x) else NA
  if (nrow(d) < 30 || sum(d$event) < 10 || !is.finite(s) || s == 0) return(na2)
  d$x <- as.numeric(scale(d$x))
  fit <- tryCatch(suppressWarnings(coxph(Surv(time, event) ~ x, data = d)), error = function(e) NULL)
  if (is.null(fit)) return(na2)
  cf <- summary(fit)$coefficients
  if (!is.finite(cf["x", "se(coef)"]) || cf["x", "se(coef)"] > 10) return(na2)
  c(beta = cf["x", "coef"], se = cf["x", "se(coef)"])
}
bs_p <- function(b) if (any(is.na(b))) NA_real_ else 2 * pnorm(-abs(b[["beta"]] / b[["se"]]))
meta_fe <- function(B) {            # fixed-effect pooling (rows = cohorts with beta, se)
  B <- B[stats::complete.cases(B), , drop = FALSE]
  if (!nrow(B)) return(c(beta = NA, se = NA, z = NA, p = NA))
  w <- 1 / B[, "se"]^2; b <- sum(w * B[, "beta"]) / sum(w); s <- sqrt(1 / sum(w))
  c(beta = b, se = s, z = b / s, p = 2 * pnorm(-abs(b / s)))
}
meta_re <- function(B) {            # DerSimonian-Laird random effects, as in Script 06
  B <- B[stats::complete.cases(B), , drop = FALSE]; k <- nrow(B)
  if (k < 2) return(c(k = k, beta = NA, p = NA))
  w <- 1 / B[, "se"]^2; bf <- sum(w * B[, "beta"]) / sum(w); Q <- sum(w * (B[, "beta"] - bf)^2)
  t2 <- max(0, (Q - (k - 1)) / (sum(w) - sum(w^2) / sum(w))); wr <- 1 / (B[, "se"]^2 + t2)
  br <- sum(wr * B[, "beta"]) / sum(wr); sr <- sqrt(1 / sum(wr))
  c(k = k, beta = br, p = 2 * pnorm(-abs(br / sr)))
}


#### STEP 2. Inputs ############################################################

cur_file <- find_file("results/10_published_signatures/10a_curation_sheet.csv")
cur <- read.csv(cur_file, colClasses = "character")
ST  <- read.csv(find_file("results/10_published_signatures/10b_published_lncRNA_status.csv"))
RS  <- read.csv(find_file("results/10_published_signatures/10b_signature_rescoring.csv"))
res6 <- read.csv(find_file("results/06_meta_screen/three_cohort_meta_all_lncRNAs.csv")); res6 <- res6[!duplicated(res6$gene_name), ]

se  <- readRDS(file.path("data", se_name)); rd <- as.data.frame(rowData(se))
tum <- read.csv(find_file("data/TCGA_LUAD_tumor_clinical_expression.csv"))
tpm_t <- assay(se, "tpm_unstrand")[, tum$col_index]
id36 <- strip(rownames(se)); nm36 <- as.character(rd$gene_name); lnc36 <- rd$gene_type == "lncRNA"
lnc_id <- function(n) vapply(n, function(x) { k <- which(nm36 == x & lnc36)[1]; if (is.na(k)) NA_character_ else id36[k] }, "")

# name -> Ensembl ID, also for old GENCODE v22 names (RP11-..., CTD-...), as in Script 10B
v22_file <- "data/gencode.v22.long_noncoding_RNAs.gtf.gz"; v22map <- character(0)
if (!file.exists(v22_file)) { hit <- tryCatch(locate(basename(v22_file)), error = function(e) NA); if (!is.na(hit)) v22_file <- hit }
if (file.exists(v22_file)) {
  con <- gzfile(v22_file, "r"); gl <- character(0)
  repeat { x <- readLines(con, n = 200000); if (!length(x)) break; gl <- c(gl, x[grepl("\tgene\t", x, fixed = TRUE)]) }
  close(con)
  v22map <- setNames(strip(sub('.*gene_id "([^"]+)".*', "\\1", gl)), toupper(sub('.*gene_name "([^"]+)".*', "\\1", gl)))
} else message("GENCODE v22 file not found: old RP11-style names in the review will stay unmapped")
cur_up <- toupper(nm36)
map_id <- function(n) vapply(clean_txt(n), function(x) {
  if (is.na(x) || !nzchar(x)) return(NA_character_)
  if (grepl("^ENSG[0-9]+", toupper(x))) {                     # Ensembl gene IDs (some papers list these instead of names)
    k <- match(strip(toupper(x)), id36); return(if (!is.na(k) && lnc36[k]) id36[k] else NA_character_)
  }
  k <- which(cur_up == toupper(x) & lnc36)[1]; if (!is.na(k)) return(id36[k])
  e <- unname(v22map[toupper(x)]); if (!is.na(e) && e %in% id36) return(e)
  NA_character_
}, "", USE.NAMES = FALSE)

# all lncRNAs needed: published ones + every expressed lncRNA (random pool)
pub_ids <- lnc_id(ST$lncRNA)
all_ids <- unique(na.omit(c(strip(res6$gene_id), pub_ids)))
rows_t  <- match(all_ids, id36)
TPMt <- as.matrix(tpm_t[rows_t, , drop = FALSE]); rownames(TPMt) <- all_ids
Xt <- log2(TPMt + 1)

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
Xc <- case_means(all_ids); cases <- colnames(Xc)
clin <- readRDS(find_file("data/CPTAC3_clinical.rds")); mc <- match(cases, clin$submitter_id)
c_ev <- ifelse(tolower(clin$vital_status[mc]) == "dead", 1, ifelse(tolower(clin$vital_status[mc]) == "alive", 0, NA))
c_tt <- ifelse(c_ev == 1, suppressWarnings(as.numeric(clin$days_to_death[mc])),
               suppressWarnings(as.numeric(clin$days_to_last_follow_up[mc]))) / 30.44

gse <- GEOquery::getGEO("GSE81089", GSEMatrix = TRUE, destdir = "data/GEO")[[1]]; pd <- Biobase::pData(gse)
ex  <- data.table::fread(list.files("data/GEO/GSE81089", pattern = "FPKM", full.names = TRUE)[1], data.table = FALSE)
gmat <- as.matrix(ex[, vapply(ex, is.numeric, logical(1))]); rownames(gmat) <- strip(as.character(ex[[1]])); gmat <- log2(gmat + 1)
gmat <- gmat[!duplicated(rownames(gmat)), , drop = FALSE]
tn  <- grep("normal", grep(":ch1$", colnames(pd), value = TRUE), ignore.case = TRUE, value = TRUE)[1]
pd2 <- pd[match(colnames(gmat), trimws(as.character(pd[[tn]]))), ]
g_sel <- !grepl("N$", trimws(as.character(pd2[[tn]]))) & trimws(as.character(pd2[["histology:ch1"]])) %in% GEO_ADENO_CODE
g_ev <- suppressWarnings(as.numeric(as.character(pd2[["dead:ch1"]])))[g_sel]
g_tt <- (as.numeric(as.Date(trimws(pd2[["vital date:ch1"]]), format = "%Y-%m-%d") -
                    as.Date(trimws(pd2[["surgery date:ch1"]]), format = "%Y-%m-%d")) / 30.44)[g_sel]
Xg <- matrix(NA_real_, length(all_ids), sum(g_sel), dimnames = list(all_ids, NULL))
okg <- all_ids %in% rownames(gmat); Xg[okg, ] <- gmat[all_ids[okg], g_sel, drop = FALSE]
Xt[!is.finite(Xt)] <- NA; Xc[!is.finite(Xc)] <- NA; Xg[!is.finite(Xg)] <- NA   # no Inf / NaN values downstream
cat("Cohorts: TCGA", ncol(Xt), "| CPTAC", ncol(Xc), "| GEO adeno", ncol(Xg), "| lncRNAs loaded:", length(all_ids), "\n")


#### STEP 3. Manual-check worklist: create once, import the review, merge ####

wl_file <- file.path(out_dir, "10c_manual_check_worklist.csv")
rv_files <- sort(list.files(out_dir, pattern = REVIEW_PATTERN, full.names = TRUE))
rv_files <- rv_files[!grepl("before_review_import|backup", rv_files)]
merged_n <- 0; review_summary <- NULL
if (!file.exists(wl_file)) {
  tt0 <- RS[RS$testable %in% TRUE & RS$tier %in% c("high", "medium"), ]
  others <- setdiff(cur$pmid, tt0$pmid)
  rnd <- sample(others, min(N_CHECK_RANDOM, length(others)))
  wl <- rbind(data.frame(priority = "1 testable signature", pmid = tt0$pmid),
              data.frame(priority = "2 random sample", pmid = rnd))
  m <- match(wl$pmid, cur$pmid)
  pmc <- cur$pmcid[m]; doi <- cur$doi[m]
  wl <- data.frame(wl, year = cur$year[m], journal = cur$journal[m], title = cur$title[m],
    pubmed_link = pm_link(wl$pmid),
    fulltext_link = ifelse(!is.na(pmc) & nzchar(pmc), paste0("https://www.ncbi.nlm.nih.gov/pmc/articles/", pmc, "/"),
                    ifelse(!is.na(doi) & nzchar(doi), paste0("https://doi.org/", doi), "")),
    extracted_signature = cur$signature_lncRNAs[m],
    check_signature = "", n_lncRNAs_in_paper = "", coefficients = "", expression_unit = "", endpoint = "",
    training_cohort = "", validation_type = "", validation_cohorts = "", notes = "")
  write.csv(wl, wl_file, row.names = FALSE, na = "")
  cat("Created the manual-check worklist (", nrow(wl), "papers ):", file.path(getwd(), wl_file), "\n")
}
wl <- read.csv(wl_file, colClasses = "character"); wl[is.na(wl)] <- ""
for (v in c("check_signature", "n_lncRNAs_in_paper", "coefficients", "expression_unit", "endpoint", "training_cohort",
            "validation_type", "validation_cohorts", "notes", "review_status", "review_flag", "pair_based")) if (!v %in% names(wl)) wl[[v]] <- ""

# part 2: every remaining high/medium-confidence signature paper, so the whole dataset can be reviewed
cur_src <- if ("record_source" %in% names(cur)) cur$record_source else rep("PubMed", nrow(cur))
rest <- setdiff(as.character(cur$pmid[!grepl("^Scopus/WoS", cur_src)]), wl$pmid)   # every retrieved PubMed paper not yet in the worklist
if (length(rest)) {
  m <- match(rest, cur$pmid); pmc <- cur$pmcid[m]; doi <- cur$doi[m]
  sig_hm <- as.character(RS$pmid[RS$tier %in% c("high", "medium")])
  add <- data.frame(priority = ifelse(rest %in% sig_hm, "3 remaining signature", "4 other retrieved paper"), pmid = rest, year = cur$year[m], journal = cur$journal[m], title = cur$title[m],
    pubmed_link = pm_link(rest),
    fulltext_link = ifelse(!is.na(pmc) & nzchar(pmc), paste0("https://www.ncbi.nlm.nih.gov/pmc/articles/", pmc, "/"),
                    ifelse(!is.na(doi) & nzchar(doi), paste0("https://doi.org/", doi), "")),
    extracted_signature = cur$signature_lncRNAs[m])
  for (v in setdiff(names(wl), names(add))) add[[v]] <- ""
  add[is.na(add)] <- ""
  wl <- rbind(wl, add[, names(wl)])
  write.csv(wl, wl_file, row.names = FALSE, na = "")
  cat("Added", length(rest), "papers to the worklist (", sum(add$priority == "3 remaining signature"), "remaining signatures,", sum(add$priority == "4 other retrieved paper"), "other retrieved papers ).\n")
}

# 3a. import the review (matched by full-text link, then PMID, then title)
if (length(rv_files)) {
  rv_list <- lapply(rv_files, function(f) { x <- read.csv(f, colClasses = "character", fileEncoding = "UTF-8-BOM", check.names = FALSE); x[is.na(x)] <- ""; x })
  all_cols <- unique(unlist(lapply(rv_list, names)))
  rv <- do.call(rbind, lapply(rv_list, function(x) { for (v in setdiff(all_cols, names(x))) x[[v]] <- ""; x[, all_cols] }))
  message("Review files read: ", paste(basename(rv_files), collapse = ", "), " (", nrow(rv), " rows)")
  for (v in c("pmid", "source_url", "paper_title", "check_signature", "coefficients", "review_status", "review_flag",
              "doi", "found_in", "year", "journal", "pmc_link")) if (!v %in% names(rv)) rv[[v]] <- ""
  rv$pmid <- rec_key(rv$pmid, rv$doi, rv$paper_id)
  # 3a-0. papers found only through Scopus / Web of Science (review rows with a "found_in" value):
  #       added once to the curation sheet (read by Script 10B) and to the worklist (priority 5)
  if (!"record_source" %in% names(cur)) cur$record_source <- "PubMed"
  db_rows <- nzchar(trimws(rv$found_in))
  db_new <- which(db_rows & !rv$pmid %in% cur$pmid)
  if (length(db_new)) {
    d <- rv[db_new, ]; vt <- paste(d$validation_type, d$validation_cohorts)
    gse <- vapply(regmatches(vt, gregexpr("GSE[0-9]{3,6}", vt)), function(g) paste(unique(g), collapse = "; "), "")
    add_cur <- data.frame(pmid = d$pmid, year = d$year, journal = d$journal, title = d$paper_title, doi = d$doi,
      pmcid = ifelse(grepl("PMC[0-9]+", d$pmc_link), sub(".*(PMC[0-9]+).*", "\\1", d$pmc_link), ""),
      full_text_in_PMC = "FALSE", theme = vapply(d$paper_title, get_theme, "", USE.NAMES = FALSE),
      n_signature_lncRNAs = "0", signature_lncRNAs = "", signature_source = "Scopus/WoS record: no automatic extraction",
      confidence = "none", other_lncRNAs_in_results = "", GEO_cohorts = gse, uses_external_cohort = ifelse(nzchar(gse), "TRUE", "FALSE"),
      qPCR = ifelse(grepl("PCR", vt), "TRUE", "FALSE"), old_or_unmapped_names = "", check_signature = "", notes = "",
      record_source = paste0("Scopus/WoS (", d$found_in, ")"))
    for (v in setdiff(names(cur), names(add_cur))) add_cur[[v]] <- ""
    cur <- rbind(cur, add_cur[, names(cur)])
    cat("Added", length(db_new), "Scopus / Web of Science records to the curation sheet.\n")
  }
  db_wl <- which(db_rows & !rv$pmid %in% wl$pmid)
  if (length(db_wl)) {
    d <- rv[db_wl, ]
    add_wl <- data.frame(priority = "5 database search (Scopus/WoS)", pmid = d$pmid, year = d$year, journal = d$journal,
                         title = d$paper_title, pubmed_link = pm_link(d$pmid), fulltext_link = d$source_url, extracted_signature = "")
    for (v in setdiff(names(wl), names(add_wl))) add_wl[[v]] <- ""
    wl <- rbind(wl, add_wl[, names(wl)])
    write.csv(wl, wl_file, row.names = FALSE, na = "")
    cat("Added", length(db_wl), "Scopus / Web of Science records to the worklist (priority 5).\n")
  }
  ukey <- function(u) {                      # PMC links in either form -> "pmc1234567"; other links without http(s)://www.
    u <- tolower(trimws(u)); pmc <- regmatches(u, regexpr("pmc[0-9]+", u))
    out <- sub("/+$", "", sub("^https?://(www\\.)?", "", u)); out[grepl("pmc[0-9]+", u)] <- pmc; out
  }
  tkey <- function(t) gsub("[^a-z0-9]", "", tolower(t))
  m  <- match(ukey(rv$source_url), ifelse(nzchar(wl$fulltext_link), ukey(wl$fulltext_link), NA))
  m2 <- match(ifelse(nzchar(rv$pmid), rv$pmid, NA), wl$pmid); m[is.na(m)] <- m2[is.na(m)]
  m3 <- match(ifelse(nzchar(tkey(rv$paper_title)), tkey(rv$paper_title), NA), tkey(wl$title)); m[is.na(m)] <- m3[is.na(m)]
  dup <- !is.na(m) & duplicated(m, fromLast = TRUE)
  if (any(dup)) message("WARNING: ", sum(dup), " review rows describe a paper that appears again further down (paper_id ",
                        paste(rv$paper_id[dup], collapse = ", "), "). The LAST row for each paper is used.")
  sig <- clean_txt(rv$check_signature); cf <- clean_txt(rv$coefficients)
  st  <- tolower(trimws(rv$review_status))
  st[!nzchar(st)] <- ifelse(tolower(sig[!nzchar(st)]) == "exclude", "out_of_scope", ifelse(nzchar(sig[!nzchar(st)]), "included", ""))
  odd <- nzchar(st) & !st %in% c("included", "out_of_scope", "unextractable", "access_limited")
  if (any(odd)) message("WARNING: unknown review_status (", paste(unique(st[odd]), collapse = ", "), ") in paper_id ",
                        paste(rv$paper_id[odd], collapse = ", "), ": treated as access_limited.")
  st[odd] <- "access_limited"
  # an "included" signature must contain at least 2 gene-like names (no spaces), otherwise keep the automatic extraction
  n_names <- vapply(sig, function(s) sum(!grepl("\\s", splitn(s))), 1)
  bad_sig <- st == "included" & n_names < 2 & !grepl("|", cf, fixed = TRUE)
  if (any(bad_sig)) message("WARNING: check_signature has no usable lncRNA names in paper_id ", paste(rv$paper_id[bad_sig], collapse = ", "),
                            ": treated as access_limited.")
  st[bad_sig] <- "access_limited"
  # coefficients: accept "NAME:coef" or "NAME coef"; drop text that is not a coefficient
  cf <- vapply(cf, function(s) {
    p <- splitn(s); p <- sub("^(\\S+)\\s+([-+]?[0-9.]+([eE][-+]?[0-9]+)?)$", "\\1:\\2", p)
    p <- p[grepl("^[^:]+:\\s*[-+]?[0-9.]+([eE][-+]?[0-9]+)?$", p)]
    paste(p, collapse = "; ")
  }, "", USE.NAMES = FALSE)
  sig[st == "access_limited"] <- ""                                  # keep the automatic extraction until checked by hand
  sig[st %in% c("out_of_scope", "unextractable")] <- "exclude"
  pair <- grepl("|", cf, fixed = TRUE)
  for (i in which(pair & st == "included")) {                         # pair models: members = every lncRNA in the pairs
    nm <- unique(trimws(unlist(strsplit(sub(":[^:]*$", "", splitn(cf[i])), "|", fixed = TRUE))))
    sig[i] <- paste(nm[nzchar(nm)], collapse = "; ")
  }
  ok <- which(!is.na(m))
  file.copy(wl_file, sub("\\.csv$", "_before_review_import.csv", wl_file), overwrite = FALSE)   # one-time backup
  wl$check_signature[m[ok]] <- sig[ok]; wl$coefficients[m[ok]] <- cf[ok]; wl$pair_based[m[ok]] <- ifelse(pair[ok], "yes", "")
  wl$review_status[m[ok]] <- st[ok]; wl$review_flag[m[ok]] <- rv$review_flag[ok]
  for (v in c("n_lncRNAs_in_paper", "expression_unit", "endpoint", "training_cohort", "validation_type", "validation_cohorts", "notes"))
    if (v %in% names(rv)) wl[[v]][m[ok]] <- rv[[v]][ok]
  write.csv(wl, wl_file, row.names = FALSE, na = "")
  review_summary <- list(rows = nrow(rv), matched = length(ok), unmatched = rv$paper_title[is.na(m)], status = table(st[ok]),
                         flags = sum(nzchar(rv$review_flag[ok]) & st[ok] == "included"))
  cat("Imported the review:", length(ok), "of", nrow(rv), "rows matched to the worklist.\n")
} else message("No review file yet in ", out_dir, ": the worklist is used as it is.")

# 3b. copy the reviewed signatures into the curation sheet (read by Script 10B)
reviewed <- nzchar(wl$review_status) | nzchar(trimws(wl$check_signature))
if (any(reviewed)) {
  file.copy(cur_file, sub("\\.csv$", "_before_review_import.csv", cur_file), overwrite = FALSE)   # one-time backup
  k <- match(wl$pmid[reviewed], cur$pmid)
  cur$check_signature[k[!is.na(k)]] <- wl$check_signature[reviewed][!is.na(k)]
  write.csv(cur, cur_file, row.names = FALSE, na = "")
  merged_n <- sum(!is.na(k))
  cat("Copied", merged_n, "reviewed papers into the curation sheet. Next: run Script 10B, then this script again, then 10D.\n")
} else cat("Worklist exists but has no entries yet:", file.path(getwd(), wl_file), "\n")

# 3c. R5: accuracy of the automatic extraction against the review
acc <- NULL
rv_rows <- which(nzchar(wl$review_status) & !grepl("^5 ", wl$priority))   # Scopus/WoS records have no automatic extraction
if (length(rv_rows)) {
  kc <- match(wl$pmid[rv_rows], cur$pmid)
  auto <- if ("signature_lncRNAs" %in% names(cur)) cur$signature_lncRNAs[kc] else rep("", length(kc)); auto[is.na(auto)] <- ""
  acc <- data.frame(pmid = wl$pmid[rv_rows], priority = wl$priority[rv_rows], status = wl$review_status[rv_rows],
                    n_auto = 0, n_manual = 0, overlap = 0)
  for (j in seq_along(rv_rows)) {
    a  <- unique(na.omit(map_id(splitn(auto[j]))))
    mm <- if (acc$status[j] == "included") unique(na.omit(map_id(splitn(wl$check_signature[rv_rows[j]])))) else character(0)
    acc$n_auto[j] <- length(a); acc$n_manual[j] <- length(mm); acc$overlap[j] <- length(intersect(a, mm))
  }
  acc$precision <- ifelse(acc$n_auto > 0, acc$overlap / acc$n_auto, NA)
  acc$recall    <- ifelse(acc$n_manual > 0, acc$overlap / acc$n_manual, NA)
  acc$exact     <- acc$n_auto > 0 & acc$n_auto == acc$n_manual & acc$overlap == acc$n_manual
  write.csv(acc, file.path(out_dir, "10c_extraction_accuracy.csv"), row.names = FALSE)
}


#### STEP 4. R1 + R2: every published lncRNA, three replication rules ##########

message("Testing ", sum(!is.na(pub_ids)), " published lncRNAs in three cohorts ...")
R <- data.frame(lncRNA = ST$lncRNA, n_signatures = ST$n_signatures, status_10B = ST$status, id = pub_ids)
R$median_TPM <- NA_real_; R$frac_TPM_ge1 <- NA_real_; R$frac_detected <- NA_real_
for (v in c("TCGA_HR", "TCGA_p", "CPTAC_HR", "CPTAC_p", "GEO_HR", "GEO_p", "meta_HR", "meta_p")) R[[v]] <- NA_real_
R$n_cohorts <- 0; R$same_direction <- NA
for (i in which(!is.na(R$id))) {
  id <- R$id[i]; tp <- TPMt[id, ]
  R$median_TPM[i] <- median(tp, na.rm = TRUE); R$frac_TPM_ge1[i] <- mean(tp >= 1, na.rm = TRUE); R$frac_detected[i] <- mean(tp > 0, na.rm = TRUE)
  if (!is.finite(R$frac_detected[i])) next
  if (R$frac_detected[i] < DETECT_FRAC) next
  B <- rbind(TCGA = cox_bs(tum$OS_months, tum$OS, Xt[id, ]), CPTAC = cox_bs(c_tt, c_ev, Xc[id, ]), GEO = cox_bs(g_tt, g_ev, Xg[id, ]))
  R$TCGA_HR[i] <- exp(B["TCGA", "beta"]); R$TCGA_p[i] <- bs_p(B["TCGA", ])
  R$CPTAC_HR[i] <- exp(B["CPTAC", "beta"]); R$CPTAC_p[i] <- bs_p(B["CPTAC", ])
  R$GEO_HR[i] <- exp(B["GEO", "beta"]); R$GEO_p[i] <- bs_p(B["GEO", ])
  mr <- meta_re(B); R$n_cohorts[i] <- mr[["k"]]; R$meta_HR[i] <- exp(mr[["beta"]]); R$meta_p[i] <- mr[["p"]]
  sg <- sign(B[stats::complete.cases(B), "beta"]); R$same_direction[i] <- length(sg) >= 2 && length(unique(sg)) == 1
}
R$measurable <- !is.na(R$frac_detected) & R$frac_detected >= DETECT_FRAC
R$rule_A_strict   <- grepl("^[456] ", R$status_10B)
R$rule_B_moderate <- R$measurable & lt(R$meta_p) & R$same_direction %in% TRUE & R$n_cohorts >= 2
dirC <- function(hr) !is.na(hr) & !is.na(R$TCGA_HR) & sign(log(hr)) == sign(log(R$TCGA_HR))
R$rule_C_lenient  <- R$measurable & lt(R$TCGA_p) & ((lt(R$CPTAC_p) & dirC(R$CPTAC_HR)) | (lt(R$GEO_p) & dirC(R$GEO_HR)))
write.csv(R, file.path(out_dir, "10c_lncRNA_replication_three_rules.csv"), row.names = FALSE)

w  <- R$n_signatures
low <- grepl("^1 ", R$status_10B)
rules <- data.frame(rule = c("A strict (FDR < 0.05, all cohorts agree)", "B moderate", "C lenient"),
  lncRNAs = c(sum(R$rule_A_strict), sum(R$rule_B_moderate), sum(R$rule_C_lenient)),
  share_of_uses = c(sum(w[R$rule_A_strict]), sum(w[R$rule_B_moderate]), sum(w[R$rule_C_lenient])) / sum(w))


#### STEP 5. R3: signature re-scoring sensitivity ##############################

tbeta <- setNames(rep(NA_real_, length(all_ids)), all_ids)
k6 <- match(all_ids, strip(res6$gene_id)); tbeta[!is.na(k6)] <- res6$TCGA_beta[k6[!is.na(k6)]]
kp <- match(all_ids, R$id); has_r <- !is.na(kp) & is.na(tbeta)
tbeta[has_r] <- log(R$TCGA_HR[kp[has_r]])
sgn <- sign(tbeta); sgn[is.na(sgn)] <- 0
detect_t <- rowMeans(TPMt > 0, na.rm = TRUE) >= DETECT_FRAC; detect_t[is.na(detect_t)] <- FALSE
Zt <- zrow(Xt); Zc <- zrow(Xc); Zg <- zrow(Xg)
pool_3 <- all_ids[sgn != 0 & detect_t & rowSums(!is.na(Xc)) >= 30 & rowSums(!is.na(Xg)) >= 30]
pool_c <- all_ids[sgn != 0 & detect_t & rowSums(!is.na(Xc)) >= 30]
score_of <- function(Z, ids) colMeans(Z[ids, , drop = FALSE] * sgn[ids], na.rm = TRUE)
test_ids <- function(ids, geo = TRUE) {
  bt <- cox_bs(tum$OS_months, tum$OS, score_of(Zt, ids)); bc <- cox_bs(c_tt, c_ev, score_of(Zc, ids))
  ext <- if (geo) meta_fe(rbind(bc, cox_bs(g_tt, g_ev, score_of(Zg, ids)))) else c(beta = bc[["beta"]], se = bc[["se"]],
           z = bc[["beta"]] / bc[["se"]], p = bs_p(bc))
  c(TCGA_HR = exp(bt[["beta"]]), TCGA_p = bs_p(bt), ext_HR = exp(ext[["beta"]]), ext_z = ext[["z"]], ext_p = ext[["p"]])
}
main <- RS[RS$tier %in% c("high", "medium"), ]
run_sens <- function(pool, geo, label) {
  out <- do.call(rbind, lapply(seq_len(nrow(main)), function(i) {
    ids <- intersect(na.omit(lnc_id(splitn(main$members[i]))), pool)
    ok  <- length(ids) >= 2 && length(ids) / main$n_members[i] >= MIN_COV_SENS
    v   <- if (ok) test_ids(ids, geo) else setNames(rep(NA_real_, 5), c("TCGA_HR", "TCGA_p", "ext_HR", "ext_z", "ext_p"))
    data.frame(pmid = main$pmid[i], k = length(ids), testable = ok, t(v))
  }))
  sizes <- sort(unique(out$k[out$testable]))
  message(label, ": ", sum(out$testable), " testable signatures; random benchmark over ", length(sizes), " sizes ...")
  RB <- do.call(rbind, lapply(sizes, function(k) {
    z <- t(vapply(seq_len(N_RANDOM), function(r) test_ids(sample(pool, k), geo)[c("TCGA_p", "ext_HR", "ext_z", "ext_p")], numeric(4)))
    data.frame(k = k, TCGA_p = z[, 1], ext_HR = z[, 2], ext_z = z[, 3], ext_p = z[, 4])
  }))
  out$random_percentile <- NA_real_
  for (i in which(out$testable)) out$random_percentile[i] <- mean(RB$ext_z[RB$k == out$k[i]] >= out$ext_z[i], na.rm = TRUE)
  tt <- out[out$testable, ]
  list(detail = out, random = RB, summary = data.frame(analysis = label, testable = nrow(tt),
    TCGA_significant = mean(lt(tt$TCGA_p) & tt$TCGA_HR > 1), replicates_externally = mean(lt(tt$ext_p) & tt$ext_HR > 1, na.rm = TRUE),
    beats_95pct_random = mean(tt$random_percentile < 0.05, na.rm = TRUE),
    random_TCGA_significant = mean(lt(RB$TCGA_p)), random_replicates_externally = mean(lt(RB$ext_p) & RB$ext_HR > 1, na.rm = TRUE),
    median_ext_z_published = median(tt$ext_z, na.rm = TRUE), median_ext_z_random = median(RB$ext_z, na.rm = TRUE)))
}
s1 <- run_sens(pool_3, TRUE,  "S1 50% coverage, low-expressed allowed, CPTAC+GEO")
s2 <- run_sens(pool_c, FALSE, "S2 50% coverage, low-expressed allowed, CPTAC only")
orig <- RS[RS$testable %in% TRUE & RS$tier %in% c("high", "medium"), ]
sens <- rbind(data.frame(analysis = "10B main (60% coverage, expressed only, CPTAC+GEO)", testable = nrow(orig),
  TCGA_significant = mean(lt(orig$TCGA_p) & orig$TCGA_HR > 1), replicates_externally = mean(orig$replicates_externally %in% TRUE),
  beats_95pct_random = mean(orig$beats_random %in% TRUE), random_TCGA_significant = NA, random_replicates_externally = NA,
  median_ext_z_published = median(orig$ext_z, na.rm = TRUE), median_ext_z_random = NA), s1$summary, s2$summary)
write.csv(sens, file.path(out_dir, "10c_rescoring_sensitivity.csv"), row.names = FALSE)
write.csv(rbind(cbind(analysis = "S1", s1$detail), cbind(analysis = "S2", s2$detail)),
          file.path(out_dir, "10c_rescoring_sensitivity_detail.csv"), row.names = FALSE)


#### STEP 6. R4: published coefficients (only if entered in the worklist) ######

# Score = sum(coef x term). A term is log2(TPM + 1) of one lncRNA ("NAME:coef"), or 1/0 for
# "expression of A > expression of B" in lncRNA-pair models ("A|B:coef"). Expression units differ
# from the authors' (FPKM, counts ...), which is a stated limitation of this check.
coef_res <- NULL
use_coef <- nzchar(trimws(wl$coefficients)) & !(wl$review_status %in% c("out_of_scope", "unextractable", "access_limited")) &
            tolower(trimws(wl$check_signature)) != "exclude"
term_row <- function(X, x) {
  if (grepl("|", x, fixed = TRUE)) {
    ab <- map_id(strsplit(x, "|", fixed = TRUE)[[1]][1:2])
    if (any(is.na(ab)) || !all(ab %in% rownames(X))) return(rep(NA_real_, ncol(X)))
    return(as.numeric(X[ab[1], ] > X[ab[2], ]))
  }
  id <- map_id(x); if (is.na(id) || !id %in% rownames(X)) return(rep(NA_real_, ncol(X)))
  as.numeric(X[id, ])
}
coef_score <- function(X, nm, cf) {
  Tm <- matrix(unlist(lapply(nm, function(x) term_row(X, x))), nrow = length(nm), byrow = TRUE)
  okr <- rowSums(!is.na(Tm)) > 0
  list(s = colSums(Tm[okr, , drop = FALSE] * cf[okr], na.rm = TRUE), n = sum(okr))
}
if (any(use_coef)) {
  coef_res <- do.call(rbind, lapply(which(use_coef), function(i) {
    parts <- splitn(clean_txt(wl$coefficients[i]))
    nm <- trimws(sub(":[^:]*$", "", parts)); cf <- suppressWarnings(as.numeric(trimws(sub("^.*:", "", parts))))
    keep <- !is.na(cf) & nzchar(nm) & grepl(":", parts, fixed = TRUE); nm <- nm[keep]; cf <- cf[keep]
    pair_model <- any(grepl("|", nm, fixed = TRUE))
    na_row <- data.frame(pmid = wl$pmid[i], n_terms = length(nm), n_used = 0, pair_model = pair_model, TCGA_HR = NA, TCGA_p = NA,
                         CPTAC_HR = NA, CPTAC_p = NA, GEO_HR = NA, GEO_p = NA, ext_HR = NA, ext_p = NA)
    if (length(nm) < 2) return(na_row)
    st <- coef_score(Xt, nm, cf); na_row$n_used <- st$n
    if (st$n < 2 || st$n / length(nm) < 0.5) return(na_row)      # at least half of the model terms measurable
    sc <- coef_score(Xc, nm, cf); sg <- coef_score(Xg, nm, cf)
    bt <- cox_bs(tum$OS_months, tum$OS, st$s)
    bc <- if (sc$n >= 2) cox_bs(c_tt, c_ev, sc$s) else c(beta = NA_real_, se = NA_real_)
    bg <- if (sg$n >= 2) cox_bs(g_tt, g_ev, sg$s) else c(beta = NA_real_, se = NA_real_)
    ex <- meta_fe(rbind(bc, bg))
    data.frame(pmid = wl$pmid[i], n_terms = length(nm), n_used = st$n, pair_model = pair_model,
               TCGA_HR = exp(bt[["beta"]]), TCGA_p = bs_p(bt), CPTAC_HR = exp(bc[["beta"]]), CPTAC_p = bs_p(bc),
               GEO_HR = exp(bg[["beta"]]), GEO_p = bs_p(bg), ext_HR = exp(ex[["beta"]]), ext_p = ex[["p"]])
  }))
  kr <- match(coef_res$pmid, as.character(RS$pmid))
  coef_res$equal_weight_testable   <- RS$testable[kr] %in% TRUE
  coef_res$equal_weight_replicates <- ifelse(coef_res$equal_weight_testable, RS$replicates_externally[kr] %in% TRUE, NA)
  write.csv(coef_res, file.path(out_dir, "10c_original_coefficients_rescoring.csv"), row.names = FALSE)
}


#### STEP 7. Key results #######################################################

cat("\n================ KEY RESULTS (Script 10C) ================\n")
cat("\n-- R1: published lncRNAs below 1 TPM (status 1 in 10B):", sum(low), "--\n")
cat("   measurable anyway (detected in >= 50% of tumours):", sum(low & R$measurable),
    "| median TPM of these (median):", signif(median(R$median_TPM[low], na.rm = TRUE), 2),
    "| replicate under rule B:", sum(low & R$rule_B_moderate), "| under rule C:", sum(low & R$rule_C_lenient), "\n")
cat("   share of tumours with TPM >= 1, median across low lncRNAs:", sprintf("%.0f%%", 100 * median(R$frac_TPM_ge1[low], na.rm = TRUE)), "\n")
cat("\n-- R2: replication under three rules (", nrow(R), "lncRNAs,", sum(w), "uses ) --\n")
rules$share_of_uses <- sprintf("%.0f%%", 100 * rules$share_of_uses); print(rules, row.names = FALSE)
cat("\n-- R3: signature re-scoring, main vs sensitivity analyses --\n")
pr <- sens; for (v in c("TCGA_significant", "replicates_externally", "beats_95pct_random", "random_TCGA_significant", "random_replicates_externally"))
  pr[[v]] <- ifelse(is.na(pr[[v]]), "", sprintf("%.0f%%", 100 * pr[[v]]))
pr$median_ext_z_published <- round(pr$median_ext_z_published, 2); pr$median_ext_z_random <- round(pr$median_ext_z_random, 2)
print(pr, row.names = FALSE, right = FALSE)
cat("\n-- R4: the authors' own coefficients --\n")
if (is.null(coef_res)) cat("   Not run yet: no coefficients in the review.\n") else {
  cr <- coef_res[!is.na(coef_res$TCGA_p), ]
  cat("   Signatures with coefficients:", nrow(coef_res), "| scored (>= half of terms measurable):", nrow(cr),
      "| of which lncRNA-pair models:", sum(cr$pair_model), "\n")
  cat("   significant in TCGA (p < 0.05, HR > 1):", pct(mean(lt(cr$TCGA_p) & cr$TCGA_HR > 1)),
      "| replicate externally (CPTAC+GEO pooled p < 0.05, HR > 1):", pct(mean(lt(cr$ext_p) & cr$ext_HR > 1, na.rm = TRUE)), "\n")
  both <- cr[!is.na(cr$equal_weight_replicates), ]
  if (nrow(both)) cat("   same signatures as equal-weight scores (n =", nrow(both), "): replicate", pct(mean(both$equal_weight_replicates)),
                      "| authors' model", pct(mean(lt(both$ext_p) & both$ext_HR > 1, na.rm = TRUE)),
                      "| same verdict:", pct(mean((lt(both$ext_p) & both$ext_HR > 1) == both$equal_weight_replicates)), "\n")
}
cat("\n-- R5: automatic extraction (10A) vs the review --\n")
if (!is.null(review_summary)) {
  cat("   Review rows:", review_summary$rows, "| matched to the worklist:", review_summary$matched,
      "| included rows with a flag to check:", review_summary$flags, "\n")
  if (length(review_summary$unmatched)) cat("   NOT matched:", paste(head(review_summary$unmatched, 5), collapse = " | "), "\n")
  print(review_summary$status)
  db_cur <- grepl("^Scopus/WoS", cur$record_source)
  if (any(db_cur)) cat("   Scopus / Web of Science records in the curation sheet:", sum(db_cur), "| included:",
                       sum(db_cur & !tolower(trimws(cur$check_signature)) %in% c("", "exclude")), "\n")
}
if (is.null(acc)) cat("   Not run yet: no review imported.\n") else for (p in sort(unique(acc$priority))) {
  a <- acc[acc$priority == p, ]; inc <- a[a$status == "included", ]
  cat("  ", p, ": reviewed", nrow(a), "| in scope", nrow(inc), "| out of scope / unextractable", sum(a$status %in% c("out_of_scope", "unextractable")),
      "| access-limited", sum(a$status == "access_limited"), "\n")
  cat("      in scope: exact match", pct(mean(inc$exact)), "| member precision (median)", pct(median(inc$precision, na.rm = TRUE)),
      "| member recall (median)", pct(median(inc$recall, na.rm = TRUE)), "| automatic found no names:", sum(inc$n_auto == 0), "\n")
}
cat("\nManual worklist:", file.path(getwd(), wl_file), if (merged_n > 0) paste0("(", merged_n, " reviewed papers merged)") else "", "\n")
cat("Files are in:", file.path(getwd(), out_dir), "\n")
