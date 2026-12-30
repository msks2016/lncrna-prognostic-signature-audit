###############################################################################
##  CODE RELEASE COPY - Paper 1 (re-test of published LUAD lncRNA signatures)
##  Pipeline step 10E of 14  |  execute via:  Rscript release/run_all.R
##  CANONICAL SOURCE: results/10_published_signatures/10E_final_statistics_and_figures.R
##  INPUTS  : 10a-10d tables; 10c_manual_review*.csv; scopus_wos_deduplication_log.csv
##  OUTPUTS : results/10_published_signatures/10e_*.csv, Figures 1-5, supplementary workbook
##  CHANGED : this header and the PROJECT_ROOT path block only. No analysis
##            code, threshold or output filename was modified.
##  PATHS   : set PROJECT_ROOT (env var) or run from the repository root.
###############################################################################
###############################################################################
# Script 10E - Final statistics, PRISMA flow, reporting quality, figures
#
# Uses only files already written by Scripts 10A-10D and the two review CSVs
# (no new models, no downloads). It adds the last numbers Paper 1 needs:
#   E1  PRISMA 2020 counts and flow diagram
#   E2  Reporting quality of the included signatures (from the manual review)
#   E3  Do the authors' own validation choices predict replication in our
#       test? (external public LUAD cohort, wet-lab work, coefficients given)
#   E4  Authors' coefficients vs equal weights: exact McNemar test
#   E5  Figures 1-5 (PNG + PDF) and one supplementary workbook
#
# The external-validation and wet-lab flags (E2/E3) are read from free text.
# Check them in 10e_reporting_quality.csv; edit EXCLUDE_GSE below if needed.
# Run time: < 1 min.  HOW TO RUN: Cmd+Shift+Enter.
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
SEARCH_DB   <- "PubMed"
SEARCH_DATE <- "2026-10-17"
SEARCH_DATE_SCOPUS <- ""     # fill in the Scopus search date, e.g. "2026-10-19"
SEARCH_DATE_WOS    <- ""     # fill in the Web of Science search date
DEDUP_LOG   <- "scopus_wos_deduplication_log.csv"   # in results/10_published_signatures (all Scopus/WoS records and their duplicate status)
REVIEW_PATTERN <- "^10c_manual_review.*[.]csv$"
# GEO sets that are NOT a LUAD survival validation (immunotherapy, single-cell,
# expression-only or other cancers). Any other GSE in the validation fields
# counts as an external public LUAD cohort.
EXCLUDE_GSE <- c("GSE78220", "GSE91061", "GSE135222", "GSE165252", "GSE126044", "GSE93157",   # immunotherapy
                 "GSE131907", "GSE171145", "GSE127465", "GSE179373", "GSE117570", "GSE148071", # single-cell
                 "GSE43458", "GSE40419", "GSE19804", "GSE10072", "GSE32863", "GSE75037",      # expression / classification only
                 "GSE20685", "GSE48390", "GSE58812", "GSE41613")                              # breast / oral cancer
OUR_TEST_COHORTS <- "GSE81089|CPTAC"       # our external cohorts: an author using them is not independent of our test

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
out_dir <- "results/10_published_signatures"
find_file <- function(rel) if (file.exists(rel)) rel else locate(basename(rel))
options(stringsAsFactors = FALSE)


#### STEP 1. Packages and helpers ##############################################

for (p in c("ggplot2", "patchwork", "openxlsx")) if (!requireNamespace(p, quietly = TRUE)) try(install.packages(p), silent = TRUE)
suppressPackageStartupMessages(library(ggplot2))
has_pw <- requireNamespace("patchwork", quietly = TRUE)
num <- function(x) suppressWarnings(as.numeric(x))
lg  <- function(x) toupper(trimws(as.character(x))) %in% c("TRUE", "T", "1", "YES")
lt  <- function(p) !is.na(p) & p < 0.05
pct <- function(x) ifelse(is.na(x), "", sprintf("%.0f%%", 100 * x))
fmt <- function(n) format(n, big.mark = ",", trim = TRUE)
rd  <- function(f, need = TRUE) {
  path <- file.path(out_dir, f)
  if (!file.exists(path)) { if (need) path <- find_file(path) else return(NULL) }
  x <- read.csv(path, colClasses = "character", check.names = FALSE, fileEncoding = "UTF-8-BOM"); x[is.na(x)] <- ""; x
}
# palette (validated): categorical slots 1-3 (blue, orange, aqua) plus a neutral grey
COL_PUB <- "#2a78d6"; COL_OTHER <- "#eb6834"; COL_3 <- "#1baf7a"; COL_GREY <- "#a8a7a1"
INK <- "#0b0b0b"; INK2 <- "#52514e"; RULE <- "#b8b6b0"
STATUS_LEVELS <- c("Not expressed (median TPM < 1)", "Not prognostic in TCGA", "TCGA only, fails replication",
                   "Replicates, but coding-gene overlap or proliferation", "Replicates, clean")
# colour = what the status means: grey not measurable, orange does not hold up, aqua holds up with a caveat, blue clean
STATUS_COLS <- setNames(c(COL_GREY, COL_OTHER, COL_OTHER, COL_3, COL_PUB), STATUS_LEVELS)
COLOUR_GROUP <- c("Not expressed (median TPM < 1)" = COL_GREY, "Does not replicate (not prognostic, or TCGA only)" = COL_OTHER,
                  "Replicates, with a caveat (coding-gene overlap or proliferation)" = COL_3, "Replicates, clean" = COL_PUB)
inside_legend <- function(x, y) if (utils::packageVersion("ggplot2") >= "3.5.0")
  theme(legend.position = "inside", legend.position.inside = c(x, y), legend.justification = c(1, 0)) else
  theme(legend.position = c(x, y), legend.justification = c(1, 0))
theme_pub <- function(base = 10) theme_classic(base_size = base) +
  theme(text = element_text(colour = INK), axis.text = element_text(colour = INK2), axis.line = element_line(colour = RULE),
        axis.ticks = element_line(colour = RULE), plot.title = element_text(face = "bold", size = base + 1),
        plot.subtitle = element_text(colour = INK2), legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_text(face = "bold"))
save_plot <- function(p, name, w = 7, h = 5) {
  ok <- tryCatch({
    ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
    ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h); TRUE
  }, error = function(e) { message("Figure ", name, " failed: ", conditionMessage(e)); FALSE })
  invisible(ok)
}
strip_neg <- function(x) {   # drop negated or wished-for phrases ("no external", "needs in vivo work") before keyword matching
  x <- gsub("\\b(need|needs|needed|lack|lacks|lacking|require|requires|required|should|future)\\b[^;,.()]*", " ", x, ignore.case = TRUE, perl = TRUE)
  gsub("\\b(no|none|not|without)\\b[^;,.()]*", " ", x, ignore.case = TRUE, perl = TRUE)
}


#### STEP 2. Inputs ############################################################

rv_files <- sort(list.files(out_dir, pattern = REVIEW_PATTERN, full.names = TRUE))
rv_files <- rv_files[!grepl("before_review_import|backup", rv_files)]
if (!length(rv_files)) stop("No review files (10c_manual_review*.csv) in ", out_dir)
rv_list <- lapply(rv_files, function(f) { x <- read.csv(f, colClasses = "character", check.names = FALSE, fileEncoding = "UTF-8-BOM"); x[is.na(x)] <- ""; x })
all_cols <- unique(unlist(lapply(rv_list, names)))
rv <- do.call(rbind, lapply(rv_list, function(x) { for (v in setdiff(all_cols, names(x))) x[[v]] <- ""; x[, all_cols] }))
for (v in c("doi", "found_in")) if (!v %in% names(rv)) rv[[v]] <- ""
rec_key <- function(pmid, doi, paper_id) {   # same key as Script 10C: PMID, otherwise "doi:<doi>"
  pmid <- trimws(pmid); doi <- tolower(trimws(sub("^https?://(dx\\.)?doi\\.org/", "", doi)))
  ifelse(nzchar(pmid), pmid, ifelse(nzchar(doi), paste0("doi:", doi), paste0("paper_", trimws(paper_id))))
}
rv$pmid <- rec_key(rv$pmid, rv$doi, rv$paper_id); rv$review_status <- tolower(trimws(rv$review_status))
rv$from_db_search <- nzchar(trimws(rv$found_in))     # found only through Scopus / Web of Science
DL <- rd(DEDUP_LOG, need = FALSE)
cur <- rd("10a_curation_sheet.csv")
RS  <- rd("10b_signature_rescoring.csv")
ST  <- rd("10b_published_lncRNA_status.csv")
SD  <- rd("10c_rescoring_sensitivity_detail.csv")
S3  <- rd("10d_S3_expression_matched_detail.csv")
ROB <- rd("10d_robustness_table.csv")
D1  <- rd("10d_published_vs_background.csv")
D2  <- rd("10d_published_given_TCGA_significance.csv")
CR  <- rd("10c_original_coefficients_rescoring.csv", need = FALSE)
R3r <- rd("10c_lncRNA_replication_three_rules.csv", need = FALSE)
message("Review files: ", paste(basename(rv_files), collapse = ", "), " (", nrow(rv), " rows)")


#### STEP 3. E1: PRISMA counts #################################################

excl_cat <- function(f) {
  f <- tolower(f)
  ifelse(grepl("conference abstract", f), "Conference abstract only",
  ifelse(grepl("retract|correction|corrigendum|notice|duplicate|re-using|reusing|review article|database", f),
         "Review, database, notice or duplicate",
  ifelse(grepl("diagnos|biology|single-lncrna|single lncrna|no signature|mechanistic|network|no prognostic|no multi|not a signature|module", f),
         "No prognostic lncRNA signature",
  ifelse(grepl("protein-coding|protein coding|mrna|mixed|gene signature|gene model|hub gene|mirna|microrna|not an lncrna|degs|genes", f),
         "Not an lncRNA-only signature",
  ifelse(grepl("lusc|nsclc|not luad|luad and lusc|luad\\+lusc|colorectal|breast|ovarian|gastric|osteoarthritis|hepatocellular|hcc|pan-cancer|cancer", f),
         "Not LUAD-specific or other disease", "Other")))))
}
rv$exclusion_category <- ""
oos <- rv$review_status == "out_of_scope"; rv$exclusion_category[oos] <- excl_cat(rv$review_flag[oos])
unx <- rv$review_status == "unextractable"
not_ret <- unx & grepl("not retriev", rv$review_flag, ignore.case = TRUE)
rv$exclusion_category[unx & !not_ret] <- "Signature list not available"
rv$exclusion_category[not_ret] <- "Full text not retrieved"
P <- list(pubmed = sum(!rv$from_db_search), scopus = NA, wos = NA, duplicates = 0, db_new = sum(rv$from_db_search),
          sought = nrow(rv), not_retrieved = sum(not_ret))
if (!is.null(DL)) {
  kept <- grepl("^new record", DL$dedup_status)
  P$scopus <- sum(DL$source_db == "Scopus"); P$wos <- sum(DL$source_db == "WoS"); P$duplicates <- sum(!kept)
  if (sum(kept) != P$db_new) message("WARNING: the deduplication log keeps ", sum(kept), " Scopus/WoS records, but the review has ",
                                     P$db_new, " rows with a found_in value")
} else if (P$db_new > 0) message("WARNING: Scopus/WoS rows are in the review but ", DEDUP_LOG, " is not in ", out_dir,
                                 ": the PRISMA identification box will be incomplete")
P$identified <- P$pubmed + sum(c(P$scopus, P$wos), na.rm = TRUE)
P$assessed <- P$sought - P$not_retrieved
P$excluded <- sum(oos) + sum(unx & !not_ret)
P$included <- sum(rv$review_status == "included")
P$access_limited <- sum(rv$review_status == "access_limited")
main <- RS[RS$tier %in% c("high", "medium"), ]
P$analysed <- nrow(main); P$unmappable <- P$included - P$analysed
P$lncRNAs <- nrow(ST); P$uses <- sum(num(ST$n_signatures), na.rm = TRUE)
s1d <- SD[SD$analysis == "S1", ]; s2d <- SD[SD$analysis == "S2", ]
P$t_main <- sum(lg(main$testable)); P$t_s1 <- sum(lg(s1d$testable)); P$t_s2 <- sum(lg(s2d$testable)); P$t_s3 <- nrow(S3)
P$coef_scored <- if (is.null(CR)) 0 else sum(!is.na(num(CR$TCGA_p)))
excl_tab <- sort(table(rv$exclusion_category[oos | (unx & !not_ret)]), decreasing = TRUE)


#### STEP 4. E2: reporting quality of included signatures ######################

Q <- rv[rv$review_status == "included", ]
k <- match(Q$pmid, trimws(cur$pmid))
Q$year <- num(cur$year[k]); Q$journal <- cur$journal[k]; Q$theme <- cur$theme[k]
val_txt <- paste(Q$validation_type, Q$validation_cohorts)
gse_all <- regmatches(val_txt, gregexpr("GSE[0-9]{3,6}", val_txt))
Q$GEO_in_validation <- vapply(gse_all, function(g) paste(unique(g), collapse = "; "), "")
Q$external_public_LUAD <- vapply(seq_along(gse_all), function(i) length(setdiff(unique(gse_all[[i]]), EXCLUDE_GSE)) > 0, NA) |
  grepl("CPTAC|ICGC|SurvExpress|MCTP|Okayama", strip_neg(val_txt), ignore.case = TRUE)
Q$uses_our_test_cohorts <- grepl(OUR_TEST_COHORTS, val_txt, ignore.case = TRUE)
Q$wet_lab <- grepl(paste0("PCR|knockdown|siRNA|shRNA|overexpress|in vitro|in vivo|xenograft|cell line|(?<!single-)\\bcells?\\b|A549|H1299|PC-?9|BEAS-2B|",
                          "CCK-?8|transwell|colony|\\bISH\\b|FISH|IHC|immunohisto|tissue"), strip_neg(paste(val_txt, Q$notes)), ignore.case = TRUE, perl = TRUE)
# rows without any recorded validation details are unknown (NA), not "internal only"
Q$validation_recorded <- nzchar(trimws(gsub("\\bNR\\b|Not available \\(full text not retrieved\\)|not reported", "", val_txt, ignore.case = TRUE)))
Q$external_public_LUAD[!Q$validation_recorded] <- NA; Q$wet_lab[!Q$validation_recorded] <- NA
Q$coefficients_reported <- nzchar(trimws(Q$coefficients))
Q$pair_model <- grepl("|", Q$coefficients, fixed = TRUE) | grepl("pair model|lncRNA-pair", Q$notes, ignore.case = TRUE)
Q$reporting_issue <- grepl("Reporting issue", Q$notes, fixed = TRUE)
Q$n_lncRNAs <- num(Q$n_lncRNAs_in_paper)
nsig <- vapply(strsplit(Q$check_signature, ";"), function(x) sum(nzchar(trimws(x))), 1)
Q$n_lncRNAs[is.na(Q$n_lncRNAs)] <- nsig[is.na(Q$n_lncRNAs)]
Q$period <- cut(Q$year, c(-Inf, 2020, 2022, Inf), labels = c("up to 2020", "2021-2022", "2023 onward"))
rq_row <- function(d, label) data.frame(group = label, signatures = nrow(d), validation_recorded = sum(d$validation_recorded),
  coefficients_reported = mean(d$coefficients_reported), external_public_LUAD_cohort = mean(d$external_public_LUAD, na.rm = TRUE),
  used_GSE81089_or_CPTAC = mean(d$uses_our_test_cohorts), wet_lab_validation = mean(d$wet_lab, na.rm = TRUE),
  reporting_issue_noted = mean(d$reporting_issue), median_size = median(d$n_lncRNAs, na.rm = TRUE),
  IQR_size = paste(quantile(d$n_lncRNAs, c(0.25, 0.75), na.rm = TRUE), collapse = "-"))
RQ <- rbind(rq_row(Q, "All included"), do.call(rbind, lapply(levels(Q$period), function(l) rq_row(Q[Q$period %in% l, ], l))))
qcols <- c("pmid", "year", "journal", "theme", "n_lncRNAs", "coefficients_reported", "validation_recorded", "external_public_LUAD", "uses_our_test_cohorts",
           "wet_lab", "pair_model", "reporting_issue", "GEO_in_validation", "validation_type", "validation_cohorts")
write.csv(Q[, qcols], file.path(out_dir, "10e_reporting_quality.csv"), row.names = FALSE)
write.csv(RQ, file.path(out_dir, "10e_reporting_quality_summary.csv"), row.names = FALSE)
gse_freq <- sort(table(unlist(lapply(gse_all, unique))), decreasing = TRUE)


#### STEP 5. E3: authors' validation choices vs replication in our test ########

mk <- function(d, kcol, rep, beats, label) data.frame(analysis = label, pmid = trimws(d$pmid), k = num(d[[kcol]]), replicates = rep, beats_random = beats)
A_main <- mk(main[lg(main$testable), ], "n_measured", lg(main$replicates_externally[lg(main$testable)]),
             lg(main$beats_random[lg(main$testable)]), "Main")
s1t <- s1d[lg(s1d$testable), ]
A_s1 <- mk(s1t, "k", lt(num(s1t$ext_p)) & num(s1t$ext_HR) > 1, num(s1t$random_percentile) < 0.05, "S1")
A_s3 <- mk(S3, "k", lt(num(S3$ext_p)) & num(S3$ext_HR) > 1, num(S3$random_percentile) < 0.05, "S3 matched")
feat <- Q[, c("pmid", "external_public_LUAD", "uses_our_test_cohorts", "wet_lab", "coefficients_reported")]
text_mined <- data.frame(pmid = trimws(main$pmid), text_mined_external = lg(main$external))
assoc <- function(d, f, out) {
  d <- d[!is.na(d[[f]]) & !is.na(d[[out]]), ]
  x <- as.logical(d[[f]]); y <- as.logical(d[[out]])
  res <- data.frame(analysis = d$analysis[1], feature = f, outcome = out, n_with = sum(x), rate_with = mean(y[x]),
                    n_without = sum(!x), rate_without = mean(y[!x]), fisher_OR = NA, fisher_p = NA, adj_OR_size = NA, adj_p = NA)
  if (sum(x) >= 3 && sum(!x) >= 3) {
    ft <- fisher.test(table(factor(x, c(TRUE, FALSE)), factor(y, c(TRUE, FALSE))))
    res$fisher_OR <- unname(ft$estimate); res$fisher_p <- ft$p.value
    gl <- tryCatch(suppressWarnings(glm(y ~ x + log(k), family = binomial, data = data.frame(y = y, x = x, k = d$k))), error = function(e) NULL)
    if (!is.null(gl) && "xTRUE" %in% rownames(coef(summary(gl)))) {
      co <- coef(summary(gl))["xTRUE", ]; res$adj_OR_size <- exp(co[[1]]); res$adj_p <- co[[4]]
    }
  }
  res
}
E3 <- NULL
for (A in list(A_main, A_s1, A_s3)) {
  d <- merge(A, feat, by = "pmid"); if (A$analysis[1] == "Main") d <- merge(d, text_mined, by = "pmid", all.x = TRUE)
  fs <- c("external_public_LUAD", "wet_lab", "coefficients_reported", if (A$analysis[1] == "Main") "text_mined_external")
  for (f in fs) for (o in c("replicates", "beats_random")) E3 <- rbind(E3, assoc(d, f, o))
  d2 <- d[!d$uses_our_test_cohorts, ]                    # sensitivity: authors did not use GSE81089 or CPTAC
  if (nrow(d2)) for (o in c("replicates", "beats_random")) {
    r <- assoc(d2, "external_public_LUAD", o); r$feature <- "external_public_LUAD (excl. GSE81089/CPTAC users)"; E3 <- rbind(E3, r)
  }
}
write.csv(E3, file.path(out_dir, "10e_validation_vs_replication.csv"), row.names = FALSE)


#### STEP 6. E4: authors' coefficients vs equal weights (paired) ###############

pair_test <- function(a, b, label) {
  ok <- !is.na(a) & !is.na(b); a <- a[ok]; b <- b[ok]
  eq_only <- sum(b & !a); au_only <- sum(a & !b)
  data.frame(comparison = label, n_pairs = length(a), equal_weight_replicates = mean(b), authors_model_replicates = mean(a),
             same_verdict = mean(a == b), only_equal_weight = eq_only, only_authors = au_only,
             exact_McNemar_p = if (eq_only + au_only > 0) binom.test(au_only, eq_only + au_only)$p.value else NA)
}
E4 <- NULL
if (!is.null(CR)) {
  CR$scored <- !is.na(num(CR$TCGA_p))
  CR$authors_replicates <- lt(num(CR$ext_p)) & num(CR$ext_HR) > 1
  sc <- CR[CR$scored, ]
  m1 <- lg(sc$equal_weight_testable)
  E4 <- pair_test(sc$authors_replicates[m1], lg(sc$equal_weight_replicates[m1]), "vs equal weights, main analysis")
  ks <- match(trimws(sc$pmid), A_s1$pmid)
  E4 <- rbind(E4, pair_test(sc$authors_replicates[!is.na(ks)], A_s1$replicates[ks[!is.na(ks)]], "vs equal weights, S1"))
  write.csv(E4, file.path(out_dir, "10e_coefficients_vs_equal_weights.csv"), row.names = FALSE)
}


#### STEP 7. E5: figures #######################################################

# Fig 1. PRISMA 2020 flow diagram
box <- function(x0, x1, yc, label, hj = 0.5) {
  nl <- lengths(strsplit(label, "\n", fixed = TRUE)); h <- 0.25 + 0.3 * nl
  data.frame(x0 = x0, x1 = x1, y0 = yc - h / 2, y1 = yc + h / 2, yc = yc, tx = if (hj == 0) x0 + 0.15 else (x0 + x1) / 2, hj = hj, label = label)
}
excl_lines <- paste0(names(excl_tab), ": ", as.integer(excl_tab), collapse = "\n")
B <- rbind(
  box(-1.9, 1.9, 10.8, sprintf("Records identified in %s\n(search %s)\nn = %s", SEARCH_DB, SEARCH_DATE, fmt(P$identified))),
  box(-1.9, 1.9, 9.0, sprintf("Reports sought for retrieval\nn = %s", fmt(P$sought))),
  box(-1.9, 1.9, 6.6, sprintf("Reports assessed for eligibility\nn = %s", fmt(P$assessed))),
  box(-1.9, 1.9, 4.2, sprintf("Studies included\n(LUAD lncRNA prognostic signatures)\nn = %s", fmt(P$included))),
  box(-1.9, 1.9, 2.3, sprintf("Signatures analysed\nn = %s\n(%s distinct lncRNAs, %s uses)", fmt(P$analysed), fmt(P$lncRNAs), fmt(P$uses))),
  box(-1.9, 1.9, 0.4, sprintf("Signatures re-scored\nmain %d | S1 %d | S2 %d | S3 %d\nauthors' coefficients %d", P$t_main, P$t_s1, P$t_s2, P$t_s3, P$coef_scored)),
  box(2.4, 7.4, 9.0, sprintf("Reports not retrieved (publisher page unavailable)\nn = %d", P$not_retrieved), 0),
  box(2.4, 7.4, 6.6, sprintf("Reports excluded, n = %d\n%s", P$excluded, excl_lines), 0),
  box(2.4, 7.4, 4.2, sprintf("Fewer than 2 lncRNAs mapped to GENCODE v36\nn = %d", P$unmappable), 0))
main_ix <- 1:6
arr <- rbind(data.frame(x = 0, xend = 0, y = B$y0[main_ix[-6]], yend = B$y1[main_ix[-1]]),
             data.frame(x = 1.9, xend = 2.4, y = B$yc[c(2, 3, 4)], yend = B$yc[c(2, 3, 4)]))
fig1 <- ggplot() +
  geom_rect(data = B, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1), fill = "white", colour = INK2, linewidth = 0.4) +
  geom_text(data = B, aes(x = tx, y = yc, label = label, hjust = hj), size = 3, lineheight = 0.95, colour = INK) +
  geom_segment(data = arr, aes(x = x, xend = xend, y = y, yend = yend), colour = INK2, linewidth = 0.4,
               arrow = arrow(length = unit(1.8, "mm"), type = "closed")) +
  coord_cartesian(xlim = c(-2, 7.5), ylim = c(-0.4, 11.6), expand = FALSE) + theme_void()
save_plot(fig1, "10e_fig1_PRISMA_flow", w = 9.5, h = 7.5)

# Fig 2. What published signatures are made of
grp <- function(s) ifelse(grepl("^1 ", s), STATUS_LEVELS[1], ifelse(grepl("^2 ", s), STATUS_LEVELS[2],
                    ifelse(grepl("^3 ", s), STATUS_LEVELS[3], ifelse(grepl("^[45] ", s), STATUS_LEVELS[4], STATUS_LEVELS[5]))))
ST$group <- factor(grp(ST$status), STATUS_LEVELS); ST$n_sig <- num(ST$n_signatures); ST$one <- 1
ST$colour_group <- factor(names(COLOUR_GROUP)[c(1, 2, 2, 3, 4)][as.integer(ST$group)], names(COLOUR_GROUP))
g2 <- aggregate(cbind(uses = n_sig, lncRNAs = one) ~ group, data = ST, FUN = sum)
g2$label <- sprintf("%s uses (%s) | %s lncRNAs", fmt(g2$uses), pct(g2$uses / sum(g2$uses)), fmt(g2$lncRNAs))
f2a <- ggplot(g2, aes(x = uses, y = group, fill = group)) + geom_col(width = 0.7) +
  geom_text(aes(label = label), hjust = -0.04, size = 3, colour = INK2) +
  scale_fill_manual(values = STATUS_COLS, guide = "none") + scale_y_discrete(limits = rev(STATUS_LEVELS)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.55))) +
  labs(title = "A  Every use of a lncRNA in a published LUAD signature", x = "Uses in published signatures", y = NULL) + theme_pub()
top <- ST[ST$n_sig >= 8, ]; top <- top[order(top$n_sig, top$lncRNA), ]; top$lncRNA <- factor(top$lncRNA, top$lncRNA)
f2b <- ggplot(top, aes(x = n_sig, y = lncRNA, colour = colour_group)) +
  geom_segment(aes(x = 0, xend = n_sig, yend = lncRNA), colour = RULE, linewidth = 0.4) + geom_point(size = 2.6) +
  scale_colour_manual(values = COLOUR_GROUP, drop = TRUE) + scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(title = "B  The most reused lncRNAs (8 or more signatures)", x = "Signatures using the lncRNA", y = NULL, colour = NULL) +
  theme_pub() + inside_legend(0.98, 0.04) + theme(legend.direction = "vertical", axis.text.y = element_text(size = 7.5),
                                                 legend.background = element_rect(fill = "white", colour = NA))
if (has_pw) save_plot(patchwork::wrap_plots(f2a, f2b, ncol = 1, heights = c(1, 3.4)), "10e_fig2_composition", w = 8.5, h = 10.5) else {
  save_plot(f2a, "10e_fig2a_composition", w = 8.5, h = 3); save_plot(f2b, "10e_fig2b_most_reused", w = 7, h = 8) }

# Fig 3. Selection: published vs background, and the fair test
ind <- D1[D1$rule == "Independent: TCGA + pooled CPTAC/GEO" & D1$class %in% c("expressed", "low"), ]
p3a <- rbind(data.frame(class = ind$class, group = "Published", rate = num(ind$published_rate), n = num(ind$published_n)),
             data.frame(class = ind$class, group = "Never published", rate = num(ind$other_rate), n = num(ind$other_n)))
p3a$class <- factor(ifelse(p3a$class == "expressed", "Expressed\n(median TPM >= 1)", "Low\n(median TPM < 1)"))
p3a$group <- factor(p3a$group, c("Published", "Never published"))
f3a <- ggplot(p3a, aes(x = class, y = 100 * rate, fill = group)) + geom_col(position = position_dodge(0.8), width = 0.72) +
  geom_text(aes(label = sprintf("%.0f%%\nn = %s", 100 * rate, fmt(n))), position = position_dodge(0.8), vjust = -0.2, size = 2.8, colour = INK2, lineheight = 0.9) +
  scale_fill_manual(values = c("Published" = COL_PUB, "Never published" = COL_OTHER)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.3))) +
  labs(title = "A  Independent replication", subtitle = "TCGA + pooled CPTAC/GSE81089, same direction", x = NULL, y = "lncRNAs that replicate (%)", fill = NULL) + theme_pub()
d2 <- D2[1, ]; n_t <- num(d2$tcga_significant); n_p <- num(d2$of_which_published); n_n <- n_t - n_p
a <- round(num(d2$replicate_if_published) * n_p); cc <- round(num(d2$replicate_if_not) * n_n)
ft_c <- fisher.test(matrix(c(a, n_p - a, cc, n_n - cc), 2, byrow = TRUE))
p3b <- data.frame(model = factor(c("Crude", "Adjusted for TCGA effect size\nand expression"), c("Adjusted for TCGA effect size\nand expression", "Crude")),
                  OR = c(unname(ft_c$estimate), num(d2$adjusted_OR)), lo = c(ft_c$conf.int[1], num(d2$adj_OR_low)),
                  hi = c(ft_c$conf.int[2], num(d2$adj_OR_high)), p = c(ft_c$p.value, num(d2$adjusted_p)))
f3b <- ggplot(p3b, aes(x = OR, y = model)) + geom_vline(xintercept = 1, linetype = 2, colour = RULE) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.15, orientation = "y", colour = COL_PUB, linewidth = 0.6) + geom_point(size = 3, colour = COL_PUB) +
  geom_text(aes(label = sprintf("OR %.2f (%.2f-%.2f), p = %s", OR, lo, hi, signif(p, 2))), vjust = -1.1, size = 2.9, colour = INK2) +
  scale_x_log10() + labs(title = "B  Among TCGA-significant lncRNAs", x = "Odds ratio: published vs not, for independent replication (log scale)",
                         y = NULL, subtitle = sprintf("%s lncRNAs (%s published): %s vs %s replicate", fmt(n_t), fmt(n_p),
                                                      pct(num(d2$replicate_if_published)), pct(num(d2$replicate_if_not)))) + theme_pub()
if (has_pw) save_plot(patchwork::wrap_plots(f3a, f3b, ncol = 2, widths = c(1, 1.3)), "10e_fig3_selection", w = 11, h = 4.5) else {
  save_plot(f3a, "10e_fig3a_background", 5.5, 4.5); save_plot(f3b, "10e_fig3b_fair_test", 6.5, 4) }

# Fig 4. Signatures vs random lncRNA sets, four analyses
labs4 <- c("Main", "S1", "S2", "S3 matched")
rob <- data.frame(analysis = factor(labs4[seq_len(nrow(ROB))], labs4), pub = num(ROB$replicates_externally), rnd = num(ROB$random_replicates_externally),
                  beats = num(ROB$beats_95pct_random), n = num(ROB$testable))
p4a <- rbind(data.frame(analysis = rob$analysis, set = "Published signatures", v = rob$pub),
             data.frame(analysis = rob$analysis, set = "Random lncRNA sets", v = rob$rnd))
p4a$set <- factor(p4a$set, c("Published signatures", "Random lncRNA sets"))
f4a <- ggplot(p4a[!is.na(p4a$v), ], aes(x = analysis, y = 100 * v, fill = set)) + geom_col(position = position_dodge(0.8), width = 0.72) +
  geom_text(aes(label = sprintf("%.0f%%", 100 * v)), position = position_dodge(0.8), vjust = -0.4, size = 2.9, colour = INK2) +
  scale_fill_manual(values = c("Published signatures" = COL_PUB, "Random lncRNA sets" = COL_OTHER)) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.04))) +
  labs(title = "A  Replicate in CPTAC + GSE81089", x = NULL, y = "% replicating (p < 0.05, HR > 1)", fill = NULL) + theme_pub()
f4b <- ggplot(rob, aes(x = analysis, y = 100 * beats)) + geom_col(width = 0.6, fill = COL_PUB) +
  geom_hline(yintercept = 5, linetype = 2, colour = INK2) +
  annotate("text", x = 0.5, y = 5, label = "5% expected by chance", hjust = 0, vjust = -0.6, size = 2.8, colour = INK2) +
  geom_text(aes(label = sprintf("%.0f%%\n(n = %d)", 100 * beats, n)), vjust = -0.2, size = 2.9, colour = INK2, lineheight = 0.9) +
  scale_y_continuous(limits = c(0, 50), expand = expansion(mult = c(0, 0.04))) +
  labs(title = "B  Beat 95% of random sets of the same size", x = NULL, y = "% of published signatures") + theme_pub()
if (has_pw) save_plot(patchwork::wrap_plots(f4a, f4b, ncol = 2), "10e_fig4_signatures_vs_random", w = 10, h = 4.5) else {
  save_plot(f4a, "10e_fig4a_replication", 5.5, 4.5); save_plot(f4b, "10e_fig4b_beats_random", 4.5, 4.5) }

# Fig 5. Authors' coefficients vs equal weights; authors' external validation vs our test
if (!is.null(E4)) {
  p5a <- rbind(data.frame(cmp = E4$comparison, model = "Equal weights", v = E4$equal_weight_replicates, n = E4$n_pairs, p = E4$exact_McNemar_p),
               data.frame(cmp = E4$comparison, model = "Authors' coefficients", v = E4$authors_model_replicates, n = E4$n_pairs, p = E4$exact_McNemar_p))
  nm5 <- ifelse(grepl("main", p5a$cmp), "Main analysis", "S1 (50% coverage)")
  p5a$cmp <- factor(sprintf("%s\n(n = %d pairs, McNemar p = %s)", nm5, p5a$n, signif(p5a$p, 2)))
  p5a$model <- factor(p5a$model, c("Equal weights", "Authors' coefficients"))
  f5a <- ggplot(p5a, aes(x = cmp, y = 100 * v, fill = model)) + geom_col(position = position_dodge(0.8), width = 0.72) +
    geom_text(aes(label = sprintf("%.0f%%", 100 * v)), position = position_dodge(0.8), vjust = -0.4, size = 2.9, colour = INK2) +
    scale_fill_manual(values = c("Equal weights" = COL_PUB, "Authors' coefficients" = COL_3)) +
    scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.04))) +
    labs(title = "A  Same signatures, two scoring rules", x = NULL, y = "% replicating externally", fill = NULL) + theme_pub()
} else f5a <- NULL
p5b <- E3[E3$feature == "external_public_LUAD", ]
p5b <- rbind(data.frame(analysis = p5b$analysis, outcome = p5b$outcome, group = "Authors used an external LUAD cohort", v = p5b$rate_with, n = p5b$n_with, p = p5b$fisher_p),
             data.frame(analysis = p5b$analysis, outcome = p5b$outcome, group = "Internal validation only", v = p5b$rate_without, n = p5b$n_without, p = p5b$fisher_p))
p5b$outcome <- factor(ifelse(p5b$outcome == "replicates", "Replicate externally", "Beat 95% of random sets"), c("Replicate externally", "Beat 95% of random sets"))
p5b$group <- factor(p5b$group, c("Authors used an external LUAD cohort", "Internal validation only"))
pv5 <- aggregate(cbind(top = 100 * v) ~ analysis + outcome + p, data = p5b, FUN = max)
pv5$label <- sprintf("p = %s", signif(pv5$p, 2))
f5b <- ggplot(p5b[!is.na(p5b$v), ], aes(x = analysis, y = 100 * v, fill = group)) + geom_col(position = position_dodge(0.8), width = 0.72) +
  geom_text(aes(label = sprintf("%.0f%%\nn=%d", 100 * v, n)), position = position_dodge(0.8), vjust = -0.15, size = 2.5, colour = INK2, lineheight = 0.85) +
  geom_text(data = pv5, aes(x = analysis, y = top + 15, label = label), inherit.aes = FALSE, size = 2.6, colour = INK, fontface = "italic") +
  facet_wrap(~ outcome) + scale_fill_manual(values = c("Authors used an external LUAD cohort" = COL_PUB, "Internal validation only" = COL_OTHER)) +
  scale_y_continuous(limits = c(0, 125), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0))) +
  labs(title = "B  Does the authors' own external validation predict our result?", subtitle = "Fisher exact p per analysis",
       x = NULL, y = "% of signatures", fill = NULL) + theme_pub()
if (has_pw && !is.null(f5a)) save_plot(patchwork::wrap_plots(f5a, f5b, ncol = 2, widths = c(1, 1.6)), "10e_fig5_coefficients_and_validation", w = 12, h = 4.8) else {
  if (!is.null(f5a)) save_plot(f5a, "10e_fig5a_coefficients", 5, 4.5); save_plot(f5b, "10e_fig5b_validation", 7, 4.5) }


#### STEP 8. Supplementary workbook ############################################

TS1 <- merge(rv[, intersect(c("paper_id", "pmid", "paper_title", "review_status", "exclusion_category", "review_flag",
                             "n_lncRNAs_in_paper", "check_signature", "coefficients", "validation_type", "validation_cohorts", "notes"), names(rv))],
             cur[, c("pmid", "year", "journal", "doi")], by = "pmid", all.x = TRUE)
TS1 <- TS1[order(num(TS1$paper_id)), ]
TS2 <- merge(main[, intersect(c("pmid", "year", "theme", "n_members", "members", "n_measured", "testable", "TCGA_HR", "TCGA_p",
                               "ext_HR", "ext_p", "replicates_externally", "random_percentile", "beats_random"), names(main))],
             setNames(s1t[, c("pmid", "k", "ext_HR", "ext_p", "random_percentile")], c("pmid", "S1_k", "S1_ext_HR", "S1_ext_p", "S1_random_percentile")),
             by = "pmid", all.x = TRUE)
TS2 <- merge(TS2, setNames(S3[, c("pmid", "k", "ext_HR", "ext_p", "random_percentile")], c("pmid", "S3_k", "S3_ext_HR", "S3_ext_p", "S3_random_percentile")),
             by = "pmid", all.x = TRUE)
TS3 <- if (!is.null(R3r)) merge(ST[, setdiff(names(ST), c("group", "n_sig", "one", "colour_group"))], R3r[, intersect(c("lncRNA", "median_TPM", "frac_TPM_ge1", "rule_A_strict",
                                  "rule_B_moderate", "rule_C_lenient"), names(R3r))], by = "lncRNA", all.x = TRUE) else ST
sheets <- list(S1_papers = TS1, S2_signature_rescoring = TS2, S3_lncRNA_status = TS3, S4_reporting_quality = RQ,
               S5_validation_vs_replication = E3, S6_coefficients_vs_equal = if (is.null(E4)) data.frame() else E4,
               S7_robustness = ROB, S8_background = D1)
if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(sheets, file.path(out_dir, "10e_supplementary_tables.xlsx"), overwrite = TRUE)
} else for (s in names(sheets)) write.csv(sheets[[s]], file.path(out_dir, paste0("10e_", s, ".csv")), row.names = FALSE)


#### KEY RESULTS ###############################################################

cat("\n================ KEY RESULTS (Script 10E) ================\n")
cat("\n-- E1: PRISMA --\n")
cat(sprintf("Identified %s (%s, %s) | sought %s | not retrieved %d | assessed %s | excluded %d | included %d | access-limited left %d\n",
            fmt(P$identified), SEARCH_DB, SEARCH_DATE, fmt(P$sought), P$not_retrieved, fmt(P$assessed), P$excluded, P$included, P$access_limited))
cat(sprintf("Analysed %d (unmappable %d) | %s distinct lncRNAs, %s uses | re-scored: main %d, S1 %d, S2 %d, S3 %d, authors' coefficients %d\n",
            P$analysed, P$unmappable, fmt(P$lncRNAs), fmt(P$uses), P$t_main, P$t_s1, P$t_s2, P$t_s3, P$coef_scored))
cat("Exclusion reasons:\n"); print(as.data.frame(excl_tab, responseName = "n"), row.names = FALSE)
if (any(rv$exclusion_category == "Other")) cat("   'Other' (check these flags):", paste(rv$pmid[rv$exclusion_category == "Other"], collapse = ", "), "\n")

cat("\n-- E2: reporting quality (included signatures) --\n")
rqp <- RQ; for (v in c("coefficients_reported", "external_public_LUAD_cohort", "used_GSE81089_or_CPTAC", "wet_lab_validation", "reporting_issue_noted")) rqp[[v]] <- pct(rqp[[v]])
print(rqp, row.names = FALSE, right = FALSE)
cat("GEO sets named in validation fields (top 15):\n"); print(head(gse_freq, 15))
cat("   counted as NOT a LUAD survival cohort (EXCLUDE_GSE) when present:", paste(intersect(names(gse_freq), EXCLUDE_GSE), collapse = ", "), "\n")

cat("\n-- E3: authors' validation choices vs replication in our test --\n")
e3p <- E3; e3p$rate_with <- pct(e3p$rate_with); e3p$rate_without <- pct(e3p$rate_without)
e3p$fisher_OR <- round(e3p$fisher_OR, 2); e3p$fisher_p <- signif(e3p$fisher_p, 2); e3p$adj_OR_size <- round(e3p$adj_OR_size, 2); e3p$adj_p <- signif(e3p$adj_p, 2)
print(e3p, row.names = FALSE, right = FALSE)

cat("\n-- E4: authors' coefficients vs equal weights (same signatures) --\n")
if (is.null(E4)) cat("   No coefficient re-scoring file found.\n") else {
  e4p <- E4; for (v in c("equal_weight_replicates", "authors_model_replicates", "same_verdict")) e4p[[v]] <- pct(e4p[[v]])
  e4p$exact_McNemar_p <- signif(e4p$exact_McNemar_p, 2); print(e4p, row.names = FALSE, right = FALSE)
  cat(sprintf("   Authors' models significant in TCGA (p < 0.05, HR > 1): %s of %d scored\n",
              pct(mean(lt(num(sc$TCGA_p)) & num(sc$TCGA_HR) > 1)), nrow(sc)))
}
cat("\nFigures: 10e_fig1-5 (PNG + PDF) | tables: 10e_supplementary_tables.xlsx, 10e_reporting_quality.csv (check the flags)\n")
cat("Files are in:", normalizePath(out_dir), "\n")
