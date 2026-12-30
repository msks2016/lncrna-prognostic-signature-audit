###############################################################################
##  CODE RELEASE COPY - Paper 1 (re-test of published LUAD lncRNA signatures)
##  Pipeline step 10A of 14  |  execute via:  Rscript release/run_all.R
##  CANONICAL SOURCE: lncRNA/10A_published_signatures_collect.R
##  INPUTS  : data/TCGA_LUAD_STAR_TP_NT_se.rds; NCBI E-utilities (internet)
##  OUTPUTS : results/10_published_signatures/10a_curation_sheet.csv (+ long, recurrence)
##  CHANGED : this header and the PROJECT_ROOT path block only. No analysis
##            code, threshold or output filename was modified.
##  PATHS   : set PROJECT_ROOT (env var) or run from the repository root.
###############################################################################
###############################################################################
# Script 10A - Published LUAD lncRNA prognostic signatures: build the list
#
# Paper 1 asks how well published lncRNA signatures hold up. This script
# collects them automatically, so nothing is typed by hand:
#   1. PubMed search for LUAD lncRNA signature / risk-model papers (~320)
#   2. Title, journal, year, DOI, abstract (PubMed XML)
#   3. Open-access full text from PubMed Central (PMC) where available
#   4. Text-mining of every GENCODE v36 lncRNA name in the abstract, the
#      Results section, tables and figure legends. Introduction and
#      Discussion are ignored, so lncRNAs cited only as background are not
#      counted.
#   5. Flags: external GEO cohorts (GSE numbers), CPTAC/ICGC, qPCR, theme
#      (cuproptosis, ferroptosis, immune ...), old-style names not in v36
# Output (results/10_published_signatures/):
#   10a_curation_sheet.csv       one row per paper: CHECK THIS BY HAND
#   10a_paper_lncRNA_long.csv    one row per paper x lncRNA
#   10a_lncRNA_recurrence.csv    how many papers use each lncRNA
#
# Needs: Script 01 output (GENCODE lncRNA names) and an internet connection.
# Run time: ~10-20 minutes (NCBI allows 3 requests per second without a key).
# Re-runs reuse the downloaded records (cache in data/).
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
QUERY <- paste0('("lung adenocarcinoma"[tiab] OR LUAD[tiab]) AND ',
                '(lncRNA[tiab] OR lncRNAs[tiab] OR "long non-coding RNA"[tiab] OR "long noncoding RNA"[tiab] OR ',
                '"long non-coding RNAs"[tiab] OR "long noncoding RNAs"[tiab]) AND ',
                '(signature[tiab] OR "risk model"[tiab] OR "prognostic model"[tiab] OR "risk score"[tiab] OR "risk signature"[tiab])')
NCBI_API_KEY <- ""        # optional: a free NCBI API key makes this ~3x faster
REFRESH      <- FALSE     # TRUE = ignore the cache and download everything again
SHOW_LNC     <- c("MHENCR", "AC092718.4", "AC019069.1", "LINC-PINT")
# themes are matched in the title, in this order (specific before generic)
THEMES <- c("cuproptosis", "ferroptosis", "pyroptosis", "necroptosis", "disulfidptosis", "alkaliptosis", "anoikis",
            "panoptosis", "autophagy", "senescence", "lactylation", "lactate", "palmitoylation", "ubiquitin",
            "glycosylation", "m6a", "n6-methyladenosine", "m5c", "m7g", "m1a", "rna modification", "methylation",
            "hypoxia", "glycolysis", "metaboli", "mitochondri", "endoplasmic reticulum", "oxidative stress",
            "copper", "iron", "dna damage", "genomic instability", "stemness", "epithelial-mesenchymal", "emt",
            "angiogenesis", "circadian", "aging", "smoking", "exosom", "inflammat", "t cell", "nk cell",
            "macrophage", "immunogenic", "immune", "microenvironment")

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
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
cache_file <- "data/pubmed_LUAD_lncRNA_signature_records.rds"
options(stringsAsFactors = FALSE, timeout = 600)


#### STEP 1. Packages ##########################################################

for (p in c("rentrez", "xml2")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("SummarizedExperiment", update = FALSE, ask = FALSE)
}
if (nzchar(NCBI_API_KEY)) rentrez::set_entrez_key(NCBI_API_KEY)
pause <- if (nzchar(NCBI_API_KEY)) 0.15 else 0.4
xt <- function(node, xp) xml2::xml_text(xml2::xml_find_first(node, xp))   # NA when absent


#### STEP 2. GENCODE v36 lncRNA dictionary #####################################

se <- readRDS(file.path("data", se_name))
rd <- as.data.frame(SummarizedExperiment::rowData(se))
lnc_names <- unique(as.character(rd$gene_name[rd$gene_type == "lncRNA"]))
dict_up   <- toupper(lnc_names)
rm(se); invisible(gc())
cat("GENCODE v36 lncRNA names in the dictionary:", length(lnc_names), "\n")

find_lnc <- function(txt) {
  if (length(txt) == 0 || is.na(txt) || !nzchar(txt)) return(character(0))
  tok <- regmatches(txt, gregexpr("[A-Za-z0-9][A-Za-z0-9._-]*[A-Za-z0-9]", txt))[[1]]
  hit <- lnc_names[match(toupper(unique(tok)), dict_up)]
  sort(unique(hit[!is.na(hit)]))
}
count_lnc <- function(txt) {        # how often each lncRNA name is mentioned
  if (length(txt) == 0 || is.na(txt) || !nzchar(txt)) return(integer(0))
  tok <- regmatches(txt, gregexpr("[A-Za-z0-9][A-Za-z0-9._-]*[A-Za-z0-9]", txt))[[1]]
  hit <- lnc_names[match(toupper(tok), dict_up)]
  hit <- hit[!is.na(hit)]
  if (!length(hit)) integer(0) else c(table(hit))
}
MAX_SIG <- 15   # more names than this in the full text: keep only names mentioned at least twice
# lncRNA-like names that are NOT in GENCODE v36 (old RP11-/CTD- clone names, newer renamed genes)
find_unmatched <- function(txt) {
  if (length(txt) == 0 || is.na(txt) || !nzchar(txt)) return(character(0))
  pat <- "(RP[0-9]{1,2}-[0-9A-Z]+\\.[0-9]+|CT[ABCD]-[0-9A-Z]+\\.[0-9]+|A[CLP][0-9]{6}\\.[0-9]+|LINC[0-9]{5}|[A-Z][A-Z0-9]+-AS[0-9])"
  tok <- unique(regmatches(txt, gregexpr(pat, txt))[[1]])
  sort(tok[!toupper(tok) %in% dict_up])
}


#### STEP 3. PubMed search and records #########################################

cache <- if (file.exists(cache_file) && !REFRESH) readRDS(cache_file) else list(query = QUERY, papers = NULL, pmc = list())
if (!identical(cache$query, QUERY)) cache <- list(query = QUERY, papers = NULL, pmc = list())

s <- rentrez::entrez_search("pubmed", QUERY, retmax = 5000)
pmids <- s$ids
cat("PubMed hits:", length(pmids), "\n")

parse_pubmed <- function(txt) {
  doc  <- xml2::read_xml(txt)
  arts <- xml2::xml_find_all(doc, ".//PubmedArticle")
  do.call(rbind, lapply(arts, function(a) {
    yr <- xt(a, ".//JournalIssue/PubDate/Year")
    if (is.na(yr)) yr <- substr(xt(a, ".//JournalIssue/PubDate/MedlineDate"), 1, 4)
    if (is.na(yr)) yr <- xt(a, ".//ArticleDate/Year")
    doi <- xt(a, ".//PubmedData/ArticleIdList/ArticleId[@IdType='doi']")
    if (is.na(doi)) doi <- xt(a, ".//ELocationID[@EIdType='doi']")
    data.frame(pmid = xt(a, ".//MedlineCitation/PMID"), year = yr, journal = xt(a, ".//Journal/Title"),
               title = xt(a, ".//ArticleTitle"), doi = doi,
               pmcid = xt(a, ".//PubmedData/ArticleIdList/ArticleId[@IdType='pmc']"),
               abstract = paste(xml2::xml_text(xml2::xml_find_all(a, ".//Abstract/AbstractText")), collapse = " "))
  }))
}
need <- setdiff(pmids, cache$papers$pmid)
if (length(need)) {
  message("Downloading ", length(need), " PubMed records ...")
  for (b in split(need, ceiling(seq_along(need) / 150))) {
    txt <- tryCatch(rentrez::entrez_fetch("pubmed", id = b, rettype = "xml", parsed = FALSE), error = function(e) NA)
    if (!is.na(txt)) cache$papers <- rbind(cache$papers, parse_pubmed(txt))
    Sys.sleep(pause)
  }
  saveRDS(cache, cache_file)
}
papers <- cache$papers[cache$papers$pmid %in% pmids, ]
papers <- papers[!duplicated(papers$pmid), ]


#### STEP 4. Open-access full text from PMC ####################################

fetch_pmc <- function(pmcid) {
  txt <- tryCatch(rentrez::entrez_fetch("pmc", id = sub("^PMC", "", pmcid), rettype = "xml", parsed = FALSE),
                  error = function(e) NA)
  if (is.na(txt)) return(NULL)
  doc <- tryCatch(xml2::read_xml(txt), error = function(e) NULL)
  if (is.null(doc)) return(NULL)
  secs <- xml2::xml_find_all(doc, ".//body/sec")
  ttl  <- tolower(vapply(secs, function(s) xt(s, "./title"), ""))
  ttl[is.na(ttl)] <- ""
  list(has_body = length(secs) > 0,
       results  = paste(vapply(secs[grepl("result", ttl)], xml2::xml_text, ""), collapse = " "),
       tables   = paste(xml2::xml_text(xml2::xml_find_all(doc, ".//table-wrap")), collapse = " "),
       figs     = paste(xml2::xml_text(xml2::xml_find_all(doc, ".//fig/caption")), collapse = " "),
       full     = paste(xml2::xml_text(xml2::xml_find_all(doc, ".//body")), collapse = " "))
}
todo <- papers$pmcid[!is.na(papers$pmcid) & !papers$pmcid %in% names(cache$pmc)]
if (length(todo)) {
  message("Downloading ", length(todo), " PMC full texts (the slow step) ...")
  for (i in seq_along(todo)) {
    res <- fetch_pmc(todo[i])
    if (is.null(res)) res <- list(has_body = FALSE, results = "", tables = "", figs = "", full = "")
    cache$pmc[[todo[i]]] <- res
    Sys.sleep(pause)
    if (i %% 25 == 0) { message("  ", i, " / ", length(todo)); saveRDS(cache, cache_file) }
  }
  saveRDS(cache, cache_file)
}


#### STEP 5. Text-mining each paper ############################################

get_theme <- function(title) {   # a theme must start a word ("iron" must not match "environment")
  t <- tolower(title); k <- which(vapply(THEMES, function(w) grepl(paste0("\\b", w), t, perl = TRUE), logical(1)))
  if (length(k)) sub("metaboli", "metabolism", sub("mitochondri", "mitochondria", sub("exosom", "exosome",
     sub("inflammat", "inflammation", THEMES[k[1]])))) else "other"
}
rows <- list(); long <- list()
for (i in seq_len(nrow(papers))) {
  p   <- papers[i, ]
  pmc <- if (!is.na(p$pmcid)) cache$pmc[[p$pmcid]] else NULL
  has_full <- !is.null(pmc) && isTRUE(pmc$has_body)
  n_abs <- find_lnc(paste(p$title, p$abstract))
  cnt   <- if (has_full) count_lnc(paste(pmc$results, pmc$tables, pmc$figs)) else integer(0)
  n_res <- sort(names(cnt))
  many  <- length(n_res) > MAX_SIG
  if (many) n_res <- sort(names(cnt)[cnt >= 2])
  if (length(n_abs) >= 2) { sig <- n_abs; src <- "abstract"; conf <- "high"
  } else if (length(n_res) >= 2) {
    sig <- n_res; src <- "full text (results, tables, figures)"
    conf <- if (many || length(n_res) > MAX_SIG) "low: many names, check" else "medium"
  } else { sig <- character(0); src <- if (has_full) "not found in full text" else "abstract only, no names"; conf <- "none" }
  scan_txt <- paste(p$abstract, if (has_full) pmc$full else "")
  gse <- sort(unique(regmatches(scan_txt, gregexpr("GSE[0-9]{3,6}", scan_txt))[[1]]))
  rows[[i]] <- data.frame(
    pmid = p$pmid, year = p$year, journal = p$journal, title = p$title, doi = p$doi, pmcid = p$pmcid,
    full_text_in_PMC = has_full, theme = get_theme(p$title),
    n_signature_lncRNAs = length(sig), signature_lncRNAs = paste(sig, collapse = "; "), signature_source = src,
    confidence = conf,
    other_lncRNAs_in_results = paste(setdiff(n_res, sig), collapse = "; "),
    GEO_cohorts = paste(gse, collapse = "; "),
    uses_external_cohort = length(gse) > 0 || grepl("CPTAC|ICGC", scan_txt),
    qPCR = grepl("qRT-PCR|RT-qPCR|real-time PCR|quantitative PCR|real time PCR", scan_txt, ignore.case = TRUE),
    old_or_unmapped_names = paste(find_unmatched(paste(p$abstract, if (has_full) paste(pmc$results, pmc$tables) else "")), collapse = "; "),
    check_signature = "", notes = "")
  if (length(sig)) long[[i]] <- data.frame(pmid = p$pmid, year = p$year, theme = rows[[i]]$theme,
                                           lncRNA = sig, source = src)
}
cur <- do.call(rbind, rows)
cur <- cur[order(-as.numeric(cur$year), cur$pmid), ]
lg  <- do.call(rbind, long)
if (is.null(lg)) stop("No signature lncRNA names were found; check the internet connection and re-run")
rec <- aggregate(pmid ~ lncRNA, data = lg, FUN = function(x) length(unique(x)))
names(rec)[2] <- "n_papers"
rec$themes   <- vapply(rec$lncRNA, function(l) paste(sort(unique(lg$theme[lg$lncRNA == l])), collapse = "; "), "")
rec$pmids    <- vapply(rec$lncRNA, function(l) paste(head(unique(lg$pmid[lg$lncRNA == l]), 10), collapse = "; "), "")
rec <- rec[order(-rec$n_papers, rec$lncRNA), ]

write.csv(cur, file.path(out_dir, "10a_curation_sheet.csv"), row.names = FALSE)
write.csv(lg,  file.path(out_dir, "10a_paper_lncRNA_long.csv"), row.names = FALSE)
write.csv(rec, file.path(out_dir, "10a_lncRNA_recurrence.csv"), row.names = FALSE)


#### STEP 6. Key results #######################################################

cat("\n================ KEY RESULTS (Script 10A) ================\n")
cat("Papers found:", nrow(cur), "| full text in PMC:", sum(cur$full_text_in_PMC),
    "| signature names found:", sum(cur$n_signature_lncRNAs >= 2),
    "(from abstract:", sum(cur$signature_source == "abstract"), "; from full text:",
    sum(cur$signature_source == "full text (results, tables, figures)"), ")\n")
cat("Papers needing manual lookup (no names found):", sum(cur$n_signature_lncRNAs < 2), "\n")
cat("Confidence of the extracted signature:\n"); print(table(cur$confidence))
ok <- cur$n_signature_lncRNAs >= 2
cat("Signature size, median (IQR):", median(cur$n_signature_lncRNAs[ok]), "(",
    paste(quantile(cur$n_signature_lncRNAs[ok], c(0.25, 0.75)), collapse = "-"), ")\n")
cat("Papers using any external cohort (GEO/CPTAC/ICGC):", sum(cur$uses_external_cohort),
    sprintf("(%.0f%%)", 100 * mean(cur$uses_external_cohort)), "| reporting qPCR:", sum(cur$qPCR), "\n")
cat("Distinct lncRNAs used across all signatures:", nrow(rec), "\n")
cat("\n-- Papers per year --\n"); print(table(cur$year))
cat("\n-- Themes (from titles) --\n"); print(sort(table(cur$theme), decreasing = TRUE))
cat("\n-- The 25 most reused lncRNAs across published LUAD signatures --\n")
print(head(rec[, c("lncRNA", "n_papers", "themes")], 25), row.names = FALSE, right = FALSE)
cat("\n-- Papers that include our candidates --\n")
for (l in SHOW_LNC) {
  hit <- lg$pmid[lg$lncRNA == l]
  cat(sprintf("  %-11s %d paper(s)%s\n", l, length(unique(hit)),
              if (length(hit)) paste0(": PMID ", paste(unique(hit), collapse = ", ")) else ""))
}
un <- unlist(strsplit(cur$old_or_unmapped_names[nzchar(cur$old_or_unmapped_names)], "; "))
cat("\nOld-style or unmapped lncRNA names seen (need manual mapping):", length(unique(un)), "\n")
cat("\nNext: open 10a_curation_sheet.csv in Excel and check the signature column (see the reply).\n")
cat("Files are in:", file.path(getwd(), out_dir), "\n")
