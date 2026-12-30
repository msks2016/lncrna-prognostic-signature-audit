###############################################################################
##  CODE RELEASE COPY - Paper 1 (re-test of published LUAD lncRNA signatures)
##  Pipeline step 05 of 14  |  execute via:  Rscript release/run_all.R
##  CANONICAL SOURCE: lncRNA/05_lncRNA_validation_and_choice(1).R
##  INPUTS  : se.rds; tumor table; results/04_lncRNA_rescreen/lncRNA_rescreen_shortlist.csv; CPTAC/GEO/CCLE (download)
##  OUTPUTS : results/05_validation/
##  CHANGED : this header and the PROJECT_ROOT path block only. No analysis
##            code, threshold or output filename was modified.
##  PATHS   : set PROJECT_ROOT (env var) or run from the repository root.
###############################################################################
###############################################################################
# Script 05 - Validate the shortlisted lncRNAs and choose the lead candidate
#
# Needs: Scripts 01, 02 and 04 (dataset, tumor table, shortlist).
# Works on ALL shortlisted lncRNAs (Tier 1 + Tier 2 from Script 04).
#
# Parts (each optional part is protected: if it fails, the script continues)
#   A. CPTAC-LUAD (independent cohort, same GDC/GENCODE v36 pipeline)
#        tumor vs adjacent normal, paired  + overall survival if enough events
#   B. GEO RNA-seq cohort (default GSE81089, NSCLC)  - best effort
#        survival (and tumor vs normal if normals are present)
#   C. Lung cancer cell lines (CCLE RNA-seq) - which lines express each lncRNA
#   D. Annotation: location, length, neighbouring protein-coding genes and
#        their correlation with the lncRNA (hint for a cis mechanism)
#   E. Composite score: TCGA strength + external replication + novelty +
#        wet-lab feasibility  ->  ranked table
#   F. Co-expression GSEA (GO Biological Process) for the top candidates
#        -> what biology each lncRNA is linked to
#
# Downloads: CPTAC ~1 GB, GEO ~100-300 MB, CCLE ~150 MB (first run only).
# Run time: 1-2 hours the first time, ~15 min afterwards.
# HOW TO RUN: press Cmd+Shift+Enter. Leave it running.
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

RUN_CPTAC <- TRUE
RUN_GEO   <- TRUE
RUN_CCLE  <- TRUE
RUN_GSEA  <- TRUE
N_GSEA    <- 6          # GSEA for the top N candidates by composite score

GEO_ID        <- "GSE81089"
GEO_EVENT_COL <- NA     # leave NA for auto-detection; Claude will tell you
GEO_TIME_COL  <- NA     # what to put here if auto-detection is wrong
GEO_HIST_COL  <- NA
GEO_ADENO_CODE <- NA    # histology code for adenocarcinoma, once confirmed (e.g. "2")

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
sl_file <- "results/04_lncRNA_rescreen/lncRNA_rescreen_shortlist.csv"
if (!file.exists(sl_file)) sl_file <- locate("lncRNA_rescreen_shortlist.csv")
out_dir <- "results/05_validation"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create("data/GEO", showWarnings = FALSE, recursive = TRUE)
options(timeout = 3600, stringsAsFactors = FALSE)


#### STEP 1. Packages ##########################################################

needed <- c("SummarizedExperiment", "GenomicRanges", "TCGAbiolinks", "survival", "ggplot2",
            "httr", "jsonlite", "data.table",
            if (RUN_GEO) c("GEOquery", "Biobase"),
            if (RUN_GSEA) c("clusterProfiler", "org.Hs.eg.db"))
missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing_pkgs, update = FALSE, ask = FALSE)
}
suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(GenomicRanges)
  library(survival)
  library(ggplot2)
})


#### STEP 2. Load TCGA data and the shortlist ##################################

se  <- readRDS(file.path("data", se_name))
rd  <- as.data.frame(rowData(se))
tum <- read.csv("data/TCGA_LUAD_tumor_clinical_expression.csv")
sl  <- read.csv(sl_file)
tpm_t <- assay(se, "tpm_unstrand")[, tum$col_index]
strip <- function(x) sub("\\..*$", "", x)
nz    <- function(x) if (is.null(x)) NA_character_ else as.character(x)

res <- sl[, intersect(c("gene_id", "gene_name", "tier", "median_TPM_tumor", "paired_log2FC",
                        "OS_multi_HR", "OS_multi_p", "PFI_multi_HR", "PFI_multi_p",
                        "pass_OS", "pass_PFI", "pubmed_any", "pubmed_lung"), colnames(sl))]
res$expected_HR_dir <- ifelse(res$paired_log2FC < 0, "HR<1", "HR>1")
cat("\nShortlisted lncRNAs to validate:", nrow(res), "\n")

# helper: is an external HR concordant with TCGA?
concordant_hr <- function(hr, lfc) ifelse(is.na(hr), NA, (lfc < 0 & hr < 1) | (lfc > 0 & hr > 1))
cox_z <- function(x, time, event) {
  ok <- !is.na(x) & !is.na(time) & !is.na(event) & time > 0
  if (sum(ok) < 30 || sum(event[ok]) < 10 || sd(x[ok]) == 0) return(c(HR = NA, p = NA, km_p = NA))
  z  <- as.numeric(scale(x[ok])); t <- time[ok]; e <- event[ok]
  s  <- summary(coxph(Surv(t, e) ~ z))
  hi <- as.numeric(x[ok] > median(x[ok]))
  km <- if (length(unique(hi)) == 2) 1 - pchisq(survdiff(Surv(t, e) ~ hi)$chisq, 1) else NA
  c(HR = s$conf.int[1, 1], p = s$coefficients[1, 5], km_p = km)
}


#### STEP 3 (Part A). CPTAC-LUAD validation ####################################

if (RUN_CPTAC) tryCatch({
  cptac_rds <- "data/CPTAC_LUAD_STAR_tpm.rds"
  if (file.exists(cptac_rds)) {
    cptac <- readRDS(cptac_rds)
  } else {
    message("Querying GDC for CPTAC-3 lung adenocarcinoma RNA-seq ...")
    filt <- list(op = "and", content = list(
      list(op = "in", content = list(field = "cases.project.project_id", value = list("CPTAC-3"))),
      list(op = "in", content = list(field = "data_type", value = list("Gene Expression Quantification"))),
      list(op = "in", content = list(field = "analysis.workflow_type", value = list("STAR - Counts")))))
    body <- list(filters = filt, format = "JSON", size = "10000",
                 fields = paste("file_id,file_name,cases.submitter_id,cases.disease_type,",
                                "cases.primary_site,cases.samples.sample_type", sep = ""))
    r <- httr::POST("https://api.gdc.cancer.gov/files", body = body, encode = "json", httr::timeout(600))
    httr::stop_for_status(r)
    hits <- jsonlite::fromJSON(httr::content(r, as = "text", encoding = "UTF-8"),
                               simplifyVector = FALSE)$data$hits
    meta <- do.call(rbind, lapply(hits, function(h) {
      cs <- h$cases
      data.frame(file_id   = if (!is.null(h$file_id)) h$file_id else h$id,
                 file_name = h$file_name, n_cases = length(cs),
                 case         = paste(unique(vapply(cs, function(c) nz(c$submitter_id), "")), collapse = ";"),
                 disease_type = paste(unique(vapply(cs, function(c) nz(c$disease_type), "")), collapse = ";"),
                 primary_site = paste(unique(vapply(cs, function(c) nz(c$primary_site), "")), collapse = ";"),
                 sample_type  = paste(unique(unlist(lapply(cs, function(c)
                                  lapply(c$samples, function(s) nz(s$sample_type))))), collapse = ";"))
    }))
    luad <- meta[meta$n_cases == 1 & grepl("lung", meta$primary_site, ignore.case = TRUE) &
                 grepl("adeno", meta$disease_type, ignore.case = TRUE) &
                 meta$sample_type %in% c("Primary Tumor", "Solid Tissue Normal"), ]
    message("CPTAC LUAD files: ", nrow(luad), " (tumor ", sum(luad$sample_type == "Primary Tumor"),
            ", normal ", sum(luad$sample_type == "Solid Tissue Normal"), ")")
    if (nrow(luad) == 0) stop("No CPTAC LUAD RNA-seq files found.")

    dl_dir <- "data/CPTAC_LUAD_STAR"; dir.create(dl_dir, showWarnings = FALSE)
    for (i in seq_len(nrow(luad))) {   # re-run the script to resume if interrupted
      dest <- file.path(dl_dir, luad$file_name[i])
      if (file.exists(dest) && file.size(dest) > 1e6) next
      try(download.file(paste0("https://api.gdc.cancer.gov/data/", luad$file_id[i]),
                        dest, mode = "wb", quiet = TRUE), silent = TRUE)
      if (i %% 25 == 0) message("  downloaded ", i, " / ", nrow(luad))
    }
    paths <- file.path(dl_dir, luad$file_name)
    have  <- file.exists(paths) & file.size(paths) > 1e6
    luad  <- luad[have, ]; paths <- paths[have]
    first <- data.table::fread(paths[1], skip = "gene_id", select = c("gene_id", "tpm_unstranded"))
    genes <- first$gene_id[grepl("^ENSG", first$gene_id)]
    tpm_c <- vapply(paths, function(f) {
      x <- data.table::fread(f, skip = "gene_id", select = c("gene_id", "tpm_unstranded"))
      x$tpm_unstranded[match(genes, x$gene_id)]
    }, numeric(length(genes)))
    rownames(tpm_c) <- genes; colnames(tpm_c) <- luad$file_id
    cptac <- list(meta = luad, tpm = tpm_c)
    saveRDS(cptac, cptac_rds)
  }

  cm  <- cptac$meta
  cm$group <- ifelse(cm$sample_type == "Primary Tumor", "Tumor", "Normal")
  cm$key   <- paste(cm$case, cm$group, sep = "|")
  rows  <- match(res$gene_id, rownames(cptac$tpm))
  miss  <- is.na(rows)
  rows[miss] <- match(strip(res$gene_id[miss]), strip(rownames(cptac$tpm)))
  lg    <- log2(cptac$tpm + 1)
  ukeys <- unique(cm$key)
  case_mat <- vapply(ukeys, function(k) {
    v <- rep(NA_real_, length(rows)); ok <- !is.na(rows)
    v[ok] <- rowMeans(lg[rows[ok], cm$key == k, drop = FALSE]); v
  }, numeric(length(rows)))
  case_mat <- matrix(case_mat, nrow = length(rows), dimnames = list(res$gene_id, ukeys))
  k_case <- sub("\\|.*$", "", ukeys); k_grp <- sub("^.*\\|", "", ukeys)
  pairs  <- intersect(k_case[k_grp == "Tumor"], k_case[k_grp == "Normal"])
  tcols  <- paste(pairs, "Tumor", sep = "|"); ncols <- paste(pairs, "Normal", sep = "|")

  res$cptac_n_pairs <- length(pairs)
  res$cptac_paired_log2diff <- NA; res$cptac_paired_p <- NA
  for (i in seq_len(nrow(res))) {
    if (is.na(rows[i]) || length(pairs) < 10) next
    d <- case_mat[i, tcols] - case_mat[i, ncols]
    res$cptac_paired_log2diff[i] <- median(d, na.rm = TRUE)   # some CPTAC files lack a few genes
    res$cptac_paired_p[i] <- wilcox.test(case_mat[i, tcols], case_mat[i, ncols],
                                         paired = TRUE, exact = FALSE)$p.value
  }
  res$cptac_concordant <- ifelse(is.na(res$cptac_paired_log2diff), NA,
                                 sign(res$cptac_paired_log2diff) == sign(res$paired_log2FC))
  message("CPTAC: ", length(pairs), " tumor-normal pairs analysed.")

  # survival (CPTAC follow-up is short; used only if >= 15 deaths)
  clin <- tryCatch(TCGAbiolinks::GDCquery_clinic("CPTAC-3", "clinical"), error = function(e) NULL)
  res$cptac_OS_HR <- NA; res$cptac_OS_p <- NA; res$cptac_OS_events <- NA
  if (!is.null(clin) && all(c("submitter_id", "vital_status") %in% colnames(clin))) {
    tcases <- k_case[k_grp == "Tumor"]
    m  <- match(tcases, clin$submitter_id)
    dd <- suppressWarnings(as.numeric(clin$days_to_death[m]))
    fu <- suppressWarnings(as.numeric(clin$days_to_last_follow_up[m]))
    ev <- ifelse(tolower(clin$vital_status[m]) == "dead", 1,
                 ifelse(tolower(clin$vital_status[m]) == "alive", 0, NA))
    tt <- ifelse(ev == 1, dd, fu) / 30.44
    res$cptac_OS_events <- sum(ev == 1 & tt > 0, na.rm = TRUE)
    if (res$cptac_OS_events[1] >= 15) {
      for (i in seq_len(nrow(res))) {
        if (is.na(rows[i])) next
        cz <- cox_z(case_mat[i, paste(tcases, "Tumor", sep = "|")], tt, ev)
        res$cptac_OS_HR[i] <- cz["HR"]; res$cptac_OS_p[i] <- cz["p"]
      }
    } else message("CPTAC survival skipped: only ", res$cptac_OS_events[1], " deaths.")
  }
}, error = function(e) message("Part A (CPTAC) failed: ", conditionMessage(e)))


#### STEP 4 (Part B). GEO validation (best effort) #############################

if (RUN_GEO) tryCatch({
  message("Part B: GEO ", GEO_ID, " ...")
  gse <- GEOquery::getGEO(GEO_ID, GSEMatrix = TRUE, destdir = "data/GEO")[[1]]
  pd  <- Biobase::pData(gse)
  write.csv(pd, file.path(out_dir, paste0(GEO_ID, "_phenotype.csv")))
  gdir <- file.path("data/GEO", GEO_ID)
  if (!dir.exists(gdir) || length(list.files(gdir)) == 0) {
    GEOquery::getGEOSuppFiles(GEO_ID, baseDir = "data/GEO")
  }
  sfiles <- list.files(gdir, full.names = TRUE)
  sfiles <- sfiles[file.size(sfiles) > 1e6 & !grepl("RAW\\.tar$", sfiles)]
  pick <- c(grep("tpm|fpkm", sfiles, ignore.case = TRUE, value = TRUE),
            grep("count", sfiles, ignore.case = TRUE, value = TRUE))
  if (length(pick) == 0) stop("no expression table among: ", paste(basename(sfiles), collapse = ", "))
  ef <- pick[1]
  message("  expression file: ", basename(ef))
  ex <- data.table::fread(ef, data.table = FALSE)
  ids <- strip(as.character(ex[[1]]))
  if (mean(grepl("^ENSG", ids)) < 0.5) stop("expression file is not indexed by Ensembl IDs")
  mat <- as.matrix(ex[, vapply(ex, is.numeric, logical(1)), drop = FALSE]); rownames(mat) <- ids
  mat <- if (grepl("count", basename(ef), ignore.case = TRUE)) log2(t(t(mat) / colSums(mat)) * 1e6 + 1) else log2(mat + 1)

  best <- NA; best_n <- 0
  for (col in colnames(pd)) {
    n <- sum(colnames(mat) %in% as.character(pd[[col]]))
    if (n > best_n) { best_n <- n; best <- col }
  }
  if (best_n < 0.5 * ncol(mat)) stop("could not match expression columns to GEO samples")
  pd2 <- pd[match(colnames(mat), as.character(pd[[best]])), ]

  ch <- grep(":ch1$", colnames(pd2), value = TRUE)
  cat("\n  GEO sample characteristics (send these lines to Claude if survival is skipped):\n")
  print(data.frame(column = ch, examples = vapply(ch, function(c)
    paste(head(unique(as.character(pd2[[c]])), 5), collapse = " / "), "")), row.names = FALSE)
  auto <- function(pattern) { h <- grep(pattern, ch, ignore.case = TRUE, value = TRUE); if (length(h)) h[1] else NA }
  ev_col <- if (!is.na(GEO_EVENT_COL)) GEO_EVENT_COL else auto("dead|vital|death")
  tm_col <- if (!is.na(GEO_TIME_COL))  GEO_TIME_COL  else auto("surviv.*(time|day|month)|os.*(time|day|month)|follow")
  hi_col <- if (!is.na(GEO_HIST_COL))  GEO_HIST_COL  else auto("histolog")
  message("  columns used -> event: ", ev_col, " | time: ", tm_col, " | histology: ", hi_col)

  # --- tumour vs normal: a "tumor (T) or normal (N)" column with IDs ending in T / N ---
  tn_col <- grep("normal", ch, ignore.case = TRUE, value = TRUE)
  if (length(tn_col) > 0) {
    tn_ids  <- trimws(as.character(pd2[[tn_col[1]]]))
    is_norm <- grepl("N$", tn_ids)
    pid     <- sub("[TN]$", "", tn_ids)
  } else {
    txt <- apply(pd2[, intersect(c("title", "source_name_ch1", ch), colnames(pd2)), drop = FALSE], 1, paste, collapse = " ")
    is_norm <- grepl("normal|non-tumo|nontumo", txt, ignore.case = TRUE)
    pid     <- rep(NA, nrow(pd2))
  }

  # --- histology (codes are printed so they can be checked) ---
  hist <- if (!is.na(hi_col)) trimws(as.character(pd2[[hi_col]])) else rep(NA_character_, nrow(pd2))
  cat("\n  Histology codes among tumours (count):\n"); print(table(hist[!is_norm], useNA = "ifany"))
  tsel <- !is_norm
  if (!is.na(GEO_ADENO_CODE)) {
    tsel <- tsel & hist %in% GEO_ADENO_CODE
  } else if (any(grepl("adeno", hist, ignore.case = TRUE))) {
    tsel <- tsel & grepl("adeno", hist, ignore.case = TRUE)
  } else message("  main GEO analysis uses all NSCLC tumours (set GEO_ADENO_CODE to restrict)")
  message("  tumours used: ", sum(tsel), " | normals: ", sum(is_norm))

  res$geo_n_tumors <- sum(tsel)
  res$geo_tumor_vs_normal_log2diff <- NA; res$geo_tumor_vs_normal_p <- NA
  res$geo_HR <- NA; res$geo_p <- NA; res$geo_km_p <- NA
  grow <- match(strip(res$gene_id), rownames(mat))

  # paired tumour vs normal (same patient) when IDs allow it, else unpaired
  pp <- intersect(pid[!is_norm], pid[is_norm]); pp <- pp[!is.na(pp)]
  if (sum(is_norm) >= 5) for (i in which(!is.na(grow))) {
    if (length(pp) >= 5) {
      tv <- mat[grow[i], !is_norm][match(pp, pid[!is_norm])]
      nv <- mat[grow[i],  is_norm][match(pp, pid[is_norm])]
      res$geo_tumor_vs_normal_log2diff[i] <- median(tv - nv, na.rm = TRUE)
      res$geo_tumor_vs_normal_p[i] <- wilcox.test(tv, nv, paired = TRUE, exact = FALSE)$p.value
    } else {
      res$geo_tumor_vs_normal_log2diff[i] <- median(mat[grow[i], !is_norm]) - median(mat[grow[i], is_norm])
      res$geo_tumor_vs_normal_p[i] <- wilcox.test(mat[grow[i], !is_norm], mat[grow[i], is_norm], exact = FALSE)$p.value
    }
  }
  res$geo_n_pairs <- length(pp)

  # --- survival: event column + time (direct, or computed from two date columns) ---
  tt <- NULL
  is_date <- function(v) mean(grepl("^\\d{4}-\\d{2}-\\d{2}$", trimws(as.character(v)))) > 0.5
  date_cols <- ch[vapply(ch, function(c) is_date(pd2[[c]]), logical(1))]
  if (!is.na(tm_col) && !is_date(pd2[[tm_col]])) {
    tt <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", as.character(pd2[[tm_col]]))))
  } else if (length(date_cols) >= 2) {
    start_col <- grep("surg|diagn|operat|resect", date_cols, ignore.case = TRUE, value = TRUE)[1]
    end_col   <- grep("vital|last|follow|death|status|contact", date_cols, ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(start_col) && !is.na(end_col)) {
      tt <- as.numeric(as.Date(trimws(pd2[[end_col]]), format = "%Y-%m-%d") -
                       as.Date(trimws(pd2[[start_col]]), format = "%Y-%m-%d")) / 30.44
      message("  survival time = ", end_col, " minus ", start_col, " (months)")
    }
  }
  if (!is.na(ev_col) && !is.null(tt)) {
    evr <- tolower(trimws(as.character(pd2[[ev_col]])))
    ev  <- ifelse(evr %in% c("1", "dead", "deceased", "yes", "true"), 1,
           ifelse(evr %in% c("0", "alive", "living", "no", "false"), 0, NA))
    message("  survival: ", sum(tsel & !is.na(ev) & !is.na(tt) & tt > 0), " tumours, ",
            sum(ev[tsel] == 1 & tt[tsel] > 0, na.rm = TRUE), " events")
    for (i in which(!is.na(grow))) {
      cz <- cox_z(mat[grow[i], tsel], tt[tsel], ev[tsel])
      res$geo_HR[i] <- cz["HR"]; res$geo_p[i] <- cz["p"]; res$geo_km_p[i] <- cz["km_p"]
    }
    # the same per histology code (codes with >= 40 tumours), for checking
    for (cd in names(which(table(hist[!is_norm]) >= 40))) {
      sub <- !is_norm & hist %in% cd
      hr  <- rep(NA_real_, nrow(res)); pv <- rep(NA_real_, nrow(res))
      for (i in which(!is.na(grow))) {
        cz <- cox_z(mat[grow[i], sub], tt[sub], ev[sub]); hr[i] <- cz["HR"]; pv[i] <- cz["p"]
      }
      res[[paste0("geo_HR_hist", cd)]] <- hr; res[[paste0("geo_p_hist", cd)]] <- pv
    }
  } else message("  survival columns not found: send the characteristics list to Claude.")
}, error = function(e) message("Part B (GEO) skipped: ", conditionMessage(e)))


#### STEP 5 (Part C). Expression in lung cancer cell lines (CCLE) ##############

if (RUN_CCLE) tryCatch({
  ccle_file <- "data/CCLE_RNAseq_rsem_genes_tpm_20180929.txt.gz"
  if (!file.exists(ccle_file) || file.size(ccle_file) < 5e7) {
    message("Part C: downloading CCLE RNA-seq (~150 MB) ...")
    download.file("https://data.broadinstitute.org/ccle/CCLE_RNAseq_rsem_genes_tpm_20180929.txt.gz",
                  ccle_file, mode = "wb", quiet = TRUE)
  }
  hdr  <- names(data.table::fread(ccle_file, nrows = 0))
  lung <- grep("_LUNG$", hdr, value = TRUE)
  cc   <- data.table::fread(ccle_file, select = c(hdr[1], lung), data.table = FALSE)
  crow  <- match(strip(res$gene_id), strip(cc[[1]]))
  crow1 <- ifelse(is.na(crow), 1L, crow)          # placeholder row; masked to NA below
  cm2   <- as.matrix(cc[, lung])
  res$ccle_lung_lines <- length(lung)
  res$ccle_median_TPM <- ifelse(is.na(crow), NA, apply(cm2[crow1, , drop = FALSE], 1, median))
  res$ccle_lines_TPM_ge1 <- ifelse(is.na(crow), NA, rowSums(cm2[crow1, , drop = FALSE] >= 1))
  lab_lines <- intersect(c("A549_LUNG", "NCIH1299_LUNG", "NCIH1975_LUNG", "NCIH460_LUNG", "HCC827_LUNG",
                           "CALU3_LUNG", "NCIH358_LUNG", "NCIH23_LUNG", "NCIH1650_LUNG", "NCIH441_LUNG"), lung)
  lab_tab <- data.frame(gene_name = res$gene_name, round(cm2[crow1, lab_lines, drop = FALSE], 2))
  lab_tab[is.na(crow), -1] <- NA
  write.csv(lab_tab, file.path(out_dir, "CCLE_TPM_common_lung_lines.csv"), row.names = FALSE)
}, error = function(e) message("Part C (CCLE) skipped: ", conditionMessage(e)))


#### STEP 6 (Part D). Annotation and neighbouring genes ########################

rr      <- rowRanges(se)
cidx    <- match(res$gene_id, rownames(se))
pc_idx  <- which(rd$gene_type == "protein_coding")
res$chr <- as.character(seqnames(rr[cidx]))
res$start <- start(rr[cidx]); res$end <- end(rr[cidx])
res$strand <- as.character(strand(rr[cidx]))
res$gene_span_kb <- round(width(rr[cidx]) / 1000, 1)
ov <- findOverlaps(rr[cidx], rr[pc_idx], maxgap = 100000L, ignore.strand = TRUE)
res$neighbours_100kb <- ""; res$top_neighbour <- NA; res$top_neighbour_rho <- NA
for (i in seq_along(cidx)) {
  js <- pc_idx[subjectHits(ov)[queryHits(ov) == i]]
  if (length(js) == 0) next
  x  <- log2(tpm_t[cidx[i], ] + 1)
  rh <- vapply(js, function(j) suppressWarnings(cor(x, log2(tpm_t[j, ] + 1), method = "spearman")), numeric(1))
  res$neighbours_100kb[i] <- paste(rd$gene_name[js], collapse = ", ")
  if (any(!is.na(rh))) {
    k <- which.max(abs(rh))
    res$top_neighbour[i] <- rd$gene_name[js[k]]; res$top_neighbour_rho[i] <- round(rh[k], 3)
  }
}


#### STEP 7 (Part E). Composite score ##########################################

g <- function(col) if (col %in% colnames(res)) res[[col]] else rep(NA, nrow(res))
pts_surv <- function(hr, p) {
  cc <- concordant_hr(hr, res$paired_log2FC)
  ifelse(is.na(cc), 0, ifelse(cc & !is.na(p) & p < 0.05, 2, ifelse(cc, 0.5, -1)))
}
res$score_TCGA  <- as.numeric(g("pass_OS") %in% TRUE) + as.numeric(g("pass_PFI") %in% TRUE) +
                   as.numeric(g("tier") == "Tier 1")
res$score_CPTAC_DE <- ifelse(is.na(g("cptac_concordant")), 0,
                      ifelse(g("cptac_concordant") & g("cptac_paired_p") < 0.05, 2,
                      ifelse(g("cptac_concordant"), 0.5, -1)))
res$score_ext_surv <- pts_surv(g("geo_HR"), g("geo_p")) + pts_surv(g("cptac_OS_HR"), g("cptac_OS_p"))
res$score_novelty  <- ifelse(is.na(g("pubmed_lung")), 0,
                      ifelse(g("pubmed_lung") == 0, 2, ifelse(g("pubmed_lung") <= 5, 1, 0)))
res$score_feasibility <- as.numeric(res$median_TPM_tumor >= 3) +       # easy to detect
                         as.numeric(res$paired_log2FC > 0) +           # knockdown (easier than overexpression)
                         as.numeric(g("ccle_lines_TPM_ge1") %in% (5:1000))  # expressed in lung lines
res$score_total <- res$score_TCGA + res$score_CPTAC_DE + res$score_ext_surv +
                   res$score_novelty + res$score_feasibility
res <- res[order(-res$score_total, pmin(res$OS_multi_p, res$PFI_multi_p, na.rm = TRUE)), ]


#### STEP 7b. Is each top lncRNA prognostic independently of its neighbour? ####
# A lncRNA strongly co-expressed with a neighbouring gene may only mirror that
# gene. Cox models with both (plus the usual covariates) test this in TCGA.

nb_tab <- data.frame()
tryCatch({
  tum$sex     <- factor(tum$sex, levels = c("female", "male"))
  tum$stage2  <- factor(tum$stage2, levels = c("I-II", "III-IV"))
  tum$smoking <- factor(tum$smoking, levels = c("never", "ever"))
  tum$age_per_10y <- tum$age / 10; tum$purity_per_0.1 <- tum$purity * 10
  adj <- c("age_per_10y", "sex", "stage2",
           if (mean(!is.na(tum$smoking)) >= 0.7) "smoking", "purity_per_0.1")
  for (i in head(seq_len(nrow(res)), 8)) {
    nb <- res$top_neighbour[i]
    if (is.na(nb)) next
    nb_id <- rownames(se)[match(nb, rd$gene_name)]
    for (e in c("OS", "PFI")) {
      d <- tum; d$time <- d[[paste0(e, "_months")]]; d$event <- d[[e]]
      d$lnc <- as.numeric(scale(log2(tpm_t[res$gene_id[i], ] + 1)))
      d$nbr <- as.numeric(scale(log2(tpm_t[nb_id, ] + 1)))
      d <- d[!is.na(d$time) & !is.na(d$event) & d$time > 0, ]
      f1 <- summary(coxph(as.formula(paste("Surv(time, event) ~ nbr +", paste(adj, collapse = " + "))), data = d))
      f2 <- summary(coxph(as.formula(paste("Surv(time, event) ~ lnc + nbr +", paste(adj, collapse = " + "))), data = d))
      nb_tab <- rbind(nb_tab, data.frame(
        lncRNA = res$gene_name[i], neighbour = nb, endpoint = e,
        neighbour_alone_HR = f1$conf.int["nbr", 1], neighbour_alone_p = f1$coefficients["nbr", 5],
        lncRNA_adj_for_neighbour_HR = f2$conf.int["lnc", 1], lncRNA_adj_for_neighbour_p = f2$coefficients["lnc", 5],
        neighbour_adj_for_lncRNA_p = f2$coefficients["nbr", 5]))
    }
  }
  write.csv(nb_tab, file.path(out_dir, "lncRNA_vs_neighbour_independence_Cox.csv"), row.names = FALSE)
}, error = function(e) message("Step 7b failed: ", conditionMessage(e)))


#### STEP 8 (Part F). Co-expression GSEA for the top candidates ################

gsea_summary <- data.frame()
if (RUN_GSEA) tryCatch({
  keep <- apply(tpm_t, 1, median) >= 1
  expr <- log2(tpm_t[keep, ] + 1)
  sym  <- rd$gene_name[match(rownames(expr), rownames(se))]
  for (gid in head(res$gene_id, N_GSEA)) {
    gname <- res$gene_name[res$gene_id == gid]
    message("Part F: GSEA for ", gname, " ...")
    x   <- log2(tpm_t[gid, ] + 1)
    rho <- as.numeric(cor(t(expr), x, method = "spearman"))
    gl  <- data.frame(sym = sym, rho = rho)
    gl  <- gl[!is.na(gl$rho) & !is.na(gl$sym) & rownames(expr) != gid, ]
    gl  <- gl[order(-abs(gl$rho)), ]; gl <- gl[!duplicated(gl$sym), ]
    gl  <- sort(setNames(gl$rho, gl$sym), decreasing = TRUE)
    gs  <- clusterProfiler::gseGO(geneList = gl, OrgDb = "org.Hs.eg.db", keyType = "SYMBOL", ont = "BP",
                                  minGSSize = 15, maxGSSize = 500, pvalueCutoff = 0.05, eps = 0,
                                  seed = TRUE, verbose = FALSE)
    gd  <- as.data.frame(gs)
    write.csv(gd, file.path(out_dir, paste0("GSEA_GO_BP_", gname, ".csv")), row.names = FALSE)
    up  <- head(gd$Description[gd$NES > 0][order(gd$p.adjust[gd$NES > 0])], 3)
    dn  <- head(gd$Description[gd$NES < 0][order(gd$p.adjust[gd$NES < 0])], 3)
    gsea_summary <- rbind(gsea_summary, data.frame(
      gene_name = gname,
      positively_co_expressed = paste(up, collapse = "; "),
      negatively_co_expressed = paste(dn, collapse = "; ")))
  }
  write.csv(gsea_summary, file.path(out_dir, "GSEA_summary_top_candidates.csv"), row.names = FALSE)
}, error = function(e) message("Part F (GSEA) failed: ", conditionMessage(e)))


#### STEP 9. Save and print ####################################################

write.csv(res, file.path(out_dir, "lncRNA_validation_ranked.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

cat("\n================ KEY RESULTS (Script 05) ================\n")
show1 <- intersect(c("gene_name", "tier", "median_TPM_tumor", "paired_log2FC", "OS_multi_p", "PFI_multi_p",
                     "cptac_n_pairs", "cptac_paired_log2diff", "cptac_paired_p",
                     "geo_n_tumors", "geo_HR", "geo_p", "geo_km_p", "cptac_OS_HR", "cptac_OS_p"), colnames(res))
show2 <- intersect(c("gene_name", "pubmed_lung", "ccle_median_TPM", "ccle_lines_TPM_ge1", "chr",
                     "gene_span_kb", "top_neighbour", "top_neighbour_rho",
                     "score_TCGA", "score_CPTAC_DE", "score_ext_surv", "score_novelty",
                     "score_feasibility", "score_total"), colnames(res))
cat("\n-- Validation (all candidates, ranked by composite score) --\n"); print(res[, show1], digits = 3, row.names = FALSE)
cat("\n-- Novelty, feasibility, annotation, scores (all candidates) --\n"); print(res[, show2], digits = 3, row.names = FALSE)
geo_hist_cols <- grep("^geo_(HR|p)_hist", colnames(res), value = TRUE)
if (length(geo_hist_cols) > 0) {
  cat("\n-- GEO tumour vs normal and survival by histology code (all candidates) --\n")
  print(head(res[, c("gene_name", "geo_n_pairs", "geo_tumor_vs_normal_log2diff", "geo_tumor_vs_normal_p",
                     geo_hist_cols)], 32), digits = 3, row.names = FALSE)
}
if (nrow(nb_tab) > 0) {
  cat("\n-- Independence from the neighbouring gene (TCGA, multivariable Cox) --\n")
  print(nb_tab, digits = 3, row.names = FALSE)
}
if (nrow(gsea_summary) > 0) {
  cat("\n-- Co-expression GSEA (top GO terms) --\n")
  for (i in seq_len(nrow(gsea_summary))) {
    cat("\n", gsea_summary$gene_name[i], "\n   + with:", gsea_summary$positively_co_expressed[i],
        "\n   - with:", gsea_summary$negatively_co_expressed[i], "\n")
  }
}
cat("\nAll outputs are in:", file.path(getwd(), out_dir), "\n")
