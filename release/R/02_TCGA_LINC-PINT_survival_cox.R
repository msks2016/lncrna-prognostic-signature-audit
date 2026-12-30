###############################################################################
##  CODE RELEASE COPY - Paper 1 (re-test of published LUAD lncRNA signatures)
##  Pipeline step 02 of 14  |  execute via:  Rscript release/run_all.R
##  CANONICAL SOURCE: lncRNA/02_TCGA_LINC-PINT_survival_cox.R
##  INPUTS  : data/TCGA_LUAD_STAR_TP_NT_se.rds; data/LUAD_survival_TCGA-CDR.txt
##  OUTPUTS : data/TCGA_LUAD_tumor_clinical_expression.csv; results/02_survival/
##  CHANGED : this header and the PROJECT_ROOT path block only. No analysis
##            code, threshold or output filename was modified.
##  PATHS   : set PROJECT_ROOT (env var) or run from the repository root.
###############################################################################
###############################################################################
# Script 02 - Is LINC-PINT an independent prognostic marker in LUAD?
#
# Uses the dataset saved by Script 01 (no new RNA-seq download).
#
# What this script does
#   1. Builds a tumor-only table: one primary tumor per patient (~517)
#      with LINC-PINT and KLF4 expression, age, sex, stage, smoking, purity
#   2. Kaplan-Meier curves (median split) for OS and PFI
#        PFI = progression-free interval, the endpoint recommended for LUAD
#        by the TCGA Pan-Cancer Clinical Data Resource (Liu et al., Cell 2018)
#   3. Same curves in early-stage (I-II) patients only
#   4. Univariable + multivariable Cox regression
#        (LINC-PINT per 1 SD, age per 10 y, sex, stage III-IV vs I-II,
#         smoking if available, tumor purity per 0.1)
#      plus the proportional-hazards check (Schoenfeld test)
#   5. LINC-PINT vs KLF4 correlation in tumors, raw and purity-adjusted
#   6. LINC-PINT vs clinical features
#
# Run time: about 2-5 minutes.
# HOW TO RUN (code release): paths resolve from PROJECT_ROOT (see STEP 0);
# then press Cmd+Option+E (run to end), or run one whole STEP at a time.
###############################################################################


#### STEP 0. Settings ##########################################################

# The folder that CONTAINS data/TCGA_LUAD_STAR_TP_NT_se.rds (made by Script 01).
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

# search_root (defined above) is scanned recursively only when a data file is
# missing from project_dir. It is bounded to this repository on purpose.

# Administrative censoring: NA = use all follow-up (main analysis).
# Set to 5 for a 5-year sensitivity analysis, then re-run the script.
CENSOR_YEARS <- NA

se_name <- "TCGA_LUAD_STAR_TP_NT_se.rds"
if (!file.exists(file.path(project_dir, "data", se_name))) {
  hit <- list.files(search_root, pattern = "^TCGA_LUAD_STAR_TP_NT_se\\.rds$",
                    recursive = TRUE, full.names = TRUE)
  if (length(hit) == 0) {
    stop("Could not find ", se_name, " anywhere inside ", search_root,
         "\nRun Script 01 first, or set search_root to a folder that contains it.")
  }
  project_dir <- dirname(dirname(hit[1]))
  message("Using the Script 01 dataset found in: ", project_dir)
}
setwd(project_dir)
se_file <- file.path("data", se_name)
out_dir <- if (is.na(CENSOR_YEARS)) "results/02_survival" else
  paste0("results/02_survival_censored_", CENSOR_YEARS, "y")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
options(timeout = 600, stringsAsFactors = FALSE)


#### STEP 1. Packages ##########################################################

needed <- c("survival", "survminer", "ggplot2", "SummarizedExperiment", "TCGAbiolinks")
missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing_pkgs, update = FALSE, ask = FALSE)
}
suppressPackageStartupMessages({
  library(survival)
  library(survminer)
  library(ggplot2)
  library(SummarizedExperiment)
})


#### STEP 2. Tumor table: expression + clinical data ###########################

se   <- readRDS(se_file)
cdat <- colData(se)
bc   <- colnames(se)

tum <- data.frame(col_index = seq_along(bc), barcode = bc,
                  patient = substr(bc, 1, 12), code = substr(bc, 14, 15))
tum <- tum[tum$code == "01", ]                       # primary tumors only
if ("is_ffpe" %in% colnames(cdat)) {
  ff <- as.logical(cdat$is_ffpe[tum$col_index]); ff[is.na(ff)] <- FALSE
  tum <- tum[!ff, ]
}
tum <- tum[order(tum$barcode), ]
tum <- tum[!duplicated(tum$patient), ]              # one tumor per patient

# --- gene expression, log2(TPM + 1) ---
find_gene <- function(symbol, ensembl_id) {
  rd  <- rowData(se)
  hit <- integer(0)
  if ("gene_name" %in% colnames(rd)) hit <- which(as.character(rd$gene_name) == symbol)
  if (length(hit) == 0) hit <- which(sub("\\..*$", "", rownames(se)) == ensembl_id)
  if (length(hit) == 0) stop("Gene not found: ", symbol)
  hit[1]
}
tpm <- assay(se, "tpm_unstrand")
tum$LINC_PINT <- log2(as.numeric(tpm[find_gene("LINC-PINT", "ENSG00000231721"), tum$col_index]) + 1)
tum$KLF4      <- log2(as.numeric(tpm[find_gene("KLF4",      "ENSG00000136826"), tum$col_index]) + 1)

# --- clinical columns from the GDC annotation stored in the dataset ---
pick <- function(cands) {
  hit <- intersect(cands, colnames(cdat))
  if (length(hit) == 0) return(rep(NA, nrow(tum)))
  as.vector(cdat[[hit[1]]])[tum$col_index]
}

tum$age <- suppressWarnings(as.numeric(pick("age_at_index")))
if (all(is.na(tum$age))) tum$age <- suppressWarnings(as.numeric(pick("age_at_diagnosis"))) / 365.25

sex_raw <- tolower(as.character(pick(c("gender", "sex"))))
tum$sex <- factor(ifelse(sex_raw %in% c("female", "male"), sex_raw, NA), levels = c("female", "male"))

stage_group <- function(x) {
  x <- toupper(as.character(x))
  ifelse(grepl("STAGE IV", x), "IV",
  ifelse(grepl("STAGE III", x), "III",
  ifelse(grepl("STAGE II", x), "II",
  ifelse(grepl("STAGE I", x), "I", NA))))
}
smoking_group <- function(x) {
  x <- as.character(x)
  x[is.na(x) | x == "" | grepl("^\\[|unknown|not reported|^NA$", x, ignore.case = TRUE)] <- NA
  ifelse(is.na(x), NA,
         ifelse(grepl("non-smoker|never|lifelong", x, ignore.case = TRUE) | x == "1", "never", "ever"))
}

tum$stage   <- stage_group(pick(c("ajcc_pathologic_stage", "tumor_stage", "paper_Tumor.stage")))
tum$smoking <- smoking_group(pick(c("paper_Smoking.Status", "paper_smoking.status",
                                    "paper_Smoking.status", "tobacco_smoking_status")))

# --- tumor purity (consensus purity estimate CPE, Aran et al. 2015) ---
data("Tumor.purity", package = "TCGAbiolinks", envir = environment())
num <- function(x) suppressWarnings(as.numeric(gsub(",", ".", as.character(x))))
pm  <- match(substr(tum$barcode, 1, 15), substr(as.character(Tumor.purity$Sample.ID), 1, 15))
tum$purity <- num(Tumor.purity$CPE)[pm]
if (mean(is.na(tum$purity)) > 0.5) tum$purity <- num(Tumor.purity$ESTIMATE)[pm]

# --- survival: TCGA-CDR (OS + PFI) from UCSC Xena; GDC fields as fallback ---
surv_file <- "data/LUAD_survival_TCGA-CDR.txt"
if (!file.exists(surv_file)) {
  try(download.file("https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/survival%2FLUAD_survival.txt",
                    surv_file, mode = "wb", quiet = TRUE), silent = TRUE)
}
if (file.exists(surv_file) && file.info(surv_file)$size > 1000) {
  cdr <- read.delim(surv_file, check.names = FALSE)
  pid <- if ("_PATIENT" %in% colnames(cdr)) cdr[["_PATIENT"]] else substr(cdr$sample, 1, 12)
  m   <- match(tum$patient, pid)
  tum$OS  <- cdr$OS[m];  tum$OS_months  <- cdr$OS.time[m]  / 30.44
  tum$PFI <- cdr$PFI[m]; tum$PFI_months <- cdr$PFI.time[m] / 30.44
  surv_source <- "TCGA Pan-Cancer Clinical Data Resource (Liu et al., Cell 2018), via UCSC Xena"
} else {
  if (file.exists(surv_file)) file.remove(surv_file)
  message("TCGA-CDR download failed; using GDC vital status (OS only, no PFI).")
  vs <- tolower(as.character(pick("vital_status")))
  dd <- suppressWarnings(as.numeric(pick("days_to_death")))
  fu <- suppressWarnings(as.numeric(pick("days_to_last_follow_up")))
  tum$OS  <- ifelse(vs == "dead", 1, ifelse(vs == "alive", 0, NA))
  tum$OS_months  <- ifelse(tum$OS == 1, dd, fu) / 30.44
  tum$PFI <- NA; tum$PFI_months <- NA
  surv_source <- "GDC clinical data (vital_status, days_to_death, days_to_last_follow_up)"
}

if (!is.na(CENSOR_YEARS)) {
  lim <- CENSOR_YEARS * 12
  for (e in c("OS", "PFI")) {
    t <- paste0(e, "_months")
    tum[[e]] <- ifelse(!is.na(tum[[t]]) & tum[[t]] > lim, 0, tum[[e]])
    tum[[t]] <- pmin(tum[[t]], lim)
  }
}

# --- fill missing stage / age / sex / smoking from the GDC BCR Biotab tables ---
# (newer GDC annotation can lack some of these fields; the BCR Biotab
#  clinical tables keep the original TCGA clinical data)
if (mean(is.na(tum$stage)) > 0.3 || mean(is.na(tum$age)) > 0.3 ||
    mean(is.na(tum$sex)) > 0.3 || mean(is.na(tum$smoking)) > 0.3) {
  message("Some clinical fields are missing; filling them from GDC BCR Biotab ...")
  bt_file <- "data/TCGA_LUAD_clinical_BCR_biotab.rds"
  bt <- NULL
  if (file.exists(bt_file)) {
    bt <- readRDS(bt_file)
  } else {
    bt <- tryCatch({
      q <- TCGAbiolinks::GDCquery(project = "TCGA-LUAD", data.category = "Clinical",
                                  data.type = "Clinical Supplement", data.format = "BCR Biotab")
      TCGAbiolinks::GDCdownload(q, directory = "data/GDCdata")
      TCGAbiolinks::GDCprepare(q, directory = "data/GDCdata")
    }, error = function(e) { message("BCR Biotab download failed: ", conditionMessage(e)); NULL })
    if (!is.null(bt)) saveRDS(bt, bt_file)
  }
  if (!is.null(bt)) {
    pt <- as.data.frame(bt[[grep("^clinical_patient", names(bt))[1]]])
    pt <- pt[grepl("^TCGA-", pt$bcr_patient_barcode), ]
    colget <- function(pattern) {
      h <- grep(pattern, colnames(pt), value = TRUE)
      if (length(h) == 0) return(rep(NA, nrow(tum)))
      x <- as.character(pt[[h[1]]])[match(tum$patient, pt$bcr_patient_barcode)]
      x[grepl("^\\[", x)] <- NA
      x
    }
    fill <- function(cur, new) ifelse(is.na(cur), new, cur)
    tum$stage   <- fill(tum$stage, stage_group(colget("ajcc_pathologic_tumor_stage|^pathologic_stage$")))
    tum$age     <- fill(tum$age, suppressWarnings(as.numeric(colget("age_at_initial_pathologic_diagnosis"))))
    bt_sex      <- tolower(colget("^gender$")); bt_sex[!bt_sex %in% c("female", "male")] <- NA
    tum$sex     <- factor(fill(as.character(tum$sex), bt_sex), levels = c("female", "male"))
    tum$smoking <- fill(tum$smoking, smoking_group(colget("tobacco_smoking_history")))
  }
}
tum$stage2  <- factor(ifelse(tum$stage %in% c("I", "II"), "I-II",
                      ifelse(tum$stage %in% c("III", "IV"), "III-IV", NA)),
                      levels = c("I-II", "III-IV"))
tum$smoking <- factor(tum$smoking, levels = c("never", "ever"))

use_smoking <- mean(!is.na(tum$smoking)) >= 0.7
cat("\nTumors:", nrow(tum),
    "\nWith OS data:", sum(!is.na(tum$OS) & tum$OS_months > 0, na.rm = TRUE),
    "| OS events:", sum(tum$OS == 1 & tum$OS_months > 0, na.rm = TRUE),
    "\nWith PFI data:", sum(!is.na(tum$PFI) & tum$PFI_months > 0, na.rm = TRUE),
    "| PFI events:", sum(tum$PFI == 1 & tum$PFI_months > 0, na.rm = TRUE),
    "\nStage known:", sum(!is.na(tum$stage2)),
    "| Purity known:", sum(!is.na(tum$purity)),
    "| Smoking known:", sum(!is.na(tum$smoking)),
    if (use_smoking) "(used in model)" else "(too incomplete, left out of model)",
    "\nSurvival source:", surv_source, "\n\n")

write.csv(tum, "data/TCGA_LUAD_tumor_clinical_expression.csv", row.names = FALSE)


#### STEP 3. Kaplan-Meier curves (median split) ################################

cols <- c("#C44E52", "#4C72B0")   # Low = red, High = blue

run_km <- function(d, gene, endpoint, label) {
  tcol <- paste0(endpoint, "_months")
  d <- d[!is.na(d[[endpoint]]) & !is.na(d[[tcol]]) & d[[tcol]] > 0 & !is.na(d[[gene]]), ]
  if (nrow(d) < 30 || sum(d[[endpoint]]) < 10) return(NULL)
  dd <- data.frame(time = d[[tcol]], event = d[[endpoint]],
                   group = factor(ifelse(d[[gene]] > median(d[[gene]]), "High", "Low"),
                                  levels = c("Low", "High")))
  fit <- surv_fit(Surv(time, event) ~ group, data = dd)
  cx  <- summary(coxph(Surv(time, event) ~ group, data = dd))
  hr  <- cx$conf.int[1, c(1, 3, 4)]
  lr  <- 1 - pchisq(survdiff(Surv(time, event) ~ group, data = dd)$chisq, 1)
  gname <- sub("_", "-", gene)

  p <- ggsurvplot(fit, data = dd, pval = TRUE, risk.table = TRUE,
                  palette = cols, legend.labs = c("Low", "High"),
                  legend.title = gname, xlab = "Time (months)",
                  ylab = paste(endpoint, "probability"),
                  title = sprintf("%s, %s (%s)", gname, endpoint, label),
                  subtitle = sprintf("High vs Low: HR %.2f (95%% CI %.2f-%.2f), n = %d",
                                     hr[1], hr[2], hr[3], nrow(dd)),
                  ggtheme = theme_classic(base_size = 12), risk.table.height = 0.25)
  stem <- file.path(out_dir, paste0("KM_", gene, "_", endpoint, "_", gsub("[^A-Za-z0-9]", "", label)))
  pdf(paste0(stem, ".pdf"), width = 6, height = 6.5, onefile = FALSE); print(p); dev.off()
  png(paste0(stem, ".png"), width = 6, height = 6.5, units = "in", res = 300); print(p); dev.off()

  data.frame(gene = gname, endpoint = endpoint, cohort = label, n = nrow(dd),
             events = sum(dd$event), HR_high_vs_low = hr[1], lower95 = hr[2],
             upper95 = hr[3], logrank_p = lr)
}

km_tab <- list()
for (g in c("LINC_PINT", "KLF4")) {
  for (e in c("OS", "PFI")) {
    km_tab[[length(km_tab) + 1]] <- run_km(tum, g, e, "all stages")
    km_tab[[length(km_tab) + 1]] <- run_km(tum[tum$stage2 %in% "I-II", ], g, e, "stage I-II")
  }
}
km_tab <- do.call(rbind, km_tab)
write.csv(km_tab, file.path(out_dir, "KM_summary_median_split.csv"), row.names = FALSE)


#### STEP 4. Univariable and multivariable Cox regression ######################

tidy_cox <- function(fit, model, endpoint) {
  s <- summary(fit)
  data.frame(endpoint = endpoint, model = model, term = rownames(s$conf.int),
             HR = s$conf.int[, 1], lower95 = s$conf.int[, 3], upper95 = s$conf.int[, 4],
             p = s$coefficients[, 5], n = s$n, events = s$nevent, row.names = NULL)
}

cox_tab <- list(); zph_tab <- list()
for (e in c("OS", "PFI")) {
  tcol <- paste0(e, "_months")
  d <- tum[!is.na(tum[[e]]) & !is.na(tum[[tcol]]) & tum[[tcol]] > 0, ]
  if (nrow(d) < 30) next
  d$time  <- d[[tcol]]; d$event <- d[[e]]
  d$LINC_PINT_per_SD <- as.numeric(scale(d$LINC_PINT))
  d$LINC_PINT_high   <- as.numeric(d$LINC_PINT > median(d$LINC_PINT))
  d$age_per_10y      <- d$age / 10
  d$purity_per_0.1   <- d$purity * 10

  # keep only covariates with data for at least half of the patients
  adj_all <- c("age_per_10y", "sex", "stage2", if (use_smoking) "smoking", "purity_per_0.1")
  avail   <- vapply(adj_all, function(v) mean(!is.na(d[[v]])), numeric(1))
  adj     <- adj_all[avail >= 0.5]
  if (any(avail < 0.5)) {
    message(e, ": covariates left out (data for < 50% of patients): ",
            paste(adj_all[avail < 0.5], collapse = ", "))
  }

  for (v in c("LINC_PINT_per_SD", "LINC_PINT_high", adj)) {
    f <- as.formula(paste("Surv(time, event) ~", v))
    res_v <- tryCatch(tidy_cox(coxph(f, data = d), "univariable", e),
                      error = function(err) { message("Skipped ", v, ": ", conditionMessage(err)); NULL })
    cox_tab[[length(cox_tab) + 1]] <- res_v
  }
  for (main in c("LINC_PINT_per_SD", "LINC_PINT_high")) {
    f   <- as.formula(paste("Surv(time, event) ~", paste(c(main, adj), collapse = " + ")))
    fit <- coxph(f, data = d)
    cox_tab[[length(cox_tab) + 1]] <- tidy_cox(fit, paste0("multivariable (", main, ")"), e)
    z <- cox.zph(fit)$table
    zph_tab[[length(zph_tab) + 1]] <- data.frame(endpoint = e, model = main,
                                                 term = rownames(z), PH_test_p = z[, "p"])
  }
}
cox_tab <- do.call(rbind, cox_tab)
zph_tab <- do.call(rbind, zph_tab)
write.csv(cox_tab, file.path(out_dir, "Cox_univariable_multivariable.csv"), row.names = FALSE)
write.csv(zph_tab, file.path(out_dir, "Cox_proportional_hazards_check.csv"), row.names = FALSE)

# Forest plots of the multivariable models (LINC-PINT continuous)
for (e in unique(cox_tab$endpoint)) {
  fd <- cox_tab[cox_tab$endpoint == e & cox_tab$model == "multivariable (LINC_PINT_per_SD)", ]
  fd$label <- sprintf("%s  HR %.2f (%.2f-%.2f), p = %s", fd$term, fd$HR, fd$lower95,
                      fd$upper95, formatC(fd$p, format = "g", digits = 2))
  fd$label <- factor(fd$label, levels = rev(fd$label))
  pf <- ggplot(fd, aes(x = HR, y = label)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
    geom_errorbar(aes(xmin = lower95, xmax = upper95), width = 0.2, orientation = "y") +
    geom_point(size = 2.5, colour = "#C44E52") +
    scale_x_log10() +
    labs(title = paste("Multivariable Cox,", e),
         subtitle = sprintf("n = %d, events = %d", fd$n[1], fd$events[1]),
         x = "Hazard ratio (log scale)", y = NULL) +
    theme_classic(base_size = 11)
  ggsave(file.path(out_dir, paste0("Forest_multivariable_", e, ".pdf")), pf, width = 7.5, height = 3.5)
  ggsave(file.path(out_dir, paste0("Forest_multivariable_", e, ".png")), pf, width = 7.5, height = 3.5, dpi = 300)
}


#### STEP 5. LINC-PINT vs KLF4 in tumors, raw and purity-adjusted ##############

partial_spearman <- function(x, y, z) {
  ok <- complete.cases(x, y, z); n <- sum(ok)
  ex <- resid(lm(rank(x[ok]) ~ rank(z[ok])))
  ey <- resid(lm(rank(y[ok]) ~ rank(z[ok])))
  r  <- cor(ex, ey)
  p  <- 2 * pt(-abs(r * sqrt((n - 3) / (1 - r^2))), n - 3)
  c(rho = r, p = p, n = n)
}
raw  <- cor.test(tum$LINC_PINT, tum$KLF4, method = "spearman", exact = FALSE)
padj <- partial_spearman(tum$LINC_PINT, tum$KLF4, tum$purity)
pur1 <- cor.test(tum$LINC_PINT, tum$purity, method = "spearman", exact = FALSE)
pur2 <- cor.test(tum$KLF4,      tum$purity, method = "spearman", exact = FALSE)

cor_tab <- data.frame(
  comparison = c("LINC-PINT vs KLF4 (raw)", "LINC-PINT vs KLF4 (purity-adjusted)",
                 "LINC-PINT vs tumor purity", "KLF4 vs tumor purity"),
  spearman_rho = c(raw$estimate, padj["rho"], pur1$estimate, pur2$estimate),
  p = c(raw$p.value, padj["p"], pur1$p.value, pur2$p.value),
  n = c(sum(complete.cases(tum$LINC_PINT, tum$KLF4)), padj["n"],
        sum(complete.cases(tum$LINC_PINT, tum$purity)), sum(complete.cases(tum$KLF4, tum$purity))))
write.csv(cor_tab, file.path(out_dir, "Correlation_LINC-PINT_KLF4_purity.csv"), row.names = FALSE)

pc <- ggplot(tum, aes(LINC_PINT, KLF4)) +
  geom_point(alpha = 0.5, size = 1.2, colour = "#4C72B0") +
  geom_smooth(method = "lm", se = TRUE, colour = "#C44E52") +
  labs(title = "LINC-PINT vs KLF4, TCGA-LUAD tumors",
       subtitle = sprintf("Spearman rho = %.2f (p = %s); purity-adjusted rho = %.2f (p = %s)",
                          raw$estimate, formatC(raw$p.value, format = "e", digits = 1),
                          padj["rho"], formatC(padj["p"], format = "e", digits = 1)),
       x = "LINC-PINT log2(TPM + 1)", y = "KLF4 log2(TPM + 1)") +
  theme_classic(base_size = 11)
ggsave(file.path(out_dir, "Scatter_LINC-PINT_vs_KLF4.pdf"), pc, width = 5.5, height = 5)
ggsave(file.path(out_dir, "Scatter_LINC-PINT_vs_KLF4.png"), pc, width = 5.5, height = 5, dpi = 300)


#### STEP 6. LINC-PINT vs clinical features #####################################

clin <- list()
for (v in c("stage", "stage2", "sex", "smoking")) {
  d <- tum[!is.na(tum[[v]]), ]
  if (length(unique(d[[v]])) < 2) next
  p <- if (length(unique(d[[v]])) == 2) wilcox.test(LINC_PINT ~ d[[v]], data = d, exact = FALSE)$p.value else
    kruskal.test(LINC_PINT ~ factor(d[[v]]), data = d)$p.value
  med <- tapply(d$LINC_PINT, d[[v]], median)
  clin[[v]] <- data.frame(feature = v,
                          groups = paste(sprintf("%s: n=%d, median=%.2f", names(med),
                                                 as.integer(table(d[[v]])[names(med)]), med), collapse = " | "),
                          p = p)
}
clin <- do.call(rbind, clin)
write.csv(clin, file.path(out_dir, "LINC-PINT_vs_clinical_features.csv"), row.names = FALSE)


#### STEP 7. Print the key results #############################################

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

cat("\n================ KEY RESULTS ================\n")
cat("\n-- Kaplan-Meier, median split --\n"); print(km_tab, digits = 3, row.names = FALSE)
cat("\n-- Multivariable Cox, LINC-PINT rows --\n")
print(cox_tab[grepl("^LINC", cox_tab$term) & grepl("multivariable", cox_tab$model), ],
      digits = 3, row.names = FALSE)
cat("\n-- Proportional hazards check (p < 0.05 = assumption violated) --\n")
print(zph_tab[zph_tab$term %in% c("LINC_PINT_per_SD", "LINC_PINT_high", "GLOBAL"), ],
      digits = 3, row.names = FALSE)
cat("\n-- Correlations --\n"); print(cor_tab, digits = 3, row.names = FALSE)
cat("\n-- LINC-PINT vs clinical features --\n"); print(clin, digits = 3, row.names = FALSE)
cat("\nHow to read: HR < 1 for LINC-PINT means higher expression = lower risk.",
    "\nThe claim 'independent prognostic factor' needs the multivariable p < 0.05.",
    "\nAll outputs are in:", file.path(getwd(), out_dir), "\n")
