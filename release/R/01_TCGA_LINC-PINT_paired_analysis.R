###############################################################################
##  CODE RELEASE COPY - Paper 1 (re-test of published LUAD lncRNA signatures)
##  Pipeline step 01 of 14  |  execute via:  Rscript release/run_all.R
##  CANONICAL SOURCE: lncRNA/01_TCGA_LINC-PINT_paired_analysis.R
##  INPUTS  : none (downloads TCGA-LUAD STAR counts + TPM via TCGAbiolinks)
##  OUTPUTS : data/TCGA_LUAD_STAR_TP_NT_se.rds; results/01_paired/
##  CHANGED : this header and the PROJECT_ROOT path block only. No analysis
##            code, threshold or output filename was modified.
##  PATHS   : set PROJECT_ROOT (env var) or run from the repository root.
###############################################################################
###############################################################################
# Script 01 - Issue #1: Is LINC-PINT really downregulated in LUAD?
#
# Paired tumor vs adjacent-normal analysis in TCGA-LUAD (TCGA normals only,
# no GTEx), with KLF4 as a positive control.
#
# What this script does
#   1. Downloads TCGA-LUAD RNA-seq (GDC "STAR - Counts": raw counts + TPM)
#   2. Keeps one primary tumor and one adjacent normal sample per patient
#   3. Tests LINC-PINT and KLF4 three ways:
#        a) paired Wilcoxon test on log2(TPM + 1)      (~57 patient pairs)
#        b) paired DESeq2, design ~ patient + condition (raw counts)
#        c) unpaired Wilcoxon, all tumors vs all TCGA normals
#   4. Saves plots, result tables, and the dataset for the next scripts
#
# Requirements: R >= 4.3, about 8 GB RAM (16 GB is safer), about 3 GB free
# disk space, and an internet connection.
# First run: 1-3 hours (mostly downloading). Later runs: a few minutes,
# because the prepared dataset is saved and reused.
#
# HOW TO RUN (code release): paths resolve from PROJECT_ROOT (see STEP 0);
# run one STEP at a time (select the lines, press Ctrl+Enter / Cmd+Enter).
# If a step fails, copy the full red error message and send it to Claude.
###############################################################################


#### STEP 0. Settings (PROJECT_ROOT is detected automatically) ##############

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

dir.create(project_dir, showWarnings = FALSE, recursive = TRUE)
setwd(project_dir)
dir.create("data", showWarnings = FALSE)
out_dir <- "results/01_paired"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

options(timeout = 3600, stringsAsFactors = FALSE)

# Unpaired DESeq2 on ~600 samples is slow (20+ min) and needs more RAM.
# The paired analysis is the main result, so this is OFF by default.
RUN_UNPAIRED_DESEQ2 <- FALSE


#### STEP 1. Install and load packages (only installs what is missing) ########

# If package downloads are very slow in China, remove the # from these 2 lines:
# options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
# options(BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor")

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")

needed <- c("TCGAbiolinks", "TCGAbiolinksGUI.data", "SummarizedExperiment",
            "DESeq2", "ggplot2")
missing_pkgs <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  BiocManager::install(missing_pkgs, update = FALSE, ask = FALSE)
}

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(DESeq2)
  library(ggplot2)
})


#### STEP 2. Download and prepare TCGA-LUAD (skipped if already saved) ########

se_file <- "data/TCGA_LUAD_STAR_TP_NT_se.rds"

if (file.exists(se_file)) {
  message("Loading saved dataset: ", se_file)
  se <- readRDS(se_file)
} else {
  query <- GDCquery(
    project       = "TCGA-LUAD",
    data.category = "Transcriptome Profiling",
    data.type     = "Gene Expression Quantification",
    workflow.type = "STAR - Counts",
    sample.type   = c("Primary Tumor", "Solid Tissue Normal")
  )

  # About 600 files (~2.5 GB). If this stops with a network error, simply run
  # the GDCdownload line again: files that finished are kept, it resumes.
  GDCdownload(query, method = "api", directory = "data/GDCdata",
              files.per.chunk = 20)

  se <- GDCprepare(query, directory = "data/GDCdata")
  saveRDS(se, se_file)
  message("Saved prepared dataset to ", se_file)
}

message("Dataset: ", nrow(se), " genes x ", ncol(se), " samples")
message("Assays: ", paste(assayNames(se), collapse = ", "))


#### STEP 3. Build the sample table: one tumor + one normal per patient #######

barcodes <- colnames(se)

samples <- data.frame(
  col_index = seq_along(barcodes),
  barcode   = barcodes,
  patient   = substr(barcodes, 1, 12),
  type_code = substr(barcodes, 14, 15)   # 01 = primary tumor, 11 = solid tissue normal
)
samples$group <- ifelse(samples$type_code == "01", "Tumor",
                 ifelse(samples$type_code == "11", "Normal", NA))

# Remove FFPE samples if GDC flags them (they degrade RNA-seq quality)
if ("is_ffpe" %in% colnames(colData(se))) {
  ffpe <- as.logical(se$is_ffpe)
  ffpe[is.na(ffpe)] <- FALSE
  message("FFPE samples removed: ", sum(ffpe))
  samples <- samples[!ffpe, ]
}

samples <- samples[!is.na(samples$group), ]
samples <- samples[order(samples$barcode), ]
# Some patients have 2 aliquots of the same tissue: keep the first one
samples <- samples[!duplicated(paste(samples$patient, samples$group)), ]

paired_patients <- sort(intersect(samples$patient[samples$group == "Tumor"],
                                  samples$patient[samples$group == "Normal"]))

cat("\nUnique primary tumors :", sum(samples$group == "Tumor"),
    "\nUnique normal tissues :", sum(samples$group == "Normal"),
    "\nPatients with a pair  :", length(paired_patients), "\n\n")

write.csv(samples, file.path(out_dir, "sample_table.csv"), row.names = FALSE)


#### STEP 4. Locate LINC-PINT and KLF4 in the dataset ##########################

row_info <- as.data.frame(rowData(se))

find_gene <- function(symbol, ensembl_id) {
  hit <- integer(0)
  if ("gene_name" %in% colnames(row_info)) {
    hit <- which(as.character(row_info$gene_name) == symbol)
  }
  if (length(hit) == 0) {
    hit <- which(sub("\\..*$", "", rownames(se)) == ensembl_id)
  }
  if (length(hit) == 0) stop("Gene not found in the dataset: ", symbol)
  if (length(hit) > 1) {   # keep the most highly expressed entry
    hit <- hit[which.max(rowMeans(assay(se, "unstranded")[hit, , drop = FALSE]))]
  }
  message(symbol, " found as ", rownames(se)[hit])
  hit
}

genes <- list(
  "LINC-PINT" = find_gene("LINC-PINT", "ENSG00000231721"),
  "KLF4"      = find_gene("KLF4",      "ENSG00000136826")   # positive control
)


#### STEP 5. Paired and unpaired tests on log2(TPM + 1), with plots ############

tpm  <- assay(se, "tpm_unstrand")
cols <- c(Normal = "#4C72B0", Tumor = "#C44E52")

fmt_p <- function(p) {
  ifelse(p < 0.001, formatC(p, format = "e", digits = 2),
                    formatC(p, format = "f", digits = 3))
}

per_sample_values <- samples[, c("barcode", "patient", "group")]

analyse_gene <- function(gene, row_i) {
  df <- data.frame(
    patient = samples$patient,
    group   = factor(samples$group, levels = c("Normal", "Tumor")),
    log2TPM = log2(as.numeric(tpm[row_i, samples$col_index]) + 1)
  )

  # --- paired: same patient, tumor vs normal ---
  tum <- setNames(df$log2TPM[df$group == "Tumor"],  df$patient[df$group == "Tumor"])[paired_patients]
  nor <- setNames(df$log2TPM[df$group == "Normal"], df$patient[df$group == "Normal"])[paired_patients]
  diff_pairs <- tum - nor

  p_paired_w <- wilcox.test(tum, nor, paired = TRUE, exact = FALSE)$p.value
  p_paired_t <- t.test(tum, nor, paired = TRUE)$p.value

  # --- unpaired: all tumors vs all TCGA normals ---
  p_unpaired <- wilcox.test(df$log2TPM[df$group == "Tumor"],
                            df$log2TPM[df$group == "Normal"], exact = FALSE)$p.value

  # --- plots ---
  safe <- gsub("[^A-Za-z0-9]", "_", gene)
  pd   <- df[df$patient %in% paired_patients, ]

  p_pair <- ggplot(pd, aes(x = group, y = log2TPM)) +
    geom_line(aes(group = patient), colour = "grey75", linewidth = 0.3) +
    geom_boxplot(aes(fill = group), width = 0.35, alpha = 0.35, outlier.shape = NA) +
    geom_point(aes(colour = group), size = 1.6) +
    scale_colour_manual(values = cols) + scale_fill_manual(values = cols) +
    labs(title = paste0(gene, ", TCGA-LUAD paired samples"),
         subtitle = sprintf("n = %d pairs | paired Wilcoxon p = %s\nlower in tumor in %d of %d pairs",
                            length(paired_patients), fmt_p(p_paired_w),
                            sum(diff_pairs < 0), length(paired_patients)),
         x = NULL, y = "log2(TPM + 1)") +
    theme_classic(base_size = 12) + theme(legend.position = "none")

  p_all <- ggplot(df, aes(x = group, y = log2TPM)) +
    geom_jitter(aes(colour = group), width = 0.15, size = 0.8, alpha = 0.5) +
    geom_boxplot(aes(fill = group), width = 0.4, alpha = 0.3, outlier.shape = NA) +
    scale_colour_manual(values = cols) + scale_fill_manual(values = cols) +
    labs(title = paste0(gene, ", TCGA-LUAD all samples"),
         subtitle = sprintf("Tumor n = %d, Normal n = %d | Wilcoxon p = %s",
                            sum(df$group == "Tumor"), sum(df$group == "Normal"),
                            fmt_p(p_unpaired)),
         x = NULL, y = "log2(TPM + 1)") +
    theme_classic(base_size = 12) + theme(legend.position = "none")

  for (ext in c("pdf", "png")) {
    ggsave(file.path(out_dir, paste0(safe, "_paired.", ext)), p_pair,
           width = 4.5, height = 5, dpi = 300)
    ggsave(file.path(out_dir, paste0(safe, "_all_samples.", ext)), p_all,
           width = 4.5, height = 5, dpi = 300)
  }

  per_sample_values[[paste0(gene, "_log2TPM")]] <<- df$log2TPM

  data.frame(
    gene                    = gene,
    n_pairs                 = length(paired_patients),
    median_log2TPM_normal   = median(nor),
    median_log2TPM_tumor    = median(tum),
    median_paired_log2_diff = median(diff_pairs),
    pairs_lower_in_tumor    = sum(diff_pairs < 0),
    paired_wilcoxon_p       = p_paired_w,
    paired_t_p              = p_paired_t,
    n_tumor_all             = sum(df$group == "Tumor"),
    n_normal_all            = sum(df$group == "Normal"),
    unpaired_wilcoxon_p     = p_unpaired
  )
}

summary_tab <- do.call(rbind, lapply(names(genes), function(g) analyse_gene(g, genes[[g]])))

write.csv(per_sample_values, file.path(out_dir, "per_sample_log2TPM_LINC-PINT_KLF4.csv"),
          row.names = FALSE)


#### STEP 6. Paired DESeq2 on raw counts (design ~ patient + condition) ########

counts <- assay(se, "unstranded")

idx_t <- samples$col_index[samples$group == "Tumor"][match(paired_patients, samples$patient[samples$group == "Tumor"])]
idx_n <- samples$col_index[samples$group == "Normal"][match(paired_patients, samples$patient[samples$group == "Normal"])]

pair_info <- data.frame(
  patient   = factor(c(paired_patients, paired_patients)),
  condition = factor(rep(c("Tumor", "Normal"), each = length(paired_patients)),
                     levels = c("Normal", "Tumor"))
)
counts_p <- counts[, c(idx_t, idx_n)]
colnames(counts_p) <- paste(pair_info$patient, pair_info$condition, sep = "_")
rownames(pair_info) <- colnames(counts_p)

# Keep genes with >= 10 reads in at least as many samples as there are pairs
keep <- rowSums(counts_p >= 10) >= length(paired_patients)
keep[unlist(genes)] <- TRUE   # always keep the genes of interest
message("Genes tested in paired DESeq2: ", sum(keep))

count_mat <- round(counts_p[keep, ])
storage.mode(count_mat) <- "integer"

dds <- DESeqDataSetFromMatrix(countData = count_mat,
                              colData   = pair_info,
                              design    = ~ patient + condition)
dds <- DESeq(dds)
res <- as.data.frame(results(dds, contrast = c("condition", "Tumor", "Normal")))
res$gene_id <- rownames(res)
if ("gene_name" %in% colnames(row_info)) {
  res$gene_name <- as.character(row_info$gene_name)[match(res$gene_id, rownames(se))]
}
res <- res[order(res$padj), ]
write.csv(res, file.path(out_dir, "DESeq2_paired_tumor_vs_normal_all_genes.csv"), row.names = FALSE)

gene_ids <- vapply(genes, function(i) rownames(se)[i], character(1))
summary_tab$DESeq2_paired_log2FC <- res[match(gene_ids, res$gene_id), "log2FoldChange"]
summary_tab$DESeq2_paired_padj   <- res[match(gene_ids, res$gene_id), "padj"]


#### STEP 7 (optional). Unpaired DESeq2, all tumors vs all TCGA normals #######

if (RUN_UNPAIRED_DESEQ2) {
  info_all <- data.frame(condition = factor(samples$group, levels = c("Normal", "Tumor")))
  counts_all <- counts[, samples$col_index]
  colnames(counts_all) <- samples$barcode
  rownames(info_all) <- samples$barcode
  keep_all <- rowSums(counts_all >= 10) >= sum(samples$group == "Normal")
  keep_all[unlist(genes)] <- TRUE
  count_all <- round(counts_all[keep_all, ])
  storage.mode(count_all) <- "integer"
  dds_all <- DESeq(DESeqDataSetFromMatrix(count_all, info_all, ~ condition))
  res_all <- as.data.frame(results(dds_all, contrast = c("condition", "Tumor", "Normal")))
  summary_tab$DESeq2_unpaired_log2FC <- res_all[gene_ids, "log2FoldChange"]
  summary_tab$DESeq2_unpaired_padj   <- res_all[gene_ids, "padj"]
}


#### STEP 8. Save the summary and read the verdict ##############################

write.csv(summary_tab, file.path(out_dir, "SUMMARY_LINC-PINT_KLF4_tumor_vs_normal.csv"),
          row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

print(summary_tab, digits = 3)

verdict <- function(row) {
  lfc  <- row$DESeq2_paired_log2FC
  sig  <- isTRUE(row$paired_wilcoxon_p < 0.05 & row$DESeq2_paired_padj < 0.05)
  down <- isTRUE(row$median_paired_log2_diff < 0 & lfc < 0)
  if (sig && down && isTRUE(lfc <= -0.5)) {
    "CONFIRMED: significantly lower in tumor (> 1.4-fold)."
  } else if (sig && down) {
    "WEAK: statistically lower in tumor, but the change is small (< 1.4-fold)."
  } else if (sig && !down) {
    "OPPOSITE: significantly HIGHER in tumor."
  } else {
    "NOT CONFIRMED: no significant tumor vs normal difference in paired samples."
  }
}

cat("\n================ VERDICT ================\n")
for (i in seq_len(nrow(summary_tab))) {
  cat(sprintf("%-10s %s\n", summary_tab$gene[i], verdict(summary_tab[i, ])))
}
cat("KLF4 is the positive control: it should come out CONFIRMED.\n")
cat("If KLF4 is not confirmed, stop and send the output to Claude.\n")
cat("=========================================\n")
cat("All outputs are in: ", file.path(getwd(), out_dir), "\n")
