#!/usr/bin/env Rscript
###############################################################################
#  run_all.R - run the whole Paper 1 pipeline with one command
#
#  USAGE
#    Rscript release/run_all.R                 # full pipeline, in order
#    Rscript release/run_all.R --list          # list steps, inputs, outputs
#    Rscript release/run_all.R --dry-run       # print the plan, run nothing
#    Rscript release/run_all.R --only=10B,10C  # run selected steps
#    Rscript release/run_all.R --from=10A --until=10E
#    Rscript release/run_all.R --skip=03,09    # skip heavy/optional steps
#    Rscript release/run_all.R --no-review-pass
#    Rscript release/run_all.R --use-archived-curation   # frozen 10A/10C inputs
#    Rscript release/run_all.R --keep-going    # continue after a failed step
#
#  EXIT STATUS  0 = every requested step finished; 1 = a step failed.
#  LOG          release/logs/run_all_<timestamp>.log (also echoed to stdout)
#
#  ORDER (see README.md and docs/CODE_RELEASE.md)
#    01 -> 02 -> 03 -> 04 -> 05 -> 06 -> 08 -> 09
#       -> 10A -> 10B -> 10C -> [10B -> 10C if 10c_manual_review*.csv exist]
#       -> 10D -> 10E -> 11
#  The 10C -> 10B -> 10C cycle is the manual-review loop documented in the
#  Script 10C header: 10C writes the worklist, a human fills it, 10B re-scores
#  with the corrections, 10C is re-run. On a clean first run 10B must precede
#  the first 10C, because 10C reads 10B's tables.
###############################################################################

## ---- repository root (same logic as in every step script) ------------------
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
       "Set it explicitly:  PROJECT_ROOT=/full/path/to/MHENCR Rscript release/run_all.R")
}
Sys.setenv(PROJECT_ROOT = PROJECT_ROOT)
R_DIR <- file.path(PROJECT_ROOT, "release", "R")
if (!dir.exists(R_DIR)) stop("release/R not found under ", PROJECT_ROOT)

## ---- the pipeline ----------------------------------------------------------
STEPS <- data.frame(
  id      = c("01", "02", "03", "04", "05", "06", "08", "09",
              "10A", "10B", "10C", "10D", "10E", "11"),
  file    = c("01_TCGA_LINC-PINT_paired_analysis.R",
              "02_TCGA_LINC-PINT_survival_cox.R",
              "03_TCGA_miR-135b_axis.R",
              "04_TCGA_lncRNA_rescreen.R",
              "05_lncRNA_validation_and_choice.R",
              "06_three_cohort_lncRNA_meta_screen.R",
              "08_final_lncRNA_selection.R",
              "09_MHENCR_biology.R",
              "10A_published_signatures_collect.R",
              "10B_published_signatures_retest.R",
              "10C_robustness_and_worklist.R",
              "10D_background_and_matched_null.R",
              "10E_final_statistics_and_figures.R",
              "11_corrections_rerun.R"),
  runtime = c("1-3 h first run (downloads), then minutes",
              "2-5 min", "15-60 min first run (miRNA download), then ~5 min",
              "5-15 min", "1-2 h first run (CPTAC/GEO/CCLE), then ~15 min",
              "10-20 min", "2-5 min", "15-25 min",
              "10-20 min", "10-25 min", "10-20 min", "15-30 min", "< 1 min", "~2-5 min"),
  stringsAsFactors = FALSE)

## ---- arguments -------------------------------------------------------------
parse_args <- function(argv) {
  opt <- list(list = FALSE, dry_run = FALSE, keep_going = FALSE,
              review_pass = TRUE, archived = FALSE, only = NULL, from = NULL, until = NULL,
              skip = NULL, help = FALSE)
  for (a in argv) {
    if (a %in% c("--help", "-h")) opt$help <- TRUE
    else if (a == "--list") opt$list <- TRUE
    else if (a == "--dry-run") opt$dry_run <- TRUE
    else if (a == "--keep-going") opt$keep_going <- TRUE
    else if (a == "--no-review-pass") opt$review_pass <- FALSE
    else if (a == "--use-archived-curation") opt$archived <- TRUE
    else if (grepl("^--only=", a))   opt$only   <- trimws(strsplit(sub("^--only=", "", a), ",")[[1]])
    else if (grepl("^--from=", a))   opt$from   <- sub("^--from=", "", a)
    else if (grepl("^--until=", a))  opt$until  <- sub("^--until=", "", a)
    else if (grepl("^--skip=", a))   opt$skip   <- trimws(strsplit(sub("^--skip=", "", a), ",")[[1]])
    else stop("Unknown argument: ", a, "  (try --help)")
  }
  opt
}

usage <- function() {
  cat("Rscript release/run_all.R [options]\n\n",
      "  --list            list pipeline steps and their runtimes\n",
      "  --dry-run         print the plan without running anything\n",
      "  --only=IDS        comma-separated step ids, e.g. --only=10B,10C\n",
      "  --from=ID         start at this step\n",
      "  --until=ID        stop after this step\n",
      "  --skip=IDS        skip these steps\n",
      "  --no-review-pass  skip the extra 10B -> 10C cycle\n",
      "  --use-archived-curation  restore release/curation/ instead of re-querying PubMed\n",
      "  --keep-going      continue after a failed step (default: stop)\n",
      "  --help            this message\n", sep = "")
}

select_steps <- function(opt) {
  ids <- STEPS$id
  sel <- ids
  if (!is.null(opt$only)) {
    bad <- setdiff(opt$only, ids)
    if (length(bad)) stop("Unknown step id(s): ", paste(bad, collapse = ", "))
    sel <- ids[ids %in% opt$only]
  } else {
    if (!is.null(opt$from)) {
      if (!opt$from %in% ids) stop("Unknown --from id: ", opt$from)
      sel <- ids[seq(match(opt$from, ids), length(ids))]
    }
    if (!is.null(opt$until)) {
      if (!opt$until %in% ids) stop("Unknown --until id: ", opt$until)
      sel <- sel[seq_len(match(opt$until, sel))]
    }
    if (!is.null(opt$skip)) sel <- setdiff(sel, opt$skip)
  }
  STEPS[STEPS$id %in% sel, , drop = FALSE]
}

## ---- one step --------------------------------------------------------------
run_step <- function(id, file) {
  path <- file.path(R_DIR, file)
  if (!file.exists(path)) stop("Missing script: ", path)
  cat("\n", strrep("=", 78), "\n", sep = "")
  cat("[", format(Sys.time(), "%H:%M:%S"), "] STEP ", id, " - ", file, "\n", sep = "")
  cat(strrep("=", 78), "\n", sep = "")
  t0 <- Sys.time()
  # fresh environment per step: the scripts were written to be run one at a
  # time, and several of them reuse helper names with different definitions
  env <- new.env(parent = globalenv())
  ok <- tryCatch({
    source(path, local = env, echo = FALSE, chdir = FALSE)
    TRUE
  }, error = function(e) {
    cat("\n[FAILED] step ", id, ": ", conditionMessage(e), "\n", sep = "")
    FALSE
  })
  dt <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("[%s] step %s %s in %.1f min\n", format(Sys.time(), "%H:%M:%S"),
              id, if (ok) "finished" else "FAILED", dt))
  data.frame(id = id, ok = ok, minutes = round(dt, 1), stringsAsFactors = FALSE)
}

## ---- preflight -------------------------------------------------------------
preflight <- function() {
  need <- c("data/TCGA_LUAD_STAR_TP_NT_se.rds",
            "data/CPTAC_LUAD_STAR_tpm.rds",
            "data/CPTAC3_clinical.rds",
            "data/LUAD_survival_TCGA-CDR.txt")
  miss <- need[!file.exists(file.path(PROJECT_ROOT, need))]
  cat("Repository root : ", PROJECT_ROOT, "\n", sep = "")
  cat("R               : ", R.version.string, "\n", sep = "")
  if (length(miss)) {
    cat("Not cached yet  : ", paste(miss, collapse = ", "), "\n", sep = "")
    cat("  (step 01 downloads the TCGA object; 05/06 build the CPTAC and GEO",
        "caches on first run)\n")
  } else {
    cat("All cached input data are present.\n")
  }
  invisible(TRUE)
}

## ---- main ------------------------------------------------------------------
main <- function(argv) {
  opt <- parse_args(argv)
  if (opt$help) { usage(); return(invisible(NULL)) }

  steps <- select_steps(opt)
  archived <- isTRUE(opt$archived)

  ## --use-archived-curation: restore the human-curated inputs recorded with the
  ## paper and skip 10A (whose live PubMed query is time-dependent). This is the
  ## mode that reproduces the published numbers.
  if (archived) {
    cur_dir  <- file.path(PROJECT_ROOT, "release", "curation")
    dest_dir <- file.path(PROJECT_ROOT, "results", "10_published_signatures")
    if (!dir.exists(cur_dir)) stop("--use-archived-curation: ", cur_dir, " not found")
    cur_files <- list.files(cur_dir, pattern = "[.]csv$", full.names = TRUE)
    if (!length(cur_files)) stop("--use-archived-curation: no CSV files in ", cur_dir)
    if (opt$list || opt$dry_run) {
      cat("Would restore ", length(cur_files), " curated CSV(s) from release/curation/\n", sep = "")
    } else {
      dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)
      n_ok <- sum(file.copy(cur_files, dest_dir, overwrite = TRUE))
      cat("Archived curation restored: ", n_ok, " of ", length(cur_files), " files -> ",
          dest_dir, "\n", sep = "")
    }
    if ("10A" %in% steps$id) {
      cat("--use-archived-curation: 10A skipped (the archived 10a_*.csv are used).\n")
      steps <- steps[steps$id != "10A", , drop = FALSE]
    }
  }

  have_review <- length(list.files(file.path(PROJECT_ROOT, "results", "10_published_signatures"),
                                   pattern = "^10c_manual_review.*[.]csv$")) > 0
  add_review_pass <- opt$review_pass && have_review && !archived &&
    any(c("10B", "10C") %in% steps$id) && !opt$dry_run

  if (opt$list || opt$dry_run) {
    cat("Paper 1 pipeline (", nrow(STEPS), " steps) - repository: ", PROJECT_ROOT, "\n", sep = "")
    cat(sprintf("  %-4s %-42s %s\n", "id", "script", "runtime"))
    for (i in seq_len(nrow(STEPS))) {
      cat(sprintf("  %-4s %-42s %s\n", STEPS$id[i], STEPS$file[i], STEPS$runtime[i]))
    }
    cat("\nThis run would execute:", paste(steps$id, collapse = " -> "), "\n")
    if (add_review_pass) cat("plus the review pass: 10B -> 10C again",
                             "(10c_manual_review*.csv found)\n")
    cat("\nEstimated total runtime: see the per-step column above; the whole",
        "pipeline is roughly 4-6 h cold and 2-3 h warm.\n")
    if (opt$dry_run) cat("\n--dry-run: nothing executed.\n")
    return(invisible(NULL))
  }

  dir.create(file.path(PROJECT_ROOT, "release", "logs"), recursive = TRUE, showWarnings = FALSE)
  log_file <- file.path(PROJECT_ROOT, "release", "logs",
                        paste0("run_all_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))
  sink(log_file, split = TRUE)
  on.exit({ while (sink.number() > 0) sink() }, add = TRUE)

  cat("Paper 1 code release - run_all.R\n")
  cat("Started:", format(Sys.Date()), format(Sys.time(), "%H:%M:%S"), "\n")
  cat("Log    :", log_file, "\n")
  preflight()
  cat("Session info written at the end of this log.\n")

  ## 10C, 10E and 11 write into results/10_published_signatures without creating
  ## it; make the expected output folders once, so a fresh checkout runs.
  for (d in c("results", "results/01_paired", "results/02_survival", "results/03_miR135b",
              "results/04_lncRNA_rescreen", "results/05_validation", "results/06_meta_screen",
              "results/08_final_selection", "results/10_published_signatures")) {
    dir.create(file.path(PROJECT_ROOT, d), recursive = TRUE, showWarnings = FALSE)
  }

  results <- list()
  for (i in seq_len(nrow(steps))) {
    res <- run_step(steps$id[i], steps$file[i])
    results[[length(results) + 1]] <- res
    if (!res$ok[1] && !opt$keep_going) {
      cat("\nStopping: step ", steps$id[i], " failed. Re-run the same command ",
          "after fixing it (use --from=", steps$id[i], " to resume).\n", sep = "")
      print(do.call(rbind, results))
      cat("\nLog file:", log_file, "\n")
      stop("pipeline stopped at step ", steps$id[i])
    }
  }

  if (add_review_pass) {
    cat("\n", strrep("-", 78), "\nManual-review loop: 10c_manual_review*.csv found; ",
        "re-running 10B -> 10C so that the corrections enter the scoring.\n", sep = "")
    for (id in c("10B", "10C")) {
      res <- run_step(id, STEPS$file[STEPS$id == id])
      results[[length(results) + 1]] <- res
      if (!res$ok[1] && !opt$keep_going) stop("review pass failed at step ", id)
    }
  }

  cat("\n", strrep("=", 78), "\nSUMMARY\n", sep = "")
  tab <- do.call(rbind, results)
  tab$status <- ifelse(tab$ok, "OK", "FAILED")
  print(tab[, c("id", "status", "minutes")], row.names = FALSE)
  cat(sprintf("Total: %.1f min\n", sum(tab$minutes)))
  cat("Outputs are under results/ in", PROJECT_ROOT, "\n")
  cat("\n--- sessionInfo() ---\n")
  print(sessionInfo())
  cat("\nFinished:", format(Sys.time(), "%H:%M:%S"), "\n")
  invisible(tab)
}

status <- tryCatch({ main(commandArgs(trailingOnly = TRUE)); 0L },
                   error = function(e) {
                     message("run_all.R failed: ", conditionMessage(e))
                     1L
                   })
quit(status = status)