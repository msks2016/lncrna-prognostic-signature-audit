
suppressPackageStartupMessages({library(data.table); library(survival)})
setwd("/Users/apple/Desktop/DSH/MHENCR")
out <- "results/12_extra_cohorts"; dir.create(out, showWarnings=FALSE, recursive=TRUE)

map0 <- fread("/tmp/mh/gpl570_map.tsv", header=FALSE, sep="\t", quote="", fill=TRUE)
setnames(map0, c("ID","sym"))
map0 <- map0[!is.na(sym) & sym != "" & sym != "---"]
map <- unique(map0[, .(ID, sym = trimws(unlist(strsplit(sym, "///", fixed = TRUE))))])
setkey(map, ID)
Rpub <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv"); Rpub <- Rpub[!is.na(id) & id != ""]
cat("probe map:", uniqueN(map$ID), "probes;", uniqueN(map$sym), "symbols\n")

read_geo <- function(path) {
  tmp <- tempfile(fileext = ".tsv")
  system(paste0("gzip -dc ", path,
    " | sed -n '/series_matrix_table_begin/,$p' | sed '1d' | sed '/series_matrix_table_end/,$d' > ", tmp))
  d <- fread(tmp, sep = "\t", header = TRUE, quote = "", showProgress = FALSE)
  unlink(tmp)
  setnames(d, 1, "ID"); d[, ID := gsub('"', "", ID)]; d <- d[!grepl("^!", ID)]
  ch <- system(paste0("gzip -dc ", path, " | grep '^!Sample_characteristics_ch1'"), intern = TRUE)
  list(expr = d, chars = ch)
}
miss <- function(x) is.na(x) | x == "" | toupper(x) %in% c("NA","N/A","NOT KNOWN","NOT REPORTED")
getlab <- function(chars, lab) {
  for (cc in chars) {
    v <- trimws(gsub('^"|"$', "", strsplit(cc, "\t", fixed = TRUE)[[1]][-1]))
    ok <- miss(v) | startsWith(v, paste0(lab, ":"))
    if (length(v) > 1 && all(ok)) { o <- trimws(substring(v, nchar(lab) + 2)); o[miss(v)] <- NA; return(o) }
  }
  NULL
}
num <- function(x) suppressWarnings(as.numeric(gsub("[^0-9.eE+-]", "", x)))

cohorts <- list(
  list(id="GSE31210", f="/tmp/mh/GSE31210_sm.txt.gz", time="days before death/censor", ev="death", sc=1/30.44, tumour="primary lung tumor"),
  list(id="GSE50081", f="/tmp/mh/GSE50081_sm.txt.gz", time="survival time", ev="status", sc=12, tumour=NULL),
  list(id="GSE30219", f="/tmp/mh/GSE30219_sm.txt.gz", time="follow-up time (months)", ev="status", sc=1, tumour="lung tumour"),
  list(id="GSE37745", f="/tmp/mh/GSE37745_sm.txt.gz", time="days to determined death status", ev="dead", sc=1/30.44, tumour=NULL))

res <- list()
for (co in cohorts) {
  cat("\n=====", co$id, "=====\n")
  g <- tryCatch(read_geo(co$f), error = function(e) { cat("  read error:", conditionMessage(e), "\n"); NULL })
  if (is.null(g)) next
  ex <- g$expr; samples <- setdiff(names(ex), "ID")
  cat("  samples:", length(samples), " probes:", nrow(ex), "\n")
  tt <- getlab(g$chars, co$time); ev <- getlab(g$chars, co$ev); ts <- getlab(g$chars, "tissue")
  cat("  labels: time", !is.null(tt), " event", !is.null(ev), " tissue", !is.null(ts), "\n")
  if (is.null(tt) || is.null(ev)) { cat("  -> no survival labels, skipped\n"); next }
  d <- data.table(sample = samples)
  d[, t := num(tt[seq_len(.N)]) * co$sc]
  v <- tolower(ev[seq_len(nrow(d))])
  d[, e := fifelse(v %in% c("dead","deceased","yes","y","1","event"), 1,
                   fifelse(v %in% c("alive","no","n","0","censor","censored"), 0, NA_real_))]
  if (!is.null(ts) && !is.null(co$tumour)) d <- d[sample %in% samples[seq_along(ts)][trimws(ts) == co$tumour]]
  d <- d[is.finite(t) & is.finite(e) & t > 0]
  cat("  usable:", nrow(d), " events:", sum(d$e == 1), "\n")
  if (nrow(d) < 40) next
  M <- as.matrix(ex[, ..samples]); rownames(M) <- ex$ID
  cat("  probe overlap with map:", sum(rownames(M) %in% map$ID), "\n")
  if (max(M, na.rm = TRUE) > 50) M <- log2(M + 1)
  mm <- map[ID %in% rownames(M)]; mm <- mm[!duplicated(paste(ID, sym))]
  Ms <- M[mm$ID, d$sample, drop = FALSE]
  mm[, mu := rowMeans(Ms, na.rm = TRUE)]
  best <- mm[order(-mu)][, .SD[1], by = sym]
  E <- Ms[best$ID, , drop = FALSE]; rownames(E) <- best$sym
  E <- E[complete.cases(E), , drop = FALSE]
  keep <- rownames(E) %in% toupper(trimws(Rpub$lncRNA))
  E <- E[keep, , drop = FALSE]
  cat("  symbols measured:", nrow(E), "(restricted to the published lncRNAs)\n")
  b <- p <- rep(NA_real_, nrow(E))
  for (i in seq_len(nrow(E))) {
    x <- as.numeric(E[i, ]); if (!is.finite(sd(x)) || sd(x) == 0) next
    dd <- data.frame(t = d$t, e = d$e, x = as.numeric(scale(x)))
    s <- tryCatch(summary(coxph(Surv(t, e) ~ x, data = dd))$coefficients, error = function(e) NULL)
    if (!is.null(s)) { b[i] <- s[1, 1]; p[i] <- s[1, 5] }
  }
  res[[length(res) + 1]] <- data.table(cohort = co$id, lncRNA = rownames(E), beta = b, p = p,
                                       n = nrow(d), events = sum(d$e == 1))
  rm(ex, M, Ms, E); gc()
}
A <- rbindlist(res)
R <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv"); R <- R[!is.na(id) & id != ""]
A <- merge(A, R[, .(lncRNA, TCGA_HR, meta_p, rule_A_strict, status_10B)], by = "lncRNA", all.x = TRUE)
A[, tcga_dir := sign(log(TCGA_HR))]
A[, same_dir := !is.na(beta) & !is.na(tcga_dir) & sign(beta) == tcga_dir]
A[, nominal_repl := !is.na(p) & p < 0.05 & same_dir]
fwrite(A, file.path(out, "12_extra_cohort_results.csv"))
cat("\n== summary by cohort ==\n")
print(A[, .(measured = .N, replicated = sum(nominal_repl, na.rm = TRUE),
            pct = round(100 * mean(nominal_repl, na.rm = TRUE), 1), n = n[1], events = events[1]), by = cohort])
cat("\nRule A lncRNAs:\n")
print(A[rule_A_strict %in% TRUE, .(measured = .N, replicated = sum(nominal_repl, na.rm = TRUE),
                                   pct = round(100*mean(nominal_repl,na.rm=TRUE),1)), by = cohort])
cat("\n== DONE ==\n")
