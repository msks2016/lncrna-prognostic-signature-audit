###############################################################################
##  CODE RELEASE COPY - Paper 1 (re-test of published LUAD lncRNA signatures)
##  Pipeline step 11 of 14  |  execute via:  Rscript release/run_all.R
##  CANONICAL SOURCE: results/10_published_signatures/11_corrections_rerun.R
##  INPUTS  : se.rds; tumor table; CPTAC; 06 meta; 10b_signature_rescoring.csv;
##            10c_lncRNA_replication_three_rules.csv
##  OUTPUTS : results/10_published_signatures/11_corrected_random_benchmark.csv,
##            11_corrected_signature_benchmark.csv, 11_ruleA_corrected.csv,
##            11_external_only_meta.csv
##  CHANGED : this header and the PROJECT_ROOT path block only. No analysis
##            code, threshold or output filename was modified.
##  PATHS   : set PROJECT_ROOT (env var) or run from the repository root.
###############################################################################

## Script 11 (corrected, v2) - benchmark + rule A + external-only meta
suppressPackageStartupMessages({library(SummarizedExperiment); library(survival); library(data.table)})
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
setwd(PROJECT_ROOT)
out_dir <- "results/10_published_signatures"
set.seed(2026)
strip <- function(x) sub("\\..*$","",x)
zrow <- function(m){ mu <- rowMeans(m, na.rm=TRUE); s <- apply(m,1,sd,na.rm=TRUE)
  s[!is.finite(s)|s==0] <- NA; (m-mu)/s }
cox_fast <- function(time, event, x){
  d <- data.frame(t=time, e=event, x=x)
  d <- d[is.finite(d$t)&is.finite(d$e)&is.finite(d$x)&d$t>0,]
  if (nrow(d)<30 || sum(d$e)<10 || sd(d$x)==0) return(NA_real_)
  f <- coxph(Surv(t,e)~x, data=d)
  s <- summary(f)$coefficients
  if (!is.finite(s[1,3]) || s[1,3]>10) return(NA_real_)
  2*pnorm(-abs(s[1,1]/s[1,3]))
}
cox_beta <- function(time, event, x){
  d <- data.frame(t=time, e=event, x=x)
  d <- d[is.finite(d$t)&is.finite(d$e)&is.finite(d$x)&d$t>0,]
  if (nrow(d)<30 || sum(d$e)<10 || sd(d$x)==0) return(NA_real_)
  f <- coxph(Surv(t,e)~x, data=d); s <- summary(f)$coefficients
  s[1,1]
}
meta_fe2 <- function(b1,s1,b2,s2){
  b <- c(b1,b2); s <- c(s1,s2); ok <- is.finite(b)&is.finite(s)&s>0
  if (sum(ok)<2) return(c(beta=NA,se=NA,z=NA,p=NA))
  w <- 1/s[ok]^2; bf <- sum(w*b[ok])/sum(w); sf <- sqrt(1/sum(w))
  c(beta=bf, se=sf, z=bf/sf, p=2*pnorm(-abs(bf/sf)))
}

cat("== cohorts ==\n")
se <- readRDS("data/TCGA_LUAD_STAR_TP_NT_se.rds")
rd <- as.data.frame(rowData(se))
tum <- read.csv("data/TCGA_LUAD_tumor_clinical_expression.csv")
tpm <- assay(se,"tpm_unstrand")[, tum$col_index]
id36 <- strip(rownames(se)); nm36 <- as.character(rd$gene_name)
res6 <- fread("results/06_meta_screen/three_cohort_meta_all_lncRNAs.csv")
res6 <- as.data.frame(res6[!duplicated(res6$gene_name)])
e_ids <- strip(res6$gene_id)
Xt <- log2(as.matrix(tpm[match(e_ids,id36),,drop=FALSE])+1); rownames(Xt) <- e_ids
OS_t <- as.numeric(tum$OS_months); EV_t <- as.numeric(tum$OS)
keep_t <- is.finite(OS_t) & is.finite(EV_t) & OS_t>0
cat("TCGA usable:", sum(keep_t), "events:", sum(EV_t[keep_t]==1), "\n")

cptac <- readRDS("data/CPTAC_LUAD_STAR_tpm.rds"); cm <- cptac$meta
lg <- as.matrix(log2(cptac$tpm+1)); lg_ids <- strip(rownames(lg))
tum_f <- cm$sample_type=="Primary Tumor"; tum_f[is.na(tum_f)] <- FALSE
case_means <- function(ids){
  r <- match(ids, lg_ids); ok <- !is.na(r); grp <- cm$case[tum_f]
  sub <- lg[r[ok], tum_f, drop=FALSE]
  s <- rowsum(t(ifelse(is.na(sub),0,sub)), grp); n <- rowsum(t(1*!is.na(sub)), grp)
  out <- matrix(NA_real_, length(ids), nrow(s), dimnames=list(ids, rownames(s)))
  out[ok,] <- t(s/n); out
}
Xc <- case_means(e_ids); cases <- colnames(Xc)
clin <- readRDS("data/CPTAC3_clinical.rds"); mc <- match(cases, clin$submitter_id)
c_ev <- ifelse(tolower(clin$vital_status[mc])=="dead",1,ifelse(tolower(clin$vital_status[mc])=="alive",0,NA))
c_tt <- ifelse(c_ev==1, suppressWarnings(as.numeric(clin$days_to_death[mc])),
               suppressWarnings(as.numeric(clin$days_to_last_follow_up[mc])))/30.44

## GSE81089 from cached files, fixed field matching
sm <- readLines(gzfile("data/GEO/GSE81089_series_matrix.txt.gz"), warn=FALSE)
chars <- sm[startsWith(sm,"!Sample_characteristics_ch1")]
getch <- function(lab){
  for (cc in chars){
    v <- gsub('^"|"$','', strsplit(cc,"\t",fixed=TRUE)[[1]][-1])
    ok <- v=="" | startsWith(v, paste0(lab,":"))
    if (length(v)>1 && all(ok)){
      out <- trimws(substring(v, nchar(lab)+2)); out[v==""] <- NA_character_; return(out)
    }
  }
  NULL
}
uid <- getch("tumor (t) or normal (n)"); hist <- getch("histology")
dead <- getch("dead"); vs <- getch("vital date"); su <- getch("surgery date")
ex <- data.table::fread("data/GEO/GSE81089/GSE81089_FPKM_cufflinks.tsv.gz", data.table=FALSE)
gmat <- as.matrix(ex[, vapply(ex, is.numeric, logical(1))]); rownames(gmat) <- strip(as.character(ex[[1]]))
gmat <- log2(gmat+1); gmat <- gmat[!duplicated(rownames(gmat)),,drop=FALSE]
pd2 <- match(colnames(gmat), trimws(uid))
g_norm <- grepl("N$", trimws(uid[pd2]))
g_sel <- !g_norm & trimws(hist[pd2]) %in% "2"
g_ev <- suppressWarnings(as.numeric(dead[pd2]))[g_sel]
g_tt <- (as.numeric(as.Date(vs[pd2],format="%Y-%m-%d") - as.Date(su[pd2],format="%Y-%m-%d"))/30.44)[g_sel]
Xg <- matrix(NA_real_, length(e_ids), sum(g_sel), dimnames=list(e_ids,NULL))
okg <- e_ids %in% rownames(gmat); Xg[okg,] <- gmat[e_ids[okg], g_sel, drop=FALSE]
keep_g <- is.finite(g_ev) & is.finite(g_tt) & g_tt>0 & g_ev %in% c(0,1)
Xg <- Xg[, keep_g, drop=FALSE]; g_ev <- g_ev[keep_g]; g_tt <- g_tt[keep_g]
cat("TCGA", sum(keep_t), "| CPTAC", sum(is.finite(c_ev)&is.finite(c_tt)&c_tt>0),
    "| GEO", ncol(Xg), "events", sum(g_ev==1), "\n")

## pre-standardise once
Zt <- zrow(Xt[, keep_t]); Zc <- zrow(Xc); Zg <- zrow(Xg)
OSk <- OS_t[keep_t]; EVk <- EV_t[keep_t]
sgn <- setNames(sign(res6$TCGA_beta), e_ids); sgn[is.na(sgn)] <- 0
pool <- unique(e_ids[sgn!=0 & rowSums(!is.na(Xc))>=30 & rowSums(!is.na(Xg))>=30])
cat("pool:", length(pool), "\n")

resc <- fread("results/10_published_signatures/10b_signature_rescoring.csv")
sizes <- sort(unique(resc$n_measured[resc$testable %in% TRUE & resc$tier %in% c("high","medium")]))
sizes <- sizes[sizes>=2 & sizes<=nrow(Zt)/3]
cat("sizes:", paste(sizes,collapse=","), "\n")

## split half, stratified by event
set.seed(2026)
ev_idx <- which(EVk==1); cen_idx <- which(EVk!=1)
halfA <- c(sample(ev_idx, round(length(ev_idx)/2)), sample(cen_idx, round(length(cen_idx)/2)))
halfB <- setdiff(seq_along(OSk), halfA)
## out-of-sample signs from half A
sgA <- vapply(seq_len(nrow(Xt)), function(i) {
  b <- cox_beta(OSk[halfA], EVk[halfA], Xt[i, keep_t][halfA]); if (is.na(b)) 0 else sign(b)
}, numeric(1)); names(sgA) <- rownames(Xt)
OKA <- names(sgA)[sgA!=0]
cat("halfA n",length(halfA),"ev",sum(EVk[halfA]==1),"| halfB n",length(halfB),"ev",sum(EVk[halfB]==1),"| usable signs",length(OKA),"\n")

## half-A standardisation for half B
muA <- rowMeans(Xt[, keep_t][, halfA], na.rm=TRUE); sdA <- apply(Xt[, keep_t][, halfA], 1, sd, na.rm=TRUE)
ZB <- (Xt[, keep_t][, halfB, drop=FALSE] - muA)/sdA

N <- 1000
cat("running random benchmark (", length(sizes), "sizes x", N, ") ...\n")
out <- vector("list", length(sizes))
for (si in seq_along(sizes)) {
  k <- sizes[si]; eq <- sh <- exr <- numeric(N)
  for (r in seq_len(N)) {
    g <- sample(pool, k)
    eq[r] <- cox_fast(OSk, EVk, colMeans(Zt[g,,drop=FALSE]))
    gg <- intersect(g, OKA)
    sh[r] <- if (length(gg)>=2) cox_fast(OSk[halfB], EVk[halfB], colMeans(ZB[gg,,drop=FALSE]*sgA[gg])) else NA
    scC <- colMeans(Zc[g,,drop=FALSE]*sgn[g], na.rm=TRUE)
    scG <- colMeans(Zg[g,,drop=FALSE]*sgn[g], na.rm=TRUE)
    b1 <- cox_beta(c_tt,c_ev,scC); s1 <- { d<-data.frame(t=c_tt,e=c_ev,x=scC); d<-d[is.finite(d$t)&is.finite(d$e)&is.finite(d$x)&d$t>0,]; if(nrow(d)<30) NA else summary(coxph(Surv(t,e)~x,data=d))$coefficients[1,3] }
    b2 <- cox_beta(g_tt,g_ev,scG); s2 <- { d<-data.frame(t=g_tt,e=g_ev,x=scG); d<-d[is.finite(d$t)&is.finite(d$e)&is.finite(d$x)&d$t>0,]; if(nrow(d)<30) NA else summary(coxph(Surv(t,e)~x,data=d))$coefficients[1,3] }
    m <- meta_fe2(b1,s1,b2,s2)
    exr[r] <- !is.na(m[["p"]]) && m[["p"]]<0.05 && m[["beta"]]>0
  }
  out[[si]] <- data.frame(k=k,
    TCGA_equal = mean(eq<0.05, na.rm=TRUE),
    TCGA_splithalf = mean(sh<0.05, na.rm=TRUE),
    external_repl = mean(exr, na.rm=TRUE))
  cat("  k=",k," eq=",round(100*out[[si]]$TCGA_equal),"% sh=",round(100*out[[si]]$TCGA_splithalf),
      "% ext=",round(100*out[[si]]$external_repl),"%\n", sep="")
}
B <- do.call(rbind, out)
fwrite(B, file.path(out_dir,"11_corrected_random_benchmark.csv"))

## published signatures, in-sample vs split-half
sgnS <- setNames(res6$TCGA_beta[match(rownames(Xt), strip(res6$gene_id))], rownames(Xt))
sigl <- strsplit(resc$members, ";\\s*")
res6id <- setNames(strip(res6$gene_id), toupper(res6$gene_name))
sr <- list()
for (i in seq_len(nrow(resc))) {
  .s <- trimws(sigl[[i]])
  .m6 <- unique(unname(res6id[toupper(.s)])); .m6 <- .m6[!is.na(.m6)]
  if (length(.m6) < 2 || length(.m6)/as.numeric(resc$n_members[i]) < 0.6) next
  mem <- .m6
  ins <- cox_fast(OSk, EVk, colMeans(Zt[mem,,drop=FALSE]*sign(sgnS[mem])))
  gg <- intersect(mem, OKA)
  sh <- if (length(gg)>=1) cox_fast(OSk[halfB], EVk[halfB], colMeans(ZB[gg,,drop=FALSE]*sgA[gg])) else NA
  sr[[length(sr)+1]] <- data.frame(pmid=resc$pmid[i], k=length(.m6), in_sample_p=ins, split_half_p=sh)
}
SR <- do.call(rbind, sr)
fwrite(as.data.frame(SR), file.path(out_dir,"11_corrected_signature_benchmark.csv"))
cat("\npublished signatures:", nrow(SR),
    "| in-sample p<0.05:", round(100*mean(SR$in_sample_p<0.05,na.rm=TRUE),1),"%",
    "| split-half p<0.05:", round(100*mean(SR$split_half_p<0.05,na.rm=TRUE),1),"%\n")

## rule A corrected
R <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv")
R <- R[!is.na(id) & id!=""]
ruleA_stated <- R$replicated %in% TRUE
ruleA_10B <- R$rule_A_strict %in% TRUE
cat("\nRule A stated:", sum(ruleA_stated), "| implemented:", sum(ruleA_10B), "\n")
cat("dropped by unstated filter:", paste(R$lncRNA[ruleA_stated & !ruleA_10B], collapse=", "), "\n")
fix <- data.table(lncRNA=R$lncRNA, n_signatures=R$n_signatures, median_TPM=R$median_TPM,
                  meta_fdr=R$meta_fdr, meta_p=R$meta_p, TCGA_p=R$TCGA_p,
                  ruleA_stated=ruleA_stated, ruleA_10B=ruleA_10B)
fwrite(as.data.frame(fix), file.path(out_dir,"11_ruleA_corrected.csv"))

## external-only meta for all
se_of <- function(hr,p) abs(log(hr))/qnorm(1-p/2)
ehr <- numeric(nrow(R)); ep <- numeric(nrow(R))
for (i in seq_len(nrow(R))) {
  b <- c(log(R$CPTAC_HR[i]), log(R$GEO_HR[i]))
  s <- c(se_of(R$CPTAC_HR[i],R$CPTAC_p[i]), se_of(R$GEO_HR[i],R$GEO_p[i]))
  ok <- is.finite(b)&is.finite(s)&s>0
  if (sum(ok)<2) { ehr[i] <- NA; ep[i] <- NA; next }
  w <- 1/s[ok]^2; bf <- sum(w*b[ok])/sum(w); sf <- sqrt(1/sum(w))
  ehr[i] <- exp(bf); ep[i] <- 2*pnorm(-abs(bf/sf))
}
ext <- data.table(lncRNA=R$lncRNA, status_10B=R$status_10B, n_signatures=R$n_signatures,
                  TCGA_p=R$TCGA_p, CPTAC_p=R$CPTAC_p, GEO_p=R$GEO_p, meta_p=R$meta_p,
                  ext_only_HR=ehr, ext_only_p=ep,
                  ext_only_CI_lo=ehr*exp(-1.96*ifelse(ep>0,abs(log(ehr))/qnorm(1-pmin(ep,0.999)/2)*0,0)))
fwrite(as.data.frame(ext), file.path(out_dir,"11_external_only_meta.csv"))
cl <- ext[grepl("^6 ", status_10B)]
cat("clean 17: ext-only p<0.05 =", sum(cl$ext_only_p<0.05,na.rm=TRUE), "/", nrow(cl), "\n")
cat("rule A stated:", sum(ext$ext_only_p[ruleA_stated]<0.05,na.rm=TRUE), "/", sum(ruleA_stated), "\n")
cat("== DONE ==\n")
