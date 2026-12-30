
## 11b - finish what 11 could not: signature split-half benchmark, rule A, external-only meta
suppressPackageStartupMessages({library(SummarizedExperiment); library(survival); library(data.table)})
setwd("/Users/apple/Desktop/DSH/MHENCR"); out_dir <- "results/10_published_signatures"
strip <- function(x) sub("\\..*$","",x)
zrow <- function(m){ mu <- rowMeans(m,na.rm=TRUE); s <- apply(m,1,sd,na.rm=TRUE); s[!is.finite(s)|s==0] <- NA; (m-mu)/s }
cox_p <- function(time,event,x){ d<-data.frame(t=time,e=event,x=x); d<-d[is.finite(d$t)&is.finite(d$e)&is.finite(d$x)&d$t>0,]
  if(nrow(d)<30||sum(d$e)<10||sd(d$x)==0) return(NA_real_); s<-summary(coxph(Surv(t,e)~x,data=d))$coefficients
  if(!is.finite(s[1,3])||s[1,3]>10) return(NA_real_); 2*pnorm(-abs(s[1,1]/s[1,3])) }
cox_b <- function(time,event,x){ d<-data.frame(t=time,e=event,x=x); d<-d[is.finite(d$t)&is.finite(d$e)&is.finite(d$x)&d$t>0,]
  if(nrow(d)<30||sum(d$e)<10||sd(d$x)==0) return(NA_real_); summary(coxph(Surv(t,e)~x,data=d))$coefficients[1,1] }

se <- readRDS("data/TCGA_LUAD_STAR_TP_NT_se.rds")
rd <- as.data.frame(rowData(se)); tum <- read.csv("data/TCGA_LUAD_tumor_clinical_expression.csv")
tpm <- assay(se,"tpm_unstrand")[, tum$col_index]
id36 <- strip(rownames(se)); nm36 <- as.character(rd$gene_name)
res6 <- fread("results/06_meta_screen/three_cohort_meta_all_lncRNAs.csv"); res6 <- as.data.frame(res6[!duplicated(res6$gene_name)])
e_ids <- strip(res6$gene_id)
Xt <- log2(as.matrix(tpm[match(e_ids,id36),,drop=FALSE])+1); rownames(Xt) <- e_ids
OS <- as.numeric(tum$OS_months); EV <- as.numeric(tum$OS); keep <- is.finite(OS)&is.finite(EV)&OS>0
OS <- OS[keep]; EV <- EV[keep]; Xt <- Xt[,keep,drop=FALSE]

set.seed(2026)
ev_idx <- which(EV==1); cen_idx <- which(EV!=1)
halfA <- c(sample(ev_idx, round(length(ev_idx)/2)), sample(cen_idx, round(length(cen_idx)/2)))
halfB <- setdiff(seq_along(OS), halfA)
sgA <- vapply(seq_len(nrow(Xt)), function(i){ b<-cox_b(OS[halfA],EV[halfA],Xt[i,halfA]); if(is.na(b)) 0 else sign(b) }, numeric(1))
names(sgA) <- rownames(Xt); OKA <- names(sgA)[sgA!=0]
muA <- rowMeans(Xt[,halfA],na.rm=TRUE); sdA <- apply(Xt[,halfA],1,sd,na.rm=TRUE)
ZB <- (Xt[,halfB,drop=FALSE]-muA)/sdA; Zt <- zrow(Xt)
cat("halfA n",length(halfA),"halfB n",length(halfB),"signs",length(OKA),"\n")

## map names -> IDs, then signature benchmark
resc <- fread("results/10_published_signatures/10b_signature_rescoring.csv")
name2id <- setNames(res6$gene_id, res6$gene_name)
sgn <- setNames(sign(res6$TCGA_beta), e_ids); names(sgn) <- e_ids
sigl <- strsplit(resc$members, ";\\s*")
sr <- list()
for (i in seq_len(nrow(resc))) {
  nm <- trimws(sigl[[i]]); ids <- strip(unname(name2id[nm])); ids <- ids[!is.na(ids)]
  mem <- intersect(ids, rownames(Zt))
  if (length(mem)<2 || length(mem)/resc$n_members[i] < 0.6) next
  ins <- cox_p(OS, EV, colMeans(Zt[mem,,drop=FALSE]*sign(sgn[mem])))
  gg <- intersect(mem, OKA)
  sh <- if (length(gg)>=2) cox_p(OS[halfB], EV[halfB], colMeans(ZB[gg,,drop=FALSE]*sgA[gg])) else NA
  sr[[length(sr)+1]] <- data.frame(pmid=resc$pmid[i], k=length(mem), in_sample_p=ins, split_half_p=sh)
}
SR <- do.call(rbind, sr)
fwrite(SR, file.path(out_dir,"11_corrected_signature_benchmark.csv"))
cat("signatures evaluated:", nrow(SR), "\n")
cat("in-sample p<0.05:", round(100*mean(SR$in_sample_p<0.05,na.rm=TRUE),1), "%\n")
cat("split-half p<0.05:", round(100*mean(SR$split_half_p<0.05,na.rm=TRUE),1), "%\n")
cat("split-half p<0.05 among in-sample-significant:", round(100*mean(SR$split_half_p[SR$in_sample_p<0.05]<0.05,na.rm=TRUE),1),"%\n")

## rule A corrected
R <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv"); R <- R[!is.na(id)&id!=""]
st <- R$replicated %in% TRUE; im <- R$rule_A_strict %in% TRUE
cat("\nRule A stated:", sum(st), "| implemented:", sum(im), "\n")
cat("dropped:", paste(R$lncRNA[st & !im], collapse=", "), "\n")
fwrite(data.table(lncRNA=R$lncRNA, n_signatures=R$n_signatures, median_TPM=R$median_TPM,
  meta_fdr=R$meta_fdr, meta_p=R$meta_p, TCGA_p=R$TCGA_p, ruleA_stated=st, ruleA_10B=im),
  file.path(out_dir,"11_ruleA_corrected.csv"))

## external-only meta
se_of <- function(hr,p) abs(log(hr))/qnorm(1-p/2)
ehr <- ep <- rep(NA_real_, nrow(R))
for (i in seq_len(nrow(R))) {
  b <- c(log(R$CPTAC_HR[i]), log(R$GEO_HR[i])); s <- c(se_of(R$CPTAC_HR[i],R$CPTAC_p[i]), se_of(R$GEO_HR[i],R$GEO_p[i]))
  ok <- is.finite(b)&is.finite(s)&s>0; if(sum(ok)<2) next
  w <- 1/s[ok]^2; bf <- sum(w*b[ok])/sum(w); sf <- sqrt(1/sum(w)); ehr[i] <- exp(bf); ep[i] <- 2*pnorm(-abs(bf/sf))
}
ext <- data.table(lncRNA=R$lncRNA, status_10B=R$status_10B, n_signatures=R$n_signatures,
  TCGA_HR=R$TCGA_HR, TCGA_p=R$TCGA_p, CPTAC_p=R$CPTAC_p, GEO_p=R$GEO_p, meta_p=R$meta_p,
  ext_only_HR=ehr, ext_only_p=ep)
fwrite(ext, file.path(out_dir,"11_external_only_meta.csv"))
cl <- ext[grepl("^6 ",status_10B)]
cat("clean 17 with external-only p<0.05:", sum(cl$ext_only_p<0.05,na.rm=TRUE),"/",nrow(cl),"\n")
cat("clean 17 with any external cohort p<0.05:", sum(pmin(R$CPTAC_p,R$GEO_p,na.rm=TRUE)[grepl("^6 ",R$status_10B)]<0.05,na.rm=TRUE),"/",nrow(cl),"\n")
print(cl[order(ext_only_p), .(lncRNA, n_signatures, TCGA_p=round(TCGA_p,4), CPTAC_p=round(CPTAC_p,3), GEO_p=round(GEO_p,3), ext_HR=round(ext_only_HR,3), ext_p=signif(ext_only_p,3))])
cat("\n== DONE ==\n")
