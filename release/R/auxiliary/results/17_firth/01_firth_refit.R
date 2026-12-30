
suppressPackageStartupMessages(library(data.table))
setwd("/Users/apple/Desktop/DSH/MHENCR"); out <- "results/17_firth"
dir.create(out, showWarnings=FALSE, recursive=TRUE)
for (p in c("logistf","brglm2","sandwich")) cat(p, ":", requireNamespace(p, quietly=TRUE), "\n")
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
S[, testable := testable %in% TRUE][, repl := replicates_externally %in% TRUE]
S[, ext := external %in% TRUE][, nm := as.numeric(n_members)]
d <- S[testable == TRUE]
cat("\ntestable:", nrow(d), "| exposed:", sum(d$ext), "| replicated:", sum(d$repl), "\n")
cat("sparse cells: exposed & NOT replicated =", sum(d$ext & !d$repl), "| unexposed & replicated =", sum(!d$ext & d$repl), "\n")
cat("n_members range:", range(d$nm, na.rm=TRUE), "| events per covariate:\n")
cat("  EPV for 3-parameter model =", sum(d$repl)/3, "\n")

m0 <- glm(repl ~ ext + nm, data=d, family=binomial)
cat("\n--- ordinary logistic ---\n"); print(summary(m0)$coefficients)
cat("max |coefficient| =", round(max(abs(coef(m0))),2), "(separation if > ~10)\n")

if (requireNamespace("logistf", quietly=TRUE)) {
  mf <- logistf(repl ~ ext + nm, data=d)
  cat("\n--- Firth penalised (logistf) ---\n")
  print(data.frame(term=names(coef(mf)), OR=round(exp(coef(mf)),2),
                   lo=round(exp(mf$ci.lower),2), hi=round(exp(mf$ci.upper),2), p=round(mf$prob,4)))
  cat("penalised log-likelihood ratio p for ext:", round(mf$prob[2],4), "\n")
}
if (requireNamespace("brglm2", quietly=TRUE)) {
  mb <- brglm2::brglm_fit(repl ~ ext + nm, data=d, family=binomial)
  cat("\n--- Firth (brglm2) ---\n")
  s <- summary(mb)$coefficients
  print(data.frame(term=rownames(s), OR=round(exp(s[,1]),2), se=round(s[,2],3), p=round(s[,4],4)))
}
# crude difference with bootstrap
set.seed(2026); B <- 5000; d <- d[!is.na(d$ext)]
obs <- 100*(mean(d$repl[d$ext]) - mean(d$repl[!d$ext]))
bs <- replicate(B, { i <- sample(nrow(d), replace=TRUE); dd <- d[i]
  if (sum(dd$ext)==0 || sum(!dd$ext)==0) return(NA_real_)
  100*(mean(dd$repl[dd$ext]) - mean(dd$repl[!dd$ext])) })
cat(sprintf("\ncrude difference: %.1f pp (95%% bootstrap CI %.1f to %.1f)\n", obs, quantile(bs,.025,na.rm=TRUE), quantile(bs,.975,na.rm=TRUE)))
cat(sprintf("rates: %.1f%% vs %.1f%%\n", 100*mean(d$repl[d$ext]), 100*mean(d$repl[!d$ext])))
