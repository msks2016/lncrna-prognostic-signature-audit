
.libPaths(c("/Users/apple/Desktop/DSH/MHENCR/Rlibs", .libPaths()))
suppressPackageStartupMessages({library(data.table); library(logistf)})
setwd("/Users/apple/Desktop/DSH/MHENCR"); out <- "results/17_firth"

firth_tab <- function(a, b, c, d, label) {
  # cells: exposed/repl, exposed/no, unexposed/repl, unexposed/no
  df <- data.frame(y = c(rep(1,a), rep(0,b), rep(1,c), rep(0,d)),
                   x = c(rep(1,a+b), rep(0,c+d)))
  m <- logistf(y ~ x, data = df)
  cat(sprintf("%-42s OR %.2f (%.2f-%.2f), p = %.4f   [crude %.1f%% vs %.1f%%]\n",
      label, exp(coef(m)[2]), exp(m$ci.lower[2]), exp(m$ci.upper[2]), m$prob[2],
      100*a/(a+b), 100*c/(c+d)))
  data.table(label=label, OR=exp(coef(m)[2]), lo=exp(m$ci.lower[2]), hi=exp(m$ci.upper[2]),
             p=m$prob[2], rate_exposed=100*a/(a+b), rate_unexposed=100*c/(c+d))
}
res <- rbind(
  firth_tab(18, 1, 23, 17, "Main, strict public-LUAD definition (n=59)"),
  firth_tab(46, 12, 86, 68, "S1, strict public-LUAD definition (n=212)"),
  firth_tab(18, 2, 25, 16, "Main, text-mined any-external flag (n=61)"))

# adjusted model on the text-mined definition (estimable without penalisation check)
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
S[, testable := testable %in% TRUE][, repl := replicates_externally %in% TRUE]
S[, ext := external %in% TRUE][, nm := as.numeric(n_members)]
d <- S[testable == TRUE]
m <- logistf(repl ~ ext + nm, data = d)
cat(sprintf("\nMain, text-mined, Firth adjusted for size: OR %.2f (%.2f-%.2f), p = %.4f\n",
    exp(coef(m)[2]), exp(m$ci.lower[2]), exp(m$ci.upper[2]), m$prob[2]))
cat(sprintf("  size term per member: OR %.3f, p = %.3f\n", exp(coef(m)[3]), m$prob[3]))

# crude rate difference with bootstrap (what to headline until definitions are fixed)
set.seed(2026); B <- 5000
boot_ci <- function(lab, n1, s1, n0, s0) {
  bs <- replicate(B, { a <- rbinom(1, n1, s1/n1); b <- rbinom(1, n0, s0/n0); 100*(a/n1 - b/n0) })
  obs <- 100*(s1/n1 - s0/n0)
  cat(sprintf("%-42s diff %.1f pp (%.1f to %.1f)\n", lab, obs, quantile(bs,.025), quantile(bs,.975)))
  data.table(label=lab, diff_pp=obs, lo=quantile(bs,.025), hi=quantile(bs,.975))
}
cr <- rbind(
  boot_ci("Main strict (19 vs 40)", 19, 18, 40, 23),
  boot_ci("S1 strict (58 vs 154)", 58, 46, 154, 86),
  boot_ci("Main text-mined (20 vs 41)", 20, 18, 41, 25))
fwrite(res, file.path(out,"firth_estimates.csv")); fwrite(cr, file.path(out,"crude_differences.csv"))
