
suppressPackageStartupMessages(library(data.table))
S <- fread("supplementary/S14_reporting_appraisal_scored.csv", colClasses="character")
S[, testable := testable %in% TRUE]
S[, repl := replicates_externally %in% TRUE]
S[, score := as.numeric(rob_score_0_6)]
S[, nm := as.numeric(n_members)]
T <- S[testable == TRUE]
T[, repl_num := as.numeric(repl)]

m <- glm(repl ~ score, data=T, family=binomial)
co <- summary(m)$coefficients
m2 <- glm(repl ~ score + nm, data=T, family=binomial)
c2 <- summary(m2)$coefficients
ct <- cor.test(T$score, T$repl_num, method="spearman", exact=FALSE)

cat("testable:", nrow(T), "| replicating:", sum(T$repl), sprintf("(%.1f%%)", 100*mean(T$repl)), "\n")
cat("crude OR per point:", sprintf("%.2f (%.2f-%.2f)", exp(co[2,1]), exp(co[2,1]-1.96*co[2,2]), exp(co[2,1]+1.96*co[2,2])), "p =", signif(co[2,4],3), "\n")
cat("adjusted for size:", sprintf("%.2f (%.2f-%.2f)", exp(c2[2,1]), exp(c2[2,1]-1.96*c2[2,2]), exp(c2[2,1]+1.96*c2[2,2])), "p =", signif(c2[2,4],3), "\n")
cat("spearman rho:", round(ct$estimate,3), "p =", signif(ct$p.value,3), "\n")

# member-list reporting (I1) vs replication
T[, I1b := tolower(trimws(I1)) %in% c("yes")]
print(table(I1 = T$I1b, repl = T$repl))
if (length(unique(T$I1b)) == 2) print(fisher.test(table(T$I1b, T$repl)))

out <- data.table(term=c("score_per_point_crude","score_per_point_adj_size","spearman_rho"),
                  est=c(exp(co[2,1]), exp(c2[2,1]), ct$estimate),
                  lo=c(exp(co[2,1]-1.96*co[2,2]), exp(c2[2,1]-1.96*c2[2,2]), NA),
                  hi=c(exp(co[2,1]+1.96*co[2,2]), exp(c2[2,1]+1.96*c2[2,2]), NA),
                  p=c(co[2,4], c2[2,4], ct$p.value))
fwrite(out, "results/19_publication_analyses/02_reporting_vs_replication.csv")
cat("saved\n")
