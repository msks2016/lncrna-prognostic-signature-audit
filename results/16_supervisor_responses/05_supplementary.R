
suppressPackageStartupMessages({library(data.table)})
setwd("/Users/apple/Desktop/DSH/MHENCR")
# S15: adjudication sensitivity (already computed)
s15 <- fread("results/15_adjudication/adjudication_sensitivity_summary.csv")
fwrite(s15, "supplementary/S15_adjudication_sensitivity.csv")

# S16: member-list provenance
s16 <- fread("results/16_supervisor_responses/TableS16_memberlist_sensitivity.csv")
fwrite(s16, "supplementary/S16_member_list_provenance.csv")

# S17: clustered confidence intervals
ci <- fread("results/16_supervisor_responses/clustered_CIs.csv")
sc <- fread("results/16_supervisor_responses/signature_level_CIs.csv")
s17 <- rbind(
  ci[, .(level = "use (lncRNA x signature)", metric, estimate = round(point, 1),
         n = n, ci_naive = sprintf("%.1f-%.1f", naive_lo, naive_hi),
         ci_clustered = sprintf("%.1f-%.1f", cluster_lo, cluster_hi),
         design_effect = round(deff, 2))],
  sc[, .(level = "signature", metric, estimate = round(point, 1), n = n,
         ci_naive = sprintf("%.1f-%.1f", lo, hi), ci_clustered = "see methods",
         design_effect = NA_real_)])
fwrite(s17, "supplementary/S17_clustered_confidence_intervals.csv")
cat("S15/S16/S17 written\n")
print(s15); print(s16)
