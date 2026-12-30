# Supplementary Table S32. Model specifications and reproducibility details

This file documents the models whose estimates appear in Supplementary Table S31 and in Fig. 5 and Table 5.

## 1. Inclusion in a published signature versus replication

- Universe: the 1175 lncRNAs with a TCGA-LUAD association meeting the significance filter used throughout (TCGA p < 0.05) and an external test statistic.
- Outcome: replication, defined as the same-direction association with overall survival in the external cohorts (Supplementary Table S3).
- Exposure: ever included in at least one published signature (yes/no).
- Crude estimate: Fisher exact test on the 2x2 table (published 96/434 replicated, 22.1%; never published 107/741, 14.4%); two-sided p = 0.0010; OR 1.68 (95% CI 1.22-2.31).
- Adjusted estimate: logistic regression (R glm, binomial) of replication on published status, the absolute TCGA effect size |z| = |beta/se|, and log2(median TPM + 0.01); adjusted OR for published status 1.19 (95% CI 0.85-1.67), p = 0.31.
- Software: R 4.6.1; script results/10_published_signatures/10D_background_and_matched_null.R (output 10d_published_given_TCGA_significance.csv).

## 2. Prior external validation versus replication

- Universe: the 61 signatures testable in all three cohorts (Supplementary Table S2); outcome as above.
- Exposure: prior external validation, scored under three inclusion rules (Supplementary Table S5): Main strict public-LUAD (n = 59), S1 strict public-LUAD (n = 212), and Main text-mined any-external flag (n = 61).
- Method: Firth penalised logistic regression (R package logistf; Firth, 1993), unadjusted, because the Main strict and text-mined tables were quasi-separated; a further fit adjusted for signature size (n_members) is reported for the text-mined exposure.
- Cluster bootstrap: signatures resampled by paper (400 replicates, seed 2026), refitting logistf; 2.5th-97.5th percentiles 1.45-31.61; the lower confidence bound exceeded 1 in 62.5% of fits. Signatures loaded on two shared-lncRNA components (largest component 60 of 61 signatures).
- Model-free contrast: risk difference (prior validation minus none) with 5000-resample bootstrap confidence intervals (Main strict 37.2 pp, 18.9-55.0; S1 strict 23.5 pp, 9.7-36.2; text-mined 29.0 pp, 6.9-48.7).
- Software: R 4.6.1, logistf; scripts results/17_firth/02_firth_models.R and 06_cluster_firth.R.

## 3. Reporting score versus replication

- Six-item score (0-6; Supplementary Table S14); logistic regression of replication on score among the 61 testable signatures, crude and adjusted for signature size; Spearman rank correlation; Cronbach alpha for internal consistency (Supplementary Tables S22, S29; Results 3.4).
