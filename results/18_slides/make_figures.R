
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
setwd("/Users/apple/Desktop/DSH/MHENCR")
out <- "results/18_slides"; dir.create(out, showWarnings=FALSE, recursive=TRUE)
theme_slide <- function(base=16) theme_minimal(base_size=base) +
  theme(plot.title=element_blank(),
        plot.subtitle=element_blank(),
        axis.title=element_text(size=base-1), axis.text=element_text(size=base-2),
        panel.grid.minor=element_blank(), panel.grid.major.x=element_blank(),
        plot.margin=margin(10,20,10,10))
save_fig <- function(p, name, w=10, h=6) {
  ggsave(file.path(out, paste0(name,".png")), p, width=w, height=h, dpi=220, bg="white")
  quartz(type="pdf", file=file.path(out, paste0(name,".pdf")), width=w, height=h)
  print(p); dev.off()
}
BLUE <- "#1F4E79"; RED <- "#C00000"; GREY <- "#8C8C8C"; ORANGE <- "#C55A11"; GREEN <- "#2E7D32"

## 1. signatures per year
A <- fread("results/10_published_signatures/10a_curation_sheet.csv", colClasses="character")
S <- fread("results/10_published_signatures/10b_signature_rescoring.csv", colClasses="character")
y <- merge(S[, .(pmid)], A[, .(pmid, year)], by="pmid", all.x=TRUE)
y[, yr := as.integer(substr(year,1,4))]
d1 <- y[!is.na(yr) & yr>=2010, .N, by=yr][order(yr)]
p1 <- ggplot(d1, aes(yr, N)) + geom_col(fill=BLUE, width=0.75) +
  labs(title="Published LUAD lncRNA prognostic signatures, by year",
       subtitle=sprintf("%d signatures in the audit; none independently re-tested for measurability", sum(d1$N)),
       x=NULL, y="Signatures") + theme_slide() + scale_x_continuous(breaks=seq(2010,2026,2))
save_fig(p1, "fig1_signatures_by_year", 11, 5.6)

## 2. PRISMA flow
box <- data.frame(xmin=c(3.2,3.2,3.2,3.2), xmax=c(6.8,6.8,6.8,6.8),
                  ymin=c(8.2,6.0,4.0,2.0), ymax=c(9.2,7.0,5.0,3.0),
                  lab=c("1,079 records identified\nPubMed 319 | Scopus 376 | WoS 384",
                        "429 full texts assessed",
                        "243 signatures included\n(242 analysable)",
                        "912 lncRNAs\n2,105 lncRNA-signature uses"))
p2 <- ggplot() +
  geom_rect(data=box, aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax), fill="#EAF1F8", colour=BLUE, linewidth=1) +
  geom_text(data=box, aes(x=(xmin+xmax)/2, y=(ymin+ymax)/2, label=lab), size=4.6, lineheight=0.95) +
  annotate("segment", x=5, xend=5, y=8.2, yend=7.0, arrow=arrow(length=unit(0.18,"cm")), colour="grey30") +
  annotate("segment", x=5, xend=5, y=6.0, yend=5.0, arrow=arrow(length=unit(0.18,"cm")), colour="grey30") +
  annotate("segment", x=5, xend=5, y=4.0, yend=3.0, arrow=arrow(length=unit(0.18,"cm")), colour="grey30") +
  annotate("text", x=6.9, y=7.6, label="3 duplicates removed \u2192 1,076 screened", hjust=0, size=3.8, colour="grey35") +
  annotate("text", x=6.9, y=6.5, label="647 excluded\n(out of scope, no signature,\nno survival data)", hjust=0, size=3.8, colour="grey35") +
  annotate("text", x=6.9, y=4.5, label="186 excluded\n(7 never retrieved;\n179 screened out)", hjust=0, size=3.8, colour="grey35") +
  coord_cartesian(xlim=c(2.5,8.6), ylim=c(1.5,9.6), clip="off") +
  theme_void()
save_fig(p2, "fig2_prisma", 11, 6.2)

## 3. TPM distribution
u <- fread("results/16_supervisor_responses/uses_with_source_and_status.csv")
P <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv")
u <- merge(u, P[, .(lncRNA, median_TPM)], by="lncRNA", all.x=TRUE)
u <- u[is.finite(median_TPM)]
u[, tpm_plot := pmax(median_TPM, 0.01)]
p3 <- ggplot(u, aes(tpm_plot)) +
  geom_histogram(bins=60, fill=BLUE, colour="white", linewidth=0.2) +
  geom_vline(xintercept=1, linetype="dashed", colour=RED, linewidth=1) +
  annotate("text", x=1.15, y=Inf, vjust=1.6, hjust=0, label="1 TPM", colour=RED, size=4.6) +
  annotate("label", x=0.05, y=150, label="58.8% of uses\nbelow 1 TPM", colour=RED, size=4.6, fill="white", label.size=0.3) +
  scale_x_log10(breaks=c(0.01,0.1,1,10,100), labels=c("0.01","0.1","1","10","100")) +
  labs(title="Where the published member transcripts actually sit",
       subtitle="Each of the 2,105 lncRNA-signature uses, by its median expression in TCGA-LUAD",
       x="Median TPM in TCGA-LUAD (log scale)", y="lncRNA-signature uses") + theme_slide()
save_fig(p3, "fig3_tpm_distribution", 11, 6)

## 4. thresholds
th <- data.frame(t=c("<0.1","<0.5","<1","<5"), v=c(19.2,44.1,58.7,94.3),
                 lo=c(16.7,40.1,54.3,92.7), hi=c(21.9,48.3,63.3,96.2), col=c("x","x","x","x"))
th$t <- factor(th$t, levels=th$t)
th$col <- ifelse(th$v==58.7, "primary", "other")
p4 <- ggplot(th, aes(t, v, fill=col)) + geom_col(width=0.68) +
  geom_errorbar(aes(ymin=lo, ymax=hi), width=0.15, colour="grey25") +
  geom_text(aes(label=sprintf("%.1f%%", v)), vjust=-0.5, size=5, fontface="bold") +
  scale_fill_manual(values=c(primary=RED, other=BLUE), guide="none") +
  labs(title="The conclusion does not depend on the cutoff",
       subtitle="Share of uses on a transcript below each threshold (95% clustered CI)",
       x="Threshold", y="Uses below threshold (%)") + theme_slide() + ylim(0,105)
save_fig(p4, "fig4_thresholds", 10, 5.6)

## 5. benchmark
b <- data.frame(panel=c("Original benchmark\n(direction fitted in TCGA,\ntested in TCGA - circular)","Corrected benchmark\n(direction estimated\nout-of-sample)"),
                random=c(85,14.0), sig=c(94.4,94.4))
b$panel <- factor(b$panel, levels=b$panel)
bb <- data.frame(panel=rep(b$panel,2), who=factor(rep(c("Random sets","Published signatures"), each=2), levels=c("Random sets","Published signatures")),
                 v=c(85,14.0,94.4,94.4))
p5 <- ggplot(bb, aes(panel, v, fill=who)) + geom_col(position="dodge", width=0.62) +
  geom_text(aes(label=sprintf("%.0f%%", v)), position=position_dodge(width=0.62), vjust=-0.5, size=5, fontface="bold") +
  scale_fill_manual(values=c("Random sets"=GREY, "Published signatures"=BLUE), name=NULL) +
  annotate("text", x=1, y=40, label="73-94%", size=5, colour="grey25") +
  labs(title="The benchmark had to be rebuilt before it could be trusted",
       subtitle="Prognostic in TCGA: random lncRNA sets versus published signatures",
       x=NULL, y="Replicating in TCGA (%)") + theme_slide() + ylim(0,105) +
  theme(legend.position="top")
save_fig(p5, "fig5_benchmark", 11, 5.8)

## 6. what survives
sv <- data.frame(m=c("Testable in all\nthree cohorts","Exceed the 95th\npercentile of random sets"),
                 v=c(25.2,27.9), lo=c(20.2,18.2), hi=c(31.0,40.2), lab=c("61 of 242","17 of 61"))
sv$m <- factor(sv$m, levels=sv$m)
p6 <- ggplot(sv, aes(m, v)) + geom_col(fill=BLUE, width=0.55) +
  geom_errorbar(aes(ymin=lo, ymax=hi), width=0.12, colour="grey25", linewidth=0.9) +
  geom_text(aes(y=hi+2.5, label=sprintf("%.1f%%\n(%s)", v, lab)), vjust=0, size=5, lineheight=0.9) +
  labs(title="What the literature actually delivers", subtitle="95% confidence intervals (Wilson)",
       x=NULL, y="Signatures (%)") + theme_slide() + ylim(0,55)
save_fig(p6, "fig6_survives", 9.5, 5.6)

## 7. publication status forest
f1 <- data.frame(lab="Published vs never-published\n(1175 TCGA-significant lncRNAs)", or=1.19, lo=0.85, hi=1.67)
p7 <- ggplot(f1, aes(or, lab)) + geom_vline(xintercept=1, linetype="dashed", colour=GREY) +
  geom_errorbarh(aes(xmin=lo, xmax=hi), height=0.12, linewidth=1.1, colour=BLUE) +
  geom_point(size=5, colour=BLUE) +
  geom_text(aes(label="OR 1.19 (0.85-1.67)"), vjust=-1.4, size=4.6) +
  scale_x_log10(breaks=c(0.5,1,2)) + labs(title="Inclusion in a published signature did not ensure replication",
       subtitle="Adjusted for TCGA effect size and expression; log scale", x="Odds ratio", y=NULL) +
  theme_slide() + coord_cartesian(xlim=c(0.6,2.4))
save_fig(p7, "fig7_publication_or", 10, 4.4)

## 8. external validation forest
f2 <- data.frame(lab=factor(c("Main (n=59)\n60% coverage,\nlow-expressed excluded",
                              "S1 (n=212)\n50% coverage,\nlow-expressed admitted",
                              "Text-mined flag (n=61)"),
                            levels=c("Text-mined flag (n=61)",
                                     "S1 (n=212)\n50% coverage,\nlow-expressed admitted",
                                     "Main (n=59)\n60% coverage,\nlow-expressed excluded")),
                 or=c(9.18,2.95,4.79), lo=c(2.00,1.50,1.27), hi=c(88.55,6.14,26.31))
p8 <- ggplot(f2, aes(or, lab)) + geom_vline(xintercept=1, linetype="dashed", colour=GREY) +
  geom_errorbarh(aes(xmin=lo, xmax=hi), height=0.15, linewidth=1.2, colour=ORANGE) +
  geom_point(size=5, colour=ORANGE) +
  geom_text(aes(label=sprintf("%.2f (%.2f-%.2f)", or, lo, hi)), vjust=-1.5, size=4.2) +
  scale_x_log10(breaks=c(1,3,10,100)) + coord_cartesian(xlim=c(0.8,150)) +
  labs(title="Prior external validation and replication: association, not a robust effect",
       subtitle="Firth penalised logistic regression; direction consistent, magnitude imprecise",
       x="Odds ratio (log scale)", y=NULL) + theme_slide(15)
save_fig(p8, "fig8_extval_forest", 11, 5.6)

## 9. reporting quality
R <- fread("supplementary/S14_reporting_appraisal_scored.csv")
R[, score := as.numeric(rob_score_0_6)]
p9 <- ggplot(R[is.finite(score)], aes(score)) + geom_histogram(binwidth=0.5, fill=BLUE, colour="white") +
  geom_vline(xintercept=median(R$score, na.rm=TRUE), linetype="dashed", colour=RED) +
  annotate("text", x=median(R$score, na.rm=TRUE)+0.15, y=max(table(R$score), na.rm=TRUE)*1.12, vjust=0, hjust=0,
           label=sprintf("median %.1f / 6", median(R$score, na.rm=TRUE)), colour=RED, size=4.6) +
  scale_y_continuous(expand=expansion(mult=c(0,0.22))) +
  labs(title="Reporting quality was modest",
       subtitle="Six items adapted from QUIPS/REMARK; 243 signatures",
       x="Score (0-6)", y="Signatures") + theme_slide()
save_fig(p9, "fig9_reporting", 10, 5.4)

## 10. panel by band
PN <- fread("results/16_supervisor_responses/panel_final_TPM_bands.csv")
PN[, band := factor(band, levels=c("B1 <0.5 TPM","B2 0.5-1 TPM","B3 1-5 TPM","B4 >=5 TPM"))]
PN[, y := frank(median_TPM, ties.method="first")]
pal <- c("B1 <0.5 TPM"="#08306B","B2 0.5-1 TPM"="#2171B5","B3 1-5 TPM"="#6BAED6","B4 >=5 TPM"="#2E7D32")
p10 <- ggplot(PN, aes(median_TPM, y, colour=band)) +
  geom_vline(xintercept=c(0.5,1,5), linetype="dashed", colour="grey75") +
  geom_point(size=6) + geom_text(aes(label=lncRNA), hjust=-0.15, size=3.9, show.legend=FALSE) +
  scale_x_log10(breaks=c(0.1,0.5,1,5,10), labels=c("0.1","0.5","1","5","10")) +
  scale_colour_manual(values=pal, name="TPM band") +
  labs(title="Twelve targets across four abundance bands",
       subtitle="Selected by rule: three most recurrent per band; MHENCR included as hypothesis gene",
       x="TCGA median TPM (log scale)", y=NULL) + theme_slide() +
  theme(axis.text.y=element_blank(), panel.grid.major.y=element_blank())
save_fig(p10, "fig10_panel_bands", 11, 6.2)

## 11. timeline
tl <- data.frame(task=c("Ethics, sample access,\nprimer design and validation",
                        "qPCR: 30-40 LUAD pairs,\n16 assays",
                        "Analysis, Figure 6,\nsupplementary tables",
                        "Manuscript assembly,\nsubmission",
                        "Thesis writing,\ndefence"),
                 start=as.Date(c("2026-12-15","2027-02-15","2027-04-15","2027-05-15","2027-07-15")),
                 end=as.Date(c("2027-02-15","2027-04-15","2027-05-15","2027-07-15","2027-11-30")))
tl$task <- factor(tl$task, levels=tl$task)
p11 <- ggplot(tl, aes(x=start, xend=end, y=task, yend=task, colour=task)) +
  geom_segment(linewidth=9, lineend="round", show.legend=FALSE) +
  geom_text(aes(x=start, label=format(start,"%b %Y")), hjust=1.05, size=3.8, vjust=0, show.legend=FALSE) +
  scale_colour_manual(values=c(BLUE, ORANGE, GREEN, "#7B1FA2", GREY)) +
  scale_x_date(date_labels="%b %Y", limits=as.Date(c("2026-11-15","2027-12-15"))) +
  labs(title="Timeline to submission", subtitle="Dependencies: ethics and tissue access gate everything downstream",
       x=NULL, y=NULL) + theme_slide(15) +
  theme(axis.text.y=element_text(size=12), panel.grid.major.y=element_blank())
save_fig(p11, "fig11_timeline", 11, 5)

## 12. cohorts
ch <- data.frame(c=c("TCGA-LUAD","CPTAC-3","GSE81089"), n=c(503,205,105), d=c(182,55,48))
ch$c <- factor(ch$c, levels=ch$c)
p12 <- ggplot(ch, aes(c, n)) + geom_col(fill="#DCE6F1", width=0.6) +
  geom_col(aes(y=d), fill=BLUE, width=0.6) +
  geom_text(aes(label=sprintf("%d tumours\n%d deaths", n, d)), vjust=-0.3, size=4.6, lineheight=0.9) +
  labs(title="Three independent cohorts, one pipeline",
       subtitle="Dark segment = deaths; all quantified in TPM from the same annotation",
       x=NULL, y="Patients") + theme_slide() + ylim(0,620)
save_fig(p12, "fig12_cohorts", 9.5, 5.2)

cat("figures written:\n"); print(sort(list.files(out, pattern="png$")))
