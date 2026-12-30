
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
setwd("/Users/apple/Desktop/DSH/MHENCR"); out <- "results/18_slides"
BLUE <- "#1F4E79"; RED <- "#C00000"; GREY <- "#8C8C8C"
theme_slide <- function(base=16) theme_minimal(base_size=base) +
  theme(plot.title=element_blank(), plot.subtitle=element_blank(),
        axis.title=element_text(size=base), axis.text=element_text(size=base-2),
        panel.grid.minor=element_blank(), panel.grid.major.x=element_blank(),
        plot.margin=margin(12,22,12,12))

## fig7 -> two-bar comparison
d <- data.frame(g=factor(c("Never published\nin a signature","Published in\nat least one"),
                         levels=c("Never published\nin a signature","Published in\nat least one")),
                rate=c(14.4,22.1), n=c(741,434))
p <- ggplot(d, aes(g, rate, fill=g)) + geom_col(width=0.55, show.legend=FALSE) +
  scale_fill_manual(values=c(GREY, BLUE)) +
  geom_text(aes(label=sprintf("%.1f%%", rate)), vjust=-0.6, size=7.5, fontface="bold") +
  geom_text(aes(label=sprintf("n = %d", n), y=1.5), size=6, colour="white") +
  annotate("text", x=1.5, y=26.5, label="adjusted OR 1.19 (0.85-1.67)", size=6, colour="grey25") +
  labs(x=NULL, y="Replicating in our cohorts (%)") + theme_slide(21) + ylim(0,29)
ggsave(file.path(out,"fig7_publication_rate.png"), p, width=10, height=5.6, dpi=220, bg="white")

## fig3 with larger type
u <- fread("results/16_supervisor_responses/uses_with_source_and_status.csv")
P <- fread("results/10_published_signatures/10c_lncRNA_replication_three_rules.csv")
u <- merge(u, P[, .(lncRNA, median_TPM)], by="lncRNA", all.x=TRUE)
u <- u[is.finite(median_TPM)]; u[, tpm_plot := pmax(median_TPM, 0.01)]
p3 <- ggplot(u, aes(tpm_plot)) + geom_histogram(bins=48, fill=BLUE, colour="white", linewidth=0.25) +
  geom_vline(xintercept=1, linetype="dashed", colour=RED, linewidth=1.2) +
  annotate("text", x=1.2, y=Inf, vjust=1.6, hjust=0, label="1 TPM", colour=RED, size=7) +
  annotate("rect", xmin=0.0105, xmax=1, ymin=0, ymax=170, alpha=0.10, fill=RED) +
  annotate("text", x=0.09, y=190, label="58.8% of uses\nbelow 1 TPM", colour=RED, size=7.5, fontface="bold") +
  scale_x_log10(breaks=c(0.01,0.1,1,10,100), labels=c("0.01","0.1","1","10","100")) +
  labs(x="Median TPM in TCGA-LUAD (log scale)", y="lncRNA-signature uses") + theme_slide(21)
ggsave(file.path(out,"fig3_tpm_distribution.png"), p3, width=11, height=6, dpi=220, bg="white")

## fig10 with larger type
PN <- fread("results/16_supervisor_responses/panel_final_TPM_bands.csv")
PN[, band := factor(band, levels=c("B1 <0.5 TPM","B2 0.5-1 TPM","B3 1-5 TPM","B4 >=5 TPM"))]
PN[, y := frank(median_TPM, ties.method="first")]
pal <- c("B1 <0.5 TPM"="#08306B","B2 0.5-1 TPM"="#2171B5","B3 1-5 TPM"="#6BAED6","B4 >=5 TPM"="#2E7D32")
p10 <- ggplot(PN, aes(median_TPM, y, colour=band)) +
  geom_vline(xintercept=c(0.5,1,5), linetype="dashed", colour="grey75", linewidth=0.8) +
  geom_point(size=8) + geom_text(aes(label=lncRNA), hjust=-0.22, size=5.6, show.legend=FALSE) +
  scale_x_log10(breaks=c(0.1,0.5,1,5,10), labels=c("0.1","0.5","1","5","10")) +
  coord_cartesian(xlim=c(0.07,70)) +
  scale_colour_manual(values=pal, name=NULL) +
  labs(x="TCGA median TPM (log scale)", y=NULL) + theme_slide(21) +
  theme(axis.text.y=element_blank(), panel.grid.major.y=element_blank(), legend.text=element_text(size=16))
ggsave(file.path(out,"fig10_panel_bands.png"), p10, width=11, height=6.2, dpi=220, bg="white")
cat("regenerated fig7 (two-bar), fig3 and fig10 with larger type\n")
