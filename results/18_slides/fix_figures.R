
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
setwd("/Users/apple/Desktop/DSH/MHENCR"); out <- "results/18_slides"
theme_slide <- function(base=16) theme_minimal(base_size=base) +
  theme(plot.title=element_blank(),
        plot.subtitle=element_blank(),
        axis.title=element_text(size=base-1), axis.text=element_text(size=base-2),
        panel.grid.minor=element_blank(), panel.grid.major.x=element_blank(),
        plot.margin=margin(10,20,10,10))
BLUE <- "#1F4E79"; GREY <- "#8C8C8C"

## fig10 fix
PN <- fread("results/16_supervisor_responses/panel_final_TPM_bands.csv")
PN[, band := factor(band, levels=c("B1 <0.5 TPM","B2 0.5-1 TPM","B3 1-5 TPM","B4 >=5 TPM"))]
PN[, y := frank(median_TPM, ties.method="first")]
pal <- c("B1 <0.5 TPM"="#08306B","B2 0.5-1 TPM"="#2171B5","B3 1-5 TPM"="#6BAED6","B4 >=5 TPM"="#2E7D32")
p10 <- ggplot(PN, aes(median_TPM, y, colour=band)) +
  geom_vline(xintercept=c(0.5,1,5), linetype="dashed", colour="grey75") +
  geom_point(size=6) +
  geom_text(aes(label=lncRNA), hjust=-0.2, size=3.9, show.legend=FALSE) +
  scale_x_log10(breaks=c(0.1,0.5,1,5,10), labels=c("0.1","0.5","1","5","10")) +
  coord_cartesian(xlim=c(0.07, 60)) +
  scale_colour_manual(values=pal, name="TPM band") +
  labs(title="Twelve targets across four abundance bands",
       subtitle="Selected by rule: three most recurrent per band; MHENCR included as hypothesis gene",
       x="TCGA median TPM (log scale)", y=NULL) + theme_slide() +
  theme(axis.text.y=element_blank(), panel.grid.major.y=element_blank())
ggsave(file.path(out,"fig10_panel_bands.png"), p10, width=11, height=6.2, dpi=220, bg="white")

## fig5 fix
bb <- data.frame(panel=factor(rep(c("Original benchmark\n(direction fitted in TCGA,\ntested in TCGA - circular)","Corrected benchmark\n(direction estimated\nout-of-sample)"), each=2),
                              levels=c("Original benchmark\n(direction fitted in TCGA,\ntested in TCGA - circular)","Corrected benchmark\n(direction estimated\nout-of-sample)")),
                 who=factor(rep(c("Random sets","Published signatures"), each=2), levels=c("Random sets","Published signatures")),
                 v=c(85,94.4,14.0,94.4), lo=c(73,NA,13.2,NA), hi=c(94,NA,19.5,NA))
p5 <- ggplot(bb, aes(panel, v, fill=who)) + geom_col(position="dodge", width=0.62) +
  geom_errorbar(aes(ymin=lo, ymax=hi), position=position_dodge(width=0.62), width=0.12, colour="grey25") +
  geom_text(aes(label=sprintf("%.0f%%", v)), position=position_dodge(width=0.62), vjust=-0.6, size=5, fontface="bold") +
  scale_fill_manual(values=c("Random sets"=GREY, "Published signatures"=BLUE), name=NULL) +
  labs(title="The benchmark had to be rebuilt before it could be trusted",
       subtitle="Prognostic in TCGA: random lncRNA sets versus published signatures (bars show 73-94% and 13-20% ranges)",
       x=NULL, y="Replicating in TCGA (%)") + theme_slide() + ylim(0,110) +
  theme(legend.position="top")
ggsave(file.path(out,"fig5_benchmark.png"), p5, width=11, height=5.8, dpi=220, bg="white")
cat("fixed fig10 and fig5\n")
