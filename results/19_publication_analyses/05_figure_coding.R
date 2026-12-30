
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
d <- fread("results/19_publication_analyses/01_coding_control_summary.csv")
d[, label := c("Published lncRNA members (uses)", "Published lncRNAs", "Published lncRNAs measured in three cohorts",
               "All protein-coding genes", "Prognostic coding genes (TCGA p<0.05)")]
d[, label := factor(label, levels=rev(label))]
p <- ggplot(d, aes(x=label, y=pct_below_1tpm)) +
  geom_col(fill="#1F4E79", width=0.65) +
  geom_text(aes(label=sprintf("%.1f%%", pct_below_1tpm)), hjust=-0.15, size=4, colour="#1F3B73") +
  coord_flip() +
  labs(x=NULL, y="Members below 1 TPM (%)") +
  theme_classic(base_size=13) +
  scale_y_continuous(limits=c(0,80), expand=c(0,0)) +
  theme(axis.text=element_text(colour="#333333"), axis.line.y=element_blank(), axis.ticks.y=element_blank())
ggsave("results/19_publication_analyses/Fig_coding_control.png", p, width=8, height=4.2, dpi=200)
ggsave("results/19_publication_analyses/Fig_coding_control.pdf", p, width=8, height=4.2)
cat("saved figure\n")
