
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(gridExtra)})
setwd("/Users/apple/Desktop/DSH/MHENCR"); out <- "results/13_figures"
B  <- fread("results/10_published_signatures/11_corrected_random_benchmark.csv")
SR <- fread("results/10_published_signatures/11_corrected_signature_benchmark.csv")
OLD <- fread("results/10_published_signatures/10b_random_benchmark_by_size.csv")
w <- SR[, .N, by = k][order(k)]; w[, wt := N / sum(N)]
Bw <- merge(B[k %in% w$k], w[, .(k, wt)], by = "k")

summ <- data.table(
  analysis = factor(c("Published\nin-sample", "Published\nout-of-sample",
                      "Random\n(equal weights)", "Random\n(out-of-sample)"),
                    levels = c("Published\nin-sample", "Published\nout-of-sample",
                               "Random\n(equal weights)", "Random\n(out-of-sample)")),
  pct = c(100*mean(SR$in_sample_p < 0.05, na.rm = TRUE),
          100*mean(SR$split_half_p < 0.05, na.rm = TRUE),
          100*sum(Bw$TCGA_equal * Bw$wt),
          100*sum(Bw$TCGA_splithalf * Bw$wt)),
  kind = c("signature","signature","random","random"))

pA <- ggplot(summ, aes(analysis, pct, fill = kind)) +
  geom_col(width = .66) +
  geom_text(aes(label = sprintf("%.1f", pct)), vjust = -0.45, size = 3.3) +
  geom_hline(yintercept = 5, linetype = "dashed", colour = "grey45") +
  annotate("text", x = 3.5, y = 8.5, label = "5% by chance", size = 2.7, colour = "grey35") +
  scale_fill_manual(values = c(signature = "#2C6E9B", random = "#AEB6BD")) +
  scale_y_continuous(limits = c(0, 110), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "% prognostic in TCGA", title = "A  Is TCGA a meaningful filter?") +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "none",
        axis.text.x = element_text(size = 7.4, angle = 28, hjust = 1, vjust = 1, lineheight = .85),
        plot.title = element_text(size = 10, face = "bold"))

pBdf <- data.table(analysis = factor(c("Main","S1","S2","S3"), levels = c("Main","S1","S2","S3")),
                   pct = 100 * c(0.2787, 0.25, 0.125, 0.3111))
pB <- ggplot(pBdf, aes(analysis, pct)) +
  geom_col(fill = "#2C6E9B", width = .6) +
  geom_text(aes(label = sprintf("%.0f", pct)), vjust = -0.45, size = 3.3) +
  geom_hline(yintercept = 5, linetype = "dashed", colour = "grey45") +
  scale_y_continuous(limits = c(0, 38), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "% beating 95% of random sets",
       title = "B  Beating the best random sets",
       subtitle = "Main / S1 low-expressed / S2 CPTAC-only / S3 expr-matched",
       caption = "dashed line: 5% expected by chance") +
  theme_classic(base_size = 9.5) +
  theme(plot.title = element_text(size = 10, face = "bold"),
        plot.subtitle = element_text(size = 6.8, colour = "grey35"),
        plot.caption = element_text(size = 6.5, colour = "grey45"))

Cl <- rbind(
  data.table(k = B$k,   pct = 100*B$TCGA_equal,     set = "Random, equal weights"),
  data.table(k = B$k,   pct = 100*B$TCGA_splithalf, set = "Random, out-of-sample"),
  data.table(k = OLD$k, pct = 100*OLD$TCGA_sig,     set = "Random, in-sample (invalid)"))
Cl[, set := factor(set, levels = c("Random, in-sample (invalid)",
                                   "Random, out-of-sample", "Random, equal weights"))]
levels(Cl$set) <- c("in-sample (invalid)", "out-of-sample", "equal weights")
pC <- ggplot(Cl, aes(k, pct, colour = set, linetype = set)) +
  geom_line(linewidth = .75) + geom_point(size = 1.5) +
  scale_colour_manual(values = c("in-sample (invalid)" = "grey55",
                                 "out-of-sample" = "#D08C34",
                                 "equal weights" = "#2C6E9B")) +
  scale_linetype_manual(values = c("in-sample (invalid)" = "dashed",
                                   "out-of-sample" = "solid",
                                   "equal weights" = "solid")) +
  labs(x = "lncRNAs per random set", y = "% prognostic in TCGA",
       title = "C  Why the old benchmark was wrong",
       colour = NULL, linetype = NULL) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = c(0.01, 0.99), legend.justification = c(0, 1),
        legend.text = element_text(size = 6.3), legend.title = element_text(size = 6.3),
        legend.key.width = unit(0.9, "lines"), legend.key.height = unit(0.7, "lines"),
        legend.background = element_rect(fill = alpha("white", 0.7), colour = NA),
        legend.margin = margin(1, 2, 1, 2), plot.title = element_text(size = 10, face = "bold")) +
  guides(colour = guide_legend(ncol = 1, title = "Random sets"),
         linetype = guide_legend(ncol = 1, title = "Random sets"))

png(file.path(out, "Fig4_corrected_benchmark.png"), width = 3300, height = 1400, res = 340)
grid.arrange(pA, pB, pC, nrow = 1, widths = c(1.0, 0.95, 1.25))
dev.off()
pdf(file.path(out, "Fig4_corrected_benchmark.pdf"), width = 10.6, height = 4.4)
grid.arrange(pA, pB, pC, nrow = 1, widths = c(1.0, 0.95, 1.25))
dev.off()
fwrite(summ, file.path(out, "Fig4_panelA_data.csv"))
cat("done\n")
