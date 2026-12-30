
suppressPackageStartupMessages({library(ggplot2); library(grid)})
setwd("/Users/apple/Desktop/DSH/MHENCR"); out <- "results/18_slides"
mk_row <- function(y, labels, fill, textcol) {
  n <- length(labels); w <- 1.7; gap <- 0.42; x0 <- 0.3
  xs <- x0 + (seq_len(n)-1)*(w+gap)
  list(box=data.frame(xmin=xs, xmax=xs+w, ymin=y, ymax=y+0.55, lab=labels, fill=fill, tc=textcol),
       arrow=if (n>1) data.frame(x=xs[-n]+w, xend=xs[-1], y=y+0.275) else NULL)
}
r1 <- mk_row(2.35, c("Search\n3 databases","Screen\n429 full texts","Extract\n243 signatures","Measure\n3 cohorts","Benchmark\nout-of-sample"), "#DCE6F1", "#1F4E79")
r2 <- mk_row(0.55, c("Tissue\n30-40 LUAD pairs","RNA / cDNA\nDNase + no-RT","12 assays\nTPM-band panel","Detection\nby band","Figure 6\n+ S20-S21"), "#FBE5D6", "#C55A11")
boxes <- rbind(r1$box, r2$box); arrows <- rbind(r1$arrow, r2$arrow)
p <- ggplot() +
  geom_rect(data=boxes, aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax), fill=boxes$fill, colour="grey35", linewidth=0.7) +
  geom_text(data=boxes, aes(x=(xmin+xmax)/2, y=(ymin+ymax)/2, label=lab), size=3.5, colour=boxes$tc, lineheight=0.9) +
  geom_segment(data=arrows, aes(x=x, xend=xend, y=y, yend=y), arrow=arrow(length=unit(0.13,"cm"), type="closed"), colour="grey40") +
  annotate("text", x=0.3, y=3.35, label="COMPLETED  (frozen, hashed)", hjust=0, size=4.6, fontface="bold", colour="#1F4E79") +
  annotate("text", x=0.3, y=1.55, label="PROPOSED  (qPCR)", hjust=0, size=4.6, fontface="bold", colour="#C55A11") +
  annotate("text", x=0.3, y=1.95, label="\u2193 this experiment tests the prediction the audit makes", hjust=0, size=3.6, colour="grey35") +
  coord_cartesian(xlim=c(0.1,11.3), ylim=c(0.25,3.6), clip="off") + theme_void()
ggsave(file.path(out,"fig13_route.png"), p, width=11, height=5.2, dpi=220, bg="white")
cat("route figure written\n")
