#!/usr/bin/env Rscript
# 35_hdac3_weighted_venn.R
# Area-proportional Euler diagram: HDAC3 D0 vs D3 peak overlap

suppressPackageStartupMessages({
  library(eulerr)
  library(grid)
})

dir.create("figures/output", showWarnings = FALSE)

# Peak counts from the filtered peak files (chr1-22, X, Y; ENCODE blacklist removed)
nl <- function(f) length(readLines(f))
N_D0 <- nl("hdac3_d0_only_peaks.bed"); N_SH <- nl("hdac3_shared_peaks.bed"); N_D3 <- nl("hdac3_d3_only_peaks.bed")
fmt <- function(x) format(x, big.mark = ",")
cat(sprintf("D0-only %d | Shared %d | D3-only %d\n", N_D0, N_SH, N_D3))
fit <- euler(c(
  "D0-only"         = N_D0,
  "D3-only"         = N_D3,
  "D0-only&D3-only" = N_SH
))

p <- plot(fit,
  fills = list(
    fill  = c("#2C3E50", "#E67E22", "grey50"),
    alpha = 1
  ),
  edges  = FALSE,
  labels = list(
    labels   = c("D0-only", "D3-only", ""),
    fontsize = 18,
    fontface = "bold",
    col      = c("white", "white", NA)
  ),
  quantities = list(
    fontsize = 14,
    col      = c("white", "white", "white"),
    labels   = c(fmt(N_D0), fmt(N_D3), fmt(N_SH))
  )
)

cairo_pdf("figures/output/hdac3_weighted_venn.pdf", width = 7, height = 5.5)
print(p)
dev.off()

png("figures/output/hdac3_weighted_venn.png",
    width = 7, height = 5.5, units = "in", res = 200)
print(p)
dev.off()

cat("Saved -> figures/output/hdac3_weighted_venn.pdf\n")
