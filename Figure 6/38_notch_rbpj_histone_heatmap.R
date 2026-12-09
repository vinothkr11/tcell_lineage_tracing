#!/usr/bin/env Rscript
# 38_notch_rbpj_histone_heatmap.R
# Histone mark state at NOTCH1/RBPJ binding sites, with and without HDAC3,
# computed from peak files. Supersedes notch_histone_heatmap.R, whose values
# were hard-coded and could not be reproduced for H3K9ac / H3K27ac.
#
# Site universe : ChIP-Atlas blood NOTCH1 and RBPJ peaks, each merged, then
#                 unioned. Each site is classed NOTCH1+RBPJ / NOTCH1 only /
#                 RBPJ only, and split by overlap with any HDAC3 peak
#                 (D0-only, Shared or D3-only). HDAC3- rows EXCLUDE HDAC3 sites
#                 so HDAC3+ vs HDAC3- is a clean comparison.
# Reference row : HDAC3 peaks overlapping neither NOTCH1 nor RBPJ.
#
# Left panel    : % of sites overlapping a KO-gained peak (a KO peak with no
#                 overlapping WT peak). One definition for all four marks.
# Right panel   : % of sites overlapping any WT peak (baseline state). Replaces
#                 "WT-only (lost in KO)", which was near-empty because losing a
#                 deacetylase removes almost no acetylation peaks.
#
# Statistics    : Fisher's exact test, HDAC3+ vs HDAC3- sites of the same
#                 NOTCH1/RBPJ class, BH across all tests. A leading "-" marks a
#                 significantly LOWER rate at HDAC3+ sites.
#
# Mark sources (same as 29/30):
#   H3K4me3, H3K27ac : consensus_peaks_no_IgG/*.consensus.bed
#   H3K9ac,  H3K9la  : consensus_peaks_broad_no_igg/*.peak_counts.bed, count == 2
#                      (not intersected with active regions)
#
# Run from project root: Rscript figures/38_notch_rbpj_histone_heatmap.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(GenomicRanges)
  library(patchwork)
})

dir.create("figures/output", showWarnings = FALSE)
dir.create("figures/data",   showWarnings = FALSE)

PUB        <- "/Users/vinothkumarrajan/Claude_workdirectory/GXYLT2_public_loci"
NOTCH1_BED <- file.path(PUB, "Oth.Bld.05.NOTCH1.AllCell.bed")
RBPJ_BED   <- file.path(PUB, "Oth.Bld.05.RBPJ.AllCell.bed")
HDAC3_BEDS <- c("hdac3_d0_only_peaks.bed", "hdac3_shared_peaks.bed",
                "hdac3_d3_only_peaks.bed")

MARKS <- c("H3K27ac", "H3K9ac", "H3K4me3", "H3K9la")
mark_src <- list(
  H3K27ac = list(wt = "consensus_peaks_no_IgG/k27ac_wt.consensus.bed",
                 ko = "consensus_peaks_no_IgG/k27ac_ko.consensus.bed",
                 count2 = FALSE),
  H3K9ac  = list(wt = "consensus_peaks_broad_no_igg/k9ac_wt.seacr.consensus.peak_counts.bed",
                 ko = "consensus_peaks_broad_no_igg/k9ac_ko.seacr.consensus.peak_counts.bed",
                 count2 = TRUE),
  H3K4me3 = list(wt = "consensus_peaks_no_IgG/k4me3_wt.consensus.bed",
                 ko = "consensus_peaks_no_IgG/k4me3_ko.consensus.bed",
                 count2 = FALSE),
  H3K9la  = list(wt = "consensus_peaks_broad_no_igg/k9la_wt.seacr.consensus.peak_counts.bed",
                 ko = "consensus_peaks_broad_no_igg/k9la_ko.seacr.consensus.peak_counts.bed",
                 count2 = TRUE)
)

# ── BED reader ────────────────────────────────────────────────────────────────
# readLines first: ChIP-Atlas files carry a quoted "track" header that breaks
# read_tsv's quote handling. count2 keeps rows whose last column is 2 (peak
# supported by both replicates). merge = TRUE collapses overlapping intervals.
# Canonical chromosomes only, with one shared seqlevels set, so objects from
# different files combine without Seqinfo mismatch warnings.
CHROMS <- paste0("chr", c(1:22, "X", "Y"))

read_bed_gr <- function(f, count2 = FALSE, merge = FALSE) {
  lines <- readLines(f)
  lines <- lines[!grepl("^(track|browser|#)", lines)]
  df <- read_tsv(I(lines), col_names = FALSE, quote = "",
                 col_types = cols(.default = col_character()), progress = FALSE)
  if (count2) df <- df[df[[ncol(df)]] == "2", , drop = FALSE]
  df <- df[df$X1 %in% CHROMS, , drop = FALSE]
  gr <- GRanges(factor(df$X1, levels = CHROMS),
                IRanges(as.integer(df$X2) + 1L, as.integer(df$X3)))
  if (merge) reduce(gr) else unique(gr)
}

# ── Site universe ─────────────────────────────────────────────────────────────
n1    <- read_bed_gr(NOTCH1_BED, merge = TRUE)
rj    <- read_bed_gr(RBPJ_BED,   merge = TRUE)
hdac3 <- reduce(do.call(c, lapply(HDAC3_BEDS, read_bed_gr)))

universe <- reduce(c(n1, rj))
has_n1   <- overlapsAny(universe, n1)
has_rj   <- overlapsAny(universe, rj)
has_h    <- overlapsAny(universe, hdac3)
site_cls <- case_when(has_n1 & has_rj ~ "NOTCH1+RBPJ",
                      has_n1          ~ "NOTCH1 only",
                      TRUE            ~ "RBPJ only")

hdac3_ref <- hdac3[!overlapsAny(hdac3, universe)]

cat(sprintf("NOTCH1 merged %d | RBPJ merged %d | union %d | HDAC3 merged %d | HDAC3 w/o NOTCH1/RBPJ %d\n",
            length(n1), length(rj), length(universe), length(hdac3), length(hdac3_ref)))

# ── Mark sets: WT peaks and KO-gained peaks ───────────────────────────────────
mark_sets <- map(mark_src, function(s) {
  wt <- read_bed_gr(s$wt, count2 = s$count2)
  ko <- read_bed_gr(s$ko, count2 = s$count2)
  list(wt = wt, ko = ko, gained = ko[!overlapsAny(ko, wt)])
})
for (m in MARKS) {
  cat(sprintf("%-8s WT %7d | KO %7d | KO-gained %7d\n", m,
              length(mark_sets[[m]]$wt), length(mark_sets[[m]]$ko),
              length(mark_sets[[m]]$gained)))
}

# ── Per-site flags → per-group tallies ────────────────────────────────────────
PANELS <- c("wt", "ko", "gained")

flag_sites <- function(sites) {
  out <- list()
  for (p in PANELS) for (m in MARKS) {
    out[[paste0(p, "|", m)]] <- overlapsAny(sites, mark_sets[[m]][[p]])
  }
  as_tibble(out)
}

site_df <- flag_sites(universe) %>%
  mutate(site_class = site_cls, hdac3 = has_h, .before = 1)
ref_df  <- flag_sites(hdac3_ref) %>%
  mutate(site_class = "HDAC3, no NOTCH1/RBPJ", hdac3 = TRUE, .before = 1)

tally <- bind_rows(site_df, ref_df) %>%
  pivot_longer(-c(site_class, hdac3), names_to = c("panel", "mark"),
               names_sep = "\\|", values_to = "hit") %>%
  group_by(site_class, hdac3, panel, mark) %>%
  summarise(n = n(), k = sum(hit), .groups = "drop") %>%
  mutate(pct = 100 * k / n)

# ── Fisher: HDAC3+ vs HDAC3- within each NOTCH1/RBPJ class ────────────────────
CLASSES <- c("NOTCH1+RBPJ", "NOTCH1 only", "RBPJ only")

stats <- tally %>%
  filter(site_class %in% CLASSES) %>%
  select(site_class, hdac3, panel, mark, n, k) %>%
  mutate(hdac3 = ifelse(hdac3, "pos", "neg")) %>%
  pivot_wider(names_from = hdac3, values_from = c(n, k)) %>%
  rowwise() %>%
  mutate(ft = list(fisher.test(matrix(c(k_pos, n_pos - k_pos,
                                        k_neg, n_neg - k_neg),
                                      nrow = 2, byrow = TRUE))),
         OR = unname(ft$estimate),
         p  = ft$p.value) %>%
  ungroup() %>%
  select(-ft) %>%
  mutate(fdr  = p.adjust(p, method = "BH"),
         fold = (k_pos / n_pos) / (k_neg / n_neg))

sig_stars <- function(fdr) {
  case_when(is.na(fdr)  ~ "",
            fdr < 1e-10 ~ "****",
            fdr < 1e-3  ~ "***",
            fdr < 1e-2  ~ "**",
            fdr < 0.05  ~ "*",
            TRUE        ~ "")
}

# ── Plot data ─────────────────────────────────────────────────────────────────
row_disp <- c(
  "NOTCH1+RBPJ|FALSE"             = "NOTCH1+RBPJ",
  "NOTCH1 only|FALSE"             = "NOTCH1 only",
  "RBPJ only|FALSE"               = "RBPJ only",
  "NOTCH1+RBPJ|TRUE"              = "NOTCH1+RBPJ+HDAC3",
  "NOTCH1 only|TRUE"              = "NOTCH1+HDAC3",
  "RBPJ only|TRUE"                = "RBPJ+HDAC3",
  "HDAC3, no NOTCH1/RBPJ|TRUE"    = "HDAC3, no NOTCH1/RBPJ"
)
row_order <- names(row_disp)                   # top-to-bottom

FACETS <- c("NOTCH1/RBPJ sites\nwithout HDAC3", "+ HDAC3\nco-occupancy", "Reference")

bin_breaks <- c(0, 5, 10, 20, 30, 40, 50, 60, 80, 100)
bin_labs   <- c("0-5%", "5-10%", "10-20%", "20-30%", "30-40%",
                "40-50%", "50-60%", "60-80%", "80-100%")
bin_colors <- setNames(viridisLite::viridis(length(bin_labs)), bin_labs)

plot_df <- tally %>%
  left_join(stats %>% select(site_class, panel, mark, OR, fdr),
            by = c("site_class", "panel", "mark")) %>%
  mutate(
    row_id = paste(site_class, hdac3, sep = "|"),
    # stars only on the HDAC3+ rows of the three classes
    show_stat  = hdac3 & site_class %in% CLASSES,
    stars      = ifelse(show_stat, sig_stars(fdr), ""),
    label      = ifelse(stars != "" & OR < 1, paste0("-", stars), stars),
    fill_bin   = cut(pct, breaks = bin_breaks, labels = bin_labs,
                     include.lowest = TRUE, right = FALSE),
    text_col   = ifelse(pct >= 40, "black", "white"),
    group_type = factor(case_when(site_class == "HDAC3, no NOTCH1/RBPJ" ~ FACETS[3],
                                  hdac3                                ~ FACETS[2],
                                  TRUE                                 ~ FACETS[1]),
                        levels = FACETS),
    row_id = factor(row_id, levels = rev(row_order)),
    mark   = factor(mark, levels = MARKS)
  )

row_n <- plot_df %>% distinct(row_id, n)
row_labels <- setNames(
  paste0(row_disp[as.character(row_n$row_id)], "\n(n=",
         format(row_n$n, big.mark = ",", trim = TRUE), ")"),
  as.character(row_n$row_id)
)

# ── Theme (matches notch_histone_heatmap.R) ───────────────────────────────────
textcol <- "grey40"

hm_theme <- theme_grey(base_size = 9) +
  theme(
    legend.position   = "right",
    legend.direction  = "vertical",
    legend.title      = element_text(colour = textcol, size = 8),
    legend.margin     = margin(grid::unit(0, "cm")),
    legend.text       = element_text(colour = textcol, size = 7, face = "bold"),
    legend.key.height = grid::unit(0.5, "cm"),
    legend.key.width  = grid::unit(0.35, "cm"),
    axis.text.x       = element_text(size = 8, face = "bold", colour = textcol),
    axis.text.y       = element_text(vjust = 0.2, colour = textcol, size = 8,
                                     lineheight = 0.88),
    axis.ticks        = element_line(linewidth = 0.4),
    strip.text.y      = element_text(size = 7.5, face = "bold", colour = "grey25",
                                     angle = 0, hjust = 0),
    strip.background  = element_rect(fill = "grey93", colour = NA),
    plot.background   = element_blank(),
    panel.border      = element_blank(),
    panel.spacing.y   = grid::unit(0.25, "cm"),
    plot.margin       = margin(0.4, 0.2, 0.1, 0.2, "cm"),
    plot.title        = element_text(colour = textcol, hjust = 0, size = 10,
                                     face = "bold")
  )

fill_scale <- scale_fill_manual(values = bin_colors, limits = bin_labs,
                                drop = FALSE, na.value = "grey90",
                                name = "% of sites")

make_panel <- function(df, panel_title, show_y = TRUE, show_strip = FALSE) {
  p <- ggplot(df, aes(x = mark, y = row_id, fill = fill_bin)) +
    # show.legend = TRUE: ggplot >= 3.5 only draws keys for unused levels
    # (drop = FALSE) when this is set explicitly
    geom_tile(colour = "white", linewidth = 0.2, show.legend = TRUE) +
    geom_text(aes(label = label, colour = text_col), size = 2.0) +
    facet_grid(group_type ~ ., scales = "free_y", space = "free_y") +
    fill_scale +
    scale_colour_identity() +
    scale_x_discrete(expand = c(0, 0), position = "top") +
    scale_y_discrete(expand = c(0, 0), labels = row_labels) +
    labs(title = panel_title, x = NULL, y = NULL) +
    hm_theme
  # guides(fill = "none") rather than legend.position: survives the & theme() below
  if (!show_y) p <- p + theme(axis.text.y = element_blank()) + guides(fill = "none")
  # facet strips only on the right-most panel
  if (!show_strip) p <- p + theme(strip.text.y = element_blank())
  p
}

# WT and KO use the same measure (any peak at the site) so they compare
# directly; "gained" isolates sites that acquire a mark only in KO.
p_wt   <- make_panel(filter(plot_df, panel == "wt"),     "WT",
                     show_y = TRUE)
p_ko   <- make_panel(filter(plot_df, panel == "ko"),     "HDAC3-KO",
                     show_y = FALSE)
p_gain <- make_panel(filter(plot_df, panel == "gained"), "Gained in KO (new peaks)",
                     show_y = FALSE, show_strip = TRUE)

fig <- (p_wt | p_ko | p_gain) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title   = "Histone marks at NOTCH1/RBPJ sites with and without HDAC3 (D3, WT vs HDAC3-KO)",
    caption = paste0(
      "WT / HDAC3-KO: % of sites overlapping any peak of that mark.  Gained: % of sites overlapping a KO peak with no overlapping WT peak ",
      "(sites already marked in WT cannot be counted as gained).\n",
      "Stars: Fisher's exact test, HDAC3+ vs HDAC3- sites of the same class, BH-adjusted (* <0.05  ** <0.01  *** <1e-3  **** <1e-10); ",
      "leading '-' = significantly lower at HDAC3+ sites.\n",
      "NOTCH1/RBPJ: ChIP-Atlas blood cells (aggregated).  H3K9ac/H3K9la: SEACR no-IgG, both replicates."
    ),
    theme = theme(plot.title   = element_text(colour = textcol, size = 10, face = "bold"),
                  plot.caption = element_text(colour = "grey50", size = 6.5, hjust = 0))
  ) &
  theme(legend.position = "right")

ggsave("figures/output/38_notch_rbpj_histone_heatmap.pdf", fig,
       width = 12.5, height = 5.4, device = cairo_pdf)
ggsave("figures/output/38_notch_rbpj_histone_heatmap.png", fig,
       width = 12.5, height = 5.4, dpi = 300, bg = "white")

# ── Tables ────────────────────────────────────────────────────────────────────
out_tab <- plot_df %>%
  transmute(row = row_disp[paste(site_class, hdac3, sep = "|")], panel, mark,
            n, k, pct = round(pct, 2)) %>%
  left_join(
    stats %>% transmute(row = row_disp[paste(site_class, TRUE, sep = "|")],
                        panel, mark, fold_vs_noHDAC3 = round(fold, 3),
                        OR = round(OR, 3), p, fdr),
    by = c("row", "panel", "mark"))
write_tsv(out_tab, "figures/data/38_notch_rbpj_histone_occupancy.tsv")

cat("\n% of sites per row (WT, KO, gained in KO)\n")
out_tab %>%
  select(row, n, panel, mark, pct) %>%
  pivot_wider(names_from = c(panel, mark), values_from = pct) %>%
  as.data.frame() %>% print(row.names = FALSE)

cat("\nHDAC3+ vs HDAC3- within class (fold, BH FDR)\n")
stats %>%
  transmute(class = site_class, panel, mark,
            fold = round(fold, 2), fdr = signif(fdr, 2)) %>%
  arrange(panel, mark, class) %>%
  as.data.frame() %>% print(row.names = FALSE)

cat("\nSaved -> figures/output/38_notch_rbpj_histone_heatmap.pdf/png\n")
cat("Saved -> figures/data/38_notch_rbpj_histone_occupancy.tsv\n")
