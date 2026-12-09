#!/usr/bin/env Rscript
# 22_hdac3_d0_d3_transition_motif.R
# HDAC3 D0 vs D3 peak overlap — TF motif changes at the transition
#
# Categories:
#   D0-D3  = peaks in D0 but not D3 (HDAC3 leaves; hdac3_d0_only_peaks.bed)
#   D0+D3  = peaks in both D0 and D3 (retained; hdac3_shared_peaks.bed)
#   D3-D0  = peaks in D3 but not D0 (HDAC3 gains; hdac3_d3_only_peaks.bed)
#
# Key analysis: direct D3-D0 (fg) vs D0-D3 (bg) Fisher test per motif
#   → positive log2OR = motif enriched at GAINED D3 sites
#   → negative log2OR = motif enriched at LOST D0 sites
#
# Figures:
#   A  Volcano: log2OR (D3-gained vs D0-lost) × -log10(padj)
#   B  Heatmap: top TFs across all 3 categories (three-way comparison)
#   C  Family-level summary bar

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(ggrepel)
  library(ggtext)
  library(GenomicRanges)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(JASPAR2020)
  library(TFBSTools)
  library(motifmatchr)
})

dir.create("figures/output", showWarnings = FALSE)
genome <- BSgenome.Hsapiens.UCSC.hg38

CAT_COLS <- c("D0-D3" = "#2C3E50", "D0+D3" = "grey50", "D3-D0" = "#E67E22")

# ── Load peaks ────────────────────────────────────────────────────────────────
read_gr <- function(f, cat) {
  df <- read_tsv(f, col_names = c("chr","start","end","name","score","strand"),
                 show_col_types = FALSE)
  GRanges(seqnames = df$chr, ranges = IRanges(df$start, df$end),
          category = cat, score = df$score)
}

d0_lost  <- read_gr("hdac3_d0_only_peaks.bed", "D0-D3")   # lost at D3
retained <- read_gr("hdac3_shared_peaks.bed",  "D0+D3")   # retained
d3_gained <- read_gr("hdac3_d3_only_peaks.bed","D3-D0")   # gained at D3

all_peaks <- c(d0_lost, retained, d3_gained)
seqlevelsStyle(all_peaks) <- "UCSC"
std_chroms <- paste0("chr", c(1:22, "X", "Y"))
all_peaks  <- keepSeqlevels(all_peaks,
                             intersect(seqlevels(all_peaks), std_chroms),
                             pruning.mode = "coarse")
seqinfo(all_peaks) <- seqinfo(genome)[seqlevels(all_peaks)]
all_peaks <- trim(all_peaks)

cat(sprintf("Peaks: D0-D3=%d  D0+D3=%d  D3-D0=%d  Total=%d\n",
            length(d0_lost), length(retained), length(d3_gained),
            length(all_peaks)))

# ── JASPAR2020 motifs + family annotation ─────────────────────────────────────
cat("Loading JASPAR2020 motifs...\n")
pfm_list <- getMatrixSet(JASPAR2020,
                         opts = list(collection   = "CORE",
                                     tax_group    = "vertebrates",
                                     matrixtype   = "PFM",
                                     all_versions = FALSE))
pwm_list <- toPWM(pfm_list)

fam_df <- tibble(
  motif_id   = ID(pfm_list),
  motif_name = name(pfm_list)
) %>%
  mutate(
    family = case_when(
      grepl("^RUNX|^CBFB", motif_name) ~ "RUNX",
      grepl("^GATA", motif_name) ~ "GATA",
      grepl("^ETS|^ELK|^ELF|^FLI|^ERG|^ETV|^GABPA|^SPIB|^SPI1|^SPIC|^SPDEF",
            motif_name, ignore.case = TRUE) ~ "ETS",
      grepl("^FOX|^Foxd|^FOXA|^FOXB|^FOXC|^FOXD|^FOXF|^FOXG|^FOXK|^FOXL|^FOXM|^FOXO|^FOXP",
            motif_name, ignore.case = TRUE) ~ "FOX",
      grepl("^MEF2|^SRF", motif_name) ~ "MEF2/MADS",
      grepl("^IRF", motif_name) ~ "IRF",
      grepl("^MYC|^MYB|^MYCN|^TCF3|^TCF12|^TWIST|^HAND|^NEUROG|^MYOD|^MYOG|^USF|^MITF|^TFE|^MAX|^TBX[0-9]",
            motif_name, ignore.case = TRUE) ~ "bHLH",
      grepl("^JUN|^FOS|^ATF|^CREB|^CEBP|^BACH|^MAF[A-Z]?$|^MAFB|^MAFK|^NFE2|^NRF[12]|^NFIL|^HLF|^TEF|^NFIC|^DBP",
            motif_name, ignore.case = TRUE) ~ "bZIP",
      grepl("^KLF|^SP[1-9]|^SP$|^MAZ|^ZBTB[0-9]", motif_name) ~ "SP/KLF",
      grepl("^EGR|^WT1|^Wt1", motif_name, ignore.case = TRUE) ~ "EGR/WT1",
      grepl("^ZNF|^PLAG|^CTCFL|^TFDP|^NRF1", motif_name) ~ "C2H2-ZF",
      grepl("^RXRA|^RXRB|^RARA|^RARB|^VDR|^PPARG|^PPARA|^ESR|^RORC|^RORA|^THRA|^HNF4",
            motif_name, ignore.case = TRUE) ~ "Nuclear receptor",
      grepl("^HOX|^POU|^LHX|^PAX|^OTX|^NKX|^PROP|^PITX|^PHOX|^PROX|^ISL|Pou5f1|^Lhx|^Arid",
            motif_name, ignore.case = TRUE) ~ "Homeodomain/POU",
      grepl("^CTCF|^YY1|^CTCFL$", motif_name) ~ "CTCF/YY1",
      TRUE ~ "Other"
    )
  )

# ── Match motifs (300 bp centred windows) ─────────────────────────────────────
rds_cache <- "figures/data/hdac3_d0_d3_match_mat.rds"
dir.create("figures/data", showWarnings = FALSE)

if (file.exists(rds_cache)) {
  cat("Loading cached match matrix...\n")
  cache     <- readRDS(rds_cache)
  match_mat <- cache$match_mat
  cat_vec   <- cache$cat_vec
} else {
  cat("Running motifmatchr (300 bp windows)...\n")
  peaks_300 <- resize(all_peaks, width = 300, fix = "center")
  peaks_300 <- trim(peaks_300)
  set.seed(42)
  mm <- matchMotifs(pwm_list, peaks_300, genome = genome,
                    out = "scores", p.cutoff = 5e-4)
  match_mat <- motifScores(mm) > 0
  cat_vec   <- all_peaks$category
  saveRDS(list(match_mat = match_mat, cat_vec = cat_vec), rds_cache)
  cat(sprintf("Saved cache -> %s\n", rds_cache))
}
cat(sprintf("Match matrix: %d peaks x %d motifs\n",
            nrow(match_mat), ncol(match_mat)))

# ── Fisher's exact tests ───────────────────────────────────────────────────────
run_fisher <- function(fg_cats, bg_cats, label) {
  fg_idx <- which(cat_vec %in% fg_cats)
  bg_idx <- which(cat_vec %in% bg_cats)
  n_fg   <- length(fg_idx)
  n_bg   <- length(bg_idx)

  apply(match_mat, 2, function(col) {
    fg_hit <- sum(col[fg_idx])
    bg_hit <- sum(col[bg_idx])
    m  <- matrix(c(fg_hit, n_fg - fg_hit, bg_hit, n_bg - bg_hit), 2, 2)
    ft <- fisher.test(m, alternative = "two.sided")
    c(fg_pct   = fg_hit / n_fg * 100,
      bg_pct   = bg_hit / n_bg * 100,
      OR        = unname(ft$estimate),
      pval      = ft$p.value)
  }) %>% t() %>% as.data.frame() %>%
    rownames_to_column("motif_id") %>%
    mutate(
      padj      = p.adjust(pval, method = "BH"),
      comparison = label
    )
}

cat("Running Fisher tests...\n")
# KEY comparison: D3-gained vs D0-lost (two-sided so OR<1 = lost side enriched)
res_transition <- run_fisher("D3-D0", "D0-D3", "D3-D0 vs D0-D3") %>%
  left_join(fam_df, by = "motif_id") %>%
  mutate(
    log2OR    = log2(pmax(OR, 1e-6)),
    direction = case_when(log2OR > 0 & padj < 0.05 ~ "HDAC3-acquired (D3, not D0)",
                          log2OR < 0 & padj < 0.05 ~ "HDAC3-released (D0, not D3)",
                          TRUE ~ "ns"),
    neg_log10p = pmin(-log10(pmax(padj, 1e-60)), 60)
  )

# Three-way: each vs other two
res_d0   <- run_fisher("D0-D3",  c("D0+D3","D3-D0"), "D0-D3 vs rest")
res_sh   <- run_fisher("D0+D3",  c("D0-D3","D3-D0"), "D0+D3 vs rest")
res_d3   <- run_fisher("D3-D0",  c("D0-D3","D0+D3"), "D3-D0 vs rest")

res_threeway <- bind_rows(res_d0, res_sh, res_d3) %>%
  left_join(fam_df, by = "motif_id") %>%
  mutate(
    log2OR    = log2(pmax(OR, 1e-6)),
    category  = recode(comparison,
                        "D0-D3 vs rest" = "D0-D3",
                        "D0+D3 vs rest" = "D0+D3",
                        "D3-D0 vs rest" = "D3-D0"),
    category  = factor(category, levels = c("D0-D3", "D0+D3", "D3-D0"))
  )

# Save full results
write_tsv(res_transition, "figures/data/hdac3_transition_d3_vs_d0.tsv")
write_tsv(res_threeway,   "figures/data/hdac3_transition_threeway.tsv")
cat("Results saved to figures/data/\n")

# Summary
cat(sprintf("\nDirect D3-D0 vs D0-D3 comparison:\n"))
cat(sprintf("  Enriched at D3-gained sites: %d TFs (padj<0.05, OR>1)\n",
            sum(res_transition$log2OR > 0 & res_transition$padj < 0.05)))
cat(sprintf("  Enriched at D0-lost sites:   %d TFs (padj<0.05, OR<1)\n",
            sum(res_transition$log2OR < 0 & res_transition$padj < 0.05)))

# ── Panel A: Volcano plot (D3-gained vs D0-lost) ──────────────────────────────
DIR_COLS <- c("HDAC3-acquired (D3, not D0)" = "#E67E22", "HDAC3-released (D0, not D3)" = "#2C3E50", "ns" = "grey80")

FAM_COLS <- c(
  "RUNX"            = "#3498DB",
  "GATA"            = "#E91E63",
  "ETS"             = "#00BCD4",
  "FOX"             = "#1ABC9C",
  "SP/KLF"          = "#E67E22",
  "EGR/WT1"         = "#F39C12",
  "bZIP"            = "#9B59B6",
  "bHLH"            = "#FF9800",
  "MEF2/MADS"       = "#795548",
  "IRF"             = "#607D8B",
  "C2H2-ZF"         = "#E74C3C",
  "Homeodomain/POU" = "#2ECC71",
  "Nuclear receptor" = "#8BC34A",
  "CTCF/YY1"        = "#9E9E9E",
  "Other"           = "#BDBDBD"
)

# Volcano as a function so panel C (GC-matched) is drawn exactly like panel A
make_volcano <- function(res, title, xlab = "log2 OR  (HDAC3-acquired vs HDAC3-released, two-sided Fisher)") {
  ny <- max(res$neg_log10p) / 60   # label offsets scale with the y range (1 for panel A, whose axis runs to 60)
  # Genes of interest — always labelled regardless of rank
  label_highlight <- res %>%
    filter(motif_name %in% c("TCF7", "TCF7L1", "GATA2", "GATA3", "RBPJ", "Rbpjl"))

  # Label top 7 per direction — separate datasets so xlim can constrain each side
  label_gained <- res %>%
    filter(direction == "HDAC3-acquired (D3, not D0)") %>%
    slice_max(neg_log10p, n = 7, with_ties = FALSE)

  label_lost <- res %>%
    filter(direction == "HDAC3-released (D0, not D3)") %>%
    slice_max(neg_log10p, n = 7, with_ties = FALSE)

  p_volcano <- ggplot(res,
                      aes(x = log2OR, y = neg_log10p)) +
    geom_point(data = filter(res, direction == "ns"),
               colour = "grey85", size = 1, alpha = 0.5) +
    geom_point(data = filter(res, direction != "ns"),
               aes(colour = family, size = fg_pct), alpha = 0.85) +
    # Right-side labels (HDAC3-acquired) — nudge above ceiling, constrained x > 0
    geom_text_repel(data       = label_gained,
                    aes(label  = motif_name, colour = family),
                    size       = 2.8, fontface = "italic",
                    box.padding      = 0.4,
                    point.padding    = 0.3,
                    force            = 20,
                    force_pull       = 0.1,
                    max.overlaps     = Inf,
                    max.iter         = 20000,
                    seed             = 42,
                    show.legend      = FALSE,
                    min.segment.length = 0,
                    segment.color    = "grey50",
                    segment.size     = 0.3,
                    nudge_x          = 0.25,
                    nudge_y          = 3 * ny,
                    direction        = "both",
                    xlim             = c(0, NA)) +
    # Left-side labels (HDAC3-released) — nudge above ceiling, constrained x < 0
    geom_text_repel(data       = label_lost,
                    aes(label  = motif_name, colour = family),
                    size       = 2.8, fontface = "italic",
                    box.padding      = 0.4,
                    point.padding    = 0.3,
                    force            = 20,
                    force_pull       = 0.1,
                    max.overlaps     = Inf,
                    max.iter         = 20000,
                    seed             = 42,
                    show.legend      = FALSE,
                    min.segment.length = 0,
                    segment.color    = "grey50",
                    segment.size     = 0.3,
                    nudge_x          = -0.25,
                    nudge_y          = 3 * ny,
                    direction        = "both",
                    xlim             = c(NA, 0)) +
    # Named highlights: TCF7, GATA2, GATA3
    geom_point(data = label_highlight, shape = 21,
               aes(fill = family), colour = "grey10",
               size = 3, stroke = 0.8, show.legend = FALSE) +
    geom_text_repel(data             = label_highlight,
                    aes(label        = motif_name),
                    colour           = "grey10",
                    size             = 3, fontface = "bold.italic",
                    box.padding      = 0.5,
                    point.padding    = 0.4,
                    force            = 15,
                    max.overlaps     = Inf,
                    max.iter         = 20000,
                    seed             = 7,
                    min.segment.length = 0,
                    segment.color    = "grey30",
                    segment.size     = 0.4,
                    nudge_x          = -0.15,
                    nudge_y          = -4 * ny,
                    show.legend      = FALSE) +
    scale_fill_manual(values = FAM_COLS, guide = "none") +
    geom_vline(xintercept = 0, linetype = "dashed",
               colour = "grey50", linewidth = 0.4) +
    geom_hline(yintercept = -log10(0.05), linetype = "dotted",
               colour = "grey60", linewidth = 0.3) +
    scale_colour_manual(values = FAM_COLS, name = "TF family") +
    scale_size_continuous(range = c(1.5, 5), name = "% peaks\nwith motif",
                          breaks = c(10, 30, 50, 70)) +
    labs(
      x     = xlab,
      y     = expression(-log[10]*"(adj. p)"),
      title = title
    ) +
    theme_classic(base_size = 11, base_family = "Helvetica") +
    theme(
      plot.title      = element_text(face = "bold", size = 12),
      legend.position = "right",
      legend.text     = element_text(size = 8)
    )
}
p_volcano <- make_volcano(res_transition, "A   TF motifs: HDAC3-acquired vs HDAC3-released")

# ── Panel B: Heatmap across all three categories (three-way, one-sided) ───────
# Redo three-way with one-sided (enrichment only)
res_heat <- res_threeway %>%
  filter(OR > 1) %>%
  group_by(category) %>%
  slice_min(padj, n = 20, with_ties = FALSE) %>%
  ungroup()

heat_tfs <- unique(res_heat$motif_name)

heat_dat <- res_threeway %>%
  filter(motif_name %in% heat_tfs) %>%
  mutate(
    log2OR_plot = log2(pmax(OR, 0.01)),
    sig = case_when(padj < 0.001 ~ "***", padj < 0.01 ~ "**",
                    padj < 0.05  ~ "*",   TRUE ~ ""),
    category = factor(category, levels = c("D0-D3", "D0+D3", "D3-D0")),
    # viridis crossover ~t=0.65 → log2OR ≈ -1 + 4*0.65 ≈ 1.6
    text_col = ifelse(log2OR_plot > 1.6, "grey10", "white")
  )

tf_order <- heat_dat %>%
  pivot_wider(id_cols = c(motif_name, family),
              names_from = category, values_from = log2OR_plot,
              values_fill = 0) %>%
  mutate(d3_vs_d0 = `D3-D0` - `D0-D3`) %>%
  arrange(family, desc(d3_vs_d0)) %>%
  pull(motif_name)

# TFs to call out explicitly in y-axis labels
highlight_tfs <- c("KLF2", "KLF4", "KLF14", "KLF15", "MAZ", "TCF7", "GATA2", "GATA3")

heat_dat <- heat_dat %>%
  mutate(motif_name = factor(motif_name, levels = rev(tf_order)),
         family     = factor(family, levels = names(FAM_COLS)))

p_heat <- ggplot(heat_dat, aes(x = category, y = motif_name, fill = log2OR_plot)) +
  geom_tile(colour = "white", linewidth = 0.4, height = 0.9) +
  geom_text(aes(label = sig, colour = text_col), size = 2.5, vjust = 0.8) +
  scale_colour_identity() +
  scale_fill_viridis_c(
    option = "viridis",
    limits = c(-1, 3),
    oob    = scales::squish,
    name   = "log2 OR\n(vs other two)",
    labels = function(x) ifelse(x > 0, paste0("+", x), as.character(x)),
    guide  = guide_colourbar(raster = FALSE)   # vector colour bar in the PDF
  ) +
  scale_x_discrete(
    expand = c(0, 0), position = "top",
    labels = c("D0-D3" = "Released (D0 only)",
               "D0+D3" = "Retained (D0 & D3)",
               "D3-D0" = "Acquired (D3 only)")
  ) +
  scale_y_discrete(
    expand = c(0, 0),
    labels = function(x) ifelse(x %in% highlight_tfs,
                                paste0("**", x, "**"), x)
  ) +
  facet_grid(family ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(x = NULL, y = NULL,
       title = "B   vs the other two") +
  theme_bw(base_size = 10, base_family = "Helvetica") +
  theme(
    plot.title        = element_text(face = "bold", size = 12, hjust = 0),
    axis.text.y       = element_markdown(size = 7.5, face = "italic"),
    axis.text.x       = element_text(size = 8, face = "bold", angle = 90, hjust = 0, vjust = 0.5,
                                     colour = CAT_COLS[c("D0-D3","D0+D3","D3-D0")]),
    axis.ticks        = element_blank(),
    strip.text.y.left = element_text(angle = 90, size = 6.5, face = "bold"),
    strip.background  = element_rect(fill = "grey94", colour = "grey80"),
    strip.placement   = "outside",
    panel.grid        = element_blank(),
    panel.spacing     = unit(0.15, "lines"),
    legend.position   = "bottom",
    legend.direction  = "horizontal",
    legend.title      = element_text(size = 8),
    legend.text       = element_text(size = 7),
    legend.key.height = unit(0.3, "cm"),
    legend.key.width  = unit(0.6, "cm")
  )

# ── Panel C: Family-level bar — net direction of enrichment at D3 vs D0 ───────
fam_summary <- res_transition %>%
  filter(padj < 0.05, family != "Other") %>%
  count(family, direction) %>%
  pivot_wider(names_from = direction, values_from = n, values_fill = 0) %>%
  mutate(
    gained = `HDAC3-acquired (D3, not D0)`,
    lost   = -`HDAC3-released (D0, not D3)`,
    net    = gained + lost,
    family = fct_reorder(family, net)
  ) %>%
  pivot_longer(cols = c(gained, lost),
               names_to = "side", values_to = "count")

p_fam <- ggplot(fam_summary, aes(x = count, y = family, fill = side)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.5) +
  scale_fill_manual(
    values = c("gained" = "#E67E22", "lost" = "#2C3E50"),
    labels = c("gained" = "HDAC3-acquired (D3, not D0)", "lost" = "HDAC3-released (D0, not D3)"),
    name   = NULL
  ) +
  scale_x_continuous(
    labels = function(x) abs(x),
    name   = "Number of significant TF motifs (padj < 0.05)"
  ) +
  labs(y = NULL,
       title = "B   TF family: motifs at HDAC3-acquired vs HDAC3-released sites") +
  theme_classic(base_size = 11, base_family = "Helvetica") +
  theme(
    plot.title      = element_text(face = "bold", size = 12),
    axis.text.y     = element_text(size = 10, face = "bold"),
    legend.position = "top"
  )

# ── Assemble ──────────────────────────────────────────────────────────────────
final <- p_volcano / p_fam +   # heatmap (p_heat) removed from the figure; still built above for reference
  plot_layout(heights = c(2, 1)) +
  plot_annotation(
    title    = "HDAC3 D0->D3 transition: TF binding landscape",
    subtitle = sprintf(
      "D0-lost peaks: %d  |  Retained D0+D3: %d  |  D3-gained peaks: %d  |  ",
      length(d0_lost), length(retained), length(d3_gained)
    ) %>% paste0("JASPAR2020 CORE vertebrates (n=746 motifs)  |  BH-adjusted"),
    theme = theme(
      plot.title    = element_text(face = "bold", size = 14, family = "Helvetica"),
      plot.subtitle = element_text(size = 8, colour = "grey40", family = "Helvetica")
    )
  )

cairo_pdf("figures/output/22_hdac3_transition_motif.pdf",
          width = 13, height = 18)
print(final)
dev.off()

png("figures/output/22_hdac3_transition_motif.png",
    width = 13, height = 18, units = "in", res = 200, type = "cairo")
print(final)
dev.off()

cat("\nSaved -> figures/output/22_hdac3_transition_motif.pdf\n")

# ── Separate panels: A (volcano) and B (TF family bars, twice its height in the combined figure), same width ──
# In the combined 13 x 18 in figure, A is ~11.6 in tall and B ~5.8 in; B alone is drawn at 11.6 in.
p_a <- p_volcano + plot_annotation(
  title    = "HDAC3 D0->D3 transition: TF binding landscape",
  subtitle = sprintf("D0-lost peaks: %d  |  Retained D0+D3: %d  |  D3-gained peaks: %d  |  JASPAR2020 CORE vertebrates (n=746 motifs)  |  BH-adjusted",
                     length(d0_lost), length(retained), length(d3_gained)),
  theme = theme(plot.title    = element_text(face = "bold", size = 14, family = "Helvetica"),
                plot.subtitle = element_text(size = 8, colour = "grey40", family = "Helvetica")))
ggsave("figures/output/22_hdac3_transition_motif_A_volcano.pdf", p_a, width = 16.25, height = 12.2, device = cairo_pdf)
ggsave("figures/output/22_hdac3_transition_motif_B_family.pdf", p_fam, width = 13, height = 11.6, device = cairo_pdf)
cat("Saved -> figures/output/22_hdac3_transition_motif_A_volcano.pdf, 22_hdac3_transition_motif_B_family.pdf\n")

# ── Panel C: same test as A, D3-only vs GC-matched D0-only peaks ──────────────
# D0-only peaks are AT-richer than D3-only peaks (median GC 47% vs 55%). Here D0-only peaks are subsampled to the
# GC distribution of the D3-only peaks (1% bins of the 300 bp window, up to 3 per D3-only peak; seed 42), and the
# same two-sided Fisher test and volcano as panel A are applied.
gc_300 <- rowSums(letterFrequency(getSeq(genome, resize(all_peaks, width = 300, fix = "center")),
                                  c("G", "C"), as.prob = TRUE))
stopifnot(length(gc_300) == nrow(match_mat), all(cat_vec == all_peaks$category))
gc_bin <- pmin(floor(gc_300 * 100), 99L)
fg_idx <- which(cat_vec == "D3-D0"); d0_idx <- which(cat_vec == "D0-D3")
need <- table(gc_bin[fg_idx]) * 3L
set.seed(42)
bg_idx <- unlist(lapply(names(need), function(b) { cand <- d0_idx[gc_bin[d0_idx] == as.integer(b)]
  cand[sample.int(length(cand), min(length(cand), need[[b]]))] }))
cat(sprintf("Panel C: %d D3-only peaks vs %d GC-matched D0-only peaks (median GC %.3f vs %.3f)\n",
            length(fg_idx), length(bg_idx), median(gc_300[fg_idx]), median(gc_300[bg_idx])))
res_gc <- as.data.frame(t(apply(match_mat, 2, function(col) {
  a <- sum(col[fg_idx]); b <- sum(col[bg_idx])
  ft <- fisher.test(matrix(c(a, length(fg_idx) - a, b, length(bg_idx) - b), 2, 2), alternative = "two.sided")
  c(fg_pct = 100 * a / length(fg_idx), bg_pct = 100 * b / length(bg_idx), OR = unname(ft$estimate), pval = ft$p.value)
}))) %>%
  rownames_to_column("motif_id") %>%
  mutate(padj = p.adjust(pval, method = "BH"), comparison = "D3-D0 vs GC-matched D0-D3") %>%
  left_join(fam_df, by = "motif_id") %>%
  mutate(log2OR = log2(pmax(OR, 1e-6)),
         direction = case_when(log2OR > 0 & padj < 0.05 ~ "HDAC3-acquired (D3, not D0)",
                               log2OR < 0 & padj < 0.05 ~ "HDAC3-released (D0, not D3)", TRUE ~ "ns"),
         neg_log10p = pmin(-log10(pmax(padj, 1e-60)), 60))
write_tsv(res_gc, "figures/data/hdac3_transition_d3_vs_d0_gc_matched.tsv")
cat(sprintf("  GC-matched: enriched at D3-gained sites %d, at D0-lost sites %d (padj < 0.05)\n",
            sum(res_gc$log2OR > 0 & res_gc$padj < 0.05), sum(res_gc$log2OR < 0 & res_gc$padj < 0.05)))
p_c <- make_volcano(res_gc, "C   TF motifs: HDAC3-acquired vs GC-matched HDAC3-released",
                    xlab = "log2 OR  (HDAC3-acquired vs GC-matched HDAC3-released, two-sided Fisher)") +
  plot_annotation(
    title    = "HDAC3 D0->D3 transition: TF binding landscape, GC-matched",
    subtitle = sprintf("D3-gained peaks: %d  |  D0-lost peaks matched to their GC distribution: %d (of %d)  |  median GC %.1f%% vs %.1f%%  |  JASPAR2020 CORE vertebrates (n=746 motifs)  |  BH-adjusted",
                       length(fg_idx), length(bg_idx), length(d0_idx), 100 * median(gc_300[fg_idx]), 100 * median(gc_300[bg_idx])),
    theme = theme(plot.title    = element_text(face = "bold", size = 14, family = "Helvetica"),
                  plot.subtitle = element_text(size = 8, colour = "grey40", family = "Helvetica")))
ggsave("figures/output/22_hdac3_transition_motif_C_gc_matched.pdf", p_c, width = 16.25, height = 12.2, device = cairo_pdf)
cat("Saved -> figures/output/22_hdac3_transition_motif_C_gc_matched.pdf\n")

# Print key directional TFs
cat("\n── Top TFs enriched at D3-GAINED sites ─────────────────────────────\n")
res_transition %>%
  filter(padj < 0.05, log2OR > 0) %>%
  arrange(padj) %>% head(20) %>%
  mutate(log2OR = round(log2OR, 2), padj_fmt = formatC(padj, format="e", digits=1)) %>%
  select(motif_name, family, fg_pct, log2OR, padj_fmt) %>%
  { print(as.data.frame(.), row.names = FALSE) }

cat("\n── Top TFs enriched at D0-LOST sites ───────────────────────────────\n")
res_transition %>%
  filter(padj < 0.05, log2OR < 0) %>%
  arrange(padj) %>% head(20) %>%
  mutate(log2OR = round(log2OR, 2), padj_fmt = formatC(padj, format="e", digits=1)) %>%
  select(motif_name, family, fg_pct, log2OR, padj_fmt) %>%
  { print(as.data.frame(.), row.names = FALSE) }
