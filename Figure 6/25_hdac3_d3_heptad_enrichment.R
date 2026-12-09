#!/usr/bin/env Rscript
# 25_hdac3_d3_heptad_enrichment.R
# Compare HDAC3 D0 vs D3 enrichment at heptad-primed loci
# Shows redistribution from broad D0 binding to targeted D3 heptad brake
# Panels:
#   A  % of peaks at heptad loci: D0 vs D3 side-by-side bars by threshold
#   B  Odds ratio (D3 vs D0) at heptad thresholds
#   C  Summary annotation: absolute peak counts, % heptad, OR

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

dir.create("figures/output", showWarnings = FALSE)

# ── Counts from the filtered peak files ──────────────────────────────────────
# D0 = D0-only + Shared, D3 = D3-only + Shared (peak files: chr1-22, X, Y; ENCODE blacklist removed).
# A peak counts as heptad when it overlaps a primed heptad locus with >= k TFs (hepad_primed_loci_k.bed).
suppressPackageStartupMessages(library(GenomicRanges))
rdg <- function(f, header = FALSE) {
  d <- data.table::fread(f, header = header, select = 1:3); names(d) <- c("chr", "start", "end")
  GRanges(d$chr, IRanges(d$start + 1L, d$end))
}
d0_gr <- c(rdg("hdac3_d0_only_peaks.bed"), rdg("hdac3_shared_peaks.bed"))
d3_gr <- c(rdg("hdac3_d3_only_peaks.bed"), rdg("hdac3_shared_peaks.bed"))
d0_total <- length(d0_gr); d3_total <- length(d3_gr)
# the three Venn groups that make up these totals (Shared peaks are present on both days)
n_d0only <- length(rdg("hdac3_d0_only_peaks.bed")); n_sh <- length(rdg("hdac3_shared_peaks.bed")); n_d3only <- length(rdg("hdac3_d3_only_peaks.bed"))
hep <- lapply(setNames(2:4, 2:4), function(k) rdg(sprintf("hepad_primed_loci_%d.bed", k), header = TRUE))

counts <- bind_rows(lapply(2:4, function(k) tibble(
  timepoint = c("D0", "D3"), heptad = k,
  n_heptad  = c(sum(overlapsAny(d0_gr, hep[[as.character(k)]])), sum(overlapsAny(d3_gr, hep[[as.character(k)]]))),
  n_total   = c(d0_total, d3_total)))) %>%
  mutate(
    pct         = n_heptad / n_total * 100,
    timepoint   = factor(timepoint, levels = c("D0", "D3")),
    heptad_lab  = factor(paste0("Heptad >=", heptad),
                          levels = c("Heptad >=2","Heptad >=3","Heptad >=4"))
  )

# Fisher's exact test, D3 vs D0 (two-sided); BH across the 3 thresholds
fisher_res <- counts %>%
  select(heptad, timepoint, n_heptad, n_total) %>%
  pivot_wider(names_from = timepoint, values_from = c(n_heptad, n_total)) %>%
  rowwise() %>%
  mutate(ft = list(fisher.test(matrix(c(n_heptad_D3, n_total_D3 - n_heptad_D3,
                                        n_heptad_D0, n_total_D0 - n_heptad_D0), 2))),
         OR = unname(ft$estimate), p_val = ft$p.value) %>%
  ungroup() %>%
  transmute(heptad, OR, p_val, heptad_lab = factor(paste0("Heptad >=", heptad),
                                                    levels = c("Heptad >=2","Heptad >=3","Heptad >=4"))) %>%
  mutate(
    q_val      = p.adjust(p_val, method = "BH"),   # BH across 3 thresholds
    log10q     = -log10(q_val),
    sig_label  = case_when(q_val < 1e-3 ~ "***", q_val < 1e-2 ~ "**", q_val < 0.05 ~ "*", TRUE ~ "ns")
  )
print(counts %>% select(timepoint, heptad, n_heptad, n_total, pct))
print(fisher_res %>% select(heptad, OR, p_val, q_val))

fmtn <- function(x) format(x, big.mark = ",", trim = TRUE)
h4 <- counts %>% filter(heptad == 4)
h4_d0 <- h4 %>% filter(timepoint == "D0"); h4_d3 <- h4 %>% filter(timepoint == "D3")
or4 <- fisher_res %>% filter(heptad == 4)
or_rng <- sprintf("%.1f-%.1f", min(fisher_res$OR), max(fisher_res$OR))

TP_COLS <- c("D0" = "#2C3E50", "D3" = "#E67E22")

# ── Panel A: % peaks at heptad loci ──────────────────────────────────────────
# Bracket annotation data — positions in dodged discrete-x space
# position_dodge(0.72): D0 at x-0.36, D3 at x+0.36 (x = 1,2,3)
d3_pcts <- counts %>% filter(timepoint == "D3") %>% arrange(heptad) %>% pull(pct)

brack <- fisher_res %>%
  arrange(heptad) %>%
  mutate(
    x_num   = c(1, 2, 3),
    x_d0    = x_num - 0.36,
    x_d3    = x_num + 0.36,
    x_mid   = x_num,
    y_d3    = d3_pcts,
    y_top   = y_d3 + c(2.5, 2, 1.8),
    or_text = sprintf("OR=%.1f", OR),
    p_text  = sprintf("q<10^-%d", round(log10q))   # BH-corrected
  )


p_pct <- ggplot(counts,
                aes(x = heptad_lab, y = pct, fill = timepoint, group = timepoint)) +
  geom_col(position = position_dodge(0.72), width = 0.65) +
  # bar value labels
  geom_text(aes(label = sprintf("%.1f%%", pct)),
            position = position_dodge(0.72),
            vjust = -0.4, size = 3.2, fontface = "bold") +
  # bracket horizontal bar
  geom_segment(data = brack,
               aes(x = x_d0+0.12, xend = x_d3-0.12, y = y_top, yend = y_top,
                   fill = NULL, group = NULL),
               colour = "grey40", linewidth = 0.5, inherit.aes = FALSE) +
  # bracket left tick (above D0 bar)
  geom_segment(data = brack,
               aes(x = x_d0+0.12, xend = x_d0+0.12,
                   y = y_top - 0.4, yend = y_top,
                   fill = NULL, group = NULL),
               colour = "grey40", linewidth = 0.5, inherit.aes = FALSE) +
  # bracket right tick (above D3 bar)
  geom_segment(data = brack,
               aes(x = x_d3-0.12, xend = x_d3-0.12,
                   y = y_top - 0.4, yend = y_top,
                   fill = NULL, group = NULL),
               colour = "grey40", linewidth = 0.5, inherit.aes = FALSE) +
  # OR + *** label above bracket centre
  geom_text(data = brack,
            aes(x = x_mid, y = y_top + 0.8,
                label = or_text,
                fill = NULL, group = NULL),
            colour = "#E67E22", size = 2.9, fontface = "bold",
            lineheight = 0.85, inherit.aes = FALSE) +
  # p-value below OR label (smaller, grey)
  geom_text(data = brack,
            aes(x = x_mid, y = y_top + 2.2,
                label = "***",
                fill = NULL, group = NULL),
            colour = "grey45", size = 2.9, fontface = "bold", inherit.aes = FALSE) +
  scale_fill_manual(values = TP_COLS, name = NULL,
                    labels = c(D0 = sprintf("All D0 peaks (n=%s)", fmtn(d0_total)), D3 = sprintf("All D3 peaks (n=%s)", fmtn(d3_total)))) +
  scale_y_continuous(labels = function(x) paste0(x, "%"),
                     expand = expansion(mult = c(0, 0.26))) +
  labs(x = NULL,
       y = "% of HDAC3 peaks at heptad loci",
       title = "D3 HDAC3 is specifically enriched at heptad-primed loci",
       subtitle = sprintf("%% of all D0 peaks (%s D0-only + %s Shared = %s) vs all D3 peaks (%s D3-only + %s Shared = %s)\noverlapping heptad co-bound sites",
                          fmtn(n_d0only), fmtn(n_sh), fmtn(d0_total), fmtn(n_d3only), fmtn(n_sh), fmtn(d3_total))) +
  theme_bw(base_size = 11, base_family = "Helvetica") +
  theme(
    plot.title    = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 8, colour = "grey40"),
    axis.text.x   = element_text(face = "bold", size = 10),
    legend.position = "top"
  )

# ── Panel B: Odds ratio (D3 vs D0) ───────────────────────────────────────────
p_or <- ggplot(fisher_res,
               aes(x = OR, y = fct_rev(heptad_lab))) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey60", linewidth = 0.4) +
  geom_segment(aes(x = 1, xend = OR, yend = heptad_lab),
               colour = "#E67E22", linewidth = 1, alpha = 0.5) +
  geom_point(aes(size = log10q), colour = "#E67E22", alpha = 0.9) +
  geom_text(aes(label = sprintf("%s\nOR=%.1f", sig_label, OR)),
            nudge_x = 0.3, size = 3.2, hjust = 0, lineheight = 0.9) +
  scale_size_continuous(range = c(4, 9),
                        name  = expression(-log[10]*"(q)"),
                        breaks = c(100, 150, 200, 240)) +
  scale_x_continuous(limits = c(0.5, 8), expand = expansion(mult = c(0.02, 0.15))) +
  labs(x = "Odds ratio (D3 vs D0 enrichment at heptad loci)",
       y = NULL,
       title = sprintf("D3 HDAC3 is %sx more enriched at heptad loci than D0", or_rng),
       subtitle = "Fisher exact test, two-sided | BH-corrected q-value (3 thresholds) | D3 vs D0 peaks") +
  theme_classic(base_size = 11, base_family = "Helvetica") +
  theme(
    plot.title    = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 8, colour = "grey40"),
    axis.text.y   = element_text(face = "bold", size = 10),
    legend.position = "right"
  )

# ── Panel C: Summary annotation ───────────────────────────────────────────────
summ <- tribble(
  ~label,                                        ~value,       ~bold,
  "All D0 HDAC3 peaks",                          sprintf("%s  (%s D0-only + %s Shared)", fmtn(d0_total), fmtn(n_d0only), fmtn(n_sh)), FALSE,
  "All D3 HDAC3 peaks",                          sprintf("%s  (%s D3-only + %s Shared)", fmtn(d3_total), fmtn(n_d3only), fmtn(n_sh)), FALSE,
  "D0 peaks at heptad >=4 loci",                  sprintf("%s (%.1f%%)", fmtn(h4_d0$n_heptad), h4_d0$pct),  FALSE,
  "D3 peaks at heptad >=4 loci",                  sprintf("%s (%.1f%%)", fmtn(h4_d3$n_heptad), h4_d3$pct),  TRUE,
  "D3 vs D0 enrichment at heptad >=4",            sprintf("OR = %.1fx,  q = %.1e (BH)", or4$OR, or4$q_val),  TRUE,
  "Interpretation",                              "D3 HDAC3 redistributes from broad\nblanket (D0) to targeted heptad brake (D3)", TRUE
) %>%
  mutate(row = row_number())

p_summ <- ggplot(summ) +
  geom_text(aes(x = 0.02, y = -row,
                label = label,
                fontface = ifelse(bold, "bold", "plain")),
            hjust = 0, size = 3.2, colour = "grey20") +
  geom_text(aes(x = 0.55, y = -row,
                label = value,
                colour = ifelse(bold, "#E67E22", "grey50"),
                fontface = ifelse(bold, "bold", "plain")),
            hjust = 0, size = 3.2) +
  scale_colour_identity() +
  scale_x_continuous(limits = c(0, 1.3)) +
  scale_y_continuous(limits = c(-nrow(summ) - 0.5, -0.5)) +
  labs(title = "Key statistics") +
  theme_void(base_family = "Helvetica") +
  theme(
    plot.title = element_text(face = "bold", size = 11, hjust = 0,
                              margin = margin(b = 8)),
    panel.border = element_rect(fill = NA, colour = "grey85", linewidth = 0.4)
  )

# ── Assemble ──────────────────────────────────────────────────────────────────
final <- (p_pct | p_or) / p_summ +
  plot_layout(heights = c(2, 1)) +
  plot_annotation(
    title    = "HDAC3 undergoes heptad-directed redistribution from D0 to D3",
    subtitle = paste0(
      sprintf("D0 HDAC3: broad, blanket occupancy (%s peaks; %.1f%% at heptad>=4)  |  ", fmtn(d0_total), h4_d0$pct),
      sprintf("D3 HDAC3: sharply redistributed to heptad-primed enhancers (%s peaks; %.1f%% at heptad>=4; OR=%.1fx)",
              fmtn(d3_total), h4_d3$pct, or4$OR)
    ),
    theme = theme(
      plot.title    = element_text(face = "bold", size = 13, family = "Helvetica"),
      plot.subtitle = element_text(size = 8, colour = "grey40", family = "Helvetica")
    )
  )

cairo_pdf("figures/output/25_hdac3_d3_heptad_enrichment.pdf", width = 13, height = 10)
print(final)
dev.off()

png("figures/output/25_hdac3_d3_heptad_enrichment.png", width = 13, height = 10,
    units = "in", res = 300, type = "cairo")
print(final)
dev.off()

cat("\nSaved -> figures/output/25_hdac3_d3_heptad_enrichment.pdf\n")
