#!/usr/bin/env Rscript
# 29_wt_histone_upset.R
# WT histone mark co-occurrence at HDAC3-bound chromatin

suppressPackageStartupMessages({
  library(tidyverse)
  library(UpSetR)
})

dir.create("figures/output", showWarnings = FALSE)

CAT_COLS <- c("D0-only" = "#2C3E50", "Shared" = "grey50", "D3-only" = "#E67E22")
MARKS    <- c("H3K4me3", "H3K27ac", "H3K9la", "H3K9ac")

# ── Load HDAC3 peaks ──────────────────────────────────────────────────────────
read_bed3 <- function(f, cat) {
  read_tsv(f, col_names = c("chr","start","end"), col_types = "cii",
           comment = "#") %>%
    mutate(category = cat,
           peak_id  = paste0(cat, "_", row_number()))
}

d0    <- read_bed3("hdac3_d0_only_peaks.bed", "D0-only")
sh    <- read_bed3("hdac3_shared_peaks.bed",  "Shared")
d3    <- read_bed3("hdac3_d3_only_peaks.bed", "D3-only")
hdac3 <- bind_rows(d0, sh, d3)
N_TOTAL <- nrow(hdac3)

# ── Bedtools: flag each peak for each WT mark ─────────────────────────────────
tmp_hdac <- tempfile(fileext = ".bed")
write_tsv(hdac3 %>% select(chr, start, end, peak_id, category),
          tmp_hdac, col_names = FALSE)

# ── Mark source files ─────────────────────────────────────────────────────────
# K27ac         : MACS2 no-IgG consensus (consensus_peaks_no_IgG/k27ac_*).
# K4me3         : MACS2 no-IgG, regions called in BOTH replicates (R1 & R2), as
#                 in 55_fate_geneset_gain.R. (consensus_peaks_no_IgG/k4me3_* is
#                 the June 16 SEACR call WITH IgG — not used; switched 2026-10-27.)
# K9ac  / K9la  : SEACR broad no-IgG, filtered to count==2 (both replicates).
#
#   The old consensus_peaks_no_IgG/k9{ac,la}_wt.consensus.bed files are the
#   SEACR+IgG calls (1,929 K9ac / 938 K9la WT peaks). README flags these as
#   unusable — IgG over-subtracts broad signal. Correct source is
#   consensus_peaks_broad_no_igg/ count==2 (63,728 K9ac / 41,071 K9la).
#
#   NOTE: these are deliberately NOT intersected with K4me3 u K27ac active
#   regions here. That filter is standard elsewhere in the project, but in a
#   co-occurrence plot it is circular — it would force K9ac/K9la to overlap
#   K4me3/K27ac by construction and inflate the co-marked bars.
#
# Since 2026-11-30 the sets above are read pre-built and filtered (chr1-22, X, Y;
# ENCODE hg38 blacklist v2 removed) from histone_peaks_filtered/, made by
# figures/00_build_histone_peaks.R. Must match 30_ko_histone_upset.R.

mark_files <- c(
  H3K4me3 = "histone_peaks_filtered/k4me3_wt.bed",
  H3K27ac = "histone_peaks_filtered/k27ac_wt.bed",
  H3K9la  = "histone_peaks_filtered/k9la_wt.bed",
  H3K9ac  = "histone_peaks_filtered/k9ac_wt.bed"
)

flag_peaks <- function(mark_file) {
  tmp_out <- tempfile(fileext = ".bed")
  system2("bedtools", c("intersect", "-a", tmp_hdac, "-b", mark_file, "-u"),
          stdout = tmp_out)
  ids <- read_tsv(tmp_out, col_names = c("chr","start","end","peak_id","cat"),
                  col_types = "ciicc", show_col_types = FALSE)$peak_id
  file.remove(tmp_out)
  ids
}

flag_list <- map(mark_files, flag_peaks)
invisible(file.remove(tmp_hdac))

# ── Build binary matrix ───────────────────────────────────────────────────────
# Keep the unfiltered matrix so unmarked peaks can be reported — the UpSet
# itself can only show peaks carrying >=1 mark, and those are the minority.
mat_all <- hdac3 %>%
  select(peak_id, category) %>%
  mutate(H3K4me3 = peak_id %in% flag_list$H3K4me3,
         H3K27ac = peak_id %in% flag_list$H3K27ac,
         H3K9la  = peak_id %in% flag_list$H3K9la,
         H3K9ac  = peak_id %in% flag_list$H3K9ac,
         any_mark = H3K4me3 | H3K27ac | H3K9la | H3K9ac,
         category = as.character(category))

mat <- mat_all %>% filter(any_mark)

# Per-category marked / unmarked tallies
tally <- mat_all %>%
  group_by(category) %>%
  summarise(n_total    = n(),
            n_marked   = sum(any_mark),
            n_unmarked = sum(!any_mark),
            pct_unmarked = 100 * n_unmarked / n_total,
            .groups = "drop")

getv <- function(cat_name, col) tally[[col]][tally$category == cat_name]

N_D0 <- getv("D0-only", "n_marked")
N_SH <- getv("Shared",  "n_marked")
N_D3 <- getv("D3-only", "n_marked")

N_MARKED   <- sum(mat_all$any_mark)
N_UNMARKED <- N_TOTAL - N_MARKED
PCT_UNMARK <- 100 * N_UNMARKED / N_TOTAL

cat(sprintf("With >=1 WT mark: D0=%d  Sh=%d  D3=%d  (of %d total)\n",
            N_D0, N_SH, N_D3, N_TOTAL))
cat(sprintf("NO WT mark      : %d (%.1f%%)  |  D0-only %.1f%%  Shared %.1f%%  D3-only %.1f%% unmarked\n",
            N_UNMARKED, PCT_UNMARK,
            getv("D0-only", "pct_unmarked"),
            getv("Shared",  "pct_unmarked"),
            getv("D3-only", "pct_unmarked")))

upset_df <- mat %>%
  mutate(H3K4me3 = as.integer(H3K4me3),
         H3K27ac = as.integer(H3K27ac),
         H3K9la  = as.integer(H3K9la),
         H3K9ac  = as.integer(H3K9ac)) %>%
  as.data.frame()

subtitle <- sprintf(
  paste0(
    "SHOWN: %s peaks with >=1 WT mark (%.1f%% of %s HDAC3 peaks).",
    "   D0-only n=%s  |  Shared n=%s  |  D3-only n=%s\n",
    "NOT SHOWN: %s peaks (%.1f%%) carry no active mark",
    "   -   unmarked by category:  D0-only %.1f%%  |  Shared %.1f%%  |  D3-only %.1f%%"
  ),
  format(N_MARKED, big.mark = ","), 100 - PCT_UNMARK, format(N_TOTAL, big.mark = ","),
  format(N_D0, big.mark = ","), format(N_SH, big.mark = ","), format(N_D3, big.mark = ","),
  format(N_UNMARKED, big.mark = ","), PCT_UNMARK,
  getv("D0-only", "pct_unmarked"),
  getv("Shared",  "pct_unmarked"),
  getv("D3-only", "pct_unmarked")
)

# elements() uses data["col"] (data.frame) in %in% — returns nothing; use [[]] instead
cat_query <- function(data, val) data[["category"]] == val

upset_args <- list(
  data            = upset_df,
  sets            = MARKS,
  order.by        = "freq",
  decreasing      = TRUE,
  mb.ratio        = c(0.6, 0.4),
  number.angles   = 0,
  text.scale      = c(1.3, 1.1, 1.1, 1, 1.2, 1.1),
  point.size      = 3,
  line.size       = 1,
  main.bar.color  = "grey50",
  mainbar.y.label = "Intersection Size",
  sets.x.label    = "Set Size",
  queries = list(
    list(query      = cat_query,
         params     = list("D0-only"),
         color      = CAT_COLS[["D0-only"]],
         active     = TRUE,
         query.name = "HDAC3-released (D0-only)"),
    list(query      = cat_query,
         params     = list("Shared"),
         color      = CAT_COLS[["Shared"]],
         active     = TRUE,
         query.name = "Retained"),
    list(query      = cat_query,
         params     = list("D3-only"),
         color      = CAT_COLS[["D3-only"]],
         active     = TRUE,
         query.name = "HDAC3-acquired (D3-only)")
  ),
  query.legend = "top"
)

wrap_block <- function(s) paste(unlist(lapply(strsplit(s, "\n")[[1]], function(l) strwrap(trimws(l), width = 50))), collapse = "\n")
cairo_pdf("figures/output/upset_wt_marks_hdac3.pdf", width = 12, height = 6.5, onefile = FALSE)   # UpSetR opens a new page; keep only the plot page
do.call(upset, upset_args)
grid::grid.text(
  wrap_block(paste0("WT histone mark co-occurrence at HDAC3-bound chromatin\n", subtitle)),
  x = 0.01, y = 0.97, just = c("left", "top"),   # empty top-left corner, clear of the bars
  gp = grid::gpar(fontsize = 8.5, col = "grey30", lineheight = 1.1)
)
dev.off()

png("figures/output/upset_wt_marks_hdac3.png",
    width = 12, height = 6.5, units = "in", res = 200)
do.call(upset, upset_args)
grid::grid.text(
  wrap_block(paste0("WT histone mark co-occurrence at HDAC3-bound chromatin\n", subtitle)),
  x = 0.01, y = 0.97, just = c("left", "top"),   # empty top-left corner, clear of the bars
  gp = grid::gpar(fontsize = 8.5, col = "grey30", lineheight = 1.1)
)
dev.off()

cat("Saved figures/output/upset_wt_marks_hdac3.pdf\n")
