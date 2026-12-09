#!/usr/bin/env Rscript
# 36_notch_rbpj_hdac3_k9ac_s2p_enrichr.R
# EnrichR on genes linked to NOTCH1+RBPJ+HDAC3 co-occupied sites that have
# H3K9ac in KO cells, where the nearest gene also has S2P KO at an exon.
#
# Evidence layers:
#   (1) HDAC3 peak overlaps BOTH NOTCH1 and RBPJ ChIP-Atlas peaks
#   (2) That peak also has H3K9ac KO signal
#   (3) The nearest gene has an S2P KO peak at ≥1 exon
#
# NOTCH1 / RBPJ ChIP-Atlas paths (blood cell types, aggregated):
NOTCH1_BED <- "/Users/vinothkumarrajan/Claude_workdirectory/GXYLT2_public_loci/Oth.Bld.05.NOTCH1.AllCell.bed"
RBPJ_BED   <- "/Users/vinothkumarrajan/Claude_workdirectory/GXYLT2_public_loci/Oth.Bld.05.RBPJ.AllCell.bed"

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(GenomicRanges)
  library(TxDb.Hsapiens.UCSC.hg38.knownGene)
  library(org.Hs.eg.db)
  library(tidyverse)
  library(patchwork)
  library(enrichR)
})
select <- dplyr::select

dir.create("figures/output", showWarnings = FALSE)
dir.create("figures/data",   showWarnings = FALSE)

ENRICHR_DBS <- c(
  "GO_Biological_Process_2023",
  "KEGG_2021_Human",
  "MSigDB_Hallmark_2020",
  "Reactome_2022"
)

std_chroms <- paste0("chr", c(1:22, "X", "Y"))

# ── Helper: read a BED file, stripping track/browser header lines ──────────────
read_bed <- function(f) {
  lines <- readLines(f, warn = FALSE)
  data_lines <- lines[!grepl("^track|^browser|^#", lines) & nchar(trimws(lines)) > 0]
  read_tsv(I(data_lines), col_names = c("chr","start","end"),
           col_types = "cii", show_col_types = FALSE)
}

# ─────────────────────────────────────────────────────────────────────────────
# 1. Build gene annotation from TxDb
# ─────────────────────────────────────────────────────────────────────────────
cat("Building gene annotation from TxDb...\n")
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene

gene_bodies <- genes(txdb)
sym_map <- suppressMessages(
  AnnotationDbi::select(org.Hs.eg.db,
                        keys    = names(gene_bodies),
                        keytype = "ENTREZID",
                        columns = "SYMBOL")
)
gene_bodies$symbol <- sym_map$SYMBOL[match(names(gene_bodies), sym_map$ENTREZID)]
gene_bodies$entrez <- names(gene_bodies)
gene_bodies <- keepSeqlevels(gene_bodies,
                              intersect(seqlevels(gene_bodies), std_chroms),
                              pruning.mode = "coarse")
gene_bodies <- gene_bodies[!is.na(gene_bodies$symbol)]
cat(sprintf("Gene bodies: %d\n", length(gene_bodies)))

# Exons collapsed per gene (for S2P overlap)
cat("Extracting exons per gene...\n")
exon_by_gene <- exonsBy(txdb, by = "gene")
exon_by_gene <- keepSeqlevels(exon_by_gene,
                               intersect(seqlevels(exon_by_gene), std_chroms),
                               pruning.mode = "coarse")
exon_flat <- unlist(GenomicRanges::reduce(exon_by_gene))
exon_flat$entrez <- names(exon_flat)

# ─────────────────────────────────────────────────────────────────────────────
# 2. S2P KO peaks — genes with S2P at any exon
# ─────────────────────────────────────────────────────────────────────────────
cat("Loading S2P KO consensus peaks...\n")
s2p_df <- read_tsv("consensus_peaks_no_IgG/s2p_ko.consensus.bed",
                    col_names = c("chr","start","end"), col_types = "cii",
                    show_col_types = FALSE)
s2p_gr  <- GRanges(seqnames = s2p_df$chr,
                    ranges   = IRanges(s2p_df$start, s2p_df$end))
seqlevelsStyle(s2p_gr) <- "UCSC"
s2p_gr <- keepSeqlevels(s2p_gr,
                          intersect(seqlevels(s2p_gr), std_chroms),
                          pruning.mode = "coarse")
cat(sprintf("S2P KO peaks: %d\n", length(s2p_gr)))

s2p_hits   <- findOverlaps(exon_flat, s2p_gr)
s2p_entrez <- unique(exon_flat$entrez[queryHits(s2p_hits)])
s2p_sym_tbl <- sym_map[sym_map$ENTREZID %in% s2p_entrez, ]
s2p_symbols  <- unique(s2p_sym_tbl$SYMBOL)
s2p_symbols  <- s2p_symbols[!is.na(s2p_symbols)]
cat(sprintf("Genes with S2P KO at exon: %d\n", length(s2p_symbols)))

# ─────────────────────────────────────────────────────────────────────────────
# 3. Load and clean ChIP-Atlas BED files (strip track header)
# ─────────────────────────────────────────────────────────────────────────────
cat("Loading NOTCH1 and RBPJ ChIP-Atlas peaks...\n")
notch1_df <- read_bed(NOTCH1_BED)
rbpj_df   <- read_bed(RBPJ_BED)

notch1_gr <- GRanges(seqnames = notch1_df$chr,
                      ranges   = IRanges(notch1_df$start, notch1_df$end))
rbpj_gr   <- GRanges(seqnames = rbpj_df$chr,
                      ranges   = IRanges(rbpj_df$start, rbpj_df$end))
seqlevelsStyle(notch1_gr) <- "UCSC"
seqlevelsStyle(rbpj_gr)   <- "UCSC"
cat(sprintf("NOTCH1 peaks: %d  |  RBPJ peaks: %d\n",
            length(notch1_gr), length(rbpj_gr)))

# ─────────────────────────────────────────────────────────────────────────────
# 4. HDAC3 peaks → intersect with NOTCH1 AND RBPJ → flag H3K9ac
# ─────────────────────────────────────────────────────────────────────────────
cat("Loading HDAC3 peaks...\n")
read_hdac3 <- function(f, cat_name) {
  read_bed(f) %>%
    mutate(category = cat_name,
           peak_id  = paste0(cat_name, "_", row_number()))
}

hdac3 <- bind_rows(
  read_hdac3("hdac3_d0_only_peaks.bed", "D0-only"),
  read_hdac3("hdac3_shared_peaks.bed",  "Shared"),
  read_hdac3("hdac3_d3_only_peaks.bed", "D3-only")
)
cat(sprintf("Total HDAC3 peaks: %d\n", nrow(hdac3)))

hdac3_gr <- GRanges(seqnames = hdac3$chr,
                     ranges   = IRanges(hdac3$start, hdac3$end),
                     peak_id  = hdac3$peak_id,
                     category = hdac3$category)
seqlevelsStyle(hdac3_gr) <- "UCSC"

# Flag peaks overlapping NOTCH1 and/or RBPJ
has_notch1 <- countOverlaps(hdac3_gr, notch1_gr) > 0
has_rbpj   <- countOverlaps(hdac3_gr, rbpj_gr)   > 0
has_both   <- has_notch1 & has_rbpj

cat(sprintf("HDAC3 peaks overlapping NOTCH1+RBPJ (both): %d\n", sum(has_both)))

notch_rbpj_hdac3_gr <- hdac3_gr[has_both]
cat(sprintf("  D0-only: %d  |  Shared: %d  |  D3-only: %d\n",
            sum(notch_rbpj_hdac3_gr$category == "D0-only"),
            sum(notch_rbpj_hdac3_gr$category == "Shared"),
            sum(notch_rbpj_hdac3_gr$category == "D3-only")))

# Flag H3K9ac KO overlap using bedtools
tmp_nr <- tempfile(fileext = ".bed")
write_tsv(
  as.data.frame(notch_rbpj_hdac3_gr) %>%
    transmute(chr = as.character(seqnames), start, end = end - 1L,
              peak_id, category),
  tmp_nr, col_names = FALSE
)

tmp_k9ac_out <- tempfile(fileext = ".bed")
system2("bedtools",
        c("intersect", "-a", tmp_nr,
          "-b", "consensus_peaks_no_IgG/k9ac_ko.consensus.bed", "-u"),
        stdout = tmp_k9ac_out)
k9ac_ids <- read_tsv(tmp_k9ac_out,
                      col_names = c("chr","start","end","peak_id","category"),
                      col_types = "ciicc", show_col_types = FALSE)$peak_id
file.remove(tmp_nr); file.remove(tmp_k9ac_out)

# Subset to H3K9ac+ peaks
k9ac_gr <- notch_rbpj_hdac3_gr[notch_rbpj_hdac3_gr$peak_id %in% k9ac_ids]
cat(sprintf("NOTCH1+RBPJ+HDAC3 peaks with H3K9ac KO: %d\n", length(k9ac_gr)))

# ─────────────────────────────────────────────────────────────────────────────
# 5. Nearest gene for each H3K9ac+ NOTCH1+RBPJ+HDAC3 peak
# ─────────────────────────────────────────────────────────────────────────────
cat("Finding nearest gene...\n")
k9ac_gr_std <- keepSeqlevels(k9ac_gr,
                               intersect(seqlevels(k9ac_gr), std_chroms),
                               pruning.mode = "coarse")

near_hits <- distanceToNearest(k9ac_gr_std, gene_bodies, ignore.strand = TRUE)
peak_gene <- tibble(
  peak_id      = k9ac_gr_std$peak_id[queryHits(near_hits)],
  category     = k9ac_gr_std$category[queryHits(near_hits)],
  nearest_gene = gene_bodies$symbol[subjectHits(near_hits)],
  dist_to_gene = mcols(near_hits)$distance
)

# ─────────────────────────────────────────────────────────────────────────────
# 6. Filter: nearest gene must have S2P KO at exon
# ─────────────────────────────────────────────────────────────────────────────
peak_gene <- peak_gene %>%
  mutate(s2p_at_exon = nearest_gene %in% s2p_symbols)

cat(sprintf("Peaks with nearest S2P gene: %d / %d (%.1f%%)\n",
            sum(peak_gene$s2p_at_exon), nrow(peak_gene),
            100 * mean(peak_gene$s2p_at_exon)))

write_tsv(peak_gene, "figures/data/36_notch_rbpj_hdac3_k9ac_s2p_genes.tsv")
cat("Saved figures/data/36_notch_rbpj_hdac3_k9ac_s2p_genes.tsv\n")

clean <- function(g) {
  g[!is.na(g) & g != "" & g != "." &
      !grepl("^LOC|^MIR|^RP[0-9]|^LINC|^AC[0-9]|^C[0-9]+orf", g)]
}

gene_list <- peak_gene %>%
  filter(s2p_at_exon) %>%
  pull(nearest_gene) %>%
  unique() %>%
  clean()

cat(sprintf("Final gene list: %d unique genes\n", length(gene_list)))

# ─────────────────────────────────────────────────────────────────────────────
# 7. EnrichR
# ─────────────────────────────────────────────────────────────────────────────
enrichr_cache <- "figures/data/36_enrichr_notch_rbpj_hdac3_k9ac.tsv"

if (file.exists(enrichr_cache)) {
  cat("Loading cached enrichR results...\n")
  enrichr_all <- read_tsv(enrichr_cache, show_col_types = FALSE)
} else {
  cat("Running enrichR...\n")
  setEnrichrSite("Enrichr")
  res <- enrichr(gene_list, ENRICHR_DBS)
  enrichr_all <- map_dfr(names(res), function(db) {
    if (nrow(res[[db]]) == 0) return(tibble())
    res[[db]] %>%
      as_tibble() %>%
      select(Term, Overlap, P.value, Adjusted.P.value, Odds.Ratio, Combined.Score, Genes) %>%
      mutate(database = db)
  })
  write_tsv(enrichr_all, enrichr_cache)
  cat(sprintf("Saved → %s\n", enrichr_cache))
}

cat(sprintf("EnrichR results: %d rows\n", nrow(enrichr_all)))

# ─────────────────────────────────────────────────────────────────────────────
# 8. Figure — lollipop plot (all databases combined)
# ─────────────────────────────────────────────────────────────────────────────
shorten_term <- function(x) {
  x <- sub(" R-HSA-[0-9]+$", "", x)
  x <- sub(" \\(GO:[0-9]+\\)$", "", x)
  ifelse(nchar(x) > 52, paste0(substr(x, 1, 49), "..."), x)
}

DB_COLS <- c(
  "GO: Biological Process" = "#8E44AD",
  "KEGG"                   = "#1A5276",
  "MSigDB Hallmark"        = "#117A65",
  "Reactome"               = "#B7950B"
)

DB_LABELS <- c(
  "GO_Biological_Process_2023" = "GO: Biological Process",
  "KEGG_2021_Human"            = "KEGG",
  "MSigDB_Hallmark_2020"       = "MSigDB Hallmark",
  "Reactome_2022"              = "Reactome"
)

# Top 8 per database, deduped across databases by keeping highest OR per term

shorten_term <- function(x) {
  x <- sub(" R-HSA-[0-9]+$", "", x)
  x <- sub(" \\(GO:[0-9]+\\)$", "", x)
  ifelse(nchar(x) > 52, paste0(substr(x, 1, 49), "..."), x)
}

DB_COLS <- c(
  "GO: Biological Process" = "#8E44AD",
  "KEGG"                   = "#1A5276",
  "MSigDB Hallmark"        = "#117A65",
  "Reactome"               = "#B7950B"
)

DB_LABELS <- c(
  "GO_Biological_Process_2023" = "GO: Biological Process",
  "KEGG_2021_Human"            = "KEGG",
  "MSigDB_Hallmark_2020"       = "MSigDB Hallmark",
  "Reactome_2022"              = "Reactome"
)

# Top 8 per database combined, sorted by significance
top_terms <- enrichr_all %>%
  filter(Adjusted.P.value < 0.05, Odds.Ratio < 1e6) %>%
  mutate(
    term_short = shorten_term(Term),
    neg_log10p = pmin(-log10(pmax(Adjusted.P.value, 1e-30)), 30),
    db_label   = factor(DB_LABELS[database], levels = names(DB_COLS))
  ) %>%
  group_by(database) %>%
  slice_min(Adjusted.P.value, n = 8, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(neg_log10p) %>%
  mutate(term_short = factor(term_short, levels = unique(term_short)))

fig <- ggplot(top_terms,
              aes(x = neg_log10p, y = term_short, colour = db_label)) +
  geom_segment(aes(x = 0, xend = neg_log10p,
                   y = term_short, yend = term_short),
               linewidth = 0.7, alpha = 0.6) +
  geom_point(aes(size = neg_log10p), alpha = 0.9) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed",
             colour = "grey50", linewidth = 0.4) +
  scale_colour_manual(values = DB_COLS, name = "Database") +
  scale_size_continuous(name = "-log10(adj.p)",
                        range = c(2, 7), breaks = c(2, 3, 4)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(
    x     = "-log10(adj.p)",
    y     = NULL,
    title = "NOTCH1+RBPJ+HDAC3 x H3K9ac (KO): pathway enrichment",
    subtitle = sprintf(
      "%d genes | HDAC3 x NOTCH1 x RBPJ x H3K9ac KO x S2P KO at exon | adj.p < 0.05",
      length(gene_list)
    )
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title         = element_text(face = "bold", size = 13),
    plot.subtitle      = element_text(size = 9, colour = "grey40"),
    axis.text.y        = element_text(size = 9),
    axis.text.x        = element_text(size = 9),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    legend.position    = "right"
  )

ggsave("figures/output/36_notch_rbpj_hdac3_k9ac_enrichr.pdf", fig,
       width = 9, height = 8, device = cairo_pdf)
ggsave("figures/output/36_notch_rbpj_hdac3_k9ac_enrichr.png", fig,
       width = 9, height = 8, dpi = 200)
cat("Saved figures/output/36_notch_rbpj_hdac3_k9ac_enrichr.pdf\n")

# ── Print top hits ─────────────────────────────────────────────────────────────
cat("\n── Top enrichR hits (adj.p < 0.05) ────────────────────────────────────\n")
enrichr_all %>%
  filter(Adjusted.P.value < 0.05, Odds.Ratio < 1e6) %>%
  mutate(term_short = shorten_term(Term),
         OR   = round(Odds.Ratio, 1),
         padj = formatC(Adjusted.P.value, format = "e", digits = 1),
         db   = DB_LABELS[database]) %>%
  group_by(database) %>%
  slice_min(Adjusted.P.value, n = 5, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(Adjusted.P.value) %>%
  select(db, term_short, OR, padj) %>%
  as.data.frame() %>%
  print(row.names = FALSE)

cat("\nDone.\n")
