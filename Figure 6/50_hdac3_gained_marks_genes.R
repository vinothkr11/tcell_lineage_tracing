#!/usr/bin/env Rscript
# 50_hdac3_gained_marks_genes.R
# Exploratory, no S2P: which HDAC3-bound sites gain an activation mark in HDAC3 Y298F, and which genes are
# they next to?
# Rules (as scripts 47/48):
#   Peaks        all filtered HDAC3 peaks (chr1-22, X, Y; ENCODE blacklist removed): D0-only, Shared, D3-only.
#   Marks        activation marks H3K27ac, H3K9ac, H3K4me3 ("activation gained" = any of the three);
#                H3K9la reported separately.
#   Window       fixed 300 bp centred on each HDAC3 peak; all fragments (duplicates kept).
#   Change       per donor spike-in-scaled log2 Y298F/WT (pseudocount 1); gained = >=2x in BOTH donors.
#   Testable     >=10 fragments over the four libraries (per mark).
#   Gene         nearest gene TSS (longest transcript per gene) within 50 kb; distance kept.
#   Comparisons  genes of peaks gaining activation vs genes of testable HDAC3 peaks that do not gain:
#                lineage list (figures/data/lineage_gene_dictionary.tsv) and D3 scRNA fate bias
#                (mast-biased / T-biased), Fisher's exact test.
# Outputs: figures/data/50_hdac3_peaks_marks.tsv.gz (per peak), 50_gained_genes.tsv (per gene),
#          50_summary_by_category.tsv, 50_fate_bias_tests.tsv
#
# Run from hdac_cuttag/:  Rscript figures/50_hdac3_gained_marks_genes.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })

CR <- "cluster_runs_2026-06-18"; CH <- paste0("chr", c(1:22, "X", "Y")); S <- c("wt_R1", "wt_R2", "ko_R1", "ko_R2")
WIN <- 300L; MINF <- 10L; MAXD <- 50000L
MARKS <- list(H3K27ac = c("narrow", "k27ac"), H3K9ac = c("broad", "k9ac"), H3K4me3 = c("narrow", "k4me3"), H3K9la = c("broad", "k9la"))
ACT <- c("H3K27ac", "H3K9ac", "H3K4me3")

rd <- function(f, cat) { d <- fread(f, header = FALSE, select = 1:3, col.names = c("chr", "start", "end")); d[, category := cat] }
pk <- rbind(rd("hdac3_d0_only_peaks.bed", "D0-only"), rd("hdac3_shared_peaks.bed", "Shared"), rd("hdac3_d3_only_peaks.bed", "D3-only"))
pk[, peak := .I]
ctr <- (pk$start + 1L + pk$end) %/% 2L
win <- GRanges(pk$chr, IRanges(ctr - WIN %/% 2L + 1L, ctr + WIN %/% 2L))

spike <- function(run, key, s) {
  l <- readLines(file.path(CR, sprintf("results_%s_no_igg/spikein/log/%s_%s.spikein.bowtie2.log", run, key, s)))
  g <- function(p) as.numeric(sub("^\\s*(\\d+).*", "\\1", grep(p, l, value = TRUE, fixed = TRUE)[1]))
  g("aligned concordantly exactly 1 time") + g("aligned concordantly >1 times")
}
for (m in names(MARKS)) {
  run <- MARKS[[m]][1]; key <- MARKS[[m]][2]
  cnt <- sapply(S, function(s) {
    d <- fread(file.path(CR, sprintf("results_%s_no_igg/03_peak_calling/06_fragments_from_bams/%s_%s.frags.cut.bed", run, key, s)),
               select = 1:3, col.names = c("chr", "start", "end"), showProgress = FALSE)[chr %in% CH]
    tabulate(subjectHits(findOverlaps(GRanges(d$chr, IRanges(d$start + 1L, d$end)), win)), nbins = length(win))
  })
  sp <- sapply(S, function(s) spike(run, key, s))
  l1 <- log2(((cnt[, "ko_R1"] + 1) / sp["ko_R1"]) / ((cnt[, "wt_R1"] + 1) / sp["wt_R1"]))
  l2 <- log2(((cnt[, "ko_R2"] + 1) / sp["ko_R2"]) / ((cnt[, "wt_R2"] + 1) / sp["wt_R2"]))
  tst <- rowSums(cnt) >= MINF
  pk[, (paste0(m, "_testable")) := tst]
  pk[, (paste0(m, "_lfc_D1")) := round(l1, 3)]; pk[, (paste0(m, "_lfc_D2")) := round(l2, 3)]
  pk[, (paste0(m, "_gained")) := tst & l1 > 1 & l2 > 1]
  pk[, (paste0(m, "_lost")) := tst & l1 < -1 & l2 < -1]
  message(m, " done")
}
pk[, act_testable := Reduce(`|`, .SD), .SDcols = paste0(ACT, "_testable")]
pk[, act_gained := Reduce(`|`, .SD), .SDcols = paste0(ACT, "_gained")]
pk[, act_marks_gained := apply(.SD, 1, function(r) paste(ACT[r], collapse = "+")), .SDcols = paste0(ACT, "_gained")]

# nearest gene
g <- fread("igv/genes.bed.bed.gz", header = FALSE, select = c(1:4, 6), col.names = c("chr", "start", "end", "gene", "strand"))[chr %in% CH]
g <- g[, span := end - start][order(-span)][!duplicated(gene)]
tss <- GRanges(g$chr, IRanges(ifelse(g$strand == "+", g$start + 1L, g$end), width = 1L))
nn <- distanceToNearest(win, tss)
pk[queryHits(nn), `:=`(gene = g$gene[subjectHits(nn)], tss_dist_kb = round(mcols(nn)$distance / 1000, 1))]
pk[tss_dist_kb > MAXD / 1000, gene := NA]
fwrite(pk, "figures/data/50_hdac3_peaks_marks.tsv.gz", sep = "\t")

# ── summary by HDAC3 category ─────────────────────────────────────────────────
summ <- rbindlist(lapply(c("D0-only", "Shared", "D3-only", "All"), function(k) {
  x <- if (k == "All") pk else pk[category == k]
  r <- data.table(category = k, peaks = nrow(x), act_testable = sum(x$act_testable), act_gained = sum(x$act_gained),
                  pct_act_gained = round(100 * sum(x$act_gained) / sum(x$act_testable), 1),
                  genes_of_gained = uniqueN(x[act_gained == TRUE & !is.na(gene), gene]))
  for (m in names(MARKS)) r[[paste0(m, "_pct_gained")]] <- round(100 * sum(x[[paste0(m, "_gained")]]) / sum(x[[paste0(m, "_testable")]]), 1)
  r
}))
fwrite(summ, "figures/data/50_summary_by_category.tsv", sep = "\t")

# ── genes: gained vs not ──────────────────────────────────────────────────────
lin  <- fread("figures/data/lineage_gene_dictionary.tsv")
mast <- fread("data_D3_Myeloidcell.csv")$gene; tcel <- fread("data_D3_Tcell.csv")$gene
gg <- pk[act_testable == TRUE & !is.na(gene), .(
  peaks = .N, peaks_gained = sum(act_gained),
  categories = paste(sort(unique(category)), collapse = ", "),
  categories_gained = paste(sort(unique(category[act_gained])), collapse = ", "),
  marks_gained = paste(sort(unique(unlist(strsplit(act_marks_gained[act_gained], "+", fixed = TRUE)))), collapse = ", "),
  max_lfc_K27ac = max(pmin(H3K27ac_lfc_D1, H3K27ac_lfc_D2)), max_lfc_K9ac = max(pmin(H3K9ac_lfc_D1, H3K9ac_lfc_D2)),
  max_lfc_K4me3 = max(pmin(H3K4me3_lfc_D1, H3K4me3_lfc_D2)), min_dist_kb = min(tss_dist_kb)), by = gene]
gg[, gained := peaks_gained > 0]
gg <- merge(gg, lin, by = "gene", all.x = TRUE); gg[is.na(lineage), lineage := "Other"]
gg[, scRNA_D3_bias := fcase(gene %in% mast, "mast-biased", gene %in% tcel, "T-biased", default = "")]
setorder(gg, -gained, lineage, gene)
fwrite(gg, "figures/data/50_gained_genes.tsv", sep = "\t")

ft <- function(sel, label, sub = gg) {
  a <- sub[gained == TRUE]; b <- sub[gained == FALSE]
  f <- fisher.test(matrix(c(sum(sel(a)), sum(!sel(a)), sum(sel(b)), sum(!sel(b))), 2))
  data.table(test = label, genes_gained = nrow(a), hits_gained = sum(sel(a)), pct_gained = round(100 * mean(sel(a)), 2),
             genes_not = nrow(b), hits_not = sum(sel(b)), pct_not = round(100 * mean(sel(b)), 2),
             OR = round(unname(f$estimate), 2), p = signif(f$p.value, 3))
}
tests <- rbind(
  ft(function(d) d$scRNA_D3_bias == "mast-biased", "D3 scRNA mast-biased"),
  ft(function(d) d$scRNA_D3_bias == "T-biased", "D3 scRNA T-biased"),
  rbindlist(lapply(sort(unique(lin$lineage)), function(L) ft(function(d) d$lineage == L, paste("Lineage list:", L)))))
tests[, fdr := signif(p.adjust(p, "BH"), 3)]
fwrite(tests, "figures/data/50_fate_bias_tests.tsv", sep = "\t")

options(width = 220)
cat("\n=== HDAC3 peaks gaining an activation mark (>=2x both donors), by category ===\n"); print(summ)
cat("\n=== Genes next to gaining peaks vs genes next to non-gaining testable peaks ===\n"); print(tests)
cat("\n=== Lineage-list genes next to gaining HDAC3 peaks ===\n")
print(gg[gained == TRUE & lineage != "Other", .(gene, lineage, categories_gained, marks_gained, peaks_gained, min_dist_kb, scRNA_D3_bias)][order(lineage, gene)])
cat("\n=== Lineage-list genes next to testable HDAC3 peaks that do NOT gain ===\n")
print(gg[gained == FALSE & lineage != "Other", .(gene, lineage, categories, min_dist_kb, scRNA_D3_bias)][order(lineage, gene)])
