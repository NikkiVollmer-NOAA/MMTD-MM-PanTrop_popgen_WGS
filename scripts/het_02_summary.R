# het_02_summary.R  (v3, 16 Dec 2026; v2 15 Dec, v1 the same day)
# v3: optional second argument = a file of animal IDs to leave out (one per line, # = comment). Used for the
#   library-artefact list (decided NV 16 Dec 2026): the union of the two lists made before these results, the 12 PCA
#   'July 2009' / kinship-hub libraries (2 Dec) and the 14 repeat-enriched high-Y females (1 Dec), file
#   het_exclude_library.txt. Without it the output is unchanged; with it the outputs get the suffix _exclLib.
# v2: reports the achieved depth after downsampling (het_01 v2, column depth_achieved): its range across animals and
#   by region, and the Spearman correlation of heterozygosity with it (should be close to 0).
# Individual heterozygosity (record log section 5; design decided NV 15 Dec 2026): where do the ATL animals fall
# among GoM animals? Input: het_01_individual.sh results (saf_autosomes/het_auto/<ID>_het.tsv), all animals
# downsampled to 5x with the 2-10-read filter, so depth differences cannot drive the comparison.
# For each version (unmasked = main, repeat-masked = robustness):
#   - GoM distribution: median, 2.5-97.5% range, min-max (134 GoM animals >= 5x);
#   - each of the 9 ATL animals (incl. 7Satt013): value, rank among GoM, and the two-sided share of GoM animals at
#     least as far from the GoM median: (b + 1) / (n_GoM + 1) (as the permutation tests; descriptive per animal);
#   - group comparison, the 8 unrelated ATL animals (ATL8, as in F_ST) vs GoM: Wilcoxon rank-sum test (two-sided);
#   - check: Spearman correlation of heterozygosity with the animals' original depth (after downsampling it should
#     be close to 0; a clear correlation would mean depth still matters).
# Run:  module load R/4.6.1; Rscript het_02_summary.R [het_auto folder] [exclusion list]
# Writes het_auto/het_summary.tsv (all animals), het_atl_vs_gom.tsv and het_plot.pdf.

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1) args[1] else
  "/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes/het_auto"
tab <- file.path(dirname(dirname(base)), "het_depths.tsv")
excl <- if (length(args) >= 2) { x <- trimws(sub("#.*", "", readLines(args[2]))); x[x != ""] } else character(0)
suf <- if (length(excl)) "_exclLib" else ""

f <- list.files(base, pattern = "_het\\.tsv$", full.names = TRUE)
r <- do.call(rbind, lapply(f, read.delim))
h <- read.delim(tab); h <- h[h$keep_5x %in% c(TRUE, "TRUE"), ]
miss <- setdiff(h$Sample, r$ID)
if (length(miss)) stop(length(miss), " animal(s) without a result, e.g. ", paste(head(miss, 5), collapse = ", "))
stopifnot(nrow(r) == nrow(h), !anyDuplicated(r$ID), !anyNA(r$het_unmasked), !anyNA(r$het_masked), !anyNA(r$depth_achieved))
r$region <- ifelse(r$group == "GoM142", "GoM", "ATL")
gom <- r[r$region == "GoM", ]; atl <- r[r$region == "ATL", ]
stopifnot(nrow(gom) == sum(h$group == "GoM142"), nrow(atl) == sum(h$group != "GoM142"))
if (length(excl)) {
  inn <- intersect(excl, r$ID)
  cat(sprintf("Leaving out %d of %d listed animals (the rest are not among the >= 5x animals): %s\n",
              length(inn), length(excl), paste(inn, collapse = ", ")))
  cat(sprintf("  of which ATL: %s\n", paste(intersect(inn, atl$ID), collapse = ", ")))
  r <- r[!r$ID %in% excl, ]; gom <- r[r$region == "GoM", ]; atl <- r[r$region == "ATL", ]
}

cat(sprintf("Achieved depth after downsampling (sites kept): all %.2f-%.2fx (median %.2f); GoM median %.2f, ATL median %.2f\n",
            min(r$depth_achieved), max(r$depth_achieved), median(r$depth_achieved),
            median(r$depth_achieved[r$group == "GoM142"]), median(r$depth_achieved[r$group != "GoM142"])))
res <- list()
for (v in c("het_unmasked", "het_masked")) {
  g <- gom[[v]]; med <- median(g); n <- length(g)
  q <- quantile(g, c(0.025, 0.975), names = FALSE)
  cat(sprintf("\n== %s: GoM (n = %d) median %.6f, 2.5-97.5%% %.6f to %.6f, range %.6f to %.6f\n",
              sub("het_", "", v), n, med, q[1], q[2], min(g), max(g)))
  for (i in order(atl[[v]])) {
    x <- atl[[v]][i]; b <- sum(abs(g - med) >= abs(x - med))
    res[[length(res) + 1]] <- data.frame(version = sub("het_", "", v), ID = atl$ID[i], group = atl$group[i],
      depth_table = atl$depth_table[i], het = x, rank_among_GoM = sum(g < x) + 1, n_GoM = n, share_as_extreme = (b + 1) / (n + 1))
    cat(sprintf("  %-9s %-14s depth %5.1fx  het %.6f  rank %3d of %d (GoM + this animal)  two-sided share %.3f\n",
                atl$ID[i], atl$group[i], atl$depth_table[i], x, sum(g < x) + 1, n + 1, (b + 1) / (n + 1)))
  }
  a8 <- atl[[v]][atl$group == "ATL8"]
  w <- wilcox.test(a8, g)
  cat(sprintf("  ATL8 (n = %d) median %.6f vs GoM %.6f: Wilcoxon p = %.3f\n", length(a8), median(a8), med, w$p.value))
  ct <- cor.test(r[[v]], r$depth_table, method = "spearman", exact = FALSE)
  cat(sprintf("  check: heterozygosity vs original depth, Spearman rho = %.2f (p = %.3g), all %d animals\n", ct$estimate, ct$p.value, nrow(r)))
  ca <- cor.test(r[[v]], r$depth_achieved, method = "spearman", exact = FALSE)
  cat(sprintf("  check: heterozygosity vs achieved depth, Spearman rho = %.2f (p = %.3g)\n", ca$estimate, ca$p.value))
  res[[length(res)]]$wilcox_ATL8_p <- w$p.value
}
res <- do.call(rbind, lapply(res, function(x) { if (is.null(x$wilcox_ATL8_p)) x$wilcox_ATL8_p <- NA; x }))
write.table(r, file.path(base, paste0("het_summary", suf, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(res, file.path(base, paste0("het_atl_vs_gom", suf, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

pdf(file.path(base, paste0("het_plot", suf, ".pdf")), width = 10, height = 4.5)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 2, 1))
for (v in c("het_unmasked", "het_masked")) {
  set.seed(1)
  plot(jitter(rep(1, nrow(gom)), 3), gom[[v]], xlim = c(0.5, 2.5), ylim = range(r[[v]]), xaxt = "n", pch = 16, col = "grey60",
       xlab = "", ylab = paste("heterozygosity,", sub("het_", "", v), "(5x)"))
  axis(1, at = 1:2, labels = c("GoM", "ATL"))
  points(rep(2, nrow(atl)), atl[[v]], pch = 16, col = "#c0392b")
  text(rep(2.08, nrow(atl)), atl[[v]], atl$ID, adj = 0, cex = 0.7)
  abline(h = median(gom[[v]]), lty = 2, col = "grey40")
}
plot(r$depth_table, r$het_unmasked, log = "x", pch = 16, col = ifelse(r$region == "ATL", "#c0392b", "grey60"),
     xlab = "original autosomal depth (x, log)", ylab = "heterozygosity, unmasked (5x)")
invisible(dev.off())
cat("\nWritten to", base, "\n")
