# fst_auto_03_global_jackknife.R  (v1, 14 Dec 2026)
# Autosomal F_ST rerun (record log section 5), stage 3b: genome-wide Hudson F_ST and 95% CI per pair.
# Input: the 5-Mb block sums written by fst_auto_02_fst.sh
#   <base>/<pair>/fst_by_scaffold/<pair>_HiC_scaffold_N_blocks5Mb.tsv
#   columns: scaffold, block, start, end, nsites, sumA, sumB
# Global F_ST = sum(A) / sum(B) over all autosomal sites (ratio of averages = the weighted value of realSFS fst stats).
# CI: weighted block jackknife (delete-one 5-Mb block, weighted by sites per block; Busing et al. 1999, as used in
#     ADMIXTOOLS), SE from the pseudovalues, 95% CI = estimate +/- 1.96 SE. Blocks never span two scaffolds.
#     Refs: Busing FMTA, Meijer E, van der Leeden R (1999) Delete-m jackknife for unequal m. Stat Comput 9:3-8
#           (check volume/pages); Patterson N et al. (2012) Ancient admixture in human history. Genetics 192:1065-1093;
#           Hinkley DV (1977) Jackknifing in unbalanced situations. Technometrics 19:285-292.
# Checks: all 20 scaffolds present for every pair; per-scaffold sum(A)/sum(B) equals the fst stats weighted value
#         (<pair>_HiC_scaffold_N_global.txt, last column) to 1e-5.
# Run (base R only, no packages):
#   Rscript fst_auto_03_global_jackknife.R /scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes/fst_auto
# Writes to <base>: fst_auto_global_jackknife.tsv (one row per pair), fst_auto_by_scaffold.tsv (per pair x scaffold).

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1) args[1] else
  "/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes/fst_auto"
pairs <- c("GoM142_ATL8", "GoM142_ATL6", "GoM142_ETP4", "ATL8_ETP4")
role  <- c("main", "sensitivity (ATL6)", "GoM vs ETP", "ATL vs ETP")

wjack <- function(A, B, m) {            # A, B: block sums; m: sites per block
  n <- sum(m); g <- length(m)
  est  <- sum(A) / sum(B)
  loo  <- (sum(A) - A) / (sum(B) - B)   # estimate without block j
  h    <- n / m
  jk   <- g * est - sum((1 - m / n) * loo)
  tau  <- h * est - (h - 1) * loo       # pseudovalues
  se   <- sqrt(sum((tau - jk)^2 / (h - 1)) / g)
  c(fst = est, fst_jk = jk, se = se, lo = est - 1.96 * se, hi = est + 1.96 * se, nblocks = g, nsites = n)
}

glob <- list(); bysc <- list()
for (i in seq_along(pairs)) {
  p <- pairs[i]; d <- file.path(base, p, "fst_by_scaffold")
  if (!dir.exists(d)) { message("Skipping ", p, ": ", d, " not found"); next }
  f <- file.path(d, sprintf("%s_HiC_scaffold_%d_blocks5Mb.tsv", p, 1:20))
  miss <- f[!file.exists(f)]
  if (length(miss)) stop(p, ": missing block files for ", length(miss), " scaffold(s), e.g. ", basename(miss[1]))
  bl <- do.call(rbind, lapply(f, read.table, sep = "\t",
                              col.names = c("scaffold", "block", "start", "end", "nsites", "sumA", "sumB")))
  # per-scaffold values and check against fst stats
  sc <- aggregate(cbind(nsites, sumA, sumB) ~ scaffold, data = bl, FUN = sum)
  sc$fst_print <- sc$sumA / sc$sumB
  sc$fst_stats <- sapply(sc$scaffold, function(s) {
    g <- read.table(file.path(d, sprintf("%s_%s_global.txt", p, s)))
    as.numeric(g[nrow(g), ncol(g)]) })
  bad <- abs(sc$fst_print - sc$fst_stats) > 1e-5
  if (any(bad)) stop(p, ": block sums do not reproduce fst stats for ", paste(sc$scaffold[bad], collapse = ", "))
  sc$pair <- p
  sc <- sc[order(as.integer(sub("HiC_scaffold_", "", sc$scaffold))), ]
  bysc[[p]] <- sc[, c("pair", "scaffold", "nsites", "sumA", "sumB", "fst_print", "fst_stats")]
  glob[[p]] <- data.frame(pair = p, role = role[i], t(wjack(bl$sumA, bl$sumB, bl$nsites)))
}
if (!length(glob)) stop("No pair folders found under ", base)
glob <- do.call(rbind, glob); bysc <- do.call(rbind, bysc)
write.table(glob, file.path(base, "fst_auto_global_jackknife.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(bysc, file.path(base, "fst_auto_by_scaffold.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nGenome-wide autosomal Hudson F_ST (ratio of averages), weighted 5-Mb block jackknife:\n")
out <- glob
out$fst <- sprintf("%.6f", out$fst); out$se <- sprintf("%.6f", out$se)
out$CI95 <- sprintf("%.6f to %.6f", glob$lo, glob$hi)
out$nsites <- format(out$nsites, big.mark = ",", scientific = FALSE)
print(out[, c("pair", "role", "fst", "se", "CI95", "nblocks", "nsites")], row.names = FALSE)
cat("\nPer-scaffold F_ST range:\n")
for (p in unique(bysc$pair)) { x <- bysc$fst_print[bysc$pair == p]
cat(sprintf("  %-12s %.6f to %.6f (all 20 match fst stats)\n", p, min(x), max(x))) }
cat("\nWritten to", base, "\n")
