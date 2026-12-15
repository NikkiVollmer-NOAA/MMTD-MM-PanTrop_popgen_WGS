# div_04_pi_difference.R  (v1, 15 Dec 2026)
# pi rerun (record log section 5), step 4 (decided NV 15 Dec 2026): do two groups differ in nucleotide diversity?
# For each pair (the F_ST pairs: GoM142-ATL8 main, GoM142-ATL6, GoM142-ETP4, ATL8-ETP4):
#   difference d = pi_1 - pi_2, each pi = sum(tP) / sum(nSites) (ratio of sums, as div_03_summary.R);
#   SE and 95% CI from a weighted delete-one block jackknife over the same 5-Mb blocks as the F_ST and pi CIs: block j
#   is removed from BOTH groups at once, so the SE accounts for the two groups sharing the same genomic regions.
#   Block weight m_j = mean number of sites with data of the two groups in block j (Busing et al. 1999, delete-m
#   jackknife for unequal m; as fst_auto_03_global_jackknife.R). Z = d / SE with a two-sided normal p-value, as block
#   jackknife Z-scores are used for f-statistics (Patterson et al. 2012, Genetics 192:1065-1093).
#   Blocks: the non-overlapping 50-kb windows of div_02_thetas.sh (.win50k.pestPG) summed into 5-Mb blocks (never across
#   scaffolds); only blocks present in both groups are used. All values here come from these blocks (they hold ~99.9%
#   of the sites); the whole-scaffold values of div_03_summary.R are printed alongside as a check (they must agree to
#   within 1%).
# Run:  module load R/4.6.1; Rscript div_04_pi_difference.R [div_auto folder]
# Writes div_auto/div_pi_difference.tsv.

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1) args[1] else
  "/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes/div_auto"
BLOCK <- 5e6
pairs <- list(c("GoM142", "ATL8", "main"), c("GoM142", "ATL6", "sensitivity (ATL6)"),
              c("GoM142", "ETP4", "GoM vs ETP"), c("ATL8", "ETP4", "ATL vs ETP"))

rdp <- function(f) {
  x <- read.table(f, sep = "\t", comment.char = "#", header = FALSE, stringsAsFactors = FALSE)
  stopifnot(ncol(x) == 14)
  data.frame(chr = x[, 2], center = as.numeric(x[, 3]), tP = as.numeric(x[, 5]), nSites = as.numeric(x[, 14]))
}
blocks <- function(g, kind) {
  f <- file.path(base, g, sprintf("%s_HiC_scaffold_%d.%s.pestPG", g, 1:20, kind))
  miss <- f[!file.exists(f)]
  if (length(miss)) stop(g, ": ", length(miss), " .pestPG file(s) missing, e.g. ", basename(miss[1]))
  z <- do.call(rbind, lapply(f, rdp))
  if (kind == "whole") return(z)
  z$block <- paste(z$chr, floor(z$center / BLOCK))
  aggregate(cbind(tP, nSites) ~ block, data = z, FUN = sum)
}
wjack <- function(est, loo, m) {               # delete-one weighted jackknife (Busing et al. 1999), as fst_auto_03
  n <- sum(m); g <- length(m); h <- n / m
  jk <- g * est - sum((1 - m / n) * loo); tau <- h * est - (h - 1) * loo
  sqrt(sum((tau - jk)^2 / (h - 1)) / g)
}

out <- list()
for (p in pairs) {
  a <- blocks(p[1], "win50k"); b <- blocks(p[2], "win50k")
  ab <- merge(a, b, by = "block", suffixes = c("_1", "_2"))
  stopifnot(nrow(ab) >= 0.99 * min(nrow(a), nrow(b)), all(ab$nSites_1 > 0), all(ab$nSites_2 > 0))
  P1 <- sum(ab$tP_1); N1 <- sum(ab$nSites_1); P2 <- sum(ab$tP_2); N2 <- sum(ab$nSites_2)
  d <- P1 / N1 - P2 / N2
  loo <- (P1 - ab$tP_1) / (N1 - ab$nSites_1) - (P2 - ab$tP_2) / (N2 - ab$nSites_2)
  se <- wjack(d, loo, (ab$nSites_1 + ab$nSites_2) / 2)
  w1 <- blocks(p[1], "whole"); w2 <- blocks(p[2], "whole")
  pw1 <- sum(w1$tP) / sum(w1$nSites); pw2 <- sum(w2$tP) / sum(w2$nSites)
  if (abs(P1 / N1 / pw1 - 1) > 0.01 || abs(P2 / N2 / pw2 - 1) > 0.01) stop(paste(p[1:2], collapse = "-"), ": block pi differs from whole-scaffold pi by > 1%")
  z <- d / se
  out[[length(out) + 1]] <- data.frame(pair = paste(p[1:2], collapse = "-"), role = p[3],
    pi_1 = P1 / N1, pi_2 = P2 / N2, diff = d, rel_diff = d / (P2 / N2), se = se, lo = d - 1.96 * se, hi = d + 1.96 * se,
    Z = z, p = 2 * pnorm(-abs(z)), nblocks = nrow(ab), pi_1_whole = pw1, pi_2_whole = pw2)
}
out <- do.call(rbind, out)
write.table(out, file.path(base, "div_pi_difference.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("Difference in nucleotide diversity (pi_1 - pi_2), weighted 5-Mb block jackknife (blocks removed from both groups):\n")
for (i in seq_len(nrow(out))) with(out[i, ], cat(sprintf(
  "  %-12s %-19s pi %.6f vs %.6f  diff %+.6f (%+.1f%%)  95%% CI %+.6f to %+.6f  Z %+.2f  p %.3g  (%d blocks)\n",
  pair, role, pi_1, pi_2, diff, 100 * rel_diff, lo, hi, Z, p, nblocks)))
cat("Block-based pi agrees with the whole-scaffold values of div_03 to within 1% for every group.\n")
