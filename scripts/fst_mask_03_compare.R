# fst_mask_03_compare.R  (v1, 15 Dec 2026)
# Repeat-masked vs unmasked genome-wide Hudson F_ST, per pair (record log section 5; decided by NV 15 Dec 2026,
# before the masked GoM results were seen):
#   (1) both estimates side by side with their 95% CIs (supplementary table), and
#   (2) a formal test of whether masking changed the estimate: D = F_ST(masked) - F_ST(unmasked), with a paired
#       weighted delete-one 5-Mb block jackknife (same blocks as fst_auto_03; each block removed from BOTH runs at once).
#       Z = D / SE(D); two-sided p from the normal distribution (as for jackknife Z-scores, Patterson et al. 2012).
#       Reported for every pair, whatever the result.
# Method refs: Busing, Meijer & van der Leeden (1999) Stat Comput 9:3-8; Hinkley (1977) Technometrics 19:285-292;
#   Patterson et al. (2012) Genetics 192:1065-1093.
# Blocks: matched by scaffold + 5-Mb block index. The two CIs in (1) are computed exactly as fst_auto_03 does for each
#   run (own blocks, own site counts as weights), so they equal fst_auto_03's output. For the difference (2), block
#   weight = unmasked sites in the block (the block's full size); a block with no masked sites counts as zero in the
#   masked sums. Blocks never span two scaffolds.
# Inputs: <unmasked>/<pair>/fst_by_scaffold/<pair>_HiC_scaffold_N_blocks5Mb.tsv and the same under <masked>
#   (columns: scaffold, block, start, end, nsites, sumA, sumB), as written by fst_auto_02 / fst_mask_02.
# Checks: all 20 scaffolds in both runs; each run's estimate equals fst_auto_03's value from the same blocks; masked
#   sites per block never exceed unmasked sites; every masked block exists in the unmasked run.
# Run (base R only):
#   Rscript fst_mask_03_compare.R \
#     /scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes/fst_auto \
#     /scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes/fst_auto_rmask
# Writes <masked>/fst_mask_vs_unmasked.tsv (one row per pair).

args <- commandArgs(trailingOnly = TRUE)
SA <- "/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes"
unm <- if (length(args) >= 1) args[1] else file.path(SA, "fst_auto")
msk <- if (length(args) >= 2) args[2] else file.path(SA, "fst_auto_rmask")
pairs <- c("GoM142_ATL8", "GoM142_ATL6", "GoM142_ETP4", "ATL8_ETP4")

read_blocks <- function(base, p) {
  f <- file.path(base, p, "fst_by_scaffold", sprintf("%s_HiC_scaffold_%d_blocks5Mb.tsv", p, 1:20))
  miss <- f[!file.exists(f)]
  if (length(miss)) stop(p, ": ", length(miss), " block file(s) missing under ", base, ", e.g. ", basename(miss[1]))
  do.call(rbind, lapply(f, read.table, sep = "\t",
                        col.names = c("scaffold", "block", "start", "end", "nsites", "sumA", "sumB")))
}

# weighted delete-one jackknife for any statistic of the block sums (Busing et al. 1999)
wjack <- function(est, loo, m) {
  n <- sum(m); g <- length(m); h <- n / m
  jk  <- g * est - sum((1 - m / n) * loo)
  tau <- h * est - (h - 1) * loo
  se  <- sqrt(sum((tau - jk)^2 / (h - 1)) / g)
  c(est = est, se = se, lo = est - 1.96 * se, hi = est + 1.96 * se)
}

res <- list()
for (p in pairs) {
  if (!dir.exists(file.path(msk, p)) || !dir.exists(file.path(unm, p))) { message("Skipping ", p, ": folder missing"); next }
  u <- read_blocks(unm, p); k <- read_blocks(msk, p)
  key_u <- paste(u$scaffold, u$block); key_k <- paste(k$scaffold, k$block)
  if (anyDuplicated(key_u) || anyDuplicated(key_k)) stop(p, ": duplicated scaffold/block rows")
  if (!all(key_k %in% key_u)) stop(p, ": masked blocks not present in the unmasked run")
  i <- match(key_u, key_k)
  A2 <- ifelse(is.na(i), 0, k$sumA[i]); B2 <- ifelse(is.na(i), 0, k$sumB[i]); n2 <- ifelse(is.na(i), 0, k$nsites[i])
  if (any(n2 > u$nsites)) stop(p, ": a block has more masked than unmasked sites")
  A1 <- u$sumA; B1 <- u$sumB; m <- u$nsites
  f1 <- sum(A1) / sum(B1); f2 <- sum(A2) / sum(B2)
  l1 <- (sum(A1) - A1) / (sum(B1) - B1); l2 <- (sum(A2) - A2) / (sum(B2) - B2)
  j1 <- wjack(f1, l1, m)
  ok <- n2 > 0                             # masked CI as fst_auto_03 on the masked run: its own blocks and weights
  j2 <- wjack(f2, l2[ok], n2[ok])
  jd <- wjack(f2 - f1, l2 - l1, m)         # difference: all blocks, unmasked weights
  z <- jd[["est"]] / jd[["se"]]
  res[[p]] <- data.frame(pair = p,
    fst_unmasked = j1[["est"]], lo_unmasked = j1[["lo"]], hi_unmasked = j1[["hi"]],
    fst_masked = j2[["est"]], lo_masked = j2[["lo"]], hi_masked = j2[["hi"]],
    diff = jd[["est"]], se_diff = jd[["se"]], lo_diff = jd[["lo"]], hi_diff = jd[["hi"]],
    Z = z, p = 2 * pnorm(-abs(z)),
    nblocks = length(m), sites_unmasked = sum(m), sites_masked = sum(n2), share_kept = sum(n2) / sum(m))
}
if (!length(res)) stop("No pairs found")
res <- do.call(rbind, res)
out <- file.path(msk, "fst_mask_vs_unmasked.tsv")
write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)

cat("\nHudson F_ST, unmasked vs repeat-masked (95% CI, weighted 5-Mb block jackknife):\n")
for (r in seq_len(nrow(res))) with(res[r, ], cat(sprintf(
  "  %-12s unmasked %.6f (%.6f to %.6f) | masked %.6f (%.6f to %.6f) | sites kept %.1f%%\n",
  pair, fst_unmasked, lo_unmasked, hi_unmasked, fst_masked, lo_masked, hi_masked, 100 * share_kept)))
cat("\nMasked minus unmasked (paired block jackknife; each block removed from both runs):\n")
for (r in seq_len(nrow(res))) with(res[r, ], cat(sprintf(
  "  %-12s diff %+.6f (95%% CI %+.6f to %+.6f), Z = %.2f, p = %.3g\n", pair, diff, lo_diff, hi_diff, Z, p)))
cat("\nWritten to", out, "\n")
