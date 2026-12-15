# perm_06_tajd_summary.R  (v2, 15 Dec 2026; v1 the same day)
# v2 (decided NV 15 Dec 2026): pi is tested the same way as Tajima's D. Reason: the genome-wide pi of the four groups
#   follows group size (GoM142 0.00227 > ATL8 0.00222 > ATL6 0.00221 > ETP4 0.00216; ATL6 = ATL8 minus 2 animals is
#   lower than ATL8), so pi from genotype likelihoods is not comparable between groups of different size or make-up
#   (div_04_pi_difference.R: precise differences, Z 18-34, but not interpretable). ATL8 is compared with random
#   groups of 8 for both statistics.
# Tajima's D at equal sample size (record log section 5; decided NV 15 Dec 2026): is ATL8's D typical of 8 random
# animals from the unrelated 150? Input: perm_05_tajd.sh results (perm_auto/tajd/draw_NN_tajd.tsv; draw 0 = ATL8).
# Which draws: exactly the draws used by the F_ST permutation test (perm_04_summary.R, perm_summary.tsv), so the
# number of random groups is fixed by the F_ST stopping rule, decided in advance, not by the D results.
# Test, for Tajima's D and for pi separately: two-sided permutation p = (b + 1) / (n + 1), b = random groups with
# |x - median(null x)| >= |x_ATL8 - median(null x)|, n = random groups (Phipson & Smyth 2010; logic as Hudson, Boos &
# Kaplan 1992). Also the range.
# If the F_ST test has not stopped yet, the output is marked PROVISIONAL and no p-value is given.
# Run on Sedna:  module load R/4.6.1; Rscript perm_06_tajd_summary.R [perm_auto folder]
# Writes <perm_auto>/tajd_summary.tsv and tajd_null_hist.pdf (two panels: D, pi).

args <- commandArgs(trailingOnly = TRUE)
pd <- if (length(args) >= 1) args[1] else
  "/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes/perm_auto"
H <- 10; M <- 99

fs <- file.path(pd, "perm_summary.tsv")
if (!file.exists(fs)) stop("perm_summary.tsv not found: run perm_04_summary.R first")
used <- read.delim(fs)
stopifnot(identical(used$draw, seq_len(nrow(used))))
finished <- nrow(used) == M || (tail(used$cum_reaches, 1) >= H)

f <- list.files(file.path(pd, "tajd"), pattern = "^draw_[0-9]{2}_tajd\\.tsv$", full.names = TRUE)
r <- do.call(rbind, lapply(f, read.delim))
stopifnot(!anyDuplicated(r$draw), !anyNA(r$tajimaD))
if (!0 %in% r$draw) stop("ATL8 result (draw 0) missing - run perm_05_tajd.sh --array=0")
obs <- r[r$draw == 0, ]
miss <- setdiff(used$draw, r$draw)
if (length(miss)) stop("Tajima's D missing for draws used by the F_ST test: ", paste(miss, collapse = ","))
nul <- r[r$draw %in% used$draw, ]; nul <- nul[order(nul$draw), ]
n <- nrow(nul)
ptest <- function(x, o) { med <- median(x); b <- sum(abs(x - med) >= abs(o - med)); c(med = med, b = b, p = (b + 1) / (n + 1)) }
tD <- ptest(nul$tajimaD, obs$tajimaD); tP <- ptest(nul$pi, obs$pi)

cat(sprintf("ATL8 (scaffolds 1 + 10, %s sites): Tajima's D %.4f, pi %.6f\n", format(obs$sites, big.mark = ",", scientific = FALSE), obs$tajimaD, obs$pi))
cat(sprintf("Random groups of 8 (%d draws used by the F_ST test; %d contain no ATL animal):\n", n, sum(nul$n_ATL_in_A == 0)))
cat(sprintf("  Tajima's D: median %.4f, range %.4f to %.4f\n", tD["med"], min(nul$tajimaD), max(nul$tajimaD)))
cat(sprintf("  pi:         median %.6f, range %.6f to %.6f\n", tP["med"], min(nul$pi), max(nul$pi)))
if (finished) {
  cat(sprintf("Two-sided permutation tests (%d random groups; smallest possible p %.3f):\n", n, 1 / (n + 1)))
  cat(sprintf("  Tajima's D: %d of %d at least as far from the median as ATL8: p = %.3f\n", tD["b"], n, tD["p"]))
  cat(sprintf("  pi:         %d of %d at least as far from the median as ATL8: p = %.3f\n", tP["b"], n, tP["p"]))
  p <- tD["p"]; pp <- tP["p"]
} else {
  cat(sprintf("PROVISIONAL: the F_ST permutation test has not stopped yet (%d draws so far); no p-values until it has.\n", n))
  p <- NA; pp <- NA
}
out <- rbind(cbind(role = "ATL8", obs), cbind(role = "random8", nul))
write.table(out, file.path(pd, "tajd_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
pdf(file.path(pd, "tajd_null_hist.pdf"), width = 10, height = 4.5)
par(mfrow = c(1, 2))
for (v in list(list("tajimaD", "Tajima's D", p), list("pi", "pi (per site)", pp))) {
  x <- nul[[v[[1]]]]; o <- obs[[v[[1]]]]
  hist(x, breaks = 20, col = "grey85", border = "white", main = "", xlim = range(c(x, o)),
       xlab = paste0(v[[2]], ", scaffolds 1 + 10 (groups of 8)"), ylab = "Random groups")
  abline(v = o, col = "#c0392b", lwd = 2)
  mtext(sprintf("ATL8 (red); %d random groups; %s", n, if (is.na(v[[3]])) "provisional" else sprintf("p = %.3f", v[[3]])), side = 3, line = 0.5, cex = 0.8)
}
invisible(dev.off())
