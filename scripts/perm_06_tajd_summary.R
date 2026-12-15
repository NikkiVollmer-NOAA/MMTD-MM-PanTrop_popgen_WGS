# perm_06_tajd_summary.R  (v1, 15 Dec 2026)
# Tajima's D at equal sample size (record log section 5; decided NV 15 Dec 2026): is ATL8's D typical of 8 random
# animals from the unrelated 150? Input: perm_05_tajd.sh results (perm_auto/tajd/draw_NN_tajd.tsv; draw 0 = ATL8).
# Which draws: exactly the draws used by the F_ST permutation test (perm_04_summary.R, perm_summary.tsv), so the
# number of random groups is fixed by the F_ST stopping rule, decided in advance, not by the D results.
# Test: two-sided permutation p = (b + 1) / (n + 1), b = random groups with |D - median(null D)| >= |D_ATL8 -
# median(null D)|, n = random groups (Phipson & Smyth 2010; logic as Hudson, Boos & Kaplan 1992). Also the range.
# If the F_ST test has not stopped yet, the output is marked PROVISIONAL and no p-value is given.
# Run on Sedna:  module load R/4.6.1; Rscript perm_06_tajd_summary.R [perm_auto folder]
# Writes <perm_auto>/tajd_summary.tsv and tajd_null_hist.pdf.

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
n <- nrow(nul); med <- median(nul$tajimaD)
b <- sum(abs(nul$tajimaD - med) >= abs(obs$tajimaD - med))
p <- (b + 1) / (n + 1)

cat(sprintf("ATL8 (scaffolds 1 + 10, %s sites): Tajima's D %.4f, pi %.6f\n", format(obs$sites, big.mark = ",", scientific = FALSE), obs$tajimaD, obs$pi))
cat(sprintf("Random groups of 8 (%d draws used by the F_ST test; %d contain no ATL animal): D median %.4f, range %.4f to %.4f; pi range %.6f to %.6f\n",
            n, sum(nul$n_ATL_in_A == 0), med, min(nul$tajimaD), max(nul$tajimaD), min(nul$pi), max(nul$pi)))
if (finished) {
  cat(sprintf("Two-sided permutation test: %d of %d random groups at least as far from the median as ATL8: p = (%d + 1)/(%d + 1) = %.3f (smallest possible %.3f)\n",
              b, n, b, n, p, 1 / (n + 1)))
} else {
  cat(sprintf("PROVISIONAL: the F_ST permutation test has not stopped yet (%d draws so far); no p-value until it has.\n", n))
  p <- NA
}
out <- rbind(cbind(role = "ATL8", obs), cbind(role = "random8", nul))
write.table(out, file.path(pd, "tajd_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
pdf(file.path(pd, "tajd_null_hist.pdf"), width = 6, height = 4.5)
hist(nul$tajimaD, breaks = 20, col = "grey85", border = "white", main = "", xlim = range(c(nul$tajimaD, obs$tajimaD)),
     xlab = "Tajima's D, scaffolds 1 + 10 (groups of 8)", ylab = "Random groups")
abline(v = obs$tajimaD, col = "#c0392b", lwd = 2)
mtext(sprintf("ATL8 (red); %d random groups; %s", n, if (is.na(p)) "provisional" else sprintf("p = %.3f", p)), side = 3, line = 0.5, cex = 0.8)
invisible(dev.off())
