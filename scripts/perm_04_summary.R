# perm_04_summary.R  (v1, 15 Dec 2026)
# Permutation test of GoM vs ATL F_ST (record log section 5), step 4: stopping rule and p-value. Run after each batch.
# Test statistic: Hudson F_ST over scaffolds 1 + 10 (perm_03_fst.sh, column F_scaf1_10); draw 0 = observed GoM142 vs ATL8.
# A draw "reaches" the observed value if its F_ST >= observed (ties count, the conservative choice).
# Stopping rule (Besag & Clifford 1991, Biometrika 78:301-304), h = 10, M = 99, draws taken in the fixed order 1, 2, ...:
#   - stop at the draw l where the 10th draw reaching the observed value occurs: p = 10 / l;
#   - otherwise, after all 99 draws: p = (b + 1) / (99 + 1), b = number reaching it (Phipson & Smyth 2010, SAGMB 9:39).
# Results after the stopping draw are not used. Until a stop, the script says which batch to run next.
# Per-scaffold values are reported descriptively only (not tested).
# Run on Sedna:  module load R/4.6.1; Rscript perm_04_summary.R [perm_auto folder]
# Writes <perm_auto>/perm_summary.tsv (one row per draw used) and perm_null_hist.pdf.

args <- commandArgs(trailingOnly = TRUE)
pd <- if (length(args) >= 1) args[1] else
  "/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes/perm_auto"
H <- 10; M <- 99; BATCH <- 10

f <- list.files(file.path(pd, "fst"), pattern = "^draw_[0-9]{2}_result\\.tsv$", full.names = TRUE)
r <- do.call(rbind, lapply(f, read.delim))
stopifnot(nrow(r) == length(f), !anyDuplicated(r$draw), all(r$max_EM_iter < 100), !anyNA(r$F_scaf1_10))
if (!0 %in% r$draw) stop("observed result (draw 0) missing - run perm_03_fst.sh --array=0")
obs <- r[r$draw == 0, ]
stopifnot(obs$n_ATL_in_A == 8)
nul <- r[r$draw > 0, ]; nul <- nul[order(nul$draw), ]
n <- nrow(nul)
if (n == 0) stop("no draws finished yet")
if (!identical(nul$draw, seq_len(n)))
  stop("draws must be complete from 1 upward; missing: ", paste(setdiff(seq_len(max(nul$draw)), nul$draw), collapse = ","))

nul$reaches <- nul$F_scaf1_10 >= obs$F_scaf1_10
nul$cum_reaches <- cumsum(nul$reaches)
l <- which(nul$cum_reaches == H)[1]
if (!is.na(l)) {
  used <- nul[seq_len(l), ]; p <- H / l
  status <- sprintf("STOPPED at draw %d (10th draw reaching the observed value): p = 10/%d = %.3f (Besag & Clifford)", l, l, p)
} else if (n == M) {
  used <- nul; b <- sum(used$reaches); p <- (b + 1) / (M + 1)
  status <- sprintf("ALL 99 draws done, %d reach the observed value: p = (%d + 1)/100 = %.3f (Phipson & Smyth)", b, b, p)
} else {
  used <- nul; p <- NA
  nb <- n + 1; ne <- min(n + BATCH, M)
  status <- sprintf("CONTINUE: %d draws, %d reach the observed value; run draws %d-%d next (perm_02 tasks %d-%d, then perm_03 --array=%d-%d)",
                    n, sum(nul$reaches), nb, ne, 2 * nb - 1, 2 * ne, nb, ne)
}

cat(sprintf("Observed GoM142 vs ATL8, scaffolds 1 + 10: F_ST %.6f (scaffold 1 %.6f, scaffold 10 %.6f; %s sites)\n",
            obs$F_scaf1_10, obs$F_scaf1, obs$F_scaf10, format(obs$sites, big.mark = ",", scientific = FALSE)))
cat(sprintf("Null (%d draws used): mean %.6f, SD %.6f, range %.6f to %.6f\n", nrow(used),
            mean(used$F_scaf1_10), if (nrow(used) > 1) sd(used$F_scaf1_10) else NA,
            min(used$F_scaf1_10), max(used$F_scaf1_10)))
cat(sprintf("Per scaffold (descriptive): draws >= observed: scaffold 1 %d/%d, scaffold 10 %d/%d\n",
            sum(used$F_scaf1 >= obs$F_scaf1), nrow(used), sum(used$F_scaf10 >= obs$F_scaf10), nrow(used)))
cat(status, "\n")

write.table(used, file.path(pd, "perm_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
pdf(file.path(pd, "perm_null_hist.pdf"), width = 6, height = 4.5)
hist(used$F_scaf1_10, breaks = 20, col = "grey85", border = "white", main = "",
     xlim = range(c(used$F_scaf1_10, obs$F_scaf1_10)),
     xlab = expression(paste("Hudson ", F[ST], ", scaffolds 1 + 10")), ylab = "Random draws")
abline(v = obs$F_scaf1_10, col = "#c0392b", lwd = 2)
mtext(sprintf("observed GoM vs ATL (red); %d draws; %s", nrow(used),
              if (is.na(p)) "test not finished" else sprintf("p = %.3f", p)), side = 3, line = 0.5, cex = 0.8)
invisible(dev.off())
