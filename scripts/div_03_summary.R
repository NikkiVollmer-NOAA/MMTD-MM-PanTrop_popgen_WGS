# div_03_summary.R  (v1, 15 Dec 2026)
# pi and Tajima's D rerun (record log section 5; design decided NV 15 Dec 2026), step 3: genome-wide values per group.
# Input: div_02_thetas.sh output, div_auto/<group>/<group>_HiC_scaffold_N.{whole,win50k}.pestPG
#   (thetaStat columns: 1 window info, 2 Chr, 3 WinCenter, 4 tW, 5 tP, ..., 9 Tajima, ..., 14 nSites).
# Genome-wide values from the sums over all sites of scaffolds 1-20 (decided NV 15 Dec: ratio of sums, as the F_ST):
#   pi = sum(tP) / sum(nSites); theta_W = sum(tW) / sum(nSites);
#   Tajima's D from the summed tW and tP with Tajima's (1989) formula, n = 2 x animals chromosomes, the same
#   calculation thetaStat makes for each region (Korneliussen et al. 2013, BMC Bioinformatics 14:289).
#   Check: the formula must reproduce thetaStat's own Tajima's D for every scaffold (|difference| < 1e-3), so the
#   genome-wide D uses exactly thetaStat's definition.
#   Summing tW and tP over chromosomes for a genome-wide D is the ANGSD developers' advice (github.com/ANGSD/angsd,
#   issue #555); per-chromosome values and D are not averaged.
# 95% CI for pi: weighted delete-one block jackknife over 5-Mb blocks (all non-overlapping 50-kb windows summed into
#   5-Mb blocks, which never span two scaffolds), as fst_auto_03_global_jackknife.R (Busing et al. 1999).
# No window-level summary is reported (v1, decided NV 15 Dec 2026: no common minimum-sites rule for windows exists in
#   the literature, so only threshold-free genome-wide values are used; the 50-kb window files remain for plots).
# Tajima's D is compared between groups only at equal sample size (perm-based GoM-8 groups; separate script).
# Run:  module load R/4.6.1; Rscript div_03_summary.R [div_auto folder]
# Writes div_auto/div_genomewide.tsv and div_by_scaffold.tsv.

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1) args[1] else
  "/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes/div_auto"
saf  <- dirname(base)
groups <- c("GoM142", "ATL8", "ATL6", "ETP4")
BLOCK <- 5e6

tajD <- function(tW, tP, n) {                 # Tajima 1989; S = tW * a1
  i <- 1:(n - 1); a1 <- sum(1 / i); a2 <- sum(1 / i^2)
  b1 <- (n + 1) / (3 * (n - 1)); b2 <- 2 * (n^2 + n + 3) / (9 * n * (n - 1))
  c1 <- b1 - 1 / a1; c2 <- b2 - (n + 2) / (a1 * n) + a2 / a1^2
  e1 <- c1 / a1; e2 <- c2 / (a1^2 + a2)
  S <- tW * a1
  (tP - tW) / sqrt(e1 * S + e2 * S * (S - 1))
}
wjack <- function(A, B, m) {                  # as fst_auto_03: ratio sum(A)/sum(B), blocks weighted by m
  n <- sum(m); g <- length(m); est <- sum(A) / sum(B)
  loo <- (sum(A) - A) / (sum(B) - B); h <- n / m
  jk <- g * est - sum((1 - m / n) * loo); tau <- h * est - (h - 1) * loo
  se <- sqrt(sum((tau - jk)^2 / (h - 1)) / g)
  c(se = se, lo = est - 1.96 * se, hi = est + 1.96 * se, nblocks = g)
}
rdp <- function(f) {
  x <- read.table(f, sep = "\t", comment.char = "#", header = FALSE, stringsAsFactors = FALSE)
  stopifnot(ncol(x) == 14)
  data.frame(win = x[, 1], chr = x[, 2], center = as.numeric(x[, 3]), tW = as.numeric(x[, 4]),
             tP = as.numeric(x[, 5]), D = as.numeric(x[, 9]), nSites = as.numeric(x[, 14]))
}

glob <- list(); bysc <- list()
for (g in groups) {
  d <- file.path(base, g)
  if (!dir.exists(d)) { message("Skipping ", g, ": ", d, " not found"); next }
  nind <- length(grep(".", readLines(file.path(saf, paste0("bams_fst_", g, ".txt"))), value = TRUE))
  n <- 2 * nind
  fw <- file.path(d, sprintf("%s_HiC_scaffold_%d.whole.pestPG", g, 1:20))
  fz <- file.path(d, sprintf("%s_HiC_scaffold_%d.win50k.pestPG", g, 1:20))
  miss <- c(fw, fz)[!file.exists(c(fw, fz))]
  if (length(miss)) stop(g, ": ", length(miss), " .pestPG file(s) missing, e.g. ", basename(miss[1]))
  w <- do.call(rbind, lapply(fw, rdp))
  stopifnot(nrow(w) == 20, setequal(w$chr, paste0("HiC_scaffold_", 1:20)), all(w$nSites > 0))
  w$D_check <- mapply(tajD, w$tW, w$tP, MoreArgs = list(n = n))
  bad <- abs(w$D_check - w$D) > 1e-3
  if (any(bad)) stop(g, ": Tajima's D formula (n = ", n, ") does not reproduce thetaStat for ",
                     paste(w$chr[bad], collapse = ", "), " (e.g. ", w$D[bad][1], " vs ", w$D_check[bad][1], ")")
  z <- do.call(rbind, lapply(fz, rdp))
  z$block <- paste(z$chr, floor(z$center / BLOCK))
  bl <- aggregate(cbind(tP, tW, nSites) ~ block, data = z, FUN = sum)
  pi_jk <- wjack(bl$tP, bl$nSites, bl$nSites)
  glob[[g]] <- data.frame(group = g, animals = nind, sites = sum(w$nSites),
    pi = sum(w$tP) / sum(w$nSites), pi_se = pi_jk["se"], pi_lo = pi_jk["lo"], pi_hi = pi_jk["hi"],
    thetaW = sum(w$tW) / sum(w$nSites), tajimaD = tajD(sum(w$tW), sum(w$tP), n),
    win_sites_share = sum(z$nSites) / sum(w$nSites), nblocks = pi_jk["nblocks"])
  w$group <- g; w$pi <- w$tP / w$nSites; w$thetaW <- w$tW / w$nSites
  bysc[[g]] <- w[order(as.integer(sub("HiC_scaffold_", "", w$chr))), c("group", "chr", "nSites", "tW", "tP", "pi", "thetaW", "D", "D_check")]
}
if (!length(glob)) stop("No group folders found under ", base)
glob <- do.call(rbind, glob); bysc <- do.call(rbind, bysc)
write.table(glob, file.path(base, "div_genomewide.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(bysc, file.path(base, "div_by_scaffold.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("Genome-wide (scaffolds 1-20, sums over all sites); pi with weighted 5-Mb block jackknife 95% CI:\n")
for (i in seq_len(nrow(glob))) with(glob[i, ], cat(sprintf(
  "  %-7s n=%3d  sites %s  pi %.6f (%.6f to %.6f)  thetaW %.6f  Tajima's D %.3f  (jackknife: %d blocks holding %.4f of the sites)\n",
  group, animals, format(sites, big.mark = ",", scientific = FALSE), pi, pi_lo, pi_hi, thetaW, tajimaD,
  nblocks, win_sites_share)))
cat("Tajima's D formula reproduced thetaStat for all scaffolds of every group. D differs with sample size: compare groups only at equal n.\n")
