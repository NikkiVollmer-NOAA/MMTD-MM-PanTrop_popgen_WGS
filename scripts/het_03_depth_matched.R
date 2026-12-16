# het_03_depth_matched.R  (v1, 16 Dec 2026)
# Depth-matched comparison of ATL vs GoM heterozygosity (supplement; decided NV 16 Dec 2026, before running it, and
# reported whatever it shows). Why: heterozygosity still falls with original sequencing depth after downsampling to
# 5x (Spearman rho -0.35 without the library-artefact animals), so ATL animals are compared with GoM animals of
# similar original depth.
# Method: for each ATL animal, its k nearest GoM animals in log(original depth) (ties broken by ID); the animal's rank
#   among itself + those k (1 = lowest heterozygosity). If ATL animals are like GoM animals of similar depth, each rank
#   is equally likely to be 1..k+1. Per animal: rank, percentile (rank - 0.5) / (k + 1), and the neighbours' depth
#   range (shows how well the match worked). Combined, the 7 unrelated ATL animals (ATL8 without Satt008): mean
#   percentile, two-sided p from 100,000 simulated sets of independent uniform ranks (set.seed(20261216)).
#   Caveat: neighbour sets of animals with similar depth overlap, so the ranks are not fully independent.
#   k = 10 (main) and k = 20 (check). Versions: unmasked and masked.
# Input: het_auto/het_summary_exclLib.tsv (het_02_summary.R v3 with het_exclude_library.txt).
# Run:  module load R/4.6.1; Rscript het_03_depth_matched.R [het_auto folder]
# Writes het_auto/het_depth_matched.tsv.

args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args) >= 1) args[1] else
  "/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes/het_auto"
f <- file.path(base, "het_summary_exclLib.tsv")
if (!file.exists(f)) stop("missing ", f, " (run het_02_summary.R v3 with the exclusion list first)")
r <- read.delim(f)
stopifnot(all(c("ID", "group", "depth_table", "het_unmasked", "het_masked", "region") %in% names(r)),
          !anyDuplicated(r$ID), all(r$depth_table > 0))
gom <- r[r$region == "GoM", ]; atl <- r[r$region == "ATL", ]
cat(sprintf("Input: %d GoM, %d ATL animals (%s)\n", nrow(gom), nrow(atl), basename(f)))

set.seed(20261216)
out <- list()
for (k in c(10, 20)) for (v in c("het_unmasked", "het_masked")) {
  cat(sprintf("\n== %s, k = %d nearest GoM animals in log(depth)\n", sub("het_", "", v), k))
  pc <- c()
  for (i in order(atl$depth_table)) {
    d <- abs(log(gom$depth_table) - log(atl$depth_table[i]))
    nb <- gom[order(d, gom$ID)[1:k], ]
    x <- atl[[v]][i]
    rk <- 1 + sum(nb[[v]] < x) + 0.5 * sum(nb[[v]] == x)
    p <- (rk - 0.5) / (k + 1)
    out[[length(out) + 1]] <- data.frame(version = sub("het_", "", v), k = k, ID = atl$ID[i], group = atl$group[i],
      depth = atl$depth_table[i], nb_depth_min = min(nb$depth_table), nb_depth_max = max(nb$depth_table),
      het = x, nb_median = median(nb[[v]]), rank = rk, percentile = p)
    if (atl$group[i] == "ATL8") pc <- c(pc, p)
    cat(sprintf("  %-9s %-14s depth %5.1fx  neighbours %5.1f-%5.1fx  het %.6f  neighbour median %.6f  rank %4.1f of %d  percentile %.2f\n",
                atl$ID[i], atl$group[i], atl$depth_table[i], min(nb$depth_table), max(nb$depth_table), x,
                median(nb[[v]]), rk, k + 1, p))
  }
  sim <- replicate(100000, mean((sample.int(k + 1, length(pc), replace = TRUE) - 0.5) / (k + 1)))
  pv <- min(1, 2 * min(mean(sim <= mean(pc)), mean(sim >= mean(pc))))
  cat(sprintf("  combined, ATL8 unrelated (n = %d): mean percentile %.2f (expected 0.50), two-sided p %s\n",
              length(pc), mean(pc), if (pv == 0) "< 0.00001" else sprintf("= %.3f", pv)))
  out[[length(out)]]$combined_mean_percentile <- mean(pc); out[[length(out)]]$combined_p <- pv
}
out <- do.call(rbind, lapply(out, function(x) { for (cc in c("combined_mean_percentile", "combined_p"))
  if (is.null(x[[cc]])) x[[cc]] <- NA; x }))
write.table(out, file.path(base, "het_depth_matched.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nWritten to", file.path(base, "het_depth_matched.tsv"), "\n")
