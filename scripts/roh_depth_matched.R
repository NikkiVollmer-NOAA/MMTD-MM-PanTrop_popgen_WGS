# roh_depth_matched.R  (v1, 16 Dec 2026)
# Depth-matched comparison of ATL vs GoM F_ROH, the same method as het_03_depth_matched.R (decided NV 16 Dec 2026,
# before running it; reported whatever it shows). Why: F_ROH depends on sequencing depth (Spearman r = -0.30,
# p = 0.0002, all 154 animals; roh_froh_denominator_fix.R, 14 Dec), so ATL animals are compared with GoM animals of
# similar depth.
# Animals (as for heterozygosity): groups and autosomal depth from het_depths.tsv (GoM142 = unrelated GoM, ATL8,
#   7Satt013 = ATL8_relative); ROH animals not in that table (relatives removed from the unrelated set) are left out;
#   library-artefact animals (het_exclude_library.txt) left out. Unlike heterozygosity there is no >= 5x filter: ROH
#   were called for every animal, and depth is handled by the matching.
# Method: for each ATL animal, its k nearest GoM animals in log(depth) (ties broken by ID); rank among itself + those k;
#   percentile (rank - 0.5) / (k + 1); combined, the unrelated ATL animals: mean percentile, two-sided p from 100,000
#   simulated sets of independent uniform ranks (set.seed(20261216); neighbour sets overlap, so not fully
#   independent). k = 10 (main) and 20 (check). Versions: F_ROH all ROH (Froh_new, main) and ROH > 100 kb
#   (Froh_filt_new). Also: Spearman F_ROH vs depth in the comparison set.
# Inputs (NV's PC): Froh_per_animal_scaf1-20.csv (roh_froh_denominator_fix.R), het_depths.tsv, het_exclude_library.txt.
# Run on NV's PC (R 4.6.1, base R only): set the three paths below, then source this file in RStudio.
# Writes Froh_depth_matched.tsv next to the F_ROH file.

froh_file <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/ROH/denominator_fix_14Dec/Froh_per_animal_scaf1-20.csv"
depth_file <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/autosomes/heterozygosity/het_depths.tsv"
excl_file <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/autosomes/heterozygosity/het_exclude_library.txt"

f <- read.csv(froh_file)
d <- read.delim(depth_file)
ex <- trimws(sub("#.*", "", readLines(excl_file))); ex <- ex[ex != ""]
stopifnot(all(c("Sample", "Froh_new", "Froh_filt_new") %in% names(f)), all(c("Sample", "group", "Mean_Depth") %in% names(d)),
          !anyDuplicated(f$Sample), !anyDuplicated(d$Sample))
r <- merge(f[, c("Sample", "Froh_new", "Froh_filt_new")], d[, c("Sample", "group", "Mean_Depth")], by = "Sample")
cat(sprintf("F_ROH animals %d; in het_depths.tsv %d; left out as not in the unrelated set: %s\n", nrow(f), nrow(r),
            paste(setdiff(f$Sample, d$Sample), collapse = ", ")))
miss <- setdiff(d$Sample, f$Sample)
if (length(miss)) cat("In het_depths.tsv but without F_ROH:", paste(miss, collapse = ", "), "\n")
inn <- intersect(ex, r$Sample)
cat(sprintf("Library-artefact animals left out: %d (%s)\n", length(inn), paste(inn, collapse = ", ")))
r <- r[!r$Sample %in% ex & !is.na(r$Froh_new) & r$Mean_Depth > 0, ]
gom <- r[r$group == "GoM142", ]; atl <- r[r$group %in% c("ATL8", "ATL8_relative"), ]
cat(sprintf("Comparison set: %d GoM, %d ATL (%d unrelated)\n", nrow(gom), nrow(atl), sum(atl$group == "ATL8")))

set.seed(20261216)
out <- list()
for (v in c("Froh_new", "Froh_filt_new")) {
  ct <- cor.test(r[[v]], r$Mean_Depth, method = "spearman", exact = FALSE)
  a8 <- atl[[v]][atl$group == "ATL8"]
  w <- wilcox.test(a8, gom[[v]], exact = FALSE)
  cat(sprintf("\n#### %s: Spearman vs depth rho = %.2f (p = %.3g), comparison set; ATL (unrelated) vs GoM Wilcoxon p = %.3f\n",
              v, ct$estimate, ct$p.value, w$p.value))
  for (k in c(10, 20)) {
    cat(sprintf("== k = %d nearest GoM animals in log(depth)\n", k))
    pc <- c()
    for (i in order(atl$Mean_Depth)) {
      dd <- abs(log(gom$Mean_Depth) - log(atl$Mean_Depth[i]))
      nb <- gom[order(dd, gom$Sample)[1:k], ]
      x <- atl[[v]][i]
      rk <- 1 + sum(nb[[v]] < x) + 0.5 * sum(nb[[v]] == x)
      p <- (rk - 0.5) / (k + 1)
      if (atl$group[i] == "ATL8") pc <- c(pc, p)
      out[[length(out) + 1]] <- data.frame(version = v, k = k, ID = atl$Sample[i], group = atl$group[i],
        depth = atl$Mean_Depth[i], nb_depth_min = min(nb$Mean_Depth), nb_depth_max = max(nb$Mean_Depth),
        froh = x, nb_median = median(nb[[v]]), rank = rk, percentile = p, combined_mean_percentile = NA, combined_p = NA)
      cat(sprintf("  %-9s %-14s depth %5.1fx  neighbours %5.1f-%5.1fx  F_ROH %.4f  neighbour median %.4f  rank %4.1f of %d  percentile %.2f\n",
                  atl$Sample[i], atl$group[i], atl$Mean_Depth[i], min(nb$Mean_Depth), max(nb$Mean_Depth), x,
                  median(nb[[v]]), rk, k + 1, p))
    }
    sim <- replicate(100000, mean((sample.int(k + 1, length(pc), replace = TRUE) - 0.5) / (k + 1)))
    pv <- min(1, 2 * min(mean(sim <= mean(pc)), mean(sim >= mean(pc))))
    cat(sprintf("  combined, ATL unrelated (n = %d): mean percentile %.2f (expected 0.50), two-sided p %s\n",
                length(pc), mean(pc), if (pv == 0) "< 0.00001" else sprintf("= %.3f", pv)))
    out[[length(out)]]$combined_mean_percentile <- mean(pc); out[[length(out)]]$combined_p <- pv
  }
}
out <- do.call(rbind, out)
of <- file.path(dirname(froh_file), "Froh_depth_matched.tsv")
write.table(out, of, sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nWritten to", of, "\n")
