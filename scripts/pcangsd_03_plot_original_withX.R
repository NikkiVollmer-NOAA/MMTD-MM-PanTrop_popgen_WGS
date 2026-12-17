# pcangsd_03_plot_original_withX.R  (v1, 16 Dec 2026)
# "Before" versions of the two S. attenuata PCA plots made by pcangsd_01_plot_Satt.R, from the ORIGINAL analysis:
# ANGSD -doIBS/-doCov matrix of all 190 samples on the 718,375 LD-pruned sites, X included (PCA_LDpruned.covMat,
# angsdPCA.sh). As in NV's original scripts (PCA_Satt_Dec2025 / Feb2026), each S. attenuata set is the subset of that
# all-species matrix, followed by eigen(). Same sample sets, colours, shapes and layout as pcangsd_01, so the
# before / after plots can be shown side by side.
# Differences from the new plots, beyond the X: ANGSD covariance instead of PCAngsd, and centred on all-species allele
# frequencies (subset of the 190-sample matrix). Variance percentages are not comparable between the two methods.
# Sample order in PCA_LDpruned.covMat = order of bams_All190.txt (checked against pop2 in the original scripts).
# Run on NV's PC (R 4.6.1, ggplot2): needs, in dir, PCA_LDpruned.covMat, bams_All190.txt, bams_<set>.txt for each set,
#   and Satt_GOMxATL_154_strata.csv; source this file in RStudio.
# Writes PCA_original_withX_<set>_PC1_PC2 / _PC1_PC3 (.pdf, .png) and PCA_original_withX_<set>_scores.csv.

library(ggplot2)

dir <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/autosomes/PCAngsd"
setwd(dir)

strata <- read.csv("Satt_GOMxATL_154_strata.csv", stringsAsFactors = FALSE)
sets   <- c("Satt_GOMxATL_ETP_unrel_154", "Satt_GOMxATL_unrel_150")
cols   <- c(GoM = "#257de0", ATL = "#f47230", ETP = "#00b894")
shps   <- c(GoM = 16, ATL = 17, ETP = 15)

Call <- as.matrix(read.table("PCA_LDpruned.covMat"))
all  <- readLines("bams_All190.txt"); all <- trimws(all[nzchar(trimws(all))])
all_ids <- sub("_clipped_realigned\\.bam$", "", basename(all))
stopifnot(nrow(Call) == length(all_ids), ncol(Call) == length(all_ids), !anyDuplicated(all_ids))

for (set in sets) {
  cat("\n==========", set, "(original, X included) ==========\n")
  b   <- readLines(paste0("bams_", set, ".txt")); b <- trimws(b[nzchar(trimws(b))])
  ids <- sub("_clipped_realigned\\.bam$", "", basename(b))
  k   <- match(ids, all_ids)
  if (anyNA(k)) stop(set, ": not in bams_All190.txt: ", paste(ids[is.na(k)], collapse = ", "))
  C   <- Call[k, k]
  e   <- eigen(C, symmetric = TRUE)
  pve <- 100 * e$values / sum(e$values)
  cat("Samples:", length(ids), "\nVariance explained, PC1-5 (%):", round(pve[1:5], 2), "\n")
  df <- data.frame(id = ids, PC1 = e$vectors[, 1], PC2 = e$vectors[, 2], PC3 = e$vectors[, 3])
  df$region <- strata$region[match(df$id, strata$id)]
  df$region[is.na(df$region)] <- "ETP"
  df$region <- factor(df$region, levels = c("GoM", "ATL", "ETP")[c("GoM", "ATL", "ETP") %in% df$region])
  print(table(df$region))
  write.csv(df, paste0("PCA_original_withX_", set, "_scores.csv"), row.names = FALSE)

  for (pcs in list(c("PC1", "PC2"), c("PC1", "PC3"))) {
    kk <- as.integer(sub("PC", "", pcs))
    p <- ggplot(df, aes(.data[[pcs[1]]], .data[[pcs[2]]], colour = region, shape = region)) +
      geom_point(size = 2.4, alpha = 0.85) +
      scale_colour_manual(values = cols, name = NULL) +
      scale_shape_manual(values = shps, name = NULL) +
      labs(x = sprintf("%s (%.2f%%)", pcs[1], pve[kk[1]]), y = sprintf("%s (%.2f%%)", pcs[2], pve[kk[2]]),
           title = paste0(set, ": original (X included), ANGSD covariance")) +
      theme_bw(base_size = 11) +
      theme(panel.grid.minor = element_blank(), legend.position = "right")
    for (ext in c("pdf", "png")) {
      f <- paste0("PCA_original_withX_", set, "_", pcs[1], "_", pcs[2], ".", ext)
      ggsave(f, p, width = 6.5, height = 5, dpi = 200); cat("Saved", f, "\n") }
  }
}
