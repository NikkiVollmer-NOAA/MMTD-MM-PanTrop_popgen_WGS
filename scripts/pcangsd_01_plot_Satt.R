# pcangsd_01_plot_Satt.R  (v3, 16 Dec 2026: also saves PNG; 7Satt016 label dropped from plots; title says X removed)
# (v2, 2 Dec 2026: adds the unrelated sets; sets whose files are missing are skipped)
# PCA plots from PCAngsd 1.36.4 covariance matrices, autosomes only (HiC_scaffold_1-20), LD-pruned SNPs.
# Sets: Satt_GOMxATL_154 and Satt_GOMxATL_ETP_158 (+ 4 Eastern Tropical Pacific animals), and their unrelated subsets
# Satt_GOMxATL_unrel_150 (main figure) and Satt_GOMxATL_ETP_unrel_154 (8Satt152, 8Satt168, 8Satt171, 7Satt013 dropped).
# Sample order in the .cov = order of the BAM list used by ANGSD, so IDs are taken from the BAM lists.
# Region from Satt_GOMxATL_154_strata.csv; animals not in it (the 4 Pacific) = ETP.
# Colours: validated categorical palette (dataviz skill), with shapes as a second cue.

library(ggplot2)

dir <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/autosomes/PCAngsd"
setwd(dir)

strata <- read.csv("Satt_GOMxATL_154_strata.csv", stringsAsFactors = FALSE)
sets   <- c("Satt_GOMxATL_154", "Satt_GOMxATL_ETP_158", "Satt_GOMxATL_unrel_150", "Satt_GOMxATL_ETP_unrel_154")
cols   <- c(GoM = "#257de0", ATL = "#f47230", ETP = "#00b894")
shps   <- c(GoM = 16, ATL = 17, ETP = 15)
flag   <- "7Satt016"                       # the animal midway on PC1 in the preview PCA

for (set in sets) {
  if (!file.exists(paste0("pcangsd_autosomes_", set, ".cov")) || !file.exists(paste0("bams_", set, ".txt"))) {
    cat("\nSkipping", set, "(files not in this folder)\n"); next }
  cat("\n==========", set, "==========\n")
  C    <- as.matrix(read.table(paste0("pcangsd_autosomes_", set, ".cov")))
  bams <- readLines(paste0("bams_", set, ".txt"))
  bams <- bams[nzchar(trimws(bams))]
  ids  <- sub("_clipped_realigned\\.bam$", "", basename(bams))
  stopifnot(nrow(C) == length(ids), ncol(C) == length(ids))

  e   <- eigen(C, symmetric = TRUE)
  pve <- 100 * e$values / sum(e$values)
  cat("Samples:", length(ids), "\nVariance explained, PC1-5 (%):", round(pve[1:5], 2), "\n")

  df <- data.frame(id = ids, PC1 = e$vectors[, 1], PC2 = e$vectors[, 2], PC3 = e$vectors[, 3])
  df$region <- strata$region[match(df$id, strata$id)]
  df$region[is.na(df$region)] <- "ETP"
  df$region <- factor(df$region, levels = c("GoM", "ATL", "ETP")[c("GoM", "ATL", "ETP") %in% df$region])
  print(table(df$region))

  cat("\nFive lowest and five highest on PC1:\n")
  o <- df[order(df$PC1), c("id", "region", "PC1", "PC2")]
  print(rbind(head(o, 5), tail(o, 5)), row.names = FALSE)
  cat("\n", flag, ": PC1 rank", which(o$id == flag), "of", nrow(o), "\n")
  for (pc in c("PC2", "PC3")) {
    cat("\nFive most extreme on", pc, "(absolute value):\n")
    print(head(df[order(-abs(df[[pc]])), c("id", "region", "PC1", "PC2", "PC3")], 5), row.names = FALSE)
  }

  write.csv(df, paste0("pcangsd_autosomes_", set, "_scores.csv"), row.names = FALSE)

  for (pcs in list(c("PC1", "PC2"), c("PC1", "PC3"))) {
    k <- as.integer(sub("PC", "", pcs))
    p <- ggplot(df, aes(.data[[pcs[1]]], .data[[pcs[2]]], colour = region, shape = region)) +
      geom_point(size = 2.4, alpha = 0.85) +
      scale_colour_manual(values = cols, name = NULL) +
      scale_shape_manual(values = shps, name = NULL) +
      labs(x = sprintf("%s (%.2f%%)", pcs[1], pve[k[1]]),
           y = sprintf("%s (%.2f%%)", pcs[2], pve[k[2]]),
           title = paste0(set, ": autosomes only (X removed), PCAngsd")) +
      theme_bw(base_size = 11) +
      theme(panel.grid.minor = element_blank(), legend.position = "right")
    for (ext in c("pdf", "png")) {
      f <- paste0("PCA_autosomes_", set, "_", pcs[1], "_", pcs[2], ".", ext)
      ggsave(f, p, width = 6.5, height = 5, dpi = 200); cat("Saved", f, "\n") }
  }
}
