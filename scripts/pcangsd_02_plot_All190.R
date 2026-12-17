# pcangsd_02_plot_All190.R  (v1, 16 Dec 2026)
# PCA plot for the all-species set All190 (PCAngsd 1.36.4 covariance matrix, autosomes only, HiC_scaffold_1-20,
# LD-pruned SNPs), coloured by species and, for S. attenuata, by region; putative hybrids marked separately.
# Companion to pcangsd_01_plot_Satt.R (same folder, same colours for GoM / ATL / ETP).
# Sample order in the .cov = order of bams_All190.txt. Species, region and hybrid status from the WGS sample sheet
#   (METADATA_GreenCanyon_WGS.xlsx, Sheet1: Sample = BAM file name; Species; General Location; WGS Pop =
#   "PCA hybrid" for the 15 putative hybrids). Names are trimmed (the sheet has trailing spaces).
# Groups: S. attenuata Gulf of Mexico / Atlantic (NW Atlantic + Caribbean) / Pacific; S. frontalis; S. longirostris;
#   putative hybrid (whatever the field species). Colours: validated categorical slots 1-6 (dataviz skill), shapes
#   as a second cue.
# Note: All190 still includes relatives, and the old 1Slon001 BAM (merged with its fetus's lanes; rebuild running).
# Run on NV's PC (R 4.6.1; ggplot2, readxl): set the two paths below, then source this file in RStudio.
# Writes PCA_autosomes_All190_PC1_PC2.pdf/.png, _PC1_PC3.pdf/.png and pcangsd_autosomes_All190_scores.csv in dir.

library(ggplot2)
dir  <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/autosomes/PCAngsd"   # .cov and BAM list
meta <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/METADATA_GreenCanyon_WGS.xlsx"
setwd(dir)

m <- as.data.frame(readxl::read_excel(meta, sheet = "Sheet1"))
for (cc in c("Sample", "Species", "General Location", "WGS Pop")) m[[cc]] <- trimws(as.character(m[[cc]]))
#C    <- as.matrix(read.table("pcangsd_autosomes_All190.cov"))
C    <- as.matrix(read.table("PCA_LDpruned.covMat"))
bams <- readLines("bams_All190.txt"); bams <- trimws(bams[nzchar(trimws(bams))])
file <- basename(bams); ids <- sub("_clipped_realigned\\.bam$", "", file)
stopifnot(nrow(C) == length(ids), ncol(C) == length(ids), all(file %in% m$Sample), !anyDuplicated(m$Sample))
i <- match(file, m$Sample)
sp <- m$Species[i]; loc <- m$`General Location`[i]; hyb <- !is.na(m$`WGS Pop`[i]) & m$`WGS Pop`[i] == "PCA hybrid"
grp <- ifelse(hyb, "putative hybrid",
       ifelse(sp == "frontalis", "S. frontalis",
       ifelse(sp == "longirostris", "S. longirostris",
       ifelse(loc == "Gulf of Mexico", "S. attenuata, Gulf of Mexico",
       ifelse(loc == "Eastern Tropical Pacific", "S. attenuata, Pacific",
       ifelse(loc %in% c("NW Atlantic", "Caribbean"), "S. attenuata, Atlantic", NA))))))
if (anyNA(grp)) stop("no group for: ", paste(ids[is.na(grp)], collapse = ", "))
lev <- c("S. attenuata, Gulf of Mexico", "S. attenuata, Atlantic", "S. attenuata, Pacific",
         "S. frontalis", "S. longirostris", "putative hybrid")
cols <- setNames(c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"), lev)
shps <- setNames(c(16, 17, 15, 18, 8, 4), lev)

e   <- eigen(C, symmetric = TRUE)
pve <- 100 * e$values / sum(e$values)
df  <- data.frame(id = ids, group = factor(grp, levels = lev), field_species = sp,
                  PC1 = e$vectors[, 1], PC2 = e$vectors[, 2], PC3 = e$vectors[, 3])
cat("Samples:", nrow(df), "\nVariance explained, PC1-5 (%):", round(pve[1:5], 2), "\n"); print(table(df$group))
cat("\nPutative hybrids (field species, PC1, PC2):\n")
print(df[df$group == "putative hybrid", c("id", "field_species", "PC1", "PC2")], row.names = FALSE)
write.csv(df, "pcangsd_autosomes_All190_scores.csv", row.names = FALSE)

for (pcs in list(c("PC1", "PC2"), c("PC1", "PC3"))) {
  k <- as.integer(sub("PC", "", pcs))
  p <- ggplot(df, aes(.data[[pcs[1]]], .data[[pcs[2]]], colour = group, shape = group)) +
    geom_point(size = 2.4, alpha = 0.85, stroke = 1) +
    scale_colour_manual(values = cols, name = NULL, drop = FALSE) +
    scale_shape_manual(values = shps, name = NULL, drop = FALSE) +
    labs(x = sprintf("%s (%.2f%%)", pcs[1], pve[k[1]]), y = sprintf("%s (%.2f%%)", pcs[2], pve[k[2]]),
         #title = "All 190 samples: autosomes, PCAngsd") +
          title = "All 190 samples: all scaffolds, ANGSD covariance") +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), legend.position = "right", legend.text = element_text(face = "italic"))
  for (ext in c("pdf", "png")) {
    #f <- paste0("PCA_autosomes_All190_", pcs[1], "_", pcs[2], ".", ext)
    f <- paste0("PCA_original_withX_All190_", pcs[1], "_", pcs[2], ".", ext)
    ggsave(f, p, width = 7.5, height = 5, dpi = 200); cat("Saved", f, "\n") }
}
