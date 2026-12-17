# pcangsd_02_plot_All190.R  (v2, 17 Dec 2026: one switch for new/original; hybrids from NV's Sps_list.txt, not the
#   outdated metadata column; separate output names per version, so nothing is overwritten; italics on species only)
# PCA plot for the all-species set All190, coloured by species and, for S. attenuata, by region; putative hybrids
# marked separately. version = "new": PCAngsd 1.36.4 covariance, autosomes only (HiC_scaffold_1-20), LD-pruned SNPs.
# version = "original": the original ANGSD covariance PCA_LDpruned.covMat (angsdPCA.sh; all scaffolds incl. the X).
# Companion to pcangsd_01_plot_Satt.R (same folder, same colours for GoM / ATL / ETP).
# Sample order in both matrices = order of bams_All190.txt (checked 16 Dec). Species and region from the WGS sample
#   sheet (METADATA_GreenCanyon_WGS.xlsx, Sheet1: Sample = BAM file name; Species; General Location; names trimmed).
#   Putative hybrids = the 13 coded HYBRID_* in NV's original Sps_list.txt (ngsadmix/All_Samples/.../For_Barplot,
#   same order as ID_list.txt); the metadata "PCA hybrid" column is outdated and not used.
# Groups: S. attenuata Gulf of Mexico / Atlantic (NW Atlantic + Caribbean) / Pacific; S. frontalis; S. longirostris;
#   putative hybrid (whatever the field species). Colours: validated categorical slots 1-6 (dataviz skill), shapes
#   as a second cue.
# Note: All190 still includes relatives, and the old 1Slon001 BAM (merged with its fetus's lanes; rebuild running).
# Run on NV's PC (R 4.6.1; ggplot2, readxl): set version, then source this file in RStudio; run once per version.
# Writes in dir: new      -> PCA_autosomes_All190_PC1_PC2 / _PC1_PC3 (.pdf, .png), pcangsd_autosomes_All190_scores.csv
#                original -> PCA_original_withX_All190_PC1_PC2 / _PC1_PC3 (.pdf, .png), PCA_original_withX_All190_scores.csv

version <- "original"          # "new" or "original"

library(ggplot2)
dir  <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/autosomes/PCAngsd"   # .cov and BAM list
meta <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/METADATA_GreenCanyon_WGS.xlsx"
fb   <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/ngsadmix/All_Samples/K1_thru_K10/10000iterations_10reps/For_Barplot"
setwd(dir)
v <- switch(version,
  new      = list(cov = "pcangsd_autosomes_All190.cov", pre = "PCA_autosomes_All190_",
                  csv = "pcangsd_autosomes_All190_scores.csv", title = "All 190 samples: autosomes only, PCAngsd"),
  original = list(cov = "PCA_LDpruned.covMat", pre = "PCA_original_withX_All190_",
                  csv = "PCA_original_withX_All190_scores.csv", title = "All 190 samples: all scaffolds (X included), ANGSD covariance"),
  stop("version must be \"new\" or \"original\""))
cat("Version:", version, "| matrix:", v$cov, "\n")

m <- as.data.frame(readxl::read_excel(meta, sheet = "Sheet1"))
for (cc in c("Sample", "Species", "General Location", "WGS Pop")) m[[cc]] <- trimws(as.character(m[[cc]]))
C    <- as.matrix(read.table(v$cov))
bams <- readLines("bams_All190.txt"); bams <- trimws(bams[nzchar(trimws(bams))])
file <- basename(bams); ids <- sub("_clipped_realigned\\.bam$", "", file)
stopifnot(nrow(C) == length(ids), ncol(C) == length(ids), all(file %in% m$Sample), !anyDuplicated(m$Sample))
i <- match(file, m$Sample)
sp <- m$Species[i]; loc <- m$`General Location`[i]
rd <- function(f) { x <- trimws(readLines(file.path(fb, f), warn = FALSE)); x[x != ""] }
sl_id <- rd("ID_list.txt"); sl_sp <- rd("Sps_list.txt")
stopifnot(length(sl_id) == length(sl_sp), setequal(sl_id, ids))
code <- sl_sp[match(ids, sl_id)]
hyb  <- grepl("^HYBRID", code)
stopifnot(sum(hyb) == 13)
chk <- !hyb & ((grepl("^SATT", code) & sp != "attenuata") | (grepl("^SFRO", code) & sp != "frontalis") |
               (grepl("^SLON", code) & sp != "longirostris"))
if (any(chk)) cat("NOTE: Sps_list code and metadata species differ for:", paste(ids[chk], collapse = ", "), "\n")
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
write.csv(df, v$csv, row.names = FALSE); cat("Saved", v$csv, "\n")
labs_it <- c(expression(italic("S. attenuata") * ", Gulf of Mexico"), expression(italic("S. attenuata") * ", Atlantic"),
             expression(italic("S. attenuata") * ", Pacific"), expression(italic("S. frontalis")),
             expression(italic("S. longirostris")), "putative hybrid")

for (pcs in list(c("PC1", "PC2"), c("PC1", "PC3"))) {
  k <- as.integer(sub("PC", "", pcs))
  p <- ggplot(df, aes(.data[[pcs[1]]], .data[[pcs[2]]], colour = group, shape = group)) +
    geom_point(size = 2.4, alpha = 0.85, stroke = 1) +
    scale_colour_manual(values = cols, labels = labs_it, name = NULL, drop = FALSE) +
    scale_shape_manual(values = shps, labels = labs_it, name = NULL, drop = FALSE) +
    labs(x = sprintf("%s (%.2f%%)", pcs[1], pve[k[1]]), y = sprintf("%s (%.2f%%)", pcs[2], pve[k[2]]),
         title = v$title) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), legend.position = "right", legend.text = element_text(hjust = 0))
  for (ext in c("pdf", "png")) {
    f <- paste0(v$pre, pcs[1], "_", pcs[2], ".", ext)
    ggsave(f, p, width = 7.5, height = 5, dpi = 200); cat("Saved", f, "\n") }
}
