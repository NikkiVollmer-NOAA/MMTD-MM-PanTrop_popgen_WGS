# het_06_highdepth_summary.R  (v2, 17 Dec 2026: stops if result files are missing (set allow_missing <- TRUE to
#   summarise a partial set); A/B ratio uses matched pairs only. Code review 17 Dec, item F5. v1 the same day)
# Summary of het_05_highdepth.sh (jobs 224673 + 224733): heterozygosity at 20x, 24 animals x settings A and B.
#   A = our het_01 settings at 20x (masked version ~ Morin et al. 2025, Front. Mar. Sci. 12:1562045, Table S6, ANGSD)
#   B = Westbury et al. 2023, Mol. Ecol. 32:4829-4843 (unmasked version and the 20-Mb chunk median are comparable)
# Checks: 48 result files (one per animal and setting), achieved depth near 20x, EM below the 100-iteration cap.
# Prints per-setting summaries (median, range; GoM and ATL separately, ATL n = 2 so descriptive only) and a table next
# to the published values (Westbury: read from Fig. 4a, approximate; Morin: Table S6, ANGSD and DeepVariant).
# Writes het_hd/het_hd_summary_all.tsv (all rows) and het_hd/het_hd_summary_by_setting.tsv.
# Run on NV's PC (R 4.6.1): copy het_hd/animals.txt and het_hd/*_het.tsv from Sedna into the folder below, then
#   source this file (or Rscript het_06_highdepth_summary.R <folder>).

options(width = 200)
allow_missing <- FALSE   # TRUE: summarise even if some of the 48 result files are missing (partial run)
args <- commandArgs(trailingOnly = TRUE)
d <- if (length(args)) args[1] else
  "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/autosomes/heterozygosity/het_hd"

an <- read.delim(file.path(d, "animals.txt"), header = FALSE, col.names = c("ID", "group", "depth_table"))
f <- list.files(d, pattern = "_[AB]_het\\.tsv$", full.names = TRUE)
r <- do.call(rbind, lapply(f, read.delim))
cat("Animals in list:", nrow(an), "| result files:", length(f), "(expected", 2 * nrow(an), ")\n")
miss <- setdiff(paste(rep(an$ID, each = 2), c("A", "B")), paste(r$ID, r$setting))
if (length(miss)) { cat("MISSING:", miss, "\n"); if (!allow_missing) stop(length(miss), " result file(s) missing; check the jobs, or set allow_missing <- TRUE") }
stopifnot(!anyDuplicated(paste(r$ID, r$setting)), all(r$ID %in% an$ID))

cat("\nAchieved depth (target 20x) by setting:\n")
print(aggregate(depth_achieved ~ setting, r, function(x) round(c(min = min(x), median = median(x), max = max(x)), 2)))
cat("Max EM iteration (cap 100):", max(r$max_EM_iter), "\n")
lowd <- r[r$depth_achieved < 15 | r$depth_achieved > 25, c("ID", "setting", "depth_table", "depth_achieved")]
if (nrow(lowd)) { cat("Achieved depth outside 15-25x (check):\n"); print(lowd, row.names = FALSE) }

vars <- c("het_unmasked", "het_masked", "median20Mb_unmasked", "median20Mb_masked")
s <- function(x) c(n = length(x), median = median(x), min = min(x), max = max(x))
out <- do.call(rbind, lapply(split(r, r$setting), function(g) do.call(rbind, lapply(vars, function(v)
  rbind(data.frame(setting = g$setting[1], measure = v, group = "all", t(s(g[[v]]))),
        do.call(rbind, lapply(split(g, g$group), function(h)
          data.frame(setting = g$setting[1], measure = v, group = h$group[1], t(s(h[[v]]))))))))))
rownames(out) <- NULL
fmt <- out; fmt[, c("median", "min", "max")] <- signif(fmt[, c("median", "min", "max")], 3)
cat("\nHeterozygosity per bp by setting, measure and group:\n"); print(fmt, row.names = FALSE)

ab <- merge(r[r$setting == "A", c("ID", "het_unmasked")], r[r$setting == "B", c("ID", "het_unmasked")], by = "ID", suffixes = c("_A", "_B"))
cat("\nA vs B per animal (genome-wide, unmasked; ", nrow(ab), " animals with both): median ratio B/A = ",
    round(median(ab$het_unmasked_B / ab$het_unmasked_A), 3), "\n", sep = "")
cat("Masked vs unmasked (setting A): median ratio =",
    round(median(r$het_masked[r$setting == "A"] / r$het_unmasked[r$setting == "A"]), 3), "\n")

lit <- data.frame(
  species = c("Killer whale", "Pacific white-sided dolphin", "Long-finned pilot whale", "Bottlenose dolphin",
              "Indo-Pacific bottlenose dolphin", "Harbour porpoise", "Narwhal",
              "Striped dolphin", "Common dolphin", "Bottlenose dolphin", "Long-finned pilot whale", "Killer whale",
              "White-beaked dolphin"),
  source = c(rep("Westbury 2023 (Fig. 4a, approx. median)", 7), rep("Morin 2025 Table S6 (ANGSD / DeepVariant)", 6)),
  het = c(0.00015, 0.00033, 0.00020, 0.00030, 0.00025, 0.00039, 0.00012,
          0.00333, 0.00172, 0.00079, 0.00066, 0.00039, 0.00027),
  het_DV = c(rep(NA, 7), 0.00095, 0.00041, 0.00082, 0.00039, 0.00033, 0.00005))
ours <- data.frame(
  species = "S. attenuata (this study, median of all animals, GoM + ATL)",
  source = c("setting B, 20-Mb chunk median, unmasked (= Westbury method)", "setting A, genome-wide, masked (~ Morin ANGSD)"),
  het = c(median(r$median20Mb_unmasked[r$setting == "B"]), median(r$het_masked[r$setting == "A"])), het_DV = NA)
cat("\nComparison with published values (heterozygosity per bp):\n")
print(rbind(ours, lit), row.names = FALSE, digits = 3)

write.table(r, file.path(d, "het_hd_summary_all.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(out, file.path(d, "het_hd_summary_by_setting.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nWritten:", file.path(d, "het_hd_summary_all.tsv"), "and het_hd_summary_by_setting.tsv\n")
