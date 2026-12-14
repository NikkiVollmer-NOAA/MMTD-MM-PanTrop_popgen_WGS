################################################################################
# Stenella attenuata | ROH: F_ROH correction (14 Dec 2026)
# File: roh_froh_denominator_fix.R
#
# WHY - two problems in Stenella_ROH_01-03:
#  1. DENOMINATOR. Total ROH length was divided by 2,510,334,945 bp, the sum of
#     ALL 780,183 contigs. ROH calls exist only on HiC_scaffold_1-20 (checked
#     14 Dec: 800,397 of 800,397 segments, 20 contigs), so the correct
#     denominator is the length of scaffolds 1-20: 1,959,637,510 bp
#     (F_ROH ~22% too low; true = old x 1.2810).
#  2. ROUNDING. The Froh column of individual_roh_sums_n154.txt is rounded to
#     2 decimals. Scripts 01 and 03 used that column, so their means, Wilcoxon
#     tests, outliers, >=8x tests and depth correlation were run on ~10
#     distinct values (many ties). Script 02's >100 kb permutation recomputed
#     F_ROH from the segments, so it was full precision.
#
# WHAT THIS SCRIPT DOES (scripts 01-03 untouched). Three versions of F_ROH:
#   rep  = as reported: file Froh column (rounded, old denominator)
#   old  = Total_ROH / 2,510,334,945, unrounded  (shows effect of rounding alone)
#   new  = Total_ROH / 1,959,637,510, unrounded  (corrected; publication values)
# and reruns every analysis that depends on F_ROH:
#   1. Region summary + Wilcoxon, all 154 (script 01 sec. 1) + violin figure
#   2. >100 kb F_ROH permutation + Wilcoxon, all 154 (script 02 analysis B)
#   3. >=8x subset: summary, Wilcoxon, permutation (script 03 step 6)
#   4. Depth vs F_ROH Spearman (script 03 step 5)
#   5. GOM outliers, mean + 1.5 SD (script 01 sec. 4)
#   6. SNP density (script 03 step 1)
# Permutations reproduce scripts 02/03 exactly (seed 42, same shuffles),
# and all versions are tested on the SAME shuffles.
#
# NOTE: the original permutation code computes diff(mean) with groups in
# alphabetical order ("Gulf of Mexico", "NW Atlantic"), i.e. ATL - GOM, although
# it is labelled "GOM - ATL". Reproduced as-is and labelled correctly here.
# Two-tailed p-values are not affected.
# NOTE: coverage values are the same file script 03 used (unchanged here).
################################################################################

library(ggplot2)
library(dplyr)
library(data.table)

# ── PATHS ─────────────────────────────────────────────────────────────────────
WGS      <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis"
SUMS     <- file.path(WGS, "ROH/Claude/individual_roh_sums_n154.txt")
SEGS     <- file.path(WGS, "ROH/Windows/Satt_ROH_regions.tsv")
COVERAGE <- file.path(WGS, "Depth/extracted_lines_with_filenames.txt")
SNPSTATS <- file.path(WGS, "ROH/Claude/bcf_snp_stats.txt")
OUT_DIR  <- file.path(WGS, "ROH/denominator_fix_14Dec")
dir.create(OUT_DIR, showWarnings = FALSE)

# ── PARAMETERS ────────────────────────────────────────────────────────────────
OLD_BP          <- 2510334945   # all contigs (used in scripts 01-03)
NEW_BP          <- 1959637510   # HiC_scaffold_1-20 (autosomes analysed)
MIN_ROH_MB      <- 0.1
DEPTH_THRESHOLD <- 8
N_PERM          <- 10000
SCAF_RE         <- "^HiC_scaffold_([1-9]|1[0-9]|20)$"
V3              <- c(rep = "Froh_rep", old = "Froh_old", new = "Froh_new")

# ── LOAD ──────────────────────────────────────────────────────────────────────
metadata <- read.delim(SUMS, header = TRUE, sep = "\t", check.names = FALSE)
colnames(metadata) <- c("Sample", "Location", "Total_ROH", "Genome_Length", "Froh_rep")
metadata$Location <- trimws(metadata$Location)

segments <- fread(SEGS, header = FALSE,
                  col.names = c("Type", "Sample", "CHR", "Start", "End",
                                "Length_bp", "Markers", "Quality"))
segments$Sample <- gsub("_clipped_realigned.bam", "", gsub(".*/", "", segments$Sample))

# ── CHECKS (stop if inputs are not what we expect) ───────────────────────────
stopifnot(nrow(metadata) == 154)
if (!all(metadata$Genome_Length == OLD_BP))
  stop("Genome_Length in summary file is not ", OLD_BP)
if (!all(grepl(SCAF_RE, segments$CHR)))
  stop("Some ROH segments are not on HiC_scaffold_1-20; rescaling is not valid")
seg_tot <- segments[, .(tot = sum(Length_bp)), by = Sample]
chk <- merge(metadata[, c("Sample", "Total_ROH")], seg_tot, by = "Sample")
if (nrow(chk) != 154 || max(abs(chk$Total_ROH - chk$tot)) != 0)
  stop("Summary-file ROH totals do not match the segment file")
if (max(abs(metadata$Froh_rep - round(metadata$Total_ROH / OLD_BP, 2))) > 1e-9)
  stop("File Froh is not round(Total_ROH / ", OLD_BP, ", 2)")
cat("Input checks passed: 154 animals; all segments on scaffolds 1-20;",
    "totals match segments; file Froh = round(Total_ROH /", OLD_BP, ", 2)\n")
cat(sprintf("Distinct F_ROH values in file: %d\n\n", length(unique(metadata$Froh_rep))))

# ── F_ROH VERSIONS ───────────────────────────────────────────────────────────
filt_tot <- segments[Length_bp / 1e6 >= MIN_ROH_MB, .(tot_f = sum(Length_bp)), by = Sample]
metadata <- metadata %>%
  left_join(as.data.frame(filt_tot), by = "Sample") %>%
  mutate(tot_f         = ifelse(is.na(tot_f), 0, tot_f),
         Froh_old      = Total_ROH / OLD_BP,
         Froh_new      = Total_ROH / NEW_BP,
         Froh_filt_old = tot_f / OLD_BP,     # script 02 (already unrounded)
         Froh_filt_new = tot_f / NEW_BP)

# ── HELPERS ──────────────────────────────────────────────────────────────────
summ <- function(d, cols, set) {
  bind_rows(lapply(cols, function(col) d %>% group_by(Location) %>%
                     summarise(n = n(), Mean = mean(.data[[col]]), SD = sd(.data[[col]]),
                               Min = min(.data[[col]]), Max = max(.data[[col]]), .groups = "drop") %>%
                     mutate(Set = set, Version = col, .before = 1)))
}
show <- function(s) print(as.data.frame(s %>% mutate(across(Mean:Max, ~ round(.x, 4)))))

wil <- function(d, col) wilcox.test(d[[col]] ~ d$Location, exact = FALSE)$p.value

# Permutation exactly as scripts 02/03 (seed 42), all columns on the SAME shuffles
perm_test <- function(d, cols) {
  cols <- unname(cols)
  loc <- d$Location
  dm  <- function(x, l) unname(diff(tapply(x, l, mean)))   # alphabetical: ATL - GOM
  obs <- sapply(cols, function(cl) dm(d[[cl]], loc))
  set.seed(42)
  pm <- matrix(NA_real_, N_PERM, length(cols), dimnames = list(NULL, cols))
  for (i in seq_len(N_PERM)) {
    l <- sample(loc)
    for (cl in cols) pm[i, cl] <- dm(d[[cl]], l)
  }
  data.frame(Version = cols, obs_diff_ATL_minus_GOM = obs,
             p = sapply(cols, function(cl) mean(abs(pm[, cl]) >= abs(obs[cl]))),
             row.names = NULL)
}
tests <- list()
add_test <- function(test, version, p) tests[[length(tests) + 1]] <<-
  data.frame(Test = test, Version = version, p = p)

# ── 1. ALL 154: SUMMARY + WILCOXON (script 01 sec. 1) ────────────────────────
cat("=== 1. F_ROH by region, all 154 animals (all segments) ===\n")
s1 <- summ(metadata, V3, "All 154"); show(s1)
for (v in V3) add_test("Wilcoxon, all segments, n=154", v, wil(metadata, v))
cat("Wilcoxon p (report: 0.5865):\n"); print(do.call(rbind, tests)); cat("\n")

# ── 2. ALL 154: >100 kb F_ROH (script 02 analysis B) ─────────────────────────
cat("=== 2. >100 kb F_ROH, all 154 animals (script 02 was already unrounded) ===\n")
FV <- c("Froh_filt_old", "Froh_filt_new")
s2 <- summ(metadata, FV, "All 154, >100 kb"); show(s2)
pt2 <- perm_test(metadata, FV); print(pt2)
cat("(report permutation p: 0.7396)\n")
for (v in FV) {
  add_test("Permutation, >100 kb, n=154", v, pt2$p[pt2$Version == v])
  add_test("Wilcoxon, >100 kb, n=154", v, wil(metadata, v))
}
if (pt2$p[1] != pt2$p[2]) warning(">100 kb permutation p differs old vs new - investigate")
cat("\n")

# ── 3. >=8x COVERAGE SUBSET (script 03 step 6) ───────────────────────────────
coverage <- read.delim(COVERAGE, header = TRUE, sep = "\t")
coverage$Sample <- gsub("_clipped-depth\\.txt\\s*", "", coverage$Sample)
depth_froh <- left_join(metadata, coverage, by = "Sample")
cat(sprintf("=== 3. Coverage subset (depth >= %dx) ===\n", DEPTH_THRESHOLD))
cat(sprintf("Animals with coverage data: %d of %d\n",
            sum(!is.na(depth_froh$Avg.Read.Depth)), nrow(depth_froh)))
filtered <- depth_froh %>% filter(!is.na(Location), Avg.Read.Depth >= DEPTH_THRESHOLD)
cat("n per region after filter:\n"); print(table(filtered$Location))
s3 <- summ(filtered, V3, ">=8x"); show(s3)
pt3 <- perm_test(filtered, V3)
for (v in V3) {
  add_test("Wilcoxon, all segments, >=8x", v, wil(filtered, v))
  add_test("Permutation, all segments, >=8x", v, pt3$p[pt3$Version == v])
}
print(pt3); cat("\n")

# ── 4. DEPTH vs F_ROH SPEARMAN (script 03 step 5) ────────────────────────────
cat("=== 4. Depth vs F_ROH, Spearman, all animals with depth ===\n")
for (v in V3) {
  ct <- suppressWarnings(cor.test(depth_froh$Avg.Read.Depth, depth_froh[[v]],
                                  method = "spearman", use = "complete.obs"))
  cat(sprintf("  %-9s r = %.4f, p = %.4f\n", v, ct$estimate, ct$p.value))
  add_test("Spearman depth vs F_ROH (r shown in console)", v, ct$p.value)
}
cat("\n")

# ── 5. GOM OUTLIERS (script 01 sec. 4) ───────────────────────────────────────
cat("=== 5. GOM outliers (F_ROH >= mean + 1.5 SD of GOM) ===\n")
gom <- metadata$Location == "Gulf of Mexico"
out <- lapply(V3, function(v) {
  thr <- mean(metadata[[v]][gom]) + 1.5 * sd(metadata[[v]][gom])
  list(thr = thr, ids = metadata$Sample[gom & metadata[[v]] >= thr])
})
for (v in names(out))
  cat(sprintf("  %-4s threshold %.4f | %d outliers: %s\n", v, out[[v]]$thr,
              length(out[[v]]$ids), paste(sort(out[[v]]$ids), collapse = " ")))
cat(sprintf("Same set rep vs new: %s | old vs new: %s\n",
            setequal(out$rep$ids, out$new$ids), setequal(out$old$ids, out$new$ids)))
print(metadata %>% filter(Sample %in% union(out$rep$ids, out$new$ids)) %>%
        arrange(desc(Froh_new)) %>%
        transmute(Sample, Froh_rep, Froh_old = round(Froh_old, 4),
                  Froh_new = round(Froh_new, 4),
                  outlier_rep = Sample %in% out$rep$ids,
                  outlier_new = Sample %in% out$new$ids))
cat("\n")

# ── 6. SNP DENSITY (script 03 step 1) ────────────────────────────────────────
cat("=== 6. SNP density ===\n")
snp_stats <- read.delim(SNPSTATS, header = FALSE, sep = "\t", comment.char = "#")
n_snps <- as.numeric(snp_stats$V4[grepl("number of SNPs", snp_stats$V3)])
cat(sprintf("SNPs in BCF: %s\n", formatC(n_snps, format = "d", big.mark = ",")))
cat(sprintf("Old: %.1f SNPs/Mb (one per %.0f bp) | New: %.1f SNPs/Mb (one per %.0f bp)\n\n",
            n_snps / (OLD_BP / 1e6), OLD_BP / n_snps,
            n_snps / (NEW_BP / 1e6), NEW_BP / n_snps))

# ── FIGURE: violin, as script 01 fig1, corrected F_ROH ───────────────────────
w_new <- wil(metadata, "Froh_new")
roh_data <- metadata %>%
  mutate(Location_short = factor(case_when(Location == "NW Atlantic" ~ "ATL",
                                           Location == "Gulf of Mexico" ~ "GOM"),
                                 levels = c("ATL", "GOM")))
fig1 <- ggplot(roh_data, aes(x = Location_short, y = Froh_new, fill = Location_short)) +
  geom_violin(alpha = 0.2, color = NA) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.5) +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.4) +
  scale_fill_manual(values = c("ATL" = "#2c7bb6", "GOM" = "#d7191c")) +
  theme_bw() +
  theme(legend.position = "none", panel.grid.major.x = element_blank()) +
  labs(title    = "Genomic Inbreeding (F_ROH): Gulf vs Atlantic",
       subtitle = paste("Wilcoxon p =", round(w_new, 4),
                        "| denominator = HiC_scaffold_1-20 (1,959.6 Mb)"),
       x = "Population",
       y = expression("Inbreeding Coefficient ("~F[ROH]~")"))
ggsave(file.path(OUT_DIR, "Stenella_ROH_Final_Comparison_scaf1-20.pdf"),
       fig1, width = 7, height = 6)

# ── SAVE TABLES ──────────────────────────────────────────────────────────────
per_animal <- depth_froh %>%
  transmute(Sample, Location, Total_ROH_bp = Total_ROH, ROH_over100kb_bp = tot_f,
            Froh_rep, Froh_old, Froh_new, Froh_filt_old, Froh_filt_new,
            Depth = Avg.Read.Depth,
            outlier_rep = Sample %in% out$rep$ids, outlier_new = Sample %in% out$new$ids)
write.csv(per_animal, file.path(OUT_DIR, "Froh_per_animal_scaf1-20.csv"), row.names = FALSE)
write.csv(bind_rows(s1, s2, s3), file.path(OUT_DIR, "Froh_summary_rep_old_new.csv"), row.names = FALSE)
tests_df <- do.call(rbind, tests)
write.csv(tests_df, file.path(OUT_DIR, "Froh_tests_rep_old_new.csv"), row.names = FALSE)

cat("=== ALL TESTS (rep = as reported, old = unrounded, new = corrected) ===\n")
print(tests_df %>% mutate(p = round(p, 4)))
cat("\nOutputs in:", OUT_DIR, "\n")
