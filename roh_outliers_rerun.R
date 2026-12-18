################################################################################
# Stenella attenuata | ROH: rerun of F_ROH- and outlier-dependent parts of
# Stenella_ROH_01-03 with corrected F_ROH (14 Dec 2026)
# File: roh_outliers_rerun.R
#
# v2 (18 Dec 2026; decided NV 18 Dec, option A): ROH length classes relabelled.
#   The class labels copied from script 01 sec. 3 gave ages 100x too old
#   (e.g. ">15 Mb, <~333 gen"); script 01 sec. 2 uses the correct expected length
#   L = 100 / (2g) cM (Thompson 2013, Genetics 194:301-326; as Stoffel et al. 2021,
#   Nat Commun 12:2972), which with 1 Mb = 1 cM gives >15 Mb < 3.3 gen,
#   4-15 Mb 3.3-12.5 gen, 0.5-4 Mb 12.5-100 gen, 0.1-0.5 Mb 100-500 gen. No class can
#   be tied to a PSMC event (events >= ~10 kyr give ROH below the 100-kb filter).
#   Now: classes named by length; expected age printed beside them, computed from the
#   class bounds with the formula (approximate: exponential spread, 1 Mb = 1 cM);
#   "PSMC-anchored" and "ancient" wording removed; legend title "ROH length class".
#   The stacked-bar file is renamed ROH_Stacked_LengthClasses_scaf1-20.pdf (v1's
#   ROH_Stacked_PSMCanchored_scaf1-20.pdf can be deleted); ROH_Outlier_Profile is
#   overwritten with the new labels. Class bounds, colours, data, tests and every
#   other figure unchanged.
#
# RUN AFTER: roh_froh_denominator_fix.R (reads its per-animal CSV)
#
# WHY: Stenella_ROH_01-03 used F_ROH with the wrong denominator (all contigs)
# and rounded to 2 decimals. Corrected F_ROH (Total_ROH / 1,959,637,510 bp,
# unrounded) gives 4 GOM outliers instead of 7. Everything below that depends
# on F_ROH values or on the outlier set is rerun. Plot code, labels, colours and
# settings are copied from scripts 01-03 unchanged; only the input values change.
# (v1 kept the PSMC-anchored class labels of script 01; v2 replaces them, see above.)
#
# RERUN HERE:
#   Script 01 sec. 3  ROH_Stacked_LengthClasses  (animals ordered by F_ROH; v2 name)
#   Script 01 sec. 4  outlier threshold, ROH_Outlier_Density, ROH_Outlier_Profile
#   Script 01 sec. 5  long ROH burden table + Long_ROH_burden_labeled
#   Script 02 B       ROH_PermutationTest (figure, corrected scale)
#   Script 02 D       outlier metadata table, Outlier_Geography, Outlier_Temporal,
#                     geographic summary, tissue source breakdown
#   Script 03 step 5  Depth_vs_FROH (figure)
#   Script 03 step 6  ROH_PermutationTest_CoverageFiltered (figure)
#   Script 03 step 7  outlier coverage validation
# All outputs get the suffix _scaf1-20 and go to ROH/denominator_fix_14Dec.
#
# NOT RERUN (do not depend on F_ROH): script 01 sec. 2 (length -> time
# arithmetic), script 02 A (quality vs length) and C (window correlations),
# script 03 steps 1-4 except the depth/F_ROH figure. Summary tests were
# already redone in roh_froh_denominator_fix.R.
#
# METADATA: script 02 D used All_MMMGL_Satt.xlsx (general lab sheet; Satt014 was
# under LabID MMR-SF-162, b-named BAMs not matched). This script uses the WGS sample
# sheet METADATA_GreenCanyon_WGS.xlsx and prints where the two sheets disagree.
#
# NOTE: permutation "difference" is ATL - GOM (alphabetical group order in
# the original code); x-axis labels corrected accordingly.
################################################################################

library(ggplot2)
library(dplyr)
library(tidyr)
library(data.table)
library(ggrepel)
library(scales)
library(readxl)
library(lubridate)

# ── PATHS ─────────────────────────────────────────────────────────────────────
WGS       <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis"
OUT_DIR   <- file.path(WGS, "ROH/denominator_fix_14Dec")
PER_ANIM  <- file.path(OUT_DIR, "Froh_per_animal_scaf1-20.csv")
SEGS      <- file.path(WGS, "ROH/Windows/Satt_ROH_regions.tsv")
META_XLSX <- file.path(WGS, "METADATA_GreenCanyon_WGS.xlsx")   # WGS sample sheet (190 animals)
OLD_XLSX  <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/All_MMMGL_Satt.xlsx"  # used by script 02
sfx       <- function(f) file.path(OUT_DIR, sub("\\.pdf$", "_scaf1-20.pdf", f))

g               <- 23
MIN_ROH_MB      <- 0.1
DEPTH_THRESHOLD <- 8
N_PERM          <- 10000

# ── LOAD (corrected F_ROH) ───────────────────────────────────────────────────
pa <- read.csv(PER_ANIM, check.names = FALSE)
stopifnot(nrow(pa) == 154, all(c("Froh_new", "Froh_filt_new", "Depth") %in% names(pa)))
metadata <- pa %>% transmute(Sample, Location, Froh = Froh_new)

segments <- fread(SEGS, header = FALSE,
                  col.names = c("Type", "Sample", "CHR", "Start", "End",
                                "Length_bp", "Markers", "Quality"))
segments$Sample    <- gsub("_clipped_realigned.bam", "", gsub(".*/", "", segments$Sample))
segments$Length_Mb <- segments$Length_bp / 1e6
segments <- left_join(segments, metadata[, c("Sample", "Location", "Froh")], by = "Sample")
stopifnot(!any(is.na(segments$Location)))
segments_filtered <- segments %>% filter(Length_Mb >= MIN_ROH_MB)

# ── OUTLIERS (script 01 sec. 4) ──────────────────────────────────────────────
cat("=== OUTLIER IDENTIFICATION (corrected F_ROH) ===\n")
gom_stats <- metadata %>% filter(Location == "Gulf of Mexico") %>%
  summarize(mean_F = mean(Froh), sd_F = sd(Froh))
outlier_threshold <- gom_stats$mean_F + 1.5 * gom_stats$sd_F
cat(sprintf("GOM mean F_ROH = %.4f, SD = %.4f\n", gom_stats$mean_F, gom_stats$sd_F))
cat(sprintf("Outlier threshold (mean + 1.5*SD) = %.4f\n", outlier_threshold))
outliers <- metadata %>% filter(Location == "Gulf of Mexico", Froh >= outlier_threshold) %>%
  arrange(desc(Froh))
print(outliers)
if (!setequal(outliers$Sample, pa$Sample[pa$outlier_new]))
  stop("Outlier set differs from roh_froh_denominator_fix.R output")
cat("\n")

# v2: length classes, with the expected generations to the common ancestor from
# L = 100 / (2g) cM (Thompson 2013), 1 Mb = 1 cM: g = 100 / (2 * L_Mb)
gen_of <- function(L_Mb) format(signif(100 / (2 * L_Mb), 3), trim = TRUE)
class_levels <- c(sprintf(">15 Mb\n(< ~%s gen)", gen_of(15)),
                  sprintf("4-15 Mb\n(~%s-%s gen)", gen_of(15), gen_of(4)),
                  sprintf("0.5-4 Mb\n(~%s-%s gen)", gen_of(4), gen_of(0.5)),
                  sprintf("%s-0.5 Mb\n(~%s-%s gen)", MIN_ROH_MB, gen_of(0.5), gen_of(MIN_ROH_MB)))
stopifnot(min(segments_filtered$Length_Mb) >= MIN_ROH_MB)
cat("ROH length classes (expected generations to the common ancestor):\n")
cat(paste0("  ", gsub("\n", " ", class_levels), collapse = "\n"), "\n\n")
class_cols <- setNames(c("#67000d", "#fc8d59", "#fee090", "#4575b4"), class_levels)

segments_filtered <- segments_filtered %>%
  mutate(Class_anchored = factor(case_when(
    Length_Mb < 0.5                   ~ class_levels[4],
    Length_Mb >= 0.5 & Length_Mb < 4  ~ class_levels[3],
    Length_Mb >= 4   & Length_Mb < 15 ~ class_levels[2],
    Length_Mb >= 15                   ~ class_levels[1]), levels = class_levels))

# ── SCRIPT 01 SEC. 3: STACKED BAR ────────────────────────────────────────────
fig2_data <- segments_filtered %>%
  group_by(Sample, Location, Class_anchored) %>%
  summarize(Sum_Mb = sum(Length_Mb), .groups = "drop") %>%
  left_join(metadata[, c("Sample", "Froh")], by = "Sample") %>%
  arrange(desc(Froh)) %>%
  mutate(Sample = factor(Sample, levels = unique(Sample)))
fig2 <- ggplot(fig2_data, aes(x = Sample, y = Sum_Mb, fill = Class_anchored)) +
  geom_bar(stat = "identity", position = "stack", width = 1) +
  facet_grid(~ Location, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = class_cols) +
  theme_bw() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        panel.grid.major = element_blank(), legend.position = "bottom",
        legend.title = element_text(face = "bold")) +
  labs(title = "ROH Composition by Length Class",
       subtitle = paste0("Expected generations to the common ancestor: L = 100/(2g) cM, 1 Mb \u2248 1 cM (approximate; g = ",
                         g, " yr) | segments > 100 kb | sorted by F_ROH"),
       y = "Total Length of ROH (Mb)",
       x = "Individual (sorted by F_ROH, high \u2192 low)", fill = "ROH length class")
ggsave(device = cairo_pdf, sfx("ROH_Stacked_LengthClasses.pdf"), fig2, width = 14, height = 6)

# ── SCRIPT 01 SEC. 4: OUTLIER DENSITY + PROFILE ──────────────────────────────
compare_data <- segments_filtered %>% filter(Location == "Gulf of Mexico") %>%
  mutate(Group = ifelse(Sample %in% outliers$Sample, "Outlier GOM", "Typical GOM"))
fig3a <- ggplot(compare_data, aes(x = Length_Mb, fill = Group, color = Group)) +
  geom_density(alpha = 0.4, adjust = 1.5) +
  scale_x_log10(labels = scales::comma) +
  scale_fill_manual(values  = c("Outlier GOM" = "#67000d", "Typical GOM" = "#fc8d59")) +
  scale_color_manual(values = c("Outlier GOM" = "#67000d", "Typical GOM" = "#fc8d59")) +
  theme_bw() +
  labs(title = "ROH Length Distribution: Outlier vs Typical GOM Individuals",
       subtitle = "Outliers defined as F_ROH > mean + 1.5 SD | segments > 100 kb only",
       x = "ROH Segment Length (Mb, log scale)", y = "Density", fill = NULL, color = NULL)
ggsave(device = cairo_pdf, sfx("ROH_Outlier_Density.pdf"), fig3a, width = 8, height = 5)

fig3b_data <- segments_filtered %>% filter(Sample %in% outliers$Sample) %>%
  group_by(Sample, Class_anchored) %>% summarize(Sum_Mb = sum(Length_Mb), .groups = "drop")
cat("=== Outlier ROH composition (Mb, segments > 100 kb) ===\n")
print(as.data.frame(fig3b_data %>% mutate(Class_anchored = gsub("\n", " ", Class_anchored)) %>%
                      pivot_wider(names_from = Class_anchored, values_from = Sum_Mb, values_fill = 0)))
cat("\n")
fig3b <- ggplot(fig3b_data, aes(x = Sample, y = Sum_Mb, fill = Class_anchored)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(values = class_cols) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom") +
  labs(title = "ROH Profile of High-Inbreeding Outlier Individuals",
       subtitle = "Is elevated F_ROH driven by long (recent) or short (older) segments?",
       x = NULL, y = "Total ROH Length (Mb)", fill = "ROH length class")
ggsave(device = cairo_pdf, sfx("ROH_Outlier_Profile.pdf"), fig3b, width = 10, height = 6)

# ── SCRIPT 01 SEC. 5: LONG ROH BURDEN ────────────────────────────────────────
cat("=== LONG ROH BURDEN (segments >= 0.5 Mb) ===\n")
long_burden <- segments %>% filter(Length_Mb >= 0.5) %>%
  group_by(Sample, Location) %>%
  summarize(n_long_segments = n(), total_long_Mb = sum(Length_Mb),
            max_segment_Mb = max(Length_Mb), .groups = "drop") %>%
  right_join(metadata[, c("Sample", "Location", "Froh")], by = c("Sample", "Location")) %>%
  mutate(n_long_segments = replace_na(n_long_segments, 0),
         total_long_Mb   = replace_na(total_long_Mb, 0),
         max_segment_Mb  = replace_na(max_segment_Mb, 0),
         is_outlier = case_when(
           Froh >= outlier_threshold & Location == "Gulf of Mexico" ~ "Outlier GOM",
           Location == "Gulf of Mexico" ~ "Typical GOM",
           TRUE ~ "NW Atlantic"))
print(as.data.frame(long_burden %>% group_by(is_outlier) %>%
                      summarize(n = n(), mean_n_long = round(mean(n_long_segments), 2),
                                mean_total_Mb = round(mean(total_long_Mb), 2),
                                mean_max_seg = round(mean(max_segment_Mb), 2),
                                prop_with_any = round(mean(n_long_segments > 0), 2))))
cat("Per outlier:\n")
print(as.data.frame(long_burden %>% filter(is_outlier == "Outlier GOM") %>%
                      arrange(desc(Froh)) %>% transmute(Sample, Froh = round(Froh, 4), n_long_segments,
                                                        total_long_Mb = round(total_long_Mb, 2),
                                                        max_segment_Mb = round(max_segment_Mb, 2))))
cat("\n")

set.seed(42)
outlier_pts <- long_burden %>% filter(is_outlier == "Outlier GOM") %>%
  mutate(x_jit = 2 + runif(n(), -0.15, 0.15),
         y_jit = total_long_Mb + runif(n(), -0.005, 0.005))
non_outlier_pts <- long_burden %>% filter(is_outlier != "Outlier GOM")
fig5 <- ggplot() +
  geom_jitter(data = non_outlier_pts, aes(x = is_outlier, y = total_long_Mb, color = is_outlier),
              width = 0.15, size = 2.5, alpha = 0.7) +
  geom_point(data = outlier_pts, aes(x = x_jit, y = y_jit), color = "#67000d", size = 2.5, alpha = 0.7) +
  geom_label_repel(data = outlier_pts, aes(x = x_jit, y = y_jit, label = Sample),
                   size = 2.8, color = "#67000d", box.padding = 0.5, point.padding = 0.3,
                   max.overlaps = Inf, nudge_x = 0.5, direction = "y",
                   segment.color = "grey50", segment.size = 0.3) +
  scale_x_discrete(limits = c("NW Atlantic", "Outlier GOM", "Typical GOM")) +
  scale_color_manual(values = c("Typical GOM" = "#fc8d59", "NW Atlantic" = "#2c7bb6")) +
  theme_bw() + theme(legend.position = "none") +
  labs(title = "Long ROH Burden (>0.5 Mb) per Individual",
       subtitle = "Outlier GOM individuals labeled | elevated F_ROH not driven by long segments",
       x = NULL, y = "Total length of ROH segments >0.5 Mb (Mb)")
ggsave(device = cairo_pdf, sfx("Long_ROH_burden_labeled.pdf"), fig5, width = 10, height = 7)

# ── PERMUTATION HELPER (reproduces scripts 02/03: seed 42, ATL - GOM) ────────
perm_diffs <- function(x, loc) {
  dm <- function(l) unname(diff(tapply(x, l, mean)))
  obs <- dm(loc); set.seed(42)
  pd <- vapply(seq_len(N_PERM), function(i) dm(sample(loc)), numeric(1))
  list(obs = obs, pd = pd, p = mean(abs(pd) >= abs(obs)))
}
perm_fig <- function(pt, title, subtitle, xoff) {
  ggplot(data.frame(diff = pt$pd), aes(x = diff)) +
    geom_histogram(bins = 80, fill = "grey70", color = "grey50") +
    geom_vline(xintercept =  pt$obs, color = "#d7191c", linewidth = 1.2, linetype = "solid") +
    geom_vline(xintercept = -pt$obs, color = "#d7191c", linewidth = 1.2, linetype = "dashed") +
    annotate("text", x = abs(pt$obs) + xoff, y = Inf,   # right of the rightmost red line
             label = sprintf("Observed diff\np = %.4f", pt$p),
             vjust = 1.5, hjust = 0, color = "#d7191c", size = 3.5) +
    theme_bw() +
    labs(title = title, subtitle = subtitle,
         x = "Permuted difference in mean F_ROH (ATL - GOM)", y = "Count")
}

# ── SCRIPT 02 B: PERMUTATION FIGURE, >100 kb, all 154 ────────────────────────
ptB <- perm_diffs(pa$Froh_filt_new, pa$Location)
cat(sprintf("Script 02 B permutation (>100 kb, n=154): obs ATL-GOM %.6f, p = %.4f\n",
            ptB$obs, ptB$p))
figB <- perm_fig(ptB, "Permutation Test: Difference in Mean Filtered F_ROH",
                 sprintf("%d permutations | red lines = observed difference (two-tailed)", N_PERM),
                 diff(range(ptB$pd)) * 0.02)
ggsave(device = cairo_pdf, sfx("ROH_PermutationTest.pdf"), figB, width = 8, height = 5)

# ── SCRIPT 03 STEP 5: DEPTH vs F_ROH FIGURE ──────────────────────────────────
depth_froh <- pa %>% transmute(Sample, Location, Froh = Froh_new, Avg.Read.Depth = Depth)
cor_test <- suppressWarnings(cor.test(depth_froh$Avg.Read.Depth, depth_froh$Froh,
                                      method = "spearman", use = "complete.obs"))
cat(sprintf("Script 03 step 5 Spearman depth vs F_ROH: r = %.4f, p = %.4f\n",
            cor_test$estimate, cor_test$p.value))
figS2 <- ggplot(depth_froh %>% filter(!is.na(Location), !is.na(Avg.Read.Depth)),
                aes(x = Avg.Read.Depth, y = Froh, color = Location)) +
  geom_point(size = 2, alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.8) +
  geom_vline(xintercept = DEPTH_THRESHOLD, linetype = "dashed", color = "grey40") +
  annotate("text", x = DEPTH_THRESHOLD + 0.3, y = max(depth_froh$Froh, na.rm = TRUE) * 0.97,
           label = paste0(DEPTH_THRESHOLD, "x threshold"), hjust = 0, size = 3.5, color = "grey30") +
  annotate("text", x = max(depth_froh$Avg.Read.Depth, na.rm = TRUE) * 0.7,
           y = max(depth_froh$Froh, na.rm = TRUE) * 0.97,
           label = sprintf("Spearman r = %.4f\np = %.4f", cor_test$estimate, cor_test$p.value),
           hjust = 0, size = 3.5) +
  scale_color_manual(values = c("NW Atlantic" = "#2c7bb6", "Gulf of Mexico" = "#d7191c")) +
  theme_bw() + theme(legend.position = "bottom") +
  labs(title = "Sequencing Depth vs F_ROH",
       subtitle = "Is elevated F_ROH driven by low coverage artifacts?",
       x = "Mean Sequencing Depth (x)", y = expression(F[ROH]), color = "Population")
ggsave(device = cairo_pdf, sfx("Depth_vs_FROH.pdf"), figS2, width = 8, height = 6)

# ── SCRIPT 03 STEP 6: >=8x PERMUTATION FIGURE ────────────────────────────────
filtered_data <- depth_froh %>% filter(!is.na(Location), Avg.Read.Depth >= DEPTH_THRESHOLD)
ptS3 <- perm_diffs(filtered_data$Froh, filtered_data$Location)
cat(sprintf("Script 03 step 6 permutation (>=8x): obs ATL-GOM %.6f, p = %.4f\n\n",
            ptS3$obs, ptS3$p))
figS3 <- perm_fig(ptS3, "Permutation Test: Filtered Dataset (depth >= 8x)",
                  sprintf("%d permutations | n=%d GOM, n=%d ATL after coverage filter", N_PERM,
                          sum(filtered_data$Location == "Gulf of Mexico"),
                          sum(filtered_data$Location == "NW Atlantic")),
                  diff(range(ptS3$pd)) * 0.02)
ggsave(device = cairo_pdf, sfx("ROH_PermutationTest_CoverageFiltered.pdf"), figS3, width = 8, height = 5)

# ── SCRIPT 03 STEP 7: OUTLIER COVERAGE ───────────────────────────────────────
cat("=== OUTLIER COVERAGE VALIDATION ===\n")
print(depth_froh %>% filter(Sample %in% outliers$Sample) %>%
        mutate(Froh = round(Froh, 4),
               Passes_filter = ifelse(Avg.Read.Depth >= DEPTH_THRESHOLD, "YES", "NO")) %>%
        select(Sample, Froh, Avg.Read.Depth, Passes_filter) %>% arrange(desc(Froh)))
cat("\n")

# ── SCRIPT 02 D: OUTLIER METADATA ────────────────────────────────────────────
cat("=== OUTLIER METADATA ANALYSIS ===\n")
# Metadata now from the WGS sample sheet (as ngsadmix_05/06 and 01b), not
# All_MMMGL_Satt.xlsx (script 02). IDs matched with any trailing "b" removed
# (4 BAMs are named 8Satt043b, 8Satt045b, 9664GOMb, 9686GOMb).
parse_date <- function(d) {
  if (is.numeric(d)) as.Date(d, origin = "1899-12-30")
  else if (is.character(d)) as.Date(d, optional = TRUE)   # non-standard text -> NA
  else as.Date(d)
}
read_meta <- function(f, id_col) {
  read_excel(f) %>%
    select(Sample = all_of(id_col), Date = `Collection Date`, Location_gen = `General Location`,
           Lat = `Latitude`, Lon = `Longitude`, Sex = `Sex`, Tissue_source = `Tissue Source`,
           Specific_loc = `Specific Location`, Cruise = `Cruise`, Length_cm = `length (cm)`) %>%
    mutate(Sample = sub("b$", "", trimws(as.character(Sample)))) %>%
    distinct(Sample, .keep_all = TRUE) %>%
    mutate(Date_parsed = parse_date(Date), Year = year(Date_parsed))
}
meta_clean <- read_meta(META_XLSX, "Lab ID #")
cat(sprintf("WGS sheet: %d animals with a collection year, %d without\n", sum(!is.na(meta_clean$Year)), sum(is.na(meta_clean$Year))))

# Compare with the spreadsheet script 02 used, for the 154 animals
meta_old <- read_meta(OLD_XLSX, "LabID")
keys <- sub("b$", "", metadata$Sample)
cmp <- data.frame(Sample = metadata$Sample, key = keys) %>%
  left_join(meta_clean %>% select(key = Sample, Lat, Lon, Year, Tissue_source), by = "key") %>%
  left_join(meta_old %>% select(key = Sample, Lat_old = Lat, Lon_old = Lon, Year_old = Year,
                                Tissue_old = Tissue_source), by = "key")
diff_rows <- cmp %>% filter(
  is.na(Lat) != is.na(Lat_old) | abs(Lat - Lat_old) > 1e-4 |
    is.na(Lon) != is.na(Lon_old) | abs(Lon - Lon_old) > 1e-4 |
    is.na(Year) != is.na(Year_old) | Year != Year_old |
    is.na(Tissue_source) != is.na(Tissue_old) | tolower(Tissue_source) != tolower(Tissue_old))
cat(sprintf("WGS sheet vs All_MMMGL_Satt.xlsx, 154 ROH animals: %d differ in Lat/Lon/Year/Tissue (case ignored)\n",
            nrow(diff_rows)))
if (nrow(diff_rows)) print(as.data.frame(diff_rows %>% select(-key)))
cat(sprintf("Tissue labels differing only in capitalisation: %d\n",
            sum(!is.na(cmp$Tissue_source) & !is.na(cmp$Tissue_old) &
                  cmp$Tissue_source != cmp$Tissue_old &
                  tolower(cmp$Tissue_source) == tolower(cmp$Tissue_old))))
cat("\n")
all_with_meta <- metadata %>% mutate(LabID_key = sub("b$", "", Sample)) %>%
  left_join(meta_clean, by = c("LabID_key" = "Sample")) %>%
  mutate(Outlier_status = case_when(
    Froh >= outlier_threshold & Location == "Gulf of Mexico" ~ "Outlier GOM",
    Location == "Gulf of Mexico" ~ "Typical GOM",
    TRUE ~ "NW Atlantic"))
cat(sprintf("Animals matched to metadata spreadsheet: %d of %d\n",
            sum(keys %in% meta_clean$Sample), nrow(metadata)))
cat("\nOutlier individual metadata:\n")
print(as.data.frame(all_with_meta %>% filter(Outlier_status == "Outlier GOM") %>%
                      select(Sample, Froh, Lat, Lon, Year, Tissue_source, Specific_loc) %>%
                      mutate(Froh = round(Froh, 4)) %>% arrange(desc(Froh))))

gom_map_data <- all_with_meta %>% filter(Location == "Gulf of Mexico", !is.na(Lat), !is.na(Lon))
figD1 <- ggplot(gom_map_data, aes(x = Lon, y = Lat, color = Outlier_status, size = Froh,
                                  shape = Tissue_source)) +
  geom_point(alpha = 0.7) +
  geom_label_repel(data = gom_map_data %>% filter(Outlier_status == "Outlier GOM"),
                   aes(label = Sample), size = 2.5, color = "#67000d", box.padding = 0.4,
                   max.overlaps = Inf, show.legend = FALSE) +
  scale_color_manual(values = c("Outlier GOM" = "#67000d", "Typical GOM" = "#fc8d59")) +
  scale_size_continuous(range = c(1.5, 5)) +
  coord_fixed(ratio = 1.2,
              xlim = c(min(gom_map_data$Lon, na.rm = TRUE) - 1, max(gom_map_data$Lon, na.rm = TRUE) + 1),
              ylim = c(min(gom_map_data$Lat, na.rm = TRUE) - 1, max(gom_map_data$Lat, na.rm = TRUE) + 1)) +
  theme_bw() +
  labs(title = "Geographic Distribution of GOM Samples",
       subtitle = "Outlier individuals labeled | point size = F_ROH",
       x = "Longitude", y = "Latitude", color = "Group", size = expression(F[ROH]),
       shape = "Tissue Source")
ggsave(device = cairo_pdf, sfx("Outlier_Geography.pdf"), figD1, width = 10, height = 7)

figD2 <- ggplot(all_with_meta %>% filter(Location == "Gulf of Mexico", !is.na(Year)),
                aes(x = Year, y = Froh, color = Outlier_status)) +
  geom_point(size = 2.5, alpha = 0.7) +
  geom_hline(yintercept = outlier_threshold, linetype = "dashed", color = "grey40") +
  geom_label_repel(data = all_with_meta %>% filter(Outlier_status == "Outlier GOM", !is.na(Year)),
                   aes(label = Sample), size = 2.5, color = "#67000d", box.padding = 0.4,
                   max.overlaps = Inf, show.legend = FALSE) +
  scale_color_manual(values = c("Outlier GOM" = "#67000d", "Typical GOM" = "#fc8d59")) +
  theme_bw() + theme(legend.position = "bottom") +
  labs(title = "F_ROH by Collection Year: GOM Samples",
       subtitle = "Dashed line = outlier threshold (mean + 1.5 SD)",
       x = "Collection Year", y = expression(F[ROH]), color = NULL)
ggsave(device = cairo_pdf, sfx("Outlier_Temporal.pdf"), figD2, width = 9, height = 6)

cat("\nGeographic summary (GOM only):\n")
print(as.data.frame(all_with_meta %>% filter(Location == "Gulf of Mexico", !is.na(Lat)) %>%
                      group_by(Outlier_status) %>%
                      summarize(n = n(), mean_Lat = round(mean(Lat), 2), mean_Lon = round(mean(Lon), 2),
                                sd_Lat = round(sd(Lat), 2), sd_Lon = round(sd(Lon), 2),
                                year_range = paste0(min(Year, na.rm = TRUE), "-", max(Year, na.rm = TRUE)))))
cat("\nTissue source breakdown:\n")
print(as.data.frame(all_with_meta %>% filter(Location == "Gulf of Mexico") %>%
                      count(Outlier_status, Tissue_source)))

cat("\nAll outputs (suffix _scaf1-20) in:", OUT_DIR, "\n")
print(list.files(OUT_DIR, pattern = "_scaf1-20\\.pdf$"))
