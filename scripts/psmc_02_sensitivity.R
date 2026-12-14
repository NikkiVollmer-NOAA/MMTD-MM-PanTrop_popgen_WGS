# =============================================================================
# PSMC sensitivity figures: mutation rate and generation time
# Species: Stenella attenuata (pantropical spotted dolphin)
# Populations: Western North Atlantic (ATL) and Gulf of Mexico (GOM)
# Author: Nicole Vollmer
# Date: 14 Dec 2026
#
# Companion to psmc_01_plots.R (main figure, mu = 1.5e-8, g = 23).
# Makes the same figures for the sensitivity scalings, in one layout each,
# with the standard scaling as the reference panel / column:
#   _mu1.5      mu = 1.5e-8, g = 23  (standard, as in psmc_01_plots.R)
#   _mu1.0      mu = 1.0e-8, g = 23
#   _mu2.5      mu = 2.5e-8, g = 23
#   _mu1.5_g12  mu = 1.5e-8, g = 12
#
# Input: psmc_plot.pl -R tables, scaffolds 1-20 rerun (14 Dec 2026), all in one folder:
#   <ID>_<scaling>.0.txt = main run; .1.txt-.100.txt = bootstraps
#   Columns (psmc_plot.pl source): col 1 = years before present, col 2 = Ne / 10,000,
#   col 3 = a #segments diagnostic (not Ne; read as Ne by mistake in the June script, corrected 14 Dec 2026)
#
# Differences from psmc_01_plots.R (decided by NV, 14 Dec 2026):
#   - The time window keeps the same PSMC intervals in every panel: the rows of
#     each run that fall between 10,000 and 3,000,000 years at the standard
#     scaling (as in psmc_01_plots.R). So every panel shows the same estimates,
#     only rescaled. The recent-Ne summary uses the same rule (10k-50k years at
#     the standard scaling).
#   - Axes are shared across panels and set from the data (the 25,000 Ne cap
#     of psmc_01_plots.R would cut off the mu = 1.0e-8 curves). The y-axis
#     limit only zooms (coord_cartesian); no data are dropped.
#   - Plot 3 of psmc_01_plots.R (g = 12 by multiplying time by 12/23) is replaced
#     by the real g = 12 tables; the script checks that the two agree.
#
# Outputs (in <data_dir>/plots):
#   Stenella_PSMC_Sensitivity_Combined.pdf / .jpeg   2 x 2 panels, all animals
#   Stenella_PSMC_Sensitivity_Facet.pdf / .jpeg      8 animals x 4 scalings
#   psmc_sensitivity_summary.csv                     recent Ne, peak Ne and time
# =============================================================================

library(ggplot2)
library(scales)

# =============================================================================
# 1. PATHS
# =============================================================================
data_dir <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/autosomes/psmc/psmc_auto_Rtables_14Dec"
out_dir  <- file.path(data_dir, "plots"); dir.create(out_dir, showWarnings = FALSE); setwd(out_dir)

# =============================================================================
# 2. SAMPLES, POPULATIONS, SCALINGS
# =============================================================================
samples <- c("7Satt014", "7Satt013", "Satt008", "7Satt015",
             "8Satt068", "515-01",   "8Satt196", "8Satt040")
populations <- c("Atlantic",     "Atlantic",     "Atlantic",     "Atlantic",
                 "Gulf of Mexico","Gulf of Mexico","Gulf of Mexico","Gulf of Mexico")
pop_lookup <- setNames(populations, samples)

scalings <- c("mu1.5", "mu1.0", "mu2.5", "mu1.5_g12")
# Panel labels as plotmath (renders mu, x and the superscript minus on every device)
scaling_labels <- c(mu1.5     = '"Standard:"~mu==1.5%*%10^-8*","~g==23',
                    mu1.0     = 'mu=="1.0"%*%10^-8*","~g==23',
                    mu2.5     = 'mu==2.5%*%10^-8*","~g==23',
                    mu1.5_g12 = 'mu==1.5%*%10^-8*","~g==12')
# Plain-text labels for the summary table
scaling_text <- c(mu1.5     = "standard: mu = 1.5e-8, g = 23",
                  mu1.0     = "mu = 1.0e-8, g = 23",
                  mu2.5     = "mu = 2.5e-8, g = 23",
                  mu1.5_g12 = "mu = 1.5e-8, g = 12")
ref <- "mu1.5"

# =============================================================================
# 3. READ ALL TABLES (8 animals x 4 scalings x 101 runs)
# =============================================================================
read_one <- function(s, sc, i) {
  f <- file.path(data_dir, paste0(s, "_", sc, ".", i, ".txt"))
  if (!file.exists(f)) return(NULL)
  df <- read.table(f, col.names = c("YBP", "Ne_1e4", "n_seg", "col4", "col5"))
  data.frame(id = s, Region = pop_lookup[[s]], scaling = sc, rep = i,
             row = seq_len(nrow(df)), YBP = df$YBP, Ne = df$Ne_1e4 * 1e4)
}

cat("Loading tables...\n")
all_data <- do.call(rbind, lapply(samples, function(s)
  do.call(rbind, lapply(scalings, function(sc)
    do.call(rbind, lapply(0:100, function(i) read_one(s, sc, i)))))))

if (is.null(all_data)) stop("No PSMC tables found in ", data_dir, " (expected e.g. 7Satt014_mu1.5.0.txt)")
n_files <- aggregate(rep ~ id + scaling, data = unique(all_data[, c("id", "scaling", "rep")]), FUN = length)
cat("Runs read per animal and scaling (expected 101):",
    paste(sort(unique(n_files$rep)), collapse = ", "), "\n")
stopifnot(all(n_files$rep == 101), nrow(n_files) == length(samples) * length(scalings))

# Same number of rows in every scaling of the same run (same PSMC result, rescaled)
nrows <- aggregate(row ~ id + rep + scaling, data = all_data, FUN = max)
nrows_check <- aggregate(row ~ id + rep, data = nrows, FUN = function(x) length(unique(x)))
stopifnot(all(nrows_check$row == 1))

# =============================================================================
# 4. CHECK: real g = 12 tables vs the psmc_01_plots.R shortcut (time x 12/23)
#    and the mu scalings vs the expected factors (Ne and time both x 1.5/mu)
# =============================================================================
key <- paste(all_data$id, all_data$rep, all_data$row)
r   <- all_data[all_data$scaling == ref, ]
r_key <- paste(r$id, r$rep, r$row)
check_scaling <- function(sc, f_time, f_ne) {
  x <- all_data[all_data$scaling == sc, ]
  m <- match(paste(x$id, x$rep, x$row), r_key)
  ok <- r$YBP[m] > 0
  c(time = max(abs(x$YBP[ok] / (r$YBP[m][ok] * f_time) - 1)),
    Ne   = max(abs(x$Ne / (r$Ne[m] * f_ne) - 1)))
}
cat("\nCheck: largest relative difference from the expected rescaling (should be ~0):\n")
chk <- rbind(mu1.0     = check_scaling("mu1.0",     1.5,     1.5),
             mu2.5     = check_scaling("mu2.5",     1.5/2.5, 1.5/2.5),
             mu1.5_g12 = check_scaling("mu1.5_g12", 12/23,   1))
print(signif(chk, 3))
if (any(chk > 1e-6)) stop("Rescaling check failed: a column does not rescale as expected (is column 2 read as Ne?)")

# =============================================================================
# 5. TIME WINDOW: same PSMC intervals in every panel
#    keep rows whose standard-scaling YBP is within 10k-3M (as psmc_01_plots.R)
# =============================================================================
r$keep   <- r$YBP > 1e4 & r$YBP < 3e6
r$recent <- r$YBP >= 1e4 & r$YBP <= 5e4
m <- match(key, r_key)
all_data$keep   <- r$keep[m]
all_data$recent <- r$recent[m]

plot_data <- all_data[all_data$keep, ]
plot_data$scaling_label <- factor(scaling_labels[plot_data$scaling], levels = scaling_labels[scalings])
main_data <- plot_data[plot_data$rep == 0, ]
boot_data <- plot_data[plot_data$rep != 0, ]

# Shared axes from the data
x_lim <- range(plot_data$YBP)
x_brk <- c(1e3, 3e3, 1e4, 3e4, 1e5, 3e5, 1e6, 3e6, 1e7, 3e7)
x_lab <- c("1k", "3k", "10k", "30k", "100k", "300k", "1M", "3M", "10M", "30M")
keep_brk <- x_brk >= x_lim[1] / 1.01 & x_brk <= x_lim[2] * 1.01
y_max <- ceiling(max(main_data$Ne) * 1.15 / 5000) * 5000
cat("\nx-axis (years):", format(round(x_lim), big.mark = ","), "\n")
cat("y-axis limit (Ne):", format(y_max, big.mark = ","), "(main runs; bootstraps above this are clipped in the view only)\n")

pop_colors <- c("Atlantic" = "#2c7bb6", "Gulf of Mexico" = "#d7191c")

base_layers <- list(
  scale_x_log10(limits = x_lim, breaks = x_brk[keep_brk], labels = x_lab[keep_brk]),
  scale_y_continuous(labels = scales::comma),
  coord_cartesian(ylim = c(0, y_max)),
  scale_color_manual(values = pop_colors),
  theme_bw(),
  labs(x = "Years Before Present", y = "Effective Population Size (Ne)", color = "Population")
)

# =============================================================================
# 6. FIGURE 1: all animals, 2 x 2 panels (as plot 1 of psmc_01_plots.R)
# =============================================================================
cat("Generating combined sensitivity plot...\n")
p1 <- ggplot() +
  geom_step(data = boot_data, aes(x = YBP, y = Ne, group = interaction(id, rep), color = Region),
            alpha = 0.05, linewidth = 0.3) +
  geom_step(data = main_data, aes(x = YBP, y = Ne, group = id, color = Region),
            alpha = 0.9, linewidth = 0.8) +
  facet_wrap(~ scaling_label, nrow = 2, labeller = label_parsed) +
  base_layers +
  annotation_logticks(sides = "b") +
  labs(title    = "PSMC sensitivity to mutation rate and generation time: Stenella attenuata",
       subtitle = "Scaffolds 1-20 | faint lines = 100 bootstraps | same PSMC intervals in every panel") +
  theme(legend.position = "bottom", legend.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold"),
        plot.subtitle = element_text(size = 9, color = "grey40"))

ggsave("Stenella_PSMC_Sensitivity_Combined.pdf",  p1, width = 12, height = 9, device = cairo_pdf)
ggsave("Stenella_PSMC_Sensitivity_Combined.jpeg", p1, width = 12, height = 9, dpi = 300)
cat("Saved: Stenella_PSMC_Sensitivity_Combined.pdf / .jpeg\n")

# =============================================================================
# 7. FIGURE 2: 8 animals x 4 scalings (as plot 2 of psmc_01_plots.R)
# =============================================================================
cat("Generating facet sensitivity plot...\n")
label_order <- c(paste("Atlantic:",       sort(samples[populations == "Atlantic"])),
                 paste("Gulf of Mexico:", sort(samples[populations == "Gulf of Mexico"])))
for (nm in c("main_data", "boot_data")) {
  d <- get(nm)
  d$animal <- factor(paste(d$Region, d$id, sep = ": "), levels = label_order)
  assign(nm, d)
}

p2 <- ggplot() +
  geom_step(data = boot_data, aes(x = YBP, y = Ne, group = interaction(id, rep), color = Region),
            alpha = 0.07, linewidth = 0.3) +
  geom_step(data = main_data, aes(x = YBP, y = Ne, group = id, color = Region),
            alpha = 0.95, linewidth = 0.8) +
  facet_grid(animal ~ scaling_label, labeller = labeller(scaling_label = label_parsed)) +
  base_layers +
  labs(title    = "PSMC sensitivity by individual: Stenella attenuata",
       subtitle = "Scaffolds 1-20 | faint lines = 100 bootstraps | same PSMC intervals in every panel") +
  theme(legend.position = "bottom", legend.title = element_text(face = "bold"),
        strip.text = element_text(size = 7, face = "bold"),
        axis.text  = element_text(size = 6),
        panel.spacing = unit(0.6, "lines"),
        plot.subtitle = element_text(size = 9, color = "grey40"))

ggsave("Stenella_PSMC_Sensitivity_Facet.pdf",  p2, width = 12, height = 18, device = cairo_pdf)
ggsave("Stenella_PSMC_Sensitivity_Facet.jpeg", p2, width = 12, height = 18, dpi = 300)
cat("Saved: Stenella_PSMC_Sensitivity_Facet.pdf / .jpeg\n")

# =============================================================================
# 8. SUMMARY TABLE (as section 10 of psmc_01_plots.R, for every scaling)
#    recent Ne = mean over the intervals at 10k-50k years at the standard scaling
# =============================================================================
cat("\n=== SUMMARY STATISTICS (main runs) ===\n")
summ <- do.call(rbind, lapply(scalings, function(sc) do.call(rbind, lapply(samples, function(s) {
  d  <- all_data[all_data$scaling == sc & all_data$id == s & all_data$rep == 0, ]
  dk <- d[d$keep, ]
  rc <- d[d$recent, ]
  data.frame(scaling = sc, setting = scaling_text[[sc]], id = s, Region = pop_lookup[[s]],
             recent_n_intervals = nrow(rc),
             recent_Ne = if (nrow(rc) > 0) round(mean(rc$Ne)) else NA,
             recent_window_years = if (nrow(rc) > 0) paste(format(round(range(rc$YBP)), big.mark = ",", trim = TRUE), collapse = "-") else "none",
             peak_Ne = round(max(dk$Ne)),
             peak_YBP = round(dk$YBP[which.max(dk$Ne)]))
}))))
old_width <- options(width = 200)
print(summ[, c("scaling", "id", "Region", "recent_n_intervals", "recent_Ne", "recent_window_years", "peak_Ne", "peak_YBP")], row.names = FALSE)
options(old_width)
write.csv(summ, "psmc_sensitivity_summary.csv", row.names = FALSE)
cat("\nSaved: psmc_sensitivity_summary.csv\n")
cat("All outputs in:", getwd(), "\n")
