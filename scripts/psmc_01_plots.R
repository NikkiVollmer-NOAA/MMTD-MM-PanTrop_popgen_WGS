# =============================================================================
# PSMC Demographic History Plotting Script
# Species: Stenella attenuata (pantropical spotted dolphin)
# Populations: Western North Atlantic (ATL) and Gulf of Mexico (GOM)
# Author: Nicole Vollmer
# Date: June 2026
#
# Input files: psmc_plot.pl -R output (.txt files)
#   - One .0.txt file per individual = main PSMC run
#   - .1.txt through .100.txt per individual = bootstrap replicates
#
# Scaling parameters:
#   mu = 1.5e-8 per site per generation (Moura et al. 2014; Suzuki et al. 2022)
#   or mu = 2.5e-8 just to see what it does
#   g  = 23 years (Taylor et al. 2007)
#
# Column format of input .txt files (from psmc_plot.pl -R):
#   Col 1: YBP       = Years before present (already scaled)
#   Col 2: Ne / 10,000 (psmc_plot.pl: lambda * N0 / 10000)
#   Col 3: #segments diagnostic, NOT Ne (the June 2026 version read this column as Ne; corrected 14 Dec 2026)
#   Col 4-5: additional parameters (not used)
# =============================================================================

library(ggplot2)
library(scales)

# =============================================================================
# 1. SET YOUR FILE PATH
# Update this to wherever you saved the R_tables files
# =============================================================================
#data_dir <- "C:/Users/nicole.vollmer/Documents/GreenCanyon_Satt_Project/WGS Analysis/psmc/Claude/mu1.5"   # June 2026 run (included the X, Y and unplaced scaffolds)
  data_dir <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/autosomes/psmc/psmc_auto_Rtables_14Dec"   # 14 Dec 2026 rerun, scaffolds 1-20
out_dir  <- file.path(data_dir, "plots"); dir.create(out_dir, showWarnings = FALSE); setwd(out_dir)   # figures go here, not over the June ones
#data_dir <- "C:/Users/nicole.vollmer/Documents/GreenCanyon_Satt_Project/WGS Analysis/psmc/Claude/mu2.5"

# =============================================================================
# 2. DEFINE SAMPLES AND POPULATIONS
# =============================================================================
samples <- c("7Satt014", "7Satt013", "Satt008", "7Satt015",
             "8Satt068", "515-01",   "8Satt196", "8Satt040")

populations <- c("Atlantic",     "Atlantic",     "Atlantic",     "Atlantic",
                 "Gulf of Mexico","Gulf of Mexico","Gulf of Mexico","Gulf of Mexico")

# Create a named lookup for population assignment
pop_lookup <- setNames(populations, samples)

# =============================================================================
# 3. FILE READING FUNCTIONS
# =============================================================================

# Read a single psmc_plot.pl -R output file
read_psmc_txt <- function(file, sample_id, run_type) {
  df <- read.table(file, col.names=c("YBP", "Ne_1e4", "n_seg", "col4", "col5"))   # col 2 = Ne/10,000 (corrected 14 Dec 2026; June version read col 3)
  df$Ne <- df$Ne_1e4 * 1e4
  df$id       <- sample_id
  df$run_type <- run_type   # "main" or "bootstrap"
  df$Region   <- pop_lookup[sample_id]
  return(df[, c("id", "Region", "run_type", "YBP", "Ne")])
}

# Read main run + all bootstraps for one individual
read_all_runs <- function(sample_id) {
  
  # --- Main run (.0.txt) ---
  main_file <- file.path(data_dir, paste0(sample_id, "_mu1.5.0.txt"))
  #main_file <- file.path(data_dir, paste0(sample_id, ".0.txt"))
  main_data <- read_psmc_txt(main_file, sample_id, "main")
  
  # --- Bootstrap runs (.1.txt through .100.txt) ---
  boot_list <- list()
  for (i in 1:100) {
    boot_file <- file.path(data_dir, paste0(sample_id, "_mu1.5.", i, ".txt"))
    #boot_file <- file.path(data_dir, paste0(sample_id, ".", i, ".txt"))
    if (file.exists(boot_file)) {
      boot_data <- read_psmc_txt(boot_file, sample_id, paste0("boot_", i))
      boot_list[[i]] <- boot_data
    }
  }
  boot_data_all <- do.call(rbind, boot_list)
  
  return(rbind(main_data, boot_data_all))
}

# =============================================================================
# 4. LOAD ALL DATA
# =============================================================================
cat("Loading data for all 8 individuals...\n")

all_data <- do.call(rbind, lapply(samples, read_all_runs))

cat("Total rows loaded:", nrow(all_data), "\n")
cat("Main run rows:", nrow(all_data[all_data$run_type == "main", ]), "\n")
cat("Bootstrap rows:", nrow(all_data[all_data$run_type != "main", ]), "\n")

# =============================================================================
# 5. FILTER TIME WINDOW
# PSMC is reliable between ~10,000 and ~3,000,000 years before present
# Beyond these limits results are unreliable (edge effects)
# =============================================================================
plot_data <- all_data[all_data$YBP > 1e4 & all_data$YBP < 3e6, ]

# Separate main runs and bootstraps for plotting
main_data <- plot_data[plot_data$run_type == "main", ]
boot_data <- plot_data[plot_data$run_type != "main", ]

cat("Ne range (main runs):", range(main_data$Ne), "\n")

# =============================================================================
# 6. COLOR PALETTE
# =============================================================================
pop_colors <- c("Atlantic"      = "#2c7bb6",
                "Gulf of Mexico"= "#d7191c")

# =============================================================================
# 7. PLOT 1: ALL INDIVIDUALS COMBINED WITH BOOTSTRAPS
# Bootstraps shown as faint lines behind main curves
# =============================================================================
cat("Generating combined plot...\n")

cairo_pdf("Stenella_PSMC_Combined_Final.pdf",  
#pdf("Stenella_PSMC_mu2.5_Combined_Final.pdf", 
     width=10, height=7)

ggplot() +
  
  # Bootstrap lines (plotted first so they appear behind main curves)
  geom_step(data = boot_data,
            aes(x = YBP, y = Ne, 
                group = interaction(id, run_type),
                color = Region),
            alpha = 0.05,      # very faint
            linewidth = 0.3) +
  
  # Main run lines (plotted on top)
  geom_step(data = main_data,
            aes(x = YBP, y = Ne,
                group = id,
                color = Region),
            alpha = 0.9,
            linewidth = 1.0) +
  
  scale_x_log10(
    limits = c(1e4, 3e6),
    breaks = c(1e4, 1e5, 5e5, 1e6, 3e6),
    labels = c("10k", "100k", "500k", "1M", "3M")
  ) +
  scale_y_continuous(
    labels = scales::comma,
    limits = c(0, 250000),
    breaks = seq(0, 250000, by = 50000)
  ) +
  scale_color_manual(values = pop_colors) +
  annotation_logticks(sides = "b") +
  theme_bw() +
  labs(
    title    = "Historical Effective Population Size: Stenella attenuata",
    subtitle = expression("PSMC | " * mu == 1.5 %*% 10^-8 * " per site per generation | g = 23 years | shading = 100 bootstraps"),
    #subtitle = "PSMC | μ = 2.5×10⁻⁸ per site per generation | g = 23 years | shading = 100 bootstraps",
    x        = "Years Before Present",
    y        = "Effective Population Size (Ne)",
    color    = "Population"
  ) +
  theme(
    legend.position = "bottom",
    legend.title    = element_text(face = "bold"),
    plot.subtitle   = element_text(size = 9, color = "grey40")
  )

dev.off()
cat("Saved: Stenella_PSMC_Combined_Final.pdf\n")
#cat("Saved: Stenella_PSMC_mu2.5_Combined_Final.jpeg\n")

# =============================================================================
# 8. PLOT 2: FACETED BY INDIVIDUAL WITH BOOTSTRAPS
# Each panel shows one individual with its 100 bootstrap replicates
# =============================================================================
cat("Generating facet plot...\n")

# Create ordered facet labels (ATL top row, GOM bottom row)
main_data$facet_label <- paste(main_data$Region, main_data$id, sep=": ")
boot_data$facet_label <- paste(boot_data$Region, boot_data$id, sep=": ")

# Sort: ATL first, then GOM, alphabetically within each
label_order <- c(
  paste("Atlantic:",      sort(samples[populations == "Atlantic"])),
  paste("Gulf of Mexico:", sort(samples[populations == "Gulf of Mexico"]))
)

main_data$facet_label <- factor(main_data$facet_label, levels=label_order)
boot_data$facet_label <- factor(boot_data$facet_label, levels=label_order)

jpeg("Stenella_PSMC_Facet_Final.jpeg",
#jpeg("Stenella_PSMC_mu2.5_Facet_Final.jpeg",
     width=16, height=8, units="in", res=300)

ggplot() +
  
  # Bootstrap lines
  geom_step(data = boot_data,
            aes(x = YBP, y = Ne,
                group = interaction(id, run_type),
                color = Region),
            alpha = 0.07,
            linewidth = 0.3) +
  
  # Main run lines
  geom_step(data = main_data,
            aes(x = YBP, y = Ne,
                group = id,
                color = Region),
            alpha = 0.95,
            linewidth = 0.9) +
  
  facet_wrap(~facet_label, nrow=2, scales="fixed") +
  
  scale_x_log10(
    limits = c(1e4, 3e6),
    breaks = c(1e4, 1e5, 5e5, 1e6, 3e6),
    labels = c("10k", "100k", "500k", "1M", "3M")
  ) +
  scale_y_continuous(
    labels = scales::comma,
    limits = c(0, 250000),
    breaks = seq(0, 250000, by = 50000)
  ) +
  scale_color_manual(values = pop_colors) +
  theme_bw() +
  labs(
    title = "PSMC Demographic History: Stenella attenuata",
    subtitle = expression(mu == 1.5 %*% 10^-8 * " per site per generation | g = 23 years | faint lines = 100 bootstraps"),
    #subtitle = "μ = 2.5×10⁻⁸ per site per generation | g = 23 years | faint lines = 100 bootstraps",
    x     = "Years Before Present",
    y     = "Effective Population Size (Ne)",
    color = "Population"
  ) +
  theme(
    legend.position  = "bottom",
    legend.title     = element_text(face = "bold"),
    strip.text       = element_text(size=7, face="bold"),
    panel.spacing    = unit(1, "lines"),
    plot.subtitle    = element_text(size=9, color="grey40")
  )

dev.off()
cat("Saved: Stenella_PSMC_Facet_Final.jpeg\n")
#cat("Saved: Stenella_PSMC_mu2.5_Facet_Final.jpeg\n")

# =============================================================================
# 9. PLOT 3: SENSITIVITY — ALTERNATIVE GENERATION TIMES
# Recommended for publication to show robustness of timing estimates
# Reloads the raw .txt files and rescales YBP for g=12 and g=23
# =============================================================================
cat("Generating generation time sensitivity plot...\n")

# Read raw files for sensitivity (need unscaled time)
# psmc_plot.pl scales time as: YBP = N0 * t_k * 2 * g
# To rescale: divide out g=23 and multiply by new g
# Approximation: YBP_new = YBP_old * (g_new / g_old)

sens_data <- main_data
sens_data_g12 <- sens_data
sens_data_g12$YBP <- sens_data_g12$YBP * (12/23)
sens_data_g12$g_label <- "g = 12 years"
sens_data$g_label <- "g = 23 years"

sens_combined <- rbind(sens_data, sens_data_g12)
sens_combined <- sens_combined[sens_combined$YBP > 1e4 & 
                                 sens_combined$YBP < 3e6, ]

jpeg("Stenella_PSMC_Sensitivity_GenerationTime.jpeg",
#jpeg("Stenella_PSMC_mu2.5_Sensitivity_GenerationTime.jpeg",
     width=10, height=7, units="in", res=300)

ggplot(sens_combined,
       aes(x=YBP, y=Ne, group=interaction(id, g_label),
           color=Region, linetype=g_label)) +
  geom_step(linewidth=0.8, alpha=0.8) +
  scale_x_log10(
    limits = c(1e4, 3e6),
    breaks = c(1e4, 1e5, 5e5, 1e6, 3e6),
    labels = c("10k", "100k", "500k", "1M", "3M")
  ) +
  scale_y_continuous(
    labels = scales::comma,
    limits = c(0, 250000),
    breaks = seq(0, 250000, by = 50000)
  ) +
  scale_color_manual(values = pop_colors) +
  scale_linetype_manual(values = c("g = 23 years" = "solid",
                                   "g = 12 years"  = "dashed")) +
  annotation_logticks(sides="b") +
  theme_bw() +
  labs(
    title    = "Sensitivity: Effect of Generation Time Assumption",
    subtitle = expression("Stenella attenuata PSMC | " * mu == 1.5 %*% 10^-8 * " per site per generation"),
    #subtitle = "Stenella attenuata PSMC | μ = 2.5×10⁻⁸ per site per generation",
    x        = "Years Before Present",
    y        = "Effective Population Size (Ne)",
    color    = "Population",
    linetype = "Generation time"
  ) +
  theme(
    legend.position = "bottom",
    plot.subtitle   = element_text(size=9, color="grey40")
  )

dev.off()
cat("Saved: Stenella_PSMC_Sensitivity_GenerationTime.jpeg\n")
#cat("Saved: Stenella_PSMC_mu2.5_Sensitivity_GenerationTime.jpeg\n")

# =============================================================================
# 10. SUMMARY STATISTICS TABLE
# =============================================================================
cat("\n=== SUMMARY STATISTICS ===\n")

for (s in samples) {
  ind_main <- main_data[main_data$id == s, ]
  
  # Recent Ne: average over 10k-50k YBP
  recent <- mean(ind_main$Ne[ind_main$YBP >= 1e4 & ind_main$YBP <= 5e4], 
                 na.rm=TRUE)
  
  # Peak Ne
  peak <- max(ind_main$Ne, na.rm=TRUE)
  peak_time <- ind_main$YBP[which.max(ind_main$Ne)]
  
  cat(sprintf("%s (%s): Recent Ne = %s | Peak Ne = %s at %s YBP\n",
              s, pop_lookup[s],
              formatC(round(recent), format="d", big.mark=","),
              formatC(round(peak),   format="d", big.mark=","),
              formatC(round(peak_time), format="d", big.mark=",")))
}

cat("\nAll plots saved to working directory.\n")
cat("Working directory:", getwd(), "\n")