# ngsadmix_03_barplots_unrel150.R  (v1, 11 Dec 2026)
# NGSadmix barplots for the autosome rerun, Satt_GOMxATL_unrel_150 (best run of each K, K = 2-10).
# Adapted from the "Barplots: Plotting ngsAdmix admixture results" code in Satt_WGS_Analysis_Quarto.qmd.
# Unchanged: pophelper readQ + alignK (clusters aligned across K), one row per K, facets with free widths,
#   Paired palette, PNG 12 x 8 at 300 dpi.
# Changes (decided by NV, 11 Dec 2026):
#   - K = 2-10, best runs from CLUMPAK + log-likelihood (K9/K10: highest log-likelihood overall);
#   - groups (column facets) from the sample sheet in BAM-list order instead of Sps_list.txt:
#     region (GoM first, then ATL), then collection year within region;
#   - within each region-year facet, animals ordered by autosomal depth (low to high);
#   - also saved as PDF.
# Inputs (ad_dir): Satt_GOMxATL_unrel_150_K{K}_rep{rep}.qopt, bams_Satt_GOMxATL_unrel_150.txt;
#   sample sheet Satt_GOMxATL_154_samples.csv (region, collection_date, mean_depth_auto).
# Outputs (ad_dir): ngsadmix_unrel150_barplot_K2-10.png / .pdf

library(tidyverse)
library(RColorBrewer)
library(pophelper)

ad_dir    <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/autosomes/ngsadmix"
samp_file <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/SexBias/Satt_GOMxATL_154_samples.csv"

k_values    <- 2:10
rep_numbers <- c(7, 8, 2, 10, 9, 9, 3, 8, 2)      # best run of K = 2..10
my_colors   <- brewer.pal(12, "Paired")

# ---- animals, in .qopt row order ----
bams <- trimws(readLines(file.path(ad_dir, "bams_Satt_GOMxATL_unrel_150.txt"), warn = FALSE))
ids  <- sub("_clipped_realigned\\.bam$", "", basename(bams[bams != ""]))
stopifnot(length(ids) == 150, !anyDuplicated(ids))
s <- read.csv(samp_file, stringsAsFactors = FALSE)
stopifnot(all(ids %in% s$id))
s <- s[match(ids, s$id), ]
meta <- tibble(Ind_ID = seq_along(ids), id = ids,
               region = factor(s$region, levels = c("GoM", "ATL")),
               year   = substr(s$collection_date, 1, 4),
               depth  = s$mean_depth_auto)
stopifnot(!anyNA(meta))
# facet = region + year, GoM years first, then ATL years
meta <- meta %>% arrange(region, year, depth) %>%
  mutate(group = factor(paste(region, year), levels = unique(paste(region, year))),
         plot_order = row_number())
print(count(meta, region, year), n = 30)

# ---- read and align the best runs ----
files <- file.path(ad_dir, paste0("Satt_GOMxATL_unrel_150_K", k_values, "_rep", rep_numbers, ".qopt"))
missing <- files[!file.exists(files)]
if (length(missing)) stop("File not found: ", paste(basename(missing), collapse = ", "))
q_list_aligned <- alignK(readQ(files = files))

all_q_data <- map_df(seq_along(k_values), function(i) {
  k <- k_values[i]
  q_list_aligned[[i]] %>%
    rowid_to_column(var = "Ind_ID") %>%
    pivot_longer(cols = all_of(paste0("Cluster", 1:k)), names_to = "Ancestry_Component", values_to = "Proportion") %>%
    mutate(K = factor(paste0("K =", k), levels = paste0("K =", k_values)))
})
stopifnot(n_distinct(all_q_data$Ind_ID) == 150)
joined <- all_q_data %>% left_join(meta, by = "Ind_ID")

# ---- plot ----
p <- ggplot(joined, aes(x = factor(plot_order), y = Proportion, fill = Ancestry_Component)) +
  geom_col(width = 1) +
  facet_grid(K ~ group, scales = "free_x", space = "free_x") +
  labs(title = "NGSadmix, 150 unrelated S. attenuata (autosomes), best run per K (aligned)",
       subtitle = "Grouped by region and collection year; within each year, animals ordered by autosomal depth (low to high)",
       x = NULL, y = "Ancestry Proportion") +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 6),
        panel.spacing.x = unit(0.1, "lines"),
        strip.text.x = element_text(angle = 90, vjust = 0.5, size = 8),
        strip.text.y = element_text(face = "bold", size = 10),
        legend.position = "none") +
  scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0.00", "0.50", "1.00")) +
  scale_fill_manual(values = my_colors)
print(p)
ggsave(file.path(ad_dir, "ngsadmix_unrel150_barplot_K2-10.png"), p, width = 12, height = 8, dpi = 300)
ggsave(file.path(ad_dir, "ngsadmix_unrel150_barplot_K2-10.pdf"), p, width = 12, height = 8)
cat("Saved ngsadmix_unrel150_barplot_K2-10.png / .pdf\n")
