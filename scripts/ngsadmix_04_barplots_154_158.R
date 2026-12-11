# ngsadmix_04_barplots_154_158.R  (v2, 11 Dec 2026)
# NGSadmix barplots for the autosome reruns Satt_GOMxATL_154 (K = 2-10) and Satt_GOMxATL_ETP_158 (K = 2-4).
# Same layout as ngsadmix_03_barplots_unrel150.R (pophelper readQ + alignK; facets by region, then collection year;
#   animals ordered by autosomal depth within each year; Paired palette; PNG 12 x 8 at 300 dpi and PDF).
# Set-specific (decided by NV, 11 Dec 2026):
#   - best runs from CLUMPAK + log-likelihood (154: K10 has no major cluster, highest log-likelihood overall);
#   - v2 (NV): related animals also marked in the 158 plot; subtitle split over lines so it fits the page.
#   - 154 and 158 sets: the 6 related animals (8Satt152, 8Satt154, 8Satt168, 8Satt171, 7Satt013, 7Satt014) are marked with a
#     black triangle under their bars;
#   - 158 set: the 4 Pacific animals form a third block, "ETP", after ATL. They are not in the sample sheet, so their
#     block has no year and they are shown in ID order.
# Inputs (one folder per set under ngsadmix/): <set>_K{K}_rep{rep}.qopt, bams_<set>.txt; sample sheet
#   Satt_GOMxATL_154_samples.csv (region, collection_date, mean_depth_auto).
# Outputs (in each set folder): ngsadmix_<set>_barplot_K2-<Kmax>.png / .pdf

library(tidyverse)
library(RColorBrewer)
library(pophelper)

base      <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/autosomes/ngsadmix"
samp_file <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/SexBias/Satt_GOMxATL_154_samples.csv"
my_colors <- brewer.pal(12, "Paired")
s154      <- read.csv(samp_file, stringsAsFactors = FALSE)
relatives <- c("8Satt152", "8Satt154", "8Satt168", "8Satt171", "7Satt013", "7Satt014")
pacific   <- c("1Satt003", "1Satt004", "1Satt005", "1Satt006")

sets <- list(
  list(set = "Satt_GOMxATL_154",     n = 154, k = 2:10, reps = c(8, 3, 5, 5, 8, 5, 7, 9, 9), mark_relatives = TRUE),
  list(set = "Satt_GOMxATL_ETP_158", n = 158, k = 2:4,  reps = c(8, 1, 3),                   mark_relatives = TRUE)
)

for (cfg in sets) {
  d <- file.path(base, cfg$set)
  cat("\n=====", cfg$set, "\n")
  
  # ---- animals, in .qopt row order ----
  bams <- trimws(readLines(file.path(d, paste0("bams_", cfg$set, ".txt")), warn = FALSE))
  ids  <- sub("_clipped_realigned\\.bam$", "", basename(bams[bams != ""]))
  stopifnot(length(ids) == cfg$n, !anyDuplicated(ids), all(ids %in% c(s154$id, pacific)))
  m <- s154[match(ids, s154$id), ]
  meta <- tibble(Ind_ID = seq_along(ids), id = ids,
                 region = factor(ifelse(ids %in% pacific, "ETP", m$region), levels = c("GoM", "ATL", "ETP")),
                 year   = ifelse(ids %in% pacific, "", substr(m$collection_date, 1, 4)),
                 depth  = ifelse(ids %in% pacific, NA, m$mean_depth_auto),
                 related = ids %in% relatives)
  stopifnot(!anyNA(meta$depth[meta$region != "ETP"]))
  meta <- meta %>% arrange(region, year, depth, id) %>%
    mutate(group = factor(trimws(paste(region, year)), levels = unique(trimws(paste(region, year)))),
           plot_order = row_number())
  print(count(meta, region, year), n = 30)
  
  # ---- read and align the best runs ----
  files <- file.path(d, paste0(cfg$set, "_K", cfg$k, "_rep", cfg$reps, ".qopt"))
  missing <- files[!file.exists(files)]
  if (length(missing)) stop("File not found: ", paste(basename(missing), collapse = ", "))
  q_aligned <- alignK(readQ(files = files))
  
  all_q <- map_df(seq_along(cfg$k), function(i) {
    k <- cfg$k[i]
    q_aligned[[i]] %>%
      rowid_to_column(var = "Ind_ID") %>%
      pivot_longer(cols = all_of(paste0("Cluster", 1:k)), names_to = "Ancestry_Component", values_to = "Proportion") %>%
      mutate(K = factor(paste0("K =", k), levels = paste0("K =", cfg$k)))
  })
  stopifnot(n_distinct(all_q$Ind_ID) == cfg$n)
  joined <- all_q %>% left_join(meta, by = "Ind_ID")
  
  # ---- plot ----
  p <- ggplot(joined, aes(x = factor(plot_order), y = Proportion, fill = Ancestry_Component)) +
    geom_col(width = 1) +
    facet_grid(K ~ group, scales = "free_x", space = "free_x") +
    labs(title = paste0("NGSadmix, ", cfg$set, " (autosomes), best run per K (aligned)"),
         subtitle = paste(c("Grouped by region and collection year; within each year, animals ordered by autosomal depth (low to high)",
                            if (cfg$mark_relatives) "Triangles = related animals (cousin group 8Satt152/154/168/171; pair 7Satt013/014)",
                            if (any(meta$region == "ETP")) "ETP = Pacific animals (ID order)"), collapse = "\n"),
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
  if (cfg$mark_relatives) {
    p <- p + geom_point(data = distinct(filter(joined, related), plot_order, group, K),
                        aes(x = factor(plot_order), y = -0.07), inherit.aes = FALSE,
                        shape = 17, size = 1.1, colour = "black")
  }
  print(p)
  out <- file.path(d, paste0("ngsadmix_", cfg$set, "_barplot_K2-", max(cfg$k)))
  ggsave(paste0(out, ".png"), p, width = 12, height = if (length(cfg$k) > 4) 8 else 4.5, dpi = 300)
  ggsave(paste0(out, ".pdf"), p, width = 12, height = if (length(cfg$k) > 4) 8 else 4.5)
  cat("Saved", basename(out), ".png / .pdf\n")
}
