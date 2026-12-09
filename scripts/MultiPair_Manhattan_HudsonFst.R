################################################################################
# SCRIPT: Unified_Hudson_Fst_Analysis.R
# DESCRIPTION: Handles both Sfro and Satt Hudson Fst naming conventions.
#              Generates Multi-Pair Manhattan and Single-Pair Zoom plots.
################################################################################
library(ggplot2)
library(dplyr)
library(stringr)
library(readr)

# 1. Identify all Hudson window files (Supports both naming styles)
files <- list.files(pattern = ".*hudson.*50k.*\\.txt$|.*50k.*hudson.*\\.txt$", full.names = TRUE)

if(length(files) == 0) stop("No Hudson window files found!")

# Determine species for the titles and filenames
species_label <- ifelse(any(str_detect(files, "Satt")), "Satt", "Sfro")
analysis_title <- paste(species_label, "Analysis")

# 2. Read and combine files
all_fst <- lapply(files, function(f) {
  d <- read_table(f, col_names = FALSE, skip = 1) 
  
  # Mapping: Col 2=Scaffold, Col 3=Position, Col 5=Fst, Col 4=Nsites
  d <- d[, c(2, 3, 5, 4)] 
  colnames(d) <- c("region", "position", "fst", "Nsites")
  
  # Clean 'pair' name: Strip everything from the first dot or hudson onwards
  d$pair <- basename(f) %>% str_remove("\\.50k.*|\\.hudson.*|_hudson.*")
  return(d)
}) %>% bind_rows()

################################################################################
# STEP 2: DATA CLEANING & NUMERIC LABELING
################################################################################
plot_data <- all_fst %>%
  # A. Clean up Population Names (Handles Sfro OR Satt prefixes)
  mutate(pair = str_remove_all(pair, "Sfro_|Satt_|_merged_saf")) %>%
  mutate(pair = str_replace_all(pair, "_", " \nvs\n ")) %>%
  
  # B. Fix Scaffold Order (1, 2, 3... instead of alphabetical)
  mutate(scaff_num = as.numeric(str_extract(region, "\\d+"))) %>%
  filter(!is.na(scaff_num)) %>% 
  arrange(scaff_num) %>%
  mutate(region = factor(scaff_num, levels = sort(unique(scaff_num)))) %>%
  
  # C. Filter & Noise Reduction
  filter(Nsites > 1000) %>%    
  mutate(fst = pmax(fst, 0))

################################################################################
# STEP 3: STATISTICAL THRESHOLDS
################################################################################
thresholds <- plot_data %>%
  group_by(pair) %>%
  summarise(upper_limit = quantile(fst, 0.99, na.rm = TRUE))

################################################################################
# OPTION 1: THE MULTI-PAIR MANHATTAN PLOT
################################################################################
p_multi <- ggplot(plot_data, aes(x = position, y = fst, color = region)) +
  geom_line(linewidth = 0.3) +
  geom_hline(data = thresholds, aes(yintercept = upper_limit), 
             linetype = "dashed", color = "red", linewidth = 0.4, alpha = 0.8) +
  facet_grid(pair ~ region, scales = "free_x", space = "free_x") +
  scale_color_manual(values = rep(c("steelblue4", "grey60"), length.out = 21)) +
  theme_minimal() +
  theme(
    legend.position = "none",
    strip.text.y = element_text(angle = 0, size = 10, hjust = 0, face = "bold"),
    strip.text.x = element_text(size = 11, face = "bold"),
    panel.spacing = unit(0.05, "lines"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank()
  ) +
  labs(title = paste(analysis_title, ": Genome-wide Hudson Fst"), 
       subtitle = "Numeric Scaffolds 1-21 | Red line: 99th percentile threshold",
       y = expression(Weighted~F[ST]), x = "Scaffold Number")

ggsave(paste0(species_label, "_Hudson_Fst_MultiPair.pdf"), plot = p_multi, width = 20, height = 10)

################################################################################
# OPTION 2: SINGLE PAIR ZOOM (Restored)
################################################################################
single_pair <- unique(plot_data$pair)[1]
clean_single_title <- str_replace_all(single_pair, "\n", " ")

p_single <- plot_data %>%
  filter(pair == single_pair) %>%
  ggplot(aes(x = position, y = fst, color = region)) +
  geom_line(linewidth = 0.5) +
  facet_wrap(~region, scales = "free_x", ncol = 7) + 
  scale_color_manual(values = rep(c("steelblue4", "grey60"), length.out = 21)) +
  theme_bw() +
  theme(legend.position = "none", strip.text = element_text(face = "bold")) +
  labs(title = paste(analysis_title, ": Fst Detail -", clean_single_title),
       x = "Position (bp)", y = "Weighted Fst")

ggsave(paste0(species_label, "_Hudson_SinglePair_Zoom.pdf"), plot = p_single, width = 20, height = 10)

print(paste("Completed", analysis_title, "and saved 2 PDF files."))
