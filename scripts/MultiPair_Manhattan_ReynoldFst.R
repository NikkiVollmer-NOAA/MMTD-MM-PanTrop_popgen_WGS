################################################################################
# STEP 1: LOAD LIBRARIES & DATA
# Need to check if running Sfro or Satt samples and change names here
################################################################################
library(ggplot2)
library(dplyr)
library(stringr)
library(magrittr) # For the %>% pipe if dplyr isn't enough

# Identify all window files in the current directory
files <- list.files(pattern = "*.50k.windows.txt", full.names = TRUE)

# Read and combine all files into one master dataframe
all_fst <- lapply(files, function(f) {
  # skip=1 ignores the 'region chr...' header text in your files
  d <- read.table(f, header = FALSE, skip = 1) 
  
  # Set standard column names based on your file structure:
  # 1:coords, 2:chr/region, 3:midPos, 4:Nsites, 5:Weighted Fst
  colnames(d) <- c("window_coords", "region", "position", "Nsites", "fst")
  
  # Create a 'pair' column by stripping the filename extension
  d$pair <- basename(f) %>% str_replace(".50k.windows.txt", "")
  return(d)
}) %>% bind_rows()


################################################################################
# STEP 2: DATA CLEANING & REFORMATTING
################################################################################
plot_data <- all_fst %>%
  # A. Shorten Population Names for the plot labels
  mutate(pair = as.character(pair)) %>%
  mutate(pair = str_replace_all(pair, "Sfro_|Satt_|_merged_saf", "")) %>%
  mutate(pair = str_replace_all(pair, "_", " \nvs\n ")) %>%
  
  # B. Fix Scaffold Order (converts "scaffold_10" from alpha to numeric order)
  mutate(scaff_num = as.numeric(str_extract(region, "\\d+"))) %>%
  filter(!is.na(scaff_num)) %>% # Remove any non-numeric scaffolds
  arrange(scaff_num) %>%
  # We use 'scaff_num' as the factor levels so the labels are just "1", "2", etc.
  mutate(region = factor(scaff_num, levels = unique(scaff_num))) %>%
  
  # C. Filter & Noise Reduction
  filter(Nsites > 1000) %>%    # Remove windows with too few SNPs (statistical noise)
  mutate(fst = pmax(fst, 0))    # Force negative Fst values to 0


################################################################################
# STEP 3: STATISTICAL THRESHOLDS
################################################################################
# Calculate the Top 1% (99th percentile) threshold for each pair
# This helps distinguish 'Background Noise' from 'Islands of Divergence'
thresholds <- plot_data %>%
  group_by(pair) %>%
  summarise(upper_limit = quantile(fst, 0.99, na.rm = TRUE))


################################################################################
# OPTION 1: THE MULTI-PAIR MANHATTAN PLOT (Publication Quality)
################################################################################


p_multi <- ggplot(plot_data, aes(x = position, y = fst, color = region)) +
  # Draw the raw data
  geom_line(size = 0.3) +
  
  # Add the Significance Cutoff (Red Dashed Line)
  geom_hline(data = thresholds, aes(yintercept = upper_limit), 
             linetype = "dashed", color = "red", size = 0.4, alpha = 0.8) +
  
  # Layout: Rows = Pairs, Columns = Scaffolds
  # space="free_x" ensures scaffold box width is proportional to scaffold length
  facet_grid(pair ~ region, scales = "free_x", space = "free_x") +
  
  # Colors: Alternating steelblue and grey to distinguish chromosomes
  scale_color_manual(values = rep(c("steelblue", "grey50"), length.out = 21)) +
  
  # Aesthetic Tweaks for high-density data
  theme_minimal() +
  theme(
    legend.position = "none",
    strip.text.y = element_text(angle = 0, size = 12, hjust = 0, vjust = 0.5, face = "bold", lineheight = 0.9), # Horizontal Pop Names
    strip.text.x = element_text(size = 12, angle = 0, face = "bold"),         # Horizontal Scaff Names
    panel.spacing = unit(0.10, "lines"),                                      # Tighten space between boxes
    axis.text.x = element_blank(),                                            # Hide massive position numbers
    axis.ticks.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank()
  ) +
  labs(title = "Genome-wide Fst Divergence", 
       subtitle = "Red dashed line: 99th percentile threshold",
       y = expression(Weighted~F[ST]), 
       x = "Scaffold (1-21)")

# SAVE THE PLOT: Width is crucial here. 18-20 inches is best for 21 scaffolds.
ggsave("Satt_Fst_Manhattan_MultiPair.pdf", plot = p_multi, width = 18, height = 8)


################################################################################
# OPTION 2: SINGLE PAIR "ZOOM" (Diagnostic View)
################################################################################
# Use this if you want to look at just one specific comparison in detail
single_pair_name <- unique(plot_data$pair)[1] # Picks the first pair available
clean_title <- str_replace_all(single_pair_name, "\nvs\n", " vs ")

p_single <- plot_data %>%
  filter(pair == single_pair_name) %>%
  ggplot(aes(x = position, y = fst, color = region)) +
  geom_line(size = 0.5) +
  # Use ncol=7 to spread them out, making each box wider
  facet_wrap(~region, scales = "free_x", ncol = 7) + 
  scale_color_manual(values = rep(c("steelblue", "grey50"), length.out = 21)) +
  theme_bw() +
  theme(
    legend.position = "none",
    # Bold and larger scaffold numbers
    strip.text = element_text(face = "bold", size = 12),
    # Clean up the internal x-axis labels if they are showing up
    axis.text.x = element_text(size = 7) 
  ) +
  scale_x_continuous(guide = guide_axis(n.dodge = 2)) + # <--- STAGGERED LABELS
  labs(
    title = paste("Fst Detail:", clean_title), # Uses the single-line title
    x = "Position (bp)", 
    y = "Weighted Fst"
  )

# Save with extra width to accommodate the zoom
ggsave("Satt_SinglePair_Zoom_Wide.pdf", plot = p_single, width = 22, height = 10)
