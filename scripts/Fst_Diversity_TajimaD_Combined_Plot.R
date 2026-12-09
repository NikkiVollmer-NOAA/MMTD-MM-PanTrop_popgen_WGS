################################################################################
# SCRIPT: Unified_Genomic_Master_Plotter_Aligned.R
# PURPOSE: 3-Track Plot (Fst, Diversity, Tajima's D) with Perfect Alignment
################################################################################
library(ggplot2)
library(dplyr)
library(stringr)
library(readr)
library(patchwork)

# 1. Identify all Pairwise Hudson Fst files
fst_files <- list.files(pattern = ".*hudson.*50k.*\\.txt$|.*50k.*hudson.*\\.txt$", full.names = TRUE)
if(length(fst_files) == 0) stop("No Hudson Fst files found!")

# 2. Determine species and global settings
species_label <- ifelse(any(str_detect(fst_files, "Satt")), "Satt", "Sfro")
analysis_title <- paste(species_label, "Master Genomic Scan")

# 3. Loop through each Fst Pair
for (f_fst in fst_files) {
  
  # --- A. Process Fst Data ---
  df_fst <- read_table(f_fst, col_names = FALSE, skip = 1)
  colnames(df_fst) <- c("window_coords", "region", "position", "Nsites", "fst")
  
  # Extract population names from the Fst filename
  pair_raw <- basename(f_fst) %>% str_remove("\\.50k.*|\\.hudson.*|_hudson.*")
  pops <- unlist(strsplit(str_remove_all(pair_raw, "Sfro_|Satt_|_merged_saf"), "_"))
  popA <- pops[1]
  popB <- pops[2]
  
  # Clean Fst for plotting: Ensure 'region' is a factor 1-21
  df_fst <- df_fst %>%
    mutate(scaff_num = as.numeric(str_extract(region, "\\d+"))) %>%
    filter(!is.na(scaff_num), Nsites > 1000) %>%
    mutate(region = factor(scaff_num, levels = 1:21), 
           fst = pmax(fst, 0))
  
  # --- B. Load Corresponding Diversity (.pestPG) Files ---
  div_files <- list.files(pattern = paste0(popA, ".*\\.pestPG$|", popB, ".*\\.pestPG$"), full.names = TRUE)
  
  df_div <- lapply(div_files, function(f_div) {
    # Skip messy header and manually name columns
    d <- read.table(f_div, header = FALSE, skip = 1)
    colnames(d) <- c("window", "Chr", "WinCenter", "tW", "tP", "tF", "tH", "tL", 
                     "Tajima", "fuf", "fud", "fayh", "zeng", "nSites")
    
    p_name <- ifelse(str_detect(f_div, popA), popA, popB)
    
    d %>% 
      mutate(Pop = p_name, 
             Pi = as.numeric(tP) / as.numeric(nSites),
             scaff_num = as.numeric(str_extract(Chr, "\\d+"))) %>%
      # Standardize column name to 'region' to match Fst dataframe
      rename(region = Chr) %>%
      select(region, WinCenter, Pi, Tajima, Pop, scaff_num)
  }) %>% bind_rows()
  
  # Clean Diversity for plotting: Ensure 'region' is factor 1-21
  df_div <- df_div %>%
    filter(!is.na(scaff_num)) %>%
    mutate(region = factor(scaff_num, levels = 1:21))
  
  # --- C. Create the 3 Tracks (Synchronized) ---
  
  # TRACK 1: Fst
  p1 <- ggplot(df_fst, aes(x = position, y = fst)) +
    geom_line(color = "black", linewidth = 0.3) +
    # Consistent faceting matches rows 2 and 3
    facet_grid(. ~ region, scales = "free_x", space = "free_x") +
    theme_minimal() +
    theme(axis.text.x = element_blank(), 
          strip.text = element_text(face="bold", size = 10)) +
    labs(title = paste(analysis_title, ":", popA, "vs", popB), 
         y = expression(F[ST]), x = "")
  
  # TRACK 2: Nucleotide Diversity (Pi)
  p2 <- ggplot(df_div, aes(x = WinCenter, y = Pi, color = Pop)) +
    geom_line(linewidth = 0.4, alpha = 0.7) +
    facet_grid(. ~ region, scales = "free_x", space = "free_x") +
    scale_color_manual(values = c("firebrick", "dodgerblue4")) +
    theme_minimal() +
    theme(axis.text.x = element_blank(), 
          strip.background = element_blank(), 
          strip.text = element_blank()) +
    labs(y = expression(pi), x = "")
  
  # TRACK 3: Tajima's D
  p3 <- ggplot(df_div, aes(x = WinCenter, y = Tajima, color = Pop)) +
    geom_line(linewidth = 0.4, alpha = 0.7) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    facet_grid(. ~ region, scales = "free_x", space = "free_x") +
    scale_color_manual(values = c("firebrick", "dodgerblue4")) +
    theme_minimal() +
    theme(axis.text.x = element_blank(), 
          strip.background = element_blank(), 
          strip.text = element_blank(),
          legend.position = "bottom") +
    labs(y = "Tajima's D", x = "Genomic Position (Scaffolds 1-21)")
  
  # --- D. Combine and Save ---
  # Patchwork forces the vertical alignment of the plot panels
  master_plot <- p1 / p2 / p3 + plot_layout(heights = c(1, 1, 1))
  
  output_file <- paste0(species_label, "_MasterPlot_", popA, "_vs_", popB, ".pdf")
  ggsave(output_file, plot = master_plot, width = 22, height = 12)
  
  print(paste("Generated Master Plot:", output_file))
}