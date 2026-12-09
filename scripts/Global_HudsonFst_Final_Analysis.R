################################################################################
# SCRIPT: Unified_Global_Hudson_Fst_Analysis.R
# PURPOSE: Generate Pairwise Hudson Fst Matrix, Heatmap, and Summary Table
#          Supports both Sfro and Satt naming conventions.
################################################################################

library(ggplot2)
library(tidyr)
library(dplyr)
library(stringr)
library(kableExtra)
library(pheatmap)
library(RColorBrewer)

# 1. READ AND PROCESS GLOBAL HUDSON FST FILES
# Targets files ending in _hudson_global.txt
global_files <- list.files(pattern = "*_hudson_global.txt", full.names = TRUE)

if(length(global_files) == 0) stop("No _hudson_global.txt files found in this directory!")

# Determine species for the titles and filenames
species_label <- ifelse(any(str_detect(global_files, "Satt")), "Satt", "Sfro")
analysis_title <- paste(species_label, "Analysis")

fst_list <- lapply(global_files, function(f) {
  # Read the Fst values (Weighted Fst is typically column 2)
  vals <- read.table(f, header = FALSE)
  
  # A. Extract filename and remove suffix
  raw_name <- basename(f) %>% str_remove("_hudson_global.txt")
  
  # B. CLEAN NAMES: Unified regex to remove species prefixes and merged_saf tags
  clean_name <- raw_name %>% 
    str_remove_all("Sfro_|Satt_|_merged_saf")
  
  # C. SPLIT: Separate the two populations
  pops <- unlist(strsplit(clean_name, "_"))
  
  # D. EXTRACT FST: Take the 2nd column (Weighted Fst) if available
  fst_val <- if(ncol(vals) >= 2) vals[1, 2] else vals[1, 1]
  
  data.frame(
    Pop1 = pops[1], 
    Pop2 = if(length(pops) >= 2) pops[2] else "Unknown", 
    Fst = fst_val,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

################################################################################
# 2. GENERATE RANKED SUMMARY TABLE (PDF)
################################################################################

fst_list %>%
  rename(`Population 1` = Pop1, `Population 2` = Pop2, `Weighted Hudson Fst` = Fst) %>%
  arrange(desc(`Weighted Hudson Fst`)) %>%
  kable(caption = paste("Pairwise Weighted Hudson Fst for", species_label, "populations")) %>%
  kable_classic(full_width = F, html_font = "Arial") %>%
  save_kable(paste0(species_label, "_Hudson_Fst_Table_Summary.pdf"))

# Save CSV version
write.csv(fst_list, paste0(species_label, "_Hudson_Fst_Ranked_List.csv"), row.names = FALSE)

################################################################################
# 3. GENERATE SYMMETRICAL HEATMAP
################################################################################

all_pops <- unique(c(fst_list$Pop1, fst_list$Pop2))
full_grid <- expand.grid(Pop1 = all_pops, Pop2 = all_pops)

heatmap_data <- full_grid %>%
  left_join(fst_list, by = c("Pop1", "Pop2")) %>%
  left_join(fst_list, by = c("Pop1" = "Pop2", "Pop2" = "Pop1")) %>%
  mutate(Fst = coalesce(Fst.x, Fst.y)) %>%
  mutate(Fst = ifelse(Pop1 == Pop2, 0, Fst))

# Plotting the Heatmap
ggplot(heatmap_data, aes(x = Pop1, y = Pop2, fill = Fst)) +
  geom_tile(color = "white") +
  scale_fill_gradient(low = "white", high = "firebrick", name = "Weighted Fst") +
  geom_text(aes(label = round(Fst, 4)), color = "black", size = 4) + 
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 10),
    axis.text.y = element_text(face = "bold", size = 10),
    panel.grid = element_blank()
  ) +
  labs(title = paste(analysis_title, ": Population Differentiation Matrix"),
       subtitle = "Pairwise Weighted Hudson Fst",
       x = "", y = "")

ggsave(paste0(species_label, "_Hudson_Fst_Heatmap.pdf"), width = 8, height = 7)

################################################################################
# 4. CLUSTERED HEATMAP
################################################################################

wide_matrix <- heatmap_data %>%
  pivot_wider(id_cols = Pop1, names_from = Pop2, values_from = Fst) %>%
  tibble::column_to_rownames("Pop1") %>%
  as.matrix()

my_colors <- colorRampPalette(c("white", "firebrick"))(50)

pheatmap(wide_matrix, 
         color = my_colors,
         display_numbers = TRUE,
         number_format = "%.4f",
         clustering_distance_rows = "euclidean", 
         clustering_method = "complete",
         main = paste(analysis_title, ": Hudson Fst Clustering"),
         angle_col = 45,
         fontsize_number = 10,
         filename = paste0(species_label, "_Hudson_Fst_Heatmap_Clustered.pdf"),
         width = 8, 
         height = 7)

print(paste("Analysis complete for", species_label))