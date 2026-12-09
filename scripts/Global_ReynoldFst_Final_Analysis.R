################################################################################
# SCRIPT: Global_Fst_Analysis.R
# PURPOSE: Generate Pairwise Fst Matrix, Heatmap, and Summary Table
# Need to check if running Sfro or Satt samples and change names here
################################################################################

library(ggplot2)
library(tidyr)
library(dplyr)
library(stringr)
library(kableExtra)
library(pheatmap)
library(RColorBrewer)

# 1. READ AND PROCESS GLOBAL FST FILES
# Look for all files ending in _global.txt
global_files <- list.files(pattern = "*_global.txt", full.names = TRUE)

if(length(global_files) == 0) stop("No _global.txt files found in this directory!")

fst_list <- lapply(global_files, function(f) {
  # Read the Fst values (ANGSD usually puts unweighted and weighted on one line)
  vals <- read.table(f, header = FALSE)
  
  # A. Extract filename and remove extension
  raw_name <- basename(f) %>% str_remove("_global.txt")
  
  # B. CLEAN NAMES: Remove "merged_saf" and species prefixes BEFORE splitting
  # This prevents the split from failing and creating NAs
  clean_name <- raw_name %>% 
    str_remove_all("Sfro_|Satt_|_merged_saf")
  
  # C. SPLIT: Now split the two populations based on the remaining underscore
  pops <- unlist(strsplit(clean_name, "_"))
  
  # D. EXTRACT FST: 
  # If file has 2 columns (unweighted, weighted), take the 2nd one [1,2]
  # If file has only 1 column, take [1,1]
  fst_val <- if(ncol(vals) >= 2) vals[1, 2] else vals[1, 1]
  
  # Return data frame (Safety: check if pops[2] exists)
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
  rename(`Population 1` = Pop1, `Population 2` = Pop2, `Weighted Fst` = Fst) %>%
  arrange(desc(`Weighted Fst`)) %>%
  kable(caption = "Pairwise Weighted Fst values for Sfro populations") %>%
  kable_classic(full_width = F, html_font = "Arial") %>%
  save_kable("Sfro_Fst_Table_Summary.pdf")

# Also save a CSV version for Excel
write.csv(fst_list, "Sfro_Fst_Ranked_List.csv", row.names = FALSE)

################################################################################
# 3. GENERATE SYMMETRICAL HEATMAP
################################################################################

# Create a symmetrical grid so the heatmap isn't full of empty white boxes (NAs)
all_pops <- unique(c(fst_list$Pop1, fst_list$Pop2))
full_grid <- expand.grid(Pop1 = all_pops, Pop2 = all_pops)

heatmap_data <- full_grid %>%
  # Join original data
  left_join(fst_list, by = c("Pop1", "Pop2")) %>%
  # Join mirror image (if we have A-B, this finds B-A)
  left_join(fst_list, by = c("Pop1" = "Pop2", "Pop2" = "Pop1")) %>%
  # Merge the two columns into one
  mutate(Fst = coalesce(Fst.x, Fst.y)) %>%
  # Set self-comparison (diagonal) to zero
  mutate(Fst = ifelse(Pop1 == Pop2, 0, Fst))

# Plotting the Heatmap
ggplot(heatmap_data, aes(x = Pop1, y = Pop2, fill = Fst)) +
  geom_tile(color = "white") +
  # Use gradient instead of viridis
  scale_fill_gradient(low = "white", high = "red", name = "Weighted Fst") +
  geom_text(aes(label = round(Fst, 4)), color = "black", size = 4) + # Black text is easier to read on white/red
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 10),
    axis.text.y = element_text(face = "bold", size = 10),
    panel.grid = element_blank()
  ) +
  labs(title = "Sfro Population Differentiation Matrix",
       subtitle = "Pairwise Weighted Fst from Global Stats",
       x = "", y = "")

ggsave("Sfro_Fst_Heatmap.pdf", width = 8, height = 7)

################################################################################
# 4. EXPORT FINAL SQUARE MATRIX (CSV)
################################################################################

wide_matrix <- heatmap_data %>%
  pivot_wider(id_cols = Pop1, names_from = Pop2, values_from = Fst)

write.csv(wide_matrix, "Sfro_Global_Fst_Square_Matrix.csv", row.names = FALSE)

################################################################################
# 5. Clustered Red/White Heatmap
################################################################################

# 1. Prepare the Matrix
# We need Pop1 to be the row names, not a column
mat_data <- wide_matrix %>%
  tibble::column_to_rownames("Pop1") %>%
  as.matrix()

# 2. Define the Color Palette (White to Red)
# '9' is the number of shades, 'Reds' is the built-in palette
my_colors <- colorRampPalette(c("white", "red"))(50)

# 3. Create the Clustered Heatmap
# clustering_distance_rows/cols = "euclidean" groups similar pops together
pheatmap(mat_data, 
         color = my_colors,
         display_numbers = TRUE,        # Shows Fst values in the boxes
         number_format = "%.4f",        # 4 decimal places
         clustering_distance_rows = "euclidean", 
         clustering_method = "complete",
         main = "Sfro Population Clustering (Pairwise Fst)",
         angle_col = 45,                # Rotate bottom labels
         fontsize_number = 10,
         filename = "Sfro_Fst_Heatmap_Clustered.pdf", # Saves directly to PDF
         width = 8, 
         height = 7)

