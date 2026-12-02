# mtDNA Step 4: tree figures from the IQ-TREE results (4.3). Run in R on NV's PC.
#
# Two figures per dataset (coding = main tree; complete = supplementary):
#   1. overview: all 179 sequences, rooted on the Stenoninae outgroups
#   2. S. attenuata: the 158 S. attenuata only (the clade cut from the rooted tree), lineages A1, A2, P and D shaded
# Tips: coloured and shaped by group (Gulf / Atlantic / Pacific S. attenuata, S. frontalis, S. longirostris, outgroups);
#       Atlantic animals' labels in bold.
# Nodes: black dot = well supported (SH-aLRT >= 80 and UFBoot >= 95, Guindon et al. 2010; Hoang et al. 2018).
#
# One-time installs, if needed:
#   install.packages(c("ape", "ggplot2", "dplyr"))
#   if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
#   BiocManager::install(c("ggtree", "treeio"))

library(ape)
library(ggplot2)
library(dplyr)
library(ggtree)

# folder holding iqtree_coding.treefile, iqtree_complete.treefile and tree_tips_179.csv
setwd("G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/IQTREE")

tips <- read.csv("tree_tips_179.csv", stringsAsFactors = FALSE)
names(tips)[names(tips) == "label"] <- "tiplab"   # ggtree already has a column called "label" (tip names + node support)
outgroup <- c("JF681038.1", "JF681039.1", "JF681040.1")

groups <- c("S. attenuata, Gulf of Mexico", "S. attenuata, Atlantic", "S. attenuata, Pacific",
            "S. frontalis", "S. longirostris", "Outgroup (Stenoninae)")
pal    <- setNames(c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"), groups)
shapes <- setNames(c(16, 17, 15, 18, 8, 3), groups)
tips$group <- factor(tips$group, levels = groups)

# lineages, each defined by two members spanning the clade, with the expected size as a check (4.3)
lineages <- list(
  A1 = list(span = c("26Satt001", "8Satt148"), n = 132),
  A2 = list(span = c("7Satt023", "8Satt178"),  n = 17),
  P  = list(span = c("32Satt004", "1Satt003"), n = 5),
  D  = list(span = c("8Satt095", "8Satt204"),  n = 4)
)

add_support <- function(p) {
  lab <- ifelse(p$data$isTip, NA, p$data$label)
  p$data$sh  <- suppressWarnings(as.numeric(sub("/.*", "", lab)))
  p$data$ufb <- suppressWarnings(as.numeric(sub(".*/", "", lab)))
  p$data$strong <- !p$data$isTip & !is.na(p$data$sh) & p$data$sh >= 80 & p$data$ufb >= 95
  p
}

style <- function(p, label_size) {
  p +
    geom_point2(aes(subset = strong), size = 0.9, colour = "black") +
    geom_tippoint(aes(colour = group, shape = group), size = 1.6) +
    geom_tiplab(aes(label = tiplab,
                    fontface = ifelse(group == "S. attenuata, Atlantic", "bold", "plain")),
                size = label_size, offset = 0.00003, colour = "#191919") +
    scale_colour_manual(values = pal, name = NULL, drop = TRUE) +
    scale_shape_manual(values = shapes, name = NULL, drop = TRUE) +
    hexpand(0.12) +
    theme(legend.position = "top", legend.text = element_text(size = 8))
}

for (ds in c("coding", "complete")) {
  tr <- read.tree(paste0("iqtree_", ds, ".treefile"))
  stopifnot(Ntip(tr) == 179, setequal(tr$tip.label, tips$id))
  tr <- root(tr, outgroup = outgroup, resolve.root = TRUE, edgelabel = TRUE)
  tr <- ladderize(tr, right = FALSE)
  
  # 1. overview
  p1 <- ggtree(tr, linewidth = 0.3) %<+% tips
  p1 <- style(add_support(p1), label_size = 1.4) +
    geom_treescale(x = 0, y = -3, width = 0.01, fontsize = 2.5) +
    ggtitle(paste0("Mitogenome ML tree (", ds, " dataset), rooted on Steno + Sotalia"))
  ggsave(paste0("Fig_tree_overview_", ds, ".pdf"), p1, width = 8.5, height = 22, limitsize = FALSE)
  
  # 2. S. attenuata clade
  att <- tips$id[grepl("^S. attenuata", tips$group)]
  stopifnot(length(att) == 158)
  node_att <- getMRCA(tr, att)
  sub <- extract.clade(tr, node_att)
  stopifnot(setequal(sub$tip.label, att))           # S. attenuata is one clade (4.3)
  
  p2 <- ggtree(sub, linewidth = 0.3) %<+% tips
  p2 <- add_support(p2)
  shade <- c("#ececec", "#d9d9d9")
  for (k in seq_along(lineages)) {
    L <- lineages[[k]]
    nd <- getMRCA(sub, L$span)
    n_in <- length(extract.clade(sub, nd)$tip.label)
    if (n_in != L$n) stop(sprintf("%s clade has %d tips, expected %d (%s)", names(lineages)[k], n_in, L$n, ds))
    p2 <- p2 + geom_hilight(node = nd, fill = shade[(k %% 2) + 1], alpha = 0.6, extend = 0.0006) +
      geom_cladelab(node = nd, label = names(lineages)[k], offset = 0.0006,
                    barsize = 0.4, fontsize = 3.5, angle = 0, hjust = 0)
  }
  p2 <- style(p2, label_size = 1.6) +
    geom_treescale(x = 0, y = -3, width = 0.0005, fontsize = 2.5) +
    ggtitle(paste0("S. attenuata mitogenomes (", ds, " dataset): lineages A1, A2, P, D"))
  ggsave(paste0("Fig_tree_attenuata_", ds, ".pdf"), p2, width = 8.5, height = 22, limitsize = FALSE)
  
  cat(ds, ": figures written; well-supported nodes in the S. attenuata tree:",
      sum(p2$data$strong, na.rm = TRUE), "\n")
}
writeLines(capture.output(sessionInfo()), "Step4_figure_sessionInfo.txt")
