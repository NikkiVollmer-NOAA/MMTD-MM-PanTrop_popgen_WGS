# mtDNA Step 4: supplementary tree of the 158 S. attenuata (final 154 + 4 Pacific). Run in R on NV's PC.
#   - The S. attenuata clade is cut from the tree rooted on Steno + Sotalia, so its rooting is the outgroup rooting.
#   - One tip per haplotype: animals whose tree (patristic) distance is < 2e-5 subs/site are treated as identical
#     (one substitution is ~6e-5 in these trees; identical sequences are joined by IQ-TREE's minimum branch of 1e-6).
#     Distances count substitutions only, so this matches "haplotypes ignoring indels" (decision 5).
#     Tip label = one member, the number of animals and where they came from. Labels in bold if any ATL animal.
#   - Branches with SH-aLRT < 80 or UFBoot < 95 collapsed to zero length (polytomies), so only supported structure shows.
#   - Lineages A1, A2, P and D named, with their support, at their nodes.
# Same folder and inputs as mtDNA_12_tree_figure.R. Writes Fig_tree_supp_haplotypes_coding.pdf / _complete.pdf.
# Version 2 (2 Dec 2026): scale bar label in decimal; lineage labels moved right so they clear long tip labels.
# Version 3 (2 Dec 2026): grey lineage shading removed (NV); lineages marked by bars and labels only.
# Version 4 (2 Dec 2026): all lineage bars aligned at one x position; labels centred on their bars (NV).
# Version 5 (2 Dec 2026): bars removed; lineage name and support printed at each lineage's node (NV).

library(ape)
library(ggplot2)
library(dplyr)
library(ggtree)
options(scipen = 10)   # scale bar label as 0.0005, not 5e-04

setwd("G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/IQTREE")

tips <- read.csv("tree_tips_179.csv", stringsAsFactors = FALSE)
outgroup <- c("JF681038.1", "JF681039.1", "JF681040.1")
region <- setNames(c("GoM", "ATL", "Pacific")[match(tips$group, c("S. attenuata, Gulf of Mexico",
                                                                  "S. attenuata, Atlantic", "S. attenuata, Pacific"))], tips$id)

comps  <- c("Gulf of Mexico only", "Atlantic only", "Pacific", "Gulf of Mexico + Atlantic")
pal    <- setNames(c("#257de0", "#f47230", "#00b894", "#f2a600"), comps)
shapes <- setNames(c(16, 17, 15, 18), comps)
expected_haps <- c(coding = 95, complete = 106)   # haplotypes among the final 154 (2.7, strataG 3.2)

lineages <- list(
  A1 = list(span = c("26Satt001", "8Satt148"), n = 132),
  A2 = list(span = c("7Satt023", "8Satt178"),  n = 17),
  P  = list(span = c("32Satt004", "1Satt003"), n = 5),
  D  = list(span = c("8Satt095", "8Satt204"),  n = 4)
)

for (ds in c("coding", "complete")) {
  tr <- read.tree(paste0("iqtree_", ds, ".treefile"))
  stopifnot(Ntip(tr) == 179, setequal(tr$tip.label, tips$id))
  tr <- root(tr, outgroup = outgroup, resolve.root = TRUE, edgelabel = TRUE)
  
  att <- names(region)[!is.na(region)]
  sub <- extract.clade(tr, getMRCA(tr, att))
  stopifnot(setequal(sub$tip.label, att), length(att) == 158)
  
  # --- haplotypes from tree distances
  co  <- cophenetic(sub)
  hap <- cutree(hclust(as.dist(co), method = "single"), h = 2e-5)
  n154 <- length(unique(hap[region[names(hap)] != "Pacific"]))
  cat(ds, ": haplotypes among the 154 =", n154, "(expected", expected_haps[ds], ");",
      "among all 158 =", length(unique(hap)), "\n")
  if (n154 != expected_haps[ds]) warning("haplotype count differs from strataG: check before using the figure")
  
  info <- do.call(rbind, lapply(split(names(hap), hap), function(m) {
    r <- table(factor(region[m], levels = c("GoM", "ATL", "Pacific")))
    comp <- if (r["Pacific"] > 0) "Pacific" else if (r["GoM"] > 0 & r["ATL"] > 0) "Gulf of Mexico + Atlantic" else
      if (r["ATL"] > 0) "Atlantic only" else "Gulf of Mexico only"
    parts <- paste(r[r > 0], names(r)[r > 0])
    data.frame(id = m[1], n = length(m), nGoM = r[["GoM"]], nATL = r[["ATL"]], nPac = r[["Pacific"]],
               comp = comp, members = paste(m, collapse = ";"),
               lab = if (length(m) == 1) m[1] else paste0(m[1], "  x", length(m), " (", paste(parts, collapse = ", "), ")"))
  }))
  info$comp <- factor(info$comp, levels = comps)
  rep_of <- setNames(info$id[match(hap, as.integer(names(split(names(hap), hap))))], names(hap))
  stopifnot(all(mapply(function(i, r) i %in% strsplit(info$members[info$id == r], ";")[[1]], names(rep_of), rep_of)))
  
  # --- one tip per haplotype
  tr2 <- drop.tip(sub, setdiff(sub$tip.label, info$id))
  stopifnot(Ntip(tr2) == nrow(info))
  
  # --- flatten unsupported branches
  sh  <- suppressWarnings(as.numeric(sub("/.*", "", tr2$node.label)))
  ufb <- suppressWarnings(as.numeric(sub(".*/", "", tr2$node.label)))
  weak  <- is.na(sh) | sh < 80 | ufb < 95
  nodes <- Ntip(tr2) + seq_len(Nnode(tr2))
  e <- match(nodes, tr2$edge[, 2])                     # edge leading to each node (NA for the root)
  tr2$edge.length[e[weak & !is.na(e)]] <- 0
  tr3 <- di2multi(tr2, tol = 1e-10)
  stopifnot(length(tr3$node.label) == Nnode(tr3))
  cat(ds, ": internal nodes", Nnode(tr2), "->", Nnode(tr3), "after flattening unsupported branches\n")
  tr3 <- ladderize(tr3, right = FALSE)
  
  p <- ggtree(tr3, linewidth = 0.3) %<+% info
  lab <- ifelse(p$data$isTip, NA, p$data$label)
  p$data$sh  <- suppressWarnings(as.numeric(sub("/.*", "", lab)))
  p$data$ufb <- suppressWarnings(as.numeric(sub(".*/", "", lab)))
  p$data$strong <- !p$data$isTip & !is.na(p$data$sh) & p$data$sh >= 80 & p$data$ufb >= 95
  
  # lineage names and support printed at each lineage's node
  nodelabs <- do.call(rbind, lapply(names(lineages), function(nm) {
    L  <- lineages[[nm]]
    nd <- getMRCA(tr3, unique(rep_of[L$span]))
    n_animals <- sum(info$n[info$id %in% extract.clade(tr3, nd)$tip.label])
    if (n_animals != L$n) stop(sprintf("%s holds %d animals, expected %d (%s)", nm, n_animals, L$n, ds))
    r <- p$data[p$data$node == nd, ]
    data.frame(x = r$x, y = r$y, label = paste0(nm, " (", tr3$node.label[nd - Ntip(tr3)], ")"))
  }))
  
  p <- p +
    geom_text(data = nodelabs, aes(x = x, y = y, label = label), inherit.aes = FALSE,
              hjust = 1.05, vjust = -0.5, size = 3, fontface = "bold", colour = "#191919")
  
  p <- p +
    geom_point2(aes(subset = strong), size = 0.9, colour = "black") +
    geom_tippoint(aes(colour = comp, shape = comp), size = 1.8) +
    geom_tiplab(aes(label = lab, fontface = ifelse(nATL > 0, "bold", "plain")),
                size = 1.9, offset = 0.00004, colour = "#191919") +
    scale_colour_manual(values = pal, name = "Haplotype found in", drop = TRUE) +
    scale_shape_manual(values = shapes, name = "Haplotype found in", drop = TRUE) +
    geom_treescale(x = 0, y = -2, width = 0.0005, fontsize = 2.5) +
    hexpand(0.25) +
    theme(legend.position = "top", legend.text = element_text(size = 8),
          plot.caption = element_text(size = 7, hjust = 0)) +
    labs(title = paste0("S. attenuata mitogenome haplotypes (", ds, " dataset)"),
         subtitle = "One tip per haplotype (indels ignored); dots: SH-aLRT >= 80 and UFBoot >= 95",
         caption = paste0("Rooted on Steno + Sotalia (outgroups not shown). Branches with SH-aLRT < 80 or UFBoot < 95 ",
                          "collapsed into polytomies.\nTip label: one carrier, number of animals and their regions; ",
                          "bold = includes Atlantic animals."))
  ggsave(paste0("Fig_tree_supp_haplotypes_", ds, ".pdf"), p, width = 8.5,
         height = 1.5 + 0.13 * Ntip(tr3), limitsize = FALSE)
  cat(ds, ": figure written,", Ntip(tr3), "haplotype tips\n")
}
