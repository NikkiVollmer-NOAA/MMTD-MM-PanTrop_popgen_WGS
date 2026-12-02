# mtDNA Step 4: main tree figure, collapsed (decided with NV, 2 Dec 2026). Run in R on NV's PC.
#   - Outgroups (Steno, Sotalia), S. longirostris, and lineages P (5) and D (4) shown as tips.
#   - Lineages A1 (132) and A2 (17) and S. frontalis (16) drawn as triangles:
#       apex at the lineage's crown node; length = deepest tip in the lineage (to scale);
#       height fixed (not to scale), so each triangle fits in one row.
#   - Outgroup branches shortened for display (marked //), because they are ~10x longer than anything within
#     Stenella and would squash the rest of the tree. The scale bar applies to the Stenella part.
#   - Support (SH-aLRT / UFBoot) printed at the main nodes and in the triangle labels; black dots = SH-aLRT >= 80
#     and UFBoot >= 95.
# Version 2 (2 Dec 2026): replaces ggtree::collapse(), which drew thin slivers because the lineages are very shallow.
# Version 3 (2 Dec 2026): caption on two lines; support label added at the A + P node.
# Same folder and inputs as mtDNA_12_tree_figure.R. Writes Fig_tree_collapsed_coding.pdf / _complete.pdf.

library(ape)
library(ggplot2)
library(dplyr)
library(ggtree)

setwd("G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/IQTREE")

tips <- read.csv("tree_tips_179.csv", stringsAsFactors = FALSE)
names(tips)[names(tips) == "label"] <- "tiplab"
outgroup <- c("JF681038.1", "JF681039.1", "JF681040.1")

groups <- c("S. attenuata, Gulf of Mexico", "S. attenuata, Atlantic", "S. attenuata, Pacific",
            "S. frontalis", "S. longirostris", "Outgroup (Stenoninae)")
pal    <- setNames(c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"), groups)
shapes <- setNames(c(16, 17, 15, 18, 8, 3), groups)
tips$group <- factor(tips$group, levels = groups)
short <- c("S. attenuata, Gulf of Mexico" = "GoM", "S. attenuata, Atlantic" = "ATL",
           "S. attenuata, Pacific" = "Pacific")

to_collapse <- list(
  A1             = list(span = c("26Satt001", "8Satt148"), n = 132, fill = "#257de0", h = 0.9),
  A2             = list(span = c("7Satt023", "8Satt178"),  n = 17,  fill = "#257de0", h = 0.6),
  `S. frontalis` = list(span = c("99161ATL", "Sfro115"),   n = 16,  fill = "#f2a600", h = 0.6)
)
stem_display <- 0.004   # displayed length of the Stenella stem (true length printed in the caption)
og_factor    <- 0.15    # outgroup branches drawn at this fraction of their length

desc <- function(tr, n) {                 # all descendants (nodes and tips) of node n
  k <- tr$edge[tr$edge[, 1] == n, 2]
  c(k, unlist(lapply(k[k > Ntip(tr)], function(x) desc(tr, x))))
}

for (ds in c("coding", "complete")) {
  tr <- read.tree(paste0("iqtree_", ds, ".treefile"))
  stopifnot(Ntip(tr) == 179, setequal(tr$tip.label, tips$id))
  tr <- root(tr, outgroup = outgroup, resolve.root = TRUE, edgelabel = TRUE)
  tr <- ladderize(tr, right = FALSE)
  
  # --- shorten the outgroup part for display
  rt <- Ntip(tr) + 1
  og_node <- getMRCA(tr, outgroup)
  in_node <- setdiff(tr$edge[tr$edge[, 1] == rt, 2], og_node)
  stopifnot(length(in_node) == 1)
  e_in <- which(tr$edge[, 2] == in_node)
  stem_true <- tr$edge.length[e_in]
  tr$edge.length[e_in] <- stem_display
  e_og <- which(tr$edge[, 2] %in% c(og_node, desc(tr, og_node)))
  tr$edge.length[e_og] <- tr$edge.length[e_og] * og_factor
  
  # --- collapsed clades: check size, record support, depth and counts
  dep <- node.depth.edgelength(tr)
  cl <- list()
  for (nm in names(to_collapse)) {
    L  <- to_collapse[[nm]]
    nd <- getMRCA(tr, L$span)
    members <- extract.clade(tr, nd)$tip.label
    if (length(members) != L$n) stop(sprintf("%s has %d tips, expected %d (%s)", nm, length(members), L$n, ds))
    g <- table(droplevels(tips$group[match(members, tips$id)]))
    counts <- if (nm == "S. frontalis") paste0("n = ", L$n) else
      paste0("n = ", L$n, ": ", paste(paste(g, short[names(g)]), collapse = ", "))
    cl[[nm]] <- list(rep = members[1], members = members, d_node = dep[nd],
                     w = max(dep[match(members, tr$tip.label)]) - dep[nd],
                     support = tr$node.label[nd - Ntip(tr)],
                     text = paste0(nm, "  ", tr$node.label[nd - Ntip(tr)], "  (", counts, ")"),
                     fill = L$fill, h = L$h)
  }
  
  # --- prune each collapsed clade to one representative tip placed at the clade's crown node
  tr2 <- drop.tip(tr, unlist(lapply(cl, function(c) setdiff(c$members, c$rep))))
  dep2 <- node.depth.edgelength(tr2)
  for (nm in names(cl)) {
    e <- which(tr2$edge[, 2] == match(cl[[nm]]$rep, tr2$tip.label))
    tr2$edge.length[e] <- cl[[nm]]$d_node - dep2[tr2$edge[e, 1]]
  }
  stopifnot(Ntip(tr2) == 179 - sum(sapply(cl, function(c) length(c$members) - 1)))
  
  tips2 <- tips
  reps <- sapply(cl, `[[`, "rep")
  tips2$group[tips2$id %in% reps] <- NA
  tips2$tiplab[tips2$id %in% reps] <- ""
  
  # --- support labels at the main nodes of the pruned tree
  in2 <- getMRCA(tr2, setdiff(tr2$tip.label, outgroup))
  key <- c(in2,
           getMRCA(tr2, intersect(c(tips$id[grepl("^S. attenuata", tips$group)], reps["A1"], reps["A2"]), tr2$tip.label)),
           getMRCA(tr2, c(reps["A1"], reps["A2"])),
           getMRCA(tr2, c(reps["A1"], "1Satt003")),                 # A + P
           getMRCA(tr2, c("32Satt004", "1Satt003")),
           getMRCA(tr2, c("8Satt095", "8Satt204")),
           getMRCA(tr2, c("1Slon001", reps["S. frontalis"])))
  
  p <- ggtree(tr2, linewidth = 0.35) %<+% tips2
  lab <- ifelse(p$data$isTip, NA, p$data$label)
  p$data$sh  <- suppressWarnings(as.numeric(sub("/.*", "", lab)))
  p$data$ufb <- suppressWarnings(as.numeric(sub(".*/", "", lab)))
  p$data$strong <- !p$data$isTip & !is.na(p$data$sh) & p$data$sh >= 80 & p$data$ufb >= 95
  
  tri <- do.call(rbind, lapply(names(cl), function(nm) {
    r <- p$data[p$data$label == cl[[nm]]$rep, ]
    data.frame(id = nm, fill = cl[[nm]]$fill,
               x = c(r$x, r$x + cl[[nm]]$w, r$x + cl[[nm]]$w),
               y = c(r$y, r$y + cl[[nm]]$h / 2, r$y - cl[[nm]]$h / 2))
  }))
  tri_lab <- do.call(rbind, lapply(names(cl), function(nm) {
    r <- p$data[p$data$label == cl[[nm]]$rep, ]
    data.frame(x = r$x + cl[[nm]]$w, y = r$y, text = cl[[nm]]$text)
  }))
  brk <- p$data[p$data$node == in2, ]
  
  p <- p +
    geom_polygon(data = tri, aes(x = x, y = y, group = id), fill = tri$fill, alpha = 0.45,
                 colour = NA, inherit.aes = FALSE) +
    geom_point2(aes(subset = strong), size = 1.1, colour = "black") +
    geom_text2(aes(subset = node %in% key, label = label),
               hjust = 1.08, vjust = -0.45, size = 2.3, colour = "#555555") +
    geom_point2(aes(subset = isTip & !is.na(group), colour = group, shape = group), size = 2) +
    geom_tiplab(aes(label = tiplab), size = 2.6, offset = 0.0002, colour = "#191919") +
    geom_text(data = tri_lab, aes(x = x, y = y, label = text), inherit.aes = FALSE,
              hjust = 0, nudge_x = 0.0002, size = 2.7, colour = "#191919") +
    annotate("text", x = brk$branch, y = brk$y, label = "//", size = 3.2, fontface = "bold") +
    scale_colour_manual(values = pal, name = NULL, drop = TRUE, na.translate = FALSE) +
    scale_shape_manual(values = shapes, name = NULL, drop = TRUE, na.translate = FALSE) +
    geom_treescale(x = 0, y = -0.6, width = 0.002, fontsize = 2.5) +
    hexpand(0.55) +
    theme(legend.position = "top", legend.text = element_text(size = 8),
          plot.caption = element_text(size = 7, hjust = 0)) +
    labs(title = paste0("Mitogenome ML tree (", ds, "), rooted on Steno + Sotalia"),
         subtitle = "Node labels: SH-aLRT / UFBoot; dots: SH-aLRT >= 80 and UFBoot >= 95",
         caption = sprintf(paste0("Triangles: collapsed lineages (length = deepest tip, to scale; height not to scale). ",
                                  "\nOutgroup branches shortened (//): Stenella stem drawn at %.3f (true %.4f), ",
                                  "outgroup branches at %d%% of true length."),
                           stem_display, stem_true, round(og_factor * 100)))
  ggsave(paste0("Fig_tree_collapsed_", ds, ".pdf"), p, width = 8.5, height = 5.5)
  cat(ds, ":", paste(sapply(cl, `[[`, "text"), collapse = " | "), "\n")
}
