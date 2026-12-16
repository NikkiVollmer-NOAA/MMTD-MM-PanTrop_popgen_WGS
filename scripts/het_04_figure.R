# het_04_figure.R  (v2, 16 Dec 2026; v1 the same day)
# v2: runs on NV's PC only (one folder setting at the top); tighter legend (one row, shorter labels).
# Supplementary figure for the depth-matched heterozygosity comparison (het_03; design NV 16 Dec 2026).
# Two panels, unmasked | repeat-masked. x = original autosomal depth (log), y = heterozygosity after downsampling to 5x.
#   GoM animals: grey dots. Library-artefact animals (het_exclude_library.txt; left out of the comparison): open grey
#   circles. GoM depth trend: median of the 10 nearest GoM animals in log(depth) (the k of het_03), shaded band = their
#   10th-90th percentile, along a grid of depths. ATL animals: blue, labelled (7Satt013, relative of 7Satt014: open
#   blue; an ATL library-artefact animal, Satt008: open blue, labelled). Colours: categorical slot 1 (#257de0) and a context grey, checked with the dataviz palette validator.
# Inputs: het_summary.tsv (all animals) and het_summary_exclLib.tsv (comparison set), from het_02 v3 on SEDNA
#   (saf_autosomes/het_auto/), copied to the folder below.
# Run on NV's PC (R 4.6.1, base R only): source this file in RStudio. Writes het_depth_figure.pdf and .png there.

base <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/autosomes/heterozygosity"   # folder with the two .tsv files
all <- read.delim(file.path(base, "het_summary.tsv"))
sub <- read.delim(file.path(base, "het_summary_exclLib.tsv"))
stopifnot(all(sub$ID %in% all$ID))
all$region <- ifelse(all$group == "GoM142", "GoM", "ATL")
gom <- sub[sub$region == "GoM", ]; atl <- sub[sub$region == "ATL", ]
exc <- all[!all$ID %in% sub$ID, ]
cat(sprintf("GoM %d, ATL %d, left out (open circles) %d\n", nrow(gom), nrow(atl), nrow(exc)))

k <- 10; BLUE <- "#257de0"; GREY <- "#8a8f98"; INK <- "#3c3c3c"
grid <- exp(seq(log(min(gom$depth_table)), log(max(gom$depth_table)), length.out = 200))
trend <- function(v) t(sapply(grid, function(x) {
  nb <- gom[[v]][order(abs(log(gom$depth_table) - log(x)), gom$ID)[1:k]]
  quantile(nb, c(0.1, 0.5, 0.9), names = FALSE) }))
ylim <- range(c(all$het_unmasked, all$het_masked)) * c(0.98, 1.02)
xlim <- range(all$depth_table) * c(0.9, 1.25)
# label side per animal (1 below, 2 left, 3 above, 4 right), set by looking at the figure to avoid overlaps
lab_pos <- c("7Satt013" = 1, "7Satt014" = 4, "7Satt015" = 3, "7Satt012" = 1, "7Satt016" = 1, "7Satt024" = 3,
             "7Satt023" = 4, "Satt006" = 4)

draw <- function(v, title) {
  tr <- trend(v)
  par(mar = c(4.5, 5, 2.5, 1), mgp = c(3.2, 0.7, 0), tcl = -0.3)
  plot(NA, xlim = xlim, ylim = ylim, log = "x", xlab = "original autosomal depth (x, log scale)",
       ylab = "heterozygosity (downsampled to 5x)", axes = FALSE, main = title, font.main = 1, cex.main = 1.1)
  xt <- c(3, 5, 10, 20, 40, 60); axis(1, at = xt[xt >= xlim[1] & xt <= xlim[2]], col = GREY, col.axis = INK, cex.axis = 0.9)
  axis(2, las = 1, col = GREY, col.axis = INK, cex.axis = 0.85, at = pretty(ylim), labels = sprintf("%.4f", pretty(ylim)))
  abline(h = pretty(ylim), col = "#ececec", lwd = 1)
  polygon(c(grid, rev(grid)), c(tr[, 1], rev(tr[, 3])), col = adjustcolor(GREY, 0.18), border = NA)
  lines(grid, tr[, 2], col = GREY, lwd = 2)
  eg <- exc[exc$region == "GoM", ]; ea <- exc[exc$region == "ATL", ]
  points(eg$depth_table, eg[[v]], pch = 1, col = GREY, cex = 1.1, lwd = 1.2)
  points(ea$depth_table, ea[[v]], pch = 1, col = BLUE, cex = 1.4, lwd = 2)  # ATL library artefact (Satt008)
  if (nrow(ea)) text(ea$depth_table, ea[[v]], paste0(ea$ID, " (library artefact)"), pos = 4, offset = 0.45, cex = 0.75, col = INK)
  points(gom$depth_table, gom[[v]], pch = 16, col = adjustcolor(GREY, 0.75), cex = 1)
  rel <- atl$group != "ATL8"
  points(atl$depth_table, atl[[v]], pch = ifelse(rel, 21, 21), bg = ifelse(rel, "white", BLUE), col = "white",
         cex = 1.6, lwd = 1.5)                      # 2px surface ring
  points(atl$depth_table[rel], atl[[v]][rel], pch = 1, col = BLUE, cex = 1.4, lwd = 2)
  text(atl$depth_table, atl[[v]], atl$ID, pos = ifelse(atl$ID %in% names(lab_pos), lab_pos[atl$ID], 4), offset = 0.45, cex = 0.75, col = INK)
}

out <- function(dev_open) {
  dev_open(); layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), heights = c(1, 0.09))
  draw("het_unmasked", "Unmasked"); draw("het_masked", "Repeat-masked")
  par(mar = c(0, 0, 0, 0)); plot.new()
  # legend laid out by hand: one centred row, items spaced by their text width
  plot.window(xlim = c(0, 1), ylim = c(0, 1))
  labs <- c("GoM", "GoM, library artefact (excluded)", "GoM median of 10 nearest in depth, 10-90% band",
            "ATL", "ATL, excluded (relative or library artefact)")
  cx <- 0.85; key <- 0.022; gap <- 0.03
  w <- strwidth(labs, cex = cx) + key + 0.006
  x0 <- (1 - (sum(w) + gap * (length(w) - 1))) / 2
  xs <- x0 + c(0, cumsum(w + gap))[seq_along(w)]
  y <- 0.5
  points(xs[1] + key / 2, y, pch = 16, col = adjustcolor(GREY, 0.75), cex = 1)
  points(xs[2] + key / 2, y, pch = 1, col = GREY, cex = 1.1, lwd = 1.2)
  rect(xs[3], y - 0.18, xs[3] + key, y + 0.18, col = adjustcolor(GREY, 0.18), border = NA)
  segments(xs[3], y, xs[3] + key, y, col = GREY, lwd = 2)
  points(xs[4] + key / 2, y, pch = 16, col = BLUE, cex = 1.4)
  points(xs[5] + key / 2, y, pch = 1, col = BLUE, cex = 1.3, lwd = 2)
  text(xs + key + 0.006, y, labs, adj = c(0, 0.5), cex = cx, col = INK)
  invisible(dev.off())
}
out(function() pdf(file.path(base, "het_depth_figure.pdf"), width = 12, height = 6))
out(function() png(file.path(base, "het_depth_figure.png"), width = 12, height = 6, units = "in", res = 200))
cat("Written to", file.path(base, "het_depth_figure.pdf"), "and .png\n")
