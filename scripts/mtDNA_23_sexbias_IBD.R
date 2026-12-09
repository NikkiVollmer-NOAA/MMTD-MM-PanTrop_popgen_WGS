# mtDNA_23_sexbias_IBD.R  (v2.2, 9 Dec 2026)
# v2.2: depth = autosomal mean depth (mean_depth_auto; the old mean_depth was X depth, understating males);
#   added "rab adjusted for depth" (residuals of rab ~ log depth a + log depth b), because per-animal rab rises with depth (rho 0.69).
# v2.1 (NV): colour legend added (female / male / all pairs). The figure block reads Step7_IBD_by_sex.csv, so it can be
#   run on its own (from the line starting '# ---- figure (v2.1' to the end) without repeating the permutations.
# v2 (figure only; statistics, seed and order unchanged, so all numbers reproduce v1): the figure now shows the tested
#   quantity, IBD strength by sex with the central 90% of its permutation null (upper end = one-tailed 5% threshold), instead of raw class means (which were
#   dominated by the D/P lineages and by sparse end classes; Claude's check, record 7.4). The distance-class table is
#   still written (CSV only).
# mtDNA Step 7, part 3 (design decided by NV, 3 Dec 2026): isolation by distance by sex within the Gulf of Mexico,
# without drawing boundaries. Female philopatry predicts a stronger increase of genetic difference with distance
# among females than among males, for mtDNA and for nuclear relatedness.
#   Genetic measures: mtDNA TN93 distance (complete; CR500); nuclear KING-robust (main), KING adjusted for depth
#   (residuals of KING ~ log depth a + log depth b), rab (check) - ngsRelate, autosomes, 154-animal run.
#   Geographic distance: great-circle (km) between sampling positions.
#   Mantel test: Spearman correlation between genetic and geographic distance (ranks: robust to the divergent
#   lineages D and P), 9,999 permutations of animals. Reported as "IBD strength", signed so that > 0 = genetic
#   similarity decreases with distance (mtDNA: r; relatedness: -r).
#   Pair classes: female-female, male-male, all.  Sex difference: IBD(FF) - IBD(MM), sex labels shuffled among
#   animals (9,999 permutations).
#   Sensitivity: (a) without July 2009 animals (low-depth libraries); (b) without same-day pairs, so that
#   relatedness within sampled groups (Step 8) does not drive the result.
#
# Inputs in `dir`: Stenella_all190_mafft_edited_v1_complete.fasta, Stenella_all190_mafft_edited_v1_CR500.fasta,
#   Satt_GOMxATL_154_samples.csv, ngsrelate_autosomes_Satt_GOMxATL_154
# Outputs: Step7_IBD_by_sex.csv (v2 adds null_lo, null_hi), Step7_IBD_distance_classes.csv, Step7_IBD_by_sex.pdf

library(ape)
library(ggplot2)
set.seed(20261203)
NPERM <- 9999

dir <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/SexBias"
setwd(dir)

s <- read.csv("Satt_GOMxATL_154_samples.csv", stringsAsFactors = FALSE)
g <- s[s$region == "GoM", ]
stopifnot(nrow(g) == 145)
n <- nrow(g)

# geographic distance (great circle, km)
hav <- function(lat1, lon1, lat2, lon2) {
  r <- pi / 180; a <- sin((lat2 - lat1) * r / 2)^2 + cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  6371 * 2 * asin(pmin(1, sqrt(a)))
}
GEO <- outer(seq_len(n), seq_len(n), function(i, j) hav(g$lat[i], g$lon[i], g$lat[j], g$lon[j]))
dimnames(GEO) <- list(g$id, g$id)
cat(sprintf("Geographic distances: median %.0f km, max %.0f km\n", median(GEO[upper.tri(GEO)]), max(GEO)))

# mtDNA distances
mtdist <- function(f) {
  dna <- read.dna(f, format = "fasta", as.matrix = TRUE)[g$id, ]
  ch <- toupper(as.character(dna)); ok <- apply(ch, 2, function(v) all(v %in% c("A", "C", "G", "T")))
  as.matrix(dist.dna(as.DNAbin(ch[, ok]), model = "TN93", pairwise.deletion = FALSE))[g$id, g$id]
}
MT_C  <- mtdist("Stenella_all190_mafft_edited_v1_complete.fasta")
MT_CR <- mtdist("Stenella_all190_mafft_edited_v1_CR500.fasta")

# nuclear relatedness
nr <- read.table("ngsrelate_autosomes_Satt_GOMxATL_154", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
nr <- nr[nr$ida %in% g$id & nr$idb %in% g$id, ]
stopifnot(nrow(nr) == choose(n, 2))
pairmat <- function(v) { M <- matrix(NA_real_, n, n, dimnames = list(g$id, g$id))
M[cbind(nr$ida, nr$idb)] <- v; M[cbind(nr$idb, nr$ida)] <- v; diag(M) <- 0; M }
dep <- setNames(g$mean_depth_auto, g$id); stopifnot(!anyNA(dep))
KING <- pairmat(nr$KING); RAB <- pairmat(nr$rab)
KING_ADJ <- pairmat(resid(lm(nr$KING ~ I(log(dep[nr$ida]) + log(dep[nr$idb])))))

fit_k <- lm(nr$KING ~ I(log(dep[nr$ida]) + log(dep[nr$idb])))
fit_r <- lm(nr$rab  ~ I(log(dep[nr$ida]) + log(dep[nr$idb])))
cat(sprintf("Pair depth effect (GoM pairs): KING slope %.4f, R2 %.3f | rab slope %.4f, R2 %.3f\n",
            coef(fit_k)[2], summary(fit_k)$r.squared, coef(fit_r)[2], summary(fit_r)$r.squared))
RAB_ADJ <- pairmat(resid(fit_r))

measures <- list("mtDNA TN93, complete" = list(M = MT_C, sign = 1),
                 "mtDNA TN93, CR500"    = list(M = MT_CR, sign = 1),
                 "KING (main)"          = list(M = KING, sign = -1),
                 "KING adjusted for depth" = list(M = KING_ADJ, sign = -1),
                 "rab (check)"          = list(M = RAB, sign = -1),
                 "rab adjusted for depth" = list(M = RAB_ADJ, sign = -1))

july09  <- substr(g$collection_date, 1, 7) == "2009-07"
sameday <- outer(g$collection_date, g$collection_date, "==")
up <- upper.tri(GEO)

# Spearman Mantel within a set of animals (idx), optionally excluding same-day pairs
mantel_sp <- function(M, idx, drop_sameday, nperm) {
  m <- up[idx, idx] & !(drop_sameday & sameday[idx, idx])
  gen <- rank(M[idx, idx][m]); geo0 <- GEO[idx, idx]
  obs <- cor(gen, rank(geo0[m]))
  null <- replicate(nperm, { p <- sample(length(idx)); cor(gen, rank(geo0[p, p][m])) })
  q <- quantile(null, c(0.05, 0.95), names = FALSE)
  list(r = obs, p_pos = (sum(null >= obs) + 1) / (nperm + 1), p_neg = (sum(null <= obs) + 1) / (nperm + 1), pairs = sum(m),
       q_lo = q[1], q_hi = q[2])
}
ibd_r <- function(M, idx, drop_sameday) {          # observed Spearman r only (for the sex-difference permutation)
  m <- up[idx, idx] & !(drop_sameday & sameday[idx, idx])
  cor(rank(M[idx, idx][m]), rank(GEO[idx, idx][m]))
}

res <- list()
for (scen in c("all animals", "without July 2009", "without same-day pairs")) {
  keep <- if (scen == "without July 2009") !july09 else rep(TRUE, n)
  drop <- scen == "without same-day pairs"
  for (mn in names(measures)) {
    M <- measures[[mn]]$M; sg <- measures[[mn]]$sign
    out <- list()
    for (cl in c("FF", "MM", "all")) {
      idx <- which(keep & (cl == "all" | g$sex == substr(cl, 1, 1)))
      mt <- mantel_sp(M, idx, drop, NPERM)
      out[[cl]] <- mt
      res[[length(res) + 1]] <- data.frame(scenario = scen, measure = mn, pairs_class = cl, n_animals = length(idx),
                                           n_pairs = mt$pairs, spearman_r = mt$r, IBD_strength = sg * mt$r,
                                           null_lo = min(sg * mt$q_lo, sg * mt$q_hi), null_hi = max(sg * mt$q_lo, sg * mt$q_hi),
                                           p_IBD = if (sg > 0) mt$p_pos else mt$p_neg, sexdiff_FF_minus_MM = NA, p_sexdiff_F_greater = NA, p_sexdiff_two_sided = NA)
    }
    # sex difference: shuffle sex labels among kept animals
    kept <- which(keep); sx0 <- g$sex
    dobs <- sg * (out$FF$r - out$MM$r)
    null <- replicate(NPERM, { sx <- sx0; sx[kept] <- sample(sx0[kept])
    sg * (ibd_r(M, which(keep & sx == "F"), drop) - ibd_r(M, which(keep & sx == "M"), drop)) })
    i <- length(res) - 2                           # the FF row
    res[[i]]$sexdiff_FF_minus_MM <- dobs
    res[[i]]$p_sexdiff_F_greater <- (sum(null >= dobs) + 1) / (NPERM + 1)
    res[[i]]$p_sexdiff_two_sided <- (sum(abs(null) >= abs(dobs)) + 1) / (NPERM + 1)
    cat(sprintf("%-24s %-24s IBD strength FF %6.3f (p %.4f) | MM %6.3f (p %.4f) | all %6.3f (p %.4f) | FF-MM %6.3f (p F>M %.4f)\n",
                scen, mn, res[[i]]$IBD_strength, res[[i]]$p_IBD, res[[i + 1]]$IBD_strength, res[[i + 1]]$p_IBD,
                res[[i + 2]]$IBD_strength, res[[i + 2]]$p_IBD, dobs, res[[i]]$p_sexdiff_F_greater))
  }
}
res <- do.call(rbind, res)
write.csv(res, "Step7_IBD_by_sex.csv", row.names = FALSE)

# distance classes: mean genetic value by distance class and sex (all animals, all pairs)
brk <- c(-1, 10, 150, 300, 500, 800, Inf); lab <- c("< 10", "10-150", "150-300", "300-500", "500-800", "> 800")
dc <- list()
for (mn in names(measures)) for (cl in c("FF", "MM")) {
  idx <- which(g$sex == substr(cl, 1, 1)); m <- up[idx, idx]
  v <- measures[[mn]]$M[idx, idx][m]; d <- cut(GEO[idx, idx][m], brk, labels = lab)
  a <- aggregate(v, list(class = d), function(x) c(mean = mean(x, na.rm = TRUE), n = sum(!is.na(x))))
  dc[[length(dc) + 1]] <- data.frame(measure = mn, pairs_class = cl, class = a$class, mean = a$x[, "mean"], n_pairs = a$x[, "n"])
}
dc <- do.call(rbind, dc)
write.csv(dc, "Step7_IBD_distance_classes.csv", row.names = FALSE)


# ---- figure (v2.1; run from here to redraw from the CSV alone): IBD strength by sex, with the central 90% of the permutation null (grey; its top = one-tailed 5% threshold); filled = p < 0.05
library(ggplot2)
measure_levels <- c("mtDNA TN93, complete", "mtDNA TN93, CR500", "KING (main)", "KING adjusted for depth", "rab (check)", "rab adjusted for depth")
pd <- read.csv("Step7_IBD_by_sex.csv", stringsAsFactors = FALSE)
pd$measure  <- factor(pd$measure, levels = measure_levels)
pd$scenario <- factor(pd$scenario, levels = c("all animals", "without July 2009", "without same-day pairs"))
pd$cls <- factor(pd$pairs_class, levels = c("FF", "MM", "all"), labels = c("female\npairs", "male\npairs", "all\npairs"))
pd$sig <- factor(ifelse(pd$p_IBD < 0.05, "p < 0.05", "n.s."), levels = c("p < 0.05", "n.s."))
lab_sd <- pd[pd$pairs_class == "FF", ]
lab_sd$txt <- sprintf("F - M: %.3f\np (F > M) = %.3f", lab_sd$sexdiff_FF_minus_MM, lab_sd$p_sexdiff_F_greater)
ymax <- max(c(pd$IBD_strength, pd$null_hi)); ymin <- min(c(pd$IBD_strength, pd$null_lo))
p <- ggplot(pd, aes(cls, IBD_strength, colour = pairs_class)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_linerange(aes(ymin = null_lo, ymax = null_hi), colour = "grey75", linewidth = 4) +
  geom_point(aes(shape = sig), size = 2.6, stroke = 0.9) +
  guides(colour = guide_legend(order = 1, override.aes = list(shape = 16)), shape = guide_legend(order = 2)) +
  geom_text(data = lab_sd, aes(x = 2, y = ymax + 0.035, label = txt), inherit.aes = FALSE, size = 2.4, colour = "grey25") +
  scale_colour_manual(values = c(FF = "#257de0", MM = "#f47230", all = "#6b6b6b"), breaks = c("FF", "MM", "all"),
                      labels = c(FF = "female-female pairs", MM = "male-male pairs", all = "all pairs"), name = NULL) +
  scale_shape_manual(values = c("p < 0.05" = 16, "n.s." = 1), name = NULL, drop = FALSE) +
  scale_y_continuous(limits = c(ymin - 0.01, ymax + 0.06)) +
  facet_grid(scenario ~ measure, labeller = labeller(measure = label_wrap_gen(22))) +
  labs(x = NULL, y = "IBD strength (Spearman r, signed: > 0 = less similar with distance)",
       title = "Gulf of Mexico: isolation by distance by sex (Spearman Mantel, 9,999 permutations)",
       subtitle = "Grey bar: central 90% of the permutation null (above its top = one-tailed p < 0.05); filled point: p < 0.05; top: female - male difference, sex labels permuted") +
  theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), legend.position = "bottom")
ggsave("Step7_IBD_by_sex.pdf", p, width = 14, height = 7.5)
cat("\nSaved Step7_IBD_by_sex.csv, Step7_IBD_distance_classes.csv, Step7_IBD_by_sex.pdf\n")
