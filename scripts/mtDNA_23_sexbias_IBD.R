# mtDNA_23_sexbias_IBD.R  (v1, 3 Dec 2026)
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
# Outputs: Step7_IBD_by_sex.csv, Step7_IBD_distance_classes.csv, Step7_IBD_by_sex.pdf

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
dep <- setNames(g$mean_depth, g$id)
KING <- pairmat(nr$KING); RAB <- pairmat(nr$rab)
KING_ADJ <- pairmat(resid(lm(nr$KING ~ I(log(dep[nr$ida]) + log(dep[nr$idb])))))

measures <- list("mtDNA TN93, complete" = list(M = MT_C, sign = 1),
                 "mtDNA TN93, CR500"    = list(M = MT_CR, sign = 1),
                 "KING (main)"          = list(M = KING, sign = -1),
                 "KING adjusted for depth" = list(M = KING_ADJ, sign = -1),
                 "rab (check)"          = list(M = RAB, sign = -1))

july09  <- substr(g$collection_date, 1, 7) == "2009-07"
sameday <- outer(g$collection_date, g$collection_date, "==")
up <- upper.tri(GEO)

# Spearman Mantel within a set of animals (idx), optionally excluding same-day pairs
mantel_sp <- function(M, idx, drop_sameday, nperm) {
  m <- up[idx, idx] & !(drop_sameday & sameday[idx, idx])
  gen <- rank(M[idx, idx][m]); geo0 <- GEO[idx, idx]
  obs <- cor(gen, rank(geo0[m]))
  null <- replicate(nperm, { p <- sample(length(idx)); cor(gen, rank(geo0[p, p][m])) })
  list(r = obs, p_pos = (sum(null >= obs) + 1) / (nperm + 1), p_neg = (sum(null <= obs) + 1) / (nperm + 1), pairs = sum(m))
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
dc$measure <- factor(dc$measure, levels = names(measures))
p <- ggplot(dc, aes(class, mean, colour = pairs_class, group = pairs_class)) +
  geom_line() + geom_point(aes(size = n_pairs)) +
  scale_colour_manual(values = c(FF = "#257de0", MM = "#f47230"), labels = c(FF = "female-female", MM = "male-male"), name = NULL) +
  scale_size_area(max_size = 3.5, name = "pairs") +
  facet_wrap(~ measure, scales = "free_y", nrow = 1, labeller = label_wrap_gen(20)) +
  labs(x = "Distance between sampling positions (km)", y = "Mean genetic distance (mtDNA) or relatedness (nuclear)",
       title = "Gulf of Mexico: genetic similarity by distance, females vs males (all animals, all pairs)") +
  theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), legend.position = "bottom",
                                  axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("Step7_IBD_by_sex.pdf", p, width = 15, height = 4.5)
cat("\nSaved Step7_IBD_by_sex.csv, Step7_IBD_distance_classes.csv, Step7_IBD_by_sex.pdf\n")
