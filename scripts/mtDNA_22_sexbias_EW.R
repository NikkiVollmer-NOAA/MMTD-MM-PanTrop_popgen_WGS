# mtDNA_22_sexbias_EW.R  (v1, 3 Dec 2026)
# mtDNA Step 7, parts 1-2 (design decided by NV, 3 Dec 2026): sex-biased dispersal within the Gulf of Mexico,
# east vs west.
#   Boundary: 88 deg W (a priori: the Northwest/Northeast Oceanic break in offshore common bottlenose dolphins,
#   Vollmer & Rosel 2017, Mar Biol 164:160, read from their Fig. 3). Sensitivity: 89, 88.5, 87.5, 87 deg W.
#   Logic (NV's earlier control-region work, Arlequin): if females are philopatric and males disperse, east-west
#   differentiation should be higher among females than among males.
#   Statistics as in Step 3 (strataG 2.5.5 overallTest; TN93; indels ignored): PHIst, Fst, chi-square, separately
#   for females, males and both sexes. 10,000 permutations at 88 deg W, 2,000 for the sensitivity boundaries.
#   Sex difference at 88 deg W: PHIst(females) - PHIst(males), tested by shuffling sex labels within each side
#   (10,000 permutations; PHIst from squared TN93 distances = the strataG convention, validated in the power analysis).
#   Datasets: complete mitogenome (main) and CR500 (comparison with earlier control-region studies).
#
# Inputs in `dir`: Stenella_all190_mafft_edited_v1_complete.fasta, Stenella_all190_mafft_edited_v1_CR500.fasta,
#   Satt_GOMxATL_154_samples.csv. Outputs: Step7_EW_by_sex.csv, Step7_EW_sex_difference.csv, Step7_EW_by_sex.pdf

library(strataG)
library(ape)
library(ggplot2)
set.seed(20261203)

dir <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/SexBias"
setwd(dir)

datasets <- c(complete = "Stenella_all190_mafft_edited_v1_complete.fasta",
              CR500    = "Stenella_all190_mafft_edited_v1_CR500.fasta")
bounds   <- c(-89, -88.5, -88, -87.5, -87)
main_b   <- -88
NREP_MAIN <- 10000; NREP_SENS <- 2000; NPERM_SEX <- 10000

s <- read.csv("Satt_GOMxATL_154_samples.csv", stringsAsFactors = FALSE)
g <- s[s$region == "GoM", ]
stopifnot(nrow(g) == 145)
cat("GoM animals:", nrow(g), "(F", sum(g$sex == "F"), ", M", sum(g$sex == "M"), ")\n")
for (b in bounds) cat(sprintf("boundary %.1f: West F %d M %d | East F %d M %d\n", b,
  sum(g$lon < b & g$sex == "F"), sum(g$lon < b & g$sex == "M"), sum(g$lon >= b & g$sex == "F"), sum(g$lon >= b & g$sex == "M")))

# PHIst from a squared-distance matrix (Excoffier et al. 1992; two groups) - for the sex-difference permutation
phist <- function(D2, grp) {
  N <- length(grp); n <- table(grp)
  sst <- sum(D2) / (2 * N)
  ssw <- sum(sapply(names(n), function(k) sum(D2[grp == k, grp == k]) / (2 * n[[k]])))
  nc  <- N - sum(n^2) / N
  s2w <- ssw / (N - 2); s2a <- ((sst - ssw) - s2w) / nc
  s2a / (s2a + s2w)
}

res <- list(); sexdiff <- list()
for (ds in names(datasets)) {
  dna <- read.dna(datasets[[ds]], format = "fasta", as.matrix = TRUE)[g$id, ]
  for (b in bounds) {
    side <- setNames(ifelse(g$lon < b, "West", "East"), g$id)
    for (sx in c("F", "M", "both")) {
      ids <- if (sx == "both") g$id else g$id[g$sex == sx]
      gt  <- sequence2gtypes(dna[ids, ], strata = side[ids], seq.names = ds, description = ds)
      gt  <- labelHaplotypes(gt, use.indels = FALSE)
      ot  <- overallTest(gt, nrep = if (b == main_b) NREP_MAIN else NREP_SENS, model = "TN93", quietly = TRUE)
      r   <- as.data.frame(ot$result)
      if (length(res) == 0) cat("strataG overallTest result columns:", paste(colnames(r), collapse = ", "), "\n")
      r   <- data.frame(statistic = rownames(r), estimate = r[[1]], p.val = r[[2]])   # columns 1-2: estimate, p-value
      r   <- r[r$statistic %in% c("PHIst", "Fst", "CHIsq"), ]
      res[[length(res) + 1]] <- data.frame(dataset = ds, boundary = b, sex = sx,
        n_West = sum(side[ids] == "West"), n_East = sum(side[ids] == "East"),
        statistic = r$statistic, estimate = r$estimate, p = r$p.val, row.names = NULL)
      cat(sprintf("%-8s %6.1f %-4s W %3d E %3d | PHIst %7.4f (p %.4f)  Fst %7.4f (p %.4f)  chi2 %6.1f (p %.4f)\n",
                  ds, b, sx, sum(side[ids] == "West"), sum(side[ids] == "East"),
                  r$estimate[r$statistic == "PHIst"], r$p.val[r$statistic == "PHIst"],
                  r$estimate[r$statistic == "Fst"], r$p.val[r$statistic == "Fst"],
                  r$estimate[r$statistic == "CHIsq"], r$p.val[r$statistic == "CHIsq"]))
    }
  }
  # sex difference at the main boundary: PHIst(F) - PHIst(M), sex shuffled within each side
  ch <- toupper(as.character(dna)); ok <- apply(ch, 2, function(v) all(v %in% c("A", "C", "G", "T")))
  D2 <- as.matrix(dist.dna(as.DNAbin(ch[, ok]), model = "TN93", pairwise.deletion = FALSE))^2
  side <- ifelse(g$lon < main_b, "West", "East")
  dPhi <- function(sex) {
    f <- sex == "F"; m <- sex == "M"
    phist(D2[f, f], side[f]) - phist(D2[m, m], side[m])
  }
  obs <- dPhi(g$sex)
  null <- replicate(NPERM_SEX, { sx <- g$sex; for (k in c("West", "East")) { i <- which(side == k); sx[i] <- sample(sx[i]) }; dPhi(sx) })
  pf <- function(sx) phist(D2[g$sex == sx, g$sex == sx], side[g$sex == sx])
  # check against strataG at the main boundary
  stg <- function(sx) { x <- res[[which(sapply(res, function(z) z$dataset[1] == ds && z$boundary[1] == main_b && z$sex[1] == sx))]]
                        x$estimate[x$statistic == "PHIst"] }
  cat(sprintf("%s check, PHIst own vs strataG: F %.4f vs %.4f, M %.4f vs %.4f\n", ds, pf("F"), stg("F"), pf("M"), stg("M")))
  sexdiff[[ds]] <- data.frame(dataset = ds, boundary = main_b, PHIst_F = pf("F"), PHIst_M = pf("M"), difference_F_minus_M = obs,
                              p_F_greater = (sum(null >= obs) + 1) / (NPERM_SEX + 1),
                              p_two_sided = (sum(abs(null) >= abs(obs)) + 1) / (NPERM_SEX + 1))
  cat(sprintf("%s sex difference at %.0f W: PHIst F %.4f - M %.4f = %.4f; p (F > M) %.4f; two-sided %.4f\n",
              ds, -main_b, pf("F"), pf("M"), obs, sexdiff[[ds]]$p_F_greater, sexdiff[[ds]]$p_two_sided))
}
res <- do.call(rbind, res); sexdiff <- do.call(rbind, sexdiff)
write.csv(res, "Step7_EW_by_sex.csv", row.names = FALSE)
write.csv(sexdiff, "Step7_EW_sex_difference.csv", row.names = FALSE)

# figure: estimates across boundaries, by sex
pd <- res[res$statistic %in% c("PHIst", "Fst"), ]
pd$sex <- factor(pd$sex, levels = c("F", "M", "both"), labels = c("females", "males", "both sexes"))
pd$sig <- ifelse(pd$p < 0.05, "p < 0.05", "n.s.")
p <- ggplot(pd, aes(-boundary, estimate, colour = sex, shape = sig, group = sex)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_vline(xintercept = -main_b, linetype = "dashed", colour = "grey60") +
  geom_line() + geom_point(size = 2.4) +
  scale_colour_manual(values = c(females = "#257de0", males = "#f47230", "both sexes" = "#6b6b6b"), name = NULL) +
  scale_shape_manual(values = c("p < 0.05" = 16, "n.s." = 1), name = NULL) +
  scale_x_reverse() +
  facet_grid(statistic ~ dataset, scales = "free_y") +
  labs(x = "East-west boundary (degrees W; dashed = 88 W, a priori)", y = "Differentiation, West vs East",
       title = "Gulf of Mexico: east-west mtDNA differentiation by sex") +
  theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
ggsave("Step7_EW_by_sex.pdf", p, width = 9, height = 6)
writeLines(capture.output(sessionInfo()), "Step7_EW_sessionInfo.txt")
cat("\nSaved Step7_EW_by_sex.csv, Step7_EW_sex_difference.csv, Step7_EW_by_sex.pdf\n")
