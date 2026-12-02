# mtDNA Step 6 follow-up: is the ATL excess of private haplotypes (3.3) a group-sampling effect?
# Sampling event = collection date (decided by NV, 2 Dec 2026). 145 GoM animals come from 83 dates
# (up to 10 per date); the 9 ATL animals from 7 dates (3 on 2016-08-18). No date is shared between regions.
#
#   A. Do animals sampled on the same date share haplotypes more often than animals from different dates?
#      (GoM only; tests the mechanism.)
#   B. Date-thinned tests, repeated 1,000 times: keep one random animal per collection date (both regions),
#      then (1) exact test of haplotype frequencies (Monte Carlo Fisher, 2,000 simulations each) and
#      (2) ATL private haplotypes against a null of the same number of random animals from the thinned set
#      (500 draws each). If the ATL signal disappears once each sampling event counts once, it was a
#      group-sampling artefact.
#
# Run in R on NV's PC, same folder as mtDNA_09_haplotype_tests.R. Needs Satt_GOMxATL_154_strata_dates.csv.

library(strataG)
library(ape)

setwd("G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/strataG")
set.seed(20261202)
n_thin <- 1000; n_fisher <- 2000; n_null <- 500

datasets <- c(
  complete = "Stenella_all190_mafft_edited_v1_complete.fasta",
  coding   = "Stenella_all190_mafft_edited_v1_coding.fasta",
  CR500    = "Stenella_all190_mafft_edited_v1_CR500.fasta"
)

ids <- trimws(readLines("Satt_GOMxATL_154_IDs.txt")); ids <- ids[ids != ""]
md  <- read.csv("Satt_GOMxATL_154_strata_dates.csv", stringsAsFactors = FALSE)
stopifnot(length(ids) == 154, setequal(ids, md$id), !anyNA(md$collection_date), all(md$collection_date != ""))
region <- setNames(md$region, md$id)[ids]
date   <- setNames(md$collection_date, md$id)[ids]
cat("dates: GoM", length(unique(date[region == "GoM"])), " ATL", length(unique(date[region == "ATL"])), "\n")

summ <- list(); share <- list()
for (ds in names(datasets)) {
  cat("\n==========", ds, "==========\n")
  dna <- read.dna(datasets[[ds]], format = "fasta", as.matrix = TRUE)[ids, ]
  g   <- labelHaplotypes(sequence2gtypes(dna, strata = region, seq.names = ds), use.indels = FALSE)
  hap <- setNames(as.data.frame(g)[[ds]], as.data.frame(g)$id)[ids]
  stopifnot(!anyNA(hap))
  cat("haplotypes:", length(unique(hap)), "\n")

  # A. haplotype sharing within vs between dates (GoM pairs)
  gom <- ids[region == "GoM"]
  pr  <- t(combn(gom, 2))
  same_hap  <- hap[pr[, 1]] == hap[pr[, 2]]
  same_date <- date[pr[, 1]] == date[pr[, 2]]
  share[[ds]] <- data.frame(
    dataset = ds,
    same_date_pairs = sum(same_date), same_date_share = round(mean(same_hap[same_date]), 4),
    diff_date_pairs = sum(!same_date), diff_date_share = round(mean(same_hap[!same_date]), 4),
    fisher_p = fisher.test(table(same_date, same_hap))$p.value
  )
  print(share[[ds]])

  # B. date-thinned tests
  reps <- t(replicate(n_thin, {
    keep <- unlist(lapply(split(ids, date), function(x) if (length(x) == 1) x else sample(x, 1)))
    h <- hap[keep]; r <- region[keep]
    tab <- table(h, r)
    p_exact <- fisher.test(tab, simulate.p.value = TRUE, B = n_fisher)$p.value
    atl <- which(r == "ATL"); k <- length(atl)
    priv_obs <- sum(!(unique(h[atl]) %in% h[-atl]))
    null <- replicate(n_null, { s <- sample(length(h), k); sum(!(unique(h[s]) %in% h[-s])) })
    c(n = length(keep), n_atl = k, p_exact = p_exact, priv_atl = priv_obs,
      null_mean = mean(null), p_priv = mean(null >= priv_obs))
  }))
  summ[[ds]] <- data.frame(
    dataset = ds,
    animals_kept = median(reps[, "n"]), atl_kept = median(reps[, "n_atl"]),
    exact_p_median = round(median(reps[, "p_exact"]), 3),
    exact_p_below_0.05 = round(mean(reps[, "p_exact"] < 0.05), 3),
    atl_private_median = median(reps[, "priv_atl"]),
    null_private_mean = round(mean(reps[, "null_mean"]), 2),
    p_private_median = round(median(reps[, "p_priv"]), 3),
    p_private_below_0.05 = round(mean(reps[, "p_priv"] < 0.05), 3)
  )
  print(summ[[ds]])
}

sh <- do.call(rbind, share); rownames(sh) <- NULL
sm <- do.call(rbind, summ);  rownames(sm) <- NULL
cat("\n---- A. haplotype sharing, GoM pairs, same vs different collection date ----\n"); print(sh)
cat("\n---- B. date-thinned tests (", n_thin, " thinnings) ----\n", sep = ""); print(sm)
write.csv(sh, "Step6b_sharing_by_date.csv", row.names = FALSE)
write.csv(sm, "Step6b_date_thinned_tests.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "Step6b_sessionInfo.txt")
