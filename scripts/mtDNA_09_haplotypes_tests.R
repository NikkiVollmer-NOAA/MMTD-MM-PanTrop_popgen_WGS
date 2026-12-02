# mtDNA Step 6 (remaining): Gulf of Mexico vs Atlantic haplotype tests, final 154, three datasets.
# Haplotypes as in Step 3: strataG labelHaplotypes(use.indels = FALSE) (decision 5, Morin et al. 2023).
#
#   1. Exact test of haplotype-frequency differentiation: Monte Carlo Fisher's exact test on the
#      haplotype x region table (the test of Raymond & Rousset 1995, as in Arlequin, estimated by simulation).
#   2. Rarefied haplotype richness: expected number of haplotypes in a sample of n = 9 (the ATL size)
#      drawn from the GoM (Hurlbert 1971), compared with the 9 ATL animals.
#   3. Private haplotypes: haplotypes found in only one region. Because ATL is small and most haplotypes
#      are rare, the count is compared with a null: draw 9 of the 154 animals at random (ignoring region)
#      and count how many of their haplotypes are absent from the other 145. If the ATL count sits inside
#      that null distribution, ATL's "private" haplotypes are what sampling alone produces.
#
# Run in R on NV's PC, same folder and inputs as mtDNA_05_GoM_vs_ATL_strataG.R.

library(strataG)
library(ape)

setwd("G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/strataG")

nsim <- 100000
set.seed(20261202)

datasets <- c(
  complete = "Stenella_all190_mafft_edited_v1_complete.fasta",
  coding   = "Stenella_all190_mafft_edited_v1_coding.fasta",
  CR500    = "Stenella_all190_mafft_edited_v1_CR500.fasta"
)

ids    <- trimws(readLines("Satt_GOMxATL_154_IDs.txt")); ids <- ids[ids != ""]
strata <- read.csv("Satt_GOMxATL_154_strata.csv", stringsAsFactors = FALSE)
stopifnot(length(ids) == 154, setequal(ids, strata$id))
region <- setNames(strata$region, strata$id)[ids]
n_atl  <- sum(region == "ATL")   # 9

# expected number of haplotypes in a random subsample of size k (Hurlbert 1971)
rarefy_haps <- function(counts, k) {
  N <- sum(counts)
  sum(1 - exp(lchoose(N - counts, k) - lchoose(N, k)))
}

res <- list()
for (ds in names(datasets)) {
  cat("\n==========", ds, "==========\n")
  dna <- read.dna(datasets[[ds]], format = "fasta", as.matrix = TRUE)[ids, ]
  g   <- labelHaplotypes(sequence2gtypes(dna, strata = region, seq.names = ds), use.indels = FALSE)
  hap <- setNames(as.data.frame(g)[[ds]], as.data.frame(g)$id)[ids]
  stopifnot(!anyNA(hap))
  
  tab <- table(hap, region[names(hap)])
  cat("haplotypes:", nrow(tab), " (check: complete 106, coding 95, CR500 26)\n")
  
  # 1. exact test (Monte Carlo)
  ft <- fisher.test(tab, simulate.p.value = TRUE, B = nsim)
  
  # 2. rarefaction
  gom_counts <- tab[tab[, "GoM"] > 0, "GoM"]
  rare_gom   <- rarefy_haps(gom_counts, n_atl)
  obs_atl    <- sum(tab[, "ATL"] > 0)
  
  # 3. private haplotypes, observed and null
  priv_atl <- sum(tab[, "ATL"] > 0 & tab[, "GoM"] == 0)
  priv_gom <- sum(tab[, "GoM"] > 0 & tab[, "ATL"] == 0)
  shared   <- sum(tab[, "ATL"] > 0 & tab[, "GoM"] > 0)
  null_priv <- replicate(nsim / 10, {
    s <- sample(length(hap), n_atl)
    sum(!(unique(hap[s]) %in% hap[-s]))
  })
  p_priv <- mean(null_priv >= priv_atl)
  
  res[[ds]] <- data.frame(
    dataset = ds,
    haplotypes = nrow(tab),
    exact_test_p = ft$p.value,
    ATL_haplotypes_n9 = obs_atl,
    GoM_rarefied_n9 = round(rare_gom, 2),
    private_ATL = priv_atl, private_GoM = priv_gom, shared = shared,
    null_private_mean = round(mean(null_priv), 2),
    null_private_95pct = paste(quantile(null_priv, c(0.025, 0.975)), collapse = "-"),
    p_private_ATL = p_priv
  )
  print(res[[ds]])
}

out <- do.call(rbind, res); rownames(out) <- NULL
cat("\n---- summary (", nsim, " simulations for the exact test; ", nsim / 10,
    " resamples for the private-haplotype null) ----\n", sep = "")
print(out)
write.csv(out, "Step6_haplotype_tests.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "Step6_sessionInfo.txt")
