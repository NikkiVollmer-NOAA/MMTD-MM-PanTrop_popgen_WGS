# mtDNA Step 3: Gulf of Mexico vs Atlantic, final 154 S. attenuata, three datasets
# (complete mitogenome / coding / first 500 bp of the control region; decision 4, Morin et al. 2023).
#
# Per dataset:
#   - haplotypes ignoring indels (decision 5): labelHaplotypes(use.indels = FALSE)
#   - diversity per region: n, haplotypes, haplotype diversity (h), nucleotide diversity (pi)
#   - overall differentiation with permutation p-values: PHIst and Fst (strataG overallTest)
#   - net divergence between regions: Nei's dA (strataG nucleotideDivergence)
#   - fixed differences between regions (strataG fixedDifferences, indels not counted)
#
# Distances: dist_model below is passed to ape::dist.dna for PHIst, pi and dA.
# ape drops every alignment column with a gap or ambiguity among the haplotype sequences
# (pairwise.deletion = FALSE, the default), so indels do not count as differences.
#
# Run in R on NV's PC (strataG 2.5.5 from https://zkamvar.r-universe.dev).

library(strataG)
library(ape)

setwd("G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/strataG")

dist_model <- "TN93"  # as Morin et al. 2023 (TN93 in ape::dist.dna, the closest available to their HKY/GTR model tests)
nrep       <- 10000   # permutations
set.seed(20261202)    # so the permutation p-values can be reproduced exactly

datasets <- c(
  complete = "Stenella_all190_mafft_edited_v1_complete.fasta",
  coding   = "Stenella_all190_mafft_edited_v1_coding.fasta",
  CR500    = "Stenella_all190_mafft_edited_v1_CR500.fasta"
)

# ---- animals and strata ----
ids    <- trimws(readLines("Satt_GOMxATL_154_IDs.txt"))
ids    <- ids[ids != ""]
strata <- read.csv("Satt_GOMxATL_154_strata.csv", stringsAsFactors = FALSE)
stopifnot(length(ids) == 154, !anyDuplicated(ids),
          setequal(ids, strata$id), all(strata$region %in% c("GoM", "ATL")))
region <- setNames(strata$region, strata$id)[ids]
print(table(region))

# ---- analyses ----
div_all <- list(); diff_all <- list(); dA_all <- list(); hap_check <- list(); fix_all <- list()

for (ds in names(datasets)) {
  cat("\n==========", ds, "==========\n")
  dna <- read.dna(datasets[[ds]], format = "fasta", as.matrix = TRUE)
  stopifnot(all(ids %in% rownames(dna)))
  dna <- dna[ids, ]
  cat("alignment:", nrow(dna), "sequences x", ncol(dna), "columns\n")
  
  g <- sequence2gtypes(dna, strata = region, seq.names = ds, description = ds)
  g <- labelHaplotypes(g, use.indels = FALSE)
  unassigned <- getOther(g)$haps.unassigned[[ds]]
  stopifnot(is.null(unassigned) || nrow(unassigned) == 0)   # no N's in these data, so expect none
  
  # haplotype count, to compare with mtDNA_04_datasets.py (106 / 95 / 26)
  n_haps <- length(unique(as.data.frame(g)[[ds]]))
  hap_check[[ds]] <- data.frame(dataset = ds, haplotypes_strataG = n_haps)
  cat("haplotypes (strataG, indels ignored):", n_haps, "\n")
  
  # diversity per region and overall
  smry_st  <- summarizeLoci(g, by.strata = TRUE)
  smry_all <- summarizeLoci(g)
  nd <- nucleotideDivergence(g, model = dist_model)
  pi_st  <- setNames(nd$within$mean, nd$within$stratum)
  g_one  <- sequence2gtypes(dna, strata = setNames(rep("all", length(ids)), ids),
                            seq.names = ds, description = ds)
  g_one  <- labelHaplotypes(g_one, use.indels = FALSE)
  pi_all <- nucleotideDivergence(g_one, model = dist_model)$within$mean
  div_all[[ds]] <- data.frame(
    dataset = ds,
    region  = c(as.character(smry_st$stratum), "all"),
    n       = c(smry_st$num.genotyped, smry_all$num.genotyped),
    haplotypes = c(smry_st$num.haplotypes, smry_all$num.haplotypes),
    h       = c(smry_st$haplotypic.diversity, smry_all$haplotypic.diversity),
    pi      = c(pi_st[as.character(smry_st$stratum)], pi_all)
  )
  
  # differentiation (permutation test)
  ot  <- overallTest(g, nrep = nrep, model = dist_model, quietly = TRUE)
  res <- as.data.frame(ot$result)
  res$statistic <- rownames(res)
  diff_all[[ds]] <- data.frame(dataset = ds, res[res$statistic %in% c("PHIst", "Fst", "CHIsq"), ],
                               row.names = NULL)
  
  # net divergence
  dA_all[[ds]] <- data.frame(dataset = ds, nd$between[, c("strata.1", "strata.2", "dA", "mean")],
                             row.names = NULL)
  
  # fixed differences (sites where the two regions share no base), indels not counted
  fd <- fixedDifferences(g, count.indels = FALSE)
  fix_all[[ds]] <- data.frame(dataset = ds, fd$num.fixed, row.names = NULL)
}

div  <- do.call(rbind, div_all);  rownames(div)  <- NULL
dfr  <- do.call(rbind, diff_all); rownames(dfr)  <- NULL
dA   <- do.call(rbind, dA_all);   rownames(dA)   <- NULL
hapc <- do.call(rbind, hap_check)
fixd <- do.call(rbind, fix_all);  rownames(fixd) <- NULL

cat("\n---- haplotype counts (should be complete 106, coding 95, CR500 26) ----\n"); print(hapc)
cat("\n---- diversity ----\n");        print(div, digits = 4)
cat("\n---- differentiation (", nrep, " permutations, model = ", dist_model, ") ----\n", sep = ""); print(dfr, digits = 4)
cat("\n---- net divergence dA (mean = mean between-region distance) ----\n"); print(dA, digits = 4)
cat("\n---- fixed differences ----\n"); print(fixd)

write.csv(div, "Step3_diversity_by_region.csv",  row.names = FALSE)
write.csv(dfr, "Step3_differentiation.csv",      row.names = FALSE)
write.csv(dA,  "Step3_dA.csv",                   row.names = FALSE)
write.csv(fixd, "Step3_fixed_differences.csv",   row.names = FALSE)
writeLines(capture.output(sessionInfo()), "Step3_sessionInfo.txt")
cat("\nstrataG version:", as.character(packageVersion("strataG")),
    " ape version:", as.character(packageVersion("ape")), "\n")