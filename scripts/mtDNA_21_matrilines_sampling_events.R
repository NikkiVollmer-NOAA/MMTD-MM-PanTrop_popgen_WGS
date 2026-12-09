# mtDNA_21_matrilines_sampling_events.R  (v4, 9 Dec 2026)
# v4: depth = autosomal mean depth (mean_depth_auto; the old mean_depth was X depth, understating males);
#   added "rab adjusted for depth" (residuals of rab ~ log depth a + log depth b), because per-animal rab rises with depth (rho 0.69).
# v3: figure fixed. In v2 all measures in a row shared one y-axis, so measures in small units (KING, rab, haplotype
#   sharing) showed no visible bars next to mtDNA differences (tens of sites). Now each result is plotted as a
#   standardised effect, (observed - random mean) / SD of the permutation null, signed so that positive = more
#   similar on the same day, on one common axis. The raw mean of mtDNA differences is labelled as not robust
#   (dominated by the divergent lineages D and P). Statistics and p-values are unchanged from v2.
# v2 (after NV's v1 run): (1) the mean number of mtDNA differences was dominated by the divergent lineages
#   (D/P carriers differ from everyone by ~140-180 sites; e.g. the D-lineage female 8Satt095 sampled with three other
#   females on 2009-07-13 inflated the female-female mean). Added rank-based differences (each pair's difference
#   replaced by its rank among all GoM pairs) and the raw differences without D and P carriers.
#   (2) permutations in which a sex-pair class had no same-day pair gave NA and an NA null mean (FF, without
#   July 2009); NA permutations are now dropped and the number of usable permutations is reported.
# mtDNA Step 8 (decided by NV, 3 Dec 2026): matrilines within sampling events, as a short extension of 3.4.
# Sampling event = collection date (NV, as in 3.4). Gulf of Mexico animals only (145; the ATL animals were sampled
# singly, no shared dates with GoM).
#
# Questions
#   1. Which sampling events contain animals of the same maternal lineage (identical complete mitogenome)?
#   2. Are animals sampled on the same day more similar in mtDNA than expected if dates were random?
#      (permutation of dates among animals, group sizes kept; 10,000 permutations)
#   3. Does that differ by sex pair (female-female, female-male, male-male)?  Female philopatric groups would
#      show the strongest mtDNA similarity among same-day females.
#   4. Are same-day animals more related in the nuclear genome? KING-robust (main) and rab (check), autosomes only
#      (ngsRelate, 154-animal run). Low-depth July 2009 libraries inflate KING (1.5), and many of them were sampled
#      on the same days, so KING is also shown (a) adjusted for depth and (b) without the July 2009 dates.
#
# Inputs (all in `dir`):
#   Stenella_all190_mafft_edited_v1_complete.fasta   (from the strataG folder)
#   Satt_GOMxATL_154_samples.csv                     (one row per animal: date, sex, position, depth, lineage)
#   ngsrelate_autosomes_Satt_GOMxATL_154             (ngsRelate output, autosomes, 154 animals)
# Outputs: events_table.csv, permutation_tests.csv, sampling_events_tests.pdf

library(ape)
library(ggplot2)
set.seed(20261203)
NPERM <- 10000

dir <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/SamplingEvents"
setwd(dir)

# ---- data ----
s <- read.csv("Satt_GOMxATL_154_samples.csv", stringsAsFactors = FALSE)
g <- s[s$region == "GoM", ]
stopifnot(nrow(g) == 145)
cat("GoM animals:", nrow(g), "| females", sum(g$sex == "F"), "| males", sum(g$sex == "M"), "\n")

dna <- read.dna("Stenella_all190_mafft_edited_v1_complete.fasta", format = "fasta", as.matrix = TRUE)
dna <- dna[g$id, ]
ch  <- toupper(as.character(dna))
ok  <- apply(ch, 2, function(v) all(v %in% c("A", "C", "G", "T")))
ch  <- ch[, ok]
cat("Complete mitogenome:", sum(ok), "gap-free columns\n")
hap <- apply(ch, 1, paste, collapse = "")
g$hap <- match(hap, unique(hap))
cat("Haplotypes among the 145 GoM animals:", length(unique(g$hap)), "\n")
# number of differences between every pair of animals
D_mt <- as.matrix(dist.dna(as.DNAbin(ch), model = "N", pairwise.deletion = FALSE))[g$id, g$id]
# rank-based differences (robust to the few very divergent lineages): rank of each pair among all GoM pairs
R_mt <- D_mt; R_mt[upper.tri(R_mt)] <- rank(D_mt[upper.tri(D_mt)]); R_mt[lower.tri(R_mt)] <- t(R_mt)[lower.tri(R_mt)]
# raw differences without carriers of the divergent lineages D and P
divergent <- g$mt_lineage %in% c("D", "P")
cat("D/P carriers among GoM animals:", paste(g$id[divergent], collapse = ", "), "\n")
D_mt_AA <- D_mt; D_mt_AA[divergent, ] <- NA; D_mt_AA[, divergent] <- NA
SHARE <- outer(g$hap, g$hap, "==") * 1

nr <- read.table("ngsrelate_autosomes_Satt_GOMxATL_154", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
nr <- nr[nr$ida %in% g$id & nr$idb %in% g$id, ]
stopifnot(nrow(nr) == choose(145, 2))
pairmat <- function(v) {
  M <- matrix(NA_real_, nrow(g), nrow(g), dimnames = list(g$id, g$id))
  M[cbind(nr$ida, nr$idb)] <- v; M[cbind(nr$idb, nr$ida)] <- v; M
}
KING <- pairmat(nr$KING); RAB <- pairmat(nr$rab)
# KING adjusted for depth: residuals of KING ~ log(depth a) + log(depth b) (symmetric: sum of the two logs)
dep <- setNames(g$mean_depth_auto, g$id); stopifnot(!anyNA(dep))
fit <- lm(nr$KING ~ I(log(dep[nr$ida]) + log(dep[nr$idb])))
cat(sprintf("KING vs pair depth: slope %.4f per log-unit, R2 = %.3f\n", coef(fit)[2], summary(fit)$r.squared))
KING_adj <- pairmat(resid(fit))
fit_r <- lm(nr$rab ~ I(log(dep[nr$ida]) + log(dep[nr$idb])))
cat(sprintf("rab vs pair depth: slope %.4f per log-unit, R2 = %.3f\n", coef(fit_r)[2], summary(fit_r)$r.squared))
RAB_adj <- pairmat(resid(fit_r))

# ---- 1. events table ----
ev <- split(g, g$collection_date)
ev <- ev[sapply(ev, nrow) > 1]
tab <- do.call(rbind, lapply(names(ev), function(d) {
  x <- ev[[d]]
  sh <- as.vector(tapply(x$id, x$hap, function(v) if (length(v) > 1) paste(v, collapse = "+") else NA))
  sh <- sh[!is.na(sh)]
  data.frame(date = d, n = nrow(x), females = sum(x$sex == "F"), males = sum(x$sex == "M"),
             haplotypes = length(unique(x$hap)), lineages = paste(sort(unique(x$mt_lineage)), collapse = ","),
             shared_haplotype_groups = paste(sh, collapse = "; "),
             animals = paste(paste0(x$id, " (", x$sex, ")"), collapse = ", "))
}))
tab <- tab[order(-tab$n, tab$date), ]
write.csv(tab, "events_table.csv", row.names = FALSE)
cat("\nSampling events with > 1 GoM animal:", nrow(tab), "(", sum(tab$n), "animals )\n")
cat("Events containing at least one shared complete-mitogenome haplotype:", sum(tab$shared_haplotype_groups != ""), "\n")
print(tab[tab$shared_haplotype_groups != "", c("date", "n", "females", "males", "haplotypes", "shared_haplotype_groups")],
      row.names = FALSE)

# ---- 2-4. permutation tests ----
up <- upper.tri(D_mt)
sexpair <- outer(g$sex, g$sex, function(a, b) ifelse(a == b, paste0(a, a), "FM"))
july09 <- substr(g$collection_date, 1, 7) == "2009-07"
cat("\nJuly 2009 animals:", sum(july09), "\n")

perm_test <- function(M, cat_mask, keep = rep(TRUE, nrow(g)), lower_is_similar) {
  # statistic: mean of M over same-date pairs within cat_mask; permutation: dates shuffled among kept animals
  dates <- g$collection_date
  stat <- function(dt) {
    same <- outer(dt, dt, "==") & up & cat_mask & outer(keep, keep, "&") & !is.na(M)
    if (!any(same)) return(NA_real_)
    mean(M[same])
  }
  obs <- stat(dates)
  idx <- which(keep)
  null <- replicate(NPERM, { d2 <- dates; d2[idx] <- sample(dates[idx]); stat(d2) })
  null <- null[!is.na(null)]                       # permutations with no same-day pair in this class
  nv <- length(null)
  p <- if (lower_is_similar) (sum(null <= obs) + 1) / (nv + 1) else (sum(null >= obs) + 1) / (nv + 1)
  n_pairs <- sum(outer(dates, dates, "==") & up & cat_mask & outer(keep, keep, "&") & !is.na(M))
  c(observed = obs, null_mean = mean(null), null_sd = sd(null), p = p, same_day_pairs = n_pairs, usable_perms = nv)
}

measures <- list(
  "mtDNA differences, raw mean (not robust)" = list(M = D_mt, lower = TRUE),
  "mtDNA differences, ranks"     = list(M = R_mt, lower = TRUE),
  "mtDNA differences, no D/P"    = list(M = D_mt_AA, lower = TRUE),
  "mtDNA identical haplotype"    = list(M = SHARE, lower = FALSE),
  "KING (nuclear, main)"         = list(M = KING, lower = FALSE),
  "KING adjusted for depth"      = list(M = KING_adj, lower = FALSE),
  "rab (nuclear, check)"         = list(M = RAB, lower = FALSE),
  "rab adjusted for depth"       = list(M = RAB_adj, lower = FALSE))

cats <- list(all = matrix(TRUE, nrow(g), nrow(g)), FF = sexpair == "FF", FM = sexpair == "FM", MM = sexpair == "MM")
res <- list()
for (subset in c("all dates", "without July 2009")) {
  keep <- if (subset == "all dates") rep(TRUE, nrow(g)) else !july09
  for (m in names(measures)) for (cn in names(cats)) {
    r <- perm_test(measures[[m]]$M, cats[[cn]], keep, measures[[m]]$lower)
    res[[length(res) + 1]] <- data.frame(animals = subset, measure = m, sex_pair = cn, t(r))
    cat(sprintf("%-18s %-30s %-3s same-day pairs %4d: observed %.4f vs random %.4f, p = %.4f%s\n",
                subset, m, cn, r["same_day_pairs"], r["observed"], r["null_mean"], r["p"],
                if (r["usable_perms"] < NPERM) sprintf(" (%d usable permutations)", r["usable_perms"]) else ""))
  }
}
res <- do.call(rbind, res)
write.csv(res, "permutation_tests.csv", row.names = FALSE)

# ---- figure: standardised effect, one common axis ----
res$z <- (res$observed - res$null_mean) / res$null_sd
res$z <- ifelse(grepl("differences", res$measure), -res$z, res$z)        # positive = more similar on the same day
res$sig <- ifelse(res$p < 0.05, "p < 0.05", "n.s.")
res$measure <- factor(res$measure, levels = names(measures))
res$sex_pair <- factor(res$sex_pair, levels = c("all", "FF", "FM", "MM"))
p <- ggplot(res, aes(sex_pair, z, fill = sig)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_hline(yintercept = 1.645, colour = "grey70", linetype = "dashed") +
  geom_col(width = 0.6) +
  facet_grid(animals ~ measure, labeller = labeller(measure = label_wrap_gen(18))) +
  scale_fill_manual(values = c("p < 0.05" = "#257de0", "n.s." = "#c9c9c9"), name = NULL) +
  labs(x = "Pairs sampled on the same day (all, female-female, female-male, male-male)",
       y = "Same-day similarity vs random dates\n(standardised: (observed - random mean) / SD; > 0 = more similar)",
       title = "Gulf of Mexico: animals sampled on the same day vs random dates (10,000 permutations)",
       subtitle = "Dashed line: about one-tailed p = 0.05 if the null were normal; bar colour uses the permutation p-value") +
  theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), legend.position = "bottom",
                                  strip.text = element_text(size = 7.5))
ggsave("sampling_events_tests.pdf", p, width = 17, height = 5.5)
cat("\nSaved events_table.csv, permutation_tests.csv, sampling_events_tests.pdf\n")
