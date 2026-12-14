# ngsadmix_02_Q_vs_depth_region.R  (v2, 14 Dec 2026; v1 9 Dec 2026)
# v2 change (code review 14 Dec): the region permutation p in the combined model is now a Freedman-Lane test
#   (residuals of the model without region permuted, model refitted, region t statistic compared; 9,999
#   permutations), as in ngsadmix_06 for 4g. v1 shuffled region labels with the other variables fixed, which is
#   not valid when region is correlated with them (no ATL animal is from July 2009). Nothing else changed: same
#   data, runs, model, seed, single-factor tests and figure; estimates, CIs and ordinary p-values are identical.
# Do the NGSadmix clusters of the 150 unrelated S. attenuata (autosomes) follow geography (GoM vs ATL)
# or sample properties (sequencing depth, July 2009 libraries, sex)?
# Design decided by NV (9 Dec 2026): best runs at K = 2 (rep 7) and K = 3 (rep 8), chosen from the CLUMPAK
# major cluster + highest log-likelihood; no comparison with PCAngsd PC1.
#   Per cluster (cluster labels are arbitrary, so only effect sizes and p-values matter, not direction):
#     - Spearman rho of ancestry proportion vs log autosomal depth
#     - Wilcoxon tests: July 2009 vs other animals; ATL vs GoM; female vs male
#     - combined model: ancestry ~ log(depth) + July 2009 + sex + region; region effect (ATL - GoM) with
#       95% CI, ordinary p and a Freedman-Lane permutation p (9,999 permutations; see v2 note above).
#       Depth and July 2009 overlap, so their own coefficients are not interpreted.
#   At K = 2 the two clusters are complements (Q2 = 1 - Q1), so their results mirror each other.
# Inputs in ad_dir: Satt_GOMxATL_unrel_150_K2_rep7.qopt, Satt_GOMxATL_unrel_150_K3_rep8.qopt,
#   bams_Satt_GOMxATL_unrel_150.txt (sets the row order of the .qopt files);
#   sample sheet Satt_GOMxATL_154_samples.csv (region, sex, collection_date, mean_depth_auto).
# Outputs in ad_dir: unrel150_Q_tests.csv, unrel150_Q_vs_depth.pdf

library(ggplot2)
set.seed(20261209)
NPERM <- 9999

ad_dir    <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/autosomes/ngsadmix/Satt_GOMxATL_unrel_150"
samp_file <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/SexBias/Satt_GOMxATL_154_samples.csv"
runs <- c("2" = "Satt_GOMxATL_unrel_150_K2_rep7.qopt", "3" = "Satt_GOMxATL_unrel_150_K3_rep8.qopt")

# ---- animals, in .qopt row order ----
bams <- trimws(readLines(file.path(ad_dir, "bams_Satt_GOMxATL_unrel_150.txt"), warn = FALSE))
ids  <- sub("_clipped_realigned\\.bam$", "", basename(bams[bams != ""]))
stopifnot(length(ids) == 150, !anyDuplicated(ids))
s <- read.csv(samp_file, stringsAsFactors = FALSE)
stopifnot(all(ids %in% s$id), "mean_depth_auto" %in% names(s))
s <- s[match(ids, s$id), ]
d <- data.frame(id     = ids,
                region = factor(s$region, levels = c("GoM", "ATL")),
                sex    = factor(s$sex, levels = c("F", "M")),
                jul09  = substr(s$collection_date, 1, 7) == "2009-07",
                depth  = s$mean_depth_auto)
stopifnot(!anyNA(d))
cat(sprintf("Animals: %d (GoM %d, ATL %d; F %d, M %d; July 2009 %d); autosomal depth %.1f-%.1fx (median %.1f)\n",
            nrow(d), sum(d$region == "GoM"), sum(d$region == "ATL"), sum(d$sex == "F"), sum(d$sex == "M"),
            sum(d$jul09), min(d$depth), max(d$depth), median(d$depth)))
cat(sprintf("Depth by region (median): GoM %.1fx, ATL %.1fx\n",
            median(d$depth[d$region == "GoM"]), median(d$depth[d$region == "ATL"])))

# combined-model design matrix and Freedman-Lane test of the region term (as fl_test in ngsadmix_06):
# permute residuals of the model without region, refit the full model, compare region t values
X0 <- model.matrix(~ log(depth) + jul09 + sex + region, data = d)
rc <- which(colnames(X0) == "regionATL")
XtXi_rc <- solve(crossprod(X0))[rc, rc]
t_region <- function(y) { f <- lm.fit(X0, y); s2 <- sum(f$residuals^2) / (nrow(X0) - ncol(X0))
f$coefficients[rc] / sqrt(s2 * XtXi_rc) }
fl_p <- function(q) {
  fit0 <- lm(q ~ log(depth) + jul09 + sex, data = d)
  t_obs <- t_region(q)
  null <- replicate(NPERM, t_region(fitted(fit0) + sample(resid(fit0))))
  (sum(abs(null) >= abs(t_obs)) + 1) / (NPERM + 1)
}

wil <- function(q, g) {                   # Wilcoxon p and difference in medians (second level - first)
  lv <- levels(factor(g))
  c(diff = median(q[g == lv[2]]) - median(q[g == lv[1]]),
    p    = wilcox.test(q[g == lv[2]], q[g == lv[1]], exact = FALSE)$p.value)
}

res <- list(); plotdat <- list()
for (K in names(runs)) {
  Q <- as.matrix(read.table(file.path(ad_dir, runs[[K]])))
  stopifnot(nrow(Q) == 150, ncol(Q) == as.integer(K), all(abs(rowSums(Q) - 1) < 1e-3))
  for (j in seq_len(ncol(Q))) {
    q   <- Q[, j]
    sp  <- cor.test(q, log(d$depth), method = "spearman", exact = FALSE)
    wj  <- wil(q, factor(d$jul09, levels = c(FALSE, TRUE)))
    wr  <- wil(q, d$region)
    wsx <- wil(q, d$sex)
    fit <- lm(q ~ log(depth) + jul09 + sex + region, data = d)
    ci  <- confint(fit)["regionATL", ]
    obs <- coef(fit)["regionATL"]
    res[[length(res) + 1]] <- data.frame(
      K = as.integer(K), cluster = j, mean_Q = mean(q), sd_Q = sd(q),
      rho_depth = unname(sp$estimate), p_depth = sp$p.value,
      jul09_minus_other = wj[["diff"]], p_jul09 = wj[["p"]],
      ATL_minus_GoM = wr[["diff"]], p_region = wr[["p"]],
      M_minus_F = wsx[["diff"]], p_sex = wsx[["p"]],
      model_region_ATL = unname(obs), model_CI_lo = ci[1], model_CI_hi = ci[2],
      model_p = summary(fit)$coefficients["regionATL", 4],
      model_p_FL = fl_p(q),
      model_R2 = summary(fit)$r.squared, row.names = NULL)
    plotdat[[length(plotdat) + 1]] <- data.frame(d, K = paste0("K = ", K), cluster = paste("cluster", j), Q = q)
  }
}
res <- do.call(rbind, res)
write.csv(res, file.path(ad_dir, "unrel150_Q_tests.csv"), row.names = FALSE)

cat("\nSingle-factor tests (differences are in median ancestry proportion):\n")
for (i in seq_len(nrow(res))) with(res[i, ], cat(sprintf(
  "K%d cl%d  mean Q %.3f | depth rho %6.3f (p %.2g) | July09 %+.3f (p %.2g) | ATL-GoM %+.3f (p %.2g) | M-F %+.3f (p %.2g)\n",
  K, cluster, mean_Q, rho_depth, p_depth, jul09_minus_other, p_jul09, ATL_minus_GoM, p_region, M_minus_F, p_sex)))
cat("\nCombined model, region effect (ATL - GoM, adjusted for log depth, July 2009 and sex):\n")
for (i in seq_len(nrow(res))) with(res[i, ], cat(sprintf(
  "K%d cl%d  %+.4f (95%% CI %+.4f to %+.4f) | p %.3g | Freedman-Lane p %.4f | model R2 %.3f\n",
  K, cluster, model_region_ATL, model_CI_lo, model_CI_hi, model_p, model_p_FL, model_R2)))

# ---- figure: ancestry vs depth, by region; July 2009 = triangles; 7Satt016 labelled ----
pd <- do.call(rbind, plotdat)
pd$July_2009 <- factor(ifelse(pd$jul09, "July 2009", "other dates"), levels = c("other dates", "July 2009"))
p <- ggplot(pd, aes(depth, Q, colour = region, shape = July_2009)) +
  geom_point(size = 1.8, alpha = 0.85) +
  geom_text(data = pd[pd$id == "7Satt016", ], aes(label = id), colour = "grey20", size = 2.6,
            vjust = -0.9, show.legend = FALSE) +
  scale_x_log10(breaks = c(2, 3, 5, 10, 20, 40)) +
  scale_colour_manual(values = c(GoM = "#257de0", ATL = "#f47230"), name = NULL) +
  scale_shape_manual(values = c("other dates" = 16, "July 2009" = 17), name = NULL) +
  facet_wrap(~ K + cluster, nrow = 1, labeller = label_wrap_gen(multi_line = FALSE)) +
  labs(x = "Mean autosomal depth (x, log scale)", y = "Ancestry proportion (NGSadmix Q)",
       title = "NGSadmix, 150 unrelated S. attenuata (autosomes): ancestry vs depth, region and July 2009 libraries",
       subtitle = "Best runs: K = 2 rep 7, K = 3 rep 8. Cluster labels are arbitrary; at K = 2 the two panels mirror each other.") +
  theme_bw(base_size = 9) + theme(legend.position = "bottom", panel.grid.minor = element_blank())
ggsave(file.path(ad_dir, "unrel150_Q_vs_depth.pdf"), p, width = 13, height = 4.2)
cat("\nSaved unrel150_Q_tests.csv, unrel150_Q_vs_depth.pdf\n")
