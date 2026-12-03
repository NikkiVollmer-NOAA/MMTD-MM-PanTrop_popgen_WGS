# mtDNA_19_power_observed_PHIst.R  (v1, 3 Dec 2026)
# Question (NV, 3 Dec): can the observed PHIst (~0) itself rule out given levels of differentiation?
# For each simulated scenario (mtDNA_17_power.py v4, job 212201; 145 GoM + 9 ATL, the real sample sizes), what share
# of the 200 simulated datasets gave a PHIst estimate as low as or lower than the observed one?
#   - If that share is below 5%, a dataset like ours would almost never come from that scenario: that level of
#     differentiation is ruled out by the observed PHIst (one-sided, alpha = 0.05).
#   - If it is 5% or more, the observed PHIst is consistent with that scenario.
# Observed PHIst (strataG, Step 3.2): complete -0.0328, CR500 -0.0507.
# Inputs: power_<dataset>_ATL9.csv and power_summary.csv in the Power folder. Outputs: observed_PHIst_check.csv, .pdf

library(ggplot2)

dir <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/power"
setwd(dir)

obs  <- c(complete = -0.0328, CR500 = -0.0507)
sims <- do.call(rbind, lapply(c("power_complete_ATL9.csv", "power_CR500_ATL9.csv"), read.csv))
stopifnot(all(sims$n_ATL == 9), !anyNA(sims$PHIst))
truth <- unique(read.csv("power_summary.csv")[, c("dataset", "scenario", "value", "true_PHIst")])

sims$as_low <- sims$PHIst <= obs[sims$dataset]
res <- aggregate(cbind(share_as_low = as_low, mean_estimate = PHIst) ~ dataset + scenario + value, data = sims, FUN = mean)
res$n <- aggregate(PHIst ~ dataset + scenario + value, data = sims, FUN = length)$PHIst
res <- merge(res, truth, all.x = TRUE)
res$true_PHIst[res$scenario == "null"] <- 0
res$observed_PHIst <- obs[res$dataset]
res$verdict <- ifelse(res$share_as_low < 0.05, "ruled out", "consistent")
res <- res[order(res$dataset, res$scenario != "null", res$scenario, res$true_PHIst), ]
write.csv(res, "observed_PHIst_check.csv", row.names = FALSE)

cat("Share of simulated datasets (145 GoM + 9 ATL) with a PHIst estimate as low as the observed one\n")
cat("(< 0.05 = that level of differentiation is ruled out by the observed PHIst)\n\n")
for (ds in names(obs)) {
  cat("====", ds, "- observed PHIst", obs[[ds]], "\n")
  d <- res[res$dataset == ds, c("scenario", "value", "true_PHIst", "mean_estimate", "share_as_low", "verdict")]
  names(d)[2] <- "Nm_or_T/N"
  print(d, row.names = FALSE, digits = 3)
  for (sc in c("migration", "split")) {
    x <- d[d$scenario == sc, ]
    lo <- x[x$verdict == "ruled out", ]
    cat(sprintf("  %s: lowest true PHIst ruled out = %s\n", sc,
                if (nrow(lo)) format(min(lo$true_PHIst), digits = 3) else "none in the simulated range"))
  }
  cat("\n")
}

p <- ggplot(res[res$scenario != "null", ], aes(true_PHIst, share_as_low, colour = scenario, shape = scenario)) +
  geom_hline(yintercept = 0.05, linetype = "dashed", colour = "grey50") +
  geom_line() + geom_point(size = 2) +
  scale_colour_manual(values = c(migration = "#257de0", split = "#f47230"), name = NULL,
                      labels = c("migration (long-standing)", "recent split, no gene flow")) +
  scale_shape_manual(values = c(migration = 16, split = 17), name = NULL,
                     labels = c("migration (long-standing)", "recent split, no gene flow")) +
  scale_x_continuous(trans = "sqrt", breaks = c(0, 0.02, 0.05, 0.1, 0.2, 0.4)) +
  facet_wrap(~ dataset, labeller = as_labeller(c(complete = "Complete mitogenome (observed -0.033)",
                                                 CR500 = "Control region, 500 bp (observed -0.051)"))) +
  labs(x = expression("True " * Phi[ST] * " of the simulated scenario (square-root scale)"),
       y = expression("Share of simulations with " * Phi[ST] * " estimate" <= "observed"),
       title = "Is the observed PHIst consistent with each level of differentiation? (145 GoM + 9 ATL)",
       subtitle = "Below the dashed line (5%): that level is ruled out by the observed PHIst") +
  theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
ggsave("observed_PHIst_check.pdf", p, width = 9, height = 4.8)
cat("Saved observed_PHIst_check.csv and observed_PHIst_check.pdf\n")
