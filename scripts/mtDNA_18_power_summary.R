# mtDNA_18_power_summary.R  (v1, 2 Dec 2026)
# Summarises the power simulations from mtDNA_17_power.py (job 211433): power of the PHIst and chi2 permutation
# tests (p < 0.05) against the true PHIst of each simulated scenario, for 145 GoM + 9 / 20 / 50 ATL animals.
# Inputs (copy from /scratch2/nvollmer/analysis/mtDNA/power/ into the folder below):
#   power_<dataset>_ATL<n>.csv      one row per simulated dataset
#   truePHIst_<dataset>_ATL<n>.csv  true PHIst per scenario (from large samples, 300 + 300)
# Outputs: power_summary.csv (power per scenario), power_80pct.csv (PHIst detectable with 80% power),
#          power_curves.pdf

library(ggplot2)

dir <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/power"
setwd(dir)

sims <- do.call(rbind, lapply(list.files(pattern = "^power_.*_ATL\\d+\\.csv$"), read.csv))
true <- do.call(rbind, lapply(list.files(pattern = "^truePHIst_.*\\.csv$"), read.csv))
cat("Simulated datasets per file:\n"); print(table(sims$dataset, sims$n_ATL))
stopifnot(all(table(sims$dataset, sims$n_ATL, sims$scenario, sims$value) %in% c(0, 200)))

# true PHIst per scenario: mean over the three ATL-size tasks (each estimated it independently)
true_m <- aggregate(true_PHIst ~ dataset + scenario + value, data = true, FUN = mean)

# power = share of the 200 simulated datasets with p < 0.05
pw <- aggregate(cbind(power_PHIst = p_PHIst < 0.05, power_chi2 = p_chi2 < 0.05, mean_PHIst = PHIst, mean_pi = pi) ~
                  dataset + n_ATL + scenario + value, data = sims, FUN = mean)
pw <- merge(pw, true_m, all.x = TRUE)
pw$true_PHIst[pw$scenario == "null"] <- 0
pw <- pw[order(pw$dataset, pw$n_ATL, pw$scenario, pw$true_PHIst), ]
write.csv(pw, "power_summary.csv", row.names = FALSE)

cat("\nFalse-positive rate under the null (should be about 0.05):\n")
print(pw[pw$scenario == "null", c("dataset", "n_ATL", "power_PHIst", "power_chi2")], row.names = FALSE)

# PHIst detectable with 80% power: linear interpolation along each scenario series (sorted by true PHIst)
at80 <- function(x, y) {
  o <- order(x); x <- x[o]; y <- y[o]
  i <- which(y >= 0.8)[1]
  if (is.na(i)) return(NA)              # 80% never reached in the simulated range
  if (i == 1) return(x[1])
  x[i - 1] + (0.8 - y[i - 1]) * (x[i] - x[i - 1]) / (y[i] - y[i - 1])
}
res <- list()
for (ds in unique(pw$dataset)) for (n in unique(pw$n_ATL)) for (sc in c("migration", "split")) {
  d <- pw[pw$dataset == ds & pw$n_ATL == n & pw$scenario == sc, ]
  res[[length(res) + 1]] <- data.frame(dataset = ds, n_ATL = n, scenario = sc,
                                       PHIst_80_PHIst_test = at80(d$true_PHIst, d$power_PHIst),
                                       PHIst_80_chi2_test  = at80(d$true_PHIst, d$power_chi2))
}
res <- do.call(rbind, res)
write.csv(res, "power_80pct.csv", row.names = FALSE)
cat("\nTrue PHIst detected with 80% power (NA = not reached in the simulated range):\n")
print(res, row.names = FALSE, digits = 3)

# power curves
long <- rbind(data.frame(pw[, c("dataset", "n_ATL", "scenario", "true_PHIst")], test = "PHIst", power = pw$power_PHIst),
              data.frame(pw[, c("dataset", "n_ATL", "scenario", "true_PHIst")], test = "chi-square", power = pw$power_chi2))
long <- long[long$scenario != "null", ]
long$n_ATL <- factor(long$n_ATL, levels = c(9, 20, 50), labels = c("9 ATL (real)", "20 ATL", "50 ATL"))
long$dataset <- factor(long$dataset, levels = c("complete", "CR500"), labels = c("Complete mitogenome", "Control region (500 bp)"))
long$scenario <- factor(long$scenario, levels = c("migration", "split"),
                        labels = c("migration (long-standing)", "recent split, no gene flow"))
p <- ggplot(long, aes(true_PHIst, power, colour = n_ATL, shape = n_ATL)) +
  geom_hline(yintercept = 0.05, linetype = "dotted", colour = "grey50") +     # nominal false-positive rate
  geom_hline(yintercept = 0.8, linetype = "dashed", colour = "grey50") +      # 80% power
  geom_line(aes(group = interaction(n_ATL, scenario), linetype = scenario), linewidth = 0.6) +
  geom_point(size = 2) +
  scale_colour_manual(values = c("#257de0", "#f47230", "#00b894"), name = NULL) +
  scale_shape_manual(values = c(16, 17, 15), name = NULL) +
  scale_linetype_manual(values = c("solid", "longdash"), name = NULL) +
  scale_x_continuous(trans = "sqrt", breaks = c(0, 0.02, 0.05, 0.1, 0.2, 0.4, 0.6)) +
  facet_grid(test ~ dataset) +
  labs(x = expression("True " * Phi[ST] * " of the simulated scenario (square-root scale)"),
       y = "Power (share of simulations with p < 0.05)",
       title = "Power to detect Gulf of Mexico vs Atlantic differentiation (145 GoM animals)") +
  theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")
ggsave("power_curves.pdf", p, width = 9, height = 7)
cat("\nSaved power_summary.csv, power_80pct.csv, power_curves.pdf\n")
