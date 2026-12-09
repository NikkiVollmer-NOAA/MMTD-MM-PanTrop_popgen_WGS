# evaladmix_01_plots_unrel150.R  (v1, 9 Dec 2026)
# evalAdmix residual plots for the autosome NGSadmix rerun, Satt_GOMxATL_unrel_150 (best run of each K).
# Adapted from the All Samples evalAdmix plotting code in Satt_WGS_Analysis_Quarto.qmd. Unchanged: visFuns.R from the
# evalAdmix GitHub, one PDF per K (barplot above, residual correlation matrix below), colour scale +-0.1.
# Changes (decided by NV, 9 Dec 2026):
#   - groups come from the sample sheet in BAM-list order (no population file): GoM, GoM July 2009, ATL;
#   - a summary table per K: mean residual correlation within each group, between groups and overall.
# Inputs: ad_dir/<run>.qopt, ad_dir/evaladmix/<run>_Evaladmix_output.corres.txt, ad_dir/bams_Satt_GOMxATL_unrel_150.txt,
#   sample sheet Satt_GOMxATL_154_samples.csv
# Outputs (ad_dir/evaladmix): Admix_Analysis_unrel150_K1.pdf ... _K10.pdf, evaladmix_unrel150_residual_summary.csv

ad_dir    <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/autosomes/ngsadmix"
ev_dir    <- file.path(ad_dir, "evaladmix")
samp_file <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/SexBias/Satt_GOMxATL_154_samples.csv"

source("https://raw.githubusercontent.com/GenisGE/evalAdmix/refs/heads/master/visFuns.R")

# best run of each K (CLUMPAK major cluster + highest log-likelihood; K9/K10: highest log-likelihood overall)
k_replicates <- c(K1 = 2, K2 = 7, K3 = 8, K4 = 2, K5 = 10, K6 = 9, K7 = 9, K8 = 3, K9 = 8, K10 = 2)

# ---- groups, in .qopt / evalAdmix row order ----
bams <- trimws(readLines(file.path(ad_dir, "bams_Satt_GOMxATL_unrel_150.txt"), warn = FALSE))
ids  <- sub("_clipped_realigned\\.bam$", "", basename(bams[bams != ""]))
stopifnot(length(ids) == 150, !anyDuplicated(ids))
s <- read.csv(samp_file, stringsAsFactors = FALSE)
stopifnot(all(ids %in% s$id))
s <- s[match(ids, s$id), ]
pop_vec <- ifelse(s$region == "ATL", "ATL",
                  ifelse(substr(s$collection_date, 1, 7) == "2009-07", "GoM July 2009", "GoM"))
print(table(pop_vec))
grp_levels <- c("GoM", "GoM July 2009", "ATL")

summ <- list()
for (k_name in names(k_replicates)) {
  k_num   <- as.integer(sub("K", "", k_name))
  rep_num <- k_replicates[[k_name]]
  base    <- paste0("Satt_GOMxATL_unrel_150_", k_name, "_rep", rep_num)
  q_file  <- file.path(ad_dir, paste0(base, ".qopt"))
  r_file  <- file.path(ev_dir, paste0(base, "_Evaladmix_output.corres.txt"))
  if (!file.exists(q_file) || !file.exists(r_file)) { warning("missing file for ", k_name, ", skipped"); next }
  
  q <- read.table(q_file)
  r <- as.matrix(read.table(r_file))
  stopifnot(nrow(q) == 150, ncol(q) == k_num, dim(r) == c(150, 150))
  
  # ---- plots (as in the original code) ----
  ord <- orderInds(pop = pop_vec, q = q)
  pdf(file.path(ev_dir, paste0("Admix_Analysis_unrel150_", k_name, ".pdf")), width = 12, height = 10)
  par(mfrow = c(2, 1))
  barplot(t(q)[, ord], col = 2:(k_num + 1), space = 0, border = NA,
          xlab = "Individuals", ylab = paste("Admixture proportions for", k_name))
  text(sort(tapply(seq_along(pop_vec), pop_vec[ord], mean)), -0.05,
       unique(pop_vec[ord]), xpd = TRUE, cex = 0.8, srt = 90, adj = 1)
  abline(v = cumsum(sapply(unique(pop_vec[ord]), function(x) sum(pop_vec[ord] == x))), col = 1, lwd = 1.2)
  plotCorRes(cor_mat = r, pop = pop_vec, ord = ord,
             title = paste("Evaluation of admixture proportions with", k_name, "(150 unrelated S. attenuata, autosomes)"),
             max_z = 0.1, min_z = -0.1, rotatelabpop = 90, cex.lab = 0.8)
  dev.off()
  
  # ---- summary: mean residual correlation within and between groups (off-diagonal pairs only) ----
  diag(r) <- NA
  row <- data.frame(K = k_num, rep = rep_num, overall_mean = mean(r, na.rm = TRUE),
                    overall_mean_abs = mean(abs(r), na.rm = TRUE))
  for (a in grp_levels) row[[paste0("within_", gsub(" ", "_", a))]] <- mean(r[pop_vec == a, pop_vec == a], na.rm = TRUE)
  row$ATL_vs_GoM        <- mean(r[pop_vec == "ATL", pop_vec == "GoM"], na.rm = TRUE)
  row$July09_vs_GoM     <- mean(r[pop_vec == "GoM July 2009", pop_vec == "GoM"], na.rm = TRUE)
  summ[[length(summ) + 1]] <- row
  cat("Saved", paste0("Admix_Analysis_unrel150_", k_name, ".pdf"), "\n")
}
summ <- do.call(rbind, summ)
write.csv(summ, file.path(ev_dir, "evaladmix_unrel150_residual_summary.csv"), row.names = FALSE)
cat("\nMean residual correlation (off-diagonal pairs) by K. Good fit = values near 0; a positive within-group\n",
    "value = individuals in that group remain correlated after the model, i.e. structure not captured.\n", sep = "")
print(summ, digits = 3, row.names = FALSE)
