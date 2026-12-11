# evaladmix_02_plots_154_158.R  (v1, 11 Dec 2026)
# evalAdmix residual plots and summary tables for the autosome NGSadmix reruns Satt_GOMxATL_154 and Satt_GOMxATL_ETP_158
# (best run of each K, K = 1-10; evalAdmix jobs 219508 and 219509).
# Same method as evaladmix_01_plots_unrel150.R (visFuns.R from the evalAdmix GitHub; one PDF per K: barplot, then residual
#   matrix; colour scale +-0.1; groups from the sample sheet in BAM-list order: GoM, GoM July 2009, ATL), plus:
#   - 158 set: a fourth group, ETP (the 4 Pacific animals);
#   - summary table also gives the mean residual within the cousin group (8Satt152/154/168/171), within the pair
#     7Satt013/014, and (158 set) within ETP and between ETP and the rest.
# Inputs (one folder per set under ngsadmix/): <set>_K{K}_rep{rep}.qopt, bams_<set>.txt,
#   evaladmix/<set>_K{K}_rep{rep}_Evaladmix_output.corres.txt; sample sheet Satt_GOMxATL_154_samples.csv.
# Outputs (<set>/evaladmix/): Admix_Analysis_<set>_K1.pdf ... _K10.pdf, evaladmix_<set>_residual_summary.csv

base      <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/autosomes/ngsadmix"
samp_file <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/SexBias/Satt_GOMxATL_154_samples.csv"

source("https://raw.githubusercontent.com/GenisGE/evalAdmix/refs/heads/master/visFuns.R")

s154    <- read.csv(samp_file, stringsAsFactors = FALSE)
pacific <- c("1Satt003", "1Satt004", "1Satt005", "1Satt006")
cousins <- c("8Satt152", "8Satt154", "8Satt168", "8Satt171")
pair    <- c("7Satt013", "7Satt014")

sets <- list(
  list(set = "Satt_GOMxATL_154",     n = 154, reps = c(2, 8, 3, 5, 5, 8, 5, 7, 9, 9)),   # K = 1..10
  list(set = "Satt_GOMxATL_ETP_158", n = 158, reps = c(6, 8, 1, 3, 3, 6, 5, 2, 2, 1))
)

mean_block <- function(r, a, b) { v <- r[a, b, drop = FALSE]; if (length(v)) mean(v, na.rm = TRUE) else NA }

for (cfg in sets) {
  d  <- file.path(base, cfg$set)
  ev <- file.path(d, "evaladmix")
  cat("\n=====", cfg$set, "\n")
  
  # ---- groups, in .qopt / evalAdmix row order ----
  bams <- trimws(readLines(file.path(d, paste0("bams_", cfg$set, ".txt")), warn = FALSE))
  ids  <- sub("_clipped_realigned\\.bam$", "", basename(bams[bams != ""]))
  stopifnot(length(ids) == cfg$n, !anyDuplicated(ids), all(ids %in% c(s154$id, pacific)))
  m <- s154[match(ids, s154$id), ]
  pop_vec <- ifelse(ids %in% pacific, "ETP",
                    ifelse(m$region == "ATL", "ATL",
                           ifelse(substr(m$collection_date, 1, 7) == "2009-07", "GoM July 2009", "GoM")))
  print(table(pop_vec))
  grp_levels <- intersect(c("GoM", "GoM July 2009", "ATL", "ETP"), unique(pop_vec))
  
  summ <- list()
  for (k in 1:10) {
    base_name <- paste0(cfg$set, "_K", k, "_rep", cfg$reps[k])
    q_file <- file.path(d, paste0(base_name, ".qopt"))
    r_file <- file.path(ev, paste0(base_name, "_Evaladmix_output.corres.txt"))
    if (!file.exists(q_file) || !file.exists(r_file)) { warning("missing file for K", k, ", skipped"); next }
    q <- read.table(q_file)
    r <- as.matrix(read.table(r_file))
    stopifnot(nrow(q) == cfg$n, ncol(q) == k, dim(r) == c(cfg$n, cfg$n))
    
    # ---- plots (as in evaladmix_01) ----
    ord <- orderInds(pop = pop_vec, q = q)
    pdf(file.path(ev, paste0("Admix_Analysis_", cfg$set, "_K", k, ".pdf")), width = 12, height = 10)
    par(mfrow = c(2, 1))
    barplot(t(q)[, ord], col = 2:(k + 1), space = 0, border = NA,
            xlab = "Individuals", ylab = paste0("Admixture proportions for K", k))
    text(sort(tapply(seq_along(pop_vec), pop_vec[ord], mean)), -0.05,
         unique(pop_vec[ord]), xpd = TRUE, cex = 0.8, srt = 90, adj = 1)
    abline(v = cumsum(sapply(unique(pop_vec[ord]), function(x) sum(pop_vec[ord] == x))), col = 1, lwd = 1.2)
    plotCorRes(cor_mat = r, pop = pop_vec, ord = ord,
               title = paste0("Evaluation of admixture proportions with K", k, " (", cfg$set, ", autosomes)"),
               max_z = 0.1, min_z = -0.1, rotatelabpop = 90, cex.lab = 0.8)
    dev.off()
    
    # ---- summary: mean residual correlation (off-diagonal pairs only) ----
    diag(r) <- NA
    row <- data.frame(K = k, rep = cfg$reps[k], overall_mean = mean(r, na.rm = TRUE), overall_mean_abs = mean(abs(r), na.rm = TRUE))
    for (a in grp_levels) row[[paste0("within_", gsub(" ", "_", a))]] <- mean_block(r, pop_vec == a, pop_vec == a)
    row$ATL_vs_GoM         <- mean_block(r, pop_vec == "ATL", pop_vec == "GoM")
    row$within_cousins     <- mean_block(r, ids %in% cousins, ids %in% cousins)
    row$within_7Satt013_014 <- mean_block(r, ids %in% pair, ids %in% pair)
    if ("ETP" %in% grp_levels) row$ETP_vs_rest <- mean_block(r, pop_vec == "ETP", pop_vec != "ETP")
    summ[[length(summ) + 1]] <- row
  }
  summ <- do.call(rbind, summ)
  write.csv(summ, file.path(ev, paste0("evaladmix_", cfg$set, "_residual_summary.csv")), row.names = FALSE)
  cat("Mean residual correlation (off-diagonal pairs) by K; near 0 = good fit, positive within a group = structure not captured:\n")
  print(summ, digits = 3, row.names = FALSE)
}
