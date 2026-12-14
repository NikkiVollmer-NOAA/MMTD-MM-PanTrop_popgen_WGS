# ngsadmix_05b_Q_vs_repeat_enrichment_rmask.R  (v1, 14 Dec 2026)
# Does NGSadmix ancestry still follow library repeat enrichment (Y_Ratio, females) after repeat masking?
# Same test as ngsadmix_05 (record 4i), run on the repeat-masked NGSadmix runs of the unrelated 150 (record 4j,
# job 219580). Design decided by NV (14 Dec 2026):
#   - same model as 05: females only; ancestry ~ log(depth) + July 2009 + log(Y_Ratio); Y_Ratio effect with 95% CI,
#     ordinary p, Freedman-Lane permutation p (9,999 permutations, t statistic, seed 20261211); R2 with/without Y_Ratio;
#     Spearman rho with Y_Ratio without the July 2009 animals;
#   - runs: best masked K = 2 and K = 3 run by log-likelihood (record 4j: rep 8 for both);
#   - cluster: in each run, the cluster with the highest mean ancestry among the July 2009 animals (labels arbitrary).
# Reading: Y_Ratio effect gone after masking -> repeat signal removed (decision 1 towards C); still strong -> repeats
# still getting through (towards A, maximum-depth filter).
# Inputs: masked runs in autosomes/ngsadmix_rmask/Satt_GOMxATL_unrel_150/ (copied from SEDNA ngsadmix_rmask/; SAME file
#   names as the unmasked runs, so the folder is what tells them apart); BAM list and unmasked logs from
#   autosomes/ngsadmix/ (guard against mixing up the two); sample sheet; METADATA_GreenCanyon_WGS.xlsx.
# Outputs (masked folder): unrel150_rmask_Q_vs_Yratio_females.csv (masked + unmasked side by side), .pdf

library(readxl)
library(ggplot2)
set.seed(20261211)
NPERM <- 9999

wgs       <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis"
rm_dir    <- file.path(wgs, "autosomes/ngsadmix_rmask/Satt_GOMxATL_unrel_150")   # masked runs
um_dir    <- file.path(wgs, "autosomes/ngsadmix/Satt_GOMxATL_unrel_150")         # unmasked runs + BAM list
samp_file <- file.path(wgs, "mtDNA/Analyses/SexBias/Satt_GOMxATL_154_samples.csv")
meta_file <- file.path(wgs, "METADATA_GreenCanyon_WGS.xlsx")
SET <- "Satt_GOMxATL_unrel_150"

# ---- log-likelihoods of all reps; masked vs unmasked guard ----
read_likes <- function(dir, K) {
  lg <- list.files(dir, pattern = sprintf("^%s_K%d_rep[0-9]+\\.log$", SET, K), full.names = TRUE)
  if (length(lg) != 10) stop(dir, ": expected 10 K", K, " logs, found ", length(lg))
  like <- sapply(lg, function(f) as.numeric(sub("^best like=(-?[0-9.]+).*$", "\\1",
                                                grep("^best like=", readLines(f, warn = FALSE), value = TRUE)[1])))
  stopifnot(!anyNA(like))
  data.frame(rep = as.integer(sub(".*_rep([0-9]+)\\.log$", "\\1", basename(lg))), like = like, row.names = NULL)
}
best <- list()
for (K in 2:3) {
  m <- read_likes(rm_dir, K); u <- read_likes(um_dir, K)
  if (max(m$like) >= min(u$like) && min(m$like) <= max(u$like))
    stop("K", K, ": masked and unmasked log-likelihood ranges overlap - the masked folder may hold unmasked files")
  m <- m[order(-m$like), ]
  cat(sprintf("K = %d masked: best rep %d (like %.2f; next %.2f); unmasked range %.0f to %.0f\n",
              K, m$rep[1], m$like[1], m$like[2], min(u$like), max(u$like)))
  best[[as.character(K)]] <- m$rep[1]
}
if (best[["2"]] != 8 || best[["3"]] != 8) cat("NOTE: best reps differ from the record (4j: rep 8 for K = 2 and K = 3)\n")

# ---- animals in .qopt order, with sex, depth, July 2009 and Y_Ratio (as in 05) ----
bam_file <- file.path(um_dir, paste0("bams_", SET, ".txt"))
bams <- trimws(readLines(bam_file, warn = FALSE))
ids  <- sub("_clipped_realigned\\.bam$", "", basename(bams[bams != ""]))
stopifnot(length(ids) == 150)
s <- read.csv(samp_file, stringsAsFactors = FALSE)
stopifnot(all(ids %in% s$id))
s <- s[match(ids, s$id), ]
m <- read_excel(meta_file)
m_id <- sub("b$", "", trimws(as.character(m$`Lab ID #`)))
stopifnot(!anyDuplicated(m_id[m_id %in% sub("b$", "", ids)]))
d <- data.frame(id = ids, sex = s$sex, depth = s$mean_depth_auto,
                jul09 = substr(s$collection_date, 1, 7) == "2009-07",
                Y_Ratio = as.numeric(m$Y_Ratio[match(sub("b$", "", ids), m_id)]))

# ---- pick the July-type cluster in each masked run ----
resp_cols <- c()
for (K in c("3", "2")) {
  Q <- as.matrix(read.table(file.path(rm_dir, sprintf("%s_K%s_rep%d.qopt", SET, K, best[[K]]))))
  stopifnot(nrow(Q) == 150, ncol(Q) == as.integer(K), all(abs(rowSums(Q) - 1) < 1e-3))
  jm <- colMeans(Q[d$jul09, , drop = FALSE]); om <- colMeans(Q[!d$jul09, , drop = FALSE])
  j  <- which.max(jm)
  cat(sprintf("K = %s masked rep %d: mean ancestry July 2009 vs others per cluster: %s -> cluster %d\n", K, best[[K]],
              paste(sprintf("cl%d %.2f/%.2f", seq_along(jm), jm, om), collapse = ", "), j))
  nm <- paste0("rmask_K", K, "_cl", j)
  d[[nm]] <- Q[, j]; resp_cols <- c(resp_cols, nm)
}

f <- d[d$sex == "F", ]
stopifnot(!anyNA(f[, c("depth", "Y_Ratio")]), all(f$Y_Ratio > 0))
cat(sprintf("Females: %d (July 2009: %d); Y_Ratio > 15: %d\n", nrow(f), sum(f$jul09), sum(f$Y_Ratio > 15)))

# ---- models (identical to 05) ----
res <- list()
for (resp in resp_cols) {
  y    <- f[[resp]]
  fit0 <- lm(y ~ log(depth) + jul09, data = f)
  fit  <- lm(y ~ log(depth) + jul09 + log(Y_Ratio), data = f)
  obs  <- coef(fit)[["log(Y_Ratio)"]]
  X1 <- model.matrix(fit); rc <- which(colnames(X1) == "log(Y_Ratio)")
  t_of <- function(yy) { q <- lm.fit(X1, yy); r <- q$residuals; s2 <- sum(r^2) / (nrow(X1) - ncol(X1))
  q$coefficients[rc] / sqrt(s2 * solve(crossprod(X1))[rc, rc]) }
  t_obs <- t_of(y); fv <- fitted(fit0); rv <- resid(fit0)
  null <- replicate(NPERM, t_of(fv + sample(rv)))
  ci  <- confint(fit)["log(Y_Ratio)", ]
  sp_noJ <- cor.test(y[!f$jul09], log(f$Y_Ratio[!f$jul09]), method = "spearman", exact = FALSE)
  res[[resp]] <- data.frame(set = "masked", response = resp, n = nrow(f),
                            Yratio_coef = obs, CI_lo = ci[1], CI_hi = ci[2],
                            p = summary(fit)$coefficients["log(Y_Ratio)", 4],
                            p_perm = (sum(abs(null) >= abs(t_obs)) + 1) / (NPERM + 1),
                            R2_depth_july = summary(fit0)$r.squared, R2_plus_Yratio = summary(fit)$r.squared,
                            rho_Yratio_noJuly = unname(sp_noJ$estimate), p_rho_noJuly = sp_noJ$p.value, row.names = NULL)
}
res <- do.call(rbind, res)

# unmasked results from ngsadmix_05, for comparison (if the CSV is found)
uf <- list.files(file.path(wgs, "autosomes/ngsadmix"), pattern = "^unrel150_Q_vs_Yratio_females\\.csv$",
                 recursive = TRUE, full.names = TRUE)
if (length(uf) >= 1) {
  u <- read.csv(uf[1]); u <- data.frame(set = "unmasked (05)", u)
  res <- rbind(u[, names(res)], res)
} else cat("(unmasked 05 results CSV not found; masked results only)\n")
write.csv(res, file.path(rm_dir, "unrel150_rmask_Q_vs_Yratio_females.csv"), row.names = FALSE)

cat("\nAncestry ~ log(depth) + July 2009 + log(Y_Ratio), females (coefficient per log-unit of Y_Ratio):\n")
for (i in seq_len(nrow(res))) with(res[i, ], cat(sprintf(
  "%-14s %-13s log(Y_Ratio) %+.3f (95%% CI %+.3f to %+.3f) | p %.2g | Freedman-Lane p %.4f | R2 %.3f -> %.3f | without July 2009: rho %.2f (p %.2g)\n",
  set, response, Yratio_coef, CI_lo, CI_hi, p, p_perm, R2_depth_july, R2_plus_Yratio, rho_Yratio_noJuly, p_rho_noJuly)))

# ---- figure (as 05, masked runs) ----
lab <- c(sprintf("K = 3 masked (rep %d), July-type cluster", best[["3"]]),
         sprintf("K = 2 masked (rep %d), July-type cluster", best[["2"]]))
pd <- rbind(data.frame(f, response = lab[1], Q = f[[resp_cols[1]]]),
            data.frame(f, response = lab[2], Q = f[[resp_cols[2]]]))
pd$July_2009 <- factor(ifelse(pd$jul09, "July 2009", "other dates"), levels = c("other dates", "July 2009"))
p <- ggplot(pd, aes(Y_Ratio, Q, colour = depth, shape = July_2009)) +
  geom_vline(xintercept = 15, colour = "grey70", linetype = 2) +
  geom_point(size = 2) +
  geom_text(data = pd[pd$id %in% c("9456GOM", "9689GOM"), ], aes(label = id), colour = "grey20", size = 2.6,
            vjust = -0.9, show.legend = FALSE) +
  scale_x_log10() +
  scale_colour_viridis_c(trans = "log10", name = "Autosomal\ndepth (x)") +
  scale_shape_manual(values = c("other dates" = 16, "July 2009" = 17), name = NULL) +
  facet_wrap(~ response) +
  labs(x = "Y_Ratio (log scale; females; > 15 = repeat-enriched library, dashed line)", y = "Ancestry proportion",
       title = "Repeat-masked NGSadmix ancestry vs library repeat enrichment, 60 females of the unrelated 150") +
  theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank())
ggsave(file.path(rm_dir, "unrel150_rmask_Q_vs_Yratio_females.pdf"), p, width = 10, height = 4.2)
cat("\nSaved unrel150_rmask_Q_vs_Yratio_females.csv / .pdf in", rm_dir, "\n")
