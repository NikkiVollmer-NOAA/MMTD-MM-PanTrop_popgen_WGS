# ngsadmix_05_Q_vs_repeat_enrichment.R  (v1, 11 Dec 2026)
# Does repeat enrichment of a library (measured in females by Y_Ratio) explain the July 2009-type NGSadmix ancestry
# beyond sequencing depth and the July 2009 cruise? Prompted by NV's observation (11 Dec) that 9456GOM (1994, 11.1x)
# and 9689GOM (1996, 14.0x), both repeat-enriched libraries, cluster with the low-depth July 2009 libraries.
# Design decided by NV (11 Dec 2026):
#   - females only (Y_Ratio measures repeat enrichment only in females; in males the real Y dominates);
#   - responses: K = 3 cluster 1 (best run rep 8; the July 2009 cluster) and K = 2 cluster 2 (rep 7);
#   - enrichment: log(Y_Ratio), continuous;
#   - model: ancestry ~ log(depth) + July 2009 + log(Y_Ratio); Y_Ratio effect with 95% CI, ordinary p and a
#     permutation p (Freedman-Lane: residuals of the model without Y_Ratio permuted, 9,999 permutations, t statistic;
#     needed because Y_Ratio is correlated with July 2009);
#     R2 with and without log(Y_Ratio).
# Inputs: unrel_150 .qopt files and BAM list (found anywhere under ad_dir), sample sheet (sex, date, mean_depth_auto),
#   METADATA_GreenCanyon_WGS.xlsx (Y_Ratio; IDs matched with any trailing "b" removed).
# Outputs (folder of the .qopt files): unrel150_Q_vs_Yratio_females.csv, unrel150_Q_vs_Yratio_females.pdf

library(readxl)
library(ggplot2)
set.seed(20261211)
NPERM <- 9999

ad_dir    <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/autosomes/ngsadmix"
samp_file <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/SexBias/Satt_GOMxATL_154_samples.csv"
meta_file <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/METADATA_GreenCanyon_WGS.xlsx"

find1 <- function(f) { p <- list.files(ad_dir, pattern = paste0("^", f, "$"), recursive = TRUE, full.names = TRUE)
if (length(p) != 1) stop(f, ": found ", length(p), " copies"); p }
q2_file <- find1("Satt_GOMxATL_unrel_150_K2_rep7\\.qopt")
q3_file <- find1("Satt_GOMxATL_unrel_150_K3_rep8\\.qopt")
out_dir <- dirname(q3_file)

# ---- animals in .qopt order, with sex, depth, July 2009 and Y_Ratio ----
bams <- trimws(readLines(find1("bams_Satt_GOMxATL_unrel_150\\.txt"), warn = FALSE))
ids  <- sub("_clipped_realigned\\.bam$", "", basename(bams[bams != ""]))
stopifnot(length(ids) == 150)
s <- read.csv(samp_file, stringsAsFactors = FALSE)
s <- s[match(ids, s$id), ]
m <- read_excel(meta_file)
m_id <- sub("b$", "", trimws(as.character(m$`Lab ID #`)))
stopifnot(!anyDuplicated(m_id[m_id %in% sub("b$", "", ids)]))
d <- data.frame(id = ids, sex = s$sex, depth = s$mean_depth_auto,
                jul09 = substr(s$collection_date, 1, 7) == "2009-07",
                Y_Ratio = as.numeric(m$Y_Ratio[match(sub("b$", "", ids), m_id)]),
                K3_cl1 = read.table(q3_file)[, 1], K2_cl2 = read.table(q2_file)[, 2])
f <- d[d$sex == "F", ]
stopifnot(!anyNA(f[, c("depth", "Y_Ratio")]), all(f$Y_Ratio > 0))
cat(sprintf("Females: %d (July 2009: %d); Y_Ratio %.1f-%.1f (median %.1f); Y_Ratio > 15: %d (%d of them July 2009)\n",
            nrow(f), sum(f$jul09), min(f$Y_Ratio), max(f$Y_Ratio), median(f$Y_Ratio),
            sum(f$Y_Ratio > 15), sum(f$Y_Ratio > 15 & f$jul09)))
cat("Females with Y_Ratio > 15:\n")
print(f[f$Y_Ratio > 15, c("id", "depth", "jul09", "Y_Ratio", "K3_cl1", "K2_cl2")][order(-f$Y_Ratio[f$Y_Ratio > 15]), ],
      row.names = FALSE, digits = 3)

# ---- models ----
res <- list()
for (resp in c("K3_cl1", "K2_cl2")) {
  y   <- f[[resp]]
  fit0 <- lm(y ~ log(depth) + jul09, data = f)
  fit  <- lm(y ~ log(depth) + jul09 + log(Y_Ratio), data = f)
  obs <- coef(fit)[["log(Y_Ratio)"]]
  # Freedman-Lane permutation: Y_Ratio is correlated with July 2009 and depth, so the residuals of the reduced
  # model (without Y_Ratio) are permuted, not Y_Ratio itself; statistic = t value of log(Y_Ratio)
  X1 <- model.matrix(fit); rc <- which(colnames(X1) == "log(Y_Ratio)")
  t_of <- function(yy) { q <- lm.fit(X1, yy); r <- q$residuals; s2 <- sum(r^2) / (nrow(X1) - ncol(X1))
  q$coefficients[rc] / sqrt(s2 * solve(crossprod(X1))[rc, rc]) }
  t_obs <- t_of(y); fv <- fitted(fit0); rv <- resid(fit0)
  null <- replicate(NPERM, t_of(fv + sample(rv)))
  ci  <- confint(fit)["log(Y_Ratio)", ]
  sp_noJ <- cor.test(y[!f$jul09], log(f$Y_Ratio[!f$jul09]), method = "spearman", exact = FALSE)
  res[[resp]] <- data.frame(response = resp, n = nrow(f),
                            Yratio_coef = obs, CI_lo = ci[1], CI_hi = ci[2],
                            p = summary(fit)$coefficients["log(Y_Ratio)", 4], p_perm = (sum(abs(null) >= abs(t_obs)) + 1) / (NPERM + 1),
                            R2_depth_july = summary(fit0)$r.squared, R2_plus_Yratio = summary(fit)$r.squared,
                            rho_Yratio_noJuly = unname(sp_noJ$estimate), p_rho_noJuly = sp_noJ$p.value, row.names = NULL)
}
res <- do.call(rbind, res)
write.csv(res, file.path(out_dir, "unrel150_Q_vs_Yratio_females.csv"), row.names = FALSE)
cat("\nAncestry ~ log(depth) + July 2009 + log(Y_Ratio), females (coefficient = change in ancestry per log-unit of Y_Ratio):\n")
for (i in seq_len(nrow(res))) with(res[i, ], cat(sprintf(
  "%-7s log(Y_Ratio) %+.3f (95%% CI %+.3f to %+.3f) | p %.2g | permutation p %.4f | R2 %.3f -> %.3f | without July 2009: Spearman rho %.2f (p %.2g)\n",
  response, Yratio_coef, CI_lo, CI_hi, p, p_perm, R2_depth_july, R2_plus_Yratio, rho_Yratio_noJuly, p_rho_noJuly)))

# ---- figure ----
pd <- rbind(data.frame(f, response = "K = 3, cluster 1 (July 2009 cluster)", Q = f$K3_cl1),
            data.frame(f, response = "K = 2, cluster 2", Q = f$K2_cl2))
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
       title = "NGSadmix ancestry vs library repeat enrichment, 60 females of the unrelated 150") +
  theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank())
ggsave(file.path(out_dir, "unrel150_Q_vs_Yratio_females.pdf"), p, width = 10, height = 4.2)
cat("\nSaved unrel150_Q_vs_Yratio_females.csv / .pdf in", out_dir, "\n")
