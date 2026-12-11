# ngsadmix_06_pacific_fraction_checks.R  (v1, 11 Dec 2026)
# Follow-up checks on the ATL shift toward the Pacific cluster (reruns record, log 4g), 158-set NGSadmix K = 2, best run rep 8,
# 154 GoM + ATL animals.
# Part 1 (record correction): the 4g region tests redone with a Freedman-Lane permutation (residuals of the model without
#   region permuted; t statistic; 9,999 permutations). The 4g version shuffled region labels with the other variables fixed,
#   which is not valid when region is correlated with them (no ATL animal is from July 2009).
# Part 2 (does the ATL shift follow library repeat enrichment?): females only (Y_Ratio measures repeat enrichment only in
#   females): ATL vs GoM Y_Ratio; Pacific fraction ~ log(depth) + July 2009 + log(Y_Ratio) (+ region), Freedman-Lane.
#   The three ATL males (7Satt016, 7Satt024, Satt006) cannot be assessed this way.
# Inputs: q158_K2.txt (animal ID + Q, made on SEDNA on 9 Dec; found anywhere under ad_dir), sample sheet, metadata
#   (Y_Ratio), NikkisData.xlsx (sequencing plate). Output: console only.

library(readxl)
set.seed(20261211)
NPERM <- 9999

wgs       <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis"
ad_dir    <- file.path(wgs, "autosomes/ngsadmix")
samp_file <- file.path(wgs, "mtDNA/Analyses/SexBias/Satt_GOMxATL_154_samples.csv")
meta_file <- file.path(wgs, "METADATA_GreenCanyon_WGS.xlsx")
nikki     <- file.path(wgs, "NikkisData.xlsx")

find1 <- function(f) { p <- list.files(ad_dir, pattern = paste0("^", f, "$"), recursive = TRUE, full.names = TRUE)
if (length(p) != 1) stop(f, ": found ", length(p), " copies"); p }

# ---- data: Pacific fraction, depth, July 2009, sex, region, plate, Y_Ratio ----
q158 <- read.table(find1("q158_K2\\.txt"), col.names = c("id", "c1", "c2"), stringsAsFactors = FALSE)
pacific <- c("1Satt003", "1Satt004", "1Satt005", "1Satt006")
stopifnot(nrow(q158) == 158, all(pacific %in% q158$id))
pcol <- if (mean(q158$c1[q158$id %in% pacific]) > 0.5) "c1" else "c2"
s <- read.csv(samp_file, stringsAsFactors = FALSE)
e <- data.frame(id = s$id, region = factor(s$region, levels = c("GoM", "ATL")), sex = factor(s$sex, levels = c("F", "M")),
                jul09 = substr(s$collection_date, 1, 7) == "2009-07", depth = s$mean_depth_auto)
e$pac <- q158[[pcol]][match(e$id, q158$id)]
m <- read_excel(meta_file)
m_id <- sub("b$", "", trimws(as.character(m$`Lab ID #`)))
e$Y_Ratio <- as.numeric(m$Y_Ratio[match(sub("b$", "", e$id), m_id)])
sheets <- c("241129_NOA015_PanTrop_WGS", "241129_NOA016_PanTrop_WGS",
            "250103_NOA015_RERUN_PanTrop_WGS", "250103_NOA016_RERUN_PanTrop_WGS")
fq <- unique(do.call(rbind, lapply(sheets, function(sh) {
  v <- unlist(suppressMessages(read_excel(nikki, sheet = sh, col_names = FALSE)))
  v <- v[grepl("_S[0-9]+_L00[0-9]_R1_001.fastq.gz$", v)]
  data.frame(id = sub("_S[0-9]+_L00[0-9]_R1.*", "", v), plate = sub(".*_(NOA01[56])_.*", "\\1", sh))
})))
plate <- setNames(fq$plate, fq$id); plate[c("8Satt141", "8Satt143", "8Satt149", "8Satt152")] <- "batch5"
e$plate <- factor(plate[e$id])
stopifnot(nrow(e) == 154, !anyNA(e[, c("pac", "depth", "plate")]))

# Freedman-Lane test of one term: permute residuals of the model without the term, refit, compare t values
fl_test <- function(full, reduced, data, term) {
  fit <- lm(full, data = data); fit0 <- lm(reduced, data = data)
  X <- model.matrix(fit); rc <- which(colnames(X) == term); y <- model.response(model.frame(fit))
  t_of <- function(yy) { q <- lm.fit(X, yy); s2 <- sum(q$residuals^2) / (nrow(X) - ncol(X))
  q$coefficients[rc] / sqrt(s2 * solve(crossprod(X))[rc, rc]) }
  t_obs <- t_of(y); null <- replicate(NPERM, t_of(fitted(fit0) + sample(resid(fit0))))
  ci <- confint(fit)[term, ]
  c(est = coef(fit)[[term]], lo = ci[[1]], hi = ci[[2]], p = summary(fit)$coefficients[term, 4],
    p_FL = (sum(abs(null) >= abs(t_obs)) + 1) / (NPERM + 1), n = nrow(data))
}
show <- function(label, r) cat(sprintf("%-42s n %3d | %+.4f (95%% CI %+.4f to %+.4f) | p %.2g | Freedman-Lane p %.4f\n",
                                       label, r[["n"]], r[["est"]], r[["lo"]], r[["hi"]], r[["p"]], r[["p_FL"]]))

# ---- Part 1: 4g region tests with Freedman-Lane ----
cat("Part 1. Region effect on the Pacific fraction (ATL - GoM), Freedman-Lane:\n")
top3 <- c("7Satt013", "7Satt014", "7Satt016")
show("all 154", fl_test(pac ~ log(depth) + jul09 + sex + region, pac ~ log(depth) + jul09 + sex, e, "regionATL"))
show("without 7Satt013", fl_test(pac ~ log(depth) + jul09 + sex + region, pac ~ log(depth) + jul09 + sex,
                                 e[e$id != "7Satt013", ], "regionATL"))
show("with plate in the model", fl_test(pac ~ log(depth) + jul09 + sex + plate + region, pac ~ log(depth) + jul09 + sex + plate,
                                        e, "regionATL"))
show("without 7Satt013, 7Satt014, 7Satt016", fl_test(pac ~ log(depth) + jul09 + sex + region, pac ~ log(depth) + jul09 + sex,
                                                     e[!e$id %in% top3, ], "regionATL"))

# ---- Part 2: females, repeat enrichment ----
f <- e[e$sex == "F", ]
stopifnot(!anyNA(f$Y_Ratio), all(f$Y_Ratio > 0))
cat(sprintf("\nPart 2. Females: %d (GoM %d, ATL %d)\n", nrow(f), sum(f$region == "GoM"), sum(f$region == "ATL")))
cat(sprintf("Y_Ratio median: GoM %.1f, ATL %.1f; Wilcoxon p = %.3g\n", median(f$Y_Ratio[f$region == "GoM"]),
            median(f$Y_Ratio[f$region == "ATL"]),
            wilcox.test(f$Y_Ratio[f$region == "ATL"], f$Y_Ratio[f$region == "GoM"], exact = FALSE)$p.value))
cat("ATL females:\n"); print(f[f$region == "ATL", c("id", "depth", "Y_Ratio", "pac", "plate")][order(-f$pac[f$region == "ATL"]), ],
                             row.names = FALSE, digits = 3)
show("Y_Ratio effect (log), all females", fl_test(pac ~ log(depth) + jul09 + log(Y_Ratio), pac ~ log(depth) + jul09, f, "log(Y_Ratio)"))
show("region, females, without Y_Ratio", fl_test(pac ~ log(depth) + jul09 + region, pac ~ log(depth) + jul09, f, "regionATL"))
show("region, females, with log(Y_Ratio)", fl_test(pac ~ log(depth) + jul09 + log(Y_Ratio) + region,
                                                   pac ~ log(depth) + jul09 + log(Y_Ratio), f, "regionATL"))
