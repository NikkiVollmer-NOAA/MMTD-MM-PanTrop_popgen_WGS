# Step 1 recheck on the corrected ngsRelate output (autosomes only, correctly formatted beagle,
# S. attenuata-only allele frequencies; Satt_WGS_autosomal_reruns.qmd section 2).
# Repeats the Step 1.2-1.4 checks of 03_Stenella_mtDNA_analyses.qmd and compares with the old (malformed, X-included) run.
# v2 (14 Dec 2026, code review): depth is now the AUTOSOMAL mean depth (mean_depth_auto in
#   Satt_GOMxATL_154_samples.csv, as ngsadmix_02/06); v1 used Mean_Depth from summary_stats_output.csv, which is
#   scaffold-21 (X) depth. Affects only the KING model R2 comparison and the per-animal KING vs depth correlation.
#   Paths are now full G: paths (v1 read a data/ folder). Old run: WGS Analysis/ngsrelate/ngsrelate_final_with_names.txt
#   (the 4 copies on the Drive differ only outside the 154; all give 11,781 pairs and medians 0.0360/0.0256/0.0160).
#   Everything else unchanged.

suppressPackageStartupMessages({library(dplyr); library(tidyr); library(readxl)})

root   <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis"
new154 <- read.delim(file.path(root, "mtDNA/Analyses/ngsrelate/ngsrelate_autosomes_Satt_GOMxATL_154"), check.names = FALSE)
new158 <- read.delim(file.path(root, "mtDNA/Analyses/ngsrelate/ngsrelate_autosomes_Satt_GOMxATL_ETP_158"), check.names = FALSE)
old    <- read.delim(file.path(root, "ngsrelate/ngsrelate_final_with_names.txt"))
samp   <- read.csv(file.path(root, "mtDNA/Analyses/SexBias/Satt_GOMxATL_154_samples.csv"), stringsAsFactors = FALSE)
meta   <- read_excel(file.path(root, "METADATA_GreenCanyon_WGS.xlsx"))

id_fix <- c("8Satt043" = "8Satt043b", "8Satt045" = "8Satt045b", "AJ#9" = "AJ-9",
            "1Slon001F" = "1Slon001f", "9664GOM" = "9664GOMb", "9686GOM" = "9686GOMb")
meta <- meta %>% mutate(id = trimws(as.character(`Lab ID #`)), id = ifelse(id %in% names(id_fix), id_fix[id], id),
                        date = as.Date(`Collection Date`), jul2009 = format(date, "%Y-%m") == "2009-07",
                        sex = Predicted_Sex, region = trimws(`General Location`))
depth <- setNames(samp$mean_depth_auto, samp$id); sex <- setNames(meta$sex, meta$id)   # autosomal depth (v2)
jul   <- setNames(meta$jul2009, meta$id);      region <- setNames(meta$region, meta$id)

# KING classes; the same cut-offs reproduce the old file's labels exactly (checked below)
king_class <- function(k) cut(k, c(-Inf, 0.0442, 0.0884, 0.177, 0.354, Inf), right = FALSE,
                              labels = c("Unrelated", "Cousins", "Second degree", "First degree", "Duplicate/MZ twin"))
stopifnot(all(as.character(king_class(old$KING)) == old$relationship))

prep <- function(d) d %>% rename(LabID_A = ida, LabID_B = idb) %>% mutate(relationship = king_class(KING))
new154 <- prep(new154); new158 <- prep(new158)

ids154 <- union(new154$LabID_A, new154$LabID_B); ids158 <- union(new158$LabID_A, new158$LabID_B)
final  <- trimws(readLines(file.path(root, "mtDNA/Analyses/strataG/Satt_GOMxATL_154_IDs.txt"))); final <- final[final != ""]
stopifnot(all(final %in% names(depth)), !anyNA(depth[final]), !anyNA(sex[final]), !anyNA(jul[final]))
cat(sprintf("autosomal depth, 154 animals: %.1f-%.1fx (median %.1f)\n", min(depth[final]), max(depth[final]), median(depth[final])))
etp    <- c("1Satt003", "1Satt004", "1Satt005", "1Satt006")
cat("== inputs\n")
print(c(pairs154 = nrow(new154), expected = choose(154, 2), pairs158 = nrow(new158), expected = choose(158, 2)))
stopifnot(setequal(ids154, final), setequal(ids158, c(final, etp)), !"8Satt132" %in% ids158)
cat("sites per pair (154):", paste(range(new154$nSites), collapse = " - "), "\n")

cat("\n== relationship classes, final 154: new vs old\n")
oldf <- old %>% filter(LabID_A %in% final, LabID_B %in% final)
print(rbind(new = table(new154$relationship), old = table(factor(oldf$relationship, levels = levels(new154$relationship)))))
print(new154 %>% filter(relationship != "Unrelated") %>% select(LabID_A, LabID_B, KING, rab, R0, R1, relationship) %>% arrange(-KING))

# match old and new pairs
key <- function(a, b) paste(pmin(a, b), pmax(a, b))
both <- inner_join(new154 %>% transmute(k = key(LabID_A, LabID_B), KING_new = KING),
                   oldf %>% transmute(k = key(LabID_A, LabID_B), KING_old = KING), by = "k")
cat("\npairs matched old/new:", nrow(both), "; Spearman r(old, new KING) =",
    round(cor(both$KING_old, both$KING_new, method = "spearman"), 3), "\n")

cat("\n== sex pattern (median KING by sex pair)\n")
add_vars <- function(d) d %>% mutate(sexpair = paste(pmin(sex[LabID_A], sex[LabID_B]), pmax(sex[LabID_A], sex[LabID_B]), sep = "-"),
                                     n_jul = jul[LabID_A] + jul[LabID_B],
                                     jul_pair = factor(c("neither", "one", "both")[n_jul + 1], levels = c("neither", "one", "both")),
                                     minDP = pmin(depth[LabID_A], depth[LabID_B]), maxDP = pmax(depth[LabID_A], depth[LabID_B]))
r  <- add_vars(new154); ro <- add_vars(oldf)
print(full_join(ro %>% group_by(sexpair) %>% summarise(old_median = round(median(KING), 4), old_cousins = sum(relationship == "Cousins")),
                r  %>% group_by(sexpair) %>% summarise(pairs = n(), new_median = round(median(KING), 4), new_cousins = sum(relationship == "Cousins")),
                by = "sexpair"))
m0 <- lm(KING ~ log(minDP) + log(maxDP) + jul_pair, data = r)
m1 <- lm(KING ~ sexpair + jul_pair + log(minDP) + log(maxDP), data = r)
print(c(R2_without_sex = round(summary(m0)$r.squared, 3), R2_with_sex = round(summary(m1)$r.squared, 3), old_with_sex = 0.58,
        v1_X_depth_without = 0.166, v1_X_depth_with = 0.177))

cat("\n== per-animal mean KING by sex\n")
per <- r %>% select(a = LabID_A, b = LabID_B, KING, relationship) %>% { bind_rows(., rename(., a = b, b = a)) } %>%
  group_by(id = a) %>% summarise(mean_KING = mean(KING), n_cousins = sum(relationship == "Cousins"), .groups = "drop") %>%
  mutate(sex = sex[id], depth = depth[id], jul = jul[id])
print(per %>% group_by(sex) %>% summarise(n = n(), median = round(median(mean_KING), 4), min = round(min(mean_KING), 4), max = round(max(mean_KING), 4)))
print(per %>% arrange(-n_cousins) %>% head(8))
cat("correlation of per-animal mean KING with log depth:", round(cor(per$mean_KING, log(per$depth), method = "spearman"), 3), "\n")

cat("\n== July 2009 effect among female-female pairs (permutation within females)\n")
ff  <- r %>% filter(sexpair == "FEMALE-FEMALE"); fem <- final[sex[final] == "FEMALE"]
stat <- function(j) { n <- j[ff$LabID_A] + j[ff$LabID_B]; median(ff$KING[n == 2]) - median(ff$KING[n == 0]) }
set.seed(1); obs <- stat(jul[fem]); perm <- replicate(2000, stat(setNames(sample(jul[fem]), fem)))
print(c(observed_difference = round(obs, 4), old_difference = 0.011, permutation_p = round(mean(perm >= obs), 4)))
cat("same test, male-male pairs:\n")
mm  <- r %>% filter(sexpair == "MALE-MALE"); mal <- final[sex[final] == "MALE"]
statm <- function(j) { n <- j[mm$LabID_A] + j[mm$LabID_B]; if (!any(n == 2)) return(NA); median(mm$KING[n == 2]) - median(mm$KING[n == 0]) }
set.seed(1); obsm <- statm(jul[mal]); permm <- replicate(2000, statm(setNames(sample(jul[mal]), mal)))
print(c(male_july_pairs = sum(jul[mm$LabID_A] + jul[mm$LabID_B] == 2), observed_difference = round(obsm, 4),
        permutation_p = round(mean(permm >= obsm, na.rm = TRUE), 4)))

cat("\n== Pacific animals (158 set)\n")
print(new158 %>% filter(relationship != "Duplicate/MZ twin") %>%
        mutate(pair = c("GoM/ATL - GoM/ATL", "Pacific - GoM/ATL", "Pacific - Pacific")[(LabID_A %in% etp) + (LabID_B %in% etp) + 1]) %>%
        group_by(pair) %>% summarise(pairs = n(), median_KING = round(median(KING), 4), min = round(min(KING), 4),
                                     max = round(max(KING), 4), n_positive = sum(KING > 0)))
cat("\n32Satt004 and 8Satt043b (clade P mtDNA): median KING with other GoM/ATL animals (154 set)\n")
print(sapply(c("32Satt004", "8Satt043b", all_others = "ALL"), function(x)
  if (x == "ALL") round(median(new154$KING), 4) else
    round(median(new154$KING[new154$LabID_A == x | new154$LabID_B == x]), 4)))
cat("\n8Satt180 - 8Satt181:\n")
print(new154 %>% filter(key(LabID_A, LabID_B) == key("8Satt180", "8Satt181")) %>% select(LabID_A, LabID_B, KING, rab, relationship))
cat("\n7Satt016 (ATL, intermediate on PC1): median KING with others (154) and with Pacific animals (158)\n")
print(c(with_154 = round(median(new154$KING[new154$LabID_A == "7Satt016" | new154$LabID_B == "7Satt016"]), 4),
        with_Pacific = round(median(new158$KING[(new158$LabID_A == "7Satt016" & new158$LabID_B %in% etp) |
                                                  (new158$LabID_B == "7Satt016" & new158$LabID_A %in% etp)]), 4),
        all_GoMATL_vs_Pacific = round(median(new158$KING[xor(new158$LabID_A %in% etp, new158$LabID_B %in% etp)]), 4)))
