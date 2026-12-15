# perm_01_draws.R  (v1, 15 Dec 2026)
# Autosomal F_ST rerun (record log section 5): permutation test of GoM vs ATL F_ST, step 1 = the random draws.
# Design (decided NV, 15 Dec 2026): textbook permutation test (Hudson, Boos & Kaplan 1992): under "GoM and ATL are one
# population" the region labels are exchangeable, so each draw assigns 8 random animals of the unrelated 150
# (GoM142 + ATL8) to group A and the other 142 to group B (the sizes of ATL8 and GoM142, so -minInd 4 / 71 as for them).
# All 99 draws are made here, up front, with a fixed seed; they are run and evaluated in this order (batches of 10),
# stopping by Besag & Clifford (1991), h = 10, M = 99; p-values by Phipson & Smyth (2010). See perm_04.
# Run on Sedna:  module load R/4.6.1; Rscript perm_01_draws.R
# Optional argument: the saf_autosomes folder (default below). Writes <saf_autosomes>/perm_auto/draws/:
#   draw_NN_A8.txt, draw_NN_B142.txt (BAM lists; B keeps the pool order), draws.tsv (one row per draw: draw,
#   n_ATL_in_A, IDs of A), observed_A8.txt / observed_B142.txt (= ATL8 / GoM142 lists, for draw 0 = the observed value).
# Refuses to overwrite existing draws.

args <- commandArgs(trailingOnly = TRUE)
saf  <- if (length(args) >= 1) args[1] else
  "/scratch2/nvollmer/analysis/Clipped/Clipped_Realigned/ANGSDresults/saf_autosomes"
out  <- file.path(saf, "perm_auto", "draws")
SEED <- 20261215; NDRAW <- 99; NA8 <- 8

rd <- function(f) { x <- trimws(readLines(f, warn = FALSE)); x[x != ""] }
gom <- rd(file.path(saf, "bams_fst_GoM142.txt"))
atl <- rd(file.path(saf, "bams_fst_ATL8.txt"))
stopifnot(length(gom) == 142, length(atl) == 8, !anyDuplicated(c(gom, atl)))
pool <- c(gom, atl)                               # the unrelated 150, GoM first, each list in its own order
id   <- sub("_clipped_realigned\\.bam$", "", basename(pool))
stopifnot(length(pool) == 150, !anyDuplicated(id))

if (dir.exists(out) && length(list.files(out)) > 0) stop("draws already exist in ", out, " - not overwriting")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# fixed RNG settings (R >= 3.6 defaults, stated explicitly so the draws are the same in any R version)
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
set.seed(SEED)
draws <- lapply(seq_len(NDRAW), function(i) sort(sample.int(150, NA8)))   # indices into pool

key <- vapply(draws, paste, "", collapse = ",")
obs_key <- paste(143:150, collapse = ",")         # the real ATL8 = pool positions 143-150
stopifnot(!anyDuplicated(key), !(obs_key %in% key), all(lengths(draws) == NA8))

tab <- data.frame(draw = seq_len(NDRAW),
                  n_ATL_in_A = vapply(draws, function(d) sum(d > 142), 0L),
                  A_ids = vapply(draws, function(d) paste(id[d], collapse = ","), ""))
for (i in seq_len(NDRAW)) {
  a <- draws[[i]]
  writeLines(pool[a],  file.path(out, sprintf("draw_%02d_A8.txt", i)))
  writeLines(pool[-a], file.path(out, sprintf("draw_%02d_B142.txt", i)))
}
writeLines(atl, file.path(out, "observed_A8.txt"))
writeLines(gom, file.path(out, "observed_B142.txt"))
write.table(tab, file.path(out, "draws.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# checks on what was written
for (i in seq_len(NDRAW)) {
  a <- rd(file.path(out, sprintf("draw_%02d_A8.txt", i))); b <- rd(file.path(out, sprintf("draw_%02d_B142.txt", i)))
  stopifnot(length(a) == 8, length(b) == 142, !any(a %in% b), setequal(c(a, b), pool))
}
cat("R ", R.version$major, ".", R.version$minor, "; seed ", SEED, "; ", NDRAW, " draws written to ", out, "\n", sep = "")
cat("ATL animals in group A, number of draws:\n"); print(table(tab$n_ATL_in_A))
cat("first 3 draws:\n"); print(head(tab, 3), right = FALSE)
