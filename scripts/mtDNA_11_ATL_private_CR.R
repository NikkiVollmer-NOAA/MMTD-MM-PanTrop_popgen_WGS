# mtDNA Step 6 follow-up: the ATL-private control-region (CR500) haplotypes (3.4).
# For each CR500 haplotype found in ATL animals but in no GoM animal:
#   - which ATL animals carry it (date, so independence can be judged)
#   - the nearest GoM haplotype(s) and the number of differences
#   - each differing site: position in CR500 and in the master alignment, the bases, whether the ATL base
#     sits in or next to a homopolymer run (where sequencing/assembly errors are most likely), and whether
#     the ATL base is also seen in any other of the 190 mitogenomes (a variant seen elsewhere is unlikely
#     to be an error)
# Haplotypes ignoring indels, as in Steps 3 and 6: columns with a gap in any of the 154 are dropped.
# Base R only (no packages), so it runs anywhere.

dir <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/strataG"
if (dir.exists(dir)) setwd(dir)
cr_start <- 15474   # master-alignment column of CR500 column 1 (2.7)

read_fasta <- function(f) {
  x <- readLines(f); x <- sub("\r$", "", x)
  h <- grep("^>", x)
  s <- mapply(function(a, b) paste(x[a:b], collapse = ""),
              h + 1, c(h[-1] - 1, length(x)))
  setNames(toupper(s), sub("^>(\\S+).*", "\\1", x[h]))
}

all190 <- read_fasta("Stenella_all190_mafft_edited_v1_CR500.fasta")
ids    <- trimws(readLines("Satt_GOMxATL_154_IDs.txt")); ids <- ids[ids != ""]
md     <- read.csv("Satt_GOMxATL_154_strata_dates.csv", stringsAsFactors = FALSE)
stopifnot(length(all190) == 190, length(ids) == 154, all(ids %in% names(all190)))
region <- setNames(md$region, md$id)[ids]
date   <- setNames(md$collection_date, md$id)[ids]

M   <- do.call(rbind, strsplit(all190, ""))              # 190 x 502
S   <- M[ids, ]
keep <- which(colSums(S == "-") == 0)                    # indels ignored
cat("CR500 columns:", ncol(M), " used (no gap in any of the 154):", length(keep), "\n")
hapstr <- apply(S[, keep], 1, paste, collapse = "")
haps   <- unique(hapstr)
hap    <- setNames(paste0("CR", match(hapstr, haps)), ids)
cat("haplotypes:", length(haps), " (check: 26)\n")

tab <- table(hap, region)
priv_atl <- rownames(tab)[tab[, "ATL"] > 0 & tab[, "GoM"] == 0]
cat("ATL-private haplotypes:", length(priv_atl), "\n")

gom_haps <- rownames(tab)[tab[, "GoM"] > 0]
seq_of   <- function(h) S[names(hap)[hap == h][1], keep]

# homopolymer run length around column j of sequence s (gaps skipped)
run_len <- function(s, j) {
  b <- s[j]; if (b == "-") return(0)
  ng <- which(s != "-"); p <- match(j, ng); v <- s[ng]
  l <- p; while (l > 1 && v[l - 1] == b) l <- l - 1
  r <- p; while (r < length(v) && v[r + 1] == b) r <- r + 1
  r - l + 1
}

out <- list()
for (h in priv_atl) {
  carriers <- names(hap)[hap == h]
  s <- seq_of(h)
  d <- sapply(gom_haps, function(gh) sum(seq_of(gh) != s))
  near <- gom_haps[d == min(d)]
  cat("\n=====", h, ": carried by", paste0(carriers, " (", date[carriers], ")", collapse = ", "), "\n")
  cat("nearest GoM haplotype(s):", paste0(near, " [", tab[near, "GoM"], " GoM animals]", collapse = ", "),
      "-", min(d), "difference(s)\n")
  for (gh in near) {
    g <- seq_of(gh)
    for (k in which(g != s)) {
      j <- keep[k]                                       # CR500 column
      atl_base <- s[k]; gom_base <- g[k]
      full <- S[carriers[1], ]
      others <- setdiff(rownames(M), carriers)
      n_other <- sum(M[others, j] == atl_base)
      who <- head(setdiff(others[M[others, j] == atl_base], character(0)), 5)
      out[[length(out) + 1]] <- data.frame(
        haplotype = h, carriers = paste(carriers, collapse = ";"), nearest_GoM = gh,
        CR500_col = j, alignment_col = cr_start + j - 1,
        ATL_base = atl_base, GoM_base = gom_base,
        ATL_homopolymer_run = run_len(full, j),
        context = paste(full[max(1, j - 6):min(ncol(M), j + 6)], collapse = ""),
        other_190_with_ATL_base = n_other,
        examples = paste(who, collapse = ";")
      )
    }
  }
}
res <- do.call(rbind, out)
cat("\n---- differing sites ----\n"); print(res, row.names = FALSE)
write.csv(res, "Step6c_ATL_private_CR500.csv", row.names = FALSE)
