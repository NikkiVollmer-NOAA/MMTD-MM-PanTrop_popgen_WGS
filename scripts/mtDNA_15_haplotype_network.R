# mtDNA_15_haplotype_network.R  (v4, 2 Dec 2026)
# v4: haploNet() names its nodes I, II, III...; they are renamed to this script's haplotype labels (via pegas's index of
#     which sequence each haplotype came from) so the pies match.
# v3: pegas's plot method for mjn networks only takes two colours (haplotypes vs median vectors), so the network is
#     drawn with the general haploNet plot: each node gets a pie (median vectors = small white nodes).
# v2: v1 stopped on the complete mitogenome: pegas mjn() 'too many connection costs computed' (110 haplotypes, 569
#     variable sites). Now: CR500 first; if mjn() fails, the script says so and draws pegas haploNet() instead, and
#     always writes a PopART NEXUS file (haplotypes + region counts) so median-joining can be run in PopART.
# mtDNA Step 5: median-joining haplotype networks (Bandelt et al. 1999), R package pegas.
#   Main figure: complete mitogenome. Supplement: first 500 bp of the control region (CR500).
#   Animals: final 154 GoM + ATL S. attenuata, plus the 4 Pacific animals (1Satt003-1Satt006) as labelled references
#   (decision 2.1). Haplotypes ignore indels (decision 5): every column with a gap or any non-ACGT base among
#   these 158 sequences is dropped. Only variable columns are then kept; this does not change any distance
#   between haplotypes, it only makes the median-joining step faster.
#   Colours as in the PCA: GoM #257de0, ATL #f47230, ETP #00b894.
#
# Run in R on NV's PC. Inputs from the strataG folder (same FASTA files and strata as mtDNA_05):
#   Stenella_all190_mafft_edited_v1_complete.fasta, Stenella_all190_mafft_edited_v1_CR500.fasta,
#   Satt_GOMxATL_154_IDs.txt, Satt_GOMxATL_154_strata.csv
# Outputs (Network folder): network PDFs, haplotype tables (CSV), network objects (RDS), a run report.
#
# Method: median-joining (mjn, epsilon = 0) is tried first; if it fails, pegas haploNet() (no median vectors) is used.

library(ape)
library(pegas)

in_dir  <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/strataG"
out_dir <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis/mtDNA/Analyses/Network"
dir.create(out_dir, showWarnings = FALSE)

epsilon  <- 0
datasets <- c(CR500    = "Stenella_all190_mafft_edited_v1_CR500.fasta",
              complete = "Stenella_all190_mafft_edited_v1_complete.fasta")
expected_154 <- c(complete = 106, CR500 = 26)        # haplotype counts for the 154 (mtDNA_04, strataG)
pacific  <- c("1Satt003", "1Satt004", "1Satt005", "1Satt006")
cols     <- c(GoM = "#257de0", ATL = "#f47230", ETP = "#00b894")

cat("pegas", as.character(packageVersion("pegas")), "| ape", as.character(packageVersion("ape")), "\n")

# ---- animals and regions ----
ids154 <- trimws(readLines(file.path(in_dir, "Satt_GOMxATL_154_IDs.txt"))); ids154 <- ids154[ids154 != ""]
strata <- read.csv(file.path(in_dir, "Satt_GOMxATL_154_strata.csv"), stringsAsFactors = FALSE)
stopifnot(length(ids154) == 154, setequal(ids154, strata$id))
ids    <- c(ids154, pacific)
region <- c(setNames(strata$region, strata$id)[ids154], setNames(rep("ETP", 4), pacific))
print(table(factor(region, levels = names(cols))))

# haplotype label of every animal: identical strings over the kept columns = one haplotype
hap_strings <- function(m) apply(as.character(m), 1, paste, collapse = "")
clean_cols  <- function(m) {                          # keep columns with only A/C/G/T among these sequences
  ch <- toupper(as.character(m))
  which(apply(ch, 2, function(v) all(v %in% c("A", "C", "G", "T"))))
}

report <- c()
for (ds in names(datasets)) {
  cat("\n==========", ds, "==========\n")
  dna <- read.dna(file.path(in_dir, datasets[[ds]]), format = "fasta", as.matrix = TRUE)
  stopifnot(all(ids %in% rownames(dna)))
  dna <- dna[ids, ]
  
  # check against the earlier counts (gap columns dropped within the 154 only, as in mtDNA_04 / strataG)
  d154 <- dna[ids154, clean_cols(dna[ids154, ])]
  n154 <- length(unique(hap_strings(d154)))
  cat("154 animals:", n154, "haplotypes (expected", expected_154[[ds]], ")\n")
  stopifnot(n154 == expected_154[[ds]])
  
  # network data: 158 animals, columns clean across all 158, then variable columns only
  keep <- clean_cols(dna)
  d    <- dna[, keep]
  ch   <- as.character(d)
  var  <- which(apply(ch, 2, function(v) length(unique(v)) > 1))
  d    <- d[, var]
  s    <- hap_strings(d)
  cat("columns:", ncol(dna), "->", length(keep), "without gaps/ambiguities ->", length(var), "variable\n")
  
  # haplotypes, numbered by frequency (H1 = most common)
  tab   <- sort(table(s), decreasing = TRUE)
  hlab  <- setNames(paste0(ds, "_H", seq_along(tab)), names(tab))
  hap   <- hlab[s]; names(hap) <- ids
  n_hap <- length(tab)
  cat("158 animals:", n_hap, "haplotypes;", sum(tab == 1), "seen once\n")
  
  # haplotype table: counts by region and the animals carrying each
  counts <- table(factor(hap, levels = hlab), factor(region, levels = names(cols)))
  members <- tapply(ids, factor(hap, levels = hlab), paste, collapse = " ")
  htab <- data.frame(haplotype = hlab, n = as.vector(tab), GoM = counts[, "GoM"], ATL = counts[, "ATL"],
                     ETP = counts[, "ETP"], animals = as.vector(members[hlab]), row.names = NULL)
  write.csv(htab, file.path(out_dir, paste0("haplotypes_", ds, "_158.csv")), row.names = FALSE)
  cat("Shared GoM + ATL haplotypes:", sum(htab$GoM > 0 & htab$ATL > 0),
      "| ATL-only:", sum(htab$ATL > 0 & htab$GoM == 0 & htab$ETP == 0),
      "| shared with ETP:", sum(htab$ETP > 0 & (htab$GoM + htab$ATL) > 0), "\n")
  
  # one sequence per haplotype, named by its label
  hseq <- d[match(names(tab), s), ]
  rownames(hseq) <- hlab
  
  # PopART input (NEXUS: one sequence per haplotype over the variable columns, plus counts per region)
  nx <- file.path(out_dir, paste0("popart_", ds, "_158.nex"))
  hs <- toupper(apply(as.character(hseq), 1, paste, collapse = ""))
  writeLines(c("#NEXUS", "", "BEGIN TAXA;", sprintf("  DIMENSIONS NTAX=%d;", n_hap),
               paste0("  TAXLABELS ", paste(hlab, collapse = " "), ";"), "END;", "",
               "BEGIN CHARACTERS;", sprintf("  DIMENSIONS NCHAR=%d;", ncol(hseq)),
               "  FORMAT DATATYPE=DNA MISSING=? GAP=-;", "  MATRIX", paste(hlab, hs), "  ;", "END;", "",
               "BEGIN TRAITS;", "  Dimensions NTRAITS=3;", "  Format labels=yes missing=? separator=Comma;",
               "  TraitLabels GoM ATL ETP;", "  Matrix",
               paste(hlab, paste(htab$GoM, htab$ATL, htab$ETP, sep = ",")), "  ;", "END;"), nx)
  cat("PopART file written:", basename(nx), "\n")
  
  # network: median-joining first; pegas haploNet if mjn fails
  t0 <- Sys.time()
  net <- tryCatch(mjn(hseq, epsilon = epsilon, quiet = FALSE),
                  error = function(e) { cat("mjn() failed:", conditionMessage(e), "-> using haploNet()\n"); NULL })
  method <- if (is.null(net)) "haploNet" else "mjn"
  if (is.null(net)) {
    h   <- haplotype(hseq)                            # hseq has one row per haplotype, so each pegas haplotype = one row
    idx <- attr(h, "index")
    stopifnot(length(idx) == n_hap, all(lengths(idx) == 1))
    net <- haploNet(h)
    attr(net, "labels") <- hlab[unlist(idx)]          # pegas labels I, II, ... -> this script's labels
  }
  el  <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  n_med <- if (method == "mjn") length(attr(net, "labels")) - n_hap else 0
  cat(method, "done in", el, "min:", n_med, "median vectors,", nrow(net), "links\n")
  saveRDS(net, file.path(out_dir, paste0("network_", method, "_", ds, "_158.rds")))
  
  # pies and sizes for every node, in the network's own node order: observed haplotypes have pies by region
  # (area proportional to the number of animals); median vectors (mjn only) are small white nodes
  nodes <- attr(net, "labels")
  obs   <- nodes %in% hlab
  stopifnot(sum(obs) == n_hap)
  P  <- matrix(0, length(nodes), 4, dimnames = list(nodes, c(names(cols), "median")))
  P[obs, 1:3] <- as.matrix(htab[match(nodes[obs], htab$haplotype), names(cols)])
  P[!obs, 4]  <- 1
  k  <- if (ds == "complete") 1.2 else 1.6
  sz <- ifelse(obs, sqrt(rowSums(P[, 1:3])) * k, 0.35 * k)
  w  <- if (ds == "complete") 14 else 10
  pdf(file.path(out_dir, paste0("network_", method, "_", ds, "_158.pdf")), width = w, height = w)
  set.seed(20261202)                                  # same layout every run
  plot(structure(net, class = "haploNet"), size = sz, pie = P, bg = c(cols, median = "white"),
       labels = FALSE, fast = FALSE, show.mutation = if (ds == "complete") 1 else 2, threshold = 0,
       scale.ratio = 1)
  legend("topleft", legend = c("Gulf of Mexico", "Atlantic", "Eastern Tropical Pacific"),
         pt.bg = cols, pch = 21, pt.cex = 2, bty = "n")
  title(paste0(ifelse(ds == "complete", "Complete mitogenome", "Control region, first 500 bp"),
               " (", n_hap, " haplotypes, ", length(var), " variable sites, 158 animals)"))
  dev.off()
  
  report <- c(report, sprintf("%s: %d -> %d clean -> %d variable columns; 154: %d haplotypes (expected %d); 158: %d haplotypes, %d singletons; %s %.1f min, %d median vectors, %d links",
                              ds, ncol(dna), length(keep), length(var), n154, expected_154[[ds]], n_hap, sum(tab == 1),
                              method, el, n_med, nrow(net)))
}
writeLines(c(paste("mtDNA_15_haplotype_network.R v4,", format(Sys.time())), report),
           file.path(out_dir, "network_report.txt"))
cat("\n", report, sep = "\n")
