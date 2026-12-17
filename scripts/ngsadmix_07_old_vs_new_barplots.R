# ngsadmix_07_old_vs_new_barplots.R  (v3, 17 Dec 2026: bar border switch (white gap or thin black outline); All190: the 4
#   Pacific S. attenuata shown as their own group, SATT_ETP. v2, 17 Dec 2026: rows paired by K, original directly above
#   rerun; white hairline between bars. v1, 16 Dec 2026; lab-meeting comparison, NV decision 16 Dec)
# NGSadmix barplots, original runs (X included) vs autosome reruns (X removed), K = 2-4; for each K the original run on
#   top and the rerun directly below.
# Comparisons:
#   All190 : old  ngsadmix/All_Samples/K1_thru_K10/10000iterations_10reps/PCA_LDpruned_ngsAdmix_K{K}_rep{r}_out.qopt
#            new  autosomes/ngsadmix/All190/All190_K{K}_rep{r}.qopt   (copied from Sedna, job 212208)
#            best replicate per K = highest "best like" in the .log (as in the original analysis), for old and new.
#            Animal order: For_Barplot/ID_list.txt; same order as bams_All190.txt (checked 16 Dec, identical).
#            Groups: For_Barplot/Sps_list.txt (original codes).
#   Satt   : old  ngsadmix/Satt_Only/ForBarplot/PCA_LDpruned_SattOnly_K{K}_rep{r}_out.qopt, reps 9, 1, 1 (as chosen originally;
#                 note: this input beagle file was malformed, shifted by one column)
#            new  autosomes/ngsadmix/Satt_GOMxATL_ETP_158/Satt_GOMxATL_ETP_158_K{K}_rep{r}.qopt, reps 8, 1, 3 (ngsadmix_04)
#            Animals matched by ID; an animal in only one version is an empty slot in the other (94106GOM, new only).
#            Groups: GoM / ATL from Satt_GOMxATL_154_samples.csv; the 4 Pacific animals = ETP.
# Colours: clusters within each version aligned across K (each K matched to K-1 by correlation), then new matched to
#   old at each K by correlation over shared animals (all permutations tried); Paired palette as in the original plots.
# A comparison whose files are missing is skipped. Outputs in autosomes/ngsadmix/:
#   ngsadmix_old_vs_new_<comparison>_K2-4.png / .pdf

library(ggplot2)
library(RColorBrewer)

wgs  <- "G:/My Drive/MMMGL_Laptop_Files/GreenCanyon/Satt_WGS/WGS Analysis"
outd <- file.path(wgs, "autosomes/ngsadmix")
Ks   <- 2:4
border <- "black"   # "white" = hairline white gap between bars; "black" = thin black outline around each bar
pal  <- brewer.pal(12, "Paired")

rd_ids <- function(f) { x <- trimws(readLines(f, warn = FALSE)); x <- x[x != ""]
sub("_clipped_realigned\\.bam$", "", basename(x)) }
best_rep <- function(logs) {            # logs: named by replicate; returns replicate with the highest best like
  ll <- sapply(logs, function(f) { l <- grep("best like", readLines(f, warn = FALSE), value = TRUE)
  if (!length(l)) stop("no 'best like' in ", f)
  as.numeric(sub(".*best like=([-0-9.eE+]+).*", "\\1", l[length(l)])) })
  cat("  log-likelihoods:", paste0("rep", names(ll), "=", round(ll, 1), collapse = ", "), "\n")
  as.integer(names(ll)[which.max(ll)]) }
rd_q <- function(f, ids) { q <- as.matrix(read.table(f)); stopifnot(nrow(q) == length(ids)); rownames(q) <- ids; q }
perms <- function(n) { if (n == 1) return(matrix(1L)); p <- perms(n - 1)
do.call(rbind, lapply(1:n, function(i) cbind(i, p + (p >= i)))) }
# reorder columns of q so they best match ref (ref may have fewer columns; extra columns go last)
match_cols <- function(q, ref) {
  sh <- intersect(rownames(q), rownames(ref)); P <- perms(ncol(q)); best <- -Inf; bp <- NULL
  for (i in seq_len(nrow(P))) { s <- sum(sapply(seq_len(ncol(ref)), function(j) {
    r <- suppressWarnings(cor(q[sh, P[i, j]], ref[sh, j])); if (is.na(r)) 0 else r }))
  if (s > best) { best <- s; bp <- P[i, ] } }
  q[, bp, drop = FALSE] }
align_K <- function(qs) { for (i in seq_along(qs)[-1]) qs[[i]] <- match_cols(qs[[i]], qs[[i - 1]]); qs }

comps <- list(
  All190 = list(
    old_q = function(K, r) file.path(wgs, "ngsadmix/All_Samples/K1_thru_K10/10000iterations_10reps", sprintf("PCA_LDpruned_ngsAdmix_K%d_rep%d_out.qopt", K, r)),
    old_l = function(K, r) file.path(wgs, "ngsadmix/All_Samples/K1_thru_K10/10000iterations_10reps", sprintf("PCA_LDpruned_ngsAdmix_K%d_rep%d_out.log", K, r)),
    new_q = function(K, r) file.path(outd, "All190", sprintf("All190_K%d_rep%d.qopt", K, r)),
    new_l = function(K, r) file.path(outd, "All190", sprintf("All190_K%d_rep%d.log", K, r)),
    old_reps = NULL, new_reps = NULL,
    old_ids = file.path(wgs, "ngsadmix/All_Samples/K1_thru_K10/10000iterations_10reps/For_Barplot/ID_list.txt"),
    new_ids = file.path(wgs, "ngsadmix/All_Samples/K1_thru_K10/10000iterations_10reps/For_Barplot/ID_list.txt"),
    title = "NGSadmix, all 190 samples: original (X included) vs rerun (autosomes only)"),
  Satt = list(
    old_q = function(K, r) file.path(wgs, "ngsadmix/Satt_Only/ForBarplot", sprintf("PCA_LDpruned_SattOnly_K%d_rep%d_out.qopt", K, r)),
    new_q = function(K, r) file.path(outd, "Satt_GOMxATL_ETP_158", sprintf("Satt_GOMxATL_ETP_158_K%d_rep%d.qopt", K, r)),
    old_reps = c(9, 1, 1), new_reps = c(8, 1, 3),
    old_ids = file.path(wgs, "ngsadmix/Satt_Only/ForBarplot/ID_list.txt"),
    new_ids = file.path(outd, "Satt_GOMxATL_ETP_158/bams_Satt_GOMxATL_ETP_158.txt"),
    title = "NGSadmix, S. attenuata (GoM + ATL + ETP): original (X included) vs rerun (autosomes only)")
)

grp_All190 <- function(ids) {
  sp <- trimws(readLines(file.path(wgs, "ngsadmix/All_Samples/K1_thru_K10/10000iterations_10reps/For_Barplot/Sps_list.txt"), warn = FALSE))
  sp <- sp[sp != ""]; oid <- rd_ids(comps$All190$old_ids); stopifnot(length(sp) == length(oid))
  g <- sp[match(ids, oid)]
  g[ids %in% c("1Satt003", "1Satt004", "1Satt005", "1Satt006")] <- "SATT_ETP"   # Pacific S. attenuata
  factor(g, levels = c("SATT_ETP", "SATT", "HYBRID_att", "HYBRID_sus", "HYBRID_fro", "SFRO_eGOMx", "SFRO_wGOMx", "SFRO_sWNA", "SFRO_Oceanic", "SLON")) }
grp_Satt <- function(ids) {
  s <- read.csv(file.path(wgs, "mtDNA/Analyses/SexBias/Satt_GOMxATL_154_samples.csv"), stringsAsFactors = FALSE)
  g <- s$region[match(ids, s$id)]; g[ids %in% c("1Satt003", "1Satt004", "1Satt005", "1Satt006")] <- "ETP"
  if (any(is.na(g))) stop("no region for: ", paste(ids[is.na(g)], collapse = ", "))
  factor(g, levels = c("GoM", "ATL", "ETP")) }

for (nm in names(comps)) {
  cfg <- comps[[nm]]; cat("\n==========", nm, "==========\n")
  ver <- list()
  for (v in c("old", "new")) {
    reps <- cfg[[paste0(v, "_reps")]]
    if (is.null(reps)) {                       # choose best replicate from the logs
      lf <- cfg[[paste0(v, "_l")]]
      if (!all(file.exists(unlist(lapply(Ks, function(K) lf(K, 1:10)))))) { ver <- NULL; break }
      reps <- sapply(Ks, function(K) { cat(v, "K =", K, "\n"); best_rep(setNames(lf(K, 1:10), 1:10)) })
    }
    qf <- mapply(cfg[[paste0(v, "_q")]], Ks, reps)
    if (!all(file.exists(qf)) || !file.exists(cfg[[paste0(v, "_ids")]])) { ver <- NULL; break }
    ids <- rd_ids(cfg[[paste0(v, "_ids")]])
    cat(v, ": ", length(ids), " animals; runs used: ", paste0("K", Ks, " rep", reps, collapse = ", "), "\n", sep = "")
    ver[[v]] <- list(q = align_K(lapply(qf, rd_q, ids = ids)), ids = ids, reps = reps)
  }
  if (is.null(ver)) { cat("Skipping", nm, "(files not found)\n"); next }
  
  for (i in seq_along(Ks)) ver$new$q[[i]] <- match_cols(ver$new$q[[i]], ver$old$q[[i]])
  all_ids <- c(ver$old$ids, setdiff(ver$new$ids, ver$old$ids))
  only <- list(old = setdiff(ver$old$ids, ver$new$ids), new = setdiff(ver$new$ids, ver$old$ids))
  cat("In old only:", if (length(only$old)) only$old else "none", "\nIn new only:", if (length(only$new)) only$new else "none", "\n")
  grp <- if (nm == "All190") grp_All190(all_ids) else grp_Satt(all_ids)
  ord <- all_ids[order(grp, match(all_ids, all_ids))]
  
  # one row per K: original (X) bars on top, rerun (no X) bars directly below; bars drawn as rectangles 0.9 wide,
  # so a white hairline separates neighbouring animals; an animal missing from a version leaves an empty slot
  gap <- 0.06; off <- c(old = 1 + gap, new = 0)
  xi  <- ave(seq_along(ord), grp[match(ord, all_ids)], FUN = seq_along); names(xi) <- ord
  rows <- list()
  for (v in c("old", "new")) for (i in seq_along(Ks)) {
    q <- ver[[v]]$q[[i]]; cs <- t(apply(q, 1, cumsum)); if (ncol(q) == 1) cs <- t(cs)
    for (j in seq_len(ncol(q))) rows[[length(rows) + 1]] <- data.frame(
      id = rownames(q), cluster = factor(j, levels = 1:max(Ks)), K = Ks[i],
      ymin = off[[v]] + cs[, j] - q[, j], ymax = off[[v]] + cs[, j])
  }
  d <- do.call(rbind, rows)
  d$x     <- xi[d$id]
  d$group <- grp[match(d$id, all_ids)]
  d$Klab  <- factor(sprintf("K = %d\nrep %d (orig.)\nrep %d (rerun)", d$K, ver$old$reps[match(d$K, Ks)], ver$new$reps[match(d$K, Ks)]),
                    levels = sprintf("K = %d\nrep %d (orig.)\nrep %d (rerun)", Ks, ver$old$reps, ver$new$reps))
  
  p <- ggplot(d) +
    { if (border == "black")
      geom_rect(aes(xmin = x - 0.5, xmax = x + 0.5, ymin = ymin, ymax = ymax, fill = cluster), colour = "black", linewidth = 0.1)
      else geom_rect(aes(xmin = x - 0.45, xmax = x + 0.45, ymin = ymin, ymax = ymax, fill = cluster)) } +
    facet_grid(Klab ~ group, scales = "free_x", space = "free_x", drop = FALSE) +
    scale_x_continuous(expand = c(0, 0.5)) +
    scale_y_continuous(expand = c(0, 0), breaks = c(0.5, 1.5 + gap), labels = c("rerun\n(no X)", "original\n(X)")) +
    scale_fill_manual(values = pal[1:max(Ks)], guide = "none") +
    labs(x = NULL, y = NULL, title = cfg$title,
         subtitle = paste0("Each K: original run on top, rerun below. Best run per K; clusters colour-matched between versions",
                           if (length(unlist(only))) paste0("; empty slot = animal not in that version (", paste(unlist(only), collapse = ", "), ")") else "", ".")) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_blank(), axis.text.y = element_text(size = 7, hjust = 1), panel.grid = element_blank(),
          panel.spacing.x = unit(1.5, "pt"), panel.spacing.y = unit(10, "pt"),
          strip.text.y = element_text(angle = 0, hjust = 0), strip.text.x = element_text(angle = 90, hjust = 0, size = 8))
  for (ext in c("png", "pdf")) {
    f <- file.path(outd, paste0("ngsadmix_old_vs_new_", nm, "_K2-4", if (border == "black") "_black" else "", ".", ext))
    ggsave(f, p, width = 12, height = 7, dpi = 300, bg = "white"); cat("Saved", f, "\n") }
}
