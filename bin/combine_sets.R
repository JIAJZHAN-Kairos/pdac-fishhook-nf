#!/usr/bin/env Rscript
# Cross-set concordance for the primary set's regions. For each primary region (family-level and union)
# and each other set: does the region contain a significant window (joint q < q_cut) in that set
# (same family for family-level regions; any family for union regions), and the smallest P there.
# Source-consistency label (from the two single-caller strata esvee324 / pcawg177):
#   both_strata_q      : significant in both strata
#   both_strata_p05    : nominal P < 0.05 in both, significant in at most one
#   esvee_only / pcawg_only : nominal P < 0.05 only in that stratum
#   neither_stratum    : P >= 0.05 in both
# Args: primary_set q_cut dir_set1 [dir_set2 ...]   (each dir holds a set's results/)
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
a <- commandArgs(TRUE); primary <- a[1]; q_cut <- as.numeric(a[2]); dirs <- a[-(1:2)]
sets <- sub("^results_", "", basename(dirs)); names(dirs) <- sets
stopifnot(primary %in% sets)
win <- rbindlist(lapply(dirs, function(d) fread(cmd = paste("gzip -cd", shQuote(file.path(d, "all_windows.tsv.gz"))))))
win <- win[mode == "donor_capped"]
annot <- function(reg, by_family) {
  if (!nrow(reg)) return(reg)
  rg <- GRanges(reg$chrom, IRanges(reg$start, reg$end))
  for (s in setdiff(sets, primary)) {
    w <- win[set == s]
    wg <- GRanges(w$chrom, IRanges(w$start0 + 1L, w$end))
    ov <- findOverlaps(rg, wg)
    d <- data.table(i = queryHits(ov), f = w$sv_family[subjectHits(ov)], p = w$p_exact[subjectHits(ov)],
                    q = w$q_across_five[subjectHits(ov)])
    if (by_family) d <- d[f == reg$sv_family[i]]
    agg <- d[, .(min_p = min(p), min_q = min(q)), by = i]
    mp <- mq <- rep(NA_real_, nrow(reg)); mp[agg$i] <- agg$min_p; mq[agg$i] <- agg$min_q
    reg[[paste0(s, "_min_p")]] <- mp; reg[[paste0(s, "_min_q")]] <- mq
    reg[[paste0(s, "_sig")]] <- !is.na(mq) & mq < q_cut
  }
  if (all(c("esvee324", "pcawg177") %in% sets)) {
    e_q <- reg$esvee324_sig; p_q <- reg$pcawg177_sig
    e_p <- !is.na(reg$esvee324_min_p) & reg$esvee324_min_p < 0.05
    p_p <- !is.na(reg$pcawg177_min_p) & reg$pcawg177_min_p < 0.05
    reg[, source_consistency := fifelse(e_q & p_q, "both_strata_q", fifelse(e_p & p_p, "both_strata_p05",
                                 fifelse(e_p, "esvee_only", fifelse(p_p, "pcawg_only", "neither_stratum"))))]
  }
  reg
}
fam <- annot(fread(file.path(dirs[[primary]], "regions_by_family.tsv")), TRUE)
uni_path <- file.path(dirs[[primary]], "regions_union.tsv")
uni <- if (file.exists(uni_path)) annot(fread(uni_path), FALSE) else data.table()
fwrite(fam, "primary_regions_by_family_concordance.tsv", sep = "\t")
fwrite(uni, "primary_regions_union_concordance.tsv", sep = "\t")
summ <- rbindlist(lapply(dirs, function(d) fread(file.path(d, "model_summary.tsv"))))
fwrite(summ, "model_summary_all_sets.tsv", sep = "\t")
cnt <- rbindlist(lapply(sets, function(s) {
  u <- file.path(dirs[[s]], "regions_union.tsv"); f <- fread(file.path(dirs[[s]], "regions_by_family.tsv"))
  data.table(set = s, sig_window_tests = sum(summ[set == s & mode == "donor_capped"]$sig_windows),
             family_regions = nrow(f), union_regions = if (file.exists(u)) nrow(fread(u)) else 0L)
}))
fwrite(cnt, "set_counts.tsv", sep = "\t")
print(cnt)
if (nrow(uni) && "source_consistency" %in% names(uni)) {
  x <- uni[, .N, by = .(source_consistency, region_class)][order(source_consistency, region_class)]
  fwrite(x, "primary_union_consistency_by_class.tsv", sep = "\t"); print(x)
}
