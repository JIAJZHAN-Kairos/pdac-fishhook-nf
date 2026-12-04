#!/usr/bin/env Rscript
# Cross-set concordance for the regions of each main set (default all, primary). For each region of a main
# set (family-level and union) and each other set: does the region contain a significant window
# (joint q < q_cut) in that set (same family for family-level regions; any family for union regions),
# and the smallest P there.
# Source-consistency label (from the two single-caller strata esvee / pcawg):
#   both_strata_q      : significant in both strata
#   both_strata_p05    : nominal P < 0.05 in both, significant in at most one
#   esvee_only / pcawg_only : nominal P < 0.05 only in that stratum
#   neither_stratum    : P >= 0.05 in both
# Args: main_sets(comma-separated) q_cut dir_set1 [dir_set2 ...]   (each dir holds a set's results/)
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
rf <- function(p) if (file.exists(p) && file.size(p) > 0) fread(p) else data.table()
a <- commandArgs(TRUE); mains <- strsplit(a[1], ",")[[1]]; q_cut <- as.numeric(a[2]); dirs <- a[-(1:2)]
sets <- sub("^results_", "", basename(dirs)); names(dirs) <- sets
stopifnot(all(mains %in% sets))
win <- rbindlist(lapply(dirs, function(d) fread(cmd = paste("gzip -cd", shQuote(file.path(d, "all_windows.tsv.gz"))))))
win <- win[mode == "donor_capped"]
annot <- function(reg, by_family, primary) {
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
  if (all(c("esvee", "pcawg") %in% sets)) {
    e_q <- reg$esvee_sig; p_q <- reg$pcawg_sig
    e_p <- !is.na(reg$esvee_min_p) & reg$esvee_min_p < 0.05
    p_p <- !is.na(reg$pcawg_min_p) & reg$pcawg_min_p < 0.05
    reg[, source_consistency := fifelse(e_q & p_q, "both_strata_q", fifelse(e_p & p_p, "both_strata_p05",
                                 fifelse(e_p, "esvee_only", fifelse(p_p, "pcawg_only", "neither_stratum"))))]
  }
  reg
}
for (primary in mains) {
  fam <- annot(rf(file.path(dirs[[primary]], "regions_by_family.tsv")), TRUE, primary)
  uni_path <- file.path(dirs[[primary]], "regions_union.tsv")
  uni <- annot(rf(uni_path), FALSE, primary)
  # region category of each primary union region (first rule that applies):
  #   C_L1_source_element_ESVEE_only : overlaps a known L1 source element, no PCAWG-consensus carrier and
  #                                    caller-rate Fisher P < 0.05
  #   B_fragile_like_late_RT          : late-replication filter (region_class fragile_like_late_replication)
  #   A_caller_consistent             : P < 0.05 in both single-caller strata (esvee and pcawg)
  #   D_weak_single_stratum          : everything else (signal in at most one stratum, or driven by ICGC donors)
  if (nrow(uni) && "source_consistency" %in% names(uni)) {
    uni[, category := fifelse(as.logical(L1_source_overlap) & carriers_pcawg == 0 & caller_rate_fisher_p < 0.05,
                       "C_L1_source_element_ESVEE_only",
                       fifelse(region_class == "fragile_like_late_replication", "B_fragile_like_late_RT",
                       fifelse(source_consistency %in% c("both_strata_q", "both_strata_p05"), "A_caller_consistent",
                               "D_weak_single_stratum")))]
    fwrite(uni[order(category, best_q)], paste0(primary, "_union_final.tsv"), sep = "\t")
  }
  fwrite(fam, paste0(primary, "_regions_by_family_concordance.tsv"), sep = "\t")
  fwrite(uni, paste0(primary, "_regions_union_concordance.tsv"), sep = "\t")
  if (nrow(uni) && "source_consistency" %in% names(uni)) {
    x <- uni[, .N, by = .(source_consistency, region_class)][order(source_consistency, region_class)]
    fwrite(x, paste0(primary, "_union_consistency_by_class.tsv"), sep = "\t"); print(x)
  }
}
summ <- rbindlist(lapply(dirs, function(d) fread(file.path(d, "model_summary.tsv"))))
fwrite(summ, "model_summary_all_sets.tsv", sep = "\t")
cnt <- rbindlist(lapply(sets, function(s) {
  u <- file.path(dirs[[s]], "regions_union.tsv"); f <- rf(file.path(dirs[[s]], "regions_by_family.tsv"))
  data.table(set = s, sig_window_tests = sum(summ[set == s & mode == "donor_capped"]$sig_windows),
             family_regions = nrow(f), union_regions = nrow(rf(u)))
}))
fwrite(cnt, "set_counts.tsv", sep = "\t")
print(cnt)
