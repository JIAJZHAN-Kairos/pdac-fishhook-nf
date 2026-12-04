#!/usr/bin/env Rscript
# fishHook (mskilab c9c8587) negative-binomial models for one donor set, chr1-22 + chrX.
# Model as the October 2026 chrX run: 10 z-scored covariates + chrX indicator (plus replication timing,
# below), offset = eligible bases, five SV families (ALL/DEL/DUP/INV/TRA), donor-capped counts (primary) and uncapped breakpoint
# density (sensitivity); exact (unrandomised) NB upper-tail P; BH jointly across the five primary families.
# Changes for the v2 cohort (2026-12-04, PCAWG Rheinbay 2020 rules):
#   * significance: joint five-family q < q_cut (0.1)
#   * replication timing (window mean ENCODE/UW Repli-seq z) is an 11th model covariate
#   * regions: GenomicRanges::reduce(min.gapwidth = merge_gap); merge_gap = 1 joins only overlapping or
#     abutting significant windows (the 50-kb windows overlap by 1 kb, so neighbours always join)
#   * post-filters per region (annotation, not removal):
#       late replication  : mean RT z of the region's eligible breakpoints < rt_late (-0.5) -> fragile-like
#       rearrangement dispersion (RD) of partner ends on a linear genome axis (see region_stats);
#           RD < rd_fusion (0.07) -> fusion-like
#       caller-rate test: Fisher test of carrier fractions, Esvee vs PCAWG-consensus donors
#       otherwise labelled by SV-type composition (deletion-like / duplication-like / mixed)
#       source enrichment : one-sided binomial test per source (breakpoints in region vs set-wide share),
#           the analogue of PCAWG's tumour-type enrichment
# Args: set_name windows.tsv.gz junction_ends.tsv.gz events_hg38.tsv.gz genes.tsv.gz line_elements.38.csv
#       fragile_sites.38.csv drivers.txt q_cut merge_gap rt_late rd_fusion
suppressPackageStartupMessages({ library(fishHook); library(data.table); library(GenomicRanges) })
a <- commandArgs(TRUE)
set_name <- a[1]; q_cut <- as.numeric(a[9]); merge_gap <- as.integer(a[10])
rt_late <- as.numeric(a[11]); rd_fusion <- as.numeric(a[12])
out <- "results"; dir.create(out, showWarnings = FALSE)
rd <- function(p) fread(cmd = paste("gzip -cd", shQuote(p)))
windows <- rd(a[2]); ends <- rd(a[3]); events <- rd(a[4]); genes <- rd(a[5])
l1 <- fread(a[6]); fragile <- fread(a[7]); drivers <- readLines(a[8])
setnames(l1, c("chrom", "start", "end", "type")); setnames(fragile, 1:3, c("chrom", "start", "end"))

keep <- switch(set_name,
  primary = quote(set == "primary"),
  all     = quote(rep(TRUE, .N)),
  esvee   = quote(format == "esvee"),
  pcawg   = quote(format == "pcawg"),
  stop("unknown set ", set_name))
events[, junction := .I - 1L]          # prep_windows numbers junctions 0..n-1 in file order
sel_e <- ends[, eval(keep)]; sel_v <- events[, eval(keep)]
ends <- ends[sel_e]; events <- events[sel_v]
stopifnot(all(ends$junction %in% events$junction))
n_donors <- uniqueN(events$donor)
n_fmt <- c(esvee = uniqueN(events[format == "esvee"]$donor), pcawg = uniqueN(events[format == "pcawg"]$donor))
cat("SET", set_name, "donors", n_donors, "junctions", nrow(events), "\n")

windows <- windows[include_model == 1]
windows[, is_chrX := as.integer(chrom == "chrX")]
ends <- ends[eligible == 1]
families <- c("ALL", "DEL", "DUP", "INV", "TRA")
wg <- GRanges(windows$chrom, IRanges(windows$start0 + 1L, windows$end))
for (family in families) {
  ev <- if (family == "ALL") ends else ends[svtype == family]
  hits <- findOverlaps(wg, GRanges(ev$chrom, IRanges(ev$pos, ev$pos)))
  tab <- data.table(i = queryHits(hits), donor = ev$donor[subjectHits(hits)])
  nraw <- ndon <- integer(nrow(windows))
  x <- tab[, .N, by = i]; nraw[x$i] <- x$N
  x <- tab[, .(N = uniqueN(donor)), by = i]; ndon[x$i] <- x$N
  # independent check by data.table interval join
  w2 <- windows[, .(i = .I, chrom, s = start0 + 1L, e = end)]; setkey(w2, chrom, s, e)
  e2 <- ev[, .(chrom, s = pos, e = pos, donor)]
  j <- foverlaps(e2, w2, type = "within", nomatch = 0L)
  y <- j[, .(n = .N, d = uniqueN(donor)), by = i]
  chk_raw <- chk_don <- integer(nrow(windows)); chk_raw[y$i] <- y$n; chk_don[y$i] <- y$d
  stopifnot(identical(nraw, chk_raw), identical(ndon, chk_don))
  windows[[paste0("breakpoints_", family)]] <- nraw
  windows[[paste0("donors_", family)]] <- ndon
}
covs <- c("mappability_1Mb", "gc_fraction", "gene_density_5Mb", "cpg_fraction", "DNA_fraction", "SINE_fraction",
          "LINE_fraction", "short_tandem_fraction", "long_tandem_fraction", "fragile_fraction", "rt_z_window", "is_chrX")
stopifnot(nrow(windows) > 10000, all(is.finite(as.matrix(windows[, ..covs]))))
cm <- vapply(windows[, ..covs], mean, 0); cs <- vapply(windows[, ..covs], sd, 0); stopifnot(all(cs > 0))
z <- sweep(sweep(as.matrix(windows[, ..covs]), 2, cm, "-"), 2, cs, "/"); colnames(z) <- paste0("z_", covs)
stopifnot(qr(cbind(1, z))$rank == ncol(z) + 1)

results <- list(); summaries <- list(); warn_rows <- list()
for (mode in c("donor_capped", "breakpoint_density")) for (family in families) {
  label <- paste(mode, family, sep = ".")
  key <- paste0(if (mode == "donor_capped") "donors_" else "breakpoints_", family)
  gr <- GRanges(windows$chrom, IRanges(windows$start0 + 1L, windows$end))
  gr$count <- windows[[key]]; gr$eligible <- windows$eligible; gr$query.id <- seq_len(nrow(windows))
  mcols(gr) <- cbind(mcols(gr), DataFrame(z))
  warns <- character()
  fit <- withCallingHandlers(fishHook::score.hypotheses(gr, covariates = colnames(z), nb = TRUE, return.model = TRUE,
           iter = 200, seed = 42, p.randomized = FALSE, verbose = FALSE),
         warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  stopifnot(inherits(fit, "negbin"), isTRUE(fit$converged), is.finite(fit$theta), fit$theta > 0)
  sc <- fishHook::score.hypotheses(gr, covariates = colnames(z), model = fit, nb = TRUE, seed = 42,
                                   p.randomized = FALSE, verbose = FALSE)
  stopifnot(all(is.finite(sc$count.pred)), all(sc$count.pred > 0))
  p <- pnbinom(sc$count - 1, mu = sc$count.pred, size = fit$theta, lower.tail = FALSE)
  stopifnot(all(is.finite(p)), isTRUE(all.equal(as.numeric(sc$p), signif(p, 2), check.attributes = FALSE)))
  res <- copy(windows)
  res[, `:=`(set = set_name, mode = mode, sv_family = family, count = as.integer(sc$count),
             expected = as.numeric(sc$count.pred), observed_expected = as.numeric(sc$count / sc$count.pred),
             p_exact = p, q_within_family = p.adjust(p, "BH"), q_across_five = NA_real_)]
  results[[label]] <- res
  set.seed(42)
  lower <- pnbinom(sc$count, mu = sc$count.pred, size = fit$theta, lower.tail = FALSE)
  rnd <- runif(length(p), lower, p)
  summaries[[label]] <- data.table(set = set_name, model = label, mode, sv_family = family, windows = nrow(res),
    donors = n_donors, theta = fit$theta, converged = fit$converged, total_count = sum(res$count),
    max_count = max(res$count), lambda_randomized = median(qchisq(pmax(1e-15, 1 - rnd), 1)) / qchisq(0.5, 1),
    warning_count = length(warns))
  if (length(warns)) warn_rows[[label]] <- data.table(model = label, warning = unique(warns))
  fwrite(as.data.table(summary(fit)$coefficients, keep.rownames = "term"),
         file.path(out, paste0(label, ".coefficients.tsv")), sep = "\t")
  png(file.path(out, paste0(label, ".QQ.png")), width = 1800, height = 900, res = 150)
  par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
  for (what in c("conservative", "randomized diagnostic")) {
    pv <- if (what == "conservative") p else rnd
    plot(-log10(ppoints(length(pv))), -log10(pmax(sort(pv), 1e-300)), pch = 20, cex = 0.35,
         xlab = "Expected -log10(P)", ylab = "Observed -log10(P)", main = paste(set_name, label, what, sep = "\n"))
    abline(0, 1, col = "red", lty = 2)
  }
  dev.off()
  cat("MODEL", label, "theta", round(fit$theta, 3), "\n")
}
for (mode in c("donor_capped", "breakpoint_density")) {
  labs <- paste(mode, families, sep = ".")
  qq <- p.adjust(unlist(lapply(results[labs], `[[`, "p_exact")), "BH")
  for (i in seq_along(labs)) results[[labs[i]]][, q_across_five := qq[seq_len(nrow(windows)) + (i - 1) * nrow(windows)]]
}
summ <- rbindlist(summaries)
summ[, sig_windows := vapply(model, function(l) sum(results[[l]]$q_across_five < q_cut), 0L)]
fwrite(summ, file.path(out, "model_summary.tsv"), sep = "\t")
if (length(warn_rows)) fwrite(rbindlist(warn_rows), file.path(out, "model_warnings.tsv"), sep = "\t")
allres <- rbindlist(results)
fwrite(allres[, .(set, mode, sv_family, window_id, chrom, start0, end, count, expected, observed_expected,
                  p_exact, q_within_family, q_across_five)], file.path(out, "all_windows.tsv.gz"), sep = "\t")

## regions + filters
ev_by_j <- events[, .(junction, donor, source, svtype, chr1, pos1, chr2, pos2)]
setkey(ev_by_j, junction)
src_levels <- sort(unique(events$source))
gene_gr <- GRanges(genes$chrom, IRanges(genes$start + 1L, genes$end))
l1_gr <- GRanges(l1$chrom, IRanges(l1$start, l1$end))
fr_gr <- GRanges(fragile$chrom, IRanges(fragile$start, fragile$end))
region_stats <- function(rgr, ev_ends, ev_all_ends) {
  # ev_ends: eligible ends of the family (in this set); ev_all_ends: same, whole genome (for source shares)
  ov <- findOverlaps(rgr, GRanges(ev_ends$chrom, IRanges(ev_ends$pos, ev_ends$pos)))
  share <- ev_all_ends[, .N, by = source][, .(source, r = N / sum(N))]
  rbindlist(lapply(seq_along(rgr), function(i) {
    e <- ev_ends[subjectHits(ov)[queryHits(ov) == i]]
    j <- ev_by_j[J(unique(e$junction))]
    # rearrangement dispersion of the partner ends. PCAWG: MAD(span)/median(span) with span = 1e9 for
    # inter-chromosomal junctions; taken literally that is 0 for any all-translocation locus, so here
    # partner ends are placed on one linear axis (chromosome index * 1e9 + position) and
    # RD = MAD(partner) / median(|partner - here|); for intra-chromosomal junctions this is the PCAWG span form.
    here_end <- ifelse(j$chr1 == as.character(seqnames(rgr)[i]) & j$pos1 >= start(rgr)[i] & j$pos1 <= end(rgr)[i], 1L, 2L)
    pc <- ifelse(here_end == 1L, j$chr2, j$chr1); pp <- ifelse(here_end == 1L, j$pos2, j$pos1)
    hp <- ifelse(here_end == 1L, j$pos1, j$pos2)
    lin <- function(ch, p) match(ch, paste0("chr", c(1:22, "X", "Y"))) * 1e9 + as.numeric(p)
    pl <- lin(pc, pp); hl <- lin(as.character(seqnames(rgr)[i]), hp)
    span <- abs(pl - hl)
    rd_score <- if (length(pl) >= 2 && median(span) > 0) mad(pl) / median(span) else NA_real_
    pbin <- paste(pc, pp %/% 1e6)
    top1mb <- if (length(pbin)) max(table(pbin)) / length(pbin) else NA_real_
    rt <- mean(e$rt_z, na.rm = TRUE)
    st <- j[, .N, by = svtype]; frac <- function(t) { x <- st[svtype == t]$N; if (length(x)) x / nrow(j) else 0 }
    cls <- if (is.finite(rt) && rt < rt_late) "fragile_like_late_replication" else
           if (is.finite(rd_score) && rd_score < rd_fusion) "fusion_like_low_RD" else
           if (frac("DEL") >= 0.5) "deletion_like" else if (frac("DUP") >= 0.5) "duplication_like" else "mixed_dispersed"
    # source enrichment (binomial, one-sided), on breakpoints
    se <- e[, .N, by = source]
    enr <- sapply(src_levels, function(s) {
      k <- se[source == s]$N; k <- if (length(k)) k else 0L
      r <- share[source == s]$r; r <- if (length(r)) r else 0
      if (k == 0) 1 else pbinom(k - 1, nrow(e), r, lower.tail = FALSE)
    })
    dn <- e[, .(d = uniqueN(donor)), by = source]
    fz <- e[, .(d = uniqueN(donor)), by = format]
    ce <- fz[format == "esvee"]$d; ce <- if (length(ce)) ce else 0L
    cp <- fz[format == "pcawg"]$d; cp <- if (length(cp)) cp else 0L
    fisher_p <- if (n_fmt[["esvee"]] > 0 && n_fmt[["pcawg"]] > 0)
      fisher.test(matrix(c(ce, n_fmt[["esvee"]] - ce, cp, n_fmt[["pcawg"]] - cp), 2))$p.value else NA_real_
    g <- genes[subjectHits(findOverlaps(rgr[i], gene_gr))]
    pc <- unique(g[gene_type == "protein_coding"]$gene_name)
    row <- data.table(donors = uniqueN(e$donor), eligible_breakpoints = nrow(e), junctions = nrow(j),
      mean_rt_z = rt, rd_score = rd_score, partner_top1Mb_frac = top1mb,
      frac_DEL = frac("DEL"), frac_DUP = frac("DUP"), frac_INV = frac("INV"), frac_TRA = frac("TRA"),
      region_class = cls, late_replication_flag = is.finite(rt) && rt < rt_late,
      L1_source_overlap = overlapsAny(rgr[i], l1_gr), HMF_fragile_overlap = overlapsAny(rgr[i], fr_gr),
      top_enriched_source = names(which.min(enr)), top_source_binom_p = min(enr),
      carriers_esvee = ce, carriers_pcawg = cp, carrier_frac_esvee = ce / max(n_fmt[["esvee"]], 1),
      carrier_frac_pcawg = cp / max(n_fmt[["pcawg"]], 1), caller_rate_fisher_p = fisher_p,
      genes = paste(unique(g$gene_name), collapse = ";"), protein_coding_genes = paste(pc, collapse = ";"),
      known_PDAC_drivers = paste(intersect(pc, drivers), collapse = ";"))
    for (s in src_levels) {
      x <- dn[source == s]$d
      row[[paste0("donors_", s)]] <- if (length(x)) x else 0L
      row[[paste0("enrich_p_", s)]] <- enr[[s]]
    }
    row
  }), fill = TRUE)
}
reg <- list(); n_reg <- 0L
for (family in families) {
  res <- results[[paste0("donor_capped.", family)]]
  sig <- res[q_across_five < q_cut]
  if (!nrow(sig)) next
  sg <- GRanges(sig$chrom, IRanges(sig$start0 + 1L, sig$end))
  mg <- reduce(sg, min.gapwidth = merge_gap)
  fe <- if (family == "ALL") ends else ends[svtype == family]
  st <- region_stats(mg, fe, fe)
  wo <- findOverlaps(mg, sg)
  best <- data.table(i = queryHits(wo), p = sig$p_exact[subjectHits(wo)], q = sig$q_across_five[subjectHits(wo)],
                     oe = sig$observed_expected[subjectHits(wo)])[, .(sig_windows = .N, best_p = min(p), best_q = min(q),
                     max_obs_exp = max(oe)), by = i][order(i)]
  ids <- sprintf("%s_%s_%03d", set_name, family, seq_along(mg))
  reg[[family]] <- cbind(data.table(region_id = ids, set = set_name, sv_family = family,
    chrom = as.character(seqnames(mg)), start = start(mg), end = end(mg), width = width(mg)),
    best[, -"i"], st)
}
regions <- rbindlist(reg, fill = TRUE)
fwrite(regions, file.path(out, "regions_by_family.tsv"), sep = "\t")

# union across the five families (same merge rule), filters on ALL breakpoints
sig_all <- rbindlist(lapply(families, function(f) results[[paste0("donor_capped.", f)]][q_across_five < q_cut,
             .(chrom, start0, end, sv_family, p_exact, q_across_five)]))
if (nrow(sig_all)) {
  sg <- GRanges(sig_all$chrom, IRanges(sig_all$start0 + 1L, sig_all$end))
  mg <- reduce(sg, min.gapwidth = merge_gap)
  wo <- findOverlaps(mg, sg)
  fam <- data.table(i = queryHits(wo), f = sig_all$sv_family[subjectHits(wo)], q = sig_all$q_across_five[subjectHits(wo)],
                    p = sig_all$p_exact[subjectHits(wo)])[, .(families = paste(sort(unique(f)), collapse = ","),
                    window_tests = .N, best_p = min(p), best_q = min(q)), by = i][order(i)]
  st <- region_stats(mg, ends, ends)
  union <- cbind(data.table(union_id = sprintf("%s_U%03d", set_name, seq_along(mg)), set = set_name,
    chrom = as.character(seqnames(mg)), start = start(mg), end = end(mg), width = width(mg)), fam[, -"i"], st)
  fwrite(union, file.path(out, "regions_union.tsv"), sep = "\t")
} else union <- data.table()

## Manhattan
sizes <- windows[, .(size = max(end)), by = chrom]
sizes[, chrom := factor(chrom, levels = c(paste0("chr", 1:22), "chrX"))]; setorder(sizes, chrom)
sizes[, offset := c(0, head(cumsum(as.numeric(size)), -1))]
png(file.path(out, "donor_capped_five_families.Manhattan.png"), width = 2400, height = 2000, res = 150)
par(mfrow = c(5, 1), mar = c(2, 4, 2, 1))
for (family in families) {
  res <- results[[paste0("donor_capped.", family)]]
  xx <- (res$start0 + res$end) / 2 + sizes$offset[match(res$chrom, as.character(sizes$chrom))]
  ci <- as.integer(factor(res$chrom, levels = levels(sizes$chrom)))
  col <- ifelse(res$q_across_five < q_cut, "#B2182B", ifelse(ci %% 2, "#4C78A8", "#9DA3A8"))
  plot(xx, -log10(pmax(res$p_exact, 1e-300)), col = col, pch = 20, cex = 0.35, xaxt = "n", xlab = "",
       ylab = "-log10(P)", main = paste(set_name, "donor-capped", family))
  axis(1, at = sizes$offset + sizes$size / 2, labels = sub("chr", "", sizes$chrom), cex.axis = 0.7)
}
dev.off()
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
stopifnot(nrow(summ) == 10L, all(summ$converged))
writeLines(c(paste0("SET=", set_name), paste0("DONORS=", n_donors), paste0("TESTED_WINDOWS=", nrow(windows)),
             paste0("Q_CUT=", q_cut), paste0("MERGE_GAP=", merge_gap),
             paste0("SIG_WINDOW_TESTS=", sum(summ[mode == "donor_capped"]$sig_windows)),
             paste0("FAMILY_REGIONS=", nrow(regions)), paste0("UNION_REGIONS=", nrow(union)), "STATUS=COMPLETE"),
           file.path(out, "RUN_COMPLETE.txt"))
cat("RUN_COMPLETE", set_name, "\n")
