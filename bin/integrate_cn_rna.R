#!/usr/bin/env Rscript
# CN / RNA integration of the fishHook v2 primary hotspots (design follows the Oct 2026 380-donor integration,
# Result/fishhook_380_integrated_20261027/analysis_plan.md).
#
# Candidate contrasts: every protein-coding GENCODE v41 gene overlapping a significant family-specific region
# (primary set, joint q < 0.1) x that SV family. Exposure of a donor (primary set: ESVEE + PCAWG consensus,
# junctions after the cross-donor identical-junction filter):
#   ALL / INV / TRA : a junction of that family with a breakpoint inside the gene body
#   DEL             : a deletion interval overlapping a coding exon (CDS)
#   DUP             : a tandem-duplication interval containing the whole gene (dosage exposure)
# The donor's breakpoint need not lie inside the discovery window.
#
# RNA  : edgeR TMM + limma-voom, design ~ RNA batch + purity + log1p(SV burden) + exposure, voom weights
#        re-estimated for every distinct exposure vector over the whole expressed transcriptome; >= 5 exposed and
#        >= 10 control RNA donors; BH jointly over all testable gene-family contrasts.
# CN   : lm(log2((gene CN + 0.1) / (ploidy + 0.1)) ~ exposure + SV source + purity + log1p(SV burden)) over all
#        primary WGS donors with CN; BH over CN-testable contrasts.
# Sensitivities (each its own BH family): CN-adjusted RNA (voom E and weights, gene CN added), PurIST-adjusted
#        voom refit, log2(CPM + 1) OLS, L1-source-excluded refit (junctions with an end within 1 kb of a known
#        L1 source element dropped), within-batch estimates (>= 3 exposed, >= 10 controls).
# Donor set (set=primary | all): primary = ESVEE + PCAWG consensus (manifest set primary); all = every donor.
# Donors without purity (ICGC-only) enter neither the RNA nor the CN model, but their junctions are kept
# (the candidate regions come from that set's fishHook run).
# chrX genes: sex is added to every RNA and CN model (PURPLE sex call where available, otherwise
# XIST vs chrY-gene expression).
# Args: key=value (see the arg() calls).
suppressPackageStartupMessages({ library(data.table); library(limma); library(edgeR); library(parallel) })
a <- commandArgs(TRUE)
arg <- function(k) { v <- sub(paste0("^", k, "="), "", grep(paste0("^", k, "="), a, value = TRUE)); stopifnot(length(v) == 1L); v }
P <- list(min_exp = 5L, min_ctl = 10L, min_exp_batch = 3L, q = 0.05, l1_pad = 1000L, homdel = 0.5, l1_keep = 0.5)
cores <- as.integer(arg("cores"))
dir.create("results", showWarnings = FALSE)
out <- function(x, f) fwrite(x, file.path("results", f), sep = "\t", na = "NA")
val <- list()
put <- function(k, v) { val[[k]] <<- as.character(v); message(k, ": ", paste(v, collapse = " ")) }
gz <- function(f) paste("gzip -dc", shQuote(f))

## ---- donors, junctions, SV burden ---------------------------------------------------------------------------
dset <- arg("set"); stopifnot(dset %in% c("primary", "all"))
keep_set <- if (dset == "primary") "primary" else c("primary", "sensitivity")
man <- unique(fread(arg("sv_manifest"))[set %in% keep_set, .(donor, source)])  # PT1090/PT1094: two PCAWG aliquots, pooled
stopifnot(!anyDuplicated(man$donor))
ev <- fread(cmd = gz(arg("events")))[set %in% keep_set & donor %in% man$donor]
ev[, jid := .I]
bur <- ev[, .N, by = donor]
man[, sv_burden := bur$N[match(donor, bur$donor)]]
man[is.na(sv_burden), sv_burden := 0L]
put("donor_set", dset); put("set_donors", nrow(man)); put("set_junctions", nrow(ev))

## ---- purity / ploidy -----------------------------------------------------------------------------------------
cdir <- arg("cov_dir")
cm <- fread(file.path(cdir, "cov_manifest.tsv"))[patient %in% man$donor]
stopifnot(!anyDuplicated(cm$patient))
man <- merge(man, cm[, .(donor = patient, cn_type, cn_key)], by = "donor", all.x = TRUE)
man[is.na(cn_type), cn_type := "none"]
pur <- rbindlist(lapply(man[cn_type == "purple", cn_key], function(s) {
  p <- fread(file.path(cdir, "purple_purity", paste0(s, ".purple.purity.tsv")))
  sx <- if ("gender" %in% names(p)) p$gender[1] else if ("sex" %in% names(p)) p$sex[1] else NA_character_
  data.table(cn_key = s, purity = p$purity[1], ploidy = p$ploidy[1], sex_purple = sx)
}))
pp <- fread(cmd = gz(file.path(cdir, "pcawg/consensus.20170217.purity.ploidy.txt.gz")))
pp <- pp[samplename %in% man[cn_type == "pcawg", cn_key], .(cn_key = samplename, purity, ploidy)]
pur <- rbind(pur, pp, fill = TRUE)
stopifnot(!anyDuplicated(pur$cn_key))
man <- merge(man, pur, by = "cn_key", all.x = TRUE)
man[, lb := log1p(sv_burden)]
put("donors_with_purity", sum(is.finite(man$purity)))

## ---- genes ---------------------------------------------------------------------------------------------------
gt <- fread(cmd = paste(gz(arg("gtf")), "| awk -F'\\t' '$3==\"gene\" || $3==\"CDS\"'"), header = FALSE, sep = "\t", quote = "")
gt <- gt[V1 %in% paste0("chr", c(1:22, "X"))]
gt[, `:=`(gene_id = sub('.*gene_id "([^"]+)".*', "\\1", V9), symbol = sub('.*gene_name "([^"]+)".*', "\\1", V9),
          gene_type = sub('.*gene_type "([^"]+)".*', "\\1", V9))]
gt <- gt[!grepl("_PAR_Y", gene_id)]
genes <- unique(gt[V3 == "gene" & gene_type == "protein_coding", .(gene_id, symbol, chrom = V1, start = V4, end = V5)])
rm(gt); invisible(gc())

## ---- candidate gene x family contrasts ------------------------------------------------------------------------
reg <- fread(arg("regions"))
uni <- fread(arg("union_final"))
rg <- reg[, .(region_id, family = sv_family, chrom, start, end, region_class, late_replication_flag,
              L1_source_overlap = as.logical(L1_source_overlap), HMF_fragile_overlap, region_best_q = best_q)]
u <- uni[, .(union_id, category, chrom, start, end)]
setkey(u, chrom, start, end)
rgu <- foverlaps(rg, u, by.x = c("chrom", "start", "end"), nomatch = NA)
stopifnot(!anyDuplicated(rgu$region_id), !anyNA(rgu$union_id))
rg <- merge(rg, rgu[, .(region_id, union_id, category)], by = "region_id")
gk <- copy(genes); setkey(gk, chrom, start, end)
pairs <- foverlaps(rg, gk, by.x = c("chrom", "start", "end"), nomatch = 0L)
pairs <- pairs[, .(gene_id, symbol, family, chrom, gene_start = start, gene_end = end, region_id, union_id, category,
                   region_start = i.start, region_end = i.end, region_class, late_replication_flag, L1_source_overlap,
                   HMF_fragile_overlap, region_best_q)]
pairs <- pairs[order(gene_id, family, region_best_q)][!duplicated(pairs[order(gene_id, family, region_best_q), .(gene_id, family)])]
put("family_regions", nrow(rg)); put("candidate_contrasts", nrow(pairs)); put("candidate_genes", uniqueN(pairs$gene_id))
cg <- genes[gene_id %in% pairs$gene_id]
cds <- unique(fread(cmd = paste(gz(arg("gtf")), "| awk -F'\\t' '$3==\"CDS\"'"), header = FALSE, sep = "\t", quote = "")[
  , .(gene_id = sub('.*gene_id "([^"]+)".*', "\\1", V9), chrom = V1, start = V4, end = V5)][gene_id %in% cg$gene_id])

## ---- exposures ------------------------------------------------------------------------------------------------
expose <- function(e) {
  bp <- rbind(e[, .(jid, donor, svtype, chrom = chr1, start = pos1, end = pos1)],
              e[, .(jid, donor, svtype, chrom = chr2, start = pos2, end = pos2)])
  g <- copy(cg); setkey(g, chrom, start, end)
  hb <- unique(foverlaps(bp, g, nomatch = 0L)[, .(jid, donor, svtype, gene_id)])
  x <- copy(cds); setkey(x, chrom, start, end)
  dl <- e[svtype == "DEL" & chr1 == chr2, .(jid, donor, chrom = chr1, start = pmin(pos1, pos2), end = pmax(pos1, pos2))]
  del <- unique(foverlaps(dl, x, nomatch = 0L)[, .(jid, donor, gene_id)])
  du <- e[svtype == "DUP" & chr1 == chr2, .(jid, donor, chrom = chr1, start = pmin(pos1, pos2), end = pmax(pos1, pos2))]
  setkey(du, chrom, start, end)
  dup <- foverlaps(cg[, .(gene_id, chrom, start, end)], du, type = "within", nomatch = 0L)[, .(jid, donor, gene_id)]
  rbind(hb[, .(jid, donor, gene_id, family = "ALL")], hb[svtype == "INV", .(jid, donor, gene_id, family = "INV")],
        hb[svtype == "TRA", .(jid, donor, gene_id, family = "TRA")], del[, .(jid, donor, gene_id, family = "DEL")],
        dup[, .(jid, donor, gene_id, family = "DUP")])
}
l1 <- fread(arg("line_sources"))[, .(chrom = Chromosome, start = PosStart - P$l1_pad, end = PosEnd + P$l1_pad)]
setkey(l1, chrom, start, end)
endhit <- function(ch, p) { x <- data.table(k = seq_along(ch), chrom = ch, start = p, end = p); unique(foverlaps(x, l1, nomatch = 0L)$k) }
ev[, l1_linked := FALSE]
ev[endhit(ev$chr1, ev$pos1), l1_linked := TRUE]
ev[endhit(ev$chr2, ev$pos2), l1_linked := TRUE]
put("l1_linked_junctions", sum(ev$l1_linked))

links <- merge(expose(ev), pairs[, .(gene_id, family)], by = c("gene_id", "family"))
links <- merge(links, ev[, .(jid, sv_id, svtype, chr1, pos1, chr2, pos2, l1_linked)], by = "jid")
links[, symbol := cg$symbol[match(gene_id, cg$gene_id)]]
out(links[order(symbol, family, donor)], "gene_family_event_links.tsv.gz")
exp_all <- links[, .(donors = list(unique(donor))), by = .(gene_id, family)]
exp_nol1 <- links[l1_linked == FALSE, .(donors = list(unique(donor))), by = .(gene_id, family)]
getd <- function(tab, g, f) { r <- tab[gene_id == g & family == f]; if (nrow(r)) r$donors[[1]] else character() }

## ---- gene CN (candidate genes) --------------------------------------------------------------------------------
csym <- unique(cg$symbol)
cnp <- rbindlist(lapply(which(man$cn_type == "purple"), function(i) {
  x <- fread(file.path(cdir, "purple_cnv_gene", paste0(man$cn_key[i], ".purple.cnv.gene.tsv")),
             select = c("gene", "minCopyNumber", "maxCopyNumber"))[gene %in% csym]
  x[, .(cn = mean(pmax((minCopyNumber + maxCopyNumber) / 2, 0)), homdel = mean(minCopyNumber < P$homdel) >= 0.5),
    by = .(symbol = gene)][, donor := man$donor[i]]
}))
pcf <- file.path(cdir, "pcawg/all_samples.consensus_CN.by_gene.170214.txt.gz")
pk <- man[cn_type == "pcawg", .(donor, cn_key)]
hdr <- names(fread(cmd = paste(gz(pcf), "| head -1")))
x <- fread(cmd = gz(pcf), select = c("Gene Symbol", intersect(pk$cn_key, hdr)))
setnames(x, "Gene Symbol", "symbol")
x[, symbol := sub("\\|.*", "", symbol)]
x <- melt(x[symbol %in% csym], id.vars = "symbol", variable.name = "cn_key", value.name = "cn", variable.factor = FALSE)
x <- x[is.finite(cn)]
x <- merge(x, pk, by = "cn_key")[, .(cn = mean(pmax(cn, 0)), homdel = mean(cn < P$homdel) >= 0.5), by = .(donor, symbol)]
gcn <- rbind(cnp, x, use.names = TRUE)
gcn <- merge(gcn, man[, .(donor, ploidy)], by = "donor")
gcn[, lcn := log2((cn + 0.1) / (ploidy + 0.1))]
out(gcn, "gene_cn_candidates.tsv.gz")
put("pcawg_cn_samples_found", length(intersect(pk$cn_key, hdr)))
put("candidate_symbols_without_pcawg_cn", paste(setdiff(csym, x$symbol), collapse = ","))

## ---- RNA ------------------------------------------------------------------------------------------------------
ss <- fread(arg("rna_sheet"))[patient %in% man$donor]
stopifnot(!anyDuplicated(ss$patient))
cnt <- fread(cmd = gz(arg("counts")))
setnames(cnt, 1, "symbol")
ss <- ss[col %in% names(cnt)]
mat <- as.matrix(cnt[, ss$col, with = FALSE]); rownames(mat) <- cnt$symbol
stopifnot(!anyDuplicated(rownames(mat)))
rm(cnt); invisible(gc())
s <- merge(ss[, .(donor = patient, col, batch, tissue)], man, by = "donor")
s <- s[match(ss$col, col)]
# RNA sex: female if XIST log2 CPM exceeds the mean of the chrY genes present
ygenes <- intersect(c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY"), rownames(mat))
stopifnot("XIST" %in% rownames(mat), length(ygenes) >= 3)
lc_all <- log2(t(t(mat[c("XIST", ygenes), s$col, drop = FALSE]) / colSums(mat[, s$col, drop = FALSE])) * 1e6 + 1)
s[, sex_rna := ifelse(lc_all["XIST", ] > colMeans(lc_all[ygenes, , drop = FALSE]), "female", "male")]
s[, sex_purple_std := fifelse(is.na(sex_purple), NA_character_, fifelse(grepl("^FEMALE", toupper(sex_purple)), "female", "male"))]
put("sex_purple_vs_rna_agree", s[!is.na(sex_purple_std), sprintf("%d/%d", sum(sex_purple_std == sex_rna), .N)])
s[, sex := fifelse(!is.na(sex_purple_std), sex_purple_std, sex_rna)]

e <- new.env(); load(arg("purist_rdata"), envir = e); source(arg("purist_fun"))
clf <- e$classifs[[1]]
pg <- unique(c(clf$TSPs[clf$fit$beta[-1] != 0, ]))
stopifnot(all(pg %in% rownames(mat)))
pu <- apply_classifier(mat[pg, s$col, drop = FALSE], clf)
s[, `:=`(purist_prob_basal = as.numeric(pu$Pred_prob_basal), purist = ifelse(pu$Pred_prob_basal > 0.5, "basal", "classical"))]
s[, in_rna_model := is.finite(purity)]
sm <- s[in_rna_model == TRUE]
put("rna_donors_set", nrow(s)); put("rna_donors_model", nrow(sm))
put("rna_batches_model", paste(sm[, .N, by = batch][, paste0(batch, "=", N)], collapse = ","))
put("purist_basal_model", sum(sm$purist == "basal"))

y <- DGEList(mat[, sm$col])
keep <- filterByExpr(y, group = sm$batch)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
put("expressed_genes", nrow(y))
md <- data.frame(batch = factor(sm$batch), purity = sm$purity, lb = sm$lb, basal = factor(sm$purist, c("classical", "basal")),
                 sex = factor(sm$sex, c("female", "male")))
crow <- which(rownames(y) %in% csym)
lcpm <- log2(cpm(y)[crow, , drop = FALSE] + 1)

fit_voom <- function(xi, extra) {
  d <- md; d$x <- as.integer(xi)
  f <- as.formula(paste("~ batch + purity + lb", if (nzchar(extra)) paste("+", extra) else "", "+ x"))
  X <- model.matrix(f, d)
  if (qr(X)$rank < ncol(X)) return(NULL)
  v <- voom(y, X)
  fit <- eBayes(lmFit(v, X))
  j <- which(colnames(X) == "x")
  E <- v$E[crow, , drop = FALSE]; W <- v$weights[crow, , drop = FALSE]; rownames(W) <- rownames(E)
  list(logFC = fit$coefficients[crow, j], t = fit$t[crow, j], p = fit$p.value[crow, j], E = E, W = W)
}

ct <- copy(pairs)
ct[, `:=`(rna_measured = symbol %in% rownames(mat), rna_expressed = symbol %in% rownames(y))]
ct[, n_exp_wgs := mapply(function(g, f) length(getd(exp_all, g, f)), gene_id, family)]
ct[, n_exp_wgs_noL1 := mapply(function(g, f) length(getd(exp_nol1, g, f)), gene_id, family)]
xv <- function(g, f, tab) sm$donor %in% getd(tab, g, f)
# fit keys: exposed RNA sample indices, prefixed "X|" for chrX genes (sex added to the design)
ct[, key := paste0(fifelse(chrom == "chrX", "X|", ""), mapply(function(g, f) paste(which(xv(g, f, exp_all)), collapse = ","), gene_id, family))]
ct[, key_l1 := paste0(fifelse(chrom == "chrX", "X|", ""), mapply(function(g, f) paste(which(xv(g, f, exp_nol1)), collapse = ","), gene_id, family))]
idx_of <- function(k) { k <- sub("^X\\|", "", k); if (nzchar(k)) as.integer(strsplit(k, ",")[[1]]) else integer() }
is_xk <- function(k) startsWith(k, "X|")
cnt_key <- function(k) vapply(k, function(z) length(idx_of(z)), 0L, USE.NAMES = FALSE)
ct[, `:=`(n_exp_rna = cnt_key(key), n_exp_rna_noL1 = cnt_key(key_l1))]
ct[, n_ctl_rna := nrow(sm) - n_exp_rna]
ct[, rna_testable := rna_expressed & n_exp_rna >= P$min_exp & n_ctl_rna >= P$min_ctl]
ct[, l1_testable := rna_expressed & n_exp_rna_noL1 >= P$min_exp & (nrow(sm) - n_exp_rna_noL1) >= P$min_ctl]
put("rna_testable_contrasts", sum(ct$rna_testable))

run_fits <- function(keys, extra) {
  keys <- unique(keys)
  r <- mclapply(keys, function(k) fit_voom(seq_len(nrow(sm)) %in% idx_of(k),
                                           paste(c(if (is_xk(k)) "sex", if (nzchar(extra)) extra), collapse = " + ")),
                mc.cores = cores, mc.preschedule = FALSE)
  setNames(r, keys)
}
F0 <- run_fits(ct[rna_testable == TRUE, key], "")
FP <- run_fits(ct[rna_testable == TRUE, key], "basal")
FL <- run_fits(ct[l1_testable == TRUE & key_l1 != key, key_l1], "")
FL <- c(FL, F0[setdiff(names(F0), names(FL))])
put("voom_fits", length(F0) + length(FP) + length(FL))
stopifnot(!any(vapply(F0, inherits, TRUE, "try-error")), !any(vapply(FP, inherits, TRUE, "try-error")))

# donor sex for the CN model of chrX genes: PURPLE call, else RNA call; PCAWG donors without RNA stay NA
sexd <- merge(man[, .(donor)], s[, .(donor, sex_rna)], by = "donor", all.x = TRUE)
sexd <- merge(sexd, pur[, .(cn_key, sex_purple)][man[, .(donor, cn_key)], on = "cn_key"][, .(donor, sex_purple)], by = "donor", all.x = TRUE)
sexd[, sex := fifelse(!is.na(sex_purple), fifelse(grepl("^FEMALE", toupper(sex_purple)), "female", "male"), sex_rna)]
sexd <- sexd[, .(donor, sex)]
put("donors_with_sex", sum(!is.na(sexd$sex)))
cf <- function(m, term = "x") { co <- summary(m)$coefficients; if (term %in% rownames(co)) co[term, c(1, 4)] else c(NA_real_, NA_real_) }
res <- vector("list", nrow(ct))
for (i in seq_len(nrow(ct))) {
  r <- ct[i]; o <- list()
  if (r$rna_testable) {
    f <- F0[[r$key]]; sym <- r$symbol; xi <- as.integer(seq_len(nrow(sm)) %in% idx_of(r$key))
    sx <- if (r$chrom == "chrX") " + sex" else ""
    if (!is.null(f)) {
      o$rna_logFC <- f$logFC[sym]; o$rna_t <- f$t[sym]; o$rna_p <- f$p[sym]
      ev_ <- f$E[sym, ]; w <- f$W[sym, ]
      o$rna_mean_exp <- mean(ev_[xi == 1]); o$rna_mean_ctl <- mean(ev_[xi == 0])
      # CN-adjusted
      lc <- gcn[symbol == sym][match(sm$donor, donor), lcn]
      ok <- is.finite(lc)
      if (sum(xi[ok]) >= P$min_exp && sum(1 - xi[ok]) >= P$min_ctl) {
        d <- data.frame(md[ok, ], x = xi[ok], lc = lc[ok], e = ev_[ok])
        z <- cf(lm(as.formula(paste("e ~ batch + purity + lb + lc", sx, "+ x")), data = d, weights = w[ok])); o$cnadj_est <- z[1]; o$cnadj_p <- z[2]
      }
      # log2(CPM + 1) OLS
      d <- data.frame(md, x = xi, e = lcpm[sym, ])
      z <- cf(lm(as.formula(paste("e ~ batch + purity + lb", sx, "+ x")), data = d)); o$lcpm_est <- z[1]; o$lcpm_p <- z[2]
      # within-batch
      wb <- character(); nrep <- 0L
      for (b in levels(md$batch)) {
        idx <- md$batch == b
        if (sum(xi[idx]) >= P$min_exp_batch && sum(1 - xi[idx]) >= P$min_ctl) {
          d <- data.frame(md[idx, ], x = xi[idx], e = ev_[idx])
          z <- cf(lm(as.formula(paste("e ~ purity + lb", if (nzchar(sx) && length(unique(d$sex)) > 1) sx else "", "+ x")), data = d, weights = w[idx]))
          wb <- c(wb, sprintf("%s:%d/%d:%.3f:%.2g", b, sum(xi[idx]), sum(idx), z[1], z[2]))
          if (is.finite(z[2]) && z[2] < 0.05 && sign(z[1]) == sign(o$rna_logFC)) nrep <- nrep + 1L
        }
      }
      o$batch_estimates <- paste(wb, collapse = ";"); o$n_batches_tested <- length(wb); o$n_batches_replicating <- nrep
    }
    fp <- FP[[r$key]]
    if (!is.null(fp)) { o$purist_est <- fp$logFC[sym]; o$purist_p <- fp$p[sym] }
  }
  if (r$l1_testable) {
    fl <- FL[[r$key_l1]]
    if (!is.null(fl)) { o$l1excl_est <- fl$logFC[r$symbol]; o$l1excl_p <- fl$p[r$symbol] }
  }
  # CN model on all primary WGS donors with CN
  dn <- getd(exp_all, r$gene_id, r$family)
  g <- merge(man[is.finite(purity), .(donor, source, purity, lb)], gcn[symbol == r$symbol, .(donor, lcn, homdel)], by = "donor")
  if (r$chrom == "chrX") { g <- merge(g, sexd, by = "donor"); g <- g[!is.na(sex)] }
  g[, x := as.integer(donor %in% dn)]
  o$cn_n <- nrow(g); o$cn_n_exp <- sum(g$x)
  o$homdel_frac_exp <- if (sum(g$x)) mean(g$homdel[g$x == 1]) else NA_real_
  o$homdel_frac_ctl <- mean(g$homdel[g$x == 0])
  o$lcn_mean_exp <- if (sum(g$x)) mean(g$lcn[g$x == 1]) else NA_real_
  o$lcn_mean_ctl <- mean(g$lcn[g$x == 0])
  if (sum(g$x) >= P$min_exp && sum(1 - g$x) >= P$min_ctl) {
    z <- cf(lm(as.formula(paste("lcn ~ x + factor(source) + purity + lb", if (r$chrom == "chrX") "+ factor(sex)" else "")), data = g)); o$cn_est <- z[1]; o$cn_p <- z[2]
  }
  res[[i]] <- as.data.table(lapply(o, function(v) unname(v)))
}
res <- rbindlist(res, fill = TRUE)
ct <- cbind(ct, res)
for (k in c("rna_logFC", "rna_p", "cn_est", "cn_p", "cnadj_est", "cnadj_p", "lcpm_est", "lcpm_p", "purist_est", "purist_p",
            "l1excl_est", "l1excl_p", "n_batches_replicating")) if (!k %in% names(ct)) ct[, (k) := NA_real_]
bh <- function(p) { q <- rep(NA_real_, length(p)); k <- is.finite(p); q[k] <- p.adjust(p[k], "BH"); q }
ct[, `:=`(rna_q = bh(rna_p), cn_q = bh(cn_p), cnadj_q = bh(cnadj_p), lcpm_q = bh(lcpm_p), purist_q = bh(purist_p), l1excl_q = bh(l1excl_p))]

## ---- evidence tiers -------------------------------------------------------------------------------------------
ok <- fread(arg("oncokb"))
setnames(ok, c("Hugo Symbol", "Gene Type", "COSMIC CGC (v99)"), c("symbol", "gene_role", "cgc"))
ok <- unique(ok[gene_role %in% c("ONCOGENE", "TSG", "ONCOGENE_AND_TSG") | cgc == "Yes", .(symbol, gene_role, cgc)], by = "symbol")
ok[!gene_role %in% c("ONCOGENE", "TSG", "ONCOGENE_AND_TSG"), gene_role := "CGC_only"]
drv <- readLines(arg("drivers"))
ct <- merge(ct, ok, by = "symbol", all.x = TRUE)
ct[, `:=`(known_cancer_gene = !is.na(gene_role), pdac_driver_v2 = symbol %in% drv)]
ct[, expected_dir := fifelse(gene_role == "TSG", -1, fifelse(gene_role == "ONCOGENE", 1, 0), na = 0)]
same <- function(a, b) is.finite(a) & is.finite(b) & sign(a) == sign(b)
ct[, compatible := is.finite(rna_logFC) & (expected_dir == 0 | sign(rna_logFC) == expected_dir)]
ct[, `:=`(rna_ok = is.finite(rna_q) & rna_q < P$q & compatible,
          cn_ok = is.finite(cn_q) & cn_q < P$q & same(cn_est, rna_logFC),
          rep_ok = !is.na(n_batches_replicating) & n_batches_replicating >= 2,
          lcpm_ok = is.finite(lcpm_q) & lcpm_q < P$q & same(lcpm_est, rna_logFC),
          purist_ok = is.finite(purist_q) & purist_q < P$q & same(purist_est, rna_logFC),
          l1_ok = !L1_source_overlap | (is.finite(l1excl_q) & l1excl_q < P$q & same(l1excl_est, rna_logFC) &
                                          n_exp_rna_noL1 >= P$l1_keep * n_exp_rna))]
ct[, tier := fifelse(!rna_measured, "Not in RNA matrix",
             fifelse(!rna_expressed, "Low expression (filtered)",
             fifelse(!rna_testable, "RNA not testable (<5 exposed or <10 controls)",
             fifelse(known_cancer_gene & rna_ok & cn_ok & rep_ok & lcpm_ok & purist_ok & l1_ok, "Supported SV-driver candidate",
             fifelse(known_cancer_gene & rna_ok, "Provisional known-gene candidate",
             fifelse(!known_cancer_gene & is.finite(rna_q) & rna_q < P$q, "Exploratory (not a known cancer gene)",
                     "No adjusted RNA support"))))))]
ct[, mechanism_flag := fifelse(region_class == "fragile_like_late_replication" | HMF_fragile_overlap %in% c(TRUE, "TRUE"),
                               "fragile-like: mechanism review", fifelse(L1_source_overlap, "L1 source region", ""))]
tier_levels <- c("Supported SV-driver candidate", "Provisional known-gene candidate", "Exploratory (not a known cancer gene)",
               "No adjusted RNA support", "RNA not testable (<5 exposed or <10 controls)", "Low expression (filtered)", "Not in RNA matrix")
ct[, tier_rank := match(tier, tier_levels)]
setorder(ct, tier_rank, rna_q, symbol, family)
ct[, c("key", "key_l1") := NULL]
out(ct, "gene_family_tests.tsv")
best <- ct[, .SD[1], by = symbol][order(tier_rank, rna_q)]
out(best, "gene_best_contrast.tsv")
put("tier_counts", paste(ct[, .N, by = tier][, paste0(tier, "=", N)], collapse = "; "))
put("supported_genes", paste(best[tier == "Supported SV-driver candidate", symbol], collapse = ","))
put("provisional_genes", paste(best[tier == "Provisional known-gene candidate", symbol], collapse = ","))

## ---- co-exposure of significant genes within a union region ---------------------------------------------------
sig <- ct[is.finite(rna_q) & rna_q < P$q]
co <- list()
for (u_ in unique(sig$union_id)) {
  z <- sig[union_id == u_]
  if (nrow(z) < 2) next
  for (i in 1:(nrow(z) - 1)) for (j in (i + 1):nrow(z)) {
    a1 <- getd(exp_all, z$gene_id[i], z$family[i]); a2 <- getd(exp_all, z$gene_id[j], z$family[j])
    co[[length(co) + 1]] <- data.table(union_id = u_, gene1 = z$symbol[i], family1 = z$family[i], gene2 = z$symbol[j],
      family2 = z$family[j], n1 = length(a1), n2 = length(a2), shared = length(intersect(a1, a2)),
      jaccard = length(intersect(a1, a2)) / length(union(a1, a2)))
  }
}
out(rbindlist(co), "coexposure_within_region.tsv")

## ---- per-sample tables ----------------------------------------------------------------------------------------
man2 <- merge(man, s[, .(donor, rna_col = col, rna_batch = batch, rna_tissue = tissue, purist, purist_prob_basal, sex_rna, in_rna_model)],
              by = "donor", all.x = TRUE)
man2[is.na(in_rna_model), in_rna_model := FALSE]
out(man2, "sample_manifest.tsv")
top <- best[tier_rank <= 3]
# expression values for the plotted genes: voom E from the main fit of each gene's best contrast
expr_long <- rbindlist(lapply(seq_len(nrow(top)), function(i) {
  r <- top[i]; dn <- getd(exp_all, r$gene_id, r$family)
  k <- paste0(if (r$chrom == "chrX") "X|" else "", paste(which(sm$donor %in% dn), collapse = ",")); f <- F0[[k]]
  if (is.null(f)) return(NULL)
  data.table(symbol = r$symbol, family = r$family, tier = r$tier, donor = sm$donor, batch = sm$batch,
             exposed = sm$donor %in% dn, logCPM_voom = f$E[r$symbol, ])
}))
out(expr_long, "candidate_expression_long.tsv.gz")

## ---- figures (PDF) --------------------------------------------------------------------------------------------
cols <- c("Supported SV-driver candidate" = "#B2182B", "Provisional known-gene candidate" = "#EF8A62",
          "Exploratory (not a known cancer gene)" = "#67A9CF", "No adjusted RNA support" = "grey70")
pdf("results/fig1_rna_vs_cn_effects.pdf", width = 7.5, height = 6)
d <- ct[rna_testable == TRUE & is.finite(rna_logFC)]
d[, colr := cols[tier]]; d[is.na(colr), colr := "grey70"]
plot(d$cn_est, d$rna_logFC, pch = 19, col = adjustcolor(d$colr, 0.8), cex = 0.6 + 0.4 * pmin(-log10(d$rna_q), 8) / 2,
     xlab = "CN effect: log2((gene CN+0.1)/(ploidy+0.1)), exposed - control",
     ylab = "RNA effect: adjusted log2 CPM, exposed - control", main = "fishHook v2 hotspot genes: CN vs RNA")
abline(h = 0, v = 0, lty = 3, col = "grey50")
lab <- d[tier_rank <= 3]
if (nrow(lab)) text(lab$cn_est, lab$rna_logFC, paste0(lab$symbol, " (", lab$family, ")"), pos = 4, cex = 0.6)
legend("bottomright", legend = names(cols), col = cols, pch = 19, cex = 0.7, bty = "n")
dev.off()
if (nrow(expr_long)) {
  gl <- unique(expr_long[, .(symbol, family, tier)])
  n <- nrow(gl); nc <- min(4, n); nr <- ceiling(n / nc)
  pdf("results/fig2_candidate_expression.pdf", width = 3 * nc, height = 3.2 * nr)
  par(mfrow = c(nr, nc), mar = c(3, 4, 3, 1))
  bcol <- setNames(c("#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02"), levels(md$batch)[1:6])
  for (i in seq_len(n)) {
    z <- expr_long[symbol == gl$symbol[i] & family == gl$family[i]]
    boxplot(logCPM_voom ~ factor(exposed, c(FALSE, TRUE), c("no SV", "SV")), data = z, outline = FALSE,
            main = paste0(gl$symbol[i], " (", gl$family[i], ")"), ylab = "log2 CPM (voom)", xlab = "", border = "grey30")
    stripchart(logCPM_voom ~ factor(exposed, c(FALSE, TRUE)), data = z, vertical = TRUE, method = "jitter", pch = 16,
               cex = 0.4, add = TRUE, col = adjustcolor(bcol[as.character(z$batch)], 0.5))
    mtext(gl$tier[i], side = 3, line = 0.2, cex = 0.55)
  }
  dev.off()
}

## ---- validation summary ---------------------------------------------------------------------------------------
stopifnot(all(ct$rna_q[is.finite(ct$rna_q)] <= 1), all(ct$n_exp_rna <= ct$n_exp_wgs))
put("pvals_in_range", all(na.omit(unlist(ct[, .(rna_p, cn_p, cnadj_p, lcpm_p, purist_p, l1excl_p)])) %between% c(0, 1)))
out(data.table(item = names(val), value = unlist(val)), "validation_summary.tsv")
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
writeLines("done", "results/INTEGRATION_COMPLETE")
