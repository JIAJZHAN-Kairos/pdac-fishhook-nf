#!/usr/bin/env Rscript
# Targeted RNF43 test: are focal deletions of RNF43 associated with lower RNF43 expression beyond 17q dosage?
# Exposure = deletion overlapping RNF43 CDS (as in integrate_cn_rna.R); a donor is "focal" if its shortest such
# deletion is < threshold, "large" otherwise. 17q arm CN = median gene log2(CN/ploidy) over 17q protein-coding genes
# (start > 27 Mb) outside RNF43 +/- 5 Mb. RNA: limma-voom (genome-wide weights) and log2(CPM+1) OLS with a
# label-permutation P for the focal term; CN: RNF43 log2(CN/ploidy) model on all WGS donors with CN.
# Args: key=value: events sv_manifest gtf counts rna_sheet cov_dir set cores
suppressPackageStartupMessages({ library(data.table); library(limma); library(edgeR) })
a <- commandArgs(TRUE)
arg <- function(k) { v <- sub(paste0("^", k, "="), "", grep(paste0("^", k, "="), a, value = TRUE)); stopifnot(length(v) == 1L); v }
gz <- function(f) paste("gzip -dc", shQuote(f))
dir.create("results", showWarnings = FALSE)
out <- function(x, f) fwrite(x, file.path("results", f), sep = "\t", na = "NA")
log_ <- list(); put <- function(k, v) { log_[[k]] <<- paste(v, collapse = " "); message(k, ": ", paste(v, collapse = " ")) }
set.seed(20261204)
SYM <- "RNF43"; ARM_START <- 27e6; EXCL <- 5e6; THR <- c(1e6, 2e6, 5e6); NPERM <- 10000L

## donors, events, purity
dset <- arg("set"); keep_set <- if (dset == "primary") "primary" else c("primary", "sensitivity")
man <- unique(fread(arg("sv_manifest"))[set %in% keep_set, .(donor, source)])
stopifnot(!anyDuplicated(man$donor))
ev <- fread(cmd = gz(arg("events")))[set %in% keep_set & donor %in% man$donor]
man[, sv_burden := ev[, .N, by = donor][match(man$donor, donor), N]]
man[is.na(sv_burden), sv_burden := 0L]
man[, lb := log1p(sv_burden)]
cdir <- arg("cov_dir")
cm <- fread(file.path(cdir, "cov_manifest.tsv"))[patient %in% man$donor]
man <- merge(man, cm[, .(donor = patient, cn_type, cn_key)], by = "donor", all.x = TRUE)
man[is.na(cn_type), cn_type := "none"]
pur <- rbindlist(lapply(man[cn_type == "purple", cn_key], function(s) {
  p <- fread(file.path(cdir, "purple_purity", paste0(s, ".purple.purity.tsv")))
  data.table(cn_key = s, purity = p$purity[1], ploidy = p$ploidy[1])
}))
pp <- fread(cmd = gz(file.path(cdir, "pcawg/consensus.20170217.purity.ploidy.txt.gz")))
pur <- rbind(pur, pp[samplename %in% man[cn_type == "pcawg", cn_key], .(cn_key = samplename, purity, ploidy)])
man <- merge(man, pur, by = "cn_key", all.x = TRUE)
put("donors", nrow(man)); put("donors_with_purity", sum(is.finite(man$purity)))

## genes: RNF43 CDS and 17q genes
gt <- fread(cmd = paste(gz(arg("gtf")), "| awk -F'\\t' '$1==\"chr17\" && ($3==\"gene\" || $3==\"CDS\")'"), header = FALSE, sep = "\t", quote = "")
gt[, `:=`(symbol = sub('.*gene_name "([^"]+)".*', "\\1", V9), gene_type = sub('.*gene_type "([^"]+)".*', "\\1", V9))]
g0 <- gt[V3 == "gene" & symbol == SYM]; stopifnot(nrow(g0) == 1L)
cds <- gt[V3 == "CDS" & symbol == SYM, .(start = min(V4), end = max(V5))]
q_genes <- unique(gt[V3 == "gene" & gene_type == "protein_coding" & V4 > ARM_START & (V5 < g0$V4 - EXCL | V4 > g0$V5 + EXCL), symbol])
put("rnf43_gene", sprintf("chr17:%d-%d", g0$V4, g0$V5)); put("rnf43_cds_span", sprintf("%d-%d", cds$start, cds$end))
put("arm17q_genes", length(q_genes))

## exposures: deletions overlapping the RNF43 CDS span; breakpoints in the gene body
dl <- ev[svtype == "DEL" & chr1 == "chr17" & chr2 == "chr17", .(donor, sv_id, s = pmin(pos1, pos2), e = pmax(pos1, pos2))]
dl <- dl[s <= cds$end & e >= cds$start][, len := e - s]
ddon <- dl[, .(min_del_len = min(len), n_del = .N, del_coords = paste(sprintf("%d-%d", s[order(len)], e[order(len)]), collapse = ";")), by = donor]
bp <- ev[(chr1 == "chr17" & pos1 >= g0$V4 & pos1 <= g0$V5) | (chr2 == "chr17" & pos2 >= g0$V4 & pos2 <= g0$V5)]
bpd <- bp[, .(gene_bp_svtypes = paste(sort(unique(svtype)), collapse = ",")), by = donor]
man <- merge(man, ddon, by = "donor", all.x = TRUE)
man <- merge(man, bpd, by = "donor", all.x = TRUE)
put("del_exposed_donors", nrow(ddon)); put("gene_breakpoint_donors", nrow(bpd))

## gene CN: RNF43 and 17q genes
syms <- c(SYM, q_genes)
cnp <- rbindlist(lapply(which(man$cn_type == "purple"), function(i) {
  x <- fread(file.path(cdir, "purple_cnv_gene", paste0(man$cn_key[i], ".purple.cnv.gene.tsv")),
             select = c("gene", "minCopyNumber", "maxCopyNumber"))[gene %in% syms]
  x[, .(cn = mean(pmax((minCopyNumber + maxCopyNumber) / 2, 0)), homdel = mean(minCopyNumber < 0.5) >= 0.5), by = .(symbol = gene)][, donor := man$donor[i]]
}))
pcf <- file.path(cdir, "pcawg/all_samples.consensus_CN.by_gene.170214.txt.gz")
pk <- man[cn_type == "pcawg", .(donor, cn_key)]
hdr <- names(fread(cmd = paste(gz(pcf), "| head -1")))
x <- fread(cmd = gz(pcf), select = c("Gene Symbol", intersect(pk$cn_key, hdr)))
setnames(x, "Gene Symbol", "symbol"); x[, symbol := sub("\\|.*", "", symbol)]
x <- melt(x[symbol %in% syms], id.vars = "symbol", variable.name = "cn_key", value.name = "cn", variable.factor = FALSE)[is.finite(cn)]
x <- merge(x, pk, by = "cn_key")[, .(cn = mean(pmax(cn, 0)), homdel = mean(cn < 0.5) >= 0.5), by = .(donor, symbol)]
gcn <- merge(rbind(cnp, x, use.names = TRUE), man[, .(donor, ploidy)], by = "donor")
gcn[, lcn := log2((cn + 0.1) / (ploidy + 0.1))]
arm <- gcn[symbol != SYM, .(arm17q_lcn = median(lcn), arm17q_ngenes = .N), by = donor]
loc <- gcn[symbol == SYM, .(donor, rnf43_lcn = lcn, rnf43_homdel = homdel)]
man <- merge(merge(man, arm, by = "donor", all.x = TRUE), loc, by = "donor", all.x = TRUE)
put("donors_with_arm17q", sum(is.finite(man$arm17q_lcn))); put("donors_with_rnf43_cn", sum(is.finite(man$rnf43_lcn)))

## RNA
ss <- fread(arg("rna_sheet"))[patient %in% man$donor]
cnt <- fread(cmd = gz(arg("counts"))); setnames(cnt, 1, "symbol")
ss <- ss[col %in% names(cnt)]
mat <- as.matrix(cnt[, ss$col, with = FALSE]); rownames(mat) <- cnt$symbol; rm(cnt); invisible(gc())
s <- merge(ss[, .(donor = patient, col, batch)], man, by = "donor")
sm <- s[is.finite(purity) & is.finite(arm17q_lcn) & is.finite(rnf43_lcn)]
put("rna_model_donors", nrow(sm))
y <- DGEList(mat[, sm$col]); keep <- filterByExpr(y, group = sm$batch); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
stopifnot(SYM %in% rownames(y))
sm[, rnf43_log2cpm := log2(cpm(y)[SYM, ] + 1)]

grp <- function(len, thr) fifelse(is.na(len), "none", fifelse(len < thr, "focal", "large"))
cf <- function(m, term) { co <- summary(m)$coefficients; if (term %in% rownames(co)) co[term, c(1, 2, 4)] else rep(NA_real_, 3) }
fit_v <- function(d, rhs, term) {
  X <- model.matrix(as.formula(paste("~", rhs)), d)
  if (qr(X)$rank < ncol(X) || !term %in% colnames(X)) return(rep(NA_real_, 3))
  v <- voom(y[, match(d$col, sm$col)], X); f <- eBayes(lmFit(v, X))
  c(f$coefficients[SYM, term], f$coefficients[SYM, term] / f$t[SYM, term], f$p.value[SYM, term])
}
perm_p <- function(d, rhs, term) {
  obs <- cf(lm(as.formula(paste("rnf43_log2cpm ~", rhs)), d), term)[1]
  if (!is.finite(obs)) return(NA_real_)
  idx <- if ("large" %in% names(d)) which(d$large == 0L) else seq_len(nrow(d))  # shuffle focal labels among non-large donors
  nul <- replicate(NPERM, { d$focal[idx] <- sample(d$focal[idx]); cf(lm(as.formula(paste("rnf43_log2cpm ~", rhs)), d), term)[1] })
  (1 + sum(abs(nul) >= abs(obs), na.rm = TRUE)) / (1 + sum(is.finite(nul)))
}
base <- "factor(batch) + purity + lb"
specs <- list(
  A_focal_large       = list(sub = "all",   rhs = paste(base, "+ focal + large")),
  B_plus_arm17q       = list(sub = "all",   rhs = paste(base, "+ arm17q_lcn + focal + large")),
  C_plus_arm_localCN  = list(sub = "all",   rhs = paste(base, "+ arm17q_lcn + rnf43_lcn + focal + large")),
  D_focal_vs_none_arm = list(sub = "nolarge", rhs = paste(base, "+ arm17q_lcn + focal")),
  E_arm17q_only       = list(sub = "all",   rhs = paste(base, "+ arm17q_lcn")))
res <- list(); donors_out <- list()
for (thr in THR) {
  d0 <- copy(sm)[, grp := grp(min_del_len, thr)]
  d0[, `:=`(focal = as.integer(grp == "focal"), large = as.integer(grp == "large"))]
  put(sprintf("rna_groups_lt%gMb", thr / 1e6), paste(d0[, .N, by = grp][, paste0(grp, "=", N)], collapse = ","))
  for (nm in names(specs)) {
    sp <- specs[[nm]]; d <- if (sp$sub == "nolarge") d0[grp != "large"] else d0
    terms <- if (nm == "E_arm17q_only") "arm17q_lcn" else intersect(c("focal", "large"), all.vars(as.formula(paste("~", sp$rhs))))
    for (tm in terms) {
      if (tm %in% c("focal", "large") && sum(d[[tm]]) < 3) next
      v <- fit_v(d, sp$rhs, tm)
      o <- cf(lm(as.formula(paste("rnf43_log2cpm ~", sp$rhs)), d), tm)
      pp <- if (tm == "focal" && nm %in% c("B_plus_arm17q", "D_focal_vs_none_arm")) perm_p(d, sp$rhs, tm) else NA_real_
      res[[length(res) + 1]] <- data.table(threshold_Mb = thr / 1e6, model = nm, term = tm, rhs = sp$rhs, n = nrow(d),
        n_term = if (tm %in% c("focal", "large")) sum(d[[tm]]) else NA_integer_,
        voom_est = v[1], voom_se = v[2], voom_p = v[3], lcpm_est = o[1], lcpm_se = o[2], lcpm_p = o[3], lcpm_perm_p = pp)
    }
  }
  # per-batch focal effect (log2CPM, model D)
  for (b in unique(d0$batch)) {
    d <- d0[grp != "large" & batch == b]
    if (sum(d$focal) >= 1 && sum(1 - d$focal) >= 10) {
      o <- cf(lm(rnf43_log2cpm ~ purity + lb + arm17q_lcn + focal, d), "focal")
      res[[length(res) + 1]] <- data.table(threshold_Mb = thr / 1e6, model = paste0("D_batch_", b), term = "focal",
        rhs = "purity + lb + arm17q_lcn + focal", n = nrow(d), n_term = sum(d$focal), lcpm_est = o[1], lcpm_se = o[2], lcpm_p = o[3])
    }
  }
  # CN model on all WGS donors with CN
  g <- man[is.finite(purity) & is.finite(arm17q_lcn) & is.finite(rnf43_lcn)][, grp := grp(min_del_len, thr)]
  g[, `:=`(focal = as.integer(grp == "focal"), large = as.integer(grp == "large"))]
  for (rhs in c("focal + large + factor(source) + purity + lb", "arm17q_lcn + focal + large + factor(source) + purity + lb"))
    for (tm in c("focal", "large")) {
      o <- cf(lm(as.formula(paste("rnf43_lcn ~", rhs)), g), tm)
      res[[length(res) + 1]] <- data.table(threshold_Mb = thr / 1e6, model = paste0("CN_", if (grepl("arm17q", rhs)) "plus_arm17q" else "base"),
        term = tm, rhs = rhs, n = nrow(g), n_term = sum(g[[tm]]), lcpm_est = o[1], lcpm_se = o[2], lcpm_p = o[3])
    }
  if (thr == 2e6) put("cn_groups_lt2Mb", paste(g[, .N, by = grp][, paste0(grp, "=", N)], collapse = ","))
}
res <- rbindlist(res, fill = TRUE)
setnames(res, c("lcpm_est", "lcpm_se", "lcpm_p"), c("ols_est", "ols_se", "ols_p"))  # log2CPM for RNA models, log2(CN/ploidy) for CN models
out(res, "rnf43_focal_models.tsv")

## per-donor table for every exposed donor (DEL over CDS or breakpoint in gene)
dd <- man[!is.na(min_del_len) | !is.na(gene_bp_svtypes)]
dd <- merge(dd, sm[, .(donor, batch, rnf43_log2cpm)], by = "donor", all.x = TRUE)
dd[, `:=`(in_rna_model = !is.na(rnf43_log2cpm), class_2Mb = grp(min_del_len, 2e6))]
out(dd[order(min_del_len), .(donor, source, class_2Mb, min_del_len, n_del, del_coords, gene_bp_svtypes, rnf43_lcn, rnf43_homdel,
                             arm17q_lcn, arm17q_ngenes, purity, ploidy, in_rna_model, batch, rnf43_log2cpm)], "rnf43_exposed_donors.tsv")
grpsum <- copy(sm)[, grp := grp(min_del_len, 2e6)][, .(n = .N, rnf43_log2cpm_mean = mean(rnf43_log2cpm), arm17q_lcn_mean = mean(arm17q_lcn),
                   rnf43_lcn_mean = mean(rnf43_lcn)), by = grp]
out(grpsum, "rnf43_rna_group_summary_2Mb.tsv")

pdf("results/rnf43_focal_expression.pdf", width = 9, height = 4.5)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2, 1))
d <- copy(sm)[, grp := factor(grp(min_del_len, 2e6), c("none", "large", "focal"))]
r <- resid(lm(rnf43_log2cpm ~ factor(batch) + purity + lb, d))
boxplot(r ~ d$grp, outline = FALSE, xlab = "RNF43 deletion (focal < 2 Mb)", ylab = "RNF43 log2CPM residual (batch, purity, SV burden)", main = "Expression")
stripchart(r ~ d$grp, vertical = TRUE, method = "jitter", add = TRUE, pch = 16, cex = 0.5, col = "#3b6ea5")
plot(d$arm17q_lcn, r, pch = 16, cex = 0.6, col = c(none = "grey60", large = "#d08c2b", focal = "#b8333a")[as.character(d$grp)],
     xlab = "17q arm log2(CN/ploidy)", ylab = "RNF43 residual", main = "17q dosage")
legend("topleft", legend = levels(d$grp), col = c("grey60", "#d08c2b", "#b8333a"), pch = 16, bty = "n", cex = 0.8)
invisible(dev.off())

writeLines(paste(names(log_), unlist(log_), sep = "\t"), "results/rnf43_focal_log.tsv")
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
file.create("results/RNF43_FOCAL_COMPLETE")
