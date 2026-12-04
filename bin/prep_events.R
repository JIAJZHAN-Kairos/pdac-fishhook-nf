#!/usr/bin/env Rscript
# SV calls of three formats -> one hg38 rearrangement table (one row per junction, both ends).
#   esvee : GRCh38 Esvee somatic VCF (inside esvee_vcfs.tar). FILTER == PASS, breakend pairs joined by
#           ID <-> MATEID; SGL and INS excluded (as in the October 380-donor fishHook runs).
#           Type = TRA if the two ends are on different chromosomes, else SVTYPE (DEL/DUP/INV).
#   pcawg : PCAWG consensus SV 1.6 bedpe (GRCh37); position = end1 / end2; svclass DEL, DUP, h2hINV,
#           t2tINV -> INV, TRA.
#   icgc  : ICGC release 28 structural_somatic_mutation (GRCh37), unique by (sample, sv_id).
#           variant_type -> DEL / DUP / INV / TRA; "intrachromosomal rearrangement with non-inverted
#           orientation" is typed by the qSV orientation class in `annotation` (DEL/ITX -> DEL,
#           DUP/INS/ITX -> DUP; in PACA-AU every deletion is DEL/ITX and every tandem duplication
#           DUP/INS/ITX). The strand fields carry no orientation in release 28 (PACA-AU: all 1/1), so they
#           are used only if annotation is missing; anything left is UNK (counts only toward ALL).
# GRCh37 ends are lifted to hg38 one by one (exactly one hit); a junction is kept only if both ends lift
# to canonical chromosomes. Exact duplicate junctions within a donor are dropped.
# Args: manifest esvee_vcfs.tar pcawg.tgz icgc_dir hg19ToHg38.over.chain.gz recurrence_tol_bp recurrence_min_donors
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(rtracklayer) })
a <- commandArgs(TRUE)
chroms <- paste0("chr", c(1:22, "X", "Y"))
nchr <- function(x) { x <- sub("^chr", "", as.character(x)); x[x == "23"] <- "X"; x[x == "24"] <- "Y"; paste0("chr", x) }
man <- fread(a[1])
stopifnot(all(man$format %in% c("esvee", "pcawg", "icgc")), all(man$set %in% c("primary", "sensitivity")))
# a donor may have several tumour files (2 PCAWG donors have two aliquots): their calls are pooled
# (union, exact duplicate junctions dropped), as in the SNV input
dmap <- unique(man[, .(donor, source, set, format)])
stopifnot(!anyDuplicated(dmap$donor))
audit <- list()
info_field <- function(info, key) {
  m <- regmatches(info, regexec(paste0("(^|;)", key, "=([^;]+)"), info))
  vapply(m, function(z) if (length(z) == 3) z[3] else NA_character_, "")
}

## esvee
untar(a[2], exdir = ".")
es <- man[format == "esvee"]
ev_es <- rbindlist(lapply(seq_len(nrow(es)), function(i) {
  v <- fread(cmd = paste("gzip -dc", shQuote(es$file[i]), "| grep -v '^#'"), header = FALSE, sep = "\t",
             select = c(1, 2, 3, 7, 8), col.names = c("chr", "pos", "id", "filter", "info"),
             colClasses = list(character = c(1, 3)))
  n_raw <- nrow(v)
  v <- v[filter == "PASS"]
  v[, `:=`(svtype = info_field(info, "SVTYPE"), mate = info_field(info, "MATEID"))]
  n_sgl_ins <- v[svtype %in% c("SGL", "INS"), .N]
  v <- v[!svtype %in% c("SGL", "INS") & !is.na(mate)]
  m <- merge(v[, .(id, chr1 = chr, pos1 = pos, type1 = svtype, mate)],
             v[, .(id2 = id, chr2 = chr, pos2 = pos, type2 = svtype, mate2 = mate)],
             by.x = "mate", by.y = "id2")
  stopifnot(all(m$mate2 == m$id), all(m$type1 == m$type2))
  m <- m[id < mate]                         # one row per junction
  audit[[es$donor[i]]] <<- data.table(donor = es$donor[i], records = n_raw, pass_sgl_ins = n_sgl_ins,
                                      unpaired_pass = nrow(v) - 2L * nrow(m))
  if (!nrow(m)) return(NULL)
  m[, .(donor = es$donor[i], sv_id = id, chr1 = nchr(chr1), pos1 = as.integer(pos1),
        chr2 = nchr(chr2), pos2 = as.integer(pos2),
        svtype = fifelse(nchr(chr1) != nchr(chr2), "TRA", fifelse(type1 %in% c("DEL", "DUP", "INV"), type1, "UNK")),
        build = "hg38")]
}))
stopifnot(all(ev_es$svtype %in% c("DEL", "DUP", "INV", "TRA", "UNK")))

## pcawg consensus
pc <- man[format == "pcawg"]
dir.create("pcawg"); untar(a[3], files = unique(pc$key), exdir = "pcawg")
ev_pc <- rbindlist(lapply(seq_len(nrow(pc)), function(i) {
  b <- fread(cmd = paste("gzip -dc", shQuote(file.path("pcawg", pc$key[i]))),
             colClasses = list(character = c("chrom1", "chrom2")))
  if (!nrow(b)) return(NULL)
  b[, .(donor = pc$donor[i], sv_id = sv_id, chr1 = nchr(chrom1), pos1 = as.integer(end1),
        chr2 = nchr(chrom2), pos2 = as.integer(end2),
        svtype = fcase(svclass == "DEL", "DEL", svclass == "DUP", "DUP",
                       svclass %in% c("h2hINV", "t2tINV"), "INV", svclass == "TRA", "TRA", default = NA_character_),
        build = "hg19")]
}))
stopifnot(!anyNA(ev_pc$svtype))

## icgc release 28
ic <- man[format == "icgc"]
ev_ic <- rbindlist(lapply(unique(ic$file), function(f) {
  k <- ic[file == f]
  x <- fread(cmd = paste("gzip -dc", shQuote(file.path(a[4], f))), sep = "\t",
             select = c("icgc_sample_id", "sv_id", "variant_type", "chr_from", "chr_from_bkpt", "chr_from_strand",
                        "chr_to", "chr_to_bkpt", "chr_to_strand", "assembly_version", "annotation"),
             colClasses = list(character = c("chr_from", "chr_to", "chr_from_strand", "chr_to_strand")))
  x <- unique(x[icgc_sample_id %in% k$key], by = c("icgc_sample_id", "sv_id"))
  stopifnot(all(x$assembly_version == "GRCh37"))
  s1 <- sub("^1$", "+", sub("^-1$", "-", x$chr_from_strand)); s2 <- sub("^1$", "+", sub("^-1$", "-", x$chr_to_strand))
  x[, svtype := fcase(nchr(chr_from) != nchr(chr_to), "TRA",
                      variant_type == "deletion", "DEL",
                      variant_type == "tandem duplication", "DUP",
                      variant_type %in% c("inversion", "fold-back inversion",
                                          "intrachromosomal rearrangement with inverted orientation"), "INV",
                      variant_type == "intrachromosomal rearrangement with non-inverted orientation" &
                        annotation %in% "DEL/ITX", "DEL",
                      variant_type == "intrachromosomal rearrangement with non-inverted orientation" &
                        annotation %in% "DUP/INS/ITX", "DUP",
                      variant_type == "intrachromosomal rearrangement with non-inverted orientation" &
                        s1 == "+" & s2 == "-", "DEL",
                      variant_type == "intrachromosomal rearrangement with non-inverted orientation" &
                        s1 == "-" & s2 == "+", "DUP",
                      default = "UNK")]
  x[, .(donor = k$donor[match(icgc_sample_id, k$key)], sv_id = sv_id, chr1 = nchr(chr_from),
        pos1 = as.integer(chr_from_bkpt), chr2 = nchr(chr_to), pos2 = as.integer(chr_to_bkpt), svtype, build = "hg19")]
}))

## lift GRCh37 ends to hg38
chain_txt <- file.path(tempdir(), "hg19ToHg38.over.chain")
system(paste("gzip -dc", shQuote(a[5]), ">", shQuote(chain_txt)))
chain <- import.chain(chain_txt)
lift <- function(chr, pos) {
  ok <- chr %in% chroms & !is.na(pos) & pos >= 1L
  n <- length(chr)
  out <- data.table(chr = rep(NA_character_, n), pos = rep(NA_integer_, n))
  lo <- liftOver(GRanges(chr[ok], IRanges(pos[ok], width = 1L)), chain)
  one <- lengths(lo) == 1L
  lu <- unlist(lo[one])
  idx <- which(ok)[one]
  out[idx, `:=`(chr = as.character(seqnames(lu)), pos = start(lu))]
  out
}
h19 <- rbind(ev_pc, ev_ic)
e1 <- lift(h19$chr1, h19$pos1); e2 <- lift(h19$chr2, h19$pos2)
h19[, `:=`(chr1 = e1$chr, pos1 = e1$pos, chr2 = e2$chr, pos2 = e2$pos, build = "hg38")]
n_h19 <- nrow(h19)
h19 <- h19[!is.na(chr1) & !is.na(chr2)]

ev <- rbind(ev_es, h19)
n_before <- nrow(ev)
ev <- ev[chr1 %in% chroms & chr2 %in% chroms]
# an inter-chromosomal type must match the lifted chromosomes
ev[chr1 != chr2, svtype := "TRA"]
ev[chr1 == chr2 & svtype == "TRA", svtype := "UNK"]
ev <- unique(ev, by = c("donor", "chr1", "pos1", "chr2", "pos2"))
ev <- merge(ev, dmap, by = "donor")
setcolorder(ev, c("donor", "source", "set", "format", "sv_id", "svtype", "chr1", "pos1", "chr2", "pos2"))
ev[, build := NULL]
n_dedup <- nrow(ev)

## cross-donor recurrent junctions: both ends within +/- tol bp of a junction in a different donor
## (same chromosome pair, ends matched in canonical order). Somatic SVs essentially never recur at the
## same base pair in unrelated tumours; these are germline polymorphisms / artefacts that escaped the
## panel of normals. Flagged junctions are written to an audit file and removed (min_donors donors).
tol <- as.integer(a[6]); min_donors <- as.integer(a[7])
sw <- ev$chr1 > ev$chr2 | (ev$chr1 == ev$chr2 & ev$pos1 > ev$pos2)
cj <- data.table(k = seq_len(nrow(ev)), donor = ev$donor, c1 = fifelse(sw, ev$chr2, ev$chr1), p1 = fifelse(sw, ev$pos2, ev$pos1),
                 c2 = fifelse(sw, ev$chr1, ev$chr2), p2 = fifelse(sw, ev$pos1, ev$pos2))
x <- cj[, .(k, donor, c1, s = p1 - tol, e = p1 + tol, c2, p2)]
y <- cj[, .(k2 = k, donor2 = donor, c1, s = p1, e = p1, c2b = c2, p2b = p2)]
setkey(x, c1, s, e)
hit <- foverlaps(y, x, by.x = c("c1", "s", "e"), type = "within", nomatch = 0L)
hit <- hit[c2 == c2b & abs(p2 - p2b) <= tol]
rec <- hit[, .(rec_donors = uniqueN(donor2)), by = k]      # includes the junction's own donor
ev[, rec_donors := 1L]; ev[rec$k, rec_donors := rec$rec_donors]
flag <- ev[rec_donors >= min_donors]
fwrite(flag, "events_recurrent_xdonor_removed.tsv.gz", sep = "\t")
fwrite(flag[, .(junctions = .N, donors = uniqueN(donor)), by = .(source, format, svtype)][order(source, svtype)],
       "events_recurrent_xdonor_by_source.tsv", sep = "\t")
ev <- ev[rec_donors < min_donors][, rec_donors := NULL]
fwrite(ev, "events_hg38.tsv.gz", sep = "\t")
fwrite(rbindlist(audit), "esvee_record_audit.tsv", sep = "\t")
S <- data.table(item = c("manifest_rows", "manifest_donors", "esvee_junctions", "pcawg_junctions", "icgc_junctions",
                         "grch37_junctions", "grch37_both_ends_lifted", "junctions_before_canonical_filter",
                         "junctions_dedup", "recurrent_xdonor_removed", "junctions_final", "donors_with_junctions"),
                value = c(nrow(man), nrow(dmap), nrow(ev_es), nrow(ev_pc), nrow(ev_ic), n_h19, nrow(h19), n_before,
                          n_dedup, nrow(flag), nrow(ev), uniqueN(ev$donor)))
fwrite(S, "events_summary.tsv", sep = "\t")
fwrite(ev[, .N, by = .(source, format, svtype)][order(source, svtype)], "events_by_source_type.tsv", sep = "\t")
dz <- merge(dmap[, .(donor, source, format)], ev[, .(junctions = .N), by = donor], by = "donor", all.x = TRUE)
dz[is.na(junctions), junctions := 0L]
fwrite(dz[order(-junctions)], "events_per_donor.tsv", sep = "\t")
print(S); print(dz[, .(donors = .N, zero = sum(junctions == 0), median = as.numeric(median(junctions)),
                       max = max(junctions)), by = .(source, format)])
