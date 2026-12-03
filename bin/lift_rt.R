#!/usr/bin/env Rscript
# hg19 10-kb RT bins -> hg38 bin centres (exactly one liftOver hit, same chromosome); genome-wide z-score
# (rt_z: mean 0, sd 1 over lifted bins; negative = late). Args: rt_hg19.tsv.gz hg19ToHg38.over.chain.gz out.tsv.gz
suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(rtracklayer) })
a <- commandArgs(TRUE)
rt <- fread(cmd = paste("gzip -dc", shQuote(a[1])))
chain_txt <- file.path(tempdir(), "chain")
system(paste("gzip -dc", shQuote(a[2]), ">", shQuote(chain_txt)))
mid <- as.integer(rt$start0 + 5001L)
lo <- liftOver(GRanges(rt$chrom, IRanges(mid, width = 1L)), import.chain(chain_txt))
one <- which(lengths(lo) == 1L); lu <- unlist(lo[one])
out <- data.table(chrom = as.character(seqnames(lu)), pos = start(lu), rt_mean = rt$rt_mean[one])
out <- out[chrom == rt$chrom[one]]
out[, rt_z := (rt_mean - mean(rt_mean)) / sd(rt_mean)]
setorder(out, chrom, pos)
fwrite(out, a[3], sep = "\t")
cat("hg19 bins", nrow(rt), "lifted", nrow(out), "\n")
