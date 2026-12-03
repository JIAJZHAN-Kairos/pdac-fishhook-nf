# pdac-fishhook-nf

Recurrent somatic SV breakpoint hotspots in pancreatic cancer whole genomes with
[fishHook](https://github.com/mskilab-org/fishHook) (commit c9c8587), run on AWS Batch via Seqera.

## Junction filter
Junctions whose two ends both lie within 50 bp of a junction in a different donor (>= 2 donors) are
removed as germline polymorphisms or artefacts (audit: `events/events_recurrent_xdonor_removed.tsv.gz`).

## Model
- 50-kb windows with 1-kb overlap (49-kb tiles widened by 500 bp per side), chr1-22 + chrX.
- Eligible bases: Umap k100 >= 0.9 minus the ENCODE blacklist ENCFF356LFX; windows with > 75 % eligible tested.
- Negative-binomial (Gamma-Poisson) regression, offset = eligible bases, 10 covariates (GC, 1-Mb mappability,
  5-Mb gene density, CpG islands, RepeatMasker DNA/SINE/LINE, short/long tandem repeats, HMF fragile sites)
  plus a chrX indicator.
- Five SV families (ALL, DEL, DUP, INV, TRA); primary counts are donors per window (one breakpoint per donor
  per window), uncapped breakpoint density as a sensitivity model.
- Exact NB upper-tail P; Benjamini-Hochberg jointly across the five primary families.

## PCAWG rules (Rheinbay et al. 2020, Nature 578:102, Supplementary Methods 23-24)
- Significant windows: joint q < 0.1.
- Regions: significant windows less than 1 Mb apart are joined together with the sequence between them.
- Post-filters (annotations, nothing removed):
  - late replication: mean replication-timing z-score of the region's breakpoints < -0.5 -> fragile-like
    (constitutive RT = mean of 10 ENCODE/UW Repli-seq wavelet tracks, hg19 10-kb bins lifted to hg38);
  - rearrangement dispersion RD = MAD(partner end) / median(|partner - here|) on a linear genome axis
    (PCAWG's span form for intra-chromosomal junctions; the literal 1e9 inter-chromosomal span gives RD = 0
    for every all-translocation locus, so it is not used); RD < 0.07 -> fusion-like;
  - otherwise labelled deletion-like / duplication-like / mixed by SV-type composition;
  - per-source binomial enrichment (analogue of PCAWG's tumour-type enrichment) and a Fisher test of
    carrier fractions between Esvee and PCAWG-consensus donors.

## Inputs
`--sv_manifest` (donor, source, set, format, file, key), `--sv_dir` (Esvee VCF tar, PCAWG consensus SV
bedpe tgz, ICGC release 28 structural_somatic_mutation files), `--resources` (hg19ToHg38 chain,
`line_elements.38.csv`, a driver gene list). Public annotation tracks are downloaded and cached in `--store`.

## Donor sets (`--sets`)
`primary` (manifest set = primary), `all` (all donors), `esvee`, `pcawg` (single-caller strata);
`COMBINE` reports for each primary region whether it is also found in each other set.
