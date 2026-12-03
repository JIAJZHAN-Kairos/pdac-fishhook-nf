#!/usr/bin/env python3
"""Constitutive replication timing on hg19 10-kb bins: mean of the ENCODE/UW Repli-seq wavelet-smoothed
signal over the given cell lines (bins where every cell line has a value). Writes rt_hg19_10kb.tsv.gz
(chrom, start0, end, rt_mean, n_lines). Higher = earlier replication.
Args: out.tsv.gz bigwig1 [bigwig2 ...]"""
import sys
import numpy as np
import pandas as pd
import pyBigWig

out, files = sys.argv[1], sys.argv[2:]
BIN = 10000
chroms = ['chr' + str(i) for i in range(1, 23)] + ['chrX']
bws = [pyBigWig.open(f) for f in files]
rows = []
for c in chroms:
    lens = [bw.chroms(c) for bw in bws]
    if any(x is None for x in lens):
        print(c, 'missing in some tracks; skipped', flush=True)
        continue
    size = min(lens)
    n = size // BIN
    mats = []
    for bw in bws:
        v = bw.stats(c, 0, n * BIN, nBins=n, type='mean')
        mats.append(np.array([np.nan if x is None else x for x in v], dtype=float))
    m = np.vstack(mats)
    ok = np.isfinite(m).all(axis=0)
    starts = np.arange(n) * BIN
    rows.append(pd.DataFrame(dict(chrom=c, start0=starts[ok], end=starts[ok] + BIN,
                                  rt_mean=m[:, ok].mean(axis=0), n_lines=len(bws))))
    print(c, n, int(ok.sum()), flush=True)
df = pd.concat(rows, ignore_index=True)
df.to_csv(out, sep='\t', index=False, compression='gzip')
print('bins', len(df), 'mean', df.rt_mean.mean(), 'sd', df.rt_mean.std())
