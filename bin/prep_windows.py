#!/usr/bin/env python3
"""fishHook windows and covariates, identical to the October 2026 380-donor chrX run
(Result/fishhook_380_chrX_20261028/prepare_inputs.py): 49-kb tiles widened by 500 bp per side
(50-kb windows, 1-kb overlap), chr1-22 + chrX; eligible bases = Umap k100 >= 0.9 minus ENCODE blacklist
ENCFF356LFX; tested windows: eligible fraction > 0.75 and GC defined; 10 covariates
(+ window replication timing rt_z_window, added 2026-12-04).
Also writes every junction end with its eligibility and the nearest hg38 RT bin (within 20 kb).
Args: resource_dir events_hg38.tsv.gz rt_hg38.tsv.gz"""
import csv
import gzip
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

RES = Path(sys.argv[1])
events = pd.read_csv(sys.argv[2], sep='\t', dtype={'chr1': str, 'chr2': str})
rt = pd.read_csv(sys.argv[3], sep='\t')
CHROMS = ['chr' + str(i) for i in range(1, 23)] + ['chrX']
TRACKS = ['cpg_fraction', 'DNA_fraction', 'SINE_fraction', 'LINE_fraction',
          'short_tandem_fraction', 'long_tandem_fraction', 'fragile_fraction']


def merge_intervals(intervals):
    intervals = sorted(intervals)
    merged = []
    for start, end in intervals:
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(end, merged[-1][1])
        else:
            merged.append([start, end])
    return np.asarray(merged, dtype=np.int64).reshape(-1, 2)


# junction ends
events = events.reset_index(drop=True)
events['junction'] = np.arange(len(events))
cols = ['donor', 'source', 'set', 'format', 'junction', 'svtype']
e1 = events[cols].assign(side=1, chrom=events.chr1, pos=events.pos1)
e2 = events[cols].assign(side=2, chrom=events.chr2, pos=events.pos2)
ends = pd.concat([e1, e2], ignore_index=True)
ends['eligible'] = False
ends['rt_z'] = np.nan

sizes = {r[0]: int(r[1]) for r in (line.split() for line in (RES / 'hg38.chrom.sizes').read_text().splitlines())}
assert [sizes[c] for c in ['chr1', 'chr2', 'chrX']] == [248956422, 242193529, 156040895]

intervals = {t: defaultdict(list) for t in TRACKS}
blacklist = defaultdict(list)
with gzip.open(RES / 'ENCFF356LFX.bed.gz', 'rt') as handle:
    for line in handle:
        if line.startswith('#'):
            continue
        a = line.split()
        if a[0] in CHROMS:
            blacklist[a[0]].append((int(a[1]), int(a[2])))
with gzip.open(RES / 'cpgIslandExt_hg38.txt.gz', 'rt') as handle:
    for line in handle:
        a = line.split('\t')
        if a[1] in CHROMS:
            intervals['cpg_fraction'][a[1]].append((int(a[2]), int(a[3])))
with gzip.open(RES / 'rmsk_hg38.txt.gz', 'rt') as handle:
    for line in handle:
        a = line.split('\t')
        if a[5] in CHROMS and a[11] in {'DNA', 'SINE', 'LINE'}:
            intervals[a[11] + '_fraction'][a[5]].append((int(a[6]), int(a[7])))
with gzip.open(RES / 'simpleRepeat_hg38.txt.gz', 'rt') as handle:
    for line in handle:
        a = line.split('\t')
        if a[1] in CHROMS:
            period = int(a[5])
            assert period >= 1
            key = 'short_tandem_fraction' if period <= 6 else 'long_tandem_fraction'
            intervals[key][a[1]].append((int(a[2]), int(a[3])))
with (RES / 'fragile_sites.38.csv').open() as handle:
    for row in csv.DictReader(handle):
        if row['Chromosome'] in CHROMS:
            intervals['fragile_fraction'][row['Chromosome']].append((int(row['PosStart']) - 1, int(row['PosEnd'])))

genes = []
with gzip.open(RES / 'gencode.v41.annotation.gtf.gz', 'rt') as handle:
    for line in handle:
        if line.startswith('#'):
            continue
        a = line.rstrip().split('\t')
        if a[2] != 'gene' or a[0] not in CHROMS:
            continue
        attrs = dict(re.findall(r'(\S+) "([^"]+)"', a[8]))
        genes.append(dict(chrom=a[0], start=int(a[3]) - 1, end=int(a[4]), strand=a[6],
                          gene_id=attrs['gene_id'], gene_name=attrs['gene_name'], gene_type=attrs['gene_type']))
gene_df = pd.DataFrame(genes)
assert gene_df.gene_id.is_unique
gene_df.to_csv('gencode_v41_genes.tsv.gz', sep='\t', index=False)
for name in TRACKS:
    for chrom in CHROMS:
        intervals[name][chrom] = merge_intervals(intervals[name][chrom])
    assert sum((a[:, 1] - a[:, 0]).sum() for a in intervals[name].values()) > 0, name
blacklist = {c: merge_intervals(blacklist[c]) for c in CHROMS}


def block_intervals(arr, start, end):
    lo = np.searchsorted(arr[:, 1], start, side='right')
    hi = np.searchsorted(arr[:, 0], end, side='left')
    return arr[lo:hi]


map_bw = pyBigWig.open(str(RES / 'umap_k100_hg38.bw'))
gc_bw = pyBigWig.open(str(RES / 'gc5Base_hg38.bw'))
all_windows = []
for chrom in CHROMS:
    size = sizes[chrom]
    assert map_bw.chroms(chrom) == size and gc_bw.chroms(chrom) == size
    tile_start = np.arange(0, size, 49000, dtype=np.int64)
    starts = np.maximum(0, tile_start - 500)
    stops = np.minimum(size, np.minimum(tile_start + 49000, size) + 500)
    n = len(starts)
    eligible_n, gc_n = np.zeros(n), np.zeros(n)
    gc_sum, map_sum = np.zeros(n), np.zeros(n)
    overlaps = {key: np.zeros(n) for key in TRACKS}
    ix = ends.index[ends.chrom.eq(chrom)].to_numpy()
    positions = ends.loc[ix, 'pos'].to_numpy() - 1
    order = np.argsort(positions)
    ix, positions = ix[order], positions[order]
    assert not len(positions) or (positions.min() >= 0 and positions.max() < size)
    for block_start in range(0, size, 1000000):
        block_end = min(size, block_start + 1000000)
        values = map_bw.values(chrom, block_start, block_end, numpy=True)
        finite = values[np.isfinite(values)]
        assert not len(finite) or (finite.min() >= 0 and finite.max() <= 1)
        good = np.isfinite(values) & (values >= 0.9)
        block_mean = float(np.nan_to_num(values, nan=0).mean(dtype=np.float64))
        for left, right in block_intervals(blacklist[chrom], block_start, block_end):
            good[max(0, left - block_start):min(block_end - block_start, right - block_start)] = False
        lo, hi = np.searchsorted(positions, [block_start, block_end])
        ends.loc[ix[lo:hi], 'eligible'] = good[positions[lo:hi] - block_start]
        wi = np.flatnonzero((starts < block_end) & (stops > block_start))
        left = np.maximum(starts[wi], block_start) - block_start
        right = np.minimum(stops[wi], block_end) - block_start
        prefix = np.r_[0, np.cumsum(good, dtype=np.int64)]
        eligible_part = prefix[right] - prefix[left]
        eligible_n[wi] += eligible_part
        map_sum[wi] += eligible_part * block_mean
        gc = gc_bw.values(chrom, block_start, block_end, numpy=True)
        finite = gc[np.isfinite(gc)]
        assert not len(finite) or (finite.min() >= 0 and finite.max() <= 100)
        valid_gc = good & np.isfinite(gc)
        prefix = np.r_[0.0, np.cumsum(np.where(valid_gc, gc / 100, 0), dtype=np.float64)]
        gc_sum[wi] += prefix[right] - prefix[left]
        prefix = np.r_[0, np.cumsum(valid_gc, dtype=np.int64)]
        gc_n[wi] += prefix[right] - prefix[left]
        for name in TRACKS:
            feature = np.zeros(block_end - block_start, dtype=bool)
            for a, b in block_intervals(intervals[name][chrom], block_start, block_end):
                feature[max(0, a - block_start):min(block_end - block_start, b - block_start)] = True
            prefix = np.r_[0, np.cumsum(feature & good, dtype=np.int64)]
            overlaps[name][wi] += prefix[right] - prefix[left]
    this = pd.DataFrame(dict(chrom=chrom, start0=starts, end=stops, eligible=eligible_n.astype(int),
                             frac_eligible=eligible_n / (stops - starts),
                             gc_fraction=np.divide(gc_sum, gc_n, out=np.full(n, np.nan), where=gc_n > 0),
                             mappability_1Mb=np.divide(map_sum, eligible_n, out=np.full(n, np.nan), where=eligible_n > 0)))
    this['window_id'] = [f'{chrom}:{a + 1}-{b}' for a, b in zip(starts, stops)]
    for name in TRACKS:
        this[name] = np.divide(overlaps[name], eligible_n, out=np.zeros(n), where=eligible_n > 0)
    g = gene_df[gene_df.chrom.eq(chrom)]
    tss = np.sort(np.where(g.strand.eq('+'), g.start, g.end - 1))
    mid = (starts + stops) // 2
    gs, ge = np.maximum(0, mid - 2500000), np.minimum(size, mid + 2500000)
    this['gene_density_5Mb'] = (np.searchsorted(tss, ge) - np.searchsorted(tss, gs)) / ((ge - gs) / 1e6)
    this['include_model'] = (this.frac_eligible > 0.75) & this.gc_fraction.notna()
    r = rt[rt.chrom.eq(chrom)].sort_values('pos')
    # window replication timing: mean rt_z of the 10-kb RT bins whose (lifted) centre lies in the window;
    # windows with no bin take the nearest bin centre within 100 kb, else the genome mean (0) and are counted
    rp_all, rz_all = r.pos.to_numpy() - 1, r.rt_z.to_numpy()
    rt_w = np.full(n, np.nan)
    rt_src = np.full(n, 'none', dtype=object)
    if len(rp_all):
        csum = np.r_[0.0, np.cumsum(rz_all)]
        lo, hi = np.searchsorted(rp_all, starts), np.searchsorted(rp_all, stops)
        has = hi > lo
        rt_w[has] = (csum[hi[has]] - csum[lo[has]]) / (hi[has] - lo[has])
        rt_src[has] = 'bins'
        mid_w = (starts + stops) // 2
        k = np.clip(np.searchsorted(rp_all, mid_w), 0, len(rp_all) - 1)
        km = np.clip(k - 1, 0, len(rp_all) - 1)
        k = np.where(np.abs(rp_all[km] - mid_w) < np.abs(rp_all[k] - mid_w), km, k)
        near = ~has & (np.abs(rp_all[k] - mid_w) <= 100000)
        rt_w[near] = rz_all[k[near]]
        rt_src[near] = 'nearest_100kb'
    rt_src[np.isnan(rt_w)] = 'imputed_0'
    this['rt_z_window'] = np.nan_to_num(rt_w, nan=0.0)
    this['rt_source'] = rt_src
    # nearest RT bin centre within 20 kb
    if len(r) and len(ix):
        rp, rz = r.pos.to_numpy() - 1, r.rt_z.to_numpy()
        j = np.clip(np.searchsorted(rp, positions), 1, len(rp) - 1) if len(rp) > 1 else np.zeros(len(positions), int)
        if len(rp) > 1:
            left_closer = np.abs(positions - rp[j - 1]) <= np.abs(rp[j] - positions)
            j = np.where(left_closer, j - 1, j)
        d = np.abs(rp[j] - positions)
        ends.loc[ix, 'rt_z'] = np.where(d <= 20000, rz[j], np.nan)
    all_windows.append(this)
    print(chrom, 'windows', n, 'included', int(this.include_model.sum()), 'ends', len(ix), flush=True)
windows = pd.concat(all_windows, ignore_index=True)
assert windows.window_id.is_unique
covs = ['mappability_1Mb', 'gc_fraction', 'gene_density_5Mb'] + TRACKS + ['rt_z_window']
assert np.isfinite(windows.loc[windows.include_model, covs]).all().all()
windows['include_model'] = windows['include_model'].astype(int)
ends['eligible'] = ends['eligible'].astype(int)
windows.to_csv('windows_50kb_overlap1kb.tsv.gz', sep='\t', index=False)
ends.to_csv('junction_ends.tsv.gz', sep='\t', index=False)
summary = dict(junctions=int(len(events)), ends=int(len(ends)),
               canonical_ends=int(ends.chrom.isin(CHROMS).sum()), eligible_ends=int(ends.eligible.sum()),
               ends_with_rt=int(ends.rt_z.notna().sum()),
               all_windows=int(len(windows)), tested_windows=int(windows.include_model.sum()), covariates=covs,
               tested_windows_rt_source={k: int(v) for k, v in
                                         windows.loc[windows.include_model.eq(1), 'rt_source'].value_counts().items()},
               eligible_filter='Umap k100 multi-read >=0.9 minus ENCFF356LFX; frac_eligible>0.75',
               chromosomes=CHROMS, coordinate_format='start0/end half-open; end pos 1-based')
Path('preparation_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps(summary, indent=2), flush=True)
