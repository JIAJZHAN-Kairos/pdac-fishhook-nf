#!/usr/bin/env python3
"""Build SVclone filter-step inputs for one ESVEE tumour, without BAMs.

SVclone's count step reads the BAM to count, at each breakend, reads supporting the junction and normal reads
crossing it. ESVEE already reports both per breakend (tumour FORMAT): VF = variant fragments, REF = reads
across the breakend, REFPAIR = read pairs spanning it, with AF = VF / (VF + REF + REFPAIR). So:
    support = round(mean(VF at the two breakends))   (put in split1; split2 = spanning = 0)
    norm1   = REF + REFPAIR at breakend 1,  norm2 = same at breakend 2
SV set = the one fishHook uses: FILTER PASS, breakend pairs joined by ID <-> MATEID, SGL and INS dropped,
chr1-22/X only; with --keep, only junctions in the fishHook event table (drops the cross-donor recurrent
artefacts fishHook removed). Class: TRA if chromosomes differ (SVclone INTRX), else ESVEE SVTYPE (DEL/DUP/INV).
Direction from the BND ALT: base first (t[p[, t]p]) = '+', bracket first (]p]t, [p[t) = '-'.

Copy number: PURPLE cnv.somatic.tsv -> Battenberg-style table (nMaj1_A, nMin1_A = rounded major/minor allele CN,
frac1_A = 1, i.e. clonal integer states). Purity/ploidy and sex from PURPLE purity.tsv.
SNVs (for the SNV model that SVs are post-assigned to): PURPLE somatic VCF, PASS single-base substitutions on
chr1-22/X with >= 1 alt read, tumour AD only; at most --max_snvs (random, fixed seed).

Support calibration (--support_scale, default 1): support = round(mean VF * scale). ESVEE VF undercounts junction
fragments relative to REF/REFPAIR by ~10% (clonal-mode CCF ~0.90 for copy-neutral SVs in monoclonal tumours, the same
for every SV class and cohort, 2026-12-09), so the cohort run uses a single constant scale (1.10), not per-class factors.

Copy-number side: SVclone reads each breakend's CN at pos -/+ sv_offset; for intra-chromosomal SVs it always takes the
outer side of [pos1, pos2] (right for DEL and DUP by design, wrong for one end of every inversion: a ++ or -- foldback
keeps the inner side). SVclone uses the class only for that side choice and for DUP normal-read adjustment
(dna_gain_class), so INV is passed to SVclone as INTRX (side from the breakend direction); the true class is in sv_class.
With PURPLE segments breakend-exact, sv_offset is 10 bp (config). The PURPLE CN SVclone will see at each end is written
as cn1_raw/cn2_raw (total CN, unrounded) and cn_dev (largest |allele CN - rounded| over the two ends).

Usage: svclone_prep.py <sample> <esvee.vcf.gz> <purple.cnv.somatic.tsv> <purple.purity.tsv> <purple.somatic.vcf.gz>
                       [--max_snvs 5000] [--keep <file of ESVEE sv_ids to keep: the fishHook event set>]
                       [--support_scale 1.0] [--sv_offset 10]
Writes: <sample>_svinfo.txt, <sample>_cnv.txt, <sample>_purity_ploidy.txt, <sample>_snvs.vcf, <sample>_read_params.txt,
        <sample>_sex.txt, <sample>_prep_audit.tsv
"""
import gzip, random, sys

sample, es_vcf, cnv_tsv, pur_tsv, snv_vcf = sys.argv[1:6]
max_snvs = int(sys.argv[sys.argv.index("--max_snvs") + 1]) if "--max_snvs" in sys.argv else 5000
keep = set(open(sys.argv[sys.argv.index("--keep") + 1]).read().split()) if "--keep" in sys.argv else None
scale = float(sys.argv[sys.argv.index("--support_scale") + 1]) if "--support_scale" in sys.argv else 1.0
offset = int(sys.argv[sys.argv.index("--sv_offset") + 1]) if "--sv_offset" in sys.argv else 10
CHR = {f"chr{c}" for c in list(range(1, 23)) + ["X"]}
audit = {}


def info(s):
    d = {}
    for kv in s.split(";"):
        k, _, v = kv.partition("=")
        d[k] = v
    return d


# ---- copy number ----
import bisect
segs, n_seg = {}, 0
with open(cnv_tsv) as f, open(f"{sample}_cnv.txt", "w") as o:
    h = f.readline().rstrip("\n").split("\t")
    ix = {k: h.index(k) for k in ("chromosome", "start", "end", "majorAlleleCopyNumber", "minorAlleleCopyNumber")}
    o.write("chr\tstartpos\tendpos\tnMaj1_A\tnMin1_A\tfrac1_A\tnMaj2_A\tnMin2_A\tfrac2_A\n")
    for line in f:
        x = line.rstrip("\n").split("\t")
        if x[ix["chromosome"]] not in CHR:
            continue
        rmj, rmn = float(x[ix["majorAlleleCopyNumber"]]), float(x[ix["minorAlleleCopyNumber"]])
        mj, mn = max(0, round(rmj)), max(0, round(rmn))
        o.write(f"{x[ix['chromosome']]}\t{x[ix['start']]}\t{x[ix['end']]}\t{mj}\t{mn}\t1\tNA\tNA\tNA\n")
        segs.setdefault(x[ix["chromosome"]], []).append((int(x[ix["start"]]), int(x[ix["end"]]), rmj, rmn, mj, mn))
        n_seg += 1
audit["cn_segments"] = n_seg


def cn_at(ch, pos):
    """(raw total CN, max |allele CN - rounded|) of the PURPLE segment holding pos, or (nan, nan)."""
    L = segs.get(ch, [])
    i = bisect.bisect_right([g[0] for g in L], pos) - 1
    if i < 0 or pos > L[i][1]:
        return float("nan"), float("nan")
    g = L[i]
    return g[2] + g[3], max(abs(max(0., g[2]) - g[4]), abs(max(0., g[3]) - g[5]))


# ---- SVs ----
bes = {}
n_rec = 0
with gzip.open(es_vcf, "rt") as f:
    for line in f:
        if line[0] == "#":
            continue
        n_rec += 1
        x = line.rstrip("\n").split("\t")
        if x[6] != "PASS":
            continue
        inf = info(x[7])
        t = inf.get("SVTYPE")
        if t in ("SGL", "INS") or "MATEID" not in inf:
            continue
        fm = dict(zip(x[8].split(":"), x[-1].split(":")))          # tumour = last sample column
        alt = x[4]
        bes[x[2]] = dict(chr=x[0], pos=int(x[1]), mate=inf["MATEID"], svtype=t,
                         dir="-" if alt[0] in "[]" else "+",
                         vf=int(fm["VF"]), ref=int(fm["REF"]), refpair=int(fm["REFPAIR"]))
audit["esvee_records"] = n_rec
audit["pass_paired_breakends"] = len(bes)

rows, seen = [], set()
for i, b in bes.items():
    j = b["mate"]
    if j not in bes or i in seen:
        continue
    m = bes[j]
    assert m["mate"] == i and m["svtype"] == b["svtype"]
    seen.update((i, j))
    lo, hi = (i, j) if i < j else (j, i)        # fishHook sv_id = the lexically smaller breakend ID
    a, c = bes[lo], bes[hi]
    if a["chr"] not in CHR or c["chr"] not in CHR:
        continue
    if keep is not None and lo not in keep:
        audit["dropped_not_in_fishhook"] = audit.get("dropped_not_in_fishhook", 0) + 1
        continue
    if a["chr"] == c["chr"] and a["pos"] > c["pos"]:
        a, c = c, a
    cls = "INTRX" if a["chr"] != c["chr"] else a["svtype"]
    svc_cls = "INTRX" if cls == "INV" else cls                 # side from direction for inversions (see header)
    sup = int(round((a["vf"] + c["vf"]) / 2 * scale))
    n1, n2 = a["ref"] + a["refpair"], c["ref"] + c["refpair"]
    if svc_cls == "INTRX":                                      # the CN position SVclone will read (run_filter.py)
        q1 = a["pos"] - offset if a["dir"] == "+" else a["pos"] + offset
        q2 = c["pos"] - offset if c["dir"] == "+" else c["pos"] + offset
    else:
        q1, q2 = a["pos"] - offset, c["pos"] + offset
    (cn1, d1), (cn2, d2) = cn_at(a["chr"], q1), cn_at(c["chr"], q2)
    rows.append([a["chr"], a["pos"], a["dir"], c["chr"], c["pos"], c["dir"], svc_cls,
                 sup, 0, 0, sup, n1, n2, n1, n2, 0,
                 sup / (sup + n1) if sup + n1 else 0, sup / (sup + n2) if sup + n2 else 0,
                 lo, a["vf"], c["vf"], cls, round(cn1, 3), round(cn2, 3), round(max(d1, d2), 3)])
audit["sv_junctions"] = len(rows)
cols = ["chr1", "pos1", "dir1", "chr2", "pos2", "dir2", "classification", "split1", "split2", "spanning", "support",
        "norm1", "norm2", "win_norm1", "win_norm2", "anomalous", "vaf1", "vaf2", "esvee_id", "vf1", "vf2",
        "sv_class", "cn1_raw", "cn2_raw", "cn_dev"]
with open(f"{sample}_svinfo.txt", "w") as o:
    o.write("ID\t" + "\t".join(cols) + "\n")
    for k, r in enumerate(rows, 1):
        o.write(f"{k}\t" + "\t".join(map(str, r)) + "\n")


# ---- purity / ploidy / sex ----
with open(pur_tsv) as f:
    h = f.readline().rstrip("\n").split("\t")
    v = dict(zip(h, f.readline().rstrip("\n").split("\t")))
with open(f"{sample}_purity_ploidy.txt", "w") as o:
    o.write(f"sample\tpurity\tploidy\n{sample}\t{float(v['purity'])}\t{float(v['ploidy'])}\n")
sex = "XY" if v["gender"].upper().startswith("MALE") else "XX"
open(f"{sample}_sex.txt", "w").write(sex + "\n")
audit.update(purity=v["purity"], ploidy=v["ploidy"], gender=v["gender"], purple_status=v.get("status", "NA"),
             support_scale=scale, sv_offset=offset)

# ---- read params (only the size filter would use them; size_filter is set explicitly in the config) ----
open(f"{sample}_read_params.txt", "w").write("sample\tread_len\tinsert_mean\tinsert_std\n"
                                              f"{sample}\t151\t450\t100\n")

# ---- SNVs ----
snvs = []
with gzip.open(snv_vcf, "rt") as f:
    for line in f:
        if line[0] == "#":
            continue
        x = line.rstrip("\n").split("\t")
        if x[6] != "PASS" or x[0] not in CHR or len(x[3]) != 1 or len(x[4]) != 1:
            continue
        fm = dict(zip(x[8].split(":"), x[-1].split(":")))
        ad = fm.get("AD", "").split(",")
        if len(ad) < 2 or int(ad[1]) < 1:
            continue
        snvs.append((x[0], x[1], x[3], x[4], ad[0], ad[1]))
audit["pass_snvs"] = len(snvs)
random.seed(1)
if len(snvs) > max_snvs:
    snvs = random.sample(snvs, max_snvs)
order = {f"chr{c}": k for k, c in enumerate(list(range(1, 23)) + ["X"])}
snvs.sort(key=lambda s: (order[s[0]], int(s[1])))
audit["snvs_used"] = len(snvs)
with open(f"{sample}_snvs.vcf", "w") as o:
    o.write("##fileformat=VCFv4.2\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n")
    o.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n")
    for c, p, r, a, n_ref, n_alt in snvs:
        o.write(f"{c}\t{p}\t.\t{r}\t{a}\t.\tPASS\t.\tAD\t{n_ref},{n_alt}\n")

with open(f"{sample}_prep_audit.tsv", "w") as o:
    o.write("sample\titem\tvalue\n")
    for k, v in audit.items():
        o.write(f"{sample}\t{k}\t{v}\n")
print(sample, audit)
