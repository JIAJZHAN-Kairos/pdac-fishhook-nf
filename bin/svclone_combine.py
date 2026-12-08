#!/usr/bin/env python3
"""Combine per-tumour SVclone outputs into cohort tables.

Each tumour directory (<sample>/) holds: <sample>_prep_audit.tsv, out/<sample>_filtered_svs.tsv,
out/ccube_out/<sample>_cluster_certainty.txt + _subclonal_structure.txt (SV-only model),
out/ccube_out/snvs/<sample>_subclonal_structure.txt (SNV model), post/<sample>_cluster_certainty.txt +
_subclonal_structure.txt (SVs post-assigned to the SNV model). Any of them may be missing if a step failed.

CCF of an SV = average_proportion / purity (mean of the two breakends). Cluster CCF = proportion / purity.
Clonal call (per model) = the SV's assigned cluster has CCF >= --clonal_ccf (default 0.9).
Tumour QC (qc_ok): PURPLE status NORMAL (not the SOMATIC fallback fit), SNV model present with top cluster CCF >= 0.9
(a lower top cluster means the purity fit is off), and cluster/postassign exited 0. Analyses should use qc_ok tumours.
classification = the true SV class (DEL/DUP/INV/INTRX); SVclone itself was given INV as INTRX (CN side, see prep).

Usage: svclone_combine.py <manifest.tsv: donor source key> <dir1> [<dir2> ...] [--clonal_ccf 0.9]
Writes: svclone_sv_ccf.tsv (one row per filtered SV), svclone_tumour_summary.tsv, svclone_clusters.tsv
"""
import os, sys
import pandas as pd

args = [a for a in sys.argv[1:]]
cut = 0.9
if "--clonal_ccf" in args:
    i = args.index("--clonal_ccf"); cut = float(args[i + 1]); del args[i:i + 2]
man = pd.read_csv(args[0], sep="\t", dtype=str)
man["key"] = man["key"].str.strip()
k2d = dict(zip(man.key, man.donor)); k2s = dict(zip(man.key, man.source))
key = ["chr1", "pos1", "dir1", "chr2", "pos2", "dir2"]


def rd(p):
    return pd.read_csv(p, sep="\t", dtype={"chr1": str, "chr2": str, "dir1": str, "dir2": str}) if os.path.exists(p) else None


svs, tum, clus = [], [], []
for d in args[1:]:
    s = os.path.basename(os.path.normpath(d))
    au = rd(f"{d}/{s}_prep_audit.tsv")
    a = dict(zip(au["item"], au["value"])) if au is not None else {}
    pur = float(a.get("purity", "nan"))
    row = dict(sample=s, donor=k2d.get(s), source=k2s.get(s), purity=pur, ploidy=a.get("ploidy"),
               gender=a.get("gender"), sv_junctions=a.get("sv_junctions"), pass_snvs=a.get("pass_snvs"),
               snvs_used=a.get("snvs_used"), purple_status=a.get("purple_status"),
               support_scale=a.get("support_scale"), sv_offset=a.get("sv_offset"))
    rc = rd(f"{d}/{s}_step_rc.tsv")
    rc = dict(zip(rc["item"], rc["value"].astype(str))) if rc is not None else {}
    row["cluster_rc"], row["postassign_rc"] = rc.get("cluster_rc"), rc.get("postassign_rc")
    f = rd(f"{d}/out/{s}_filtered_svs.tsv")
    row["svs_after_filter"] = 0 if f is None else len(f)
    snv_ss = rd(f"{d}/out/ccube_out/snvs/{s}_subclonal_structure.txt")
    for model, sub in (("sv_only", "out/ccube_out"), ("post_snv", "post")):
        cc = rd(f"{d}/{sub}/{s}_cluster_certainty.txt")
        ss = rd(f"{d}/{sub}/{s}_subclonal_structure.txt")
        row[f"{model}_ok"] = cc is not None and ss is not None
        if cc is None or ss is None or f is None:
            continue
        ss = ss.assign(ccf=ss.proportion / pur)
        for _, r in ss.iterrows():
            clus.append(dict(sample=s, donor=row["donor"], model=model, cluster=int(r.cluster), n=int(r.n_ssms),
                             ccf=r.ccf))
        ccf_of = dict(zip(ss.cluster.astype(int), ss.ccf))
        row[f"{model}_n_clusters"] = len(ss)
        row[f"{model}_top_ccf"] = ss.ccf.max()
        cc = cc.assign(**{f"{model}_ccf": (cc.average_proportion1 + cc.average_proportion2) / 2 / pur,
                          f"{model}_cluster": cc.most_likely_assignment.astype(int)})
        cc[f"{model}_cluster_ccf"] = cc[f"{model}_cluster"].map(ccf_of)
        cc[f"{model}_clonal"] = cc[f"{model}_cluster_ccf"] >= cut
        for c in ("pos1", "pos2"):
            cc[c] = cc[c].astype(int)
        f = f.merge(cc[key + [f"{model}_ccf", f"{model}_cluster", f"{model}_cluster_ccf", f"{model}_clonal"]],
                    on=key, how="left")
        row[f"{model}_frac_clonal"] = cc[f"{model}_clonal"].mean()
    if snv_ss is not None:
        snv_ss = snv_ss.assign(ccf=snv_ss.proportion / pur)
        row["snv_n_clusters"] = len(snv_ss)
        row["snv_top_ccf"] = snv_ss.ccf.max()
        for _, r in snv_ss.iterrows():
            clus.append(dict(sample=s, donor=row["donor"], model="snv", cluster=int(r.cluster), n=int(r.n_ssms),
                             ccf=r.ccf))
    if f is not None and len(f):
        f.insert(0, "source", row["source"]); f.insert(0, "donor", row["donor"]); f.insert(0, "sample", s)
        f["purity"] = pur
        if "sv_class" in f.columns:
            f = f.rename(columns={"classification": "svclone_class"}).rename(columns={"sv_class": "classification"})
        svs.append(f)
    row["qc_ok"] = bool(row.get("purple_status") == "NORMAL" and row.get("snv_top_ccf", 0) >= cut
                        and row.get("cluster_rc") == "0" and row.get("postassign_rc") == "0")
    tum.append(row)

keep = ["sample", "donor", "source", "purity", "ID", "esvee_id"] + key + ["classification", "svclone_class", "support", "vf1", "vf2",
        "norm1", "norm2", "gtype1", "gtype2", "cn1_raw", "cn2_raw", "cn_dev", "adjusted_vaf1", "adjusted_vaf2",
        "sv_only_ccf", "sv_only_cluster", "sv_only_cluster_ccf", "sv_only_clonal",
        "post_snv_ccf", "post_snv_cluster", "post_snv_cluster_ccf", "post_snv_clonal"]
out = pd.concat(svs, ignore_index=True) if svs else pd.DataFrame(columns=keep)
for c in keep:
    if c not in out.columns:
        out[c] = pd.NA
out[keep].to_csv("svclone_sv_ccf.tsv", sep="\t", index=False)
pd.DataFrame(tum).to_csv("svclone_tumour_summary.tsv", sep="\t", index=False)
pd.DataFrame(clus).to_csv("svclone_clusters.tsv", sep="\t", index=False)
t = pd.DataFrame(tum)
print("qc_ok", int(t.qc_ok.sum()) if "qc_ok" in t else 0, "tumours", len(t), "with SV-only result", int(t.get("sv_only_ok", pd.Series(dtype=bool)).sum()),
      "with post-assign result", int(t.get("post_snv_ok", pd.Series(dtype=bool)).sum()), "SVs", len(out))
