#!/usr/bin/env nextflow
nextflow.enable.dsl = 2
/*
 * SV clonality (cancer cell fraction) for the ESVEE tumours with SVclone 1.1.4 (ccube), without BAMs.
 * PREP     : per tumour, SVclone count-step table built from ESVEE breakend read counts (VF, REF, REFPAIR),
 *            PURPLE segment CN (rounded allele CN), purity/ploidy/sex, PURPLE PASS SNVs (<= max_snvs)
 *            (bin/svclone_prep.py). SV set = fishHook event table (same junctions as the hotspot analysis).
 *            2026-12-09: sv_offset 10 bp (was SVclone's 100 kb default), INV passed as INTRX so the CN side follows
 *            the breakend direction, support scaled by a constant 1.10 (ESVEE VF undercount), step exit codes kept.
 * SVCLONE  : svclone filter -> cluster (SV-only and SNV models) -> postassign (SVs onto the SNV model).
 * COMBINE  : cohort tables (bin/svclone_combine.py).
 */

params.svc_container = 'quay.io/biocontainers/svclone:1.1.4--pyr44hdfd78af_0'
params.purple_tar    = null      // tar with cnv_somatic/, purple_purity/, purple_somatic_vcf/ for the ESVEE keys
params.svc_samples   = ''        // optional comma-separated ESVEE keys (pilot); empty = all ESVEE tumours
params.max_snvs      = 5000
params.clonal_ccf    = 0.9
params.support_scale = 1.10      // ESVEE VF -> junction support; clonal-mode CCF of copy-neutral SVs was ~0.90 at 1.0
params.sv_offset     = 10        // bp; also written into the SVclone config

process PREP {
    container params.svc_container
    cpus 2; memory '8 GB'; time '4h'
    publishDir "${params.outdir}/prep_audit", mode: 'copy', pattern: 'prep_audit.tsv'
    input:
    path sv_manifest
    path esvee_tar
    path purple_tar
    path events
    output:
    path 'prep/*', type: 'dir', emit: dirs
    path 'prep_audit.tsv'
    path 'esvee_manifest.tsv', emit: man
    script:
    """
    tar -xf ${esvee_tar}
    tar -xf ${purple_tar}
    python3 - <<'EOF'
import csv, gzip
sel = set(x for x in "${params.svc_samples}".split(",") if x)
rows = [r for r in csv.DictReader(open("${sv_manifest}"), delimiter="\\t") if r["format"] == "esvee"]
for r in rows:
    r["key"] = r["key"].strip()
rows = [r for r in rows if not sel or r["key"] in sel]
assert rows, "no ESVEE tumours selected"
keep = {}
with gzip.open("${events}", "rt") as f:
    h = f.readline().rstrip("\\n").split("\\t")
    for line in f:
        x = dict(zip(h, line.rstrip("\\n").split("\\t")))
        if x["format"] == "esvee":
            keep.setdefault(x["donor"], []).append(x["sv_id"])
with open("esvee_manifest.tsv", "w") as o:
    o.write("donor\\tsource\\tkey\\tfile\\n")
    for r in rows:
        o.write(f"{r['donor']}\\t{r['source']}\\t{r['key']}\\t{r['file']}\\n")
        open(f"keep_{r['key']}.txt", "w").write("\\n".join(keep.get(r["donor"], [])) + "\\n")
EOF
    echo -e "sample\\titem\\tvalue" > prep_audit.tsv
    tail -n +2 esvee_manifest.tsv | while IFS=\$'\\t' read donor source key file; do
        mkdir -p prep/\$key
        ( cd prep/\$key && svclone_prep.py \$key ../../\$file ../../cnv_somatic/\$key.purple.cnv.somatic.tsv \\
            ../../purple_purity/\$key.purple.purity.tsv ../../purple_somatic_vcf/\$key.purple.somatic.vcf.gz \\
            --max_snvs ${params.max_snvs} --keep ../../keep_\$key.txt \\
            --support_scale ${params.support_scale} --sv_offset ${params.sv_offset} > prep.log 2>&1 )
        tail -n +2 prep/\$key/\${key}_prep_audit.tsv >> prep_audit.tsv
    done
    """
}

process SVCLONE {
    tag "${s}"
    container params.svc_container
    cpus 4; memory { 8.GB * task.attempt }; time { 6.h * task.attempt }
    errorStrategy { task.attempt < 2 ? 'retry' : 'ignore' }
    maxRetries 1
    publishDir "${params.outdir}/per_tumour", mode: 'copy'
    input:
    tuple val(s), path(d, stageAs: 'in/*')
    path cfg
    output:
    path "${s}", emit: res
    script:
    """
    cp -rL in/${s} ${s}
    cd ${s}
    sex=\$(cat ${s}_sex.txt)
    sed 's/^sv_offset:.*/sv_offset: ${params.sv_offset}/' ../${cfg} > run_config.ini
    svclone filter -s ${s} -i ${s}_svinfo.txt -c ${s}_cnv.txt -p ${s}_purity_ploidy.txt --params ${s}_read_params.txt \\
        --snvs ${s}_snvs.vcf --snv_format mutect -o out --config run_config.ini 2>&1 | tee filter.log >&2
    test \${PIPESTATUS[0]} -eq 0
    svclone cluster -s ${s} -o out --config run_config.ini --\$sex 2>&1 | tee cluster.log >&2
    cl_rc=\${PIPESTATUS[0]}
    pa_rc=NA
    if [ -f out/ccube_out/${s}_ccube_sv_results.RData ] && [ -f out/ccube_out/snvs/${s}_ccube_snv_results.RData ]; then
        svclone postassign -s ${s} --svs out/ccube_out/${s}_ccube_sv_results.RData \\
            --snvs out/ccube_out/snvs/${s}_ccube_snv_results.RData -o post 2>&1 | tee postassign.log >&2
        pa_rc=\${PIPESTATUS[0]}
    fi
    echo -e "sample\\titem\\tvalue\\n${s}\\tcluster_rc\\t\$cl_rc\\n${s}\\tpostassign_rc\\t\$pa_rc" > ${s}_step_rc.tsv
    rm -f ${s}_snvs.vcf
    """
}

process COMBINE {
    container params.svc_container
    cpus 2; memory '8 GB'; time '2h'
    publishDir "${params.outdir}", mode: 'copy'
    input:
    path man
    path dirs
    output:
    path 'svclone_*.tsv'
    script:
    """
    svclone_combine.py ${man} ${dirs} --clonal_ccf ${params.clonal_ccf}
    """
}

workflow {
    PREP(file(params.sv_manifest), file("${params.sv_dir}/esvee_vcfs.tar"), file(params.purple_tar),
         file("${params.fh_run}/events/events_hg38.tsv.gz"))
    SVCLONE(PREP.out.dirs.flatten().map { tuple(it.name, it) }, file("${projectDir}/assets/svclone_config.ini"))
    COMBINE(PREP.out.man, SVCLONE.out.res.collect())
}
