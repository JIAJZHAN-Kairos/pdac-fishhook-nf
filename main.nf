#!/usr/bin/env nextflow
nextflow.enable.dsl = 2
/*
 * PDAC recurrent SV breakpoint hotspots with fishHook (mskilab c9c8587), v2 cohort.
 * Windows/covariates/model as the October 2026 380-donor chrX run; significance and region rules
 * from PCAWG (Rheinbay et al. 2020, Supp. Methods 23-24): joint q < 0.1, merge < 1 Mb, late-replication
 * and rearrangement-dispersion post-filters. Donor sets fitted separately (params.sets).
 */


process FETCH_RESOURCES {
    container params.container
    cpus 1; memory '2 GB'; time '3h'
    storeDir "${params.store}/resources_v1"
    input:
    path s3_files, stageAs: 's3in/*'   // GENCODE v41 GTF, ENCFF356LFX, hg38.chrom.sizes (EBI is unreachable from Batch)
    output:
    path 'resources', emit: dir
    script:
    """
    set -euo pipefail
    mkdir -p resources && cd resources
    get() { for n in 1 2 3 4 5; do wget -q --tries=3 --timeout=120 -c -O "\$1" "\$2" && break; echo "retry \$n \$1" >&2; sleep 30; done; test -s "\$1"; }
    get umap_k100_hg38.bw          ${params.ucsc}/gbdb/hg38/hoffmanMappability/k100.Umap.MultiTrackMappability.bw
    get gc5Base_hg38.bw            ${params.ucsc}/gbdb/hg38/bbi/gc5BaseBw/gc5Base.bw
    get cpgIslandExt_hg38.txt.gz   ${params.ucsc}/goldenPath/hg38/database/cpgIslandExt.txt.gz
    get rmsk_hg38.txt.gz           ${params.ucsc}/goldenPath/hg38/database/rmsk.txt.gz
    get simpleRepeat_hg38.txt.gz   ${params.ucsc}/goldenPath/hg38/database/simpleRepeat.txt.gz
    cp -L ../s3in/* .
    get fragile_sites.38.csv       https://raw.githubusercontent.com/hartwigmedical/hmftools/9841857324e6b821536ec5dbe812c62f8909ed5e/linx/src/main/resources/sites/fragile_sites.38.csv
    # sizes recorded in the October run's resource manifest
    test \$(stat -c%s umap_k100_hg38.bw) -eq 864604710
    test \$(stat -c%s gc5Base_hg38.bw) -eq 1764507851
    test \$(stat -c%s rmsk_hg38.txt.gz) -eq 155633856
    test \$(stat -c%s simpleRepeat_hg38.txt.gz) -eq 29804554
    test \$(stat -c%s cpgIslandExt_hg38.txt.gz) -eq 717984
    test \$(stat -c%s gencode.v41.annotation.gtf.gz) -eq 49042889
    echo "393688b4f06c9ce26165d47433dd8c37  ENCFF356LFX.bed.gz" | md5sum -c -
    sha256sum * > ../resources.sha256 && mv ../resources.sha256 .
    """
}

process INSTALL_FISHHOOK {
    container params.container
    cpus 1; memory '4 GB'; time '1h'
    storeDir "${params.store}/rlib_fishhook_c9c8587"
    output:
    path 'Rlib.tar.gz', emit: rlib
    script:
    """
    set -euo pipefail
    wget -q -O gUtils.tar.gz https://codeload.github.com/mskilab-org/gUtils/tar.gz/095377ab04195aecf6ebb8397072b24864c81599
    wget -q -O fishHook.tar.gz https://codeload.github.com/mskilab-org/fishHook/tar.gz/c9c8587b1b27d4f3ef661543f7b6aff57cf96cc8
    mkdir -p Rlib src && tar xzf gUtils.tar.gz -C src && tar xzf fishHook.tar.gz -C src
    R CMD INSTALL --no-test-load -l Rlib src/gUtils-*
    R CMD INSTALL -l Rlib src/fishHook-*
    R_LIBS=\$PWD/Rlib Rscript -e 'library(fishHook); cat(as.character(packageVersion("fishHook")), "\\n")'
    tar czf Rlib.tar.gz Rlib
    """
}

process PREP_RT {
    container params.container
    cpus 1; memory '8 GB'; time '2h'
    storeDir "${params.store}/rt_uw_repliseq_10lines_v1"
    input:
    path chain19to38
    output:
    path 'rt_hg38_10kb.tsv.gz', emit: rt
    path 'rt_md5.txt'
    script:
    def lines = ['Bj','Gm12878','Helas3','Hepg2','Huvec','Imr90','K562','Mcf7','Nhek','Sknsh']
    def files = lines.collect { l -> "wgEncodeUwRepliSeq${l}WaveSignalRep1.bigWig" }.join(' ')
    """
    set -euo pipefail
    base=${params.ucsc}/goldenPath/hg19/encodeDCC/wgEncodeUwRepliSeq
    wget -q -O md5sum.txt \$base/md5sum.txt
    for f in ${files}; do wget -q -O \$f \$base/\$f; done
    # UCSC md5sum.txt lines are "<file> <md5>"
    for f in ${files}; do m=\$(awk -v f=\$f '\$1==f{print \$2}' md5sum.txt); echo "\$m  \$f"; done > rt_md5.txt
    md5sum -c rt_md5.txt
    prep_rt.py rt_hg19_10kb.tsv.gz ${files}
    lift_rt.R rt_hg19_10kb.tsv.gz ${chain19to38} rt_hg38_10kb.tsv.gz
    """
}

process PREP_EVENTS {
    container params.container
    cpus 2; memory '16 GB'; time '3h'
    publishDir "${params.outdir}/events", mode: 'copy'
    input:
    path manifest
    path esvee_tar
    path pcawg_tgz
    path icgc, stageAs: 'icgc/*'
    path chain19to38
    output:
    path 'events_hg38.tsv.gz', emit: events
    path '*.tsv*'
    script:
    """
    prep_events.R ${manifest} ${esvee_tar} ${pcawg_tgz} icgc ${chain19to38} ${params.recur_tol} ${params.recur_min_donors}
    """
}

process PREP_WINDOWS {
    container params.container
    cpus 2; memory '24 GB'; time '6h'
    publishDir "${params.outdir}/prepared", mode: 'copy'
    input:
    path resources
    path events
    path rt
    output:
    tuple path('windows_50kb_overlap1kb.tsv.gz'), path('junction_ends.tsv.gz'), path('gencode_v41_genes.tsv.gz'), emit: prepared
    path 'preparation_summary.json'
    script:
    """
    prep_windows.py ${resources} ${events} ${rt}
    """
}

process FIT_SET {
    tag "${set}"
    container params.container
    cpus 1; memory '16 GB'; time '6h'
    publishDir "${params.outdir}/sets", mode: 'copy'
    input:
    each set
    tuple path(windows), path(ends), path(genes)
    path events
    path rlib
    path l1
    path fragile
    path drivers
    output:
    path "results_${set}", emit: dir
    script:
    """
    set -euo pipefail
    tar xzf ${rlib}
    export R_LIBS=\$PWD/Rlib OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    run_models.R ${set} ${windows} ${ends} ${events} ${genes} ${l1} ${fragile} ${drivers} \
        ${params.q_cut} ${params.merge_gap} ${params.rt_late} ${params.rd_fusion}
    mv results results_${set}
    """
}

process COMBINE {
    container params.container
    cpus 1; memory '8 GB'; time '1h'
    publishDir "${params.outdir}/combined", mode: 'copy'
    input:
    path dirs
    output:
    path '*.tsv'
    script:
    """
    combine_sets.R ${params.primary_set} ${params.q_cut} ${dirs}
    """
}

workflow {
    def B = params.sv_dir
    chain = file("${params.resources}/hg19ToHg38.over.chain.gz", checkIfExists: true)
    FETCH_RESOURCES(['gencode.v41.annotation.gtf.gz', 'ENCFF356LFX.bed.gz', 'hg38.chrom.sizes'].collect { f ->
        file("${params.annot_s3}/${f}", checkIfExists: true) })
    INSTALL_FISHHOOK()
    PREP_RT(chain)
    PREP_EVENTS(file(params.sv_manifest, checkIfExists: true), file("${B}/esvee_vcfs.tar", checkIfExists: true),
                file("${B}/final_consensus_sv_bedpe_passonly.icgc.public.tgz", checkIfExists: true),
                [file("${B}/structural_somatic_mutation.PACA-AU.tsv.gz", checkIfExists: true),
                 file("${B}/structural_somatic_mutation.PACA-CA.tsv.gz", checkIfExists: true)], chain)
    PREP_WINDOWS(FETCH_RESOURCES.out.dir, PREP_EVENTS.out.events, PREP_RT.out.rt)
    sets = params.sets.tokenize(',')
    FIT_SET(sets, PREP_WINDOWS.out.prepared, PREP_EVENTS.out.events, INSTALL_FISHHOOK.out.rlib,
            file("${params.resources}/line_elements.38.csv", checkIfExists: true),
            FETCH_RESOURCES.out.dir.map { d -> d.resolve('fragile_sites.38.csv') },
            file("${params.resources}/pdac_drivers_v2.txt", checkIfExists: true))
    COMBINE(FIT_SET.out.dir.collect())
}
