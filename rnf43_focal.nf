#!/usr/bin/env nextflow
nextflow.enable.dsl = 2
/*
 * Targeted RNF43 test (after integrate.nf): focal (< 1/2/5 Mb) vs large deletions over the RNF43 CDS,
 * with 17q arm CN as covariate (bin/rnf43_focal.R). Same inputs as integrate.nf.
 */

process RNF43_FOCAL {
    container params.r_container
    cpus 4; memory '32 GB'; time '6h'
    publishDir "${params.outdir}", mode: 'copy'
    input:
    path events
    path sv_manifest
    path gtf
    path counts
    path rna_sheet
    path cov_dir, stageAs: 'cov'
    output:
    path 'results/*'
    script:
    """
    rnf43_focal.R events=${events} sv_manifest=${sv_manifest} gtf=${gtf} counts=${counts} rna_sheet=${rna_sheet} \\
      cov_dir=cov set=${params.int_set}
    """
}

workflow {
    RNF43_FOCAL(
        file("${params.fh_run}/events/events_hg38.tsv.gz"),
        file(params.sv_manifest),
        file("${params.annot_s3}/gencode.v41.annotation.gtf.gz"),
        file(params.rna_counts),
        file(params.rna_sheet),
        file(params.cov_dir)
    )
}
