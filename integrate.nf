#!/usr/bin/env nextflow
nextflow.enable.dsl = 2
/*
 * CN / RNA integration of the fishHook v2 hotspots of one donor set (params.int_set, default all; run after main.nf).
 * Gene x SV-family exposures, gene CN model, limma-voom RNA model with sensitivities and evidence tiers,
 * following the October 2026 380-donor integration (bin/integrate_cn_rna.R).
 */

process INTEGRATE {
    container params.r_container
    cpus params.int_cpus; memory "${params.int_mem_gb} GB"; time '12h'
    publishDir "${params.outdir}", mode: 'copy'
    input:
    path regions
    path union_final
    path events
    path sv_manifest
    path gtf
    path counts
    path rna_sheet
    path cov_dir, stageAs: 'cov'
    path oncokb
    path line_sources
    path purist_rdata
    path purist_fun
    path drivers
    output:
    path 'results/*'
    script:
    """
    integrate_cn_rna.R regions=${regions} union_final=${union_final} events=${events} sv_manifest=${sv_manifest} \\
      gtf=${gtf} counts=${counts} rna_sheet=${rna_sheet} cov_dir=cov oncokb=${oncokb} line_sources=${line_sources} \\
      purist_rdata=${purist_rdata} purist_fun=${purist_fun} drivers=${drivers} set=${params.int_set} cores=${task.cpus}
    """
}

workflow {
    INTEGRATE(
        file("${params.fh_run}/sets/results_${params.int_set}/regions_by_family.tsv"),
        file("${params.fh_run}/combined/${params.int_set}_union_final.tsv"),
        file("${params.fh_run}/events/events_hg38.tsv.gz"),
        file(params.sv_manifest),
        file("${params.annot_s3}/gencode.v41.annotation.gtf.gz"),
        file(params.rna_counts),
        file(params.rna_sheet),
        file(params.cov_dir),
        file("${params.resources}/oncokb_cancer_gene_list_v7.5_2026-08-28.tsv"),
        file("${params.resources}/line_elements.38.csv"),
        file("${params.resources}/fitteds_public_2019-02-12.Rdata"),
        file("${params.resources}/purist_functions.R"),
        file("${params.resources}/pdac_drivers_v2.txt")
    )
}
