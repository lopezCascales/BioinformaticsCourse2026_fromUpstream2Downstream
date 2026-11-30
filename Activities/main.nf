#!/usr/bin/env nextflow
// Nextflow DSL2 version of the same workflow.
// Run: nextflow run main.nf -profile docker      (or -with-conda environment.yml)
// Resume after a failure: add -resume

nextflow.enable.dsl = 2

params.depth_glob     = "data/*.depth.tsv"
params.panel_bed      = "data/panel.bed"
params.min_depth      = 20
params.merge_distance = 10
params.outdir         = "results_nf"

process COVERAGE {
    tag "$sample"
    publishDir params.outdir, mode: 'copy'
    container 'python:3.12-slim'

    input:
    tuple val(sample), path(depth)
    path bed
    path script

    output:
    tuple val(sample), path("${sample}.targets.tsv"), emit: targets
    path "${sample}.gaps.bed"
    path "${sample}.provenance.json"

    script:
    """
    python ${script} --depth ${depth} --targets ${bed} \\
        --min-depth ${params.min_depth} --merge-distance ${params.merge_distance} --out ${sample}
    """
}

process SUMMARY {
    publishDir params.outdir, mode: 'copy'
    container 'python:3.12-slim'

    input:
    path tables

    output:
    path "cohort_summary.tsv"

    script:
    """
    head -n1 \$(ls *.targets.tsv | head -n1) | sed 's/^/sample\\t/' > cohort_summary.tsv
    for f in *.targets.tsv; do tail -n +2 \$f | sed "s/^/\${f%.targets.tsv}\\t/"; done >> cohort_summary.tsv
    """
}

workflow {
    depth_ch = Channel.fromPath(params.depth_glob)
                      .map { f -> tuple(f.baseName.replace('.depth', ''), f) }
    COVERAGE(depth_ch, file(params.panel_bed), file("panel_coverage.py"))
    SUMMARY(COVERAGE.out.targets.map { it[1] }.collect())
}
