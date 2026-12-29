nextflow.enable.dsl=2

process PAIRED_ANALYSIS {
    publishDir params.outdir, mode: 'copy', overwrite: true
    input:
    path analysis
    output:
    path 'genes.tsv', emit: genes
    path 'samples.tsv', emit: samples
    path 'session.txt'
    path 'pca.pdf'
    script:
    """
    Rscript $analysis
    """
}

process REPORT {
    publishDir params.outdir, mode: 'copy', overwrite: true
    input:
    path renderer
    path genes
    path samples
    output:
    path 'report.html'
    script:
    """
    python3 $renderer
    """
}

workflow {
    PAIRED_ANALYSIS(file("${projectDir}/scripts/analysis.R"))
    REPORT(file("${projectDir}/scripts/report.py"), PAIRED_ANALYSIS.out.genes, PAIRED_ANALYSIS.out.samples)
}
