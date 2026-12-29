nextflow.enable.dsl=2

include { PAIRED_ANALYSIS; REPORT } from './main.nf'

process ANNOTATION {

    container 'airwayflow:4'

    publishDir params.outdir, mode: 'copy'

    input:
    path genes
    path annotation_script

    output:
    path 'results/*.csv', emit: annotated

    script:
    """
    mkdir -p results
    cp ${genes} results/genes.tsv
    Rscript ${annotation_script}
    test -s results/annotated_all_genes.csv
    test -s results/annotated_DEGs.csv
    test -s results/annotated_top50.csv
    """
}

process VISUALIZATION {

    tag "$task_name"

    container 'airwayflow:4'

    publishDir params.outdir, mode: 'copy'

    input:
    path annotations
    path scripts_dir
    each task_name

    output:
    path 'results/*.png'
    path 'results/*.pdf'

    script:
    """
    mkdir -p results
    cp *.csv results/
    Rscript ${scripts_dir}/${task_name}.R
    """
}

process ENRICHMENT {

    tag "$method"

    container 'airwayflow:4'

    publishDir params.outdir, mode: 'copy'

    input:
    path annotations
    path scripts_dir
    each method

    output:
    path "results/${method}"

    script:

    def scriptName = [
        GO: 'go_enrichment.R',
        KEGG: 'kegg_enrichment.R',
        GSEA: 'gsea.R'
    ][method]

    def curves = method == 'GSEA' ?
        "Rscript ${scripts_dir}/gsea_curves.R" : ""

    """
    mkdir -p results
    cp *.csv results/
    Rscript ${scripts_dir}/${scriptName}
    ${curves}
    test -d results/${method}
    """
}

workflow {

    PAIRED_ANALYSIS(
        file("${projectDir}/scripts/analysis.R")
    )

    REPORT(
        file("${projectDir}/scripts/report.py"),
        PAIRED_ANALYSIS.out.genes,
        PAIRED_ANALYSIS.out.samples
    )

    ANNOTATION(
        PAIRED_ANALYSIS.out.genes,
        file("${projectDir}/scripts/annotation.R")
    )

    VISUALIZATION(
        ANNOTATION.out.annotated,
        file("${projectDir}/scripts"),
        ['annotated_heatmap', 'annotated_volcano']
    )

    ENRICHMENT(
        ANNOTATION.out.annotated,
        file("${projectDir}/scripts"),
        ['GO', 'KEGG', 'GSEA']
    )
}
