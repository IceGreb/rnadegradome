// Results plots per condition (DL-117, DL-123, DL-124): feature classes, cap fraction, and with cleavage tables
// significant sites per sRNA (replicate bars), fold change vs adjusted p (per sample), nanoPARE's ECDF pages (per sample, class, window).
// in:  [ meta, capped.classified.bed, noncapped.classified.bed, [ cleavage tables of the condition's samples ] ] (CLASSIFY_FEATURES, CLEAVAGE_STATS);
//      `--min_uug <x>` via ext.args
// out: pdf [ meta, *.pdf ]; mqc [ meta, *_mqc.tsv ] (MultiQC custom content)
process PLOT_RESULTS {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/12/122cc8319bf7bad2f020ef80ce78ea3a9adb58c2a0d75df8e19a9052b8cc3b41/data'
        : 'community.wave.seqera.io/library/r-base_r-ggplot2_r-optparse:16968047ae63c17e'}"

    input:
    tuple val(meta), path(capped), path(noncapped), path(cleavage, stageAs: 'cleavage/*')

    output:
    tuple val(meta), path("*.pdf"), emit: pdf
    tuple val(meta), path("*_mqc.tsv"), emit: mqc
    tuple val("${task.process}"), val('r-base'), eval('Rscript -e "cat(strsplit(R.version[[\'version.string\']], \' \')[[1]][3])"'), emit: versions_r, topic: versions
    tuple val("${task.process}"), val('r-ggplot2'), eval('Rscript -e "cat(as.character(packageVersion(\'ggplot2\')))"'), emit: versions_ggplot2, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    plot_results.R \\
        --capped ${capped} \\
        --noncapped ${noncapped} \\
        --cleavage_dir cleavage \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.feature_classes.pdf ${prefix}.feature_classes_mqc.tsv
    """
}
