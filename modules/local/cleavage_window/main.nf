// EndCut step 1 (DL-027, DL-050): reads at predicted slice sites and the highest flank, per sample, sRNA set and window.
// in:  [ meta, transcript.capmasked.bedgraph, predicted sites BED ] (meta.set = real|shuffled, meta.window = 20|50)
// out: sites [ meta, <prefix>.window_<W>.sites.tsv ] (CLEAVAGE_STATS)
process CLEAVAGE_WINDOW {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"

    input:
    tuple val(meta), path(bedgraph), path(sites)

    output:
    tuple val(meta), path("*.sites.tsv"), emit: sites
    tuple val("${task.process}"), val('bedtools'), eval('bedtools --version | sed "s/bedtools v//"'), emit: versions_bedtools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}.${meta.set}.window_${meta.window}"
    def compat = args.contains('--nanopare_compat') ? 1 : 0
    """
    cleavage_window.sh ${bedgraph} ${sites} ${meta.window} ${prefix}.sites.tsv ${compat}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.${meta.set}.window_${meta.window}"
    """
    touch ${prefix}.sites.tsv
    """
}
