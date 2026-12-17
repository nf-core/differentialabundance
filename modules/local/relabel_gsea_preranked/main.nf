process RELABEL_GSEA_PRERANKED {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d8/d809369ef0dfb6f580ebb812d33e442db2866d73757acc6a490ad9aa1a55ef10/data'
        : 'community.wave.seqera.io/library/coreutils:9.5--e94c8172b8bba3cf'}"

    input:
    tuple val(meta), path(report_neg), path(report_pos)

    output:
    tuple val(meta), path("relabelled/*.tsv"), emit: reports
    tuple val("${task.process}"), val('coreutils'), eval("cp --version | sed '1!d;s/.* //'"), emit: versions_coreutils, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def name_neg = report_neg.name.take(report_neg.name.length() - 'na_neg.tsv'.length()) + "${meta.reference}.tsv"
    def name_pos = report_pos.name.take(report_pos.name.length() - 'na_pos.tsv'.length()) + "${meta.target}.tsv"
    """
    mkdir relabelled
    cp -L '${report_neg}' 'relabelled/${name_neg}'
    cp -L '${report_pos}' 'relabelled/${name_pos}'
    """

    stub:
    def name_neg = report_neg.name.take(report_neg.name.length() - 'na_neg.tsv'.length()) + "${meta.reference}.tsv"
    def name_pos = report_pos.name.take(report_pos.name.length() - 'na_pos.tsv'.length()) + "${meta.target}.tsv"
    """
    mkdir relabelled
    touch 'relabelled/${name_neg}' 'relabelled/${name_pos}'
    """
}
