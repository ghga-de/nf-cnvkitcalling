process SAMTOOLS_VIEW_CONTIGS {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.22.1--h96c455f_0' :
        'biocontainers/samtools:1.22.1--h96c455f_0' }"

    input:
    tuple val(meta), path(bam), path(bai)
    tuple val(meta2), path (fasta)

    output:
    tuple val(meta), path('*.filtered.bam'),     emit: bam
    tuple val(meta), path('*.filtered.bam.bai'), emit: bai
    path 'versions.yml',                         emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def raw_indices = [
        '1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', 
        '13', '14', '15', '16', '17', '18', '19', '20', '21', '22', 'X', 'Y'
    ]
    def chromprefix = ""
    if (params.chr_prefix != null) {
        chromprefix = params.chr_prefix
    } else if (params.genome == 'hg38') {
        chromprefix = "chr"
    }
    def region_list = raw_indices.collect { "${chromprefix}${it}" }.join(' ')
    def reference = fasta ? "-T ${fasta}" : ""

    """
    samtools view \\
        -q 1 \\
        -b \\
        --write-index \\
        ${reference} \\
        ${args} \\
        -o ${prefix}.filtered.bam##idx##${prefix}.filtered.bam.bai \\
        ${bam} \\
        ${region_list}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}.filtered.bam
    touch ${prefix}.filtered.bam.bai

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """
}