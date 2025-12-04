process CNVKIT_DIAGRAM {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/cnvkit:0.9.0--py36_0'
        : 'biocontainers/cnvkit:0.9.0--py36_0'}"

    input:
    tuple val(meta), path(coverage_ratio), path(coverage_segments)

    output:
    tuple val(meta), path("*.pdf"), emit: diagram
    path "versions.yml",            emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def genderflag = meta.sex == "Male" ? "-y -g male" : "-g female"

    """
    cnvkit.py diagram \\
        $genderflag \\
        ${coverage_ratio} \\
        -s ${coverage_segments} \\
        -t $params.coverage_log2_threshold \\
        -m $params.min_probes \\
        ${args} \\
        -o ${prefix}_diagram.pdf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cnvkit: \$(cnvkit.py version | sed -e 's/cnvkit v//g')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_diagram.pdf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cnvkit: \$(cnvkit.py version | sed -e 's/cnvkit v//g')
    END_VERSIONS
    """
}
