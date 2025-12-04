process CNVKIT_REFERENCE {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/cnvkit:0.9.0--py36_0'
        : 'biocontainers/cnvkit:0.9.0--py36_0'}"

    input:
    tuple val(meta), path(targets), path(antitargets)
    tuple val(meta2), path (fasta)

    output:
    tuple val(meta), path ("*.cnn"),       emit: cnn
    path "versions.yml",                   emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def maleflag = meta.sex == "Male" ? "-y" : ""
    // Note: -g is not given due to possible bug described in https://github.com/etal/cnvkit/issues/360

    """
    cnvkit.py \\
        reference \\
        $maleflag \\
        -f ${fasta} \\
        -o ${prefix}.reference.cnn \\
        ${targets} \\
        ${antitargets} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cnvkit: \$(cnvkit.py version | sed -e "s/cnvkit v//g")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    touch ${prefix}.reference.cnn
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cnvkit: \$(cnvkit.py version | sed -e "s/cnvkit v//g")
    END_VERSIONS
    """
}
