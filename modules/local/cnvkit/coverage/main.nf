process CNVKIT_COVERAGE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/cnvkit:0.9.0--py36_0'
        : 'biocontainers/cnvkit:0.9.0--py36_0'}"

    input:
    tuple val(meta), path(bam), path(bai)
    path(targets)
    path(antitargets)

    output:
    tuple val(meta), path("*.cns"), emit: cns
    path "versions.yml",            emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    
    // Determine which file to use and set appropriate output name
    def target_file = ""
    def outname = ""
    
    if (targets) {
        target_file = targets
        outname = "targetcoverage"
    } else if (antitargets) {
        target_file = antitargets
        outname = "antitargetcoverage"
    } else {
        error "Either targets or antitargets must be provided to CNVKIT_COVERAGE"
    }
    
    """
    cnvkit.py coverage \\
        ${bam} \\
        ${target_file} \\
        ${args} \\
        -o ${prefix}.${outname}.cns

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cnvkit: \$(cnvkit.py version | sed -e 's/cnvkit v//g')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def outname = targets ? "targetcoverage" : "antitargetcoverage"
    """
    touch ${prefix}.${outname}.cns

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cnvkit: \$(cnvkit.py version | sed -e 's/cnvkit v//g')
    END_VERSIONS
    """
}