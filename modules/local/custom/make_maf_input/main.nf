process MAKE_MAF_INPUT {
    tag "$meta.id"
    label 'process_low'

    conda     (params.enable_conda ? "" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://kubran/cnvkitcalling:v6':'/kubran/cnvkitcalling:v6' }"
    
    input:
    tuple val(meta), path(balanced_snvs), path(snvs)

    output:
    tuple val(meta), path("*.txt")   , emit: mafplot_file
    path  "versions.yml"             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args ?: ''
    def prefix  = task.ext.prefix ?: "${meta.id}"
    def matcher = snvs.name =~ /conf_(\d+)_to_10/
    
    // Safety check
    if (!matcher) {
        error "Could not parse confidence score from filename: ${snvs.name}"
    }
    
    // Extract the capture group (the number)
    def confidence_score = matcher[0][1]
    
    """
    makeMAFinput.pl \\
        $balanced_snvs \\
        0 \\
        ${confidence_score} \\
        > ${prefix}.txt
    

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        perl: \$(echo \$(perl --version 2>&1) | sed 's/.*v\\(.*\\)) built.*/\\1/')
    END_VERSIONS
    """
    stub:
    def prefix  = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        perl: \$(echo \$(perl --version 2>&1) | sed 's/.*v\\(.*\\)) built.*/\\1/')
    END_VERSIONS
    """
}