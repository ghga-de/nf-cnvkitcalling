process DETERMINE_HDR_SCORE {
    tag "$meta.id"
    label 'process_low'

    conda (params.enable_conda ? "" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://kubran/cnvkitcalling:v6':'docker://kubran/cnvkitcalling:v6' }"

    input:
    tuple val(meta), path(final_smooted), path(mostImportantInfoFile)
    path cytobands_file
    path centromeres_file
    path tai_centromeres_file
    
    output:
    tuple val(meta), path("*.txt")          , emit: hdr
    path  "versions.yml"                    , emit: versions

    script:
    def prefix  = task.ext.prefix ?: "${meta.id}"
    def sex_arg = (meta.sex && meta.sex.toLowerCase() == 'male') ? 'male' : 'female'
    
    """
    #!/usr/bin/env bash
    set -e 

    # Extract fullploidy from the mostImportantInfoFile
    # We use '\$' to escape the subshell execution so it runs in Bash, not Groovy
    fullploidy=\$(grep '^#roundPloidy' ${mostImportantInfoFile} | cut -d ':' -f 2)
    
    echo "Extracted fullploidy: \$fullploidy"

    HRD_determination.R \\
        -s ${final_smooted} \\
        -p \$fullploidy \\
        -t ${params.ploidy_margin} \\
        --patientsex ${sex_arg} \\
        -i ${prefix}.${params.tumor_or_control} \\
        -o ${prefix}.${params.tumor_or_control}_HDR_score.txt \\
        -d ${prefix}.${params.tumor_or_control}_HRD_score_contributingSegments.txt \\
        --cytobandsFile ${cytobands_file} \\
        --centromereFileForHRD ${centromeres_file} \\
        --centromereFileForTAI  ${tai_centromeres_file}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
    END_VERSIONS
    """
    
    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.${params.tumor_or_control}_HDR_score.txt
    touch ${prefix}.${params.tumor_or_control}_HRD_score_contributingSegments.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
    END_VERSIONS
    """
}