process MAF_PLOTS {
    tag "$meta.id"
    label 'process_low'

    conda     (params.enable_conda ? "" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://kubran/cnvkitcalling:v6':'/kubran/cnvkitcalling:v6' }"
    
    input:
    tuple val(meta), path(maf_input)

    output:
    tuple val(meta), path("*.pdf")   , emit: mafplot    
    path  "versions.yml"             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args ?: ''
    def prefix  = task.ext.prefix ?: "${meta.id}"

    
    """
    #!/usr/bin/env bash
    
    SNPs=\$(wc -l < ${maf_input})
    dbSNPs=\$(grep '^1' ${maf_input} | wc -l)

    echo "Total SNPs: \$SNPs"
    echo "dbSNPs: \$dbSNPs"

    MAF_plots.r \\
        ${maf_input} \\
        \$SNPs \\
        ${prefix}.pdf \\
        ${prefix} \\
        \$dbSNPs
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
    END_VERSIONS
    """
    stub:
    def prefix  = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.pdf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
    END_VERSIONS
    """
}