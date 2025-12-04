process FILTER_BALANCED_SEGMENTS {
    tag "$meta.id"
    label 'process_low'

    conda (params.enable_conda ? "" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://kubran/cnvkitcalling:v6':'docker://kubran/cnvkitcalling:v6' }"

    input:
    tuple val(meta), path(comb_pro_extra)

    output:
    // Nextflow requires the variable to be EXPORTED in the script to capture it here
    tuple val(meta), env(PEAKS_COLUMN_INDEX),         emit: peaks_index
    tuple val(meta), path("balanced_segments_*.txt"), emit: segments
    path  "versions.yml"                            , emit: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    #!/usr/bin/env bash
    set -e

    # 1. Calculate Index
    # We capture the output in a local variable first
    idx=\$(cat ${comb_pro_extra} | grep -v '^##' | grep '^chromosome' | head -n 1 | awk -F'\\t' '{for(i=1;i<=NF;i++){if(\$i=="peaks"){print i; exit}}}')

    # 2. Check validity
    if [[ -z "\$idx" ]]; then
        echo "Error: Column 'peaks' not found in ${comb_pro_extra}"
        exit 1
    fi

    # 3. EXPORT the variable so Nextflow can capture it into 'env(PEAKS_COLUMN_INDEX)'
    export PEAKS_COLUMN_INDEX=\$idx

    echo "Found PEAKS_COLUMN_INDEX: \$PEAKS_COLUMN_INDEX"

    # 4. Generate the filtered file
    awk -v col="\$PEAKS_COLUMN_INDEX" -F'\\t' '\$col==1' ${comb_pro_extra} > balanced_segments_${prefix}.${params.tumor_or_control}.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        python: \$(python2 --version 2>&1 | sed 's/Python //g')
    END_VERSIONS
    """
    
    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    # Fix: Bash variable assignment must not have spaces
    export PEAKS_COLUMN_INDEX=5
    touch balanced_segments_${prefix}.${params.tumor_or_control}.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
        python: \$(python2 --version 2>&1 | sed 's/Python //g')
    END_VERSIONS
    """
}