process BEDTOOLS_INTERSECT {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bedtools:2.31.1--hf5e1c6e_0' :
        'biocontainers/bedtools:2.31.1--hf5e1c6e_0' }"

    input:
    tuple val(meta), path(vcf), path(segments)

    output:
    tuple val(meta), path("*.vcf"), emit: vcf
    path "versions.yml", emit: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    #!/usr/bin/env bash
    set -e

    # 1. Create a clean VCF file with the mandatory header
    echo "##fileformat=VCFv4.1" > clean_input.vcf
    
    # 2. Normalize the VCF columns using AWK
    # This logic fixes the "48 fields, but 49 were expected" error by padding missing cols.
    
    awk -F'\\t' '
    BEGIN { OFS="\\t" }
    
    # Remove DOS carriage returns if present
    { sub(/\\r\$/, "") }
    
    # Skip existing fileformat header if present (we added one manually)
    /^##fileformat/ { next }
    
    # Pass other metadata comments through
    /^##/ { print \$0; next }
    
    # Detect expected column count from the #CHROM header
    /^#CHROM/ {
        target = NF
        print \$0
        next
    }
    
    # Process data lines
    {
        # Safety check: if header was not found yet, just print line
        if (target == 0) { print \$0; next }
        
        # Print the current line content
        printf "%s", \$0
        
        # Padding logic: If line is shorter than header, fill with tabs and dots
        if (NF < target) {
            diff = target - NF
            for(i=0; i<diff; i++) {
                printf "\\t."
            }
        }
        
        # Print newline
        printf "\\n"
    }' ${vcf} >> clean_input.vcf

    # 3. Run Bedtools Intersect with the cleaned file
    bedtools \\
        intersect \\
        -a clean_input.vcf \\
        -b ${segments} \\
        -header \\
        > ${prefix}.vcf

    rm clean_input.vcf
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: \$(bedtools --version | sed -e "s/bedtools v//g")
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.vcf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bedtools: \$(bedtools --version | sed -e "s/bedtools v//g")
    END_VERSIONS
    """
}