process SAMTOOLS_MPILEUP_BAF {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.22.1--h96c455f_0' :
        'biocontainers/samtools:1.22.1--h96c455f_0' }"

    input:
    tuple val(meta), path(tumor_bam), path(tumor_bai), path(normal_bam), path(normal_bai), val(coverage_threshold)
    tuple val(meta2), path(fasta)

    output:
    tuple val(meta), path("${meta.id}.${meta.tumorname}_BAF.tsv.gz"), path("${meta.id}.${meta.tumorname}_BAF.tsv.gz.tbi"),  emit: baf
    tuple val(meta), path("*_withAltBases.tsv.gz"), path("*_withAltBases.tsv.gz.tbi")                                    , emit: baf_extended
    path "versions.yml",    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}.${meta.tumorname}"
    def min_cov = coverage_threshold / 4

    """
    samtools mpileup \\
        -C 50 \\
        -Q $params.mpileup_qual \\
        -q 1 \\
        -B \\
        -f ${fasta} \\
        ${args} \\
        ${tumor_bam} \\
        ${normal_bam} \\
            | tr -cd '[:alnum:]\\t\\n*+-' \\
            | awk -v FS='\\t' -v min_cov="${min_cov}" '!(\$5~/\\*|\\+|-/){
                tumor_coverage = \$4
                control_coverage = \$7
                if (control_coverage >= min_cov && tumor_coverage >= min_cov) {
                    control_alt = \$8
                    gsub(/[^atcgATCG]/, "", control_alt)
                    control_alt_freq = length(control_alt)
                    rel_control_alt_freq = control_alt_freq / control_coverage
                    if (rel_control_alt_freq >= 0.1 && rel_control_alt_freq <= 0.9) {
                        tumor_alt = \$5;
                        gsub(/[^atcgATCG]/, "", tumor_alt)
                        tumor_alt_freq = length(tumor_alt)
                        
                        # Construct the standard line string
                        std_line = \$1"\\t"\$2"\\t"(tumor_alt_freq/tumor_coverage)"\\t"tumor_coverage"\\t"control_coverage"\\t"tumor_alt_freq"\\t"control_alt_freq

                        # Write to File 1 (Standard)
                        print std_line > "raw_std.tmp"

                        # Write to File 2 (With Alt Bases)
                        print std_line"\\t"tumor_alt > "raw_alt.tmp"
                    }
                }
            }'

    echo -e "chromosome\\tposition\\tbaf\\ttumorCov\\tcontrolCov\\ttumor_alt_freq\\tcontrol_alt_freq" > header_std.tmp
    cat header_std.tmp raw_std.tmp | bgzip -c > ${prefix}.tsv.gz
    tabix -s 1 -b 2 -e 2 -S 1 ${prefix}.tsv.gz

    echo -e "chromosome\\tposition\\tbaf\\ttumorCov\\tcontrolCov\\ttumor_alt_freq\\tcontrol_alt_freq\\talt_bases_tumor" > header_alt.tmp
    cat header_alt.tmp raw_alt.tmp | bgzip -c > ${prefix}_withAltBases.tsv.gz
    tabix -s 1 -b 2 -e 2 -S 1 ${prefix}_withAltBases.tsv.gz

    rm raw_std.tmp raw_alt.tmp header_std.tmp header_alt.tmp

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.tsv.gz
    touch ${prefix}.tsv.gz.tbi
    touch ${prefix}_withAltBases.tsv.gz
    touch ${prefix}_withAltBases.tsv.gz.tbi


    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """
}