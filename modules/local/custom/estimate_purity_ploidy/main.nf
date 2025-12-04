process ESTIMATE_PURITY_PLOIDY {
    tag "$meta.id"
    label 'process_single'

    conda     (params.enable_conda ? "" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://kubran/odcf_aceseqcalling:v5':'kubran/odcf_aceseqcalling:v5' }"
    
    input:
    tuple val(meta), path(segments), path(aceseq_contents)

    output:
    tuple val(meta), path('*_ploidy_purity_2D.txt')    , emit: purity_ploidy
    tuple val(meta), path('segmentPlots')              , emit: segment_plots   
    path  "versions.yml"                               , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def genderflag = meta.sex == "Male" ? "-f male" : "-f female"

    
    """
    mkdir -p segmentPlots
    
    purity_ploidy_estimation.R \\
        -s $segments \\
        -t $aceseq_contents \\
        -c $params.lowtcnchange_thresholdpurity \\
        -l $params.min_length_purity \\
        -h 50 \\
        -d $params.dh_stop_method \\
        -m 1000000 \\
        -z "yes" \\
        -a $params.min_purity_forstartplot \\
        -b 1.0 \\
        -p 1.0 \\
        -q 6 \\
        -i ${prefix} \\
        $genderflag \\
        -u ${prefix}_ploidy_purity_2D.txt \\
        -x segmentPlots \\
        --local_minium_upper_boundary_shift $params.local_minium_upper_boundary_shift

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
    END_VERSIONS
    """
    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir segmentPlots
    touch ${prefix}_ploidy_purity_2D.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
    END_VERSIONS
    """
}