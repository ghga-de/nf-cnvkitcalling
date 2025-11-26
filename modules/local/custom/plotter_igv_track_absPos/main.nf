process PLOTTER_IGV_TRACK_ABSPOS {
    tag "$meta.id"
    label 'process_low'

    conda     (params.enable_conda ? "" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://kubran/cnvkitcalling:v2':'/kubran/cnvkitcalling:v2' }"
    
    input:
    tuple val(meta), path(coverage_raio), path(segments), path(baf), path(baf_index), path(tumor_cov_target), path(normal_cov_target)
    path chrlenght
    path gene_annotation

    output:
    path('*.png')   
    tuple val(meta), path('*.cn')      , emit: igv_track 
    tuple val(meta), path("*.RData")   , emit: rdata
    path  "versions.yml"               , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args ?: ''
    def prefix  = task.ext.prefix ?: "${meta.id}"
    
    """
    plotter_igv_track_absPos.R \\
        $coverage_raio \\
        $segments \\
        $baf \\
        ${prefix}_baf.png \\
        $params.plotwidth \\
        $params.plotheight \\
        $params.smoothing \\
        $params.ylim \\
        $tumor_cov_target \\
        $normal_cov_target \\
        $chrlenght \\
        ${prefix}.tumor_ACEseq.content.RData \\
        ${prefix}.tumor_igv_track.cn \\
        ${prefix}.tumor_cnv_baf.INFORM.png \\
        ${prefix}.tumor_cnv_baf.INFORM.CHROM_PLACEHOLDER.png \\
        $gene_annotation \\
        $params.annotateplots_withgenes     

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
    END_VERSIONS
    """
    stub:
    def prefix  = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.tumor_igv_track.cn
    touch ${prefix}.tumor_ACEseq.content.RData
    touch ${prefix}.tumor_cnv_baf.INFORM.png
    touch ${prefix}.tumor_cnv_baf.INFORM.CHROM_PLACEHOLDER.png
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
    END_VERSIONS
    """
}