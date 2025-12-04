process PSCBS_PLOTS {
    tag "$meta.id"
    label 'process_single'

    conda     (params.enable_conda ? "" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://kubran/cnvkitcalling:v5':'docker://kubran/cnvkitcalling:v5' }"
    
    input:
    tuple val(meta), path(baf), path(index), path(segments), path(aceseq_contents), path(purity_ploidy)
    path chromosome_length
    path gene_annotations
    path pscbs_functions_script
    path annotate_cna_script
    path annotate_cpe_script
    path annotate_mii_script
    path get_comb_pro_extra_script
    path get_most_important_info_script

    output:
    // 1. Standardized/Symlinked files
    tuple val(meta), path("*_comb_pro_extra.txt")                  , emit: final_comb_pro_extra
    tuple val(meta), path("*_most_important_info.txt")             , emit: final_most_important_info
    // 2. RAW Selected files (Original names with Purity/Ploidy preserved)
    tuple val(meta), path("most_important/*_comb_pro_extra*.txt")       , emit: final_comb_pro_extra_raw
    tuple val(meta), path("most_important/*_most_important_info*.txt")  , emit: final_most_important_info_raw
    // 3. Annotated Gene files (Derived from the standardized files)
    tuple val(meta), path("*_comb_pro_extra.withGenes.txt")        , emit: final_comb_pro_extra_genes
    tuple val(meta), path("*_most_important_info.withGenes.txt")   , emit: final_most_important_info_genes
    path  "versions.yml"                                           , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def genderflag = meta.sex == "Male" ? "--sex male" : "--sex female"
    def skip_y_flag = meta.sex == "Female" ? "-y 1" : ""
    
    // The ID used for filenames in this process
    def sample_id = "${prefix}.${params.tumor_or_control}"

    """
    mkdir -p segmentPlots/${prefix}_plot
    ln -sf $purity_ploidy ${sample_id}_ploidy_purity_2D.txt

    # 1. Run PSCBS Plots
    pscbs_plots.R \\
        -f $baf \\
        -s $segments \\
        -o segmentPlots/${prefix}_plot \\
        -l $chromosome_length \\
        -p $purity_ploidy \\
        -x segmentPlots \\
        $genderflag \\
        -y "no" \\
        -i ${sample_id} \\
        -h $pscbs_functions_script \\
        -j $annotate_cna_script \\
        -a $aceseq_contents \\
        -b $gene_annotations \\
        --ymaxcov_threshold $params.ymaxcov_threshold \\
        --annotatePlotsWithGenes $params.annotateplots_withgenes & pscbsPlots=\$!

    wait \$pscbsPlots
    if [[ \$? -gt 0 ]]; then echo "Error in creation of pscbs Plots"; exit 11; fi

    # 2. Select the 'Best' files using Python scripts    
    combProExtraFileRaw=\$(python $get_comb_pro_extra_script ${sample_id} . segmentPlots)
    mostImportantInfoFileRaw=\$(python $get_most_important_info_script ${sample_id} . segmentPlots)

    mkdir -p most_important
    cp "\$combProExtraFileRaw" most_important/
    cp "\$mostImportantInfoFileRaw" most_important/

    if echo "\$combProExtraFileRaw" | grep -q "^FILE for "; then
        echo "Error: COMB_PRO_EXTRA_FILE was not created properly: \$combProExtraFileRaw"
        exit 12
    fi
    if echo "\$mostImportantInfoFileRaw" | grep -q "^FILE for "; then
        echo "Error: MOST_IMPORTANT_INFO_FILE was not created properly: \$mostImportantInfoFileRaw"
        exit 13
    fi

    # 3. Loop: Annotate ALL comb_pro_extra files
    find segmentPlots -name "*comb_pro_extra*.txt" | \
    grep -v "finalUnsmoothed" | \
    grep -v ".withGenes.txt" | \
    grep -v "withGenes.finalUnsmoothed" | \
    grep -v ".forSmoothing" | \
    while read cPExtraFile; do 
        MIInfoFile=\$(echo "\$cPExtraFile" | sed 's/comb_pro_extra/most_important_info/')
        
        if [ ! -f "\$MIInfoFile" ]; then
            echo "Did not find most important infos file \$MIInfoFile"
            exit 14
        fi

        DIR_NAME=\$(dirname "\$cPExtraFile")
        BASE_NAME=\$(basename "\$cPExtraFile" .txt)
        TARGET_FILE_NAME="\${DIR_NAME}/\${BASE_NAME}.withGenes.txt"
        
        Rscript $annotate_cpe_script \\
            -c "\$cPExtraFile" \\
            -s "$segments" \\
            $skip_y_flag \\
            -o "\$TARGET_FILE_NAME"
    done

    # 4. Symlink the 'Best' files to standardized names for output
    COMB_PRO_EXTRA_FILE="${sample_id}_comb_pro_extra.txt"
    MOST_IMPORTANT_INFO_FILE="${sample_id}_most_important_info.txt"
    
    ln -sf "\$combProExtraFileRaw" "\$COMB_PRO_EXTRA_FILE"
    ln -sf "\$mostImportantInfoFileRaw" "\$MOST_IMPORTANT_INFO_FILE"

    if [ ! -f "\$COMB_PRO_EXTRA_FILE" ]; then echo "Error: COMB_PRO_EXTRA_FILE not created"; exit 18; fi
    if [ ! -f "\$MOST_IMPORTANT_INFO_FILE" ]; then echo "Error: MOST_IMPORTANT_INFO_FILE not created"; exit 19; fi

    # 5. Annotate the 'Best' CPE file specifically
    COMB_PRO_EXTRA_FILE_WITH_GENES="\${COMB_PRO_EXTRA_FILE%.txt}.withGenes.txt"
    
    Rscript $annotate_cpe_script \\
        -c "\$COMB_PRO_EXTRA_FILE" \\
        -s "$segments" \\
        $skip_y_flag \\
        -o "\$COMB_PRO_EXTRA_FILE_WITH_GENES"
        
    if [[ \$? != 0 ]]; then echo "Error during gene annotation of combProExtra file"; exit 20; fi

    # 6. Annotate the 'Best' MII file specifically
    MOST_IMPORTANT_INFO_FILE_WITH_GENES="\${MOST_IMPORTANT_INFO_FILE%.txt}.withGenes.txt"

    Rscript $annotate_mii_script \\
        -i "\$MOST_IMPORTANT_INFO_FILE" \\
        -s "$segments" \\
        $skip_y_flag \\
        -o "\$MOST_IMPORTANT_INFO_FILE_WITH_GENES"
        
    if [[ \$? != 0 ]]; then echo "Error during gene annotation of mostImportantInfo file"; exit 21; fi

    # Cleanup
    mv segmentPlots/${prefix}_plot*.png segmentPlots/${prefix}_plot/ 2>/dev/null || true

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def sample_id = "${prefix}.${params.tumor_or_control}"
    """
    mkdir -p segmentPlots/${prefix}_plot
    touch "most_important/${sample_id}_comb_pro_extra_2.0_1.0.txt"
    touch "most_important/${sample_id}_most_important_info_2.0_1.0.txt"
    touch "${sample_id}_comb_pro_extra.txt"
    touch "${sample_id}_most_important_info.txt"
    touch "${sample_id}_comb_pro_extra.withGenes.txt"
    touch "${sample_id}_most_important_info.withGenes.txt"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
    END_VERSIONS
    """
}