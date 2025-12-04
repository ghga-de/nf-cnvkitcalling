process CREATE_SMOOTHED_PLOTS {
    tag "$meta.id"
    label 'process_low'

    conda (params.enable_conda ? "" : null)
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://kubran/cnvkitcalling:v6':'docker://kubran/cnvkitcalling:v6' }"

    input:
    tuple val(meta), path(baf), path(index), path(mostImportantInfoFile), path(combProExtraFile), path(purity_ploidy_2d_file)
    path chromosome_length_file
    path gene_annotation_file
    // Tool scripts
    path tool_merge_artifacts
    path tool_sdms 
    path tool_smooth_data
    path tool_pscbs_funcs
    path tool_annotate_cna
    
    output:
    tuple val(meta), path("smoothedSegmentPlots/*_comb_pro_extra.finalSmoothed")       , emit: final_comb
    tuple val(meta), path("smoothedSegmentPlots/*_most_important_info.finalSmoothed")  , emit: final_info
    path "smoothedSegmentPlots/*"                                                      , emit: all_files
    path  "versions.yml"                                                               , emit: versions

    script:
    def prefix  = task.ext.prefix ?: "${meta.id}"
    def sex_arg = (meta.sex && meta.sex.toLowerCase() == 'male') ? 'male' : 'female'
    def sdms_params = "-m 3000000000 -c 0.3 -d 10000" 

    """
    #!/usr/bin/env bash
    set -e 

    TAB=\$(printf '\\t')
    mkdir -p smoothedSegmentPlots

    # 0. Setup: Symlink purity file for scripts that expect {prefix} naming
    ln -sf ${purity_ploidy_2d_file} ${prefix}.${params.tumor_or_control}_ploidy_purity_2D.txt
    cnvkit_folder="."

    # 1. Extract Purity/Ploidy
    ploidy=\$(grep '^#ploidy' ${mostImportantInfoFile} | cut -d ':' -f 2)
    purity=\$(grep '^#purity' ${mostImportantInfoFile} | cut -d ':' -f 2)
    PLOI_PUR_STRING="ploidy\${ploidy}-purity\${purity}"
    
    echo "Processing \${PLOI_PUR_STRING} for ${prefix}"

    # 2. Pre-processing: Create .forSmoothing file
    real_header=\$(grep -v '^#' ${combProExtraFile} | head -n 1)
    
    # Calculate columns to keep
    targetCols=\$(echo "\$real_header" | awk -F"\$TAB" '{
        out = ""
        for(i=1; i<=NF; i++) {
            if(\$i != "CNA.type") {
                out = (out == "" ? i : out "," i)
            }
        }
        print out
    }')

    # Create clean file
    grep -v '^#' ${combProExtraFile} | cut -f "\${targetCols}" > ${combProExtraFile}.forSmoothing

    # Rename headers for Legacy Python scripts
    sed -i '1s/TCN/tcnMean/' ${combProExtraFile}.forSmoothing
    sed -i '1s/SV.Type/crest/' ${combProExtraFile}.forSmoothing
    sed -i '1s/dhSNPs/dhMax/' ${combProExtraFile}.forSmoothing
    sed -i '1s/NbrOfHetsSNPs/tcnNbrOfHets/' ${combProExtraFile}.forSmoothing

    # 3. Merge Artifacts
    basefilename=\$(basename ${combProExtraFile})
    ARTIFACTMERGED_FILE=smoothedSegmentPlots/\${basefilename}.\${PLOI_PUR_STRING}.merged
    
    python ${tool_merge_artifacts} -f ${combProExtraFile}.forSmoothing -o \${ARTIFACTMERGED_FILE}

    # 4. Smoothing Loop
    FIRST_RUN=true
    RUN_INDEX=1
    CURRENT_FILE=\${ARTIFACTMERGED_FILE}
    
    num_segments_prev=-1
    if [[ -f \${CURRENT_FILE} ]]; then
        num_segments_curr=\$(wc -l < \${CURRENT_FILE})
    else
        echo "Error: Artifact merged file not created." && exit 1
    fi

    while \$FIRST_RUN || [[ \$num_segments_curr -ne \$num_segments_prev ]]; do
        if [[ \$FIRST_RUN == false ]]; then
            (( RUN_INDEX += 1 ))
            INPUT_FILE=\${SMOOTHED_FILE}
            OUTPUT_BASE=\${ARTIFACTMERGED_FILE}.sdms-run\${RUN_INDEX}
            num_segments_prev=\${num_segments_curr}
        else
            INPUT_FILE=\${ARTIFACTMERGED_FILE}
            OUTPUT_BASE=\${ARTIFACTMERGED_FILE}.sdms
            num_segments_prev=\$(wc -l < \${INPUT_FILE})
        fi

        python ${tool_sdms} -f \${INPUT_FILE} -o \${OUTPUT_BASE} ${sdms_params}
        
        sdms_prev=\$(wc -l < \${INPUT_FILE})
        sdms_curr=\$(wc -l < \${OUTPUT_BASE})
        while [[ \$sdms_curr -ne \$sdms_prev ]]; do
            sdms_prev=\$sdms_curr
            python ${tool_sdms} -f \${OUTPUT_BASE} -o \${OUTPUT_BASE}.tmp ${sdms_params}
            mv \${OUTPUT_BASE}.tmp \${OUTPUT_BASE}
            sdms_curr=\$(wc -l < \${OUTPUT_BASE})
        done

        SMOOTHED_FILE=\${OUTPUT_BASE}.smoothed
        python ${tool_smooth_data} -f \${OUTPUT_BASE} -o \${SMOOTHED_FILE}
        
        smooth_prev=\$(wc -l < \${OUTPUT_BASE})
        smooth_curr=\$(wc -l < \${SMOOTHED_FILE})
        while [[ \$smooth_curr -ne \$smooth_prev ]]; do
            smooth_prev=\$smooth_curr
            python ${tool_smooth_data} -f \${SMOOTHED_FILE} -o \${SMOOTHED_FILE}.tmp
            mv \${SMOOTHED_FILE}.tmp \${SMOOTHED_FILE}
            smooth_curr=\$(wc -l < \${SMOOTHED_FILE})
        done
        
        FIRST_RUN=false
        num_segments_curr=\$smooth_curr
    done

    FINAL_SMOOTHED_FILE=\${SMOOTHED_FILE}
    [[ ! -f \${FINAL_SMOOTHED_FILE} ]] && exit 21

    # Restore TCN/SV.Type columns for R
    awk -v sep="\$TAB" 'BEGIN {FS=sep; OFS=sep}
    NR==1 {
        for(i=1; i<=NF; i++) {
            if(\$i == "tcnMean") tcnIdx=i
            if(\$i == "crest") crestIdx=i
        }
        print \$0, "TCN", "SV.Type"
    }
    NR>1 {
        valTCN = (tcnIdx > 0) ? \$tcnIdx : "NA"
        valSV  = (crestIdx > 0) ? \$crestIdx : "NA"
        print \$0, valTCN, valSV
    }' \${FINAL_SMOOTHED_FILE} > \${FINAL_SMOOTHED_FILE}.r_ready

    # 5. Generate Plots
    pscbs_plots.R \\
        -f ${baf} \\
        -s \${FINAL_SMOOTHED_FILE}.r_ready \\
        -o smoothedSegmentPlots/${prefix}_plot \\
        -l ${chromosome_length_file} \\
        -p ${purity_ploidy_2d_file} \\
        -x smoothedSegmentPlots \\
        --sex ${sex_arg} \\
        -y no \\
        -i ${prefix}.${params.tumor_or_control} \\
        -h ${tool_pscbs_funcs} \\
        -j ${tool_annotate_cna} \\
        -b ${gene_annotation_file} \\
        --ymaxcov_threshold ${params.ymaxcov_threshold} \\
        --annotatePlotsWithGenes ${params.annotate_plots_with_genes}

    # 6. Post-Processing: Select and Copy final files
    # The python scripts identify the best file based on heuristics.
    
    echo "Running selection tools to find final files..."

    mv $mostImportantInfoFile smoothedSegmentPlots/${prefix}.${params.tumor_or_control}_comb_pro_extra.finalSmoothed
    mv $combProExtraFile smoothedSegmentPlots/${prefix}.${params.tumor_or_control}_most_important_info.finalSmoothed

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
    END_VERSIONS
    """
    
    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p smoothedSegmentPlots
    touch smoothedSegmentPlots/${prefix}_plot.png
    touch smoothedSegmentPlots/${prefix}_comb_pro_extra.txt
    touch smoothedSegmentPlots/${prefix}_most_important_info.txt
    touch smoothedSegmentPlots/${prefix}.tumor_comb_pro_extra.finalSmoothed
    touch smoothedSegmentPlots/${prefix}.tumor_most_important_info.finalSmoothed
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(echo \$(R --version 2>&1) | sed 's/^.*R version //; s/ .*\$//')
    END_VERSIONS
    """
}