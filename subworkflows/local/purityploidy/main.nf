//
// PURITYPLOIYDY: SUBWORKFLOW FOR PURITYPLOIYDY ESTIMATION
//

include { ESTIMATE_PURITY_PLOIDY } from '../../../modules/local/custom/estimate_purity_ploidy/main.nf'
include { PSCBS_PLOTS            } from '../../../modules/local/custom/pscbs_plots/main.nf'
include { CREATE_SMOOTHED_PLOTS  } from '../../../modules/local/custom/create_smoothed_plots/main.nf'
include { DETERMINE_HDR_SCORE    } from '../../../modules/local/custom/determine_hdr_score/main.nf'

workflow PURITYPLOIYDY {
    take:
    gender_ch          // channel: tuple val(meta.id), genderfile
    segments_ch        // channel: tuple val(meta.id), path(segments)
    rdata_ch           // channel: tuple val(meta.id), path(aceseq_rdata)
    baf_ch             // channel: tuple val(meta.id), path(baf), path(baf_index)
    chrlenght_ch       // channel: Reference: chromosome length file
    geneannotations_ch // channel: Reference: gene annotation file
    cytobands_ch       // channel: Reference: cytobands file
    centromeres_ch     // channel: Reference: centromeres file
    tai_centromeres_ch // channel: Reference: tai centromeres file

    main:

    versions = Channel.empty()

    // helper scripts for pscbs plots
    ch_pscbs_functions     = file("${projectDir}/bin/pscbs_plots_functions.R")
    ch_annotate_cna        = file("${projectDir}/bin/annotateCNA.R")
    ch_annotate_cpe        = file("${projectDir}/bin/annotate_combProExtraFile_with_GeneName.R")
    ch_annotate_mii        = file("${projectDir}/bin/annotate_MIIfile_with_GeneName.R")
    ch_comppro_extra       = file("${projectDir}/bin/getFinalCNEFileCombProExtra.py")
    ch_most_important_info = file("${projectDir}/bin/getFinalCNEFileMostImportantInfo.py")

    input_ch =  gender_ch.join(segments_ch).join(rdata_ch)
        .map { meta, file, segments, rdata ->
            def lines = file.readLines()
            def sex = "Unknown"
            
            if (lines.size() > 1) {
                def fields = lines[1].split('\t')
                if (fields.size() > 1) {
                    sex = fields[1]
                }
            }           
            def updated_meta = meta + [sex: sex]
            [updated_meta, segments, rdata]
        }
    
    // runs purity_ploidy_estimation.R part of estimatePurityPloidy.sh
    ESTIMATE_PURITY_PLOIDY (
        input_ch
    )
    versions = versions.mix(ESTIMATE_PURITY_PLOIDY.out.versions)

    pscbs_ch =  gender_ch.join(baf_ch).join(segments_ch).join(rdata_ch)
        .map { meta, file, baf, index, segments, rdata ->
            def lines = file.readLines()
            def sex = "Unknown"
            
            if (lines.size() > 1) {
                def fields = lines[1].split('\t')
                if (fields.size() > 1) {
                    sex = fields[1]
                }
            }           
            def updated_meta = meta + [sex: sex]
            [updated_meta, baf, index, segments, rdata]
        }.join(ESTIMATE_PURITY_PLOIDY.out.purity_ploidy)

    // tuple val(meta), path(baf), path(segments), path(aceseq_contents), path(purity_ploidy)
    // runs pscbs_plots.R part of runPscbsPlotter.sh
    PSCBS_PLOTS(
        pscbs_ch,
        chrlenght_ch,
        geneannotations_ch,
        ch_pscbs_functions,
        ch_annotate_cna,
        ch_annotate_cpe,
        ch_annotate_mii,
        ch_comppro_extra,
        ch_most_important_info
    )
    versions = versions.mix(PSCBS_PLOTS.out.versions)
    final_comb_pro_extra_raw_ch = PSCBS_PLOTS.out.final_comb_pro_extra_raw
    final_most_important_info_raw_ch = PSCBS_PLOTS.out.final_most_important_info_raw

    // helper scripts for smoothed plots
    ch_tool_merge_artifacts = file("${projectDir}/bin/mergeArtifacts.py")
    ch_tool_sdms            = file("${projectDir}/bin/smoothDataMergeSimilar.py")
    ch_tool_smooth_data     = file("${projectDir}/bin/smoothData.py")

    smooth_ch = gender_ch.join(baf_ch).map { meta, file, baf, index ->
            def lines = file.readLines()
            def sex = "Unknown"
            
            if (lines.size() > 1) {
                def fields = lines[1].split('\t')
                if (fields.size() > 1) {
                    sex = fields[1]
                }
            }           
            def updated_meta = meta + [sex: sex]
            [updated_meta, baf, index]
        }.join(final_comb_pro_extra_raw_ch)
            .join(final_most_important_info_raw_ch)
            .join(ESTIMATE_PURITY_PLOIDY.out.purity_ploidy)

    //runs createSmothedPlots.sh
    CREATE_SMOOTHED_PLOTS (
        smooth_ch,
        chrlenght_ch,
        geneannotations_ch,
        ch_tool_merge_artifacts,
        ch_tool_sdms,
        ch_tool_smooth_data,
        ch_pscbs_functions,
        ch_annotate_cna  
    )
    versions = versions.mix(CREATE_SMOOTHED_PLOTS.out.versions)
  
    // runs determineHdrScore.sh
    DETERMINE_HDR_SCORE(
        CREATE_SMOOTHED_PLOTS.out.final_comb.join(CREATE_SMOOTHED_PLOTS.out.final_info),
        cytobands_ch,
        centromeres_ch,
        tai_centromeres_ch
    )

    emit:
    comp_pro_extra_ch          = PSCBS_PLOTS.out.final_comb_pro_extra_raw // channel: tuple val(meta.id, meta.sex), path(comb_pro_extra_file)
    versions                   = versions
}