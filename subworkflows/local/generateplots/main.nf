//
// GENERATEPLOTS: SUBWORKFLOW FOR PLOT GENERATION
//

include { CNVKIT_DIAGRAM           } from '../../../modules/local/cnvkit/diagram'
include { PLOTTER_IGV_TRACK_ABSPOS } from '../../../modules/local/custom/plotter_igv_track_absPos'

workflow GENERATEPLOTS {
    take:
    gender_ch          // channel: tuple val(meta), path(gender_file)
    coverage_ratios_ch // channel: tuple val(meta), path(cnr_file)
    segments_ch        // channel: tuple val(meta), path(segments)
    coverage_target_ch // channel: tuple val(meta), path(tumor_cnn), path(normal_cnn)
    baf_ch             // channel: tuple val(meta), path(baf_tsv.gz), path(baf_tsv.gz.tbi)
    chrlenght_ch       // channel: Reference: chromosome length file
    geneannotations_ch // channel: Reference: gene annotation file

    main:

    versions = Channel.empty()

    // prepare input channel for generatePlots.sh
    input_plots_ch =  gender_ch.join(coverage_ratios_ch).join(segments_ch)
        .map { meta, file, coverage_ratios, segments ->
            def lines = file.readLines()
            def sex = "Unknown"
            
            if (lines.size() > 1) {
                def fields = lines[1].split('\t')
                if (fields.size() > 1) {
                    sex = fields[1]
                }
            }           
            def updated_meta = meta + [sex: sex]
            [updated_meta, coverage_ratios, segments]
        }

    // run generatePlots.sh
    CNVKIT_DIAGRAM (
        input_plots_ch
    )
    versions = versions.mix(CNVKIT_DIAGRAM.out.versions)


    plotter_ch = input_plots_ch.map { meta, coverage, segment -> 
        def newMeta = meta.clone()
        newMeta.remove('sex')
        [newMeta, coverage, segment]}
            .join(baf_ch)
            .join(coverage_target_ch)

    // run plotter_igv_track_absPos.R in generatePlots.sh
    PLOTTER_IGV_TRACK_ABSPOS (
        plotter_ch,
        chrlenght_ch,
        geneannotations_ch
    )
    versions = versions.mix(PLOTTER_IGV_TRACK_ABSPOS.out.versions)

    emit:
    rdata            = PLOTTER_IGV_TRACK_ABSPOS.out.aceseq_rdata
    versions         = versions
}