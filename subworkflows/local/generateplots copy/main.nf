//
// GENERATEPLOTS: SUBWORKFLOW FOR PLOT GENERATION
//

include { CNVKIT_DIAGRAM           } from '../../../modules/local/cnvkit/diagram'
include { PLOTTER_IGV_TRACK_ABSPOS } from '../../../modules/local/custom/plotter_igv_track_absPos'

workflow GENERATEPLOTS {
    take:
    plot_ch            // channel: tuple val(meta.id, meta.sex), coverage_ratio, segments
    coverage_target_ch // channel: tuple val(meta), path(tumor_cnn), path(normal_cnn)
    baf_ch             // channel: tuple val(meta), path(baf_tsv.gz), path(baf_tsv.gz.tbi)
    chrlenght_ch       // channel: Reference: chromosome length file
    geneannotations_ch // channel: Reference: gene annotation file

    main:

    versions = Channel.empty()

    // run generatePlots.sh
    CNVKIT_DIAGRAM (
        plot_ch
    )
    versions = versions.mix(CNVKIT_DIAGRAM.out.versions)


    plotter_ch = plot_ch.map { meta, coverage, segment -> 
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

    emit:
    versions                   = versions
}