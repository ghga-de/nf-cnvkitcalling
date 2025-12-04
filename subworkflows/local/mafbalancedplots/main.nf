//
// MAFBALANCEDPLOTS: SUBWORKFLOW FOR MAF BALANCED PLOTS
//


include { BEDTOOLS_INTERSECT          } from '../../../modules/local/bedtools/intersect/main.nf'
include { FILTER_BALANCED_SEGMENTS    } from '../../../modules/local/custom/filter_balanced_segments/main.nf'
include { MAKE_MAF_INPUT              } from '../../../modules/local/custom/make_maf_input/main.nf'
include { MAF_PLOTS                   } from '../../../modules/local/custom/maf_plots/main.nf'

workflow MAFBALANCEDPLOTS {
    take:
    samplesheet        // channel: [val(meta.id), tumor, tumor_index, control, control_index, sv, snv ]
    comp_pro_extra_ch  // channel: tuple val(meta.id, meta.sex), path(comb_pro_extra_file)

    main:

    versions = Channel.empty()

    // Extract SNVs 
    snvs_ch = samplesheet.map { meta, tumor, tumor_index, control, control_index, snv ->
        [meta, snv]
    }

    // runs smoothDataMergeSimilar.py 
    FILTER_BALANCED_SEGMENTS(
        comp_pro_extra_ch
    )
    versions = versions.mix(FILTER_BALANCED_SEGMENTS.out.versions)

    FILTER_BALANCED_SEGMENTS.out.segments
        .join(FILTER_BALANCED_SEGMENTS.out.peaks_index)
        .map { meta, path, index -> 
            def newMeta = meta.clone()
            newMeta.remove('sex') 
            [newMeta, path, index]
        }
        .set { filter_balanced_segments_ch }

    
    snvs_ch
        .join(filter_balanced_segments_ch)
        .map { meta, snv, segments, peaks_index -> 
            [meta, snv, segments] 
        }
        .set { bedtools_input_ch }
    
    // runs bedtools intersect
    BEDTOOLS_INTERSECT(
        bedtools_input_ch
    )
    versions = versions.mix(BEDTOOLS_INTERSECT.out.versions)

    // runs makeMAFinput.pl
    MAKE_MAF_INPUT(
        BEDTOOLS_INTERSECT.out.vcf.join(snvs_ch)
    )
    versions = versions.mix(MAKE_MAF_INPUT.out.versions)

    // runs MAF_plots.r
    MAF_PLOTS(
        MAKE_MAF_INPUT.out.mafplot_file
    )
    versions = versions.mix(MAF_PLOTS.out.versions)

    emit:
    versions  = versions
}