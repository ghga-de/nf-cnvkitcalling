/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_cnvkit_pipeline'
include { CNVCALLING             } from '../subworkflows/local/cnvcalling'
include { GENERATEBAF            } from '../subworkflows/local/generatebaf'
include { GENERATEPLOTS          } from '../subworkflows/local/generateplots'
include { PURITYPLOIYDY          } from '../subworkflows/local/purityploidy'
include { MAFBALANCEDPLOTS       } from '../subworkflows/local/mafbalancedplots'
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow CNVKIT {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    main:


    // create reference channels
    fasta              = Channel.fromPath(params.fasta, checkIfExists: true)
                            .map{ fasta -> tuple([id: fasta.getSimpleName()], fasta) }.collect()

    //  genomic sources
    chrlenght_ch       = Channel.fromPath(params.chromosome_length, checkIfExists: true).collect()
    targets_ch         = Channel.fromPath(params.targets_file, checkIfExists: true).collect()
    antitargets_ch     = Channel.fromPath(params.antitargets_file, checkIfExists: true).collect()
    targetregions_ch   = Channel.fromPath(params.target_regions, checkIfExists: true).collect()
    geneannotations_ch = Channel.fromPath(params.gene_annotation_file, checkIfExists: true).collect()
    cytobands_ch       = Channel.fromPath(params.cytobands_file, checkIfExists: true).collect()
    centromeres_ch     = Channel.fromPath(params.centromeres_file, checkIfExists: true).collect()
    tai_centromeres_ch  = Channel.fromPath(params.tai_centromere_file, checkIfExists: true).collect()
   

    // create empty channels for collecting outputs
    ch_versions = Channel.empty()
    ch_multiqc_files = Channel.empty()

    // before starting the analysis, check if bai file is present for each bam in the samplesheet and valid    
    // Part of extractCoverages.sh, generateReference.sh, generateCoverageRatios.sh, doSegmentation.sh, extractAffactedGenes
    CNVCALLING(
        ch_samplesheet,
        targets_ch,
        antitargets_ch,
        fasta
    )
    ch_versions = ch_versions.mix(CNVCALLING.out.versions)

    // Part of generateBAF.sh
    GENERATEBAF(
        ch_samplesheet,
        targetregions_ch,
        fasta
    )
    ch_versions = ch_versions.mix(GENERATEBAF.out.versions)

    // Part of generatePlots.sh
    GENERATEPLOTS(
        CNVCALLING.out.gender_ch,
        CNVCALLING.out.coverage_ratios_ch,
        CNVCALLING.out.segments_ch,
        CNVCALLING.out.coverage_target_ch,
        GENERATEBAF.out.baf_ch,
        chrlenght_ch,
        geneannotations_ch
    )
    ch_versions = ch_versions.mix(GENERATEPLOTS.out.versions)

    // Part of estimatePurityPloidy.sh, runPscbsPlotter.sh, createSmothedPlots.sh and determineHdrScore.sh
    PURITYPLOIYDY(
        CNVCALLING.out.gender_ch,
        CNVCALLING.out.segments_ch,
        GENERATEPLOTS.out.rdata,
        GENERATEBAF.out.baf_ch,
        chrlenght_ch,
        geneannotations_ch,
        cytobands_ch,
        centromeres_ch,
        tai_centromeres_ch
    )
    ch_versions = ch_versions.mix(PURITYPLOIYDY.out.versions)

    MAFBALANCEDPLOTS(
        ch_samplesheet,
        PURITYPLOIYDY.out.comp_pro_extra_ch    
    )

    //
    // Collate and save software versions
    //
    softwareVersionsToYAML(ch_versions)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name:  'cnvkit_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        ).set { ch_collated_versions }


    //
    // MODULE: MultiQC
    //
    ch_multiqc_config        = Channel.fromPath(
        "$projectDir/assets/multiqc_config.yml", checkIfExists: true)
    ch_multiqc_custom_config = params.multiqc_config ?
        Channel.fromPath(params.multiqc_config, checkIfExists: true) :
        Channel.empty()
    ch_multiqc_logo          = params.multiqc_logo ?
        Channel.fromPath(params.multiqc_logo, checkIfExists: true) :
        Channel.empty()

    summary_params      = paramsSummaryMap(
        workflow, parameters_schema: "nextflow_schema.json")
    ch_workflow_summary = Channel.value(paramsSummaryMultiqc(summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    ch_multiqc_custom_methods_description = params.multiqc_methods_description ?
        file(params.multiqc_methods_description, checkIfExists: true) :
        file("$projectDir/assets/methods_description_template.yml", checkIfExists: true)
    ch_methods_description                = Channel.value(
        methodsDescriptionText(ch_multiqc_custom_methods_description))

    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_methods_description.collectFile(
            name: 'methods_description_mqc.yaml',
            sort: true
        )
    )

    MULTIQC (
        ch_multiqc_files.collect(),
        ch_multiqc_config.toList(),
        ch_multiqc_custom_config.toList(),
        ch_multiqc_logo.toList(),
        [],
        []
    )

    emit:multiqc_report = MULTIQC.out.report.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
