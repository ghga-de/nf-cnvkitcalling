//
// CNVCALLING: SUBWORKFLOW FOR CNV CALLING WITH CNVKIT
//

include { CNVKIT_COVERAGE as CNVKIT_COVERAGE_TUMOR_TARGETS       } from '../../../modules/local/cnvkit/coverage'
include { CNVKIT_COVERAGE as CNVKIT_COVERAGE_CONTROL_TARGETS     } from '../../../modules/local/cnvkit/coverage'
include { CNVKIT_COVERAGE as CNVKIT_COVERAGE_TUMOR_ANTITARGETS   } from '../../../modules/local/cnvkit/coverage'
include { CNVKIT_COVERAGE as CNVKIT_COVERAGE_CONTROL_ANTITARGETS } from '../../../modules/local/cnvkit/coverage'
include { CNVKIT_GENDER    } from '../../../modules/local/cnvkit/gender'
include { CNVKIT_REFERENCE } from '../../../modules/local/cnvkit/reference'
include { CNVKIT_FIX       } from '../../../modules/local/cnvkit/fix'
include { CNVKIT_SEGMENT   } from '../../../modules/local/cnvkit/segment'
include { CNVKIT_BREAKS    } from '../../../modules/local/cnvkit/breaks'
include { CNVKIT_GAINLOSS  } from '../../../modules/local/cnvkit/gainloss'


workflow CNVCALLING {
    take:
    samplesheet     // channel: [val(meta), tumor, tumor_index, control, control_index, sv, snv ]
    targets_ch      // reference channel 
    antitargets_ch  // reference channel 
    fasta_ch        // reference channel

    main:

    versions = Channel.empty()

    // Extract tumor BAMs
    tumor_bams = samplesheet.map { meta, tumor, tumor_index, control, control_index, snv ->
        [meta, tumor, tumor_index]
    }

    // Extract control BAMs
    control_bams = samplesheet.map { meta, tumor, tumor_index, control, control_index, snv ->
        [meta, control, control_index]
    }

    // Tumor coverage on targets (pass null for antitargets)
    // Run extractCoverages.sh
    CNVKIT_COVERAGE_TUMOR_TARGETS (
        tumor_bams,
        targets_ch,
        []
    )
    tumor_coverage_target = CNVKIT_COVERAGE_TUMOR_TARGETS.out.cnn
    versions = versions.mix(CNVKIT_COVERAGE_TUMOR_TARGETS.out.versions)

    // Control coverage on targets (pass null for antitargets)
    // Run extractCoverages.sh
    CNVKIT_COVERAGE_CONTROL_TARGETS (
        control_bams,
        targets_ch,
        []
    )
    normal_coverage_target = CNVKIT_COVERAGE_CONTROL_TARGETS.out.cnn
    versions = versions.mix(CNVKIT_COVERAGE_CONTROL_TARGETS.out.versions)

    // Tumor coverage on antitargets (pass null for targets)
    // Run extractCoverages.sh
    CNVKIT_COVERAGE_TUMOR_ANTITARGETS (
        tumor_bams,
        [], 
        antitargets_ch
    )
    tumor_coverage_antitarget = CNVKIT_COVERAGE_TUMOR_ANTITARGETS.out.cnn
    versions = versions.mix(CNVKIT_COVERAGE_TUMOR_ANTITARGETS.out.versions)

    // Control coverage on antitargets (pass null for targets)
    // Run extractCoverages.sh
    CNVKIT_COVERAGE_CONTROL_ANTITARGETS (
        control_bams,
        [], 
        antitargets_ch
    )
    normal_coverage_antitarget = CNVKIT_COVERAGE_CONTROL_ANTITARGETS.out.cnn
    versions = versions.mix(CNVKIT_COVERAGE_CONTROL_ANTITARGETS.out.versions)

    // Determine gender for reference generation
    // Run generateReference.sh
    CNVKIT_GENDER(
        normal_coverage_antitarget
    )
    versions = versions.mix(CNVKIT_GENDER.out.versions)
    gender_ch = CNVKIT_GENDER.out.gender


    // Generate a channel with meta, target and antitarget coverage for normal samples
    // Parse the gender file and update meta with sex info
    reference_ch = gender_ch.join(normal_coverage_target).join(normal_coverage_antitarget)
        .map { meta, file, target, antitarget ->
            def lines = file.readLines()
            def sex = "Unknown"
            
            if (lines.size() > 1) {
                def fields = lines[1].split('\t')
                if (fields.size() > 1) {
                    sex = fields[1]
                }
            }           
            def updated_meta = meta + [sex: sex]
            [updated_meta, target, antitarget]
        }

    reference_ch.view { meta, target, antitarget ->
        "Sample: ${meta.id} | Assigned sex: ${meta.sex}"
    }

    // Now, we dont catch chr_prefix, reference fasta and chrom sizes files from bam, we take them from params directly
    // This is because for public usage, path cannot be determined from bams (e.g. in case of remote files)
    // Also, for consistency, we use the same fasta and chrom sizes files throughout the workflow
    // Generate reference file for normal samples
    // Run generateReference.sh
    CNVKIT_REFERENCE(
        reference_ch,
        fasta_ch
    )
    versions = versions.mix(CNVKIT_REFERENCE.out.versions)
    reference_cnn = CNVKIT_REFERENCE.out.cnn.map { meta, file -> 
        def newMeta = meta.clone()
        newMeta.remove('sex')
        [newMeta, file]}

    fix_ch = tumor_coverage_target.join(tumor_coverage_antitarget).join(reference_cnn)

    // Run generateCoverageRatios.sh
    CNVKIT_FIX(
        fix_ch
    )
    versions = versions.mix(CNVKIT_FIX.out.versions) 

     CNVKIT_FIX.out.ratio
        .branch { meta, cnr_file ->
            // File must have more than 1 line (header + data)
            pass: cnr_file.countLines() > 1
            //  Everything else goes here
            fail: true
        }
        .set { result_ch }


    // Warning for the files which doesnt have (without stopping the pipeline)
    result_ch.fail.view { meta, cnr_file -> 
        "WARNING: Sample ${meta.id} has no regions. Skipping downstream steps. Regions file has no entries; check that the right BED file was used" 
    }
    
    // Run doSegmentation.sh
    CNVKIT_SEGMENT(
        result_ch.pass
    )
    versions = versions.mix(CNVKIT_SEGMENT.out.versions)

    coverage_target_ch = tumor_coverage_target.join(normal_coverage_target)
    coverage_antitarget_ch = tumor_coverage_antitarget.join(normal_coverage_antitarget)


    affected_genes_ch = gender_ch.join(result_ch.pass).join(CNVKIT_SEGMENT.out.segment)
        .map { meta, file, ratio, segments ->
            def lines = file.readLines()
            def sex = "Unknown"
            
            if (lines.size() > 1) {
                def fields = lines[1].split('\t')
                if (fields.size() > 1) {
                    sex = fields[1]
                }
            }           
            def updated_meta = meta + [sex: sex]
            [updated_meta, ratio, segments]
        }

    // run extractAffactedGenes.sh
    CNVKIT_BREAKS(
        affected_genes_ch
    )
    versions = versions.mix(CNVKIT_BREAKS.out.versions)
 
    // run extractAffactedGenes.sh
    CNVKIT_GAINLOSS(
        affected_genes_ch
    )
    versions = versions.mix(CNVKIT_GAINLOSS.out.versions)

    emit:
    gender_ch                  = gender_ch                  // channel: tuple val(meta), path(gender_file)
    coverage_ratios_ch         = result_ch.pass             // channel: tuple val(meta), path(cnr_file) 
    coverage_target_ch         = coverage_target_ch         // channel: tuple val(meta), path(tumor_cnn), path(normal_cnn)
    coverage_antitarget_ch     = coverage_antitarget_ch     // channel: tuple val(meta), path(tumor_cnn), path(normal_cnn)
    segments_ch                = CNVKIT_SEGMENT.out.segment // channel: tuple val(meta), path(segments)
    versions                   = versions
}