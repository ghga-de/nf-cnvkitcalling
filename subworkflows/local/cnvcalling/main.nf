//
// CNVCALLING: SUBWORKFLOW FOR CNV CALLING WITH CNVKIT
//

include { CNVKIT_COVERAGE as CNVKIT_COVERAGE_TUMOR_TARGETS       } from '../../../modules/local/cnvkit/coverage'
include { CNVKIT_COVERAGE as CNVKIT_COVERAGE_CONTROL_TARGETS     } from '../../../modules/local/cnvkit/coverage'
include { CNVKIT_COVERAGE as CNVKIT_COVERAGE_TUMOR_ANTITARGETS   } from '../../../modules/local/cnvkit/coverage'
include { CNVKIT_COVERAGE as CNVKIT_COVERAGE_CONTROL_ANTITARGETS } from '../../../modules/local/cnvkit/coverage'
include { CNVKIT_GENDER    } from '../../../modules/local/cnvkit/gender'
include { CNVKIT_REFERENCE } from '../../../modules/nf-core/cnvkit/reference'
include { CNVKIT_FIX       } from '../../../modules/local/cnvkit/fix'

workflow CNVCALLING {
    take:
    samplesheet     // channel: [val(meta), tumor, tumor_index, control, control_index, sv ]
    targets_ch      // reference channel 
    antitargets_ch  // reference channel 
    fasta_ch        // reference channel

    main:

    versions = Channel.empty()

    // Extract tumor BAMs
    tumor_bams = samplesheet.map { meta, tumor, tumor_index, control, control_index, sv ->
        [meta, tumor, tumor_index]
    }

    // Extract control BAMs
    control_bams = samplesheet.map { meta, tumor, tumor_index, control, control_index, sv ->
        [meta, control, control_index]
    }

    // Tumor coverage on targets (pass null for antitargets)
    // Run extractCoverages.sh
    CNVKIT_COVERAGE_TUMOR_TARGETS (
        tumor_bams,
        targets_ch,
        []  // Pass empty list - process will ignore this
    )
    tumor_coverage_target = CNVKIT_COVERAGE_TUMOR_TARGETS.out.cns
    versions = versions.mix(CNVKIT_COVERAGE_TUMOR_TARGETS.out.versions)

    // Control coverage on targets (pass null for antitargets)
    // Run extractCoverages.sh
    CNVKIT_COVERAGE_CONTROL_TARGETS (
        control_bams,
        targets_ch,
        []  // Pass empty list - process will ignore this
    )
    normal_coverage_target = CNVKIT_COVERAGE_CONTROL_TARGETS.out.cns
    versions = versions.mix(CNVKIT_COVERAGE_CONTROL_TARGETS.out.versions)

    // Tumor coverage on antitargets (pass null for targets)
    // Run extractCoverages.sh
    CNVKIT_COVERAGE_TUMOR_ANTITARGETS (
        tumor_bams,
        [],  // Pass empty list - process will ignore this
        antitargets_ch
    )
    tumor_coverage_antitarget = CNVKIT_COVERAGE_TUMOR_ANTITARGETS.out.cns
    versions = versions.mix(CNVKIT_COVERAGE_TUMOR_ANTITARGETS.out.versions)

    // Control coverage on antitargets (pass null for targets)
    // Run extractCoverages.sh
    CNVKIT_COVERAGE_CONTROL_ANTITARGETS (
        control_bams,
        [],  // Pass empty list - process will ignore this
        antitargets_ch
    )
    normal_coverage_antitarget = CNVKIT_COVERAGE_CONTROL_ANTITARGETS.out.cns
    versions = versions.mix(CNVKIT_COVERAGE_CONTROL_ANTITARGETS.out.versions)

    // Determine gender for reference generation
    // Run generateReference.sh
    CNVKIT_GENDER(
        normal_coverage_antitarget
    )
    versions = versions.mix(CNVKIT_GENDER.out.versions)
    gender_ch = CNVKIT_GENDER.out.gender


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
    // Generate reference file for normal samples
    // Run generateReference.sh
    CNVKIT_REFERENCE(
        reference_ch,
        fasta_ch
    )
    versions = versions.mix(CNVKIT_REFERENCE.out.versions)
    reference_cnn = CNVKIT_REFERENCE.out.cnn

    fix_ch = tumor_coverage_target.join(tumor_coverage_antitarge, by:0).join(reference_cnn, by:0)
    fix_ch.view()
    // Run generateCoverageRatios.sh
    CNVKIT_FIX(
        fix_ch
    )
    versions = versions.mix(CNVKIT_FIX.out.versions)
    coverageratio = CNVKIT_FIX.out.coverageratio
 

    emit:
    tumor_coverage_target      = tumor_coverage_target
    normal_coverage_target     = normal_coverage_target
    tumor_coverage_antitarget  = tumor_coverage_antitarget
    normal_coverage_antitarget = normal_coverage_antitarget
    coverageratio              = coverageratio
    versions                   = versions
}