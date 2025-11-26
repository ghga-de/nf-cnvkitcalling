//
// GENERATEBAF: SUBWORKFLOW FOR BAF GENERATION
//

include { SAMTOOLS_IDXSTATS          } from '../../../modules/local/samtools/idxstats'
include { SAMTOOLS_AVR_READ_LENGTH   } from '../../../modules/local/samtools/avr_read_length'
include { SAMTOOLS_MPILEUP_BAF       } from '../../../modules/local/samtools/mpileup_baf'
include { SAMTOOLS_VIEW_CONTIGS as SAMTOOLS_VIEW_CONTIGS_TUMOR   } from '../../../modules/local/samtools/view_contigs'
include { SAMTOOLS_VIEW_CONTIGS as SAMTOOLS_VIEW_CONTIGS_CONTROL } from '../../../modules/local/samtools/view_contigs'

workflow GENERATEBAF {
    take:
    samplesheet        // channel: [val(meta), tumor, tumor_index, control, control_index, sv ]
    targetsregions_ch  // channel: path to the target BED file
    fasta_ch           // reference channel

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

    // Calculate sum of target region sizes
    target_size_ch = targetsregions_ch.map { bed_file -> 
        long sum_of_target_lengths = 0
        if (bed_file) {
            // Handle if input is a tuple or direct path
            def f = (bed_file instanceof List) ? bed_file[0] : bed_file
            
            if (file(f).exists()) {
                file(f).eachLine { line ->
                    def cols = line.split('\t')
                    // Check for valid BED line (Start=cols[1], End=cols[2])
                    if (cols.size() >= 3) {
                        try {
                            sum_of_target_lengths += (cols[2].toLong() - cols[1].toLong())
                        } catch (Exception e) { /* ignore header/bad lines */ }
                    }
                }
            }
        }
        return sum_of_target_lengths
    }

    SAMTOOLS_IDXSTATS(
        tumor_bams
        )
    versions = versions.mix(SAMTOOLS_IDXSTATS.out.versions)

    SAMTOOLS_IDXSTATS.out.idxstats
        .map { meta, txt_file ->        
            long mapped_reads_count = 0
            txt_file.eachLine { line ->
                def columns = line.split('\t')         
                // Sum column 3
                if (columns.size() >= 3 && columns[2].isNumber()) {
                    mapped_reads_count += columns[2].toLong()
                }
            }
            return [meta, mapped_reads_count]
        }
        .set { read_counts_ch }

    read_counts_ch.view { meta, count -> 
        "Sample: ${meta.id} | Mapped Reads: ${count}"
    }
    
    SAMTOOLS_AVR_READ_LENGTH(
        tumor_bams
        )
    versions = versions.mix(SAMTOOLS_AVR_READ_LENGTH.out.versions)

    SAMTOOLS_AVR_READ_LENGTH.out.avr_read_length
        .map { meta, txt_file ->
            def read_len = txt_file.text.trim().toFloat().round().toInteger()
            return [meta, read_len]
        }
        .set { read_len_ch }

    read_len_ch.view { meta, len -> 
        "Sample: ${meta.id} | Avg Read Length: ${len}"
    }

    read_counts_ch
        .join(read_len_ch)
        .combine(target_size_ch)
        .map { meta, mapped_reads_count, read_length_estimate, sum_of_target_lengths ->
            
            def threshold = 15.0 
            // Use safe param access
            def seq_type = params.getOrDefault('seq_type', 'WES')

            if (seq_type != "WGS" && sum_of_target_lengths > 0) {
                // FORCE DOUBLE ARITHMETIC
                double calc = (mapped_reads_count.toDouble() / sum_of_target_lengths.toDouble()) * read_length_estimate.toDouble() / 4.0
                
                if (calc > 30.0) {
                    threshold = 30.0
                } else {
                    threshold = calc
                }
            }

            return [meta, threshold.round(4)]
        }
        .set { coverage_threshold_ch }

    coverage_threshold_ch.view { meta, thres -> 
        "Sample: ${meta.id} | Calculated Threshold: ${thres}"
    }

    SAMTOOLS_VIEW_CONTIGS_TUMOR(
        tumor_bams,
        fasta_ch
    )
    versions = versions.mix(SAMTOOLS_VIEW_CONTIGS_TUMOR.out.versions)

    SAMTOOLS_VIEW_CONTIGS_CONTROL(
        control_bams,
        fasta_ch
    )
    versions = versions.mix(SAMTOOLS_VIEW_CONTIGS_CONTROL.out.versions)

    mpilup_ch = SAMTOOLS_VIEW_CONTIGS_TUMOR.out.bam
                    .join(SAMTOOLS_VIEW_CONTIGS_TUMOR.out.bai)
                    .join(SAMTOOLS_VIEW_CONTIGS_CONTROL.out.bam)
                    .join(SAMTOOLS_VIEW_CONTIGS_CONTROL.out.bai)
                    .join(coverage_threshold_ch)

    SAMTOOLS_MPILEUP_BAF(
        mpilup_ch,
        fasta_ch
        )
    versions = versions.mix(SAMTOOLS_MPILEUP_BAF.out.versions)

    emit:
    baf_ch    = SAMTOOLS_MPILEUP_BAF.out.baf // channel: tuple val(meta), path(baf_tsv.gz), path(baf_tsv.gz.tbi)
    versions  = versions
}