/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT LOCAL MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// SUBWORKFLOW: Consisting of a mix of local and nf-core/modules
//
include { LONG_READS_QC                } from '../subworkflows/local/long_reads_qc'

include { ONT_LQ                       } from '../subworkflows/local/ont_lq'
include { ONT_HQ                       } from '../subworkflows/local/ont_hq'
include { PACBIO_LQ                    } from '../subworkflows/local/pacbio_lq'
include { PACBIO_HIFI                  } from '../subworkflows/local/pacbio_hifi'

include { LONG_READS_ASSEMBLY_QC       } from '../subworkflows/local/long_reads_assembly_qc'
include { FRAMESHIFT_CORRECTION        } from '../subworkflows/local/frameshift_correction'
include { LONG_READS_ASSEMBLY_COVERAGE } from '../subworkflows/local/long_reads_assembly_coverage'
include { PUBLISH_CLEANED_CONTIGS      } from '../modules/local/publish_cleaned_contigs/main'
include { FILTER_CONTIGS               } from '../modules/local/filter_contigs/main'
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT NF-CORE MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// MODULE: Installed directly from nf-core/modules
//
include { FASTQC as FASTQC_BEFORE      } from '../modules/nf-core/fastqc/main'
include { FASTQC as FASTQC_AFTER       } from '../modules/nf-core/fastqc/main'
include { QUAST                        } from '../modules/nf-core/quast/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Info required for completion email and summary

workflow LONG_READS_ASSEMBLER {

    take:
    input_reads // tuple(meta), path(input_reads)

    main:

    ch_versions = Channel.empty()

    // Long reads are always assembled with flye. Set the assembler in the meta up front so that
    // every output (fastqc included) shares the same meta keys, which the per-run MultiQC joins on.
    def assembler_input_reads = input_reads.map { meta, reads ->
        [meta + ["assembler": "flye", "assembler_version": params.flye_version], reads]
    }

    FASTQC_BEFORE (
        assembler_input_reads
    )
    ch_versions = ch_versions.mix(FASTQC_BEFORE.out.versions)

    LONG_READS_QC (
        assembler_input_reads
    )
    ch_versions = ch_versions.mix(LONG_READS_QC.out.versions)

    FASTQC_AFTER (
        LONG_READS_QC.out.qc_reads
    )
    ch_versions = ch_versions.mix(FASTQC_AFTER.out.versions)

    /*********************************************************************************/
    /* Selecting the combination of adapter trimming, assembler, and post-processing */
    /*********************************************************************************/
    /*
        The selection process ensures that:
        - The user selected assembler configuration is always used (either from the samplesheet assembler column (with precedence) or the params.assembler)
        - Low-quality ONT reads are trimmed with chopper and assembled with flye --nano-raw), unless specified otherwise.
        - High-quality ONT reads are trimmed with porechop_abi and assembled with flye --nano-hq), unless specified otherwise.
        - Low-quality pacbio reads are trimmed with chopper and assembled with flye --pacbio-raw), unless specified otherwise.
        - High-quality pacbio reads are trimmed with HiFiAdapterFilt and assembled with flye --pacbio-hifi), unless specified otherwise.
        Extra polishing steps are applied to low-quality reads. All subworkflows also apply post-assembly host decontamination.
    */

    // meta.assembler_config is never overriden if provided as input.
    // If no input was provided, quality and platform will determine the assembly type
    reads_assembler_config = LONG_READS_QC.out.qc_reads.map { meta, reads ->
        meta = meta + ["assembler": "flye", "assembler_version": params.flye_version]
        if (meta.assembler_config == "") {
            if (meta.platform == "ont") {
                if (meta.quality == "low") {
                    return [meta + ["assembler_config": "nano-raw"], reads]
                } else if (meta.quality == "high") {
                    return [meta + ["assembler_config": "nano-hq"], reads]
                }
            } else if (meta.platform == "pb") {
                if (meta.quality == "low") {
                    return [meta + ["assembler_config": "pacbio-raw"], reads]
                } else if (meta.quality == "high") {
                    return [meta + ["assembler_config": "pacbio-hifi"], reads]
                }
            } else {
                error "Invalid quality ${meta.quality} or platform ${meta.platform} for ${meta.id}"
            }
        } else {
            return [meta + ["assembler": "flye", "assembler_version": params.flye_version], reads]
        }
    }

    reads_assembler_config.branch { meta, reads ->
        lq_ont: meta.assembler_config == "nano-raw"
        hq_ont: meta.assembler_config == "nano-hq"
        lq_pacbio: meta.assembler_config == "pacbio-raw"
        hq_pacbio: meta.assembler_config == "pacbio-hifi"
    }.set {subworkflow_platform_reads}

    ONT_LQ(
        subworkflow_platform_reads.lq_ont
    )
    ch_versions = ch_versions.mix(ONT_LQ.out.versions)

    ONT_HQ(
        subworkflow_platform_reads.hq_ont
    )
    ch_versions = ch_versions.mix(ONT_HQ.out.versions)

    PACBIO_LQ(
        subworkflow_platform_reads.lq_pacbio
    )
    ch_versions = ch_versions.mix(PACBIO_LQ.out.versions)

    PACBIO_HIFI(
        subworkflow_platform_reads.hq_pacbio
    )
    ch_versions = ch_versions.mix(PACBIO_HIFI.out.versions)

    def assembly = ONT_LQ.out.contigs.mix(ONT_HQ.out.contigs,
                                        PACBIO_LQ.out.contigs,
                                        PACBIO_HIFI.out.contigs)

    // /**********************************************************************************/
    // /* Post-assembly: host decontamination, frame-shift correction, coverage and stats */
    // /**********************************************************************************/

    LONG_READS_ASSEMBLY_QC(assembly)
    ch_versions = ch_versions.mix(LONG_READS_ASSEMBLY_QC.out.versions)

    def decontaminated_assembly = LONG_READS_ASSEMBLY_QC.out.contigs

    decontaminated_assembly.branch { meta, contigs ->
        lq: meta.quality == "low"
        hq: meta.quality == "high"
    }.set{low_high_quality_contigs}

    FRAMESHIFT_CORRECTION(
        low_high_quality_contigs.lq
    )
    ch_versions = ch_versions.mix(FRAMESHIFT_CORRECTION.out.versions)

    def corrected_contigs = FRAMESHIFT_CORRECTION.out.corrected_contigs.mix(
                        low_high_quality_contigs.hq)

    // Final contigs filtering: trim terminal Ns, drop short contigs and non-IUPAC sequences
    FILTER_CONTIGS(
        corrected_contigs
    )
    ch_versions = ch_versions.mix(FILTER_CONTIGS.out.versions)

    // Filtering can remove contigs, so check the contig count again ("kept" in the FILTER_CONTIGS stats)
    FILTER_CONTIGS.out.contigs
        .join(FILTER_CONTIGS.out.stats)
        .map { meta, contigs, stats ->
            def filter_stats = new groovy.json.JsonSlurper().parseText(stats.text)
            [meta, ["contigs_count": filter_stats.kept], contigs]
        }
        .branch { _meta, meta2, _contigs ->
            qc_failed: meta2.contigs_count < params.assembly_contig_threshold
            qc_passed: meta2.contigs_count >= params.assembly_contig_threshold
        }
        .set { filtered_contigs }

    def final_contigs = filtered_contigs.qc_passed.map { meta, _meta2, contigs ->
        [meta, contigs]
    }

    def qc_failed_filtered_contigs = filtered_contigs.qc_failed.map { meta, _meta2, contigs ->
        [meta + ["too_few_contigs": true], contigs]
    }

    // Publish the final (decontaminated, frameshift-corrected for LQ, filtered) contigs
    PUBLISH_CLEANED_CONTIGS(
        final_contigs
    )

    LONG_READS_ASSEMBLY_COVERAGE(
        final_contigs.join( reads_assembler_config ),
        LONG_READS_QC.out.fastp_json
    )
    ch_versions = ch_versions.mix(LONG_READS_ASSEMBLY_COVERAGE.out.versions)

    // Stats //
    /* The QUAST module was modified to run metaQUAST instead */
    QUAST(
        final_contigs,
        [ [], [] ], // reference
        [ [], [] ]  // gff
    )

    ch_versions = ch_versions.mix(QUAST.out.versions)

    emit:
    fastqc_before_zip                    = FASTQC_BEFORE.out.zip                              // tuple(meta)
    fastqc_after_zip                     = FASTQC_AFTER.out.zip                               // tuple(meta)
    assembly_coverage_samtools_idxstats  = LONG_READS_ASSEMBLY_COVERAGE.out.samtools_idxstats // tuple(meta)
    quast_results                        = QUAST.out.results                                  // tuple(meta)
    cleaned_contigs                      = PUBLISH_CLEANED_CONTIGS.out.contigs                // tuple(meta), path(assembly_fasta)
    qc_failed_all                        = LONG_READS_ASSEMBLY_QC.out.qc_failed_assemblies.mix(qc_failed_filtered_contigs) // tuple(meta), path(assembly_fasta)
    versions                             = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
