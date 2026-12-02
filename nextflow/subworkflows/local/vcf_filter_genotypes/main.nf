//
// Genotype filtering of the cleaned cohort VCF, as GATK-SV's recommended
// order after CleanVcf: JoinRawCalls -> SVConcordance -> ScoreGenotypes
// (RecalibrateGq) -> FilterGenotypes (wdl/JoinRawCalls.wdl,
// SVConcordance.wdl, ScoreGenotypes.wdl, FilterGenotypes.wdl).
//
//   1. JOIN_RAW_CALLS_PREP + GATK4_SVCLUSTER_JOIN_RAW_CALLS (per contig):
//      every caller's stage-1 clustered calls, joined across samples.
//   2. Per contig: SV_CONCORDANCE (cleaned VCF against the raw calls) ->
//      RECALIBRATE_GQ (pretrained XGBoost model: SL scores, rescaled GQ)
//      -> FILTER_GENOTYPES_VCF (SL cutoffs, no-call-rate filter).
//   3. Genome-wide concat, in contig order.
//
// Not implemented: RefineComplexVariants (upstream's step between CleanVcf
// and SVConcordance), cutoff optimization from a truth set (ScoreGenotypes'
// truth_json mode), MainVcfQc (QC_SV_VCF covers the output instead).
// Output is GATK format, as upstream's.
//

include { JOIN_RAW_CALLS_PREP     } from '../../../modules/local/filter_genotypes/join_raw_calls_prep/main'
include { GATK4_SVCLUSTER as GATK4_SVCLUSTER_JOIN_RAW_CALLS } from '../../../modules/nf-core/gatk4/svcluster/main'
include { CONCAT_VCFS as CONCAT_JOINED_RAW_CALLS; contigOrdered } from '../../../modules/local/concat_vcfs/main'
include { SV_CONCORDANCE          } from '../../../modules/local/filter_genotypes/sv_concordance/main'
include { RECALIBRATE_GQ          } from '../../../modules/local/filter_genotypes/recalibrate_gq/main'
include { FILTER_GENOTYPES_VCF    } from '../../../modules/local/filter_genotypes/filter_vcf/main'
include { CONCAT_VCFS as CONCAT_FILTERED_VCFS } from '../../../modules/local/concat_vcfs/main'
include { CONCAT_VCFS as CONCAT_SCORED_VCFS   } from '../../../modules/local/concat_vcfs/main'

workflow VCF_FILTER_GENOTYPES {
    take:
    vcf                 // channel: [ meta, vcf, vcf_tbi ] -- CleanVcf's output (GATK format)
    raw_vcfs            // channel: [ meta, vcf, vcf_tbi ] -- each caller's stage-1 clustered VCF (svtk format)
    ploidy_table        // channel: [ meta, tsv ] -- retain_female_chr_y=false, as upstream's JoinRawCalls
    contig_list         // channel: [ meta, contig_list ]
    fasta               // channel: [ meta, fasta ]
    fasta_fai           // channel: [ meta, fai ]
    dict                // channel: [ meta, dict ]
    gq_model            // val: XGBoost GQ recalibrator model file
    genome_tracks       // val: [ bed_gz, ... ] -- RepeatMasker, segdups, simple repeats, umap s100, umap s24
    sl_cutoff_table     // val: SL cutoffs by SVTYPE and size
    ncr_threshold       // val: Float, no-call-rate cutoff (upstream: 0.05)
    cohort_name         // val: String

    main:
    contigs     = contig_list.flatMap { meta, c -> file(c).readLines().findAll { it } }
    contig_names = contig_list.map { meta, c -> [ file(c).readLines().findAll { it } ] }

    ploidy_value = ploidy_table.map { meta, t -> t }.collect()
    fasta_v      = fasta.map { meta, f -> f }.collect()
    fasta_fai_v  = fasta_fai.map { meta, f -> f }.collect()
    dict_v       = dict.map { meta, d -> d }.collect()

    // --- 1. JoinRawCalls ---
    JOIN_RAW_CALLS_PREP(
        raw_vcfs
            .map { meta, v, tbi -> [ v, tbi ] }
            .collect(flat: false)
            .map { pairs -> pairs.sort { it[0].name } }
            .map { pairs -> [ [id: "${cohort_name}.join_raw_calls.formatted"], pairs.collect { it[0] }, pairs.collect { it[1] } ] },
        ploidy_value
    )

    GATK4_SVCLUSTER_JOIN_RAW_CALLS(
        JOIN_RAW_CALLS_PREP.out.vcf
            .combine(contigs)
            .map { meta, v, tbi, contig -> [ [id: "${cohort_name}.join_raw_calls.${contig}", contig: contig, cohort: cohort_name], [ v ], [ tbi ] ] },
        ploidy_value, fasta_v, fasta_fai_v, dict_v
    )

    raw_by_contig = GATK4_SVCLUSTER_JOIN_RAW_CALLS.out.clustered_vcf
        .join(GATK4_SVCLUSTER_JOIN_RAW_CALLS.out.clustered_vcf_index)
        .map { meta, v, tbi -> [ meta.contig, v, tbi ] }

    // Genome-wide joined raw calls, as upstream's output (not used below).
    CONCAT_JOINED_RAW_CALLS(
        raw_by_contig
            .collect(flat: false)
            .map { rows -> [ rows ] }
            .combine(contig_names)
            .map { rows, names -> contigOrdered([id: "${cohort_name}.join_raw_calls"], rows, names) }
    )

    // --- 2. Per contig: concordance, GQ recalibration, filtering ---
    SV_CONCORDANCE(
        vcf.combine(contigs)
            .map { meta, v, tbi, contig -> [ contig, v, tbi ] }
            .join(raw_by_contig)
            .map { contig, v, tbi, rv, rtbi -> [ [id: "${cohort_name}.${contig}.concordance", contig: contig], v, tbi, rv, rtbi ] },
        dict_v
    )

    RECALIBRATE_GQ(
        SV_CONCORDANCE.out.vcf.map { meta, v, tbi -> [ meta + [id: "${cohort_name}.${meta.contig}.gq_recalibrated"], v, tbi ] },
        gq_model,
        genome_tracks
    )

    // Scored but unfiltered, genome-wide: for choosing SL cutoffs (the QC's
    // SL sweep), as upstream's ScoreGenotypes output.
    CONCAT_SCORED_VCFS(
        RECALIBRATE_GQ.out.vcf
            .map { meta, v, tbi -> [ meta.contig, v, tbi ] }
            .collect(flat: false)
            .map { rows -> [ rows ] }
            .combine(contig_names)
            .map { rows, names -> contigOrdered([id: "${cohort_name}.scored"], rows, names) }
    )

    FILTER_GENOTYPES_VCF(
        RECALIBRATE_GQ.out.vcf.map { meta, v, tbi -> [ meta + [id: "${cohort_name}.${meta.contig}.filter_genotypes"], v, tbi ] },
        ploidy_value,
        sl_cutoff_table,
        ncr_threshold
    )

    // --- 3. genome-wide ---
    CONCAT_FILTERED_VCFS(
        FILTER_GENOTYPES_VCF.out.vcf
            .map { meta, v, tbi -> [ meta.contig, v, tbi ] }
            .collect(flat: false)
            .map { rows -> [ rows ] }
            .combine(contig_names)
            .map { rows, names -> contigOrdered([id: "${cohort_name}.filter_genotypes"], rows, names) }
    )

    emit:
    vcf             = CONCAT_FILTERED_VCFS.out.vcf      // channel: [ meta, vcf, vcf_tbi ]
    scored_vcf      = CONCAT_SCORED_VCFS.out.vcf        // channel: [ meta, vcf, vcf_tbi ] -- SL-scored, not filtered
    joined_raw_calls = CONCAT_JOINED_RAW_CALLS.out.vcf  // channel: [ meta, vcf, vcf_tbi ]
}
