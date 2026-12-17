//
// Scramble mobile-element insertion calling, one BAM/CRAM per sample.
// Reproduces wdl/Scramble.wdl as called from wdl/GatherSampleEvidence.wdl:
// cluster identification -> cluster analysis -> make_scramble_vcf.py, then
// svtk standardize (wdl/PESRPreprocessing.wdl's StandardizeVCFs, caller
// "scramble"), as for Manta and Wham.
//
// Unlike Manta/Wham it needs more than the BAM: the sample's read counts
// (CollectReadCounts, for the clipped-read cutoff) and its standardized
// Manta VCF (deletion breakpoints, to drop Scramble calls that are really
// DEL ends). Both are joined to the BAM by meta.id.
//
// The reference BLAST db is built once (SCRAMBLE_MAKEBLASTDB) rather than in
// every per-sample task as upstream does.
//
// Not implemented: upstream's DRAGEN 3.7.8 path (CheckAligner +
// RealignSoftClippedReads), which realigns soft-clipped reads with BWA and
// lowers the alignment-score cutoff to 60. alignment_score_cutoff is a
// param instead (default 90, upstream's value for BWA-MEM).
//

include { SCRAMBLE_CLUSTER_IDENTIFIER } from '../../../modules/local/scramble/cluster_identifier/main'
include { SCRAMBLE_MAKEBLASTDB        } from '../../../modules/local/scramble/makeblastdb/main'
include { SCRAMBLE_CLUSTER_ANALYSIS   } from '../../../modules/local/scramble/cluster_analysis/main'
include { MAKE_SCRAMBLE_VCF           } from '../../../modules/local/scramble/make_vcf/main'
include { SVTK_STANDARDIZE            } from '../../../modules/local/svtk_standardize/main'

// Prefix each row with meta.id, to join on that rather than the whole meta
// map, which other steps may have added to.
def by_id(ch) {
    return ch.map { row -> [ row[0].id ] + row }
}

workflow BAM_CALL_SCRAMBLE {
    take:
    bam                  // channel: [ meta, bam, bai ]
    counts               // channel: [ meta, counts_tsv_gz ] -- CollectReadCounts output
    manta_vcf            // channel: [ meta, vcf ] -- standardized Manta VCF
    manta_tbi            // channel: [ meta, tbi ]
    fasta                // channel: [ meta2, fasta ]
    fasta_fai            // channel: [ meta3, fai ]
    regions_list         // path: primary contigs, one per line (upstream: primary_contigs_list)
    mei_bed              // path: reference MEI intervals (params.mei_bed)
    primary_contigs_fai  // channel: [ meta4, contigs_fai ] -- for svtk standardize --contigs
    min_size             // val: Int
    min_clipped_reads_fraction // val: Float (upstream default 0.22)
    percent_align_cutoff       // val: Int (upstream default 70)
    alignment_score_cutoff     // val: Int (upstream: 90 BWA-MEM, 60 DRAGEN 3.7.8)
    make_vcf_script            // path: bin/make_scramble_vcf.py

    main:
    fa  = fasta.map { meta, f -> f }.collect()
    fai = fasta_fai.map { meta, f -> f }.collect()

    part1_input = by_id(bam)
        .join(by_id(counts), failOnMismatch: true, failOnDuplicate: true)
        .map { id, meta, b, bai, meta_c, c -> [ meta, b, bai, c ] }

    SCRAMBLE_CLUSTER_IDENTIFIER(part1_input, fa, fai, regions_list, min_clipped_reads_fraction)

    SCRAMBLE_MAKEBLASTDB(fa)

    SCRAMBLE_CLUSTER_ANALYSIS(
        SCRAMBLE_CLUSTER_IDENTIFIER.out.clusters,
        SCRAMBLE_MAKEBLASTDB.out.db.collect(),
        percent_align_cutoff,
        alignment_score_cutoff
    )

    make_vcf_input = by_id(SCRAMBLE_CLUSTER_ANALYSIS.out.table)
        .join(by_id(bam), failOnMismatch: true, failOnDuplicate: true)
        .join(by_id(manta_vcf), failOnMismatch: true, failOnDuplicate: true)
        .join(by_id(manta_tbi), failOnMismatch: true, failOnDuplicate: true)
        .map { id, meta, table, meta_b, b, bai, meta_v, v, meta_t, tbi -> [ meta, table, b, bai, v, tbi ] }

    MAKE_SCRAMBLE_VCF(make_vcf_input, fa, fai, mei_bed, make_vcf_script)

    SVTK_STANDARDIZE(
        MAKE_SCRAMBLE_VCF.out.vcf.map { meta, v, tbi -> [ meta, v ] },
        primary_contigs_fai.map { meta, c -> c }.collect(),
        'scramble',
        min_size
    )

    emit:
    vcf     = SVTK_STANDARDIZE.out.vcf   // channel: [ meta, vcf ]
    vcf_tbi = SVTK_STANDARDIZE.out.tbi   // channel: [ meta, vcf_tbi ]
    table   = SCRAMBLE_CLUSTER_ANALYSIS.out.table
}
