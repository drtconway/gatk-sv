#!/usr/bin/env nextflow

//
// Standalone entry point: sample sheet -> genotyped depth/PESR VCFs --
// the actual goal of the genotyping prerequisite chain (see
// ../README.md#path-to-genotyping-the-real-prerequisite-chain) -- then
// the whole of MakeCohortVcf on them (CombineBatches, ResolveComplexVariants,
// GenotypeComplexVariants, CleanVcf). Will be
// renamed once the rest of MakeCohortVcf is here; until then the name is
// kept so existing launch commands work.
//
// Run directly, e.g.:
//   nextflow run workflows/genotype_batch.nf -profile apptainer \
//     --input samplesheet.tsv --fasta ref.fa --fasta_fai ref.fa.fai \
//     --primary_contigs_list primary_contigs.list \
//     --primary_contigs_fai contigs.fai --ped cohort.ped \
//     --pesr_exclude_intervals exclude.bed.gz \
//     --pesr_exclude_intervals_tbi exclude.bed.gz.tbi \
//     --manta_region_bed manta_region.bed.gz \
//     --manta_region_bed_tbi manta_region.bed.gz.tbi \
//     --reference_dict ref.dict \
//     --sd_locs_vcf dbsnp.vcf --sd_locs_vcf_idx dbsnp.vcf.idx \
//     --preprocessed_intervals preprocessed_intervals.interval_list \
//     --segdups segdups.bed.gz --segdups_tbi segdups.bed.gz.tbi \
//     --rmsk rmsk.bed.gz --rmsk_tbi rmsk.bed.gz.tbi \
//     --depth_training_bed train.bed \
//     --bin_exclude bin_exclude.bed.gz --bin_exclude_tbi bin_exclude.bed.gz.tbi \
//     --pesr_exclude_list pesr_exclude.bed.gz --pesr_exclude_list_tbi pesr_exclude.bed.gz.tbi \
//     --clustering_config_part1 clustering_config.part_one.tsv \
//     --stratification_config_part1 stratify_config.part_one.tsv \
//     --clustering_config_part2 clustering_config.part_two.tsv \
//     --stratification_config_part2 stratify_config.part_two.tsv \
//     --clustering_track_sr hg38.SimpRep.bed \
//     --clustering_track_sd hg38.SegDup.bed \
//     --clustering_track_rm hg38.RM.bed \
//     --cytobands cytobands_hg38.bed.gz --cytobands_tbi cytobands_hg38.bed.gz.tbi \
//     --mei_bed hg38.repeatmasker.mei.with_SVA.pad_50_merged.bed.gz \
//     --line1_reference LINE1.sorted.bed.gz --hervk_reference HERVK.sorted.bed.gz \
//     --intron_reference gencode.v39.CDS.intron.tsv.gz \
//     --par_bed hg38.par.bed \
//     --gq_recalibrator_model gatk-sv-recalibrator.aou_phase_1.v1.model \
//     --sl_cutoff_table baseline_sl_cutoffs.tsv \
//     --gq_track_repeatmasker hg38-RepeatMasker.bed.gz --gq_track_segdup hg38-Segmental-Dups.bed.gz \
//     --gq_track_simple_repeats hg38-Simple-Repeats.bed.gz \
//     --gq_track_umap100 hg38_umap_s100.bed.gz --gq_track_umap24 hg38_umap_s24.bed.gz \
//     --protein_coding_gtf gencode.v47.basic.protein_coding.canonical.gtf \
//     --noncoding_bed noncoding.sort.hg38.bed \
//     --outdir results
//
// Composes generate_batch_metrics.nf's own full chain (stage-1
// clustering, panel-wide evidence, GenerateBatchMetrics) with
// AdjudicateSV (rf_cutoffs), the new filter_batch_sites (RF-score sites
// filtering + cross-caller merge), and genotype_batch itself -- same
// "one entry point runs the full chain" pattern as every other
// workflows/*.nf entry point. See
// README.md#path-to-genotyping-the-real-prerequisite-chain for why this
// is the last of three sequential pieces (GenerateBatchMetrics ->
// FilterBatchSites/AdjudicateSV -> GenotypeBatch).
//
// depth_training_bed is deliberately a plain (uncompressed) BED, not
// bgzipped/tabix-indexed like most other static resources here --
// confirmed empirically (GATK's TrainSVGenotyping wants its own .idx for
// a bgzipped input, not a tabix .tbi; see subworkflows/local/
// genotype_batch's own note), matching the real upstream resource shape
// (inputs/values/resources_hg38.json's depth_training_bed is also plain
// .bed, not .bed.gz).
//

include { UTILS_INPUT_CHANNELS        } from '../subworkflows/local/utils_input_channels/main'
include { VALIDATE_SAMPLESHEET_PED    } from '../subworkflows/local/validate_samplesheet_ped/main'
include { BAM_CALL_MANTA              } from '../subworkflows/local/bam_call_manta/main'
include { BAM_CALL_WHAM               } from '../subworkflows/local/bam_call_wham/main'
include { VCFS_CLUSTER_SVCLUSTER as VCFS_CLUSTER_SVCLUSTER_MANTA } from '../subworkflows/local/vcfs_cluster_svcluster/main'
include { VCFS_CLUSTER_SVCLUSTER as VCFS_CLUSTER_SVCLUSTER_WHAM  } from '../subworkflows/local/vcfs_cluster_svcluster/main'
include { BAM_CALL_SCRAMBLE           } from '../subworkflows/local/bam_call_scramble/main'
include { VCFS_CLUSTER_SVCLUSTER as VCFS_CLUSTER_SVCLUSTER_SCRAMBLE } from '../subworkflows/local/vcfs_cluster_svcluster/main'
include { BAM_COLLECT_EVIDENCE        } from '../subworkflows/local/bam_collect_evidence/main'
include { VCFS_MERGE_EVIDENCE         } from '../subworkflows/local/vcfs_merge_evidence/main'
include { VCFS_MERGE_READ_COUNTS      } from '../subworkflows/local/vcfs_merge_read_counts/main'
include { MEDIAN_COVERAGE             } from '../modules/local/median_coverage/main'
include { VCFS_GENERATE_BATCH_METRICS } from '../subworkflows/local/vcfs_generate_batch_metrics/main'
include { ADJUDICATE_SV               } from '../modules/local/adjudicate_sv/main'
include { FILTER_BATCH_SITES          } from '../subworkflows/local/filter_batch_sites/main'
include { GENOTYPE_BATCH              } from '../subworkflows/local/genotype_batch/main'
include { VCFS_COMBINE_BATCHES        } from '../subworkflows/local/vcfs_combine_batches/main'
include { BCFTOOLS_FILL_TAGS as BCFTOOLS_FILL_TAGS_COMBINED } from '../modules/local/bcftools_fill_tags/main'
include { VCF_RESOLVE_COMPLEX_VARIANTS } from '../subworkflows/local/vcf_resolve_complex_variants/main'
include { VCF_GENOTYPE_COMPLEX_VARIANTS } from '../subworkflows/local/vcf_genotype_complex_variants/main'
include { VCF_CLEAN_VCF } from '../subworkflows/local/vcf_clean_vcf/main'
include { PED_SEXES as PED_SEXES_AFS; pedSexes } from '../modules/local/ped_sexes/main'
include { COMPUTE_AFS as COMPUTE_AFS_CLEANED } from '../modules/local/compute_afs/main'
include { QC_SV_VCF                   } from '../modules/local/qc_sv_vcf/main'
include { VCF_FILTER_GENOTYPES        } from '../subworkflows/local/vcf_filter_genotypes/main'
include { COMPUTE_AFS as COMPUTE_AFS_FILTERED } from '../modules/local/compute_afs/main'
include { REVISE_DEL_ZYGOSITY         } from '../modules/local/revise_del_zygosity/main'
include { FILTER_TR_SR_BACKGROUND     } from '../modules/local/filter_tr_sr_background/main'
include { DENOVO_SVS                  } from '../modules/local/denovo_svs/main'
include { SVANNOTATE                  } from '../modules/local/svannotate/main'
include { validateParameters          } from 'plugin/nf-schema'

workflow {
    main:
    // nf-schema never validates automatically (see nextflow.config's own
    // note on validation{} above) -- this call is what actually enforces
    // nextflow_schema.json (file existence, unrecognized --params
    // including the classic --resume-instead-of-resume mistake) against
    // this run's params.
    validateParameters()

    def pipelineRoot = "${projectDir}/.."

    [
        'primary_contigs_list', 'primary_contigs_fai', 'ped',
        'pesr_exclude_intervals', 'pesr_exclude_intervals_tbi',
        'reference_dict', 'manta_region_bed', 'manta_region_bed_tbi',
        'sd_locs_vcf', 'sd_locs_vcf_idx', 'preprocessed_intervals',
        'segdups', 'segdups_tbi', 'rmsk', 'rmsk_tbi',
        'depth_training_bed', 'bin_exclude', 'bin_exclude_tbi',
        'pesr_exclude_list', 'pesr_exclude_list_tbi',
        'clustering_config_part1', 'stratification_config_part1',
        'clustering_config_part2', 'stratification_config_part2',
        'clustering_track_sr', 'clustering_track_sd', 'clustering_track_rm',
        'cytobands', 'cytobands_tbi', 'mei_bed',
        'line1_reference', 'hervk_reference', 'intron_reference', 'par_bed',
        'gq_recalibrator_model', 'sl_cutoff_table',
        'gq_track_repeatmasker', 'gq_track_segdup', 'gq_track_simple_repeats',
        'gq_track_umap100', 'gq_track_umap24', 'protein_coding_gtf', 'noncoding_bed'
    ].each { p ->
        if (!params[p]) {
            error "genotype_batch.nf requires --${p}"
        }
    }

    UTILS_INPUT_CHANNELS(params.input, pipelineRoot, params.fasta, params.fasta_fai)
    samples   = UTILS_INPUT_CHANNELS.out.samples
    fasta     = UTILS_INPUT_CHANNELS.out.fasta
    fasta_fai = UTILS_INPUT_CHANNELS.out.fasta_fai

    // Fail fast on any sample sheet / PED file inconsistency (ped_id with
    // no matching PED individual_id, a ped_id shared by more than one
    // sample, a dangling PED parent reference) -- rather than letting it
    // surface as an opaque KeyError several stages and possibly hours
    // into the run. See validate_samplesheet_ped's own top-of-file note.
    VALIDATE_SAMPLESHEET_PED(samples, params.ped)

    contig_list = channel.of([ [id: 'contigs'], file(params.primary_contigs_list) ])
    contigs_fai = channel.of([ [id: 'contigs'], file(params.primary_contigs_fai) ])
    manta_region_bed = channel.of([
        [id: 'manta_region'],
        file(params.manta_region_bed),
        file(params.manta_region_bed_tbi)
    ])
    ped = channel.of([ [id: 'ped'], file(params.ped) ])
    exclude_intervals = channel.of([
        [id: 'exclude'],
        file(params.pesr_exclude_intervals),
        file(params.pesr_exclude_intervals_tbi)
    ])
    dict = channel.of([ [id: 'reference'], file(params.reference_dict) ])
    sd_locs_vcf = channel.of([
        [id: 'sd_locs'],
        file(params.sd_locs_vcf),
        file(params.sd_locs_vcf_idx)
    ])
    preprocessed_intervals = channel.of([ [id: 'intervals'], file(params.preprocessed_intervals) ])
    segdups = channel.of([ [id: 'segdups'], file(params.segdups), file(params.segdups_tbi) ])
    rmsk = channel.of([ [id: 'rmsk'], file(params.rmsk), file(params.rmsk_tbi) ])

    // --- Per-caller call + cluster (stage 1), same as cluster_manta.nf / cluster_wham.nf ---

    BAM_CALL_MANTA(samples, fasta, fasta_fai, manta_region_bed, contigs_fai, params.min_svsize)
    VCFS_CLUSTER_SVCLUSTER_MANTA(
        BAM_CALL_MANTA.out.vcf,
        ped, contig_list, exclude_intervals, fasta, fasta_fai, dict,
        'manta', params.min_svsize,
        "${pipelineRoot}/bin/ploidy_table_from_ped.py",
        "${pipelineRoot}/bin/format_svtk_vcf_for_gatk.py",
        "${pipelineRoot}/bin/format_gatk_vcf_for_svtk.py"
    )

    BAM_CALL_WHAM(samples, fasta, fasta_fai, contigs_fai, params.min_svsize)
    VCFS_CLUSTER_SVCLUSTER_WHAM(
        BAM_CALL_WHAM.out.vcf,
        ped, contig_list, exclude_intervals, fasta, fasta_fai, dict,
        'wham', params.min_svsize,
        "${pipelineRoot}/bin/ploidy_table_from_ped.py",
        "${pipelineRoot}/bin/format_svtk_vcf_for_gatk.py",
        "${pipelineRoot}/bin/format_gatk_vcf_for_svtk.py"
    )

    // --- Panel-wide evidence, same as merge_evidence.nf ---

    BAM_COLLECT_EVIDENCE(
        samples,
        fasta,
        fasta_fai,
        dict,
        sd_locs_vcf,
        preprocessed_intervals
    )

    // --- Scramble (MEI insertions): needs each sample's read counts and
    // Manta VCF as well as the BAM, so it comes after both. ---

    caller_vcfs = VCFS_CLUSTER_SVCLUSTER_MANTA.out.clustered_vcf
        .mix(VCFS_CLUSTER_SVCLUSTER_WHAM.out.clustered_vcf)

    // CLI values arrive as strings ("false" is truthy), hence toBoolean().
    if (params.run_scramble.toString().toBoolean()) {
        BAM_CALL_SCRAMBLE(
            samples,
            BAM_COLLECT_EVIDENCE.out.counts,
            BAM_CALL_MANTA.out.vcf,
            BAM_CALL_MANTA.out.vcf_tbi,
            fasta,
            fasta_fai,
            file(params.primary_contigs_list),
            file(params.mei_bed),
            contigs_fai,
            params.min_svsize,
            params.scramble_min_clipped_reads_fraction as Double,
            params.scramble_percent_align_cutoff as Integer,
            params.scramble_alignment_score_cutoff as Integer,
            file("${pipelineRoot}/bin/make_scramble_vcf.py")
        )
        VCFS_CLUSTER_SVCLUSTER_SCRAMBLE(
            BAM_CALL_SCRAMBLE.out.vcf,
            ped, contig_list, exclude_intervals, fasta, fasta_fai, dict,
            'scramble', params.min_svsize,
            "${pipelineRoot}/bin/ploidy_table_from_ped.py",
            "${pipelineRoot}/bin/format_svtk_vcf_for_gatk.py",
            "${pipelineRoot}/bin/format_gatk_vcf_for_svtk.py"
        )
        caller_vcfs = caller_vcfs.mix(VCFS_CLUSTER_SVCLUSTER_SCRAMBLE.out.clustered_vcf)
    }

    VCFS_MERGE_EVIDENCE(
        BAM_COLLECT_EVIDENCE.out.pe,
        BAM_COLLECT_EVIDENCE.out.sr,
        BAM_COLLECT_EVIDENCE.out.sd,
        dict,
        sd_locs_vcf,
        'cohort'
    )

    VCFS_MERGE_READ_COUNTS(
        BAM_COLLECT_EVIDENCE.out.counts,
        'cohort'
    )

    MEDIAN_COVERAGE(
        VCFS_MERGE_READ_COUNTS.out.merged_counts.map { meta, rd, tbi -> [ meta, rd ] },
        file("${pipelineRoot}/bin/medianCoverage.R")
    )

    // --- Per-variant evidence metrics ---

    VCFS_GENERATE_BATCH_METRICS(
        caller_vcfs,
        ped,
        contig_list,
        dict,
        VCFS_MERGE_EVIDENCE.out.merged_pe,
        VCFS_MERGE_EVIDENCE.out.merged_sr,
        VCFS_MERGE_EVIDENCE.out.merged_baf,
        VCFS_MERGE_READ_COUNTS.out.merged_counts,
        MEDIAN_COVERAGE.out.median_coverage,
        segdups,
        rmsk,
        params.chr_x ?: 'chrX',
        params.chr_y ?: 'chrY',
        'cohort',
        (params.records_per_shard ?: 10000) as Integer,
        "${pipelineRoot}/bin/ploidy_table_from_ped.py",
        "${pipelineRoot}/bin/format_svtk_vcf_for_gatk.py",
        "${pipelineRoot}/bin/aggregate.py"
    )

    // --- Random-forest cutoff derivation ---

    ADJUDICATE_SV(
        VCFS_GENERATE_BATCH_METRICS.out.metrics,
        file("${pipelineRoot}/bin/adjudicate.py"),
        file("${pipelineRoot}/bin/adjudicate_sv.py"),
        file("${pipelineRoot}/bin/random_forest.py"),
        file("${pipelineRoot}/bin/labelers.py")
    )

    // --- RF-score sites filtering + cross-caller merge ---

    FILTER_BATCH_SITES(
        caller_vcfs,
        VCFS_GENERATE_BATCH_METRICS.out.metrics,
        ADJUDICATE_SV.out.scores,
        ADJUDICATE_SV.out.cutoffs,
        'cohort',
        "${pipelineRoot}/bin/rewrite_SR_coords.py",
        "${pipelineRoot}/bin/annotate_RF_evidence.py"
    )

    // --- Genotyping ---

    depth_exclusion_intervals = channel.value([
        file(params.bin_exclude), file(params.bin_exclude_tbi)
    ])
    pesr_exclusion_intervals = channel.value([
        file(params.pesr_exclude_list), file(params.pesr_exclude_list_tbi)
    ])
    training_intervals = channel.value(file(params.depth_training_bed))

    GENOTYPE_BATCH(
        FILTER_BATCH_SITES.out.merged_vcf,
        training_intervals,
        MEDIAN_COVERAGE.out.median_coverage,
        VCFS_MERGE_READ_COUNTS.out.merged_counts,
        VCFS_MERGE_EVIDENCE.out.merged_pe,
        VCFS_MERGE_EVIDENCE.out.merged_sr,
        dict,
        VCFS_GENERATE_BATCH_METRICS.out.ploidy_table.map { list -> [ [id: 'ploidy'], list[0] ] },
        depth_exclusion_intervals,
        pesr_exclusion_intervals,
        ADJUDICATE_SV.out.cutoffs,
        contig_list,
        'cohort',
        "${pipelineRoot}/bin/extract_format_table.py"
    )

    GENOTYPE_BATCH.out.genotyped_depth_vcf.view { meta, v, i -> "Genotyped depth VCF: ${v}" }
    GENOTYPE_BATCH.out.genotyped_pesr_vcf.view { meta, v, i -> "Genotyped PESR VCF: ${v}" }

    // --- Cross-caller merge of the genotyped VCFs (MakeCohortVcf's
    // CombineBatches). Called here at top level, not by wrapping the chain
    // above in a subworkflow: that would rename every task above and
    // invalidate -resume. ---

    clustering_config_part1 = channel.of([ [id: 'cc1'], file(params.clustering_config_part1) ])
    stratification_config_part1 = channel.of([ [id: 'sc1'], file(params.stratification_config_part1) ])
    clustering_config_part2 = channel.of([ [id: 'cc2'], file(params.clustering_config_part2) ])
    stratification_config_part2 = channel.of([ [id: 'sc2'], file(params.stratification_config_part2) ])
    track_bed_files = channel.of([
        [id: 'tracks'],
        [
            file(params.clustering_track_sr),
            file(params.clustering_track_sd),
            file(params.clustering_track_rm)
        ]
    ])

    // Untagged: CombineBatches can't take AC/AF. They're re-added below.
    VCFS_COMBINE_BATCHES(
        GENOTYPE_BATCH.out.genotyped_pesr_vcf_untagged,
        GENOTYPE_BATCH.out.genotyped_depth_vcf_untagged,
        ped,
        contig_list,
        fasta,
        fasta_fai,
        dict,
        clustering_config_part1,
        stratification_config_part1,
        clustering_config_part2,
        stratification_config_part2,
        track_bed_files,
        ['SR', 'SD', 'RM'],
        'cohort',
        "${pipelineRoot}/bin/ploidy_table_from_ped.py",
        "${pipelineRoot}/bin/format_gatk_vcf_for_svtk.py"
    )

    BCFTOOLS_FILL_TAGS_COMBINED(
        VCFS_COMBINE_BATCHES.out.combined_vcf.map { meta, v, tbi -> [ [id: 'cohort.combined'], v, tbi ] }
    )

    BCFTOOLS_FILL_TAGS_COMBINED.out.vcf.view { meta, v, i -> "Combined cohort VCF: ${v}" }

    // --- Complex SV resolution (MakeCohortVcf's ResolveComplexVariants) ---

    VCF_RESOLVE_COMPLEX_VARIANTS(
        VCFS_COMBINE_BATCHES.out.combined_vcf,
        VCFS_COMBINE_BATCHES.out.bothside_pass,
        VCFS_COMBINE_BATCHES.out.background_fail,
        VCFS_MERGE_EVIDENCE.out.merged_pe,
        ADJUDICATE_SV.out.cutoffs,
        contig_list,
        dict,
        channel.value([ file(params.cytobands), file(params.cytobands_tbi) ]),
        channel.value(file(params.mei_bed)),
        channel.value([ file(params.pesr_exclude_list), file(params.pesr_exclude_list_tbi) ]),
        'cohort',
        (params.resolve_max_shard_size ?: 500) as Integer
    )

    VCF_RESOLVE_COMPLEX_VARIANTS.out.vcf.view { meta, v, i -> "Complex-resolved VCF: ${v}" }

    // --- Depth genotyping of complex SVs (MakeCohortVcf's GenotypeComplexVariants) ---

    VCF_GENOTYPE_COMPLEX_VARIANTS(
        VCF_RESOLVE_COMPLEX_VARIANTS.out.vcf,
        ped,
        VCFS_MERGE_READ_COUNTS.out.merged_counts,
        MEDIAN_COVERAGE.out.median_coverage,
        GENOTYPE_BATCH.out.genotyping_rd_table,
        channel.value([ file(params.bin_exclude), file(params.bin_exclude_tbi) ]),
        contig_list,
        dict,
        'cohort'
    )

    VCF_GENOTYPE_COMPLEX_VARIANTS.out.vcf.view { meta, v, i -> "Complex-genotyped VCF: ${v}" }

    // --- Final cleanup (MakeCohortVcf's CleanVcf), then AN/AC/AF ---

    VCF_CLEAN_VCF(
        VCF_GENOTYPE_COMPLEX_VARIANTS.out.vcf,
        VCF_RESOLVE_COMPLEX_VARIANTS.out.bothside_pass,
        VCF_RESOLVE_COMPLEX_VARIANTS.out.background_fail,
        ped,
        VCFS_GENERATE_BATCH_METRICS.out.ploidy_table.map { list -> [ [id: 'ploidy'], list[0] ] },
        contig_list,
        channel.value([ file(params.line1_reference), file(params.hervk_reference), file(params.intron_reference) ]),
        params.chr_x ?: 'chrX',
        params.chr_y ?: 'chrY',
        'cohort',
        "${pipelineRoot}/bin/cleanvcf_preprocess.py",
        "${pipelineRoot}/bin/add_retro_del_filters.py"
    )

    // Sex-aware AN/AC/AF (hemizygous males outside the PARs), as upstream's
    // AnnotateVcf; bcftools +fill-tags would count males as diploid on chrX.
    PED_SEXES_AFS(ped.map { meta, f -> [ meta, pedSexes(f) ] })
    COMPUTE_AFS_CLEANED(
        VCF_CLEAN_VCF.out.vcf.map { meta, v, tbi -> [ [id: 'cohort.cleaned.with_af'], v, tbi ] },
        PED_SEXES_AFS.out.ped.map { meta, p -> p }.collect(),
        file(params.par_bed),
        params.chr_x ?: 'chrX',
        params.chr_y ?: 'chrY'
    )

    COMPUTE_AFS_CLEANED.out.vcf.view { meta, v, i -> "Cleaned cohort VCF: ${v}" }

    // --- Genotype filtering (JoinRawCalls, SVConcordance, ScoreGenotypes, FilterGenotypes) ---

    VCF_FILTER_GENOTYPES(
        VCF_CLEAN_VCF.out.vcf,
        caller_vcfs,
        VCFS_GENERATE_BATCH_METRICS.out.ploidy_table.map { list -> [ [id: 'ploidy'], list[0] ] },
        contig_list,
        fasta,
        fasta_fai,
        dict,
        file(params.gq_recalibrator_model),
        [ params.gq_track_repeatmasker, params.gq_track_segdup, params.gq_track_simple_repeats,
          params.gq_track_umap100, params.gq_track_umap24 ].collect { file(it) },
        file(params.sl_cutoff_table),
        (params.no_call_rate_cutoff ?: 0.05) as Double,
        'cohort'
    )

    // Zygosity of 1-5 kb DELs from read depth (not in GATK-SV; see the module).
    REVISE_DEL_ZYGOSITY(
        VCF_FILTER_GENOTYPES.out.vcf.map { meta, v, tbi -> [ [id: 'cohort.filtered.zygosity_revised'], v, tbi ] },
        (params.zygosity_min_svlen ?: 1000) as Integer,
        (params.zygosity_max_svlen ?: 5000) as Integer
    )

    // Site filter for split-read calls in tandem repeats (not in GATK-SV; see the module).
    FILTER_TR_SR_BACKGROUND(
        REVISE_DEL_ZYGOSITY.out.vcf.map { meta, v, tbi -> [ [id: 'cohort.filtered.tr_filtered'], v, tbi ] },
        file(params.gq_track_simple_repeats),
        (params.tr_filter_max_af != null ? params.tr_filter_max_af : 0.2) as Double,
        (params.tr_filter_max_svlen ?: 500) as Integer,
        (params.tr_filter_pad ?: 50) as Integer
    )

    COMPUTE_AFS_FILTERED(
        FILTER_TR_SR_BACKGROUND.out.vcf.map { meta, v, tbi -> [ [id: 'cohort.filtered.with_af'], v, tbi ] },
        PED_SEXES_AFS.out.ped.map { meta, p -> p }.collect(),
        file(params.par_bed),
        params.chr_x ?: 'chrX',
        params.chr_y ?: 'chrY'
    )

    COMPUTE_AFS_FILTERED.out.vcf.view { meta, v, i -> "Genotype-filtered cohort VCF: ${v}" }

    // Gene and noncoding-element consequences (upstream's AnnotateVcf,
    // functional annotation only): the VCF for seqR.
    SVANNOTATE(
        COMPUTE_AFS_FILTERED.out.vcf.map { meta, v, tbi -> [ [id: 'cohort.annotated'], v, tbi ] },
        file(params.protein_coding_gtf),
        file(params.noncoding_bed)
    )

    SVANNOTATE.out.vcf.view { meta, v, i -> "Annotated cohort VCF: ${v}" }

    // De novo SVs in complete trios, checked against the raw caller calls
    // (not in the main GATK-SV pipeline; after its RunDeNovoSVs). Raw VCFs
    // sorted by caller so the task hash is stable.
    raw_for_denovo = caller_vcfs
        .map { meta, v, tbi -> [ meta.id, v, tbi ] }
        .collect(flat: false)
        .map { rows -> rows.sort { it[0] } }
    DENOVO_SVS(
        COMPUTE_AFS_FILTERED.out.vcf.map { meta, v, tbi -> [ [id: 'cohort'], v, tbi ] },
        raw_for_denovo.map { rows -> rows.collect { it[1] } },
        raw_for_denovo.map { rows -> rows.collect { it[2] } },
        ped.map { meta, f -> f }.collect(),
        file("${pipelineRoot}/scripts/denovo_svs.py")
    )

    DENOVO_SVS.out.summary.view { meta, s -> "De novo SVs: ${s}" }

    // QC of each stage's output, published to ${outdir}/qc/<id>/summary.txt.
    QC_SV_VCF(
        GENOTYPE_BATCH.out.genotyped_pesr_vcf.map { meta, v, tbi -> [ [id: 'genotyped_pesr'], v, tbi ] }
            .mix(BCFTOOLS_FILL_TAGS_COMBINED.out.vcf.map { meta, v, tbi -> [ [id: 'combined'], v, tbi ] })
            .mix(COMPUTE_AFS_CLEANED.out.vcf.map { meta, v, tbi -> [ [id: 'cleaned'], v, tbi ] })
            .mix(COMPUTE_AFS_CLEANED.out.vcf.map { meta, v, tbi -> [ [id: 'cleaned_pass', filters: 'PASS,.'], v, tbi ] })
            .mix(VCF_FILTER_GENOTYPES.out.scored_vcf.map { meta, v, tbi -> [ [id: 'scored_pass', filters: 'PASS,.'], v, tbi ] })
            .mix(COMPUTE_AFS_FILTERED.out.vcf.map { meta, v, tbi -> [ [id: 'filtered'], v, tbi ] })
            .mix(COMPUTE_AFS_FILTERED.out.vcf.map { meta, v, tbi -> [ [id: 'filtered_pass', filters: 'PASS,.'], v, tbi ] }),
        ped.map { meta, f -> f }.collect(),
        file("${pipelineRoot}/scripts/qc_genotyped_vcf.sh")
    )

    QC_SV_VCF.out.qc.view { meta, d -> "QC (${meta.id}): ${d}/summary.txt" }
}
