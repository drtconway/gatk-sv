//
// GQ recalibration for one contig (wdl/RecalibrateGq.wdl's
// RecalibrateGqTask, as ScoreGenotypes runs it): GATK's
// XGBoostMinGqVariantFilter in Filter mode with a pretrained model scores
// every genotype (SL), rescales GQ from it (original kept as OGQ), and
// filters nothing itself (--skip-genotype-filtering): FILTER_GENOTYPES
// applies the SL cutoffs. Arguments are upstream's cohort-mode defaults
// (inputs/templates/.../ScoreGenotypes.json.tmpl).
//
// Input must carry SVConcordance's annotations: the model uses them.
//
process RECALIBRATE_GQ {
    tag "$meta.id"
    label 'process_single'

    container 'us.gcr.io/broad-dsde-methods/gatk-sv/gatk:mw-gatk-sv-53d5c2d'

    input:
    tuple val(meta), path(vcf), path(vcf_index)
    path(model)
    path(genome_tracks)   // UCSC tracks: RepeatMasker, segdups, simple repeats, umap s100, umap s24

    output:
    tuple val(meta), path("${task.ext.prefix ?: meta.id}.vcf.gz"), path("${task.ext.prefix ?: meta.id}.vcf.gz.tbi"), emit: vcf

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def avail_mem = task.memory ? (task.memory.mega * 0.85).intValue() : 3072
    // A multi-file path input renders as space-separated names (it isn't a
    // List), and a single one as its name.
    def tracks = genome_tracks.toString().tokenize(' ').collect { "--genome-track ${it}" }.join(' ')
    """
    gatk --java-options "-Xmx${avail_mem}M" XGBoostMinGqVariantFilter \\
        --mode Filter \\
        --variant ${vcf} \\
        ${tracks} \\
        --model-file ${model} \\
        --output ${prefix}.vcf.gz \\
        --keep-homvar false \\
        --keep-homref true \\
        --keep-multiallelic true \\
        --skip-genotype-filtering true \\
        --min-samples-to-estimate-allele-frequency -1

    # As upstream: GATK's index can be bad, so rewrite it.
    tabix -f -p vcf ${prefix}.vcf.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
