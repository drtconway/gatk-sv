//
// GATK SVConcordance for one contig (wdl/SVConcordance.wdl's
// SVConcordanceTask): annotates the cleaned cohort VCF's genotypes with
// their concordance against the joined raw calls (CONC_ST, STATUS,
// NON_REF_GENOTYPE_CONCORDANCE, VAR_PPV, TRUTH_AF, ...), which the GQ
// recalibrator model uses as features. Default clustering, as upstream's
// cohort-mode configuration.
//
process SV_CONCORDANCE {
    tag "$meta.id"
    label 'process_single'

    container 'us.gcr.io/broad-dsde-methods/gatk-sv/gatk:mw-gatk-sv-53d5c2d'

    input:
    tuple val(meta), path(eval_vcf), path(eval_index), path(truth_vcf), path(truth_index)  // meta.contig
    path(dict)

    output:
    tuple val(meta), path("${task.ext.prefix ?: meta.id}.vcf.gz"), path("${task.ext.prefix ?: meta.id}.vcf.gz.tbi"), emit: vcf

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def avail_mem = task.memory ? (task.memory.mega * 0.85).intValue() : 3072
    """
    gatk --java-options "-Xmx${avail_mem}M" SVConcordance \\
        -L ${meta.contig} \\
        --sequence-dictionary ${dict} \\
        --eval ${eval_vcf} \\
        --truth ${truth_vcf} \\
        -O ${prefix}.vcf.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
