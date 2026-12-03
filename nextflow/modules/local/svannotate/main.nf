//
// GATK SVAnnotate on the final cohort VCF (wdl/AnnotateFunctionalConsequences.wdl's
// SVAnnotate task): predicted functional consequences per SV against the
// protein-coding GTF (PREDICTED_LOF, PREDICTED_COPY_GAIN, PREDICTED_INTRAGENIC_EXON_DUP,
// PREDICTED_PARTIAL_EXON_DUP, PREDICTED_INV_SPAN, PREDICTED_DUP_PARTIAL,
// PREDICTED_UTR, PREDICTED_INTRONIC, PREDICTED_PROMOTER,
// PREDICTED_NEAREST_TSS, PREDICTED_INTERGENIC, PREDICTED_BREAKEND_EXONIC,
// PREDICTED_TSS_DUP, ...) and noncoding elements (PREDICTED_NONCODING_SPAN,
// PREDICTED_NONCODING_BREAKPOINT). Upstream shards by contig and record
// count for biobank-scale VCFs; one task suffices for a cohort this size.
// Upstream's defaults for promoter window and breakend-as-CNV length; set
// them through ext.args.
//
process SVANNOTATE {
    tag "$meta.id"
    label 'process_single'

    container 'us.gcr.io/broad-dsde-methods/gatk-sv/gatk:mw-gatk-sv-53d5c2d'

    input:
    tuple val(meta), path(vcf), path(vcf_index)
    path(protein_coding_gtf)
    path(noncoding_bed)

    output:
    tuple val(meta), path("${task.ext.prefix ?: meta.id}.vcf.gz"), path("${task.ext.prefix ?: meta.id}.vcf.gz.tbi"), emit: vcf

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def args = task.ext.args ?: ''
    def avail_mem = task.memory ? (task.memory.mega * 0.85).intValue() : 3072
    if ("${prefix}.vcf.gz" == vcf.name) {
        error "SVANNOTATE: output ${prefix}.vcf.gz would overwrite its input; give it a different meta.id"
    }
    """
    gatk --java-options "-Xmx${avail_mem}M" SVAnnotate \\
        -V ${vcf} \\
        --protein-coding-gtf ${protein_coding_gtf} \\
        --non-coding-bed ${noncoding_bed} \\
        -O ${prefix}.vcf.gz \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
