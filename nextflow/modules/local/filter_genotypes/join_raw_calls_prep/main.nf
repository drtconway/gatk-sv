//
// First half of GATK-SV's JoinRawCalls (wdl/JoinRawCalls.wdl): the stage-1
// clustered VCFs of every caller (ClusterBatch's outputs, svtk format) in
// one VCF (ConcatInputVcfs, --allow-overlaps), then to GATK format with
// expected copy numbers from the ploidy table (FormatVcfForGatk). The
// per-contig SVCluster join follows (GATK4_SVCLUSTER_JOIN_RAW_CALLS).
//
// One batch here, so upstream's per-batch scatter is a single task.
//
process JOIN_RAW_CALLS_PREP {
    tag "$meta.id"
    label 'process_single'

    container 'us.gcr.io/broad-dsde-methods/gatk-sv/sv-pipeline:2026-06-02-v1.1-24f0fd08'

    input:
    tuple val(meta), path(vcfs), path(vcf_indices)
    path(ploidy_table)

    output:
    tuple val(meta), path("${task.ext.prefix ?: meta.id}.vcf.gz"), path("${task.ext.prefix ?: meta.id}.vcf.gz.tbi"), emit: vcf

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf '%s\\n' ${vcfs} > vcfs.list
    bcftools concat --no-version --allow-overlaps --file-list vcfs.list -Oz -o concat.vcf.gz
    tabix concat.vcf.gz

    python /opt/sv-pipeline/scripts/format_svtk_vcf_for_gatk.py \\
        --vcf concat.vcf.gz \\
        --out ${prefix}.vcf.gz \\
        --ploidy-table ${ploidy_table}
    tabix ${prefix}.vcf.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
