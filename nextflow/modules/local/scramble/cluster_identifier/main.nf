//
// Scramble step 1: clusters of soft-clipped reads, per sample. Reproduces
// wdl/Scramble.wdl's ScramblePart1, in upstream's own Scramble image: it
// builds GATK-SV's fork of Scramble (mwalker174/scramble-gatk-sv, see
// dockerfiles/scramble/Dockerfile), whose output columns
// bin/make_scramble_vcf.py expects. The nf-core scramble modules wrap the
// GeneDx release instead, so they aren't used.
//
// The minimum cluster size is min_clipped_reads_fraction x the sample's
// median bin count, from CollectReadCounts' counts (every 100th bin, as
// upstream). It's written to cutoff.txt for step 2.
//
// Upstream's counts for this are collected without GATK's
// MappingQualityReadFilter; ours keep it, so the median, and the cutoff,
// can come out slightly lower (by the fraction of MQ0 reads).
//
process SCRAMBLE_CLUSTER_IDENTIFIER {
    tag "$meta.id"
    label 'process_single'

    container 'us.gcr.io/broad-dsde-methods/gatk-sv/scramble:2024-10-25-v0.29-beta-5ea22a52'

    input:
    tuple val(meta), path(bam), path(bai), path(counts)
    path(fasta)
    path(fasta_fai)
    path(regions_list)
    val(min_clipped_reads_fraction)

    output:
    tuple val(meta), path("${task.ext.prefix ?: meta.id}.scramble_clusters.tsv.gz"), path("cutoff.txt"), emit: clusters

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    zcat ${counts} \\
        | awk '\$0!~"@"' \\
        | sed 1d \\
        | awk 'NR % 100 == 0' \\
        | cut -f4 \\
        | Rscript -e "cat(round(${min_clipped_reads_fraction}*median(data.matrix(read.csv(file(\\"stdin\\"))))))" \\
        > cutoff.txt
    MIN_CLIPPED_READS=\$(cat cutoff.txt)
    echo "MIN_CLIPPED_READS: \${MIN_CLIPPED_READS}"
    if ! [ "\${MIN_CLIPPED_READS}" -gt 0 ] 2>/dev/null; then
        echo "Bad clipped-read cutoff '\${MIN_CLIPPED_READS}' from ${counts}" >&2
        exit 1
    fi

    : > ${prefix}.scramble_clusters.tsv.gz
    while read -r region; do
        [ -n "\${region}" ] || continue
        cluster_identifier -l -s \${MIN_CLIPPED_READS} -r "\${region}" -t ${fasta} ${bam} \\
            | gzip >> ${prefix}.scramble_clusters.tsv.gz
    done < ${regions_list}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.scramble_clusters.tsv.gz
    echo 5 > cutoff.txt
    """
}
