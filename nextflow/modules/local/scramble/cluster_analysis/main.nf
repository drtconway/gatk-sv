//
// Scramble step 2: aligns each cluster's clipped sequence to the MEI
// consensus sequences (and the reference, via the shared BLAST db) and
// calls MEIs. Reproduces wdl/Scramble.wdl's ScramblePart2, in upstream's
// Scramble image.
//
// alignment_score_cutoff is upstream's main sensitivity/precision knob:
// 90 for BWA-MEM alignments, 60 for DRAGEN 3.7.8. Upstream also realigns
// soft-clipped reads with BWA for DRAGEN 3.7.8 BAMs (RealignSoftClippedReads
// in wdl/GatherSampleEvidence.wdl), which isn't implemented here.
//
process SCRAMBLE_CLUSTER_ANALYSIS {
    tag "$meta.id"
    label 'process_medium'

    container 'us.gcr.io/broad-dsde-methods/gatk-sv/scramble:2024-10-25-v0.29-beta-5ea22a52'

    input:
    tuple val(meta), path(clusters), path(cutoff)
    path(blastdb)
    val(percent_align_cutoff)
    val(alignment_score_cutoff)

    output:
    tuple val(meta), path("${task.ext.prefix ?: meta.id}.scramble.tsv.gz"), emit: table

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    scrambleDir=/app/scramble-gatk-sv
    clusterFile=\$PWD/clusters

    gunzip -c ${clusters} > \$clusterFile

    Rscript --vanilla \$scrambleDir/cluster_analysis/bin/SCRAMble.R --out-name \$clusterFile \\
        --cluster-file \$clusterFile --install-dir \$scrambleDir/cluster_analysis/bin \\
        --mei-refs \$scrambleDir/cluster_analysis/resources/MEI_consensus_seqs.fa \\
        --ref \$PWD/${blastdb}/ref --no-vcf --eval-meis --cores ${task.cpus} \\
        --pct-align ${percent_align_cutoff} -n \$(cat ${cutoff}) --mei-score ${alignment_score_cutoff}

    mv \${clusterFile}_MEIs.txt ${prefix}.scramble.tsv
    gzip ${prefix}.scramble.tsv
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.scramble.tsv.gz
    """
}
