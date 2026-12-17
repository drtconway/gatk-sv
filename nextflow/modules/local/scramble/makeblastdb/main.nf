//
// BLAST database of the reference for Scramble step 2. Upstream builds it
// inside every ScramblePart2 task (wdl/Scramble.wdl); it's the same for
// every sample, so here it's built once and shared.
//
// Output is a directory (blastdb/ref.*), so the glob can't pick up the
// input FASTA (tests/data/ref.fa would match ref.*).
//
process SCRAMBLE_MAKEBLASTDB {
    tag "$fasta"
    label 'process_single'

    container 'us.gcr.io/broad-dsde-methods/gatk-sv/scramble:2024-10-25-v0.29-beta-5ea22a52'

    input:
    path(fasta)

    output:
    path("blastdb"), emit: db

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    mkdir blastdb
    cat ${fasta} | makeblastdb -in - -parse_seqids -title ref -dbtype nucl -out blastdb/ref
    """

    stub:
    """
    mkdir blastdb
    touch blastdb/ref.nal
    """
}
