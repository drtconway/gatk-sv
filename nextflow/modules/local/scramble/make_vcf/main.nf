//
// Scramble step 3: Scramble's table -> per-sample VCF. Reproduces
// wdl/Scramble.wdl's MakeScrambleVcf with upstream's script (vendored as
// bin/make_scramble_vcf.py). The script merges nearby calls, estimates
// SVLEN by MEI type, and drops calls near small indels in the reads or at
// a deletion breakpoint in the sample's Manta VCF (only its DEL records are
// read, so the standardized Manta VCF does). Output is svtk-format-ish
// (SVTYPE=INS, <INS:ME:*>, ALGORITHMS=scramble) and still goes through
// svtk standardize like the other callers.
//
// The sample column is ped_id, like every other per-sample VCF here.
//
process MAKE_SCRAMBLE_VCF {
    tag "$meta.id"
    label 'process_single'

    container 'us.gcr.io/broad-dsde-methods/gatk-sv/sv-pipeline:2026-06-02-v1.1-24f0fd08'

    input:
    tuple val(meta), path(table), path(bam), path(bai), path(manta_vcf), path(manta_tbi)
    path(fasta)
    path(fasta_fai)
    path(mei_bed)
    path(script)

    output:
    tuple val(meta), path("${task.ext.prefix ?: meta.id}.scramble.vcf.gz"), path("${task.ext.prefix ?: meta.id}.scramble.vcf.gz.tbi"), emit: vcf

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def args = task.ext.args ?: ''
    """
    python3 ${script} \\
        --table ${table} \\
        --input-vcf ${manta_vcf} \\
        --alignments-file ${bam} \\
        --sample ${meta.ped_id} \\
        --reference ${fasta} \\
        --mei-bed ${mei_bed} \\
        --out unsorted.vcf.gz \\
        ${args}
    bcftools sort unsorted.vcf.gz -Oz -o ${prefix}.scramble.vcf.gz
    tabix -p vcf ${prefix}.scramble.vcf.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.scramble.vcf.gz
    touch ${prefix}.scramble.vcf.gz.tbi
    """
}
