//
// De novo SV calls for complete trios (after upstream's RunDeNovoSVs /
// src/denovo/denovo_svs.py): candidates are child carriers with both parents
// called hom-ref at PASS autosomal sites, kept only if the child has a
// matching raw caller call and neither parent does, plus upstream's AF,
// depth, evidence and parental-GQ checks, then drops sites passing in more
// than one family or in siblings, and marks one-sided SR-only Manta INS as
// low confidence. See scripts/denovo_svs.py for the
// checks and what's left out (gnomAD AF, depth caller, genomic disorders,
// bincov). Extra script options (e.g. --max-af) go in ext.args.
//
process DENOVO_SVS {
    tag "$meta.id"
    label 'process_single'

    container 'us.gcr.io/broad-dsde-methods/gatk-sv/sv-pipeline:2026-06-02-v1.1-24f0fd08'

    input:
    tuple val(meta), path(vcf), path(vcf_index)
    path(raw_vcfs, stageAs: 'raw/*')
    path(raw_indexes, stageAs: 'raw/*')
    path(ped)
    path(script)

    output:
    tuple val(meta), path("${task.ext.prefix ?: meta.id}.denovo.tsv"), emit: denovo
    tuple val(meta), path("${task.ext.prefix ?: meta.id}.candidates.tsv"), emit: candidates
    tuple val(meta), path("${task.ext.prefix ?: meta.id}.summary.txt"), emit: summary

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def args = task.ext.args ?: ''
    """
    python3 ${script} --vcf ${vcf} --raw ${raw_vcfs} --ped ${ped} --prefix ${prefix} ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.denovo.tsv ${prefix}.candidates.tsv ${prefix}.summary.txt
    """
}
