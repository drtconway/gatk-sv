//
// Site filter for split-read calls in tandem repeats (not in GATK-SV).
// FILTERs (TR_SR_BACKGROUND; the record is kept) sites that:
//   - have HIGH_SR_BACKGROUND but not BOTHSIDES_SUPPORT,
//   - are INS of any size, or DEL/DUP with |SVLEN| < max_svlen,
//   - have INFO/AF < max_af,
//   - lie within pad bp of a simple repeat ([POS - pad, max(END, POS) + pad]).
//
// Why: on this cohort those sites were 7.4% of PASS sites but carried 43%
// of trio de novos (12.5% de novo rate, 37% transmission vs ~50% expected),
// and no SL cutoff separated their good genotypes from the bad (README:
// "Tandem-repeat split-read calls"). They are mostly repeat length changes
// that split-read genotyping can't call reliably.
//
// AF is the INFO/AF in the input (bcftools fill-tags in FilterGenotypes);
// the sex-aware values come from COMPUTE_AFS afterwards. Sites are matched
// back by CHROM, POS and ID.
//
process FILTER_TR_SR_BACKGROUND {
    tag "$meta.id"
    label 'process_single'

    container 'us.gcr.io/broad-dsde-methods/gatk-sv/sv-pipeline:2026-06-02-v1.1-24f0fd08'

    input:
    tuple val(meta), path(vcf), path(vcf_index)
    path(simple_repeats)
    val(max_af)
    val(max_svlen)
    val(pad)

    output:
    tuple val(meta), path("${task.ext.prefix ?: meta.id}.vcf.gz"), path("${task.ext.prefix ?: meta.id}.vcf.gz.tbi"), emit: vcf

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    if ("${prefix}.vcf.gz" == vcf.name) {
        error "FILTER_TR_SR_BACKGROUND: output ${prefix}.vcf.gz would overwrite its input; give it a different meta.id"
    }
    """
    bcftools query \\
        -i 'HIGH_SR_BACKGROUND=1 && BOTHSIDES_SUPPORT=0 && AF<${max_af} && (SVTYPE=="INS" || ((SVTYPE=="DEL" || SVTYPE=="DUP") && SVLEN<${max_svlen} && SVLEN>-${max_svlen}))' \\
        -f '%CHROM\\t%POS\\t%END\\t%ID\\n' ${vcf} \\
        | awk -F '\\t' -v OFS='\\t' -v pad=${pad} '{
            s = \$2 - 1 - pad; if (s < 0) s = 0
            e = (\$3 > \$2 ? \$3 : \$2) + pad
            print \$1, s, e, \$1 ":" \$2 ":" \$4
        }' > candidates.bed
    bedtools intersect -u -a candidates.bed -b ${simple_repeats} | cut -f 4 | sort -u > flagged.txt
    echo "FILTER_TR_SR_BACKGROUND: \$(wc -l < candidates.bed) candidate sites, \$(wc -l < flagged.txt) in simple repeats" >&2

    bcftools view --no-version ${vcf} \\
        | awk -F '\\t' -v OFS='\\t' -v flagged=flagged.txt '
            BEGIN { while ((getline k < flagged) > 0) f[k] = 1 }
            /^#CHROM/ {
                print "##FILTER=<ID=TR_SR_BACKGROUND,Description=\\"HIGH_SR_BACKGROUND without BOTHSIDES_SUPPORT, in a simple repeat, AF < ${max_af} (INS, or DEL/DUP < ${max_svlen} bp)\\">"
                print; next
            }
            /^#/ { print; next }
            (\$1 ":" \$2 ":" \$3) in f { \$7 = (\$7 == "PASS" || \$7 == ".") ? "TR_SR_BACKGROUND" : \$7 ";TR_SR_BACKGROUND" }
            { print }
        ' | bgzip -c > ${prefix}.vcf.gz
    tabix -p vcf ${prefix}.vcf.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
