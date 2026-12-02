//
// Zygosity of mid-size deletions from read depth (not in GATK-SV). For
// DELs with min_svlen <= SVLEN < max_svlen, a called carrier (0/1 or 1/1)
// whose depth copy number is 1 becomes 0/1 and whose copy number is 0
// becomes 1/1; carrier status is never changed, so no calls are added or
// removed. Only genotypes with expected copy number 2 (FORMAT/ECN), so
// male chrX/chrY are left alone. INFO/RD_ZYGOSITY_REVISED counts the
// genotypes changed per record.
//
// Why: on this cohort, at 1-5 kb, genotypes from RD_CN were far more
// Mendelian-consistent than the called GTs (3.4% vs 13.6% inconsistent),
// and this hybrid halved inconsistency with no change in de novo rate
// (README: "Zygosity, not false calls, is most of what remains"). From
// 5 kb up, GenotypeSVs already follows depth.
//
process REVISE_DEL_ZYGOSITY {
    tag "$meta.id"
    label 'process_single'

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/0b/0b4d52ca9a56d07be3f78a12af654e5116f5112908dba277e6796fd9dfb83fe5/data' :
        'community.wave.seqera.io/library/bcftools_htslib:1.23.1--9f08ec665533d64a' }"

    input:
    tuple val(meta), path(vcf), path(vcf_index)
    val(min_svlen)
    val(max_svlen)

    output:
    tuple val(meta), path("${task.ext.prefix ?: meta.id}.vcf.gz"), path("${task.ext.prefix ?: meta.id}.vcf.gz.tbi"), emit: vcf

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    if ("${prefix}.vcf.gz" == vcf.name) {
        error "REVISE_DEL_ZYGOSITY: output ${prefix}.vcf.gz would overwrite its input; give it a different meta.id"
    }
    """
    bcftools view --no-version ${vcf} \\
        | awk -F '\\t' -v OFS='\\t' -v lo=${min_svlen} -v hi=${max_svlen} '
            /^#CHROM/ {
                print "##INFO=<ID=RD_ZYGOSITY_REVISED,Number=1,Type=Integer,Description=\\"Genotypes whose zygosity was set from RD_CN (DEL, " lo " <= SVLEN < " hi ", ECN 2)\\">"
                print; next
            }
            /^#/ { print; next }
            {
                if (\$8 !~ /(^|;)SVTYPE=DEL(;|\$)/) { print; next }
                len = ""; n = split(\$8, info, ";")
                for (i = 1; i <= n; i++) if (info[i] ~ /^SVLEN=/) len = substr(info[i], 7) + 0
                if (len < 0) len = -len
                if (len == "" || len < lo || len >= hi) { print; next }
                nf = split(\$9, f, ":"); r = 0; e = 0
                for (i = 1; i <= nf; i++) { if (f[i] == "RD_CN") r = i; if (f[i] == "ECN") e = i }
                if (!r || !e) { print; next }
                revised = 0
                for (s = 10; s <= NF; s++) {
                    split(\$s, v, ":"); gt = v[1]; rd = v[r]
                    if (v[e] != "2" || !(gt == "0/1" || gt == "1/1") || !(rd == "0" || rd == "1")) continue
                    g = rd == "1" ? "0/1" : "1/1"
                    if (g != gt) { sub(/^[^:]*/, g, \$s); revised++ }
                }
                if (revised) \$8 = \$8 ";RD_ZYGOSITY_REVISED=" revised
                print
            }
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
