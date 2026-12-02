//
// Genotype filtering for one contig, as wdl/FilterGenotypes.wdl's FilterVcf
// then SanitizeHeader: apply_sl_filter.py sets genotypes with SL below the
// cutoff table's value (by SVTYPE and size) to no-call and FILTERs sites
// whose no-call rate exceeds ncr_threshold; sites left with no carriers
// are dropped (multiallelic CNVs kept); then upstream's header cleanup.
// AC/AN/AF here are bcftools' (needed for the AC > 0 test); the final
// sex-aware values come from COMPUTE_AFS afterwards.
//
process FILTER_GENOTYPES_VCF {
    tag "$meta.id"
    label 'process_single'

    container 'us.gcr.io/broad-dsde-methods/gatk-sv/sv-pipeline:2026-06-02-v1.1-24f0fd08'

    input:
    tuple val(meta), path(vcf), path(vcf_index)
    path(ploidy_table)
    path(sl_cutoff_table)
    val(ncr_threshold)

    output:
    tuple val(meta), path("${task.ext.prefix ?: meta.id}.vcf.gz"), path("${task.ext.prefix ?: meta.id}.vcf.gz.tbi"), emit: vcf

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    // Upstream's header_drop_fields default (concordance and benchmarking
    // annotations the filtered VCF no longer needs).
    def drop_fields = [
        'FILTER/LOW_QUALITY', 'FORMAT/TRUTH_CN_EQUAL', 'FORMAT/GT_FILTER', 'FORMAT/CONC_ST',
        'INFO/STATUS', 'INFO/TRUTH_AC', 'INFO/TRUTH_AN', 'INFO/TRUTH_AF', 'INFO/TRUTH_VID',
        'INFO/CNV_CONCORDANCE', 'INFO/GENOTYPE_CONCORDANCE', 'INFO/HET_PPV', 'INFO/HET_SENSITIVITY',
        'INFO/HOMVAR_PPV', 'INFO/HOMVAR_SENSITIVITY', 'INFO/MINSL', 'INFO/NON_REF_GENOTYPE_CONCORDANCE',
        'INFO/SL_MAX', 'INFO/SL_MEAN', 'INFO/VAR_PPV', 'INFO/VAR_SENSITIVITY', 'INFO/VAR_SPECIFICITY'
    ].join(',')
    """
    # --- FilterVcf ---
    python /opt/sv-pipeline/scripts/apply_sl_filter.py \\
        --vcf ${vcf} \\
        --out sl_filtered.vcf.gz \\
        --ploidy-table ${ploidy_table} \\
        --ncr-threshold ${ncr_threshold} \\
        --sl-cutoff-table ${sl_cutoff_table}
    bcftools +fill-tags sl_filtered.vcf.gz -- -t AC,AN,AF \\
        | bcftools view --no-update -i 'SVTYPE=="CNV" || AC>0' -Oz -o filtered.vcf.gz

    # --- SanitizeHeader ---
    bcftools view --no-version -h filtered.vcf.gz > header.vcf
    grep -v -e '^##bcftools' -e '^##source=depth' -e '^##source=cleanvcf' -e '^##ALT=<ID=UNR' header.vcf \\
        | sed 's/Split read genotype quality/Split-read genotype quality/g' \\
        | sed 's/##ALT=<ID=BND,Description="Translocation">/##ALT=<ID=BND,Description="Breakend">/g' \\
        > newheader.vcf
    bcftools reheader -h newheader.vcf filtered.vcf.gz \\
        | bcftools annotate -x ${drop_fields} --no-version -Oz -o ${prefix}.vcf.gz
    tabix -p vcf ${prefix}.vcf.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    """
}
