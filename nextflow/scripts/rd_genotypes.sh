#!/usr/bin/env bash
#
# Zygosity diagnostic: are the called GTs or the read-depth copy numbers
# (FORMAT/RD_CN) more Mendelian-consistent? Takes PASS (or '.') autosomal
# DELs in a size range from a GATK-format cohort VCF and writes two VCFs
# over the same sites and samples:
#   <outdir>/gt.vcf.gz  the called GTs, unchanged
#   <outdir>/rd.vcf.gz  GTs set from RD_CN (2 -> 0/0, 1 -> 0/1, 0 -> 1/1,
#                       anything else -> ./.)
#   <outdir>/hybrid.vcf.gz  carrier status from the GT, zygosity from RD_CN:
#                       a called carrier (0/1, 1/1) with RD_CN 1 becomes
#                       0/1 and with RD_CN 0 becomes 1/1; every other GT is
#                       unchanged (no carriers are added from depth)
# FORMAT/SL is dropped from all three, so the QC script skips its SL sweep.
# Run scripts/qc_genotyped_vcf.sh on each and compare the trio metrics.
#
# Usage:
#   scripts/rd_genotypes.sh <vcf> <outdir> [min_svlen] [max_svlen]
#
# Needs bcftools, bgzip, tabix and awk, e.g. the pipeline's bcftools image.
#
set -euo pipefail

if [[ $# -lt 2 ]]; then
    sed -n '/^# Usage:/,/^#   scripts/p' "$0" >&2
    exit 1
fi

vcf=$1
out=$2
min_len=${3:-1000}
max_len=${4:-10000}
mkdir -p "$out"

bcftools view --no-version -f PASS,. -t ^chrX,chrY,X,Y \
    -i "INFO/SVTYPE=\"DEL\" && INFO/SVLEN>=${min_len} && INFO/SVLEN<${max_len}" "$vcf" -Ou \
    | bcftools annotate --no-version -x FORMAT/SL -Oz -o "$out/gt.vcf.gz"
tabix -f -p vcf "$out/gt.vcf.gz"

# GT is always the first FORMAT field; RD_CN's position is read per record.
for mode in rd hybrid; do
    bcftools view --no-version "$out/gt.vcf.gz" \
        | awk -F '\t' -v OFS='\t' -v mode="$mode" '
            /^#/ { print; next }
            {
                n = split($9, f, ":"); r = 0
                for (i = 1; i <= n; i++) if (f[i] == "RD_CN") r = i
                if (r) {
                    for (s = 10; s <= NF; s++) {
                        split($s, v, ":"); rd = v[r]; gt = v[1]
                        if (mode == "rd")
                            g = rd == "2" ? "0/0" : rd == "1" ? "0/1" : rd == "0" ? "1/1" : "./."
                        else if ((gt == "0/1" || gt == "1/1") && (rd == "0" || rd == "1"))
                            g = rd == "1" ? "0/1" : "1/1"
                        else
                            g = gt
                        sub(/^[^:]*/, g, $s)
                    }
                }
                print
            }
        ' | bgzip -c > "$out/$mode.vcf.gz"
    tabix -f -p vcf "$out/$mode.vcf.gz"
done

echo "$(bcftools view -H "$out/gt.vcf.gz" | wc -l | tr -d ' ') DEL sites (${min_len} <= SVLEN < ${max_len}) in $out/{gt,rd,hybrid}.vcf.gz" >&2
