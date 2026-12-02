#!/usr/bin/env bash
#
# Trio error rates by genomic context: joins qc_genotyped_vcf.sh's
# site_trio.tsv with BED tracks (e.g. the GQ recalibrator's UCSC tracks:
# simple repeats, segdups, RepeatMasker, Umap mappability) and pools the
# per-site trio counts by SVTYPE, size and whether the site overlaps each
# track. A site's interval is [pos - pad, max(end, pos) + pad], so a
# breakpoint or insertion point within pad bp of a track counts as in it.
# Note: the Umap tracks list mappable regions, so "in" means mappable.
#
# Usage:
#   scripts/site_context.sh <site_trio.tsv> <outdir> <name>=<track.bed[.gz]> [<name>=<track> ...]
#   (pad: SITE_CONTEXT_PAD, default 50)
#
# Writes <outdir>/site_context.tsv (one column per track, in/out) and
# <outdir>/context_summary.tsv (pooled counts). Needs bedtools and awk,
# e.g. the sv-pipeline image.
#
set -euo pipefail

if [[ $# -lt 3 ]]; then
    sed -n '/^# Usage:/,/^#   (pad/p' "$0" >&2
    exit 1
fi

sites=$1
out=$2
shift 2
pad=${SITE_CONTEXT_PAD:-50}
mkdir -p "$out"

# Sites as BED, keyed by row number (IDs needn't be unique).
awk -F '\t' -v OFS='\t' -v pad="$pad" 'NR > 1 {
    s = $2 - 1 - pad; if (s < 0) s = 0
    e = ($3 > $2 ? $3 : $2) + pad
    print $1, s, e, NR
}' "$sites" | sort -k1,1 -k2,2n > "$out/sites.bed"

names=()
for spec in "$@"; do
    name=${spec%%=*}
    track=${spec#*=}
    names+=("$name")
    bedtools intersect -u -a "$out/sites.bed" -b "$track" | cut -f 4 | sort -u > "$out/in.$name.txt"
done

# One in/out column per track, appended to the site table.
awk -F '\t' -v OFS='\t' -v names="${names[*]}" -v dir="$out" '
    BEGIN {
        nn = split(names, nm, " ")
        for (j = 1; j <= nn; j++) while ((getline r < (dir "/in." nm[j] ".txt")) > 0) inside[j, r] = 1
    }
    NR == 1 { for (j = 1; j <= nn; j++) $0 = $0 OFS nm[j]; print; next }
    { for (j = 1; j <= nn; j++) $0 = $0 OFS (((j, NR) in inside) ? "in" : "out"); print }
' "$sites" > "$out/site_context.tsv"

# Pooled counts by track, SVTYPE, size and in/out. Columns from
# site_trio.tsv: 5 svtype, 6 svlen, 12 informative, 13 inconsistent,
# 14 de_novo, 16 het_parent, 17 transmitted; tracks from 18.
awk -F '\t' -v OFS='\t' '
    function sizebin(l) {
        if (l == ".") return "no_svlen"
        if (l < 0) l = -l
        return l < 100 ? "<100" : l < 500 ? "100-500" : l < 1000 ? "500-1k" : l < 5000 ? "1k-5k" : \
               l < 50000 ? "5k-50k" : ">=50k"
    }
    function pct(a, b) { return b ? sprintf("%.1f", 100 * a / b) : "." }
    NR == 1 { for (j = 18; j <= NF; j++) tr[j] = $j; last = NF; next }
    {
        for (j = 18; j <= last; j++)
            for (sz = 0; sz < 2; sz++) {
                key = tr[j] SUBSEP $5 SUBSEP (sz ? sizebin($6) : "all") SUBSEP $j
                if (!(key in seen)) { seen[key] = 1; order[++nk] = key }
                n[key, "sites"]++; n[key, "inf"] += $12; n[key, "inc"] += $13; n[key, "dn"] += $14
                n[key, "hp"] += $16; n[key, "tr"] += $17
            }
    }
    END {
        print "track", "svtype", "size", "context", "sites", "informative", "inconsistent", "pct_inconsistent",
              "de_novo", "pct_de_novo", "het_parent", "transmitted", "pct_transmitted"
        for (i = 1; i <= nk; i++) {
            key = order[i]; split(key, kp, SUBSEP)
            print kp[1], kp[2], kp[3], kp[4], n[key, "sites"], n[key, "inf"], n[key, "inc"], pct(n[key, "inc"], n[key, "inf"]),
                  n[key, "dn"], pct(n[key, "dn"], n[key, "inf"]), n[key, "hp"], n[key, "tr"], pct(n[key, "tr"], n[key, "hp"])
        }
    }
' "$out/site_context.tsv" | { read -r h; echo "$h"; sort -t $'\t' -k1,1 -k2,2 -k3,3 -k4,4; } > "$out/context_summary.tsv"

rm -f "$out"/in.*.txt "$out/sites.bed"
echo "Wrote $out/site_context.tsv and $out/context_summary.tsv" >&2
