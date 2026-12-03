#!/usr/bin/env python3
"""
De novo SV calls for complete trios, after upstream's src/denovo/denovo_svs.py.

Candidates are child carriers whose parents are both called hom-ref, at PASS
autosomal sites in the final VCF. Each candidate gets the first check it fails
(or PASS), in upstream's order, restricted to what this pipeline has (no gnomAD
AF, no depth caller, no genomic-disorder list, no bincov check):

  AF                    INFO/AF > --max-af (a common variant isn't de novo)
  same_cn_as_parents    DEL/DUP > --large-cnv bp whose RD_CN equals a parent's
  not_in_child_raw      DEL/DUP/INS/INV with no matching raw call in the child
  in_parent_raw         DEL/DUP/INS/INV with a matching raw call in a parent
  small_cnv_sr_only     DEL/DUP < --small-cnv bp, SR (or RD,SR) evidence only,
                        no BOTHSIDES_SUPPORT
  del_rdcn2_pe_only     DEL with child RD_CN 2 or 3 and PE evidence only
  bad_gq_in_parents     a parent's GQ, PE_GQ or SR_GQ <= --gq-min
  ins_sr_background     Manta-only SR-only INS with child GQ 0 or
                        HIGH_SR_BACKGROUND
  duplicate_cpx         CPX with the same start, end and child as an earlier one
  recurrent             the same site passes in children of more than one family
                        (independent de novos at the same breakpoints don't
                        happen outside genomic-disorder hotspots)
  shared_by_siblings    the same site passes in more than one child of a family
                        (more likely a missed parental call than two events)

PASS calls also get a confidence: low for Manta-only, SR-only INS without
BOTHSIDES_SUPPORT (split reads at one breakpoint only), high otherwise.

Raw calls are the per-caller cohort VCFs from before genotyping (here stage-1
clustering; upstream: ClusterBatch). A raw call matches if it has a compatible
type (DUP and INS match each other: Manta reports many tandem duplications as
insertions) and, for DEL/DUP/INV, reciprocal overlap >= --raw-overlap, or, for
INS (or DUP vs INS), start within --ins-window bp. CPX and CTX skip the raw
checks, as upstream; INV is checked too (upstream skips it), since the raw
Manta calls here have their inversions converted.

Writes <prefix>.candidates.tsv (every candidate with its result),
<prefix>.denovo.tsv (PASS only) and <prefix>.summary.txt.
"""

import argparse
import bisect
import collections
import statistics
import subprocess
import sys

DROP = {'BND', 'CNV'}
RAW_TYPES = {'DEL', 'DUP', 'INS', 'INV'}
COMPATIBLE = {'DEL': {'DEL'}, 'DUP': {'DUP', 'INS'}, 'INS': {'INS', 'DUP'}, 'INV': {'INV'}}


def is_autosome(chrom):
    c = chrom[3:] if chrom.startswith('chr') else chrom
    return c.isdigit()


def run(cmd):
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for line in p.stdout:
        yield line.rstrip('\n').split('\t')
    if p.wait() != 0:
        sys.exit(f'command failed: {" ".join(cmd)}')


def header_ids(vcf):
    hdr = subprocess.run(['bcftools', 'view', '-h', vcf], check=True, capture_output=True, text=True).stdout
    ids = set()
    for line in hdr.splitlines():
        for kind in ('INFO', 'FORMAT'):
            if line.startswith(f'##{kind}=<ID='):
                ids.add((kind, line.split('ID=', 1)[1].split(',', 1)[0]))
    return ids


def samples_of(vcf):
    return subprocess.run(['bcftools', 'query', '-l', vcf], check=True, capture_output=True, text=True).stdout.split()


def carrier(gt):
    return any(a not in ('0', '.') for a in gt.replace('|', '/').split('/'))


def homref(gt):
    alleles = gt.replace('|', '/').split('/')
    return all(a == '0' for a in alleles)


def num(x):
    try:
        return float(x)
    except ValueError:
        return None


def read_trios(ped, present):
    trios = []
    with open(ped) as f:
        for line in f:
            if not line.strip() or line.startswith('#'):
                continue
            fam, ind, dad, mom = line.split()[:4]
            if ind in present and dad in present and mom in present:
                trios.append((ind, dad, mom, fam))
    return trios


class RawCalls:
    """Raw carrier calls by (sample, chrom, svtype), sorted by start."""

    def __init__(self):
        self.calls = collections.defaultdict(list)
        self.max_len = collections.defaultdict(int)

    def add(self, sample, chrom, svtype, start, end):
        key = (sample, chrom, svtype)
        self.calls[key].append((start, end))
        self.max_len[key] = max(self.max_len[key], end - start)

    def finish(self):
        for v in self.calls.values():
            v.sort()

    def match(self, sample, chrom, svtype, start, end, overlap, window):
        for t in COMPATIBLE[svtype]:
            key = (sample, chrom, t)
            calls = self.calls.get(key)
            if not calls:
                continue
            point = svtype == 'INS' or t == 'INS'
            lo = start - (window if point else self.max_len[key])
            i = bisect.bisect_left(calls, (lo, -1))
            while i < len(calls) and calls[i][0] <= (start + window if point else end):
                s, e = calls[i]
                i += 1
                if point:
                    if abs(s - start) < window:
                        return True
                else:
                    ov = min(e, end) - max(s, start)
                    if ov > 0 and ov >= overlap * (e - s) and ov >= overlap * (end - start):
                        return True
        return False


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--vcf', required=True, help='final cohort VCF')
    ap.add_argument('--raw', nargs='+', required=True, help='raw per-caller cohort VCFs')
    ap.add_argument('--ped', required=True)
    ap.add_argument('--prefix', required=True)
    ap.add_argument('--max-af', type=float, default=0.05)
    ap.add_argument('--large-cnv', type=int, default=5000)
    ap.add_argument('--small-cnv', type=int, default=1000)
    ap.add_argument('--raw-overlap', type=float, default=0.5)
    ap.add_argument('--ins-window', type=int, default=100)
    ap.add_argument('--gq-min', type=float, default=0)
    a = ap.parse_args()

    vcf_samples = set(samples_of(a.vcf))
    trios = read_trios(a.ped, vcf_samples)
    if not trios:
        sys.exit('no complete trios in the VCF')
    members = sorted({s for t in trios for s in t[:3]})

    # --- Final VCF: candidates ---
    ids = header_ids(a.vcf)

    def info(k):
        return f'%INFO/{k}' if ('INFO', k) in ids else '.'

    def fmt(k):
        return f'%{k}' if ('FORMAT', k) in ids else '.'

    fields = ['%CHROM', '%POS', info('END'), '%ID', '%FILTER', info('SVTYPE'), info('SVLEN'), info('AF'),
              info('ALGORITHMS'), info('EVIDENCE'), info('BOTHSIDES_SUPPORT'), info('HIGH_SR_BACKGROUND')]
    per_sample = ':'.join(fmt(k) for k in ('GT', 'GQ', 'RD_CN', 'PE_GQ', 'SR_GQ'))
    q = '\t'.join(fields) + f'[\t{per_sample}]\n'
    col = {s: 12 + i for i, s in enumerate(members)}
    cands = []
    for r in run(['bcftools', 'query', '-s', ','.join(members), '-f', q, a.vcf]):
        chrom, pos, end, vid, filt, svtype, svlen = r[:7]
        if filt not in ('PASS', '.') or svtype in DROP or not is_autosome(chrom):
            continue
        g = {s: r[col[s]].split(':') for s in members}
        for child, dad, mom, fam in trios:
            c, f, m = g[child], g[dad], g[mom]
            if not (carrier(c[0]) and homref(f[0]) and homref(m[0])):
                continue
            pos_i = int(pos)
            end_i = int(end) if end != '.' else pos_i
            cands.append({
                'chrom': chrom, 'pos': pos_i, 'end': max(end_i, pos_i), 'id': vid, 'svtype': svtype,
                'svlen': abs(int(svlen)) if svlen not in ('.', '') else 0, 'af': num(r[7].split(',')[0]),
                'algorithms': r[8], 'evidence': r[9], 'bothsides': r[10] == '1', 'high_sr_bg': r[11] == '1',
                'child': child, 'father': dad, 'mother': mom, 'family': fam, 'child_fmt': c, 'father_fmt': f, 'mother_fmt': m,
            })

    # --- Raw calls of trio members, near candidates only ---
    need = {(c['chrom'], c['svtype']) for c in cands if c['svtype'] in RAW_TYPES}
    need_chroms = {ch for ch, _ in need}
    raw = RawCalls()
    for path in a.raw:
        rids = header_ids(path)
        rs = [s for s in samples_of(path) if s in set(members)]
        if not rs:
            continue
        rq = '%CHROM\t%POS\t' + ('%INFO/END' if ('INFO', 'END') in rids else '%POS') + '\t%INFO/SVTYPE[\t%GT]\n'
        for r in run(['bcftools', 'query', '-s', ','.join(rs), '-f', rq, path]):
            chrom, pos, end, svtype = r[:4]
            if chrom not in need_chroms or svtype not in RAW_TYPES:
                continue
            p, e = int(pos), int(end) if end != '.' else int(pos)
            for s, gt in zip(rs, r[4:]):
                if carrier(gt):
                    raw.add(s, chrom, svtype, p, max(e, p))
    raw.finish()

    # --- Checks, first failure wins ---
    def check(c):
        t, L = c['svtype'], c['svlen']
        cf, ff, mf = c['child_fmt'], c['father_fmt'], c['mother_fmt']
        if c['af'] is not None and c['af'] > a.max_af:
            return 'AF'
        if t in ('DEL', 'DUP') and L > a.large_cnv:
            rd = cf[2]
            if rd != '.' and rd in (ff[2], mf[2]):
                return 'same_cn_as_parents'
        if t in RAW_TYPES:
            span = (c['chrom'], t, c['pos'], c['end'], a.raw_overlap, a.ins_window)
            if not raw.match(c['child'], *span):
                return 'not_in_child_raw'
            if raw.match(c['father'], *span) or raw.match(c['mother'], *span):
                return 'in_parent_raw'
        if t in ('DEL', 'DUP') and L < a.small_cnv and c['evidence'] in ('SR', 'RD,SR') and not c['bothsides']:
            return 'small_cnv_sr_only'
        if t == 'DEL' and cf[2] in ('2', '3') and c['evidence'] == 'PE':
            return 'del_rdcn2_pe_only'
        pq = [num(x) for p in (ff, mf) for x in (p[1], p[3], p[4])]
        pq = [x for x in pq if x is not None]
        if pq and min(pq) <= a.gq_min:
            return 'bad_gq_in_parents'
        if t == 'INS' and c['algorithms'] == 'manta' and c['evidence'] == 'SR' and (cf[1] == '0' or c['high_sr_bg']):
            return 'ins_sr_background'
        return 'PASS'

    seen_cpx = set()
    for c in cands:
        c['result'] = check(c)
        if c['svtype'] == 'CPX' and c['result'] == 'PASS':
            k = (c['chrom'], c['pos'], c['end'], c['child'])
            if k in seen_cpx:
                c['result'] = 'duplicate_cpx'
            seen_cpx.add(k)

    site = lambda c: (c['chrom'], c['pos'], c['end'], c['id'])
    fams = collections.defaultdict(set)
    kids = collections.Counter()
    for c in cands:
        if c['result'] == 'PASS':
            fams[site(c)].add(c['family'])
            kids[site(c)] += 1
    for c in cands:
        if c['result'] == 'PASS':
            if len(fams[site(c)]) > 1:
                c['result'] = 'recurrent'
            elif kids[site(c)] > 1:
                c['result'] = 'shared_by_siblings'
    for c in cands:
        low = (c['svtype'] == 'INS' and c['algorithms'] == 'manta' and c['evidence'] == 'SR' and not c['bothsides'])
        c['confidence'] = ('low' if low else 'high') if c['result'] == 'PASS' else '.'

    # --- Output ---
    cols = ['chrom', 'pos', 'end', 'id', 'svtype', 'svlen', 'af', 'algorithms', 'evidence', 'flags',
            'child', 'father', 'mother', 'child_gt', 'child_gq', 'child_rd_cn', 'father_rd_cn', 'mother_rd_cn', 'result', 'confidence']

    def row(c):
        fl = ','.join(n for n, v in (('BOTHSIDES', c['bothsides']), ('HIGH_SR_BG', c['high_sr_bg'])) if v) or '.'
        af = '.' if c['af'] is None else f"{c['af']:.4g}"
        return [c['chrom'], c['pos'], c['end'], c['id'], c['svtype'], c['svlen'], af, c['algorithms'], c['evidence'],
                fl, c['child'], c['father'], c['mother'], c['child_fmt'][0], c['child_fmt'][1], c['child_fmt'][2],
                c['father_fmt'][2], c['mother_fmt'][2], c['result'], c['confidence']]

    with open(f'{a.prefix}.candidates.tsv', 'w') as all_f, open(f'{a.prefix}.denovo.tsv', 'w') as dn_f:
        for f in (all_f, dn_f):
            print('\t'.join(cols), file=f)
        for c in cands:
            line = '\t'.join(map(str, row(c)))
            print(line, file=all_f)
            if c['result'] == 'PASS':
                print(line, file=dn_f)

    reasons = ['AF', 'same_cn_as_parents', 'not_in_child_raw', 'in_parent_raw', 'small_cnv_sr_only',
               'del_rdcn2_pe_only', 'bad_gq_in_parents', 'ins_sr_background', 'duplicate_cpx', 'recurrent',
               'shared_by_siblings', 'PASS']
    types = sorted({c['svtype'] for c in cands})
    tally = collections.Counter((c['svtype'], c['result']) for c in cands)
    per_child = collections.Counter(c['child'] for c in cands if c['result'] == 'PASS')
    per_child_high = collections.Counter(c['child'] for c in cands if c['confidence'] == 'high')
    counts = [per_child.get(t[0], 0) for t in trios]
    counts_high = [per_child_high.get(t[0], 0) for t in trios]
    with open(f'{a.prefix}.summary.txt', 'w') as out:
        print(f'De novo SVs: {len(trios)} complete trios, {len(cands)} candidates '
              f'(child carrier, both parents hom-ref, PASS autosomal sites)\n', file=out)
        print('== Candidates by result (first failed check) and SVTYPE', file=out)
        print('\t'.join(['result'] + types + ['total']), file=out)
        for rsn in reasons:
            n = [tally[(t, rsn)] for t in types]
            print('\t'.join([rsn] + list(map(str, n)) + [str(sum(n))]), file=out)
        print('\n== PASS by confidence and SVTYPE', file=out)
        print('\t'.join(['confidence'] + types + ['total']), file=out)
        for conf in ('high', 'low'):
            n = [sum(1 for c in cands if c['svtype'] == t and c['confidence'] == conf) for t in types]
            print('\t'.join([conf] + list(map(str, n)) + [str(sum(n))]), file=out)
        print('\n== PASS de novos per child', file=out)
        print('stat\thigh\tall', file=out)
        for name, fn in (('total', sum), ('mean', lambda x: f'{statistics.mean(x):.2f}'), ('median', statistics.median),
                         ('max', max), ('children_with_none', lambda x: sum(1 for v in x if v == 0))):
            print(f'{name}\t{fn(counts_high)}\t{fn(counts)}', file=out)
        print('\nchild\thigh\tall', file=out)
        for t in sorted(trios, key=lambda t: (-per_child_high.get(t[0], 0), -per_child.get(t[0], 0), t[0])):
            print(f'{t[0]}\t{per_child_high.get(t[0], 0)}\t{per_child.get(t[0], 0)}', file=out)


if __name__ == '__main__':
    main()
