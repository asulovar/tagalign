#!/usr/bin/env python3
"""Score a phased VCF against a phased truth VCF, one chromosome.
usage: score_phasing.py truth.vcf.gz phased.vcf[.gz] chrom  -> one JSON line
A heterozygous call is scored if the truth has the same two alleles, phased.
Inside each phase set, calls are walked in order: one change of orientation
against the truth is a switch; two changes in a row (one call turned round)
are a flip."""
import sys, gzip, json
from collections import defaultdict
def op(f): return gzip.open(f, 'rt') if open(f, 'rb').read(2) == b'\x1f\x8b' else open(f)
def norm(p, r, a):
    while r and a and r[-1] == a[-1]: r, a = r[:-1], a[:-1]
    i = 0
    while i < len(r) and i < len(a) and r[i] == a[i]: i += 1
    return p + i, r[i:], a[i:]
def haps(c):
    x = c[9].split(':')[0].replace('/', '|').split('|')
    if len(x) != 2 or '.' in x: return None
    alts = c[4].split(',')
    h = [None if i == '0' else norm(int(c[1]), c[3], alts[int(i) - 1]) for i in x]
    return h if h[0] != h[1] else None
truth_f, call_f, chrom = sys.argv[1:4]
T = {}
for l in op(truth_f):
    if l.startswith(chrom + '\t'):
        c = l.rstrip().split('\t')
        if '|' in c[9].split(':')[0]:
            h = haps(c)
            if h: T[frozenset(h)] = h
n_het = n_phased = 0; blocks = defaultdict(list); span = defaultdict(lambda: [10**12, 0]); all_het = all_phased = 0
for l in op(call_f):
    if not l.startswith(chrom + '\t'): continue
    c = l.rstrip().split('\t'); h = haps(c)
    if not h or c[6] not in ('PASS', '.'): continue
    k = dict(zip(c[8].split(':'), c[9].split(':'))); ph = '|' in k['GT'] and 'PS' in k
    all_het += 1; all_phased += ph
    if ph:
        s = span[k['PS']]; s[0] = min(s[0], int(c[1])); s[1] = max(s[1], int(c[1]))
    t = T.get(frozenset(h))
    if not t: continue
    n_het += 1
    if ph: n_phased += 1; blocks[k['PS']].append((h == t, int(c[1])))
pairs = sw = fl = 0; errs = []
for v in blocks.values():
    e = [v[j][0] != v[j - 1][0] for j in range(1, len(v))]; pairs += len(e); j = 0
    while j < len(e):
        if e[j]:
            if j + 1 < len(e) and e[j + 1]: fl += 1; errs.append((v[j + 1][1], 'flip')); j += 2; continue
            sw += 1; errs.append((v[j + 1][1], 'switch'))
        j += 1
lens = sorted((b - a + 1 for a, b in span.values()), reverse=True); tot = sum(lens); acc = 0; n50 = 0
for x in lens:
    acc += x
    if 2 * acc >= tot: n50 = x; break
print(json.dumps(dict(het_calls=all_het, phased=all_phased, scored_het=n_het, scored_phased=n_phased, phase_sets=len(span),
                      n50=n50, pairs=pairs, switches=sw, flips=fl, errors=errs)))
