#!/usr/bin/env python3
"""pms_search.py CALLS_DIR BAM_TEMPLATE REGIONS.bed OUT.pkl.gz REFERENCE.fa [procs]

Genome-wide search of CEPH 1463 trios for parental alleles that segregate on one inherited haplotype
(SNVs, indels, tandem repeats, structural variants carried inside one alignment). Rules: RULES_TAGALIGN.md, sections C and E.
Inputs: small and structural variant calls of each person (CALLS_DIR/<person>.<chromosome>.pkl from load_calls.py) and alignments.
Every testable site is read; nothing is nominated by the callers' allele shares. Raw counts are saved; the thresholds that can
only tighten a result are applied by merge_pms2.py.
Second version (after the first result): a base within 5 bp of an insertion or deletion of the same read is not used for SNVs,
as in the St. Louis search (gw.py); length differences are also measured over a wide interval; strand and base quality are saved.
"""
import sys, os, gzip, pickle, collections, time, traceback
import numpy as np, pysam
from multiprocessing import Pool

TRIOS = {"NA12878": ("NA12891", "NA12892"), "NA12879": ("NA12877", "NA12878"), "NA12886": ("NA12877", "NA12878")}
PEOPLE = ["NA12877", "NA12878", "NA12879", "NA12886", "NA12891", "NA12892"]
WIN, MARGIN, MAX_READS = 200000, 25000, 5000
MIN_MAPQ, MIN_BQ = 20, 20
MIN_FOR, MAX_AGAINST = 2, 1            # a read is placed on a haplotype by 2 or more SNVs, at most 1 against, the tested site left out
MINOR_READS, MINOR_SHARE = 4, 0.20     # both alleles on one haplotype
OTHER_READS, OTHER_PURE = 8, 0.95      # the other haplotype carries one allele
PAR_READS, PAR_PURE = 5, 0.90          # each parental homolog carries one allele
VOTE_DIST = 20000
code = np.full(256, 4, np.int8)
for _i, _b in enumerate("ACGT"): code[ord(_b)] = _i
C4 = {"A": 0, "C": 1, "G": 2, "T": 3}
P = {}; BAMT = None; REFFA = None; _H = {}; _F = {}

def bam(p):
    k = (os.getpid(), p)
    if k not in _H: _H[k] = pysam.AlignmentFile(BAMT.format(p=p), **({"index_filename": os.environ["BAI"].format(p=p)} if os.environ.get("BAI") else {}))
    return _H[k]
def ref(c):
    k = os.getpid()
    if k not in _F: _F[k] = pysam.FastaFile(REFFA)
    return _F[k]

def load_reads(p, c, a, b, U):
    """primary reads with MAPQ >= 20: (first, last, bases at U[i0:i1], i0, i1, indels, ref positions, bases)"""
    out = []
    for r in bam(p).fetch(c, max(0, a), b):
        if r.flag & 0xF04 or r.mapping_quality < MIN_MAPQ or r.query_sequence is None: continue
        q = code[np.frombuffer(r.query_sequence.encode(), np.uint8)]
        bq = r.query_qualities
        if bq is not None: q = np.where(np.asarray(bq) >= MIN_BQ, q, 4).astype(np.int8)
        rp = []; qp = []; x = r.reference_start; y = 0; ind = []
        for op, n in r.cigartuples:
            if op in (0, 7, 8): rp.append(np.arange(x, x + n, dtype=np.int32)); qp.append(np.arange(y, y + n, dtype=np.int32)); x += n; y += n
            elif op == 1: ind.append((x, n)); y += n
            elif op == 4: y += n
            elif op == 2: ind.append((x, -n)); x += n
            elif op == 3: x += n
        if not rp: continue
        rp = np.concatenate(rp); qi = np.concatenate(qp); qb = q[qi].copy()
        for pos, n in ind:
            l_, r_ = np.searchsorted(rp, [pos - 5, pos + max(0, -n) + 5]); qb[l_:r_] = 4
        i0, i1 = np.searchsorted(U, [rp[0], rp[-1] + 1])
        j = np.searchsorted(rp, U[i0:i1])
        ub = np.where(rp[np.minimum(j, len(rp) - 1)] == U[i0:i1], qb[np.minimum(j, len(rp) - 1)], 4).astype(np.int8)
        out.append((int(rp[0]), int(rp[-1]), ub, int(i0), int(i1), ind, rp, qb, bool(r.is_reverse), qi, bq))
        if len(out) > MAX_READS: raise RuntimeError("too deep")
    return out

def calls_in(p, c, a, b):
    if c not in P[p]: return [], []
    t, s = P[p][c]; i0, i1 = np.searchsorted(t[:, 0], [a + 1, b + 1])
    return t[i0:i1], s[i0:i1]

def snvs(p, c, a, b):
    """pos0 -> (ref, alt, gt, gq) of biallelic SNVs; and all positions covered by any record"""
    t, s = calls_in(p, c, a, b); d = {}; occ = set()
    for i in range(len(t)):
        q = int(t[i, 0]) - 1; occ.add(q)
        if t[i, 2] != 0: occ.update(range(q, min(int(t[i, 1]), q + 1000)))
        elif s[i][0] in C4 and s[i][1] in C4: d[q] = (C4[s[i][0]], C4[s[i][1]], int(t[i, 3]), int(t[i, 4]))
    return d, occ

def gt_at(T, p, pos, al):
    """0, 1, 2 for the alternate allele al at pos; None if not usable. No record of any kind = homozygous reference."""
    d, occ = T[p]; v = d.get(pos)
    if v is None: return 0 if pos not in occ else None
    return v[2] if v[3] >= 20 and v[1] == al and v[2] in (1, 2) else None

def link_phase(reads, het, U):
    """phase a person's own heterozygous SNVs by reads. het: sorted list of (index in U, ref, alt).
    Returns arrays h0, h1 (allele per homolog, -1 none) and block number per site. Blocks are cut where fewer than 5 reads
    link neighbours or fewer than 90% of them agree."""
    n = len(U); h0 = np.full(n, -1, np.int8); h1 = np.full(n, -1, np.int8); blk = np.full(n, -1, np.int32)
    if not het: return h0, h1, blk
    pos = {i: k for k, (i, _, _) in enumerate(het)}
    st = []
    for r in reads:
        L = []
        for i in range(r[3], r[4]):
            k = pos.get(i)
            if k is None: continue
            b = r[2][i - r[3]]
            if b == het[k][1]: L.append((k, 0))
            elif b == het[k][2]: L.append((k, 1))
        st.append(L)
    link = np.zeros((len(het), 3, 2), np.int32)       # with the next 1 to 3 sites: same, different
    for L in st:
        for x in range(len(L)):
            for y in range(x + 1, min(x + 4, len(L))):
                d = L[y][0] - L[x][0]
                if d <= 3: link[L[x][0], d - 1, int(L[x][1] != L[y][1])] += 1
    ph = [0] * len(het); bl = [0] * len(het); cur = 0; ok_site = [True] * len(het)
    for k in range(1, len(het)):
        got = None
        for d in (1, 2, 3):
            j = k - d
            if j < 0 or not ok_site[j]: continue
            s, t = link[j, d - 1]
            if s + t >= 5 and max(s, t) >= 0.9 * (s + t): got = (j, 0 if s > t else 1); break
        if got is None: cur += 1; ph[k] = 0; bl[k] = cur
        else: ph[k] = ph[got[0]] ^ got[1]; bl[k] = bl[got[0]]
    for k, (i, rf, al) in enumerate(het):
        h0[i], h1[i] = (rf, al) if ph[k] == 0 else (al, rf); blk[i] = bl[k]
    return h0, h1, blk

def votes(r, h0, h1, pos=None, U=None):
    """votes of a read for homolog 0 and 1, and the same as arrays"""
    ub = r[2]; a = h0[r[3]:r[4]]; b = h1[r[3]:r[4]]
    f = (ub == a) & (ub < 4) & (a >= 0); g = (ub == b) & (ub < 4) & (b >= 0)
    if pos is not None:
        near = np.abs(U[r[3]:r[4]] - pos) <= VOTE_DIST; f = f & near; g = g & near
    return f, g

def place(nf, ng): return 0 if nf >= MIN_FOR and ng <= MAX_AGAINST else 1 if ng >= MIN_FOR and nf <= MAX_AGAINST else 2

def tract(seq, s, e):
    """tandem-repeat tract of the reference around [s,e): start, end, period (0 = none). As in the St. Louis length search."""
    best = (s, e, 0); n = len(seq)
    for u in range(1, 101):
        i = s
        while i - 1 >= 0 and s - i < 500:
            if i - 1 + u < n and seq[i - 1] == seq[i - 1 + u]: i -= 1; continue
            k = i - 2; ok = k - 2 * u >= 0 and all(seq[x] == seq[x + u] for x in range(k, max(k - max(4, 2 * u), 0), -1))
            if ok: i -= 1
            else: break
        j = e
        while j < n and j - e < 500:
            if j - u >= 0 and seq[j] == seq[j - u]: j += 1; continue
            k = j + 1; ok = k + max(4, 2 * u) < n and all(seq[x] == seq[x - u] for x in range(k, k + max(4, 2 * u)))
            if ok: j += 1
            else: break
        need = 5 if u == 1 else max(8, 3 * u) if u <= 6 else 2 * u + 10
        if j - i >= need and (j - i) - (e - s) >= u and (j - i) > (best[1] - best[0]) + (2 if best[2] else 0): best = (i, j, u)
    return best

def linked(grA, grB, pos, W=12000):
    """positions where the reads of the two allele groups differ (3+ reads each, 80%+ one base each); sites within 12 kb"""
    def tally(g):
        t = np.zeros((2 * W, 4), np.int32)
        for r in g:
            m = (r[6] >= pos - W) & (r[6] < pos + W) & (r[7] < 4); np.add.at(t, (r[6][m] - pos + W, r[7][m]), 1)
        return t
    a, b = tally(grA), tally(grB); sa, sb = a.sum(1), b.sum(1)
    ok = (sa >= 3) & (sb >= 3) & (a.max(1) >= 0.8 * sa) & (b.max(1) >= 0.8 * sb) & (a.argmax(1) != b.argmax(1))
    return [(int(i - W + pos), int(a[i].argmax()), int(b[i].argmax()), int(sa[i]), int(sb[i])) for i in np.where(ok)[0] if i != W]

def window(job):
    c, a, b = job; lo, hi = max(0, a - MARGIN), b + MARGIN
    T = {p: snvs(p, c, lo, hi) for p in PEOPLE}
    U = np.array(sorted(set().union(*[set(T[p][0]) for p in PEOPLE])) or [a], dtype=np.int32); ui = {int(x): i for i, x in enumerate(U)}; nU = len(U)
    RD = {p: load_reads(p, c, lo, hi, U) for p in PEOPLE}
    res = {"job": job, "depth": {}, "den": collections.Counter(), "hits": [], "len": [], "lenden": collections.Counter()}
    for p in PEOPLE: res["depth"][p] = sum(min(r[1], b) - max(r[0], a) for r in RD[p] if r[1] > a and r[0] < b) / (b - a)
    # homologs of the parents, phased by their own reads
    PH = {}
    for p in {x for t in TRIOS.values() for x in t}:
        het = [(ui[q], v[0], v[1]) for q, v in sorted(T[p][0].items()) if v[2] == 1 and v[3] >= 20]
        PH[p] = link_phase(RD[p], het, U)
    # haplotypes of each child by parental origin: 0 = paternal, 1 = maternal
    OR = {}
    for k, (fa, mo) in TRIOS.items():
        h0 = np.full(nU, -1, np.int8); h1 = np.full(nU, -1, np.int8)
        for q, (rf, al, g, gq) in T[k][0].items():
            if g != 1 or gq < 20: continue
            gf, gm = gt_at(T, fa, q, al), gt_at(T, mo, q, al)
            if gf is None or gm is None or gf == gm: continue
            h0[ui[q]], h1[ui[q]] = (al, rf) if gf > gm else (rf, al)
        OR[k] = (h0, h1)
    def site_counts(p, i, h0, h1, blk=None):
        """bases at U[i] per homolog (0, 1, unplaced) with votes from other sites within 20 kb (one block)"""
        t = np.zeros((3, 5), np.int32); rs = ([], [], [])
        pos = int(U[i]); B = None
        if blk is not None:
            near = [int(blk[j]) for j in range(max(0, i - 40), min(nU, i + 41)) if j != i and blk[j] >= 0 and abs(int(U[j]) - pos) <= VOTE_DIST]
            if near: B = collections.Counter(near).most_common(1)[0][0]
        for r in RD[p]:
            if not (r[3] <= i < r[4]): continue
            x = int(r[2][i - r[3]])
            if x > 3: continue
            f, g = votes(r, h0, h1, pos, U)
            if B is not None: m = blk[r[3]:r[4]] == B; f = f & m; g = g & m
            nf = int(f.sum()) - int(f[i - r[3]]); ng = int(g.sum()) - int(g[i - r[3]])
            w = place(nf, ng); t[w, x] += 1; rs[w].append((r, x))
        return t, rs
    # ---------- SNVs
    for k, (fa, mo) in TRIOS.items():
        h0, h1 = OR[k]
        # tally of the child at every site at once
        S = np.zeros((3, nU, 5), np.int32)
        for r in RD[k]:
            if r[4] <= r[3]: continue
            f, g = votes(r, h0, h1); u = U[r[3]:r[4]]
            if u[-1] - u[0] > VOTE_DIST:       # votes only within 20 kb of the tested site
                cf = np.concatenate([[0], np.cumsum(f)]); cg = np.concatenate([[0], np.cumsum(g)])
                l = np.searchsorted(u, u - VOTE_DIST); rr = np.searchsorted(u, u + VOTE_DIST, "right")
                nf = cf[rr] - cf[l] - f; ng = cg[rr] - cg[l] - g
            else: nf = f.sum() - f; ng = g.sum() - g
            w = np.where((nf >= MIN_FOR) & (ng <= MAX_AGAINST), 0, np.where((ng >= MIN_FOR) & (nf <= MAX_AGAINST), 1, 2))
            np.add.at(S, (w, np.arange(r[3], r[4]), r[2]), 1)
        i0, i1 = np.searchsorted(U, [a, b])
        for i in range(i0, i1):
            q = int(U[i]); al = None
            for p in (fa, mo):
                v = T[p][0].get(q)
                if v: al = v[1]; rf = v[0]; break
            if al is None: continue
            gf, gm = gt_at(T, fa, q, al), gt_at(T, mo, q, al)
            if gf is None or gm is None or (gf == gm and gf != 1): continue
            for h, me, other in ((0, gf, gm), (1, gm, gf)):
                n = S[h, i, :4]; o = S[1 - h, i, :4]; tot = int(n.sum()); ot = int(o.sum())
                if tot < 2 * MINOR_READS or ot < OTHER_READS or o.max() < OTHER_PURE * ot: continue
                cl = "BOTHHET" if me == 1 and other == 1 else "TEST" if me == 1 else "CONTROL1" if other == 1 else "CONTROL2"
                res["den"][(k, h, cl)] += 1
                x, y = int(n[rf]), int(n[al])
                if min(x, y) < MINOR_READS or min(x, y) < MINOR_SHARE * tot or tot - x - y > 0.05 * tot: continue
                t, rs = site_counts(k, i, h0, h1)
                A = [r for r, z in rs[h] if z == rf]; B = [r for r, z in rs[h] if z == al]
                par = {}
                for p in (fa, mo):
                    if gt_at(T, p, q, al) == 1: par[p] = site_counts(p, i, *PH[p])[0][:, :4].tolist()
                    else: par[p] = [[0] * 4, [0] * 4, np.bincount([int(r[2][i - r[3]]) for r in RD[p] if r[3] <= i < r[4] and r[2][i - r[3]] < 4], minlength=4).tolist()]
                allp = {p: np.bincount([int(r[2][i - r[3]]) for r in RD[p] if r[3] <= i < r[4] and r[2][i - r[3]] < 4], minlength=4).tolist() for p in PEOPLE}
                fam = {}
                for kk in TRIOS:
                    if kk != k: fam[kk] = site_counts(kk, i, *OR[kk])[0][:, :4].tolist()
                lk = [(z, bb, cc, n1, n2, {p: (gt_at(T, p, z, T[p][0][z][1]) if z in T[p][0] else (0 if z not in T[p][1] else None)) for p in (fa, mo)}) for z, bb, cc, n1, n2 in linked(A, B, q)]
                s = ref(c).fetch(c, max(0, q - 100), q + 101).upper(); tm = max((sum(s[z] == s[z + u] for z in range(len(s) - u)) / (len(s) - u), u) for u in range(1, 81))
                res["hits"].append(dict(child=k, hap=h, cl=cl, chrom=c, pos=q + 1, ref="ACGT"[rf], alt="ACGT"[al], gf=gf, gm=gm, split=(x, y), counts=t[:, :4].tolist(), parents=par, all=allp, family=fam, linked=lk, tandem=tm,
                                        reads=[[(int(r[8]), int(r[10][r[9][np.searchsorted(r[6], q)]]) if r[10] is not None else -1, r[0], r[1]) for r in g_] for g_ in (A, B)]))
    # ---------- length variants
    iv = []
    for p in PEOPLE:
        t, s = calls_in(p, c, a, b)
        iv += [(int(t[i, 0]) - 1, int(t[i, 1])) for i in range(len(t)) if t[i, 2] >= 1]
    iv.sort(); loci = []
    for s, e in iv:
        if loci and s <= loci[-1][1] + 10: loci[-1][1] = max(loci[-1][1], e)
        else: loci.append([s, e])
    fa_ = ref(c)
    for s, e in loci:
        if e - s > 1200: res["lenden"]["interval over 1200 bp"] += 1; continue
        r0 = max(0, s - 700); seq = fa_.fetch(c, r0, e + 700).upper(); ts, te, u = tract(seq, s - r0, e - r0); I0, I1 = ts + r0 - 10, te + r0 + 10
        def lengths(p, h0, h1, blk=None, tag="child"):
            cn = [collections.Counter(), collections.Counter(), collections.Counter()]; B = None
            if blk is not None:
                l_, r_ = np.searchsorted(U, [I0 - VOTE_DIST, I1 + VOTE_DIST]); z = blk[l_:r_]; z = z[z >= 0]
                if len(z): B = np.bincount(z).argmax()
            for r in RD[p]:
                if r[0] > I0 - 100 or r[1] < I1 + 100: continue
                f, g = votes(r, h0, h1, (I0 + I1) // 2, U)
                x = U[r[3]:r[4]]; m = (x < I0) | (x >= I1)          # never from inside the variant
                if B is not None: m = m & (blk[r[3]:r[4]] == B)
                L = 0
                for q, n in r[5]:
                    if (n > 0 and I0 <= q <= I1) or (n < 0 and q < I1 and q - n > I0): L += n
                cn[place(int((f & m).sum()), int((g & m).sum()))][L] += 1
                wide = sum(n for q, n in r[5] if I0 - WIDE <= q <= I1 + WIDE or (n < 0 and q < I1 + WIDE and q - n > I0 - WIDE))
                WL[p, tag].append((place(int((f & m).sum()), int((g & m).sum())), L, wide, int(r[8])))
            return cn
        WL = collections.defaultdict(list); WIDE = 300
        memo = {}
        def parL(p):
            if p not in memo: memo[p] = lengths(p, *PH[p], tag="parent")
            return memo[p]
        for k, (fa, mo) in TRIOS.items():
            ch = None
            for h, p in ((0, fa), (1, mo)):
                pl = parL(p); m = []
                for z in (0, 1):
                    n = sum(pl[z].values())
                    if n < PAR_READS: break
                    L, x = max(pl[z].items(), key=lambda v: (v[1], -abs(v[0]))); m.append((L, x, n))
                if len(m) < 2 or any(x < 0.8 * n for _, x, n in m): res["lenden"]["parent homologs not resolved"] += 1; continue
                if ch is None: ch = lengths(k, *OR[k])
                me, ot = ch[h], ch[1 - h]; n = sum(me.values()); no = sum(ot.values())
                if n < 2 * MINOR_READS or no < OTHER_READS or max(ot.values()) < 0.8 * no: res["lenden"]["child haplotypes not resolved"] += 1; continue
                top = sorted(me.items(), key=lambda v: -v[1])[:4]
                sec = top[1][1] if len(top) > 1 else 0
                keep = sec >= MINOR_READS and sec >= MINOR_SHARE * n
                res["len"].append((k, h, c, I0, I1, u, te - ts, m[0], m[1], tuple(top), n, max(ot.items(), key=lambda v: v[1]) + (no,),
                                   dict(parent=[dict(x) for x in pl], child=[dict(x) for x in ch], call=(s, e), wide={"child": list(WL[k, "child"]), "parent": list(WL[p, "parent"])}) if keep else None))
    return res

def safe(j):
    try: return window(j)
    except Exception: return {"failed": (j, traceback.format_exc()[-500:])}

def init(calls, bamt, fa, chroms):
    global BAMT, REFFA
    BAMT, REFFA = bamt, fa
    for p in PEOPLE: P[p] = {c: pickle.load(open(os.path.join(calls, f"{p}.{c}.pkl"), "rb")) for c in chroms}

if __name__ == "__main__":
    calls, bamt, bed, out, fa = sys.argv[1:6]; procs = int(sys.argv[6]) if len(sys.argv) > 6 else 3
    jobs = []
    for l in open(bed):
        if l.strip():
            c, s, e = l.split()[:3]; jobs += [(c, x, min(int(e), x + WIN)) for x in range(int(s), int(e), WIN)]
    init(calls, bamt, fa, sorted({j[0] for j in jobs})); import gc; gc.freeze()
    t0 = time.time()
    with Pool(procs) as pool: R = pool.map(safe, jobs, chunksize=1)
    ok = [r for r in R if "failed" not in r]; den = sum((r["den"] for r in ok), collections.Counter()); ld = sum((r["lenden"] for r in ok), collections.Counter())
    agg = dict(hits=[h for r in ok for h in r["hits"]], den=den, len=[x for r in ok for x in r["len"]], lenden=ld, depth=[(r["job"], r["depth"]) for r in ok], failed=[r["failed"] for r in R if "failed" in r], windows=len(R))
    pickle.dump(agg, gzip.open(out, "wb"), 4)
    print("windows", len(R), "failed", len(agg["failed"]), "SNV hits", len(agg["hits"]), "length rows", len(agg["len"]), "s", int(time.time() - t0), dict(den) if len(R) < 20 else "")
    for f in agg["failed"][:2]: print(f)
