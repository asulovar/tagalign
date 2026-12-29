#!/usr/bin/env python3
"""merge_pms.py OUT_DIR CHUNK.pkl.gz ... : joins the pieces of pms_search.py and applies the rules of RULES_TAGALIGN.md (C and E).
Second version, changed after the first result (see RULES_TAGALIGN.md). SNV sites of one gamete within 20 kb are one cluster."""
import sys, os, gzip, pickle, collections
from math import comb, exp, lgamma, log
TR = {"NA12878": ("NA12891", "NA12892"), "NA12879": ("NA12877", "NA12878"), "NA12886": ("NA12877", "NA12878")}
KNOWN = {("NA12879", "chr14", 32568616), ("NA12886", "chr3", 1190325), ("NA12878", "chr5", 9617833)}
DESC = {"NA12878": ("NA12879", "NA12886")}
B = "ACGT"
def fisher_greater(a, n, b, m):
    """P(X >= a) for a of n against b of m"""
    L = lambda N, K: lgamma(N + 1) - lgamma(K + 1) - lgamma(N - K + 1); K = a + b; N = n + m
    return min(1.0, sum(exp(L(n, x) + L(m, K - x) - L(N, K)) for x in range(a, min(n, K) + 1) if K - x <= m))
def pure(v, need=5, share=.9):
    s = sum(v); k = max(range(len(v)), key=lambda i: v[i]) if s else None
    return k if s >= need and v[k] >= share * s else None
def snv_reasons(h):
    """conditions of the rules that the site fails; empty = passes"""
    k = h["child"]; hap = h["hap"]; p = TR[k][hap]; why = []; r, a = B.index(h["ref"]), B.index(h["alt"])
    if h["cl"] in ("TEST", "BOTHHET"):
        t = h["parents"][p]; x, y = pure(t[0]), pure(t[1])
        if x is None or y is None or {x, y} != {r, a}: why.append("parental homologs not one allele each")
    elif h["cl"] == "CONTROL1":
        o = TR[k][1 - hap]; t = h["parents"][o]; x, y = pure(t[0]), pure(t[1])
        if x is None or y is None or {x, y} != {r, a}: why.append("parental homologs not one allele each")
    for q, g in zip(TR[k], (h["gf"], h["gm"])):
        if g == 1: continue
        v = h["all"][q]; n = sum(v)
        if n < 10 or v[a if g == 2 else r] < .95 * n: why.append("homozygous parent not pure in its reads"); break
    return why
def snv_checks(h):
    """the added checks"""
    k = h["child"]; hap = h["hap"]; p = TR[k][hap]; why = []; r, a = B.index(h["ref"]), B.index(h["alt"])
    if sum(1 for z in h["linked"] if z[5][p] != 1) >= 2: why.append("linked differences absent from the parent")
    if h["tandem"][0] >= .8: why.append("tandem repeat")
    s, o = sum(h["counts"][hap]), sum(h["counts"][1 - hap])
    if s >= 1.4 * o and sum(comb(s + o, x) for x in range(s, s + o + 1)) / 2 ** (s + o) < .05: why.append("excess depth")
    minor = r if h["split"][0] < h["split"][1] else a
    for q, v in h["all"].items():
        n = sum(v)
        if q != k and n >= 10 and max(v) >= .85 * n and v.index(max(v)) != minor and v[minor] >= 2 and v[minor] >= .03 * n: why.append("recurrent in " + q); break
    for q in DESC.get(k, ()):
        for v in h["family"][q][1:2]:
            z = sorted((v[r], v[a]))
            if z[0] >= 3 and z[0] >= .15 * sum(z): why.append("mixed in a descendant"); break
        else: continue
        break
    return why
def cls(u): return "not in a repeat" if u == 0 else "homopolymer" if u == 1 else "STR 2-6" if u <= 6 else "period 7-100"
def len_class(x):
    """None if not testable under section E; else (class, size, het, outcome, separable)"""
    k, h, c, I0, I1, u, tr, m0, m1, top, n, ot, det = x
    if any(m[1] < .9 * m[2] for m in (m0, m1)) or ot[1] < (.95 if u == 0 else .9) * ot[2]: return None
    d = abs(m0[0] - m1[0]); het = d > 0
    mixed = len(top) > 1 and top[1][1] >= 4 and top[1][1] >= .2 * n
    strict = mixed and top[1][1] >= 6 and top[1][1] >= .25 * n
    two = {top[0][0], top[1][0]} if mixed else set()
    o = 0 if not mixed else 1 if het and two == {m0[0], m1[0]} else 2 if len(two & {m0[0], m1[0]}) == 1 else 3
    # section E: homopolymers and 1-2 bp units are excluded, repeats need parental alleles 2 or more units apart
    usable = u == 0 or (u >= 3 and d >= 2 * u)
    return cls(u), "50 bp or more" if d >= 50 else "under 50 bp", het, o, usable, strict, d
def main():
    out = sys.argv[1]; os.makedirs(out, exist_ok=True); H = []; den = collections.Counter(); ld = collections.Counter(); LEN = []; F = []; W = 0; dep = collections.defaultdict(list)
    for f in sys.argv[2:]:
        a = pickle.load(gzip.open(f, "rb")); H += a["hits"]; den += a["den"]; ld += a["lenden"]; LEN += a["len"]; F += a["failed"]; W += a["windows"]
        for _, d in a["depth"]:
            for p, v in d.items(): dep[p].append(v)
    L = []; P = lambda s="": L.append(s)
    P("windows %d, failed %d; pieces %d" % (W, len(F), len(sys.argv) - 2)); P("mean depth (MAPQ >= 20): " + ", ".join("%s %.1f" % (p, sum(v) / len(v)) for p, v in sorted(dep.items())))
    for h in H: h["fail"] = snv_reasons(h); h["check"] = snv_checks(h); h["known"] = (h["child"], h["chrom"], h["pos"]) in KNOWN
    seen = collections.defaultdict(set)
    for h in H:
        if h["child"] != "NA12878": seen[h["chrom"], h["pos"]].add(h["child"])
    for h in H:
        if len(seen[h["chrom"], h["pos"]]) > 1: h["check"].append("in both siblings")
    P("\nSNVs: testable sites, sites with both alleles on one haplotype, after the rules, after the added checks")
    C = ("TEST", "BOTHHET", "CONTROL1", "CONTROL2")
    def clusters(S):
        S = sorted(S, key=lambda h: (h["child"], h["hap"], h["chrom"], h["pos"])); o = []
        for h in S:
            if o and (o[-1][-1]["child"], o[-1][-1]["hap"], o[-1][-1]["chrom"]) == (h["child"], h["hap"], h["chrom"]) and h["pos"] - o[-1][-1]["pos"] < 20000: o[-1].append(h)
            else: o.append([h])
        return o
    tot = {}
    for k in list(TR) + ["all"]:
        for hap in (0, 1) if k != "all" else (None,):
            for c in C:
                n = sum(v for (kk, hh, cc), v in den.items() if (k == "all" or (kk, hh) == (k, hap)) and cc == c)
                S = [h for h in H if (k == "all" or (h["child"], h["hap"]) == (k, hap)) and h["cl"] == c]; R = [h for h in S if not h["fail"]]; Q = [h for h in R if not h["check"]]
                tot[k, hap, c] = (n, len(clusters(R)), len(clusters(Q)))
                P("  %-8s %-9s %-8s testable %9d | raw %6d | rules: %5d sites, %5d clusters | checks: %4d sites, %4d clusters" % (k, "" if hap is None else ("sperm", "oocyte")[hap], c, n, len(S), len(R), len(clusters(R)), len(Q), len(clusters(Q))))
    t = [tot["all", None, c] for c in C]; tn, tc = t[0][0] + t[1][0], t[0][2] + t[1][2]; cn, cc = t[2][0] + t[3][0], t[2][2] + t[3][2]
    if cn: P("  heterozygous transmitting parent %d clusters of %d sites; controls %d of %d; one-sided Fisher P = %.3g" % (tc, tn, cc, cn, fisher_greater(tc, tn, cc, cn)))
    P("  why sites that pass the rules fail the checks: " + str(collections.Counter(w.split(" in NA")[0] for h in H if not h["fail"] for w in h["check"][:1]).most_common()))
    P("\nThe three loci of the survey: " + ("; ".join("%s %s:%d split %s, %s" % (h["child"], h["chrom"], h["pos"], h["split"], "PASS" if not h["fail"] + h["check"] else h["fail"] + h["check"]) for h in H if h["known"]) or "none among the sites with both alleles"))
    P("\nCLUSTERS THAT PASS EVERYTHING")
    for g in clusters([h for h in H if not h["fail"] and not h["check"]]):
        h = g[0]; P("%s %s %s %s:%d %s>%s n=%d split %s counts %s parents %s linked %d (parent het %d)%s" % (h["child"], ("sperm", "oocyte")[h["hap"]], h["cl"], h["chrom"], h["pos"], h["ref"], h["alt"], len(g), h["split"], h["counts"], h["parents"], len(h["linked"]), sum(z[5][TR[h["child"]][h["hap"]]] == 1 for z in h["linked"]), " KNOWN" if h["known"] else ""))
    sib = collections.defaultdict(set)
    for x in LEN:
        if x[12] is not None and x[0] != "NA12878": sib[x[2], x[3]].add(x[0])
    T = collections.Counter(); hit = []; K = collections.Counter()
    for x in LEN:
        z = len_class(x)
        if z is None: T["not testable at 90% purity"] += 1; continue
        c, size, het, o, us, strict, d = z
        T[(c, "het" if het else "hom", "n")] += 1
        z_ = "het" if het else "hom reference" if x[7][0] == 0 else "hom variant"; K[c, z_, "n"] += 1
        if o:
            T[(c, "het" if het else "hom", o)] += 1; K[c, z_, "raw"] += (o == 1 or not het)
            w = [y for y in x[12]["wide"]["child"] if y[0] == x[1]]; t = x[9]; a_ = [y[2] for y in w if y[1] == t[0][0]]; b_ = [y[2] for y in w if y[1] == t[1][0]]
            med = lambda v: sorted(v)[len(v) // 2] if v else 0
            good = abs((med(a_) - med(b_)) - (t[0][0] - t[1][0])) <= max(1, .1 * abs(t[0][0] - t[1][0])) and len(sib[x[2], x[3]]) < 2
            if good: K[c, z_, "checked"] += (o == 1 or not het)
            x[12]["good"] = good
        if strict: T[(c, "het" if het else "hom", "strict", o)] += 1
        if het and us: T[(c, "usable", size, "n")] += 1; T[(c, "usable", size, o)] += 1
        if het and us and o == 1: hit.append((x, z))
    P("\nLENGTH VARIANTS (rows = locus x gamete): %d; %s; rows not testable at 90%% purity %d" % (len(LEN), dict(ld), T["not testable at 90% purity"]))
    for c in ("not in a repeat", "homopolymer", "STR 2-6", "period 7-100"):
        a, b, m, n = T[c, "het", 1], T[c, "het", "n"], sum(T[c, "hom", o] for o in (1, 2, 3)), T[c, "hom", "n"]
        P("  %-16s parent het %7d: both parental %4d (strict %3d), parental+new %4d, other %3d | parent hom %8d: mixed %5d (strict %4d) | P(both parental > mixed in hom) %s" % (c, b, a, T[c, "het", "strict", 1], T[c, "het", 2], T[c, "het", 3], n, m, sum(T[c, "hom", "strict", o] for o in (1, 2, 3)), "%.3g" % fisher_greater(a, b, m, n) if b and n else "-"))
    for c in ("not in a repeat", "STR 2-6", "period 7-100"):
        for s in ("under 50 bp", "50 bp or more"): P("  usable under section E, %-16s %-14s: %7d testable, both parental %3d" % (c, s, T[c, "usable", s, "n"], T[c, "usable", s, 1]))
    P("\n  LENGTH, by the parent's state: testable, mixed (het: both parental alleles), mixed after the wide-interval and sibling checks")
    for c in ("not in a repeat", "homopolymer", "STR 2-6", "period 7-100"):
        for z_ in ("het", "hom reference", "hom variant"): P("  %-16s %-14s %8d %6d %6d" % (c, z_, K[c, z_, "n"], K[c, z_, "raw"], K[c, z_, "checked"]))
    P("\nLENGTH LOCI WITH BOTH PARENTAL ALLELES, usable under section E: %d" % len(hit))
    for x, z in sorted(hit, key=lambda t: -t[1][6]):
        k, h, c, I0, I1, u, tr, m0, m1, top, n, ot, det = x; P("  %s %s %s:%d-%d period %d | parental alleles %+d:%d/%d %+d:%d/%d | child %s of %d | other haplotype %+d:%d/%d%s" % ((k, ("sperm", "oocyte")[h], c, I0, I1, u) + m0 + m1 + (" ".join("%+d:%d" % t for t in top), n) + ot + ((" STRICT" if z[5] else "") + (" CHECKED" if det["good"] else ""),)))
    pickle.dump(dict(hits=H, den=den, len_hits=hit, len_table=T, failed=F), gzip.open(out + "/merged.pkl.gz", "wb"), 4)
    open(out + "/summary.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
if __name__ == "__main__": main()
