#!/usr/bin/env python3
"""
Whole-Genome Biological Variant Rescue & Clinical Gene Annotation Analysis
Compares TagAlign vs minimap2 (and optional vg_giraffe) full-genome hap.py + Truvari VCFs
against NIST GIAB CMRG medically relevant dark genes, GENCODE v46 protein-coding genes/exons,
and GIAB v3.5 genomic difficulty stratifications.
"""
import argparse
import bisect
import csv
import gzip
import json
import os
import re
from collections import Counter, defaultdict


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


class IntervalIndex:
    """Fast sorted-interval lookup per chromosome using bisect."""

    def __init__(self):
        self.by_chrom = defaultdict(list)  # chrom -> [(start, end, label)]
        self.starts = {}
        self.prefix_max_end = {}

    def add(self, chrom, start, end, label):
        self.by_chrom[chrom].append((start, end, label))

    def finalize(self):
        for c, ivs in self.by_chrom.items():
            ivs.sort(key=lambda x: (x[0], x[1]))
            self.starts[c] = [x[0] for x in ivs]
            pmax = []
            m = -1
            for _, e, _ in ivs:
                if e > m:
                    m = e
                pmax.append(m)
            self.prefix_max_end[c] = pmax

    def query(self, chrom, pos0, end0=None):
        """Return unique labels overlapping [pos0, end0)."""
        if end0 is None:
            end0 = pos0 + 1
        ivs = self.by_chrom.get(chrom)
        if not ivs:
            return []
        st = self.starts[chrom]
        pmax = self.prefix_max_end[chrom]
        idx = bisect.bisect_left(st, end0) - 1
        hits = []
        seen = set()
        while idx >= 0 and pmax[idx] > pos0:
            s, e, lab = ivs[idx]
            if e > pos0 and s < end0 and lab not in seen:
                seen.add(lab)
                hits.append(lab)
            idx -= 1
        return hits

    def overlaps_any(self, chrom, pos0, end0=None):
        return bool(self.query(chrom, pos0, end0))


def load_bed(path, label_col=3, default_label="region"):
    idx = IntervalIndex()
    if not path or not os.path.exists(path):
        idx.finalize()
        return idx
    with open_text(path) as f:
        for line in f:
            if not line or line[0] == "#" or line.startswith(("track", "browser")):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            chrom = parts[0]
            start = int(parts[1])
            end = int(parts[2])
            lab = parts[label_col] if len(parts) > label_col and parts[label_col] else default_label
            idx.add(chrom, start, end, lab)
    idx.finalize()
    return idx


def load_gencode_gtf(path):
    """Extract protein-coding genes and CDS/exon intervals from GENCODE basic GTF."""
    genes = IntervalIndex()
    exons = IntervalIndex()
    gene_coords = {}  # gene_name -> (chrom, start, end)
    if not path or not os.path.exists(path):
        genes.finalize()
        exons.finalize()
        return genes, exons, gene_coords

    re_gname = re.compile(r'gene_name "([^"]+)"')
    re_gtype = re.compile(r'gene_type "([^"]+)"')
    with open_text(path) as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            feat = parts[2]
            if feat not in ("gene", "CDS"):
                continue
            attrs = parts[8]
            mt = re_gtype.search(attrs)
            if not mt or mt.group(1) != "protein_coding":
                continue
            mn = re_gname.search(attrs)
            if not mn:
                continue
            gname = mn.group(1)
            chrom = parts[0]
            start = int(parts[3]) - 1
            end = int(parts[4])
            if feat == "gene":
                genes.add(chrom, start, end, gname)
                if gname not in gene_coords:
                    gene_coords[gname] = (chrom, start, end)
            else:
                exons.add(chrom, start, end, gname)
    genes.finalize()
    exons.finalize()
    return genes, exons, gene_coords


def parse_happy_vcf(path):
    """
    Parse hap.py output VCF (.vcf.gz) ->
      truth_status: dict[(chrom, pos, ref, alt)] = (bvt, bd) for TRUTH TP/FN
      query_fps:    set[(chrom, pos, ref, alt, bvt)] for QUERY FP (PASS)
    """
    truth_status = {}
    query_fps = set()
    with open_text(path) as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 11:
                continue
            chrom, pos_s, _vid, ref, alt, _qual, flt, _info, fmt, truth_s, query_s = parts[:11]
            fmt_keys = fmt.split(":")
            try:
                i_bd = fmt_keys.index("BD")
                i_bvt = fmt_keys.index("BVT")
            except ValueError:
                continue
            pos = int(pos_s)
            t_vals = truth_s.split(":")
            q_vals = query_s.split(":")
            if len(t_vals) > max(i_bd, i_bvt):
                t_bd = t_vals[i_bd]
                t_bvt = t_vals[i_bvt]
                if t_bd in ("TP", "FN") and t_bvt in ("SNP", "INDEL"):
                    truth_status[(chrom, pos, ref, alt)] = (t_bvt, t_bd)
            if flt in ("PASS", ".") and len(q_vals) > max(i_bd, i_bvt):
                q_bd = q_vals[i_bd]
                q_bvt = q_vals[i_bvt]
                if q_bd == "FP" and q_bvt in ("SNP", "INDEL"):
                    query_fps.add((chrom, pos, ref, alt, q_bvt))
    return truth_status, query_fps


def sv_ref_interval(pos: int, svtype: str, ref_len: int, svlen: int) -> tuple[int, int]:
    """Return 0-based half-open reference interval [start0, end0) for an SV record.

    Insertions (INS) occupy only their anchored reference bases (ref_len, typically 1 bp),
    NOT SVLEN reference bases; deletions/duplications/inversions span max(ref_len, abs(svlen)).
    """
    start0 = max(0, pos - 1)
    if svtype.upper() == "INS":
        return start0, start0 + max(ref_len, 1)
    return start0, start0 + max(abs(svlen), ref_len, 1)


def parse_truvari_vcf(path):
    """Parse Truvari tp-base / fn / fp VCF -> dict[unique_allele_key] = metadata.

    Keys on (chrom, pos, svtype, svlen, vid, seq_digest) so distinct alleles sharing a
    coordinate and length (e.g., two 65 bp insertions at the same POS) never collide.
    Raises ValueError if an identical key appears twice in the same file.
    """
    import hashlib

    recs = {}
    if not path or not os.path.exists(path):
        return recs
    with open_text(path) as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            chrom, pos_s, vid, ref, alt, _qual, flt, info = parts[:8]
            pos = int(pos_s)
            svtype = "SV"
            svlen = len(alt) - len(ref)
            for kv in info.split(";"):
                if kv.startswith("SVTYPE="):
                    svtype = kv.split("=", 1)[1]
                elif kv.startswith("SVLEN="):
                    try:
                        svlen = int(kv.split("=", 1)[1].split(",")[0])
                    except ValueError:
                        pass
            if svtype == "SV":
                if len(alt) > len(ref):
                    svtype = "INS"
                elif len(ref) > len(alt):
                    svtype = "DEL"
            seq_digest = hashlib.sha256(f"{ref.upper()}>{alt.upper()}".encode()).hexdigest()[:16]
            key = (chrom, pos, svtype, svlen, vid, seq_digest)
            if key in recs:
                raise ValueError(f"Duplicate Truvari allele key in {path}: {key}")
            gt = parts[9].split(":")[0] if len(parts) > 9 else "."
            recs[key] = {
                "chrom": chrom,
                "pos": pos,
                "id": vid,
                "svtype": svtype,
                "svlen": svlen,
                "ref_len": len(ref),
                "alt_len": len(alt),
                "seq_digest": seq_digest,
                "gt": gt,
                "filter": flt,
            }
    return recs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--dataset", default="hg002_hifi")
    ap.add_argument("--cmrg-gene-bed", default="")
    ap.add_argument("--gencode-gtf", default="")
    args = ap.parse_args()

    work = args.work_dir
    out = args.out_dir
    ds = args.dataset
    os.makedirs(out, exist_ok=True)

    print("[rescue] Loading NIST CMRG genes, GENCODE v46 genes/CDS, and GIAB v3.5 stratifications...")
    cmrg_idx = load_bed(args.cmrg_gene_bed, label_col=3, default_label="CMRG_GENE")
    gencode_genes, gencode_cds, gene_coords = load_gencode_gtf(args.gencode_gtf)
    strata = {}
    for sname, fname in [
        ("SegDups", "segdups.bed.gz"),
        ("LowMapAndSegDups", "lowmap_segdups.bed.gz"),
        ("AllTandemRepeats", "alltandem.bed.gz"),
        ("Homopolymers", "homopolymers.bed.gz"),
        ("AllDifficult", "alldifficult.bed.gz"),
    ]:
        strata[sname] = load_bed(os.path.join(work, "strat", fname), label_col=0, default_label=sname)

    # 1. Small variants: TagAlign vs minimap2 hap.py VCFs
    ta_happy_vcf = os.path.join(work, "happy", f"{ds}_tagalign.vcf.gz")
    mm_happy_vcf = os.path.join(work, "happy", f"{ds}_minimap2.vcf.gz")
    print(f"[rescue] Parsing {ta_happy_vcf} ...")
    ta_truth, ta_fps = parse_happy_vcf(ta_happy_vcf)
    print(f"[rescue] Parsing {mm_happy_vcf} ...")
    mm_truth, mm_fps = parse_happy_vcf(mm_happy_vcf)

    all_keys = set(ta_truth.keys()) | set(mm_truth.keys())
    venn = {
        "SNP": Counter(),
        "INDEL": Counter(),
    }
    representation_audit = {
        "SNP": Counter(),
        "INDEL": Counter(),
    }
    ta_unique_by_stratum = {"SNP": Counter(), "INDEL": Counter()}
    mm_unique_by_stratum = {"SNP": Counter(), "INDEL": Counter()}
    gene_rescue = defaultdict(lambda: {
        "cmrg": False, "chrom": "", "start": 0, "end": 0,
        "ta_unique_snp": 0, "ta_unique_indel": 0, "ta_unique_cds": 0, "ta_unique_sv": 0,
        "mm_unique_snp": 0, "mm_unique_indel": 0, "mm_unique_sv": 0,
        "ta_elim_fp_snp": 0, "ta_elim_fp_indel": 0,
    })

    ta_unique_cds_examples = []

    for key in all_keys:
        chrom, pos, ref, alt = key
        t_ta = ta_truth.get(key)
        t_mm = mm_truth.get(key)
        if t_ta is None:
            bvt = t_mm[0]
            representation_audit[bvt]["ta_unassessed_or_re_represented"] += 1
            continue
        if t_mm is None:
            bvt = t_ta[0]
            representation_audit[bvt]["mm_unassessed_or_re_represented"] += 1
            continue
        if t_ta[0] != t_mm[0]:
            representation_audit[t_ta[0]]["bvt_type_mismatch"] += 1
            continue
        bvt = t_ta[0]
        ta_tp = t_ta[1] == "TP"
        mm_tp = t_mm[1] == "TP"

        if ta_tp and mm_tp:
            venn[bvt]["both_tp"] += 1
        elif ta_tp and not mm_tp:
            venn[bvt]["tagalign_only_tp"] += 1
            pos0 = pos - 1
            end0 = pos0 + max(len(ref), 1)
            for sname, sidx in strata.items():
                if sidx.overlaps_any(chrom, pos0, end0):
                    ta_unique_by_stratum[bvt][sname] += 1
            if not strata["AllDifficult"].overlaps_any(chrom, pos0, end0):
                ta_unique_by_stratum[bvt]["Easy"] += 1
            cmrg_hits = cmrg_idx.query(chrom, pos0, end0)
            g_hits = gencode_genes.query(chrom, pos0, end0)
            cds_hits = gencode_cds.query(chrom, pos0, end0)
            if cmrg_hits:
                ta_unique_by_stratum[bvt]["CMRG_Gene"] += 1
            if cds_hits:
                ta_unique_by_stratum[bvt]["ProteinCoding_CDS"] += 1
                if len(ta_unique_cds_examples) < 200:
                    ta_unique_cds_examples.append({
                        "chrom": chrom, "pos": pos, "ref": ref[:30], "alt": alt[:30],
                        "type": bvt, "genes": cds_hits, "cmrg": cmrg_hits,
                        "segdup": strata["SegDups"].overlaps_any(chrom, pos0, end0),
                        "tandem": strata["AllTandemRepeats"].overlaps_any(chrom, pos0, end0),
                    })
            for g in set(cmrg_hits) | set(g_hits):
                rec = gene_rescue[g]
                if g in cmrg_hits:
                    rec["cmrg"] = True
                if not rec["chrom"] and g in gene_coords:
                    rec["chrom"], rec["start"], rec["end"] = gene_coords[g]
                elif not rec["chrom"]:
                    rec["chrom"], rec["start"], rec["end"] = chrom, pos0, end0
                if bvt == "SNP":
                    rec["ta_unique_snp"] += 1
                else:
                    rec["ta_unique_indel"] += 1
                if g in cds_hits:
                    rec["ta_unique_cds"] += 1
        elif mm_tp and not ta_tp:
            venn[bvt]["minimap2_only_tp"] += 1
            pos0 = pos - 1
            end0 = pos0 + max(len(ref), 1)
            for sname, sidx in strata.items():
                if sidx.overlaps_any(chrom, pos0, end0):
                    mm_unique_by_stratum[bvt][sname] += 1
            for g in set(cmrg_idx.query(chrom, pos0, end0)) | set(gencode_genes.query(chrom, pos0, end0)):
                rec = gene_rescue[g]
                if bvt == "SNP":
                    rec["mm_unique_snp"] += 1
                else:
                    rec["mm_unique_indel"] += 1
        else:
            venn[bvt]["both_fn"] += 1

    # False positives eliminated by TagAlign (present as FP in minimap2, absent in TagAlign)
    fp_elim = Counter()
    fp_added = Counter()
    for chrom, pos, ref, alt, bvt in (mm_fps - ta_fps):
        fp_elim[bvt] += 1
        pos0 = pos - 1
        end0 = pos0 + max(len(ref), 1)
        for g in set(cmrg_idx.query(chrom, pos0, end0)) | set(gencode_genes.query(chrom, pos0, end0)):
            if bvt == "SNP":
                gene_rescue[g]["ta_elim_fp_snp"] += 1
            else:
                gene_rescue[g]["ta_elim_fp_indel"] += 1
    for _c, _p, _r, _a, bvt in (ta_fps - mm_fps):
        fp_added[bvt] += 1

    # 2. Structural Variants (CMRG Truvari): TagAlign vs minimap2
    ta_sv_tp = parse_truvari_vcf(os.path.join(work, "sv", f"truvari_{ds}_tagalign", "tp-base.vcf.gz"))
    mm_sv_tp = parse_truvari_vcf(os.path.join(work, "sv", f"truvari_{ds}_minimap2", "tp-base.vcf.gz"))
    ta_sv_fp = parse_truvari_vcf(os.path.join(work, "sv", f"truvari_{ds}_tagalign", "fp.vcf.gz"))
    mm_sv_fp = parse_truvari_vcf(os.path.join(work, "sv", f"truvari_{ds}_minimap2", "fp.vcf.gz"))

    ta_only_sv_keys = sorted(set(ta_sv_tp.keys()) - set(mm_sv_tp.keys()))
    mm_only_sv_keys = sorted(set(mm_sv_tp.keys()) - set(ta_sv_tp.keys()))
    both_sv_keys = sorted(set(ta_sv_tp.keys()) & set(mm_sv_tp.keys()))

    sv_rows = []
    for k in ta_only_sv_keys:
        r = dict(ta_sv_tp[k])
        c, p = r["chrom"], r["pos"]
        start0, end0 = sv_ref_interval(p, r["svtype"], r["ref_len"], r["svlen"])
        cmrg_g = cmrg_idx.query(c, start0, end0)
        gen_g = gencode_genes.query(c, start0, end0)
        r["cmrg_genes"] = cmrg_g
        r["gencode_genes"] = gen_g
        r["category"] = "TAGALIGN_ONLY_TP"
        sv_rows.append(r)
        for g in set(cmrg_g) | set(gen_g):
            rec = gene_rescue[g]
            rec["ta_unique_sv"] += 1
            if g in cmrg_g:
                rec["cmrg"] = True
            if not rec["chrom"]:
                rec["chrom"], rec["start"], rec["end"] = c, start0, end0

    for k in mm_only_sv_keys:
        r = dict(mm_sv_tp[k])
        c, p = r["chrom"], r["pos"]
        start0, end0 = sv_ref_interval(p, r["svtype"], r["ref_len"], r["svlen"])
        r["cmrg_genes"] = cmrg_idx.query(c, start0, end0)
        r["gencode_genes"] = gencode_genes.query(c, start0, end0)
        r["category"] = "MINIMAP2_ONLY_TP"
        sv_rows.append(r)
        for g in set(r["cmrg_genes"]) | set(r["gencode_genes"]):
            gene_rescue[g]["mm_unique_sv"] += 1

    # Write TSV of uniquely rescued & differential CMRG SVs
    sv_tsv = os.path.join(out, "tagalign_unique_rescued_svs.tsv")
    with open(sv_tsv, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["category", "chrom", "pos", "svtype", "svlen", "gt", "cmrg_genes", "gencode_genes"])
        for r in sv_rows:
            w.writerow([
                r["category"], r["chrom"], r["pos"], r["svtype"], r["svlen"], r["gt"],
                ",".join(r["cmrg_genes"]), ",".join(r["gencode_genes"]),
            ])

    # Rank genes by biological impact (CMRG & protein-coding SVs + net rescued small variants)
    ranked_genes = []
    for g, d in gene_rescue.items():
        ta_tot = d["ta_unique_snp"] + d["ta_unique_indel"] + 10 * d["ta_unique_sv"]
        mm_tot = d["mm_unique_snp"] + d["mm_unique_indel"] + 10 * d["mm_unique_sv"]
        if ta_tot > 0:
            ranked_genes.append((g, ta_tot - mm_tot, ta_tot, d))
    ranked_genes.sort(key=lambda x: (x[3]["cmrg"], x[3]["ta_unique_sv"], x[1], x[2]), reverse=True)

    genes_tsv = os.path.join(out, "tagalign_unique_rescued_genes.tsv")
    with open(genes_tsv, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow([
            "gene", "is_cmrg", "chrom", "start", "end",
            "ta_unique_sv", "ta_unique_snp", "ta_unique_indel", "ta_unique_cds",
            "mm_unique_sv", "mm_unique_snp", "mm_unique_indel",
            "ta_elim_fp_snp", "ta_elim_fp_indel", "net_rescue_score",
        ])
        for g, net_s, _ta_tot, d in ranked_genes[:200]:
            w.writerow([
                g, int(d["cmrg"]), d["chrom"], d["start"], d["end"],
                d["ta_unique_sv"], d["ta_unique_snp"], d["ta_unique_indel"], d["ta_unique_cds"],
                d["mm_unique_sv"], d["mm_unique_snp"], d["mm_unique_indel"],
                d["ta_elim_fp_snp"], d["ta_elim_fp_indel"], net_s,
            ])

    # Emit top 8 killer loci BED (±25 kb) for tiny IGV BAM slicing (always include chr20:25544091 bubble!)
    igv_bed = os.path.join(out, "top_loci_for_igv.bed")
    loci = []
    seen_loci = set()
    # First: all TagAlign-only CMRG SVs (up to 4)
    for r in sv_rows:
        if r["category"] == "TAGALIGN_ONLY_TP" and len(loci) < 4:
            c, p = r["chrom"], r["pos"]
            name = (r["cmrg_genes"][0] if r["cmrg_genes"] else (r["gencode_genes"][0] if r["gencode_genes"] else f"{c}_{p}")) + f"_{r['svtype']}_{abs(r['svlen'])}bp"
            key = (c, p // 50000)
            if key not in seen_loci:
                seen_loci.add(key)
                loci.append((c, max(0, p - 25000), p + abs(r["svlen"]) + 25000, name))
    # Next: top CMRG / protein-coding genes with highest net SNP+Indel rescue
    for g, net_s, _ta_tot, d in ranked_genes:
        if len(loci) >= 7:
            break
        if net_s <= 0 or not d["chrom"]:
            continue
        c, s, e = d["chrom"], d["start"], d["end"]
        key = (c, s // 50000)
        if key not in seen_loci:
            seen_loci.add(key)
            # cap window to <= 120 kb so BAM slice stays compact (~2-5 MB)
            mid = (s + e) // 2
            w_s = max(0, min(s - 10000, mid - 50000))
            w_e = max(e + 10000, mid + 50000)
            if w_e - w_s > 120000:
                w_s = max(0, s - 15000)
                w_e = w_s + 120000
            loci.append((c, w_s, w_e, f"{g}_net{net_s}"))
    # Always include our Figure 6 +8.4 kb bubble locus on chr20
    loci.append(("chr20", 25519000, 25569000, "chr20_25544091_8374bp_INS_bubble"))
    with open(igv_bed, "w") as f:
        for c, s, e, name in loci:
            f.write(f"{c}\t{s}\t{e}\t{name}\n")

    # Optional 3-way comparison with vg_giraffe when present
    vg_section = None
    vg_happy_vcf = os.path.join(work, "happy", f"{ds}_vg_giraffe.vcf.gz")
    if os.path.exists(vg_happy_vcf):
        print(f"[rescue] Parsing 3rd aligner {vg_happy_vcf} ...")
        vg_truth, vg_fps = parse_happy_vcf(vg_happy_vcf)
        vg_venn = {"SNP": Counter(), "INDEL": Counter()}
        all3 = all_keys | set(vg_truth.keys())
        for key in all3:
            t_ta = ta_truth.get(key)
            t_mm = mm_truth.get(key)
            t_vg = vg_truth.get(key)
            bvt = (t_ta or t_mm or t_vg)[0]
            ta_tp = t_ta is not None and t_ta[1] == "TP"
            mm_tp = t_mm is not None and t_mm[1] == "TP"
            vg_tp = t_vg is not None and t_vg[1] == "TP"
            if ta_tp and not vg_tp:
                vg_venn[bvt]["tagalign_tp_vg_fn"] += 1
            if vg_tp and not ta_tp:
                vg_venn[bvt]["vg_tp_tagalign_fn"] += 1
            if ta_tp and not mm_tp and not vg_tp:
                vg_venn[bvt]["tagalign_unique_over_both"] += 1
            if ta_tp and mm_tp and vg_tp:
                vg_venn[bvt]["all_three_tp"] += 1
        vg_sv_tp = parse_truvari_vcf(os.path.join(work, "sv", f"truvari_{ds}_vg_giraffe", "tp-base.vcf.gz"))
        vg_sv_fp = parse_truvari_vcf(os.path.join(work, "sv", f"truvari_{ds}_vg_giraffe", "fp.vcf.gz"))
        vg_section = {
            "small_variants_vs_vg": {k: dict(v) for k, v in vg_venn.items()},
            "vg_fp_eliminated_by_tagalign": dict(Counter(x[4] for x in (vg_fps - ta_fps))),
            "cmrg_sv_vs_vg": {
                "tagalign_tp_vg_fn": len(set(ta_sv_tp.keys()) - set(vg_sv_tp.keys())),
                "vg_tp_tagalign_fn": len(set(vg_sv_tp.keys()) - set(ta_sv_tp.keys())),
                "tagalign_unique_over_both": len(set(ta_sv_tp.keys()) - set(mm_sv_tp.keys()) - set(vg_sv_tp.keys())),
                "vg_fp_total": len(vg_sv_fp),
            },
        }

    summary = {
        "dataset": ds,
        "small_variants_venn": {k: dict(v) for k, v in venn.items()},
        "representation_audit": {k: dict(v) for k, v in representation_audit.items()},
        "tagalign_unique_tp_by_stratum": {k: dict(v) for k, v in ta_unique_by_stratum.items()},
        "minimap2_unique_tp_by_stratum": {k: dict(v) for k, v in mm_unique_by_stratum.items()},
        "false_positives_eliminated_by_tagalign": dict(fp_elim),
        "false_positives_added_by_tagalign": dict(fp_added),
        "cmrg_sv_venn": {
            "both_tp": len(both_sv_keys),
            "tagalign_only_tp": len(ta_only_sv_keys),
            "minimap2_only_tp": len(mm_only_sv_keys),
            "tagalign_fp_total": len(ta_sv_fp),
            "minimap2_fp_total": len(mm_sv_fp),
        },
        "three_way_with_vg_giraffe": vg_section,
        "tagalign_only_cmrg_svs": [r for r in sv_rows if r["category"] == "TAGALIGN_ONLY_TP"],
        "minimap2_only_cmrg_svs": [r for r in sv_rows if r["category"] == "MINIMAP2_ONLY_TP"],
        "top_25_rescued_genes": [
            {"gene": g, "net_score": net_s, **d} for g, net_s, _, d in ranked_genes[:25]
        ],
        "top_40_genes": [
            {"gene": g, "net_score": net_s, **d} for g, net_s, _, d in ranked_genes[:40]
        ],
        "sample_rescued_coding_variants": ta_unique_cds_examples[:40],
        "igv_loci": [{"chrom": c, "start": s, "end": e, "name": n} for c, s, e, n in loci],
    }

    out_json = os.path.join(out, "wgs_rescued_variants_summary.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"[rescue] Wrote {out_json}, {sv_tsv}, {genes_tsv}, {igv_bed}")
    print(json.dumps({
        "small_variants_venn": summary["small_variants_venn"],
        "cmrg_sv_venn": summary["cmrg_sv_venn"],
        "fp_eliminated_by_tagalign": summary["false_positives_eliminated_by_tagalign"],
        "top_10_genes": [x["gene"] for x in summary["top_25_rescued_genes"][:10]],
    }, indent=2))


if __name__ == "__main__":
    main()
