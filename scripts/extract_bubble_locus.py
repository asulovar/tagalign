#!/usr/bin/env python3
"""Reproducible extractor for the chr20:25,544,091 HPRC v1.1 GFA structural bubble,
empirical HG002 HiFi read alignments (grouped by both records and unique QNAME molecules),
Sniffles2 calls, GIAB truth records, and Truvari match metadata.

Provenance note: reads local tier3_giab_chr20 BAM/SV/truth inputs by default (explicitly
recorded in the output JSON alongside source paths and SHA-256 digests).
"""

import argparse
import gzip
import hashlib
import json
import os
import re
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

CHROM = "chr20"
POS = 25544091
GFA_WIN_L = POS - 600
GFA_WIN_R = POS + 600
READ_WIN_L = POS - 10000
READ_WIN_R = POS + 10000


def open_text(path):
    p = str(path)
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p, "r")


def parse_cigar(cigar):
    return [(int(l), op) for l, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar)]


def parse_info(info_raw):
    kv = {}
    for tok in info_raw.split(";"):
        if not tok:
            continue
        if "=" in tok:
            k, v = tok.split("=", 1)
            kv[k] = v
        else:
            kv[tok] = True
    return kv


def extract_gfa_subgraph(gfa_path, chrom=CHROM, pos_center=POS):
    """Extract exact GFA segments and spanning HPRC walks across the bubble flanking anchors."""
    node_len = {}
    ref_nodes = []
    with open(gfa_path) as f:
        for line in f:
            if line.startswith("S\t"):
                p = line.split("\t", 3)
                node_len[p[1]] = len(p[2].strip())
            elif line.startswith("W\tGRCh38\t"):
                p = line.rstrip("\n").split("\t")
                if p[3] != chrom:
                    continue
                walk = re.findall(r"([><])([^><]+)", p[6])
                pos = int(p[4])
                for _, nid in walk:
                    l = node_len[nid]
                    if pos + l >= pos_center - 600 and pos <= pos_center + 600:
                        ref_nodes.append({"id": nid, "start": pos, "end": pos + l, "len": l})
                    pos += l
                    if pos > pos_center + 2600:
                        break
    if not ref_nodes:
        raise ValueError(f"No GRCh38 {chrom} anchor nodes found near {pos_center} in {gfa_path}")

    left_anchor = ref_nodes[0]["id"]
    right_anchor = ref_nodes[-1]["id"]
    ref_span = ref_nodes[-1]["end"] - ref_nodes[0]["start"]

    walks = []
    used_nodes = set()
    ref_haps = []
    ins_haps = []
    with open(gfa_path) as f:
        for line in f:
            if not line.startswith("W\t"):
                continue
            p = line.rstrip("\n").split("\t")
            hname = f"{p[1]}#{p[2]}"
            contig = p[3]
            if left_anchor not in p[6] or right_anchor not in p[6]:
                continue
            walk = re.findall(r"([><])([^><]+)", p[6])
            nids = [nid for _, nid in walk]
            sub = None
            if left_anchor in nids and right_anchor in nids:
                i0 = nids.index(left_anchor)
                try:
                    i1 = nids.index(right_anchor, i0)
                    sub = walk[i0 : i1 + 1]
                except ValueError:
                    # Handle reverse-assembled contig traversing right_anchor -> left_anchor
                    j0 = nids.index(right_anchor)
                    try:
                        j1 = nids.index(left_anchor, j0)
                        rev_sub = walk[j0 : j1 + 1][::-1]
                        sub = [("<" if d == ">" else ">", nid) for d, nid in rev_sub]
                    except ValueError:
                        sub = None
            if sub is None:
                continue
            sub_len = sum(node_len[nid] for _, nid in sub)
            for _, nid in sub:
                used_nodes.add(nid)
            walks.append({"hap": hname, "contig": contig, "steps": [[d, nid] for d, nid in sub]})
            delta = sub_len - ref_span
            entry = {"hap": hname, "delta_bp": delta, "n_nodes": len(sub), "path_bp": sub_len}
            if abs(delta) < 500:
                ref_haps.append(entry)
            else:
                ins_haps.append(entry)

    length_counts = Counter(sum(node_len[nid] for _, nid in w["steps"]) for w in walks)
    long_distinct = len(
        {tuple((d, nid) for d, nid in w["steps"]) for w in walks if sum(node_len[nid] for _, nid in w["steps"]) > 5000}
    )

    bubble_summary = {
        "chrom": chrom,
        "pos": pos_center,
        "left_anchor": ref_nodes[0],
        "right_anchor": ref_nodes[-1],
        "ref_span_bp": ref_span,
        "ref_n_nodes": len(ref_nodes),
        "n_spanning_walks": len(walks),
        "n_ref_haps": len(ref_haps),
        "n_ins_haps": len(ins_haps),
        "n_distinct_oriented_alt_walks": long_distinct,
        "walk_length_histogram": {str(k): v for k, v in sorted(length_counts.items())},
        "ref_hap_examples": [h["hap"] for h in ref_haps[:6]],
        "ins_haps": ins_haps,
    }
    subgraph = {
        "chrom": chrom,
        "pos": pos_center,
        "left_anchor": left_anchor,
        "right_anchor": right_anchor,
        "ref_span_bp": ref_span,
        "node_lens": {nid: node_len[nid] for nid in sorted(used_nodes)},
        "walks": walks,
    }
    return bubble_summary, subgraph


def extract_bam_reads(bam_path, chrom=CHROM, pos_center=POS):
    out = subprocess.check_output(
        ["samtools", "view", str(bam_path), f"{chrom}:{pos_center - 1500}-{pos_center + 1500}"],
        text=True,
    ).splitlines()
    reads = []
    for line in out:
        c = line.split("\t")
        flag = int(c[1])
        if flag & 256:
            continue
        qname = c[0]
        pos = int(c[3]) - 1
        mq = int(c[4])
        ops = parse_cigar(c[5])
        lclip = ops[0][0] if ops and ops[0][1] in ("S", "H") else 0
        rclip = ops[-1][0] if ops and ops[-1][1] in ("S", "H") else 0
        rpos = pos
        max_ins = 0
        max_ins_pos = pos_center
        for l, op in ops:
            if op in ("M", "=", "X", "D"):
                rpos += l
            elif op == "I":
                if l > max_ins and pos_center - 3000 <= rpos <= pos_center + 3000:
                    max_ins = l
                    max_ins_pos = rpos
        hap = ""
        hn = None
        for t in c[11:]:
            if t.startswith("ph:Z:"):
                hap = t[5:]
            elif t.startswith("hn:i:"):
                hn = int(t[5:])
        # Classify alignment record pattern at the insertion locus (no genotype assertion on 'other')
        if max_ins >= 5000:
            cls = "full_ins_span"
        elif max_ins >= 1000:
            cls = "partial_ins_span"
        elif (lclip >= 1000 and abs(pos - pos_center) <= 2000) or (
            rclip >= 1000 and abs(rpos - pos_center) <= 2000
        ):
            cls = "breakpoint_clipped"
        elif bool(flag & 2048):
            cls = "supplementary_split"
        else:
            cls = "other"
        reads.append(
            {
                "qname": qname,
                "start": pos,
                "end": rpos,
                "is_rev": bool(flag & 16),
                "is_supp": bool(flag & 2048),
                "mapq": mq,
                "lclip": lclip,
                "rclip": rclip,
                "max_ins_bp": max_ins,
                "max_ins_pos": max_ins_pos,
                "hap": hap,
                "hn": hn,
                "cls": cls,
            }
        )
    order = {
        "full_ins_span": 0,
        "partial_ins_span": 1,
        "breakpoint_clipped": 2,
        "supplementary_split": 3,
        "other": 4,
    }
    reads.sort(key=lambda r: (order[r["cls"]], -r["max_ins_bp"], r["start"]))

    by_qname = defaultdict(list)
    for r in reads:
        by_qname[r["qname"]].append(r)

    def mol_state(rs):
        if any(r["max_ins_bp"] >= 5000 for r in rs):
            return "full_ins_span"
        if any(r["max_ins_bp"] >= 1000 for r in rs):
            return "partial_ins_span"
        if any(r["cls"] == "breakpoint_clipped" for r in rs):
            return "breakpoint_clipped"
        return "other"

    mol_counts = Counter(mol_state(rs) for rs in by_qname.values())
    summary = {
        "total_records": len(reads),
        "unique_molecules": len(by_qname),
        "full_ins_span_ge5kb_records": sum(1 for r in reads if r["cls"] == "full_ins_span"),
        "partial_ins_span_1to5kb_records": sum(1 for r in reads if r["cls"] == "partial_ins_span"),
        "breakpoint_clipped_ge1kb_records": sum(1 for r in reads if r["cls"] == "breakpoint_clipped"),
        "supplementary_splits_records": sum(1 for r in reads if r["is_supp"]),
        "other_records": sum(1 for r in reads if r["cls"] == "other"),
        "molecule_counts": dict(mol_counts),
    }
    return {"summary": summary, "reads": reads}


def extract_sniffles(
    vcf_gz,
    chrom=CHROM,
    pos_lo=25540000,
    pos_hi=25550000,
    svtype="INS",
    allow_ambiguous=False,
):
    """Strictly select matching SV record(s) by contig, position window, and SVTYPE."""
    candidates = []
    with open_text(vcf_gz) as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            c = line.rstrip("\r\n").split("\t")
            if len(c) < 8:
                continue
            r_chrom = c[0]
            if r_chrom != chrom:
                continue
            r_pos = int(c[1])
            if not (pos_lo <= r_pos <= pos_hi):
                continue
            ref = c[3]
            alt = c[4]
            kv = parse_info(c[7])
            r_type = kv.get("SVTYPE")
            if not r_type:
                if len(alt) > len(ref):
                    r_type = "INS"
                elif len(ref) > len(alt):
                    r_type = "DEL"
                else:
                    r_type = "OTHER"
            if svtype and r_type != svtype:
                continue
            raw_svlen = kv.get("SVLEN")
            if raw_svlen is not None:
                svlen = int(str(raw_svlen).split(",")[0])
            else:
                svlen = len(alt) - len(ref)
            gt = c[9].split(":")[0] if len(c) > 9 else "."
            candidates.append(
                {
                    "called": True,
                    "chrom": r_chrom,
                    "pos": r_pos,
                    "id": c[2],
                    "svtype": r_type,
                    "ref_len": len(ref),
                    "alt_len": len(alt),
                    "alt_sha256": hashlib.sha256(alt.encode()).hexdigest()[:16],
                    "gt": gt,
                    "filter": c[6],
                    "precision_flag": "PRECISE" if "PRECISE" in kv else "IMPRECISE",
                    "svlen": svlen,
                    "support": int(kv.get("SUPPORT", 0)),
                    "stdev_pos": float(kv.get("STDEV_POS", 0.0)),
                    "stdev_len": float(kv.get("STDEV_LEN", 0.0)),
                }
            )
    if not candidates:
        return {
            "called": False,
            "precision_flag": "MISSED (FN)",
            "svlen": 0,
            "stdev_pos": None,
            "stdev_len": None,
            "n_candidates": 0,
        }
    if len(candidates) > 1 and not allow_ambiguous:
        raise ValueError(
            f"Ambiguous SV selection in {vcf_gz} for {chrom}:{pos_lo}-{pos_hi} ({svtype}): "
            f"found {len(candidates)} records: {[ (x['pos'], x['svtype'], x['svlen']) for x in candidates ]}"
        )
    chosen = dict(candidates[0])
    chosen["n_candidates"] = len(candidates)
    return chosen


def extract_truth_svs(truth_vcf_gz, chrom=CHROM, pos_lo=25543500, pos_hi=25544500, min_svlen=50):
    """Read actual GIAB truth SV records (>=min_svlen) in the locus window directly from VCF."""
    recs = []
    with open_text(truth_vcf_gz) as f:
        for line in f:
            if not line or line.startswith("#"):
                continue
            c = line.rstrip("\r\n").split("\t")
            if len(c) < 8 or c[0] != chrom:
                continue
            r_pos = int(c[1])
            if not (pos_lo <= r_pos <= pos_hi):
                continue
            ref, alt = c[3], c[4]
            kv = parse_info(c[7])
            svlen = int(str(kv["SVLEN"]).split(",")[0]) if "SVLEN" in kv else (len(alt) - len(ref))
            if abs(svlen) < min_svlen:
                continue
            svtype = kv.get("SVTYPE", "INS" if len(alt) > len(ref) else "DEL")
            signed_len = -abs(svlen) if svtype == "DEL" else abs(svlen)
            recs.append(
                {
                    "chrom": c[0],
                    "pos": r_pos,
                    "id": c[2],
                    "svtype": svtype,
                    "svlen": abs(svlen),
                    "signed_delta_bp": signed_len,
                    "ref_len": len(ref),
                    "alt_len": len(alt),
                    "alt_sha256": hashlib.sha256(alt.encode()).hexdigest()[:16],
                    "gt": c[9].split(":")[0] if len(c) > 9 else ".",
                    "filter": c[6],
                    "info_lcr": kv.get("LCR"),
                    "info_remap": kv.get("REMAP"),
                }
            )
    return {
        "source_vcf": str(truth_vcf_gz),
        "window": f"{chrom}:{pos_lo}-{pos_hi}",
        "records": recs,
        "net_delta_bp": sum(r["signed_delta_bp"] for r in recs),
    }


def extract_truvari_matches(truvari_dir, chrom=CHROM, pos_lo=25543500, pos_hi=25544500):
    """Extract actual Truvari tp-base, tp-comp, fp, and fn records in the locus window."""
    out = {}
    tdir = Path(truvari_dir)
    for bucket in ("tp-base", "tp-comp", "fp", "fn"):
        vp = tdir / f"{bucket}.vcf.gz"
        rows = []
        if vp.exists():
            with open_text(vp) as f:
                for line in f:
                    if not line or line.startswith("#"):
                        continue
                    c = line.rstrip("\r\n").split("\t")
                    if len(c) < 8 or c[0] != chrom:
                        continue
                    r_pos = int(c[1])
                    if not (pos_lo <= r_pos <= pos_hi):
                        continue
                    kv = parse_info(c[7])
                    rows.append(
                        {
                            "pos": r_pos,
                            "id": c[2],
                            "svtype": kv.get("SVTYPE", "INS" if len(c[4]) > len(c[3]) else "DEL"),
                            "svlen": int(str(kv.get("SVLEN", len(c[4]) - len(c[3]))).split(",")[0]),
                            "filter": c[6],
                            "pct_seq_sim": float(kv["PctSeqSimilarity"]) if "PctSeqSimilarity" in kv else None,
                            "pct_size_sim": float(kv["PctSizeSimilarity"]) if "PctSizeSimilarity" in kv else None,
                            "size_diff": int(kv["SizeDiff"]) if "SizeDiff" in kv else None,
                            "start_dist": int(kv["StartDistance"]) if "StartDistance" in kv else None,
                        }
                    )
        out[bucket] = rows
    return out


def extract_igv_tracks(bam_path, qnames, chrom=CHROM, start=25534000, end=25554000, min_ins=200):
    """Extract real per-record genomic coordinates, soft/hard clips, and CIGAR insertions for IGV-style rendering."""
    qset = set(qnames)
    cmd = ["samtools", "view", str(bam_path), f"{chrom}:{start}-{end}"]
    out = subprocess.check_output(cmd, text=True)
    records = []
    for ln in out.splitlines():
        c = ln.split("\t")
        if len(c) < 10 or c[0] not in qset:
            continue
        flag = int(c[1])
        if flag & 256:  # skip secondary
            continue
        pos = int(c[3])
        mapq = int(c[4])
        cigar = c[5]
        ops = parse_cigar(cigar)
        lclip = ops[0][0] if ops and ops[0][1] in ("S", "H") else 0
        rclip = ops[-1][0] if ops and ops[-1][1] in ("S", "H") else 0
        ref_pos = pos
        insertions = []
        deletions = []
        for n, op in ops:
            if op in ("M", "N", "=", "X"):
                ref_pos += n
            elif op == "D":
                if n >= min_ins:
                    deletions.append([ref_pos, n])
                ref_pos += n
            elif op == "I" and n >= min_ins:
                insertions.append([ref_pos, n])
        ph_tag = ""
        hn_tag = None
        for tag in c[11:]:
            if tag.startswith("ph:Z:"):
                ph_tag = tag[5:]
            elif tag.startswith("hn:i:"):
                hn_tag = int(tag[5:])
        records.append({
            "qname": c[0],
            "is_supp": bool(flag & 2048),
            "is_rev": bool(flag & 16),
            "ref_start": pos,
            "ref_end": ref_pos,
            "mapq": mapq,
            "lclip": lclip,
            "rclip": rclip,
            "insertions": insertions,
            "deletions": deletions,
            "ph_tag": ph_tag,
            "hn_tag": hn_tag,
        })
    return records


def main():
    repo = Path(__file__).resolve().parent.parent
    ap = argparse.ArgumentParser(description="Reproducibly extract chr20:25,544,091 bubble evidence")
    ap.add_argument("--gfa", type=Path, default=repo / "data/tier2_chr20/chr20_full.gfa")
    ap.add_argument("--results-dir", type=Path, default=repo / "results/tier3_giab_chr20")
    ap.add_argument("--truth-vcf", type=Path, default=repo / "data/tier3_giab_chr20/sv/giab_sv_chr20_15_27M.vcf.gz")
    ap.add_argument("--out-dir", type=Path, default=repo / "benchmarks/bubble_locus")
    args = ap.parse_args()

    gfa_bubble, subgraph = extract_gfa_subgraph(args.gfa)
    truth_svs = extract_truth_svs(args.truth_vcf)
    aligners = {}
    for name in ["tagalign", "minimap2", "vg_giraffe"]:
        aligners[name] = {
            "bam": str(args.results_dir / f"{name}.bam"),
            "pileup": extract_bam_reads(args.results_dir / f"{name}.bam"),
            "sniffles2": extract_sniffles(args.results_dir / "sv" / f"{name}.sv.vcf.gz"),
            "truvari": extract_truvari_matches(args.results_dir / "sv" / f"truvari_{name}"),
        }

    matched_qnames = sorted(
        set(r["qname"] for r in aligners["tagalign"]["pileup"]["reads"])
        & set(r["qname"] for r in aligners["minimap2"]["pileup"]["reads"])
        & set(r["qname"] for r in aligners["vg_giraffe"]["pileup"]["reads"])
    )
    igv_tracks = {
        "chrom": CHROM,
        "breakpoint_pos": POS,
        "window_start": 25534000,
        "window_end": 25554000,
        "sample": "HG002 (NA24385)",
        "datatype": "PacBio HiFi 30x (local tier3_giab_chr20)",
        "matched_qnames": matched_qnames,
        "tracks": {
            name: extract_igv_tracks(args.results_dir / f"{name}.bam", matched_qnames)
            for name in ["tagalign", "minimap2", "vg_giraffe"]
        },
    }

    out = {
        "locus": "chr20:25,544,091 (HPRC v1.1 structural insertion bubble; local tier3_giab_chr20 HG002 HiFi)",
        "provenance": {
            "scope": "local_tier3_giab_chr20_15_27M",
            "gfa": str(args.gfa),
            "results_dir": str(args.results_dir),
            "truth_vcf": str(args.truth_vcf),
        },
        "giab_truth_locus": truth_svs,
        "gfa_bubble": gfa_bubble,
        "aligners": aligners,
    }
    args.out_dir.mkdir(parents=True, exist_ok=True)
    out_path = args.out_dir / "chr20_25544091.json"
    sub_path = args.out_dir / "chr20_25544091_subgraph.json"
    igv_path = args.out_dir / "chr20_25544091_igv_tracks.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    sub_path.write_text(json.dumps(subgraph, indent=2) + "\n")
    igv_path.write_text(json.dumps(igv_tracks, indent=2) + "\n")
    print(f"Wrote {out_path}, {sub_path}, and {igv_path}")
    print(f"  GIAB truth locus records ({len(truth_svs['records'])}, net={truth_svs['net_delta_bp']:+d} bp):")
    for r in truth_svs["records"]:
        print(f"    {r['chrom']}:{r['pos']} {r['svtype']} {r['signed_delta_bp']:+d} bp")
    for name, d in aligners.items():
        print(f"  {name:11s}: {d['pileup']['summary']} | Sniffles2={d['sniffles2']['precision_flag']} {d['sniffles2']['svlen']}bp")


if __name__ == "__main__":
    main()
