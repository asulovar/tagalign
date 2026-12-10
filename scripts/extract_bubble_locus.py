#!/usr/bin/env python3
"""Extract exact empirical HPRC GFA bubble topology + real HG002 HiFi read pileups
at chr20:25,544,091 (+8,374 bp structural insertion bubble) across TagAlign, minimap2,
and vg giraffe into a reproducible JSON file in benchmarks/ for publication Figure 6."""

import json
import os
import re
import subprocess

POS = 25544091
GFA_WIN_L = POS - 600
GFA_WIN_R = POS + 600
READ_WIN_L = POS - 10000
READ_WIN_R = POS + 10000


def parse_cigar(cigar):
    return [(int(l), op) for l, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar)]


def extract_gfa_bubble(gfa_path):
    node_len = {}
    ref_nodes = []
    with open(gfa_path) as f:
        for line in f:
            if line.startswith("S\t"):
                p = line.split("\t", 3)
                node_len[p[1]] = len(p[2].strip())
            elif line.startswith("W\tGRCh38\t"):
                p = line.rstrip("\n").split("\t")
                walk = re.findall(r"([><])([^><]+)", p[6])
                pos = int(p[4])
                for _, nid in walk:
                    l = node_len[nid]
                    if pos + l >= GFA_WIN_L and pos <= GFA_WIN_R:
                        ref_nodes.append({"id": nid, "start": pos, "end": pos + l, "len": l})
                    pos += l
                    if pos > GFA_WIN_R + 2000:
                        break
    left_anchor = ref_nodes[0]["id"]
    right_anchor = ref_nodes[-1]["id"]
    ref_span = ref_nodes[-1]["end"] - ref_nodes[0]["start"]

    ref_haps = []
    ins_haps = []
    with open(gfa_path) as f:
        for line in f:
            if not line.startswith("W\t"):
                continue
            p = line.rstrip("\n").split("\t")
            hname = f"{p[1]}#{p[2]}"
            if left_anchor not in p[6] or right_anchor not in p[6]:
                continue
            walk = re.findall(r"([><])([^><]+)", p[6])
            nids = [nid for _, nid in walk]
            try:
                i0 = nids.index(left_anchor)
                i1 = nids.index(right_anchor, i0)
            except ValueError:
                continue
            sub = walk[i0 : i1 + 1]
            sub_len = sum(node_len[nid] for _, nid in sub)
            delta = sub_len - ref_span
            entry = {"hap": hname, "delta_bp": delta, "n_nodes": len(sub), "path_bp": sub_len}
            if abs(delta) < 500:
                ref_haps.append(entry)
            else:
                ins_haps.append(entry)

    return {
        "chrom": "chr20",
        "pos": POS,
        "left_anchor": ref_nodes[0],
        "right_anchor": ref_nodes[-1],
        "ref_span_bp": ref_span,
        "ref_n_nodes": len(ref_nodes),
        "n_ref_haps": len(ref_haps),
        "n_ins_haps": len(ins_haps),
        "ref_hap_examples": [h["hap"] for h in ref_haps[:6]],
        "ins_haps": ins_haps,
    }


def extract_bam_reads(bam_path):
    out = subprocess.check_output(
        f"samtools view {bam_path} chr20:{POS-1500}-{POS+1500}", shell=True, text=True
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
        max_ins_pos = POS
        for l, op in ops:
            if op in ("M", "=", "X", "D"):
                rpos += l
            elif op == "I":
                if l > max_ins and POS - 3000 <= rpos <= POS + 3000:
                    max_ins = l
                    max_ins_pos = rpos
        hap = ""
        hn = None
        for t in c[11:]:
            if t.startswith("ph:Z:"):
                hap = t[5:]
            elif t.startswith("hn:i:"):
                hn = int(t[5:])
        # Classify read status at the +8.4 kb insertion locus
        if max_ins >= 5000:
            cls = "full_ins_span"
        elif max_ins >= 1000:
            cls = "partial_ins_span"
        elif (lclip >= 1000 and abs(pos - POS) <= 2000) or (rclip >= 1000 and abs(rpos - POS) <= 2000):
            cls = "breakpoint_clipped"
        elif bool(flag & 2048):
            cls = "supplementary_split"
        else:
            cls = "ref_allele"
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
    # Sort for clean IGV-style visual stacking: full_ins -> partial_ins -> clipped/supp -> ref_allele
    order = {
        "full_ins_span": 0,
        "partial_ins_span": 1,
        "breakpoint_clipped": 2,
        "supplementary_split": 3,
        "ref_allele": 4,
    }
    reads.sort(key=lambda r: (order[r["cls"]], -r["max_ins_bp"], r["start"]))
    summary = {
        "total_records": len(reads),
        "full_ins_span_ge5kb": sum(1 for r in reads if r["cls"] == "full_ins_span"),
        "partial_ins_span_1to5kb": sum(1 for r in reads if r["cls"] == "partial_ins_span"),
        "breakpoint_clipped_ge1kb": sum(1 for r in reads if r["cls"] == "breakpoint_clipped"),
        "supplementary_splits": sum(1 for r in reads if r["is_supp"]),
        "ref_allele_reads": sum(1 for r in reads if r["cls"] == "ref_allele"),
    }
    return {"summary": summary, "reads": reads}


def extract_sniffles(vcf_gz):
    out = subprocess.check_output(
        f"zcat {vcf_gz} | awk '!/^#/ && $2>=25540000 && $2<=25550000'", shell=True, text=True
    ).strip()
    if not out:
        return {"called": False, "precision_flag": "MISSED (FN)", "svlen": 0, "stdev_pos": None, "stdev_len": None}
    line = out.splitlines()[0]
    c = line.split("\t")
    info_raw = c[7]
    kv = {}
    for tok in info_raw.split(";"):
        if "=" in tok:
            k, v = tok.split("=", 1)
            kv[k] = v
        else:
            kv[tok] = True
    return {
        "called": True,
        "pos": int(c[1]),
        "filter": c[6],
        "precision_flag": "PRECISE" if "PRECISE" in kv else "IMPRECISE",
        "svlen": int(kv.get("SVLEN", 0)),
        "support": int(kv.get("SUPPORT", 0)),
        "stdev_pos": float(kv.get("STDEV_POS", 0.0)),
        "stdev_len": float(kv.get("STDEV_LEN", 0.0)),
    }


def main():
    gfa_bubble = extract_gfa_bubble("data/tier2_chr20/chr20_full.gfa")
    aligners = {}
    for name in ["tagalign", "minimap2", "vg_giraffe"]:
        aligners[name] = {
            "pileup": extract_bam_reads(f"results/tier3_giab_chr20/{name}.bam"),
            "sniffles2": extract_sniffles(f"results/tier3_giab_chr20/sv/{name}.sv.vcf.gz"),
        }
    out = {
        "locus": "chr20:25,544,091 (+8,374 bp HPRC structural insertion bubble in HG002)",
        "giab_truth_sv": {"chrom": "chr20", "pos": POS, "svtype": "INS", "giab_v5q_svlen": 6695},
        "gfa_bubble": gfa_bubble,
        "aligners": aligners,
    }
    os.makedirs("benchmarks/bubble_locus", exist_ok=True)
    out_path = "benchmarks/bubble_locus/chr20_25544091.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {out_path}")
    for name, d in aligners.items():
        print(f"  {name:11s}: {d['pileup']['summary']} | Sniffles2={d['sniffles2']}")


if __name__ == "__main__":
    main()
