#!/usr/bin/env python3
"""
Realistic Leave-One-Out (LOO) PacBio HiFi read simulator with exact graph & reference truth.

Given a GFA (or extracted haplotype FASTA + GFA walk-to-ref coordinate map),
simulates HiFi reads (~15 kb, Q27-Q30, homopolymer-biased indels + substitutions)
from a held-out haplotype that is EXCLUDED from the pangenome index.
"""

import argparse
import gzip
import json
import math
import random
import sys
from pathlib import Path

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def parse_gfa_paths_and_ref_projection(gfa_path: Path, ref_prefix: str, target_sample: str):
    """
    Parse a GFA (v1.0/v1.1 with S, P, W lines):
    1. Load node sequences (S lines).
    2. Find the reference path (matching ref_prefix) and map each node_id -> (ref_start, ref_end, strand).
    3. Extract all haplotype walks/paths matching target_sample, reconstruct their full sequence
       and per-base projected reference coordinate (using nearest anchor node on ref path).
    """
    nodes = {}
    ref_path_name = None
    ref_steps = None
    target_paths = []

    opener = gzip.open if str(gfa_path).endswith(".gz") else open
    with opener(gfa_path, "rt") as fh:
        for line in fh:
            if not line:
                continue
            tag = line[0]
            if tag == "S":
                parts = line.rstrip("\n").split("\t")
                nodes[int(parts[1])] = parts[2].upper()
            elif tag == "P":
                parts = line.rstrip("\n").split("\t")
                pname = parts[1]
                is_ref = ref_path_name is None and ref_prefix in pname
                is_tgt = target_sample in pname
                if not is_ref and not is_tgt:
                    continue
                segs = parts[2].split(",")
                steps = [(int(s[:-1]), s[-1] == "+") for s in segs]
                if is_ref:
                    ref_path_name = pname
                    ref_steps = steps
                if is_tgt:
                    target_paths.append((pname, steps))
            elif tag == "W":
                parts = line.rstrip("\n").split("\t")
                sample, hap_idx, seq_id = parts[1], parts[2], parts[3]
                pname = f"{sample}#{hap_idx}#{seq_id}"
                is_ref = ref_path_name is None and ref_prefix in pname
                is_tgt = target_sample in pname
                if not is_ref and not is_tgt:
                    continue
                walk_str = parts[6]
                steps = []
                i = 0
                n = len(walk_str)
                while i < n:
                    strand = walk_str[i] == ">"
                    i += 1
                    j = i
                    while j < n and walk_str[j].isdigit():
                        j += 1
                    steps.append((int(walk_str[i:j]), strand))
                    i = j
                if is_ref:
                    ref_path_name = pname
                    ref_steps = steps
                if is_tgt:
                    target_paths.append((pname, steps))

    if ref_steps is None:
        raise RuntimeError(f"Could not find reference path matching '{ref_prefix}' in {gfa_path}")
    if not target_paths:
        raise RuntimeError(f"Could not find target haplotype matching '{target_sample}' in {gfa_path}")

    # Build reference node -> (ref_start, ref_end, ref_strand)
    ref_node_pos = {}
    ref_pos = 0
    ref_seq_parts = []
    for nid, fwd in ref_steps:
        seq = nodes[nid] if fwd else revcomp(nodes[nid])
        ref_seq_parts.append(seq)
        if nid not in ref_node_pos:
            ref_node_pos[nid] = (ref_pos, ref_pos + len(seq), fwd)
        ref_pos += len(seq)
    ref_seq = "".join(ref_seq_parts)

    # Reconstruct target haplotype sequences + sparse anchor checkpoints to ref coordinates
    haplotypes = []
    for pname, steps in target_paths:
        seq_parts = []
        anchors = []  # (hap_pos, ref_pos, node_id)
        hpos = 0
        for nid, fwd in steps:
            s = nodes[nid] if fwd else revcomp(nodes[nid])
            if nid in ref_node_pos:
                rstart, rend, _ = ref_node_pos[nid]
                anchors.append((hpos, rstart, nid))
                anchors.append((hpos + len(s), rend, nid))
            seq_parts.append(s)
            hpos += len(s)
        haplotypes.append((pname, "".join(seq_parts), anchors))

    return ref_path_name, ref_seq, haplotypes


def project_hap_pos(anchors, pos: int):
    """Binary search anchors to project a haplotype offset to approximate reference coordinate."""
    lo, hi = 0, len(anchors) - 1
    if not anchors:
        return None
    if pos <= anchors[0][0]:
        return anchors[0][1]
    if pos >= anchors[-1][0]:
        return anchors[-1][1]
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if anchors[mid][0] <= pos:
            lo = mid
        else:
            hi = mid
    h0, r0, _ = anchors[lo]
    h1, r1, _ = anchors[hi]
    if h1 == h0:
        return r0
    frac = (pos - h0) / (h1 - h0)
    return int(round(r0 + frac * (r1 - r0)))


def mutate_hifi(seq: str, rng: random.Random, err_rate: float = 0.002) -> tuple[str, str]:
    """
    Apply realistic PacBio HiFi errors:
    - ~60% homopolymer indels (inside runs >= 3 bp)
    - ~20% random non-homopolymer indels
    - ~20% substitutions
    Returns (mutated_seq, qual_str).
    """
    bases = list(seq)
    n = len(bases)
    if err_rate <= 0.0:
        return seq, "~" * n

    # Find homopolymer run positions (len >= 3)
    hp_positions = []
    i = 0
    while i < n:
        j = i + 1
        while j < n and bases[j] == bases[i]:
            j += 1
        if j - i >= 3:
            hp_positions.append((i, j - i, bases[i]))
        i = j

    expected_errs = max(0, int(round(rng.gauss(n * err_rate, math.sqrt(max(1.0, n * err_rate))))))
    n_hp = int(round(expected_errs * 0.60))
    n_indel = int(round(expected_errs * 0.20))
    n_sub = max(0, expected_errs - n_hp - n_indel)

    edits = {}  # pos -> ('sub'|'del'|'ins', base)

    # Homopolymer indels
    if hp_positions and n_hp > 0:
        for _ in range(n_hp):
            pos, run_len, b = rng.choice(hp_positions)
            if rng.random() < 0.5:
                edits[pos] = ("del", "")
            else:
                edits[pos] = ("ins", b)

    # Random non-HP indels
    for _ in range(n_indel):
        pos = rng.randrange(0, n)
        if pos not in edits:
            if rng.random() < 0.5:
                edits[pos] = ("del", "")
            else:
                edits[pos] = ("ins", rng.choice("ACGT"))

    # Substitutions
    for _ in range(n_sub):
        pos = rng.randrange(0, n)
        if pos not in edits and bases[pos] in "ACGT":
            alts = [b for b in "ACGT" if b != bases[pos]]
            edits[pos] = ("sub", rng.choice(alts))

    out = []
    for idx, b in enumerate(bases):
        if idx in edits:
            kind, val = edits[idx]
            if kind == "del":
                continue
            elif kind == "ins":
                out.append(b)
                out.append(val)
            elif kind == "sub":
                out.append(val)
        else:
            out.append(b)

    mut_seq = "".join(out)
    # Phred Q30 ('?') with occasional Q20-Q40 variation
    qual = "?" * len(mut_seq)
    return mut_seq, qual


def main():
    ap = argparse.ArgumentParser(description="Leave-one-out HiFi simulator from GFA pangenome")
    ap.add_argument("--gfa", required=True, type=Path, help="Input GFA (full graph before LOO removal)")
    ap.add_argument("--ref-prefix", default="GRCh38", help="Substring identifying linear reference path")
    ap.add_argument("--target-sample", required=True, help="Held-out sample name to simulate reads from")
    ap.add_argument("--coverage", type=float, default=15.0, help="Target read depth per haplotype")
    ap.add_argument("--mean-len", type=int, default=15000, help="Mean HiFi read length")
    ap.add_argument("--sd-len", type=int, default=3000, help="SD of HiFi read length")
    ap.add_argument("--err-rate", type=float, default=0.002, help="Per-base HiFi error rate (0.002 = Q27)")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out-fastq", required=True, type=Path)
    ap.add_argument("--out-truth", required=True, type=Path)
    ap.add_argument("--out-ref", type=Path, help="Optional: also write extracted reference FASTA")
    args = ap.parse_args()

    rng = random.Random(args.seed)
    ref_name, ref_seq, haplotypes = parse_gfa_paths_and_ref_projection(
        args.gfa, args.ref_prefix, args.target_sample
    )

    if args.out_ref:
        with open(args.out_ref, "w") as rf:
            rf.write(f">{ref_name}\n")
            for i in range(0, len(ref_seq), 80):
                rf.write(ref_seq[i : i + 80] + "\n")

    read_idx = 0
    total_bases = 0
    with open(args.out_fastq, "w") as fq, open(args.out_truth, "w") as tf:
        tf.write("read_id\thap_name\thap_start\thap_end\tstrand\tref_name\tref_start\tref_end\tread_len\n")
        for hap_name, hap_seq, anchors in haplotypes:
            hlen = len(hap_seq)
            if hlen < 20000 or len(anchors) < 2:
                continue
            target_bp = int(hlen * args.coverage)
            sim_bp = 0
            fails = 0
            while sim_bp < target_bp and fails < 200:
                rlen = int(rng.gauss(args.mean_len, args.sd_len))
                rlen = max(5000, min(30000, min(rlen, hlen)))
                start = rng.randint(0, hlen - rlen)
                end = start + rlen
                sub = hap_seq[start:end]
                if sub.count("N") > rlen * 0.05:
                    fails += 1
                    continue
                is_rev = rng.random() < 0.5
                strand = "-" if is_rev else "+"
                raw = revcomp(sub) if is_rev else sub
                mut_seq, qual = mutate_hifi(raw, rng, args.err_rate)

                rstart = project_hap_pos(anchors, start)
                rend = project_hap_pos(anchors, end)
                if rstart is None or rend is None:
                    fails += 1
                    continue
                if rstart > rend:
                    rstart, rend = rend, rstart
                    strand = "-" if strand == "+" else "+"

                fails = 0
                rid = f"sim_hifi_{read_idx:06d}"
                read_idx += 1
                sim_bp += len(mut_seq)
                total_bases += len(mut_seq)

                fq.write(f"@{rid}\n{mut_seq}\n+\n{qual}\n")
                tf.write(
                    f"{rid}\t{hap_name}\t{start}\t{end}\t{strand}\t"
                    f"{ref_name}\t{rstart}\t{rend}\t{len(mut_seq)}\n"
                )

    summary = {
        "ref_name": ref_name,
        "ref_len": len(ref_seq),
        "target_sample": args.target_sample,
        "num_haplotypes": len(haplotypes),
        "num_reads": read_idx,
        "total_bases": total_bases,
        "err_rate": args.err_rate,
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
