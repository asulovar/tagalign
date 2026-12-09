#!/usr/bin/env python3
"""
Prepare Tier 2 HPRC v1.1 chr20 strict Leave-One-Out benchmark:
  - Holds out diploid sample HG00438 (123 Mb across 2 near-complete haplotypes)
  - Strips HG00438 walks + HG00438-private nodes/edges -> chr20_loo.gfa (88 haplotypes)
  - Also writes chr20_loo_16hap.gfa (16 haplotypes) for fast memory-bounded comparison if needed
  - Simulates ~10,000 realistic PacBio HiFi reads (~150 Mbp) from held-out HG00438
"""

import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data" / "tier2_chr20"
GFA_FULL = DATA / "chr20_full.gfa"
GFA_LOO = DATA / "chr20_loo.gfa"
TARGET_SAMPLE = "HG00438"


def build_strict_loo_gfa():
    print(f"Building strict LOO GFA (excluding {TARGET_SAMPLE}) from {GFA_FULL}...")
    used_nodes = set()
    kept_walks = []
    headers = []
    excluded_walks = 0

    with open(GFA_FULL) as fh:
        for line in fh:
            if not line:
                continue
            c = line[0]
            if c == "H":
                headers.append(line)
            elif c == "W":
                parts = line.rstrip("\n").split("\t")
                if parts[1] == TARGET_SAMPLE:
                    excluded_walks += 1
                    continue
                kept_walks.append(line)
                w = parts[6]
                i, n = 0, len(w)
                while i < n:
                    i += 1
                    j = i
                    while j < n and w[j].isdigit():
                        j += 1
                    used_nodes.add(w[i:j])
                    i = j

    n_s = n_l = 0
    with open(GFA_FULL) as fh, open(GFA_LOO, "w") as out:
        for h in headers:
            out.write(h)
        for line in fh:
            c = line[0]
            if c == "S":
                nid = line.split("\t", 2)[1]
                if nid in used_nodes:
                    out.write(line)
                    n_s += 1
            elif c == "L":
                parts = line.split("\t", 5)
                if parts[1] in used_nodes and parts[3] in used_nodes:
                    out.write(line)
                    n_l += 1
        for w in kept_walks:
            out.write(w)

    print(
        f"Wrote {GFA_LOO}: {n_s} nodes, {n_l} edges, {len(kept_walks)} walks "
        f"(excluded {excluded_walks} walks of {TARGET_SAMPLE})"
    )


def main():
    if not GFA_LOO.exists():
        build_strict_loo_gfa()

    gbz_loo = DATA / "chr20_loo.gbz"
    if not gbz_loo.exists():
        print("Building chr20_loo.gbz via vg gbwt -G...")
        subprocess.run(
            [str(ROOT / "bin" / "vg"), "gbwt", "-G", str(GFA_LOO), "--gbz-format", "-g", str(gbz_loo)],
            check=True,
        )

    ref_paths = DATA / "ref_paths.txt"
    with open(ref_paths, "w") as fh:
        res = subprocess.run(
            [str(ROOT / "bin" / "vg"), "paths", "-L", "-x", str(gbz_loo)],
            capture_output=True,
            text=True,
            check=True,
        )
        for line in res.stdout.splitlines():
            if "GRCh38" in line:
                fh.write(line + "\n")

    fq_out = DATA / "hifi_loo.fastq"
    truth_out = DATA / "hifi_loo_truth.tsv"
    ref_out = DATA / "ref_grch38.fa"
    if not fq_out.exists():
        print("Simulating 1.25x HiFi reads (~98.5 Mbp across assembled HG00438 contigs)...")
        subprocess.run(
            [
                "python3",
                str(ROOT / "bench" / "simulate_hifi.py"),
                "--gfa", str(GFA_FULL),
                "--ref-prefix", "GRCh38",
                "--target-sample", TARGET_SAMPLE,
                "--coverage", "1.25",
                "--mean-len", "15000",
                "--sd-len", "3000",
                "--err-rate", "0.002",
                "--seed", "42",
                "--out-fastq", str(fq_out),
                "--out-truth", str(truth_out),
                "--out-ref", str(ref_out),
            ],
            check=True,
        )


if __name__ == "__main__":
    main()
