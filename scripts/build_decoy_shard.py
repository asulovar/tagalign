#!/usr/bin/env python3
"""
Build a 25th linear GRCh38 decoy-sink GFA (`GRCh38#0#chrUn_decoys`) from a reference FASTA.

Why:
  HPRC v1.1 pangenomes cover only the 24 primary chromosomes (chr1-22, chrX, chrY).
  Without GRCh38 decoy/unplaced/random/EBV/MT contigs, WGS reads originating from
  `hs38d1`, `chrUn_*`, `*_random`, `chrEBV`, or `chrM` are forced onto their closest
  primary-chromosome SegDup paralog, generating thousands of false-positive calls.

Contig selection policy (strict):
  - EXCLUDES primary chromosomes: `chr1..22`, `chrX`, `chrY` (already in the 24 pangenome shards)
  - EXCLUDES alternate/patch/HLA contigs: `*_alt`, `*_fix`, `HLA-*` (represented in HPRC haplotypes;
    siphoning them into a decoy sink would steal legitimate MHC/alt-haplotype reads)
  - INCLUDES true decoy/unplaced/random/viral/mitochondrial contigs:
    `chrUn_*`, `*_random`, `*_decoy`, `hs38d1`, `chrEBV`, `chrM`, `MT`, `EBV`, etc.

Usage:
  python3 scripts/build_decoy_shard.py --ref GRCh38.fa --out-gfa chrUn_decoys.gfa
"""

import argparse
import gzip
import os
import re
import sys

PRIMARY_RE = re.compile(r"^(?:chr)?(?:[1-9]|1[0-9]|2[0-2]|X|Y)$")
EXCLUDE_RE = re.compile(r"(?:_alt$|_fix$|^HLA-)", re.IGNORECASE)
VALID_DNA = str.maketrans({chr(c): "N" for c in range(256) if chr(c) not in "ACGTNacgtn"})


def is_decoy_contig(name: str) -> bool:
    if PRIMARY_RE.match(name):
        return False
    if EXCLUDE_RE.search(name):
        return False
    return True


def open_fasta(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def iter_fasta(path: str):
    name = None
    chunks = []
    with open_fasta(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def main() -> int:
    ap = argparse.ArgumentParser(description="Extract linear GRCh38 decoy-sink GFA for TagAlign WGS")
    ap.add_argument("--ref", required=True, help="Path to reference FASTA (.fa or .fa.gz)")
    ap.add_argument("--out-gfa", required=True, help="Output GFA path (e.g. chrUn_decoys.gfa)")
    ap.add_argument("--contig-name", default="chrUn_decoys", help="Walk contig name (default: chrUn_decoys)")
    ap.add_argument("--spacer-n", type=int, default=1000, help="Number of N bases between concatenated decoys (default: 1000)")
    ap.add_argument("--min-len", type=int, default=200, help="Minimum decoy contig length to include (default: 200)")
    args = ap.parse_args()

    os.makedirs(os.path.dirname(os.path.abspath(args.out_gfa)), exist_ok=True)

    included = []
    skipped_primary = 0
    skipped_alt_hla = 0
    skipped_short = 0
    total_bp = 0

    spacer_seq = "N" * max(1, args.spacer_n)
    node_id = 1
    walk_nodes = []

    with open(args.out_gfa, "w") as out:
        out.write("H\tVN:Z:1.1\n")

        for cname, raw_seq in iter_fasta(args.ref):
            if PRIMARY_RE.match(cname):
                skipped_primary += 1
                continue
            if EXCLUDE_RE.search(cname):
                skipped_alt_hla += 1
                continue
            if len(raw_seq) < args.min_len:
                skipped_short += 1
                continue

            seq = raw_seq.translate(VALID_DNA).upper()
            # Keep individual S segments <= 500 kb so GFA lines stay compact and fast to parse
            chunk_size = 500_000
            if walk_nodes:
                out.write(f"S\t{node_id}\t{spacer_seq}\n")
                walk_nodes.append(f">{node_id}")
                node_id += 1
                total_bp += len(spacer_seq)
            for off in range(0, len(seq), chunk_size):
                sub = seq[off : off + chunk_size]
                out.write(f"S\t{node_id}\t{sub}\n")
                walk_nodes.append(f">{node_id}")
                node_id += 1
                total_bp += len(sub)
            included.append((cname, len(seq)))

        if not included:
            print(
                f"ERROR: No non-primary decoy contigs found in {args.ref} "
                f"(primary={skipped_primary}, alt/HLA={skipped_alt_hla}, short={skipped_short})",
                file=sys.stderr,
            )
            return 1

        walk_str = "".join(walk_nodes)
        out.write(f"W\tGRCh38\t0\t{args.contig_name}\t0\t{total_bp}\t{walk_str}\n")

    print(
        f"[build_decoy_shard] Wrote {args.out_gfa}: "
        f"included={len(included)} contigs ({total_bp / 1e6:.2f} Mbp total w/ {args.spacer_n}bp N-spacers), "
        f"skipped_primary={skipped_primary}, skipped_alt_hla={skipped_alt_hla}, skipped_short={skipped_short}"
    )
    sample_names = ", ".join(c for c, _ in included[:8])
    print(f"[build_decoy_shard] Sample included contigs: {sample_names}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
