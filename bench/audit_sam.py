#!/usr/bin/env python3
"""
Standalone base-by-base SAM CIGAR / '=' / 'X' / NM:i: auditor against a linear reference FASTA.
Verifies that every mapped primary SAM record matches the linear reference base-for-base.
"""

import argparse
import re
import sys
from pathlib import Path

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def load_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    name = None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}


def audit_sam(sam_path: Path, ref_path: Path) -> int:
    refs = load_fasta(ref_path)
    total = mapped = unmapped = 0
    bad_len = bad_eq = bad_x = bad_nm = bad_ref = 0

    with open(sam_path) as f:
        for line in f:
            if not line or line.startswith("@"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            total += 1
            flag = int(cols[1])
            if flag & 4:
                unmapped += 1
                continue
            if flag & (256 | 2048):
                continue
            mapped += 1
            rname = cols[2]
            pos0 = int(cols[3]) - 1
            cigar = cols[5]
            seq = cols[9].upper()

            ref = refs.get(rname)
            if ref is None and len(refs) == 1:
                ref = next(iter(refs.values()))
            if ref is None:
                bad_ref += 1
                continue

            nm_tag = None
            for tag in cols[11:]:
                if tag.startswith("NM:i:"):
                    nm_tag = int(tag[5:])
                    break

            qi = 0
            ri = pos0
            calc_nm = 0
            for m in CIGAR_RE.finditer(cigar):
                ln = int(m.group(1))
                op = m.group(2)
                if op == "S":
                    qi += ln
                elif op == "H":
                    continue
                elif op == "I":
                    qi += ln
                    calc_nm += ln
                elif op == "D":
                    ri += ln
                    calc_nm += ln
                elif op == "=":
                    if seq[qi : qi + ln] != ref[ri : ri + ln]:
                        bad_eq += 1
                    qi += ln
                    ri += ln
                elif op == "X":
                    for k in range(ln):
                        if seq[qi + k] == ref[ri + k]:
                            bad_x += 1
                            break
                    qi += ln
                    ri += ln
                    calc_nm += ln
                elif op == "M":
                    for k in range(ln):
                        if seq[qi + k] != ref[ri + k]:
                            calc_nm += 1
                    qi += ln
                    ri += ln

            if qi != len(seq):
                bad_len += 1
            if nm_tag is not None and nm_tag != calc_nm:
                bad_nm += 1

    print(
        f"[audit_sam] total={total} mapped={mapped} unmapped={unmapped} | "
        f"bad_ref={bad_ref} bad_len={bad_len} bad_eq={bad_eq} bad_x={bad_x} bad_nm={bad_nm}"
    )
    return 0 if (bad_ref + bad_len + bad_eq + bad_x + bad_nm) == 0 else 1


def main():
    ap = argparse.ArgumentParser(description="Base-by-base SAM CIGAR/NM auditor")
    ap.add_argument("--sam", required=True, type=Path)
    ap.add_argument("--ref", required=True, type=Path)
    args = ap.parse_args()
    sys.exit(audit_sam(args.sam, args.ref))


if __name__ == "__main__":
    main()
