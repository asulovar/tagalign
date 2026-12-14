#!/usr/bin/env python3
"""
Standalone base-by-base SAM CIGAR / '=' / 'X' / NM:i: / MD:Z: / SA:Z: auditor against a linear reference FASTA.
Audits primary, supplementary (2048), and secondary (256) alignments, verifies contig membership,
reference bounds, complete CIGAR parsing, reciprocal SA links, and unique primary count per QNAME.
Fails closed if zero mapped records are checked (unless --allow-empty is explicitly passed).
"""

import argparse
import re
import sys
from collections import defaultdict
from pathlib import Path

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
CIGAR_FULL_RE = re.compile(r"^(?:\d+[MIDNSHP=X])+$")
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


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


def compute_md_tag(cigar: str, seq: str, ref: str, pos0: int) -> str:
    """Compute canonical SAM MD:Z: string from CIGAR, query SEQ, and reference slice."""
    qi = 0
    ri = pos0
    tokens: list[str] = []
    match_run = 0
    for m in CIGAR_RE.finditer(cigar):
        ln = int(m.group(1))
        op = m.group(2)
        if op == "S":
            qi += ln
        elif op in ("H", "P"):
            continue
        elif op == "I":
            qi += ln
        elif op == "N":
            ri += ln
        elif op == "D":
            tokens.append(str(match_run))
            match_run = 0
            tokens.append("^" + ref[ri : ri + ln])
            ri += ln
        elif op in ("M", "=", "X"):
            for k in range(ln):
                qb = seq[qi + k]
                rb = ref[ri + k]
                if qb == rb:
                    match_run += 1
                else:
                    tokens.append(str(match_run))
                    match_run = 0
                    tokens.append(rb)
            qi += ln
            ri += ln
    tokens.append(str(match_run))
    return "".join(tokens)


def audit_sam(
    sam_path: Path,
    ref_path: Path,
    require_md: bool = False,
    allow_empty: bool = False,
) -> int:
    refs = load_fasta(ref_path)
    total = mapped = unmapped = checked = unchecked_secondary = 0
    bad_ref = bad_cigar = bad_bounds = bad_len = bad_eq = bad_x = bad_nm = bad_md = bad_sa = bad_primary = 0

    # Pass 1: collect all alignment records and primary forward-orientation sequences for secondary validation
    records: list[list[str]] = []
    primary_fwd_seq: dict[str, str] = {}
    primary_count: dict[str, int] = defaultdict(int)
    sa_index: dict[str, set[tuple[str, int, str]]] = defaultdict(set)

    with open(sam_path) as f:
        for line in f:
            if not line or line.startswith("@"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 11:
                bad_cigar += 1
                continue
            records.append(cols)
            qname = cols[0]
            flag = int(cols[1])
            if flag & 4:
                continue
            is_sec = bool(flag & 256)
            is_supp = bool(flag & 2048)
            if not is_sec and not is_supp:
                primary_count[qname] += 1
                seq = cols[9].upper()
                if seq != "*":
                    primary_fwd_seq[qname] = revcomp(seq) if (flag & 16) else seq
            if not is_sec:
                strand = "-" if (flag & 16) else "+"
                sa_index[qname].add((cols[2], int(cols[3]), strand))

    for qname, cnt in primary_count.items():
        if cnt != 1:
            bad_primary += 1

    # Pass 2: base-by-base audit of every mapped record (primary, supplementary, and secondary)
    for cols in records:
        total += 1
        qname = cols[0]
        flag = int(cols[1])
        if flag & 4:
            unmapped += 1
            continue

        mapped += 1
        rname = cols[2]
        pos1 = int(cols[3])
        pos0 = pos1 - 1
        cigar = cols[5]
        seq = cols[9].upper()
        is_sec = bool(flag & 256)

        # Strict contig check: never silently alias an unknown RNAME onto an unrelated single contig!
        ref = refs.get(rname)
        if ref is None:
            bad_ref += 1
            continue

        if pos1 < 1 or pos0 >= len(ref):
            bad_bounds += 1
            continue

        if not CIGAR_FULL_RE.match(cigar):
            bad_cigar += 1
            continue

        if seq == "*":
            if is_sec and qname in primary_fwd_seq:
                pseq = primary_fwd_seq[qname]
                seq = revcomp(pseq) if (flag & 16) else pseq
            elif is_sec:
                unchecked_secondary += 1
                continue
            else:
                bad_len += 1
                continue

        nm_tag = None
        md_tag = None
        sa_tag = None
        for tag in cols[11:]:
            if tag.startswith("NM:i:"):
                nm_tag = int(tag[5:])
            elif tag.startswith("MD:Z:"):
                md_tag = tag[5:]
            elif tag.startswith("SA:Z:"):
                sa_tag = tag[5:]

        if require_md and md_tag is None:
            bad_md += 1

        # Verify reciprocal SA:Z: links if present
        if sa_tag is not None:
            for entry in sa_tag.split(";"):
                if not entry:
                    continue
                parts = entry.split(",")
                if len(parts) < 3:
                    bad_sa += 1
                    continue
                sa_key = (parts[0], int(parts[1]), parts[2])
                if sa_key not in sa_index[qname]:
                    bad_sa += 1

        qi = 0
        ri = pos0
        calc_nm = 0
        bounds_ok = True
        for m in CIGAR_RE.finditer(cigar):
            ln = int(m.group(1))
            op = m.group(2)
            if op == "S":
                qi += ln
            elif op in ("H", "P"):
                continue
            elif op == "I":
                qi += ln
                calc_nm += ln
            elif op == "N":
                ri += ln
            elif op == "D":
                if ri + ln > len(ref):
                    bounds_ok = False
                    break
                ri += ln
                calc_nm += ln
            elif op == "=":
                if qi + ln > len(seq) or ri + ln > len(ref):
                    bounds_ok = False
                    break
                if seq[qi : qi + ln] != ref[ri : ri + ln]:
                    bad_eq += 1
                qi += ln
                ri += ln
            elif op == "X":
                if qi + ln > len(seq) or ri + ln > len(ref):
                    bounds_ok = False
                    break
                for k in range(ln):
                    if seq[qi + k] == ref[ri + k]:
                        bad_x += 1
                        break
                qi += ln
                ri += ln
                calc_nm += ln
            elif op == "M":
                if qi + ln > len(seq) or ri + ln > len(ref):
                    bounds_ok = False
                    break
                for k in range(ln):
                    if seq[qi + k] != ref[ri + k]:
                        calc_nm += 1
                qi += ln
                ri += ln

        if not bounds_ok or ri > len(ref):
            bad_bounds += 1
            continue

        if qi != len(seq):
            bad_len += 1
        if nm_tag is not None and nm_tag != calc_nm:
            bad_nm += 1
        if md_tag is not None:
            expected_md = compute_md_tag(cigar, seq, ref, pos0)
            if md_tag.upper() != expected_md.upper():
                bad_md += 1
        checked += 1

    zero_checked_fail = 1 if (not allow_empty and checked == 0) else 0
    errors = (
        bad_ref
        + bad_cigar
        + bad_bounds
        + bad_len
        + bad_eq
        + bad_x
        + bad_nm
        + bad_md
        + bad_sa
        + bad_primary
        + zero_checked_fail
    )
    print(
        f"[audit_sam] total={total} mapped={mapped} checked={checked} "
        f"unchecked_sec={unchecked_secondary} unmapped={unmapped} | "
        f"bad_ref={bad_ref} bad_cigar={bad_cigar} bad_bounds={bad_bounds} "
        f"bad_len={bad_len} bad_eq={bad_eq} bad_x={bad_x} bad_nm={bad_nm} "
        f"bad_md={bad_md} bad_sa={bad_sa} bad_primary={bad_primary}"
    )
    return 0 if errors == 0 else 1


def main():
    ap = argparse.ArgumentParser(description="Base-by-base SAM CIGAR/NM/MD/SA auditor")
    ap.add_argument("--sam", required=True, type=Path)
    ap.add_argument("--ref", required=True, type=Path)
    ap.add_argument("--require-md", action="store_true", help="Fail if any mapped record lacks MD:Z:")
    ap.add_argument("--allow-empty", action="store_true", help="Allow 0 checked mapped records")
    args = ap.parse_args()
    sys.exit(audit_sam(args.sam, args.ref, require_md=args.require_md, allow_empty=args.allow_empty))


if __name__ == "__main__":
    main()
