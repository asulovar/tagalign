#!/usr/bin/env python3
"""Score tandem repeat calls in a TagAlign VCF against the GIAB benchmark for HG002.

Repeats are the Tier 1 regions on chr1-22 of the GIAB tandem repeat benchmark v1.0. Two sets are
scored: repeats where at least one HG002 allele differs in length from GRCh38 by 5 bp or more
("changed"), and all of them. Each repeat has two alleles, and each allele is worth one point.

An allele is GRCh38 plus every PASS record that lies inside the repeat and that the VCF places on
that allele. No record means the GRCh38 allele, so a missed call is scored as wrong. The benchmark's
alleles are built by the same code. Records are placed by the order of the GT field, phased or not, so
an unphased 0/1 goes to the second allele; if that is the wrong one, both lengths come out wrong.

  location   Does the VCF report a change of 5 bp or more where the truth has one?
  length     Is the allele's length right: exactly, within 1 bp (the main score), within one unit?
  sequence   Is the allele's sequence identical, or at least 99% similar by edit distance?
  both       Are both alleles of the repeat within 1 bp?

The two called alleles are paired with the two true ones by length, shorter with shorter. That is the
pairing with the least total error, as in the TRGT and LongTR papers; equal lengths are paired by edit
distance. Nothing else depends on the truth.

    scripts/score_tandem_repeats.py --calls all_variants.vcf.gz --ref GRCh38.fa \\
        --truth-vcf GIABTR.HG002.benchmark.trfinfo.vcf.gz \\
        --truth-bed HG002_GRCh38_TandemRepeats_v1.0.bed.gz --out scores/hg002_hifi

`tagalign call --emit-nested-small` writes every length change around an SV-sized change on the allele it
belongs to, small ones included. Give that file as --phased-calls and a repeat is read from it alone if
it has a length change there, and from --calls otherwise; the two are never added up.

writes scores/hg002_hifi.summary.tsv and scores/hg002_hifi.repeats.tsv.gz (one row per repeat that
changed or was called as changed). Only the merged VCF of a TagAlign run is accepted, so that
the scores describe the file a run delivers; --any-file lifts that for tests and truth sets.
"""

import argparse
import bisect
import gzip
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import edlib
import pysam

MIN_CHANGE = 5          # the smallest change the benchmark is built to score
MARGIN = 1              # main length score, as in the TRGT and LongTR papers
SIMILAR = 0.99

AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
SIZES = [(5, 50, "5-49 bp"), (50, 250, "50-249 bp"), (250, 1000, "250-999 bp"),
         (1000, 5000, "1-5 kb"), (5000, None, "5 kb and over")]
# How each chromosome was used while the SV caller was developed.
CHROMOSOMES = [(1, 7, "chr1-7, not used"), (8, 10, "chr8-10, used in SV tests"),
               (11, 16, "chr11-16, errors studied"), (17, 22, "chr17-22, tuning")]
COLUMNS = ["repeats", "found", "alleles", "exact", "within_1bp", "within_1_unit",
           "sequence_identical", "sequence_99pct", "both_within_1bp", "both_exact"]


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_repeats(bed_path):
    """Tier 1 repeats of each autosome as sorted, separate (start, end) pairs."""
    repeats = defaultdict(list)
    with open_text(bed_path) as bed:
        for line in bed:
            chrom, start, end, tier = line.split()[:4]
            if tier == "Tier1" and chrom in AUTOSOMES:
                repeats[chrom].append((int(start), int(end)))
    for chrom, rows in repeats.items():
        rows.sort()
        if any(a[1] > b[0] for a, b in zip(rows, rows[1:])):
            sys.exit(f"{bed_path}: repeats overlap on {chrom}")
    return repeats


class Allele:
    """One allele of a record: its length change and, unless symbolic, its sequence."""
    __slots__ = ("change", "sequence")

    def __init__(self, ref, alt, info):
        self.change, self.sequence = 0, None
        if re.fullmatch(r"[ACGTNacgtn]+", alt):
            self.change, self.sequence = len(alt) - len(ref), alt.upper()
        elif alt == "*":
            self.sequence = ref.upper()       # deleted by another record, which carries the change
        elif svlen := re.search(r"(?:^|;)SVLEN=(-?\d+)", info):
            if alt.startswith("<DEL"):
                self.change = -abs(int(svlen[1]))
            elif alt.startswith(("<INS", "<DUP")):
                self.change = abs(int(svlen[1]))


class Calls:
    """PASS records of one VCF that lie inside a repeat, grouped by repeat."""

    def __init__(self, path, repeats):
        self.header = []
        self.records = defaultdict(list)      # (chrom, repeat start): [(start, end, allele 1, allele 2, unit)]
        starts = {chrom: [start for start, _ in rows] for chrom, rows in repeats.items()}
        with open_text(path) as vcf:
            for line in vcf:
                if line.startswith("#"):
                    self.header.append(line.rstrip("\n"))
                    continue
                chrom, pos, _, ref, alts, _, filt, info, _, sample = line.rstrip("\n").split("\t")[:10]
                if chrom not in starts or filt not in ("PASS", "."):
                    continue
                start, end = int(pos) - 1, int(pos) - 1 + len(ref)
                if "<" in alts and (stated := re.search(r"(?:^|;)END=(\d+)", info)):
                    end = max(end, int(stated[1]))
                at = bisect.bisect_right(starts[chrom], start) - 1
                if at < 0 or end > repeats[chrom][at][1]:
                    continue
                alleles = [None] + [Allele(ref, alt, info) for alt in alts.split(",")]
                genotype = re.split(r"[|/]", sample.split(":", 1)[0])
                first, second = (alleles[int(a)] if a.isdigit() else None for a in (genotype * 2)[:2])
                if first or second:
                    unit = re.search(r"(?:^|;)TRFperiod=(\d+)", info)
                    self.records[chrom, repeats[chrom][at][0]].append(
                        (start, end, first, second, int(unit[1]) if unit else None))

    def prefer(self, other):
        """Take each repeat from `other` if it has a length change there."""
        for repeat in other.records:
            if any(allele and allele.change for row in other.records[repeat] for allele in row[2:4]):
                self.records[repeat] = other.records[repeat]

    def changes(self, repeat):
        """Total length change of the two alleles."""
        rows = self.records.get(repeat, ())
        return [sum(row[i].change for row in rows if row[i]) for i in (2, 3)]

    def sequences(self, repeat, reference):
        """The two allele sequences; None where records overlap or give no sequence."""
        rows = self.records.get(repeat, ())
        return [apply_records(reference, repeat[1], [(r[0], r[1], r[i]) for r in rows if r[i]]) for i in (2, 3)]

    def unit(self, repeat):
        """Unit length of the largest annotated change (truth only), or None."""
        rows = [row for row in self.records.get(repeat, ()) if row[4]]
        return max(rows, key=lambda row: max(abs(a.change) for a in row[2:4] if a))[4] if rows else None


def apply_records(reference, origin, records):
    edits = []
    for start, end, allele in records:
        if allele.sequence is None:
            return None
        old, new = reference[start - origin:end - origin], allele.sequence
        while old and new and old[-1] == new[-1]:
            old, new = old[:-1], new[:-1]
        while old and new and old[0] == new[0]:
            old, new, start = old[1:], new[1:], start + 1
        if old or new:
            edits.append((start - origin, start - origin + len(old), new))
    out, at = [], 0
    for start, end, new in sorted(edits, key=lambda edit: edit[:2]):
        if start < at:
            return None
        out += [reference[at:start], new]
        at = end
    return "".join(out) + reference[at:]


def similarity(a, b):
    if a is None or b is None:
        return 0.0
    if a == b:
        return 1.0
    return 1 - edlib.align(a, b, task="distance")["editDistance"] / max(len(a), len(b), 1)


def score_repeat(truth, calls, repeat, reference):
    """Compare the two alleles of one repeat."""
    true, called = truth.changes(repeat), calls.changes(repeat)
    true_order = sorted((0, 1), key=lambda i: true[i])
    call_order = sorted((0, 1), key=lambda i: called[i])
    true_seq, call_seq = truth.sequences(repeat, reference), calls.sequences(repeat, reference)
    pairings = [list(zip(true_order, call_order))]
    if true[0] == true[1] or called[0] == called[1]:
        pairings.append(list(zip(true_order, call_order[::-1])))
    alike = [[similarity(true_seq[t], call_seq[c]) for t, c in pairs] for pairs in pairings]
    best = max(range(len(pairings)), key=lambda i: sum(alike[i]))
    unit = truth.unit(repeat)
    return {"true": [true[t] for t, _ in pairings[best]], "called": [called[c] for _, c in pairings[best]],
            "similarity": alike[best], "unit": unit}


def size_class(change):
    return next(name for low, high, name in SIZES if change >= low and (high is None or change < high))


def chromosome_class(chrom):
    return next(name for low, high, name in CHROMOSOMES if low <= int(chrom[3:]) <= high)


def unit_class(unit):
    if unit is None:
        return "unit not annotated"
    return "unit 1-6 bp (STR)" if unit <= 6 else "unit 7 bp and over (VNTR)"


def points(row):
    """What one repeat adds to a group: a point per allele, except for the per-repeat columns."""
    errors = [abs(t - c) for t, c in zip(row["true"], row["called"])]
    unit = max(MARGIN, row["unit"] or 0)
    return Counter({
        "repeats": 1, "found": row["changed"] and row["called_changed"], "alleles": 2,
        "exact": sum(e == 0 for e in errors), "within_1bp": sum(e <= MARGIN for e in errors),
        "within_1_unit": sum(e <= unit for e in errors),
        "sequence_identical": sum(s == 1 for s in row["similarity"]),
        "sequence_99pct": sum(s >= SIMILAR for s in row["similarity"]),
        "both_within_1bp": max(errors) <= MARGIN, "both_exact": max(errors) == 0})


UNTOUCHED = Counter({name: 1 if name in ("repeats", "both_within_1bp", "both_exact") else 2
                     for name in COLUMNS if name != "found"})


def score(truth, calls, repeats, fasta):
    """Return the points of every group and one row per repeat that changed or was called as changed."""
    groups, rows = defaultdict(Counter), []
    for chrom, spans in repeats.items():
        sequence = None
        for start, end in spans:
            repeat = chrom, start
            if repeat not in truth.records and repeat not in calls.records:
                groups["all repeats", "all"].update(UNTOUCHED)
                continue
            if sequence is None:
                sequence = fasta.fetch(chrom).upper()
            row = score_repeat(truth, calls, repeat, sequence[start:end])
            true_size, called_size = (max(map(abs, row[kind])) for kind in ("true", "called"))
            row.update(chrom=chrom, start=start, end=end,
                       changed=true_size >= MIN_CHANGE, called_changed=called_size >= MIN_CHANGE)
            gained = points(row)
            groups["all repeats", "all"].update(gained)
            if row["called_changed"]:
                groups["called as changed", "all"].update(gained)
                groups["called as changed", size_class(called_size)].update(gained)
                if called_size >= 50:
                    groups["called as changed", "50 bp and over"].update(gained)
            if row["changed"]:
                names = ["all", size_class(true_size), unit_class(row["unit"]), chromosome_class(chrom)]
                if true_size >= 50:
                    names += ["50 bp and over", f"50 bp and over, {unit_class(row['unit'])}",
                              f"50 bp and over, {chromosome_class(chrom)}"]
                for name in names:
                    groups["changed", name].update(gained)
            if row["changed"] or row["called_changed"]:
                rows.append(row)
    return groups, rows


def write_summary(groups, source, out):
    """One line per group. In "changed", found/repeats is recall; in "called as changed", precision."""
    sizes = [size[2] for size in SIZES]
    order = {name: i for i, name in enumerate(["all", "50 bp and over", *sizes])}
    sets = ["changed", "called as changed", "all repeats"]
    out.writelines(f"# {line}\n" for line in source)
    out.write("set\tgroup\trepeats\t" + "\t".join(f"{name}_pct" for name in COLUMNS if name not in ("repeats", "alleles")) + "\n")
    for which, name in sorted(groups, key=lambda g: (sets.index(g[0]), order.get(g[1], 99), g[1])):
        group = groups[which, name]
        cells = []
        for column in COLUMNS:
            if column in ("repeats", "alleles"):
                continue
            per_repeat = column in ("found", "both_within_1bp", "both_exact")
            whole = group["repeats" if per_repeat else "alleles"]
            cells.append("." if column == "found" and which == "all repeats" else f"{100 * group[column] / whole:.2f}")
        out.write("\t".join([which, name, str(group["repeats"]), *cells]) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--calls", required=True, help="merged VCF of a TagAlign run")
    parser.add_argument("--phased-calls", help="VCF of tagalign call --emit-nested-small, read first where it has a change")
    parser.add_argument("--chroms", help="comma-separated autosomes to score [all]")
    parser.add_argument("--ref", required=True, help="GRCh38 FASTA with index")
    parser.add_argument("--truth-vcf", required=True, help="GIAB tandem repeat benchmark VCF (trfinfo copy)")
    parser.add_argument("--truth-bed", required=True, help="GIAB tandem repeat benchmark regions")
    parser.add_argument("--out", required=True, type=Path, help="output prefix")
    parser.add_argument("--any-file", action="store_true", help="accept a VCF that is not a run's merged VCF")
    args = parser.parse_args()

    repeats = read_repeats(args.truth_bed)
    if args.chroms:
        repeats = {chrom: repeats[chrom] for chrom in args.chroms.split(",")}
    calls = Calls(args.calls, repeats)
    source = [line for line in calls.header if line.startswith(("##source=", "##tagalign"))]
    if not args.any_file and not any(line.startswith("##tagalignModel=") for line in source):
        sys.exit(f"{args.calls} is not the merged VCF of a TagAlign run (no ##tagalignModel line). "
                 "Score the file the run delivers, or pass --any-file.")
    if args.phased_calls:
        phased = Calls(args.phased_calls, repeats)
        source += [f"phased calls: {line}" for line in phased.header if line.startswith("##source=")]
        calls.prefer(phased)
    groups, rows = score(Calls(args.truth_vcf, repeats), calls, repeats, pysam.FastaFile(args.ref))

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(f"{args.out}.repeats.tsv.gz", "wt") as out:
        out.write("chrom\tstart\tend\tunit\ttrue_1\ttrue_2\tcalled_1\tcalled_2\tsimilarity_1\tsimilarity_2\n")
        for row in rows:
            out.write("\t".join(map(str, [
                row["chrom"], row["start"], row["end"], row["unit"] or ".", *row["true"], *row["called"],
                *(f"{s:.4f}" for s in row["similarity"])])) + "\n")
    with open(f"{args.out}.summary.tsv", "w") as out:
        write_summary(groups, source, out)
    print(Path(f"{args.out}.summary.tsv").read_text(), end="")


if __name__ == "__main__":
    main()
