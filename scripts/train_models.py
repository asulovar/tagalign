#!/usr/bin/env python3
"""Train or fine-tune the SNP and indel models for `tagalign call`.

Give reads aligned with TagAlign from a person whose variants are known, the known variants and
the regions where they are complete. The result is a folder for `tagalign call --models`.

  python3 scripts/train_models.py --bam HG002.bam --ref GRCh38.fa -x hifi \\
      --truth-vcf HG002_benchmark.vcf.gz --truth-bed HG002_benchmark.bed \\
      --train chr1 chr2 chr3 --val chr20 --start checkpoints --out my_models

`--start` holds the released checkpoints to fine-tune (tagpolisher1d_v32_<type>.pt and
tagpolisher2d_v32_<type>.pt); without it, training starts from random weights. The chromosomes in
--val choose the best epoch, so measure the final accuracy on others, best in another person.

Needs torch and onnx, and an NVIDIA GPU for more than a small test.
"""

import argparse
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def run(*cmd) -> None:
    print("+", " ".join(map(str, cmd)), flush=True)
    subprocess.run([str(c) for c in cmd], check=True)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True, help="Sorted, indexed BAM from `tagalign align`")
    ap.add_argument("--ref", required=True, help="Reference FASTA")
    ap.add_argument("--truth-vcf", required=True, help="Known variants")
    ap.add_argument("--truth-bed", required=True, help="Regions where the known variants are complete")
    ap.add_argument("-x", "--preset", default="hifi", choices=["hifi", "ont", "ont-duplex"])
    ap.add_argument("--train", nargs="+", required=True, help="Chromosomes or regions to learn from")
    ap.add_argument("--val", required=True, help="One chromosome or region that picks the best epoch")
    ap.add_argument("--out", type=Path, required=True, help="Folder for the models")
    ap.add_argument("--start", type=Path, help="Folder with the released .pt files, to fine-tune them")
    ap.add_argument("--epochs", type=int, default=None, help="[5 with --start, else 14]")
    ap.add_argument("--lr", type=float, default=None, help="Learning rate [0.0001 with --start]")
    ap.add_argument("--batch-size", type=int, help="Sites per step; lower it if memory runs out [2048 and 512]")
    ap.add_argument("--workers", type=int, default=4, help="Data loader processes")
    ap.add_argument("--tagalign", default="tagalign", help="TagAlign program")
    args = ap.parse_args()

    if args.val in args.train:
        ap.error("--val must not be one of the --train regions")
    start = {}
    if args.start:
        kind = "hifi" if args.preset == "hifi" else "ont"
        start = {k: args.start / f"tagpolisher{k}_v32_{kind}.pt" for k in ("1d", "2d")}
        for path in start.values():
            if not path.exists():
                ap.error(f"{path} not found")

    work = args.out / "work"
    work.mkdir(parents=True, exist_ok=True)
    column = [sys.executable, HERE / "train_wave3b_polisher.py"]
    reads = [sys.executable, HERE / "train_wave6a_polisher2d.py"]
    common = ["--bam", args.bam, "--ref", args.ref, "-x", args.preset]
    fit = ["--epochs", args.epochs or (5 if start else 14), "--workers", args.workers]
    lr = args.lr or (1e-4 if start else None)
    if args.batch_size:
        fit += ["--batch-size", args.batch_size]
    if lr:
        fit += ["--lr", lr]

    def prefix(region: str) -> Path:
        return work / re.sub(r"[^A-Za-z0-9]+", "_", region)

    def resume(kind: str) -> list:
        return ["--resume", start[kind]] if start else []

    regions = [*args.train, args.val]
    train, val = [prefix(r) for r in args.train], prefix(args.val)

    for r in regions:
        run(args.tagalign, "pileup", *common, "--region", r,
            "--truth-vcf", args.truth_vcf, "--truth-bed", args.truth_bed, "-o", prefix(r))
    run(*column, "train", "--train-prefixes", *train, "--val-prefixes", val,
        "--out-dir", work / "column", *fit, *resume("1d"))
    best_column = work / "column" / "best.pt"

    # The read network learns from the sites that the new column network finds hard.
    for r in regions:
        p = prefix(r)
        run(*column, "predict", "--checkpoint", best_column, "--prefix", p,
            "--hard-sites-out", f"{p}.hard.tsv", "--out", f"{p}.vcf")
        run(args.tagalign, "pileup2d", *common, "--region", r, "--sites", f"{p}.hard.tsv", "-o", f"{p}_2d")
    run(*reads, "train", "--train-prefixes", *(f"{p}_2d" for p in train), "--val-prefixes", f"{val}_2d",
        "--out-dir", work / "reads", *fit, *resume("2d"))
    best_reads = work / "reads" / "best_2d.pt"

    weight_json = work / "reads_weight.json"
    run(*reads, "calibrate-alpha", "--checkpoint-1d", best_column, "--prefix-1d", val,
        "--checkpoint-2d", best_reads, "--prefix-2d", f"{val}_2d", "--ref-fai", f"{args.ref}.fai",
        "--out-json", weight_json)

    from export_models import export

    export(best_column, args.out / "column.onnx")
    export(best_reads, args.out / "reads.onnx")
    weight = json.loads(weight_json.read_text())["best_alpha"]
    (args.out / "reads_weight.txt").write_text(f"{weight}\n")
    shutil.copy(best_column, args.out / "column.pt")
    shutil.copy(best_reads, args.out / "reads.pt")
    print(f"\nDone. Call with: tagalign call --bam X.bam --ref {args.ref} -x {args.preset} --models {args.out} -o X.vcf.gz")
    print(f"{work} holds the training data and can be deleted.")


if __name__ == "__main__":
    main()
