#!/usr/bin/env python3
"""Write the list of files (manifest.tsv) that `tagalign download` fetches an index from.

Run it on the folder that will be published: the whole-genome index (.wgs), the files it names
(the router and one .tidx per chromosome) and the reference FASTA. Upload the folder with the
list in it; `tagalign download NAME --from <address of manifest.tsv>` then fetches and checks it.

    python3 scripts/make_download_list.py grch38/ --index hprc_458hap.wgs --reference GRCh38.fa
"""
import argparse
import hashlib
import sys
from pathlib import Path

LIST_NAME = "manifest.tsv"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        while block := f.read(1 << 24):
            digest.update(block)
    return digest.hexdigest()


def index_parts(index: Path) -> list[str]:
    """File names a .wgs index needs beside it; a .tidx index needs none."""
    with open(index, "rb") as f:
        if not f.read(13).startswith(b"#TAGIDX05_WGS"):
            return []
    parts = [index.name + ".router"]
    for line in index.read_text().splitlines():
        if line.startswith("#TAGIDX05_WGS\trouter="):
            parts[0] = line.split("=", 1)[1].strip()
        elif line and not line.startswith("#"):
            parts.append(line.split("\t")[1])
    return parts


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folder", type=Path, help="folder to publish; the list is written into it")
    ap.add_argument("--index", required=True, help="name of the .wgs or .tidx file in the folder")
    ap.add_argument("--reference", required=True, help="name of the reference FASTA in the folder")
    args = ap.parse_args()

    parts = index_parts(args.folder / args.index)
    # Parts may sit in subfolders (shards/chr1.tidx); `tagalign download` keeps the layout. A path
    # that leaves the folder cannot be published with it.
    outside = [p for p in parts if "\\" in p or Path(p).is_absolute() or ".." in Path(p).parts]
    if outside:
        sys.exit(f"the index names a file outside its own folder, so it would not work after a download: {outside[0]}")
    files = [("index", args.index), ("reference", args.reference)] + [("file", p) for p in parts]
    missing = [name for _, name in files if not (args.folder / name).is_file()]
    if missing:
        sys.exit(f"not in {args.folder}: {', '.join(missing)}")

    lines = ["# kind\tsha256\tbytes\tpath"]
    total = 0
    for kind, name in files:
        path = args.folder / name
        print(f"checksum of {name}", file=sys.stderr)
        lines.append(f"{kind}\t{sha256(path)}\t{path.stat().st_size}\t{name}")
        total += path.stat().st_size
    (args.folder / LIST_NAME).write_text("\n".join(lines) + "\n")
    print(f"{len(files)} files, {total / 1e9:.1f} GB, listed in {args.folder / LIST_NAME}", file=sys.stderr)


if __name__ == "__main__":
    main()
