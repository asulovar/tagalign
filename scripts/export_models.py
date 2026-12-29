#!/usr/bin/env python3
"""Write the trained genotyping networks as ONNX files for `tagalign call`.

Needs torch and onnx. The files in models/ are ready to use; to make your own models, use
scripts/train_models.py.

  python3 scripts/export_models.py --checkpoints DIR --out models
"""

import argparse
import hashlib
from pathlib import Path

import torch

from train_wave3b_polisher import build_model_classes
from train_wave6a_polisher2d import build_2d_model_classes


def load_network(path: Path):
    """Return `(network, shape of one input)` for either kind of checkpoint."""
    ckpt = torch.load(path, map_location="cpu", weights_only=True)
    window, in_ch, n_classes = ckpt["window"], ckpt["in_ch"], ckpt["n_classes"]
    if "arch_key" in ckpt:
        cls = build_2d_model_classes()[ckpt["arch_key"]]
        net = cls(in_ch=in_ch, base_w=ckpt["base_width"], n_classes=n_classes)
        shape = (ckpt["max_reads"], window, in_ch)
    else:
        net = build_model_classes()(
            in_ch=in_ch, width=ckpt["width"], n_classes=n_classes, arch=ckpt["arch"]
        )
        shape = (window, in_ch)
    net.load_state_dict(ckpt["model_state"])
    return net.eval(), shape


def export(checkpoint: Path, out: Path) -> None:
    net, shape = load_network(checkpoint)
    torch.onnx.export(
        net,
        (torch.rand(4, *shape),),
        str(out),
        input_names=["x"],
        output_names=["y"],
        dynamic_axes={"x": {0: "b"}, "y": {0: "b"}},
        opset_version=17,
        dynamo=False,
    )
    print(f"{checkpoint} -> {out}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--checkpoints", type=Path, required=True, help="Folder with tagpolisher*.pt files")
    ap.add_argument("--out", type=Path, required=True, help="Folder for the .onnx files and SHA256SUMS")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    sums = []
    for path in sorted(args.checkpoints.glob("tagpolisher*.pt")):
        out = args.out / f"{path.stem}.onnx"
        export(path, out)
        sums.append(f"{hashlib.sha256(out.read_bytes()).hexdigest()}  {out.name}\n")
    (args.out / "SHA256SUMS").write_text("".join(sums))


if __name__ == "__main__":
    main()
