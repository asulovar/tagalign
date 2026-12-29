#!/usr/bin/env python3
"""Write 16-bit float copies of the genotyping networks, for `tagalign call` on a GPU.

Needs onnx and onnxconverter-common. Inputs and outputs stay 32-bit.

  python3 scripts/convert_models_fp16.py --preset hifi --out models_fp16_hifi [--keep GRU ...]

The output folder holds column.onnx and reads.onnx; TAGALIGN_GPU_MODELS names it.
"""

import argparse
from pathlib import Path

import onnx
from onnxconverter_common import float16


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--models", type=Path, default=Path(__file__).resolve().parent.parent / "models")
    ap.add_argument("--preset", required=True, choices=["hifi", "ont"])
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--keep", nargs="*", default=[], help="Operations to leave in 32-bit floats")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for kind, name in (("1d", "column"), ("2d", "reads")):
        model = onnx.load(args.models / f"tagpolisher{kind}_v32_{args.preset}.onnx")
        # The converter leaves casts to 32-bit floats in place although what follows them is 16-bit.
        casts = {n.name for n in model.graph.node if n.op_type == "Cast"}
        half = float16.convert_float_to_float16(model, keep_io_types=True, op_block_list=args.keep or None)
        for node in half.graph.node:
            if node.op_type == "Cast" and node.name in casts and "Cast" not in args.keep:
                for a in node.attribute:
                    if a.name == "to" and a.i == onnx.TensorProto.FLOAT:
                        a.i = onnx.TensorProto.FLOAT16
        onnx.save(half, args.out / f"{name}.onnx")
        print(f"{name}.onnx: {len(half.graph.node)} operations")


if __name__ == "__main__":
    main()
