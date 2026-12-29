# Trained networks

| File | Network | Reads | Parameters |
|---|---|---|---:|
| `tagpolisher1d_v32_hifi` | TagPolisher1D | PacBio HiFi | 3,992,523 |
| `tagpolisher1d_v32_ont` | TagPolisher1D | Oxford Nanopore | 3,992,523 |
| `tagpolisher2d_v32_hifi` | TagReadSetNet | PacBio HiFi | 1,844,273 |
| `tagpolisher2d_v32_ont` | TagReadSetNet | Oxford Nanopore | 1,844,273 |

The `.pt` files are the original PyTorch checkpoints, for training further. The `.onnx` files hold the same weights in the format that `tagalign call` reads; `_fp16` is the half-precision version for a GPU. Check them with `sha256sum -c SHA256SUMS`.

The networks are free for noncommercial use under the [PolyForm Noncommercial License 1.0.0](../LICENSE). They were trained on reads and benchmark variants of HG002.
