# 3-Point chr20 Haplotype Scaling Sweep (HG002 30x HiFi, 32 vCPUs)

| Tool / Mode | Haplotypes | Index Size (GiB) | Median Align Wall (s) | Median Align CPU (s) | Peak Align RSS (GiB) | TagAlign Seed / Chain / Extend CPU (s) |
|---|---:|---:|---:|---:|---:|---|
| `minimap2` | `h1` | 0.119 | 186.03 | 5617.97 | 15.519 | — |
| `tagalign` | `h1` | 0.753 | 21.4 | 644.86 | 1.324 | 42.2 / 9.5 / 581.6 |
| `tagalign` | `h90` | 1.9 | 23.74 | 708.36 | 2.448 | 50.1 / 11.1 / 632.8 |
| `tagalign` | `h458` | 8.101 | 26.25 | 792.46 | 8.307 | 54.1 / 15.7 / 707.8 |
| `vg_direct` | `h1` | 0.237 | 0.69 | 2.81 | 0.396 | — |
| `vg_direct` | `h90` | 0.424 | 382.24 | 11917.05 | 42.245 | — |
| `vg_direct` | `h458` | 1.202 | 640.14 | 19454.28 | 54.887 | — |
| `vg_sampled` | `h90` | 0.351 | 243.81 | 7604.18 | 32.207 | — |
| `vg_sampled` | `h458` | 0.548 | 260.2 | 8079.31 | 30.542 | — |
