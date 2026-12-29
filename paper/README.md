# Files behind the paper

[Read the paper (PDF)](https://asulovar.github.io/tagalign/paper/TagAlign_paper.pdf)

The calls in the paper were made with TagAlign 3.5.0 during development. Their file headers read `3.5.0+a4922a0`. The suffix names a commit in the development history, which is not part of this repository. Release v3.5.0 contains that version and later work: `tagalign call` writes SNPs and indels itself, without Python, and calls X and Y of a man as one copy outside the pseudoautosomal regions; `tagalign run`, `tagalign download` and `tagalign phase` were added. On about 2.5 Mb of HG005, the release and the version used in the paper gave the same records and genotypes: 5,636 on HiFi and 5,382 on Nanopore.

## Where to find what the paper names

| In the paper | File |
|---|---|
| Aligner, index builder and callers | [`src/`](https://github.com/asulovar/tagalign/tree/main/src), [`src/call/`](https://github.com/asulovar/tagalign/tree/main/src/call) |
| GPU kernels | [`cuda/gotoh_extend.cu`](../cuda/gotoh_extend.cu), [`cuda/movetag_seed.cu`](../cuda/movetag_seed.cu) |
| Trained networks, PyTorch and ONNX | [`models/`](https://github.com/asulovar/tagalign/tree/main/models) |
| Training scripts | [`scripts/`](https://github.com/asulovar/tagalign/tree/main/scripts) |
| Package versions | [`Cargo.lock`](../Cargo.lock) |
| Extended Data Tables 1 and 2, Supplementary Tables S1 to S12, Supplementary Data 1 to 13 | [one Excel workbook](tables/TagAlign_manuscript_tables.xlsx), or one tab-delimited file each in [`tables/tsv/`](https://github.com/asulovar/tagalign/tree/main/paper/tables/tsv) |
| Public input files with sizes and checksums | [`data_manifest.tsv`](data_manifest.tsv) |
| HG005 structural variants beside pbsv and Sniffles2, rules (`1671e40`) | [`rules/SAME_READS_RULES.md`](rules/SAME_READS_RULES.md) |
| Medically relevant genes, rules (`efbbecd`, `a8cffe7`) | [`rules/MEDICAL_GENES_RULES.md`](rules/MEDICAL_GENES_RULES.md) |
| Structural variants missed by several callers, rules (`49ffe93`, `739bc3c`, `c7173bf`) | [`rules/SHARED_MISSED_SV_RULES.md`](rules/SHARED_MISSED_SV_RULES.md) |
| St. Louis pedigree, genome-wide recovery rules | [`rules/RULES_GENOMEWIDE.md`](rules/RULES_GENOMEWIDE.md), which builds on [`rules/RULES.md`](rules/RULES.md) |
| CEPH 1463 heteroduplex search, rules and programs | [`rules/RULES_TAGALIGN.md`](rules/RULES_TAGALIGN.md), [`scripts/pms_search2.py`](scripts/pms_search2.py), [`scripts/merge_pms2.py`](scripts/merge_pms2.py) |
| Tandem-repeat scores | [`scripts/score_tandem_repeats.py`](scripts/score_tandem_repeats.py) |
| Phasing scores | [`scripts/score_phasing.py`](scripts/score_phasing.py) |
| Read-based phasing (`d773f44`) | `tagalign phase`, [`src/phase/`](https://github.com/asulovar/tagalign/tree/main/src/phase) |

The rules are working documents, each written before the scores or reads it governs, with later changes added and dated inside the file. For this release we removed internal notes on approvals and costs and private file locations. No rule, threshold or date was changed. The rules mention some working files that are not included here.

## The data manifest

`data_manifest.tsv` lists 106 public files: 40 read files, 28 call sets of other tools, and 38 benchmark, assembly, reference and region files. Each row gives the address, the size in bytes, the MD5 that the source publishes and the SHA-256.

- **Read files** have no SHA-256. We give the source's MD5 for 16 of the 40. For the other 24 we found none. The size is given for all.
- **All other files** have a SHA-256 that we computed by reading the whole file on 29 December 2026.
- **Not listed:** the T2T-Q100 v1.1 draft benchmarks, GIAB v5.0q, the HGSVC3 calls, the GIAB v3.5 stratifications and the held-out reads of the GIAB v4.2.1 audit. Supplementary Table S1 of the paper names their sources.

`scripts/make_data_manifest.py` writes the file again.
