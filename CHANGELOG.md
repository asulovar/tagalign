# TagAlign Changelog

## Unreleased

### Command-line help
- Each command (`index`, `align`, `align-wgs`, `build-wgs`, `upgrade`) now has its own `--help` that describes every option and its default. `tagalign help <command>` prints the same text.
- `--help` output goes to standard output, so it can be piped to a pager. Usage shown after an error still goes to standard error.
- A stray flag in command position is reported as an unknown option instead of an unknown subcommand, and every usage error points to `--help`.

### Easier first run
- **`tagalign index` no longer panics when `--ref-prefix` matches nothing** (including the default `GRCh38` on a GFA with other names). It exits with status 1 and lists the path names found in the GFA.
- **`tagalign selftest`** indexes and aligns a miniature dataset built into the binary and prints `PASS` or `FAIL`.
- **`align` and `align-wgs` accept either index kind.** A `.tidx` or `.wgs` file is recognized from its first bytes, so `tagalign align --index genome.wgs` works.
- **Read input: FASTA and BAM are accepted alongside FASTQ**, detected from content, gzipped or not, from a file or standard input (gzipped standard input now works too). BAM secondary and supplementary records are skipped; reverse-strand records are restored to the sequenced orientation.
- **Gzip no longer needs an external program.** `bgzip` and `pigz` are still preferred when installed because they decompress in parallel; otherwise TagAlign decodes in-process (new dependency: `flate2`).
- **Behavior change: `-t` defaults to every available core** instead of 2. Pass `-t N` to limit it.

## v2.2.0-beta (December 2026)

### Alignment Correctness & Audit Fixes (relative to `v2.1.2`)
- **Fragment-boundary sentinels (`src/gfa.rs`, commit `8d956c7` & preceding PFP shard rebuild):** Added explicit `SYM_SEP` sentinels between disjoint assembly contigs (`W` records) of the same logical haplotype during Prefix-Free Parsing (PFP) index construction, preventing artificial cross-fragment walk joins.
- **Strict linear reference coordinate bounds enforcement (`src/extend.rs`, commit `8d956c7`):** Enforced `0 <= ref_start < ref_end <= ref_len` during GRCh38 projection so reads mapping exclusively inside non-GRCh38 assembly overhangs (e.g., CHM13 acrocentric p-arms beyond GRCh38 contig ends) are emitted cleanly as unmapped (`FLAG 4`) rather than emitting zero-reference-bp CIGAR strings at `POS = ref_len + 1`.
- **Verification (`benchmarks/wgs_v22_beta/benchmarks_wgs_v22/wgs_50k_sam_audit.log`):** Rebuilding all 25 HPRC v1.1 whole-genome shards and re-aligning 30x HG002 PacBio HiFi reduced `bench/audit_sam.py --require-md` defects from `61` boundary errors (`v2.1.2`) to **`0` defects across `50,000` sampled reads (`50,499` records: `49,973` mapped records checked + `526` unmapped)** (`bad_ref=0 bad_cigar=0 bad_bounds=0 bad_len=0 bad_eq=0 bad_x=0 bad_nm=0 bad_md=0 bad_sa=0 bad_primary=0`). All 20 Rust unit and end-to-end CLI tests (`cargo test --release`) pass.

### Benchmark Delta (`v2.1.2` -> `v2.2.0-beta`, HG002 30x PacBio HiFi WGS)
| Benchmark | `v2.1.2` | `v2.2.0-beta` | Delta |
|---|---:|---:|---:|
| NIST CMRG v1.00 SVs (`n = 216`, F1) | 93.53% (195 TP, 6 FP) | **94.51%** (198 TP, 5 FP) | +0.98 pp |
| GIAB v5.0q WGS SVs (`n = 28,123`, F1) | 83.78% | **83.89%** | +0.11 pp |
| GIAB v4.2.1 `Easy_NotInDifficult` SNP F1 | 99.9798% | **99.9881%** | +0.0083 pp |
| GIAB v4.2.1 `Easy_NotInDifficult` INDEL F1 | 99.9122% | **99.9239%** | +0.0117 pp |
| GIAB v4.2.1 `AllTandemRepeats` INDEL F1 | 99.3189% | **99.3400%** | +0.0211 pp |
| GIAB v4.2.1 All-Benchmark (`*`) SNP / INDEL F1 | 99.6525% / 99.0146% | **99.6597% / 99.0228%** | +0.0072 / +0.0082 pp |

### Benchmarking & Reproducibility Infrastructure
- Added 3-point `chr20` haplotype scaling sweep (`scripts/run_hap_scaling_sweep.sh`, `1 -> 90 -> 458` haplotypes, exact sample-field holdout check for `HG002`).
- Added 3-way `chr20` variant-calling accuracy sweep (`scripts/run_chr20_3way_accuracy.sh`) reusing prebuilt scaling indexes across `TagAlign`, `minimap2 v2.31`, and `vg v1.79.0`.
- Added single-source benchmark manifest (`scripts/build_v22_manifest.py` -> `benchmarks/v2.2.0_results_manifest.json`) with automated PDF-to-manifest verification in `scripts/build_manuscript_pdf.py`.
