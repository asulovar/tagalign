# TagAlign Changelog

Some entries name development scripts, documents and commits that are not part of this repository.

## v3.5.0

### Pangenome Compression & Zero-Copy Scaling (`TAGIDX07`)
- **22.2× walk compression (`src/index.rs`, `src/gfa.rs`):** Introduced block-checkpointed `COPY_REF` haplotype walk encoding (`TAGIDX07`, backwards-compatible with `TAGIDX03`–`TAGIDX06`), compressing the full 25-shard **458-haplotype** `HPRC v2.1-eval` whole-genome index (`4.11B` Move-TAG rows) into **`91.52 GiB`** (`0.116 s` zero-copy mmap load) with `0`-byte SAM parity.
- **Native dual-reference support (`GRCh38` & `T2T-CHM13v2.0`):** Supports both GRCh38 and T2T-CHM13v2.0 (`hprc-v2.1-mc-chm13-eval`, 25 shards including `chrM`) via the exact same `--wgs` / `--index` interface with strict holdout leak guards.

### Segmental Duplication, HLA/MHC & Paralog Calibration (`v2.3` → `v3.0`)
- **SegDup PSV disambiguation & paralog competition (`src/extend.rs`, `src/wgs.rs`):** Projection-aware haplotype ranking, Top-6 intra-chromosomal paralog competition (`MAPQ <= 5` cap on 7th+ paralogs), and expanded cross-shard repeat routing (`pop <= 16`, up to `8` candidate shards) cut full-WGS `HG002` HiFi SegDup SNP false positives by **`-71.7%`** (`17,559 → 4,970` in `v2.3` with unmodified DeepVariant 1.8.0) and made TagAlign **#1 overall genome-wide on INDELs (`99.256%` vs. `99.157%` `minimap2`)**, `AllDifficult` (`98.978%`), `Homopolymers ≥7 bp` (`98.715%`), and `AllTandemRepeats` (`99.464%`).
- **Hyper-polymorphic `HLA-DRB/DQ` rescue (`src/extend.rs`):** Grading uniquely anchored high-identity haplotype alignments (`unique_anchors >= 4`, `chain_ratio >= 0.85`) by haplotype substitution identity cut leave-one-out MHC `MAPQ >= 50` misplacements **`14.4×`** (`9` vs. `130` for `minimap2`, `93` for `vg giraffe`) and rescued **`80.6%`** of dropped HLA reads (`139 → 27`) with `0` extra `MAPQ 60` errors.

### CUDA GPU Acceleration (`--features cuda`, `--gpu`)
- **Warp-cooperative banded 2-piece convex Gotoh (`cuda/gotoh_extend.cu`, `src/gpu.rs`):** Bit-exact (`8,192/8,192`, `0` mismatches) CUDA kernel reaching **`12.78 GCUPS` (`116×`) on NVIDIA L4** and **`36.34 GCUPS` (`265×`) on NVIDIA H100** (`sm_89`/`sm_90` fatbin + PTX fallback).
- **3-phase 4,096-read cross-read GPU batcher (`src/extend.rs`, `src/wgs.rs`, `src/main.rs`):** Persistent pinned host CUDA staging buffers (`cudaHostAlloc`), zero-copy gap extraction across 4,096-read waves, and 7× compact RLE CIGAR transfers with `0`-byte CPU-vs-GPU SAM parity (`39/39` unit + `5/5` E2E tests). Measured end to end on 12 whole genomes (83 to 154 Gbp) on one H100 Spot VM: 54.6 to 113.5 min and $2.91 to $6.05 per genome.

### Unified Haplotype-Native Variant Calling (`tagalign call` + `tagalign pileup` / `TagPolisher1D v3.1`)
- **Pure-Rust diploid POA SV & tandem-repeat caller (`tagalign call`, `src/call/`):** Native BAM/SAM/FASTA reader with `.bai` BGZF random access, sweep-line active-read windowing, cluster-MAD diploid allele splitting, banded POA consensus, and biological classification (`STR_EXP/CON`, `VNTR_EXP/CON`, `DUP_TANDEM`, `NOVEL_INS`, `INV`, `SPLIT_INS/DEL`). Achieved **`96.4%` NIST CMRG SV F1** (`97.2%` GT) and `88.9%` whole-genome SV F1 (wfa refine, T2T-Q100 V1.1 draft truth) on `HG002` 48× HiFi; on one shared 30× BAM the alpha caller scored `87.43%` against `79.33%` for `Sniffles2` (`+8.1 pp`), recovering all `5/5` nested phased alleles across the `chr20:25.54 Mb` 8.4 kb compound bubble.
- **56-channel phased neural small-variant polisher (`tagalign pileup` + `TagPolisher1D v3.1`):** Streaming `HP1`/`HP2`-phased pileup tensors fusing TagAlign's native pangenome tags (`ph:Z:`, `hn:i:`, `ha:i:`), convex quadratic diploid allele ranking (`hi² + 0.5·lo²`), signed homopolymer run-length moments, and coverage-invariant relative-depth re-anchoring (`normalize_log_depth_batch`). In an early pilot, adding the pangenome tags cut `chr20` (development chromosome) SNP errors by `65.7%`. v3.1 reached **`99.920%` `HG002 chr20` (development chromosome) SNP F1** (`114` errors vs. `169` for 64-CPU DeepVariant 1.8.0 in `1.9 s` H100) and **`99.930%`** on the held-out sample `HG005`. Whole-genome trio, `HG005`, `NA19240` and T2T-CHM13v2.0 scores are in `docs/manuscript_data_pack/`.
- **v3.2 neural models (`TagPolisher1D v3.2` + `TagReadSetNet`):** 65 bp window, saturating depth channel and no `--ref-depth`. On the held-out sample `HG005`, HiFi (whole genome): SNP F1 `99.822% → 99.863%`, indel F1 `98.374% → 98.738%`. Known regression: SNP F1 on 48× `HG002` HiFi against T2T-CHM13v2.0 fell from `99.247%` to `99.149%`.
- **`tagalign call --min-sv-len 30` and `--sv-merge-mode dedup30`:** recover calls near the 50 bp boundary. CMRG with ONT is lower than before (`94.78%` to `92.24%` raw F1).

### Phasing (`tagalign phase`)
- **`tagalign phase` phases the heterozygous SNPs, indels and structural variants of a finished VCF together** (`src/phase/`), from the VCF files of the parents (`--father`, `--mother`, one is enough), from the reads (`--bam`, `--ref`), or from both in one model. Parents give one phase set per chromosome and the parent of origin (`GT` is father|mother, `PM=FAMILY`); reads add the calls that parents cannot place, such as new mutations.
- HG002 against the T2T-Q100 v1.1 phasing, with HG003 and HG004 as parents and no reads (whole genome, calls of the frozen v3.5 caller): 79.3% of heterozygous calls phased in HiFi and 79.0% in ONT, 0.22% and 0.21% of them on the wrong parent. With the reads added, on chr20: 97.8% (HiFi) and 97.3% (ONT) phased.

### SNPs and indels in `tagalign call`, without Python
- **`tagalign call` now writes SNPs, indels, tandem repeats and structural variants into one VCF.** The two genotyping networks run inside the program with `tract` (pure Rust), and the trained weights (`models/*.onnx`) are part of the binary. `--only sv` gives the earlier behaviour; `--only small` gives SNPs and indels alone.
- `-o name.vcf.gz` writes a compressed VCF with a tabix index. `bcftools`, `bgzip` and `tabix` are no longer needed.
- `--models DIR` calls with your own networks. `scripts/train_models.py` trains or fine-tunes them from a BAM file and known variants, and keeps a fine-tuned network only if it beats the starting one on the validation region.
- `call` stops with an error when the reference FASTA does not match the BAM file. Before, it wrote an empty VCF.
- **`--device auto|gpu|cpu` chooses where the networks run.** `auto`, the default, uses an NVIDIA GPU if there is one that works and the CPU otherwise. The GPU needs ONNX Runtime 1.17 or newer with CUDA, which is loaded while the program runs (`ORT_DYLIB_PATH` names its library or folder); building needs neither. At start-up the GPU's scores are checked against the CPU's. A GPU runs 16-bit copies of the built-in networks, as the PyTorch caller did: on one H100 a 27.7x HiFi genome took 9.4 min for SNPs and indels, and on chr20 of HG005 the scores against GIAB v4.2.1 equal the CPU's (HiFi SNP F1 99.913, indel F1 98.831; about 30 of 110,000 records differ, nearly all outside the confident regions). `TAGALIGN_GPU_FLOATS=32` keeps 32-bit floats on the GPU: records and genotypes are then those of the CPU, in 15.1 min. Networks given with `--models` always run in 32-bit. `scripts/compare_call_devices.py` compares whole VCF files. The 16-bit default was scored from runs that set it by hand; the built-in switch has not run on a GPU yet.
- The GPU route of the earlier Python caller uses 16-bit floats; its qualities differ by about 0.1 from `tagalign call`, and a few calls near the quality limit appear in only one.

### X and Y in `tagalign call`
- **A man's X and Y are called as one copy** outside the pseudoautosomal regions (genotype `1`, not `1/1`). A two-copy call whose evidence favours the reference stays in the file as `0` with the filter `OneCopyRef`. `OGT` and `OGQ` keep the original genotype and quality.
- In a woman, calls on Y get the filter `AbsentY`.
- Calls in the ampliconic, satellite and gap-edge sequence of Y on GRCh38 get the filter `UnreliableY`; 12.0 Mb of Y stay unfiltered. On T2T-CHM13v2.0 all of Y gets it, because the index does not hold that Y.
- `--sex auto` (default) reads the sex from the SNPs on X; `--sex male` or `--sex female` sets it, and `call` stops if the reads contradict it. `--par` gives the pseudoautosomal regions of a reference other than GRCh38 or T2T-CHM13v2.0.
- Rule, scores and the state of Y: `docs/methods/SEX_CHROMOSOMES.md`.

### Reads to variants without other tools
- `tagalign align -o out.bam` writes a sorted BAM file with its index (`.bai`), so `samtools sort` and `samtools index` are no longer needed between alignment and calling. Records are the same as from `--format sam | samtools sort`. `--sample NAME` adds a read group, and `--ref` stops before aligning if the reference is not the one of the index.
- `tagalign run --reads R --index I --out DIR` aligns and calls in one step and writes `<sample>.bam`, `<sample>.vcf.gz` and `<sample>.summary.json` (reads aligned, passing variants per class, seconds per step). If the BAM file is already there, only the variants are called.
- `tagalign download <name>` fetches an index with its reference from a list of files with SHA-256 checksums, continues an interrupted download, and lets `--index <name>` and `--ref <name>` use the result. The address of the lists is set at build time (`TAGALIGN_DATA_URL`) or given with `--from`; no public address exists yet. Files in a private Hugging Face repository are read with the access token in `HF_TOKEN`, which is sent to huggingface.co only.
- `tagalign pileup` and `pileup2d` stop with an error when the reference FASTA is not the one the reads were aligned to. They used to write an empty result and exit with status 0.

### Reads from the web
- `--reads` streams public files from `https://`, `s3://` and `gs://` addresses, and sequencing runs by accession (`SRR`, `ERR`, `DRR`; looked up in the European Nucleotide Archive), without saving them first. Files are fetched over 8 connections, and a dropped connection resumes where it stopped. A signed `https://` address works for a private file; its key is left out of messages and BAM headers.

### Command-line help & usability
- Each command (`index`, `align`, `align-wgs`, `build-wgs`, `upgrade`, `call`, `pileup`) now has its own `--help` describing every option and default. `tagalign help <command>` prints the same text.
- `--help` output goes to standard output; usage shown after an error goes to standard error.
- **`tagalign index` no longer panics when `--ref-prefix` matches nothing**; exits cleanly with status 1 listing GFA paths.
- **`tagalign selftest`** indexes and aligns a miniature dataset built into the binary and prints `PASS` or `FAIL`.
- **`align` and `align-wgs` auto-detect `.tidx` vs `.wgs`** and read FASTQ, FASTA, and BAM (gzipped or stdin, zero BAM→FASTQ conversion; in-process `flate2` fallback).
- **`-t` defaults to all available cores.**

### Documentation, Vignettes & Nature Biotechnology Figure Suite
- Added 7 reproducible release vignettes (`docs/vignettes/`), interactive GCP cohort cost calculator (`scripts/cost_calculator.py`), Mendelian Trio auditor (`scripts/eval_trio_mendelian.py`), and a 10-figure 600-DPI Results suite (`docs/figures/v30_nbt/FIGURE_STORYBOARD.md`) built strictly from real long-read alignments and pileups.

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
