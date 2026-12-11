# TagAlign v2.1 Autoresearch Protocol (`autoresearch/program.md`)

This directory is a self-contained, `$0` local Karpathy-style **autoresearch** harness for iteratively improving `TagAlign` alignment accuracy (especially `SegDups`, `AllTandemRepeats`, and whole-genome SVs) **without sacrificing its >2× speed advantage over `minimap2` and `vg giraffe`**.

---

## 1. Objective & Immutable Guardrails

**Primary Goal:** Maximize `composite_score` reported by `bash autoresearch/eval.sh "<tag>" "<hypothesis>"` while obeying ALL hard guardrails:

1. **All tests pass:** `cargo test` (`11` unit + `3` E2E tests) must exit `0` with zero regressions.
2. **Speed guardrail:** Throughput (`mbp_per_sec` on `chr20:15-27M` + `3-chr WGS`) must stay **≥ 90% of `v2.0` baseline** (we never trade away the negative pangenome tax!).
3. **Easy-region guardrail:** `Easy_NotInDifficult` SNP F1 and Indel F1 must stay **≥ baseline − 0.05%**.
4. **Zero evaluation tampering:** NEVER modify `autoresearch/eval.sh`, `autoresearch/score_eval.py`, or anything in `data/` during an experiment loop.
5. **Strict held-out discipline:** Autoresearch optimizes ONLY on local `chr20:15-27M` + `3-chr (chr20/21/22)` dev benchmarks. Full 24-chromosome `HG002` HiFi WGS (on GCP, ~`$4`, TagAlign-only), `HG005` HiFi, and `HG002` ONT are held out for final validation!

---

## 2. Editable Code Surface

Focus changes strictly on these Rust modules:
- [`src/wgs.rs`](../src/wgs.rs): `ChromRouter::route_read`, `calibrate_paralog_mapq`, `align_read_on_shard` (multi-chrom routing, paralog MAPQ, supplementary split-read logic)
- [`src/seed.rs`](../src/seed.rs): `SeedParams`, `find_seeds_with_scratch` (HiFi/ONT seeding density, `max_multi`, repeat-seed fraction tracking)
- [`src/chain.rs`](../src/chain.rs): `chain_seeds_with_scratch` (chaining gap penalties, secondary/supplementary chain retention, inversion/duplication split chains)
- [`src/extend.rs`](../src/extend.rs): `ScoreParams`, `extend_and_format`, `banded_align`, `project_hap_cigar_to_ref` (tandem-repeat band width, two-piece affine gaps, left-alignment & indel normalization, repeat-aware MAPQ)
- [`src/main.rs`](../src/main.rs): cross-chromosome supplementary / paralog MAPQ integration in `run_align_wgs`

---

## 3. Exact Experiment Loop (Run Manually or via `/goal`)

Create a dedicated branch first:
```bash
git checkout -b autoresearch/v2.1
```

Repeat for each hypothesis:
1. **Pick ONE focused hypothesis** from Section 4 below (or from diagnostic inspection of the current worst FP/FN loci).
2. **Implement** the minimal, clean Rust change.
3. **Run the deterministic local evaluator (~60–90s, `$0`):**
   ```bash
   bash autoresearch/eval.sh "exp01_short_name" "One-line hypothesis description"
   ```
4. **Decide KEEP vs DISCARD:**
   - **KEEP** if `composite_score` improves AND all guardrails pass → `git add src/ autoresearch/results.tsv && git commit -m "autoresearch: <exp> (+X.XX score)"`
   - **DISCARD** if `composite_score` is worse/flat OR any guardrail fails → `git checkout -- src/` (keep the failed row in `autoresearch/results.tsv` marked `DISCARD` so dead ends are never repeated!).
5. **Milestone Check (every 5 kept commits):** Verify generalization on `HG005` HiFi (`data/tier3_hifi_hg005`) and `HG002` ONT (`data/tier3_ont_hg002`).
6. **Final Cloud Validation (once local `v2.1` decisively beats baseline + `minimap2`):**
   - Push `v2.1` to GitHub and run **ONLY `TagAlign v2.1`** on full 24-chr 30× `HG002` HiFi (~2 hrs, ~`$4`, reusing existing `minimap2` and `vg giraffe v1.68.0` results!).

---

## 4. Prioritized Hypothesis Queue (Grounded in `v2.0` Empirical Failure Analysis)

### H1 — Repeat-Fraction & Haplotype-Identity MAPQ Cap (`src/extend.rs`, `src/wgs.rs`)
- **Problem:** Reads originating from unplaced decoys or high-copy (>8-copy) SegDups land on a primary chromosome with low identity or >50% multi-hit seeds, yet still receive `MAPQ 60`, feeding ~19k false positives into DeepVariant. Even on `chr20:15-27M`, `TagAlign` marks **`95.9%`** of reads `MAPQ >= 20` vs `89.4%` (`minimap2`) and `87.0%` (`vg giraffe`) — clear systematic MAPQ over-confidence on repetitive reads!
- **Hypothesis:** Track `(unique_seed_frac, hap_divergence)` per alignment; if `unique_seed_frac < 0.35` or HiFi haplotype divergence `> 1.5%` (for reads ≥ 3 kb without a clear SV bubble), cap MAPQ smoothly (`<= 15`) and apply a stricter `calibrate_paralog_mapq` slope.
- **Target metrics:** Massive drop in `wrong_mq20` on 3-chr WGS + jump in `SegDups` SNP precision without losing `Easy` recall.

### H2 — Multi-Chrom Router High-Copy Tracking (`src/wgs.rs`)
- **Problem:** `ChromRouter::route_read` ignores minimizers with `pop > 8` (`if pop <= 8`), blinding the router to 9–24 copy pericentromeric/subtelomeric SegDups.
- **Hypothesis:** Track `pop <= 16` with weight `+1` (keeping `pop==1:+6`, `pop==2:+3`, `pop<=8:+1`) and record a `repeat_read_flag` whenever >60% of a read's router minimizers have `pop > 4`, lowering the candidate threshold (`12%` of `top_v`, up to 8 shards) *only* on those ~3% repetitive reads (zero cost on 97% unique reads!).
- **Target metrics:** Higher 3-chr routing accuracy + lower `wrong_mq20` at <3% speed overhead.

### H3 — Split-Read Supplementary Recovery for `DUP`, `INV`, and Giant `INS` (`src/wgs.rs`, `src/chain.rs`)
- **Problem:** `TagAlign v2.0` emitted only `3` `DUP` and `3` `INV` calls genome-wide (vs `154` `DUP`, `83` `INV` for `minimap2`) and missed the `16.9 kb` `GPI` insertion in CMRG.
- **Hypothesis:** In `align_read_on_shard` (`src/wgs.rs:628-669`), allow opposite-strand (`INV`) and same-strand tandem (`DUP`) supplementary chains down to `clen >= 200`, allow up to `35%` query overlap (`ov * 100 <= clen * 35`) for tandem duplications/inversions while keeping `<= 20%` for inter-chromosomal `BND`s (so `BND` noise stays low!), and preserve up to `4` supplementaries per read.
- **Target metrics:** Strong increase in `DUP`/`INV` detection & `Truvari` SV recall without inflating `FP` or `BND` noise.

### H4 — Tandem-Repeat Banded DP & Left-Alignment Normalization (`src/extend.rs`)
- **Problem:** `AllTandemRepeats` Indel F1 is `97.53%` vs `minimap2`'s `99.41%` (`-1.88%`), and `v5.0q` SV recall is `-1.38%`.
- **Hypothesis:** Audit gap-open/gap-extend ratios in `ScoreParams::from_preset(HiFi)` (two-piece affine `O1/E1/O2/E2`), widen the between-anchor banded DP window when `|dq - dr| > 50 bp` (large tandem-repeat expansion/contraction), and apply canonical **left-alignment of indels** across the projected GRCh38 CIGAR so DeepVariant sees identical pileup columns across haplotypes!
- **Target metrics:** Direct lift in `AllTandemRepeats` Indel F1 + `Truvari` SV F1 + genotype concordance.

### H5 — 25th Decoy / Unplaced Contig Shard (`scripts/` + `src/wgs.rs`) *(Cloud WGS Phase)*
- **Problem:** `minimap2` uses NIST GIABv3 GRCh38 (with ~2,000 unplaced/decoy contigs + N-masked false duplications), whereas HPRC v1.1 GFA only includes the 24 primary chromosomes.
- **Hypothesis:** Build a tiny 25th linear decoy shard (`decoys.tidx`, ~150 MB, builds in <30s) from GRCh38's `chrUn_*` + `hs38d1` contigs and include it in the `.wgs` router (25th bit of the 32-bit `CHROM_MASK_BITS` already fits with zero format change!). Decoy reads absorb cleanly onto `decoys` instead of polluting primary-chromosome SegDups!
- **Target metrics:** Huge `SegDups` precision boost on full 24-chr WGS (`86% → 97%+`) at <1% runtime cost.

### H6 — Haplotype-Consistent Re-Scoring on Close Paralog Ties (`src/extend.rs`, `src/wgs.rs`)
- **Problem:** When two paralogs differ by only 1–2 paralog-specific variants (PSVs) over a 15 kb HiFi read, noisy homopolymer indels can outweigh true SNP mismatches and flip the winner.
- **Hypothesis:** Score candidate paralog ties using **homopolymer-compressed (HPC) substitution identity** (ignoring ±1 bp homopolymer length jitter) to break close paralog ties cleanly — especially potent for both HiFi and ONT!
