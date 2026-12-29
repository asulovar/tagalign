# Structural variants in medically relevant genes: rules

Written 29 December 2026 before any final call was scored on these genes. The commit time of this file is the record. A later change is added at the end with its reason, and both results are shown.

## Already seen
- Earlier development versions of the caller on this benchmark (HG002, CMRG v1.00, 216 variants): HiFi F1 96.37, nanopore 92.24, and 94.78 before a caller change.
- The final genome-wide scores of HG002, NA19240 and HG005, and the published tables of the other tools.

## Calls
- TagAlign's final structural variant files, commit a4922a0, GRCh38, the same files as in `scores_summary.tsv`: HG002 HiFi 32.3x and nanopore 28.5x; NA19240 30.7x and 23.7x; HG005 27.7x and 28.6x.
- PASS records. No calling, no other tool is run, and no result changes the caller.

## Gene regions
GIAB's benchmark regions of HG002 for challenging medically relevant genes (CMRG structural variants, GRCh38). The same file is used for all three genomes. These regions were chosen on HG002's assembly, so in the other two they are a list of places, not a statement that the truth is complete there.

## Part 1. HG002 against GIAB's curated benchmark
| Setting | Truth | Truvari | Compared with |
|---|---|---|---|
| A (main) | CMRG v0.01 | 5.2.0 bench `--passonly -r 1000 --dup-to-ins -p 0 --sizemax 50000` | the public benchmark of six callers, github.com/kcleal/SV_Benchmark_CMRG_GIAB, commit 44f2915 |
| B | CMRG v1.00 | 4.2.2 bench `--passonly --pick ac --dup-to-ins` | Sawfish, Sniffles2 and pbsv in the Sawfish paper |
| C | CMRG v1.00 | 5.6.0 bench `--passonly --pick ac -r 2000 -C 5000` | TagAlign's own genome-wide scores and Part 2 |

- A is the main setting because that page prints counts for both read types. Scores are compared only within one setting. No refine step in any of them.
- Every score is also given for chromosomes 17 to 22, where the rules of the structural variant caller were tuned, and for the other autosomes.
- Published scores come from other reads of HG002 at other depths. No test of a difference is made against them, because per-variant results are not published; counts and Wilson intervals are shown.

## Part 2. NA19240, held out, against HGSVC3
- Setting C. The truth is the HGSVC3 insertion and deletion set used for the genome-wide score, put together again from the matched and missed lists of that run. The rebuilt truth must give back the genome-wide counts of both read types before it is used.
- HGSVC3 has no confident regions, so a call it lacks counts as false.

## Part 3. HG005, held out, against his assembly
- The places and allele lengths of the same-reads comparison (`SAME_READS_RULES.md`), with the same rule for a right allele, the same holes left out, and pbsv (HiFi) and Sniffles2 (nanopore) beside TagAlign.
- A place counts when it lies entirely inside one gene region.
- This counts alleles of the right length. It isn't a Truvari score and isn't drawn on the same axis.

## Intervals
95%. Recall and precision: Wilson. F1, and paired differences in HG005: 1,000 bootstrap samples of genes, seed 1.

## Missed variants
Every variant of HG002 missed under setting A in either read type is listed with its gene, type, size, repeat annotation, tuning group, whether settings B and C also miss it, and the nearest TagAlign call within 1 kb. The false calls are listed too.

## Added after the first result (29 December 2026)
- Each miss and false call of HG002 was looked up in GIAB's later whole-genome draft (T2T-Q100 V0.9), `hg002_check_against_q100_v0.9.tsv`. No score uses it.
- Setting B has 216 truth variants of 50 bp to 50 kb, not 217 as `published_scores.tsv` says for the Sawfish paper rows.

## Second scoring at GQ 20 or higher, added after the first result (29 December 2026)
Added after the scores of all PASS calls were known. Written before the filtered calls were scored.
- The same files, regions, settings and intervals, keeping only TagAlign calls with GQ of 20 or higher. The truth is not filtered.
- All PASS calls stay the main comparison with the published callers, whose calls were not filtered this way. No published caller is shown at this threshold.
- HG005: the threshold applies to TagAlign and to Sniffles2, which gives a GQ. pbsv gives none, so on HiFi only TagAlign is shown. GQ 20 need not mean the same in the two tools.
- For each set we report the true variants lost and the false calls removed.
