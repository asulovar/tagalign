# Rules: do SV callers miss the same variants?

Written 29 December 2026, before any of the public call files below was compared with a truth set. Later changes are added at the end with their reason.

**Question:** are the variants TagAlign misses the ones other callers miss, and what do such loci have in common?

## Already known
TagAlign's own scores in all three people; the counts missed by six published callers in the medically relevant genes (no per-variant lists are public); Sniffles2 2.0.7 on HG002 nanopore (recall 74.7%, read from its public summary while looking for files); Li and Qin (arXiv 2509.23057): most erroneous SV calls of nine callers lie in low-complexity regions. That finding is theirs and is cited.

## Call files, none run by us
- HiFi, GRCh38, six callers: TagAlign (a4922a0) and the Human Pangenome Reference Consortium's files for the same person (University of Washington submission): Sawfish 0.12.4, pbsv 2.9.0, Sniffles2 2.2, cuteSV 2.1.0, Delly 1.2.6. The five public callers share one set of reads and largely one alignment; TagAlign used other reads and its own aligner. Their misses can therefore be alike for that reason too.
- Nanopore, a second technology: TagAlign for all three; cuteSV 2.1.1 and Sniffles2 2.3.3 (1000 Genomes ONT Consortium, GIAB samples) for HG002 and HG005.

## Truth
- HG002: T2T-Q100 v1.1, 28,188 SVs in its benchmark regions (matched plus missed records of Oxford Nanopore's public Truvari run). HG002 trained TagAlign's networks.
- NA19240: HGSVC3 calls. HG005: dipcall on his HPRC year-1 assembly. Both held out. Both are cut to autosomes and to HG002's Q100 benchmark regions, so that all three use one part of the genome that a complete assembly resolves well.
- 50 bp to 50 kb, insertions and deletions, sequence written out.

## Missed
- Main, generous on purpose: Truvari 5.6.0, PASS records, same type (duplications count as insertions), start within 2 kb, size within 70%, no sequence or genotype test, a call may match several truth records (`--passonly --pick multi -r 2000 -C 5000 -p 0 -P 0.7 --dup-to-ins`). A variant missed here has nothing of its type and size called nearby.
- Strict, as a check: the paper's genome-wide setting (`--passonly --pick ac -r 2000 -C 5000`).
- **Elusive** = missed by all six HiFi callers under the main setting.
- An elusive variant may still be a difference in how an allele is written. So at each locus (truth records and the tandem repeats they touch, 100 bp added, joined when they overlap) the net length per haplotype of every caller is compared with the truth: right within 10 bp or 5%.

## Tests
1. Overlap. Number of variants missed by 0 to 6 callers, against (i) independent misses at each caller's own rate and (ii) each caller's misses shuffled among variants of the same type, size bin (50-99, 100-299, 300-999, 1,000-4,999, 5,000 and more) and context (outside repeats; tandem repeat under 200 bp, 200-999, 1,000-9,999, 10,000 and more; segmental duplication on its own). 1,000 shuffles, seed 1. (ii) asks whether anything beyond these three properties is shared.
2. TagAlign: share of its misses that others miss, and of each pair of callers.
3. People: is a locus that is elusive in one person elusive in another who also has an SV there, more often than other shared loci?
4. Properties: share elusive by repeat length, size, type, zygosity, two different alleles at the locus, segmental duplication, distance to the chromosome end, GC, repeat unit; then one logistic model with all of them. Intervals: 1,000 bootstrap samples of 10 Mb blocks.
5. Genes: coding exons and the medically relevant genes. Counts only.

All results are kept, also when there is no pattern. Nothing here is used to change the caller.

## Added while scoring (29 December 2026)
- Repeats up to 50 bp apart count as one when a repeat's length is measured.
- After the first result: where the sequence of each insertion of 5 kb or more occurs in GRCh38 (31-mers, both strands, within 100 kb and anywhere; coding exons of 90 bp or more with half of their 31-mers in the insert), because large insertions stood out.
- After the first result: an extra gene copy can be written at another copy, beyond the 2 kb window. For every insertion of 5 kb or more we looked for a PASS insertion or duplication of similar size within 100 kb. This explains 10 of 172 of them; loci with such a call are left out of the gene panel. Copy-number records without INS or DUP type, and breakends, are not counted for any caller.
- **Unresolved** = elusive, and no HiFi caller reaches the right net length on the haplotype that carries the variant.
- After the first result: the same length check for variants that only TagAlign finds. In 1,142 of 2,241 (HG002), 619 of 1,185 (HG005) and 207 of 573 (NA19240) another caller has the right length too, written differently. They are therefore not counted as an advantage.
- Immunoglobulin and T-cell receptor segments are left out of the gene panel, since the DNA comes from B-cell lines.

## Added after the first result: SVs that one caller alone resolves (29 December)

These rules were written after the shared misses were scored, so this part is descriptive.
- Sole finder: the other five callers miss the SV in the main setting and this caller finds it.
- Resolved: only that caller has the right net length (10 bp or 5%) on a haplotype that carries the SV. The same function is used for all six callers.
- Call made by one caller: no call of another caller of the same type starts within 2 kb with 70% of the size (`unique_calls.py`). It is true when Truvari's main setting matches it.

## Added 29 December: repeated misses 
A locus is a repeated miss when all six callers miss an SV there in two or three individuals. Rates use loci that carry an SV in at least two individuals as the denominator. Truth and region as in CONSISTENCY.md (one kind of truth for all three).
