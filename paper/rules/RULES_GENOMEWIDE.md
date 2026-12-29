# Rules of the genome-wide TagAlign-only search, St. Louis family

Fixed 2026-12-25 20:18 UTC, before any whole-genome alignment was read. Until now TagAlign's reads were on hand at 198 known places only (12.7 Mb). The scripts in job/ carry these rules as code; their checksums are in job/MD5SUMS.expected.

**Inputs.** TagAlign v3.5.0 (a4922a0) calls of the four people and TagAlign's four alignments on GRCh38. No assembly, no other aligner, no list of known events. Autosomes only, in windows of 200 kb with 25 kb of margin.

**How the rules were chosen.** They were written from how each event should look in reads, then tried on the 198 known places. Three settings were changed after that trial and are therefore tuned on known events: a read is placed on a copy by 2 SNPs (was 3), the two-version rule C2 asks for 6 reads and 25%, and a grandparent's handed-on bases are taken from the mother's reads. The whole-genome run is the first test of these rules on places they were not tuned on.

## Shared steps
1. A read is used if it is a primary alignment. Bases within 5 of an insertion or deletion in the read are not counted in step C.
2. Copies. Mother: paternal and maternal copy, from sites where she is heterozygous (GQ 20 or more) and the grandparents' calls say which base came from whom. Grandparents: the copy handed to the mother and the copy not handed on, with the handed base taken from the mother's reads on that copy (3 or more reads, 90% or more). Granddaughter: maternal copy from sites where she is heterozygous and the mother is homozygous.
3. A read is placed on a copy by 2 or more of its SNPs, with at most 1 against.
4. A window where one person has more than 4,000 reads is skipped and listed.

## A. New mutations of the mother
Candidates come from the calls alone (RULES.md, steps 1, 2 and 7): called in the mother, no record in either grandparent. Each is then read in the alignments.
- **Confirmed:** each grandparent has 10 or more reads and none with the new allele; in the mother 3 or more reads with it on one copy, and the other copy has none with it (or fewer than 5 reads).
- **Parents clean, copy unclear:** the grandparents pass, the mother's reads cannot be placed.
- **Seen in a grandparent:** any read of a grandparent carries it. Not a new mutation.
- Repeats and indels: a read carries the allele if it has an insertion or deletion of the same length within 15 bases.

## B. Crossovers and gene conversions
- **Crossover in a grandparent's egg or sperm:** 3 or more reads of that grandparent that each switch once between the handed and the not handed copy, with 2 or more SNPs on each side, and they are 90% or more of the reads that span both sides.
- **Gene conversion (grandparent to mother, mother to granddaughter):** a run of 1 to 20 SNP sites where the child's copy carries the base of the parent's other copy, flanked within 20 kb on both sides by sites where it carries the expected base. Every base is read in reads: 3 or more reads, 90% or more, each read anchored by a SNP on each side of the site.

## C. Two versions on one copy (changes present in part of the blood)
Raw rule, every base of the genome: reads with mapping quality 20 or more; on one copy two bases, each in 4 or more reads and 20% or more, no third base; the other copy has 10 or more reads, all with one base, and that base is one of the two.
Then, in this order:
- depth between half and one and a half times that person's usual depth;
- no other raw hit of the same person within 1 kb, and none of another person within 1 kb;
- mother and granddaughter (the granddaughter on her maternal copy only, her father was not sequenced): each known parent has 10 or more reads. **C1, new base in part of the blood:** no parent read carries the second base. **C2, both bases of an inherited site on one copy:** a parent carries it in 3 or more reads, and each base on the copy has 6 or more reads and 25% or more. One or two parent reads: dropped.
- grandparents: not within 25 kb of a crossover of that grandparent found in step B; the other grandparent has no read with the second base; the second base is in 35% or fewer of the grandparent's reads. **C3, in part of a grandparent's blood and handed on:** the mother carries it in 3 or more reads on the copy from that grandparent and in none on her other copy. **C4, not handed on:** no read of the mother or granddaughter carries it.

## What is fixed about the reading of the results
- Any event that is not in the family's published lists or in ours is a candidate until the family's public stem-cell clones (SRA PRJNA1494033) are read at that place. It is reported as confirmed in the clones, not confirmed, or not testable.
- The number of candidates per class is reported whatever it is. It is the measure of how many false events the rules raise.
- C4 cannot be checked by inheritance and is the weakest class.
- Nothing is called new to science without a literature check.

## Trial on the 198 known places (TagAlign read slices, before the run)
| class | known events found | other events raised in 12.7 Mb |
|---|---|---|
| new single-base mutations of the mother | 29 of the 29 that the calls raise (33 are known; 4 are not raised by the calls); 3 later mutations also pass | 1 candidate, seen in a grandparent, dropped |
| small indels outside repeats | 2 of 3 confirmed | 0 |
| repeats | 0 of 3 that the calls raise pass the read rule (7 "seen in a grandparent") | 0 |
| crossovers, grandfather | 23 of 26 | 1 (the known conversion at chr1:4,792,847 read as a switch) |
| crossovers, grandmother | 39 of 45 | 0 |
| gene conversions | 8 of 10 (missing chr1:4,792,847 and chr7:155,907,035) | 0 |
| two versions on one copy | 9 of 10 (missing chr5:156,747,358) | 5: chr18:22,595,882, chr19:45,640,418, chr7:155,891,428 (C2), chr11:116,818,640 (C3), chr1:159,818,974 (C4) |

The repeat rule is weak: allele lengths in long repeats differ between reads by a few bases, so "same length within 15 bases" fails. Repeats found genome-wide by this rule will be few, and the 23 known ones stay "found with assembly help".
The slices sit at known events, so the five extra two-version places are not a rate for the genome. The whole-genome count is.

## Clone check: verdicts fixed 21:14 UTC, Dec 25, before any whole-genome result was seen
Each stem-cell clone grew from one blood cell, so on one copy a clone can carry only one base. Clone reads are picked by 31-mers, aligned to GRCh38 around the place (minimap2, for this check only) and put on a copy by TagAlign's SNP calls, with the same code as the search (clone_report.py). Preview on the five extra places of the trial: chr18:22,595,882 shows both bases on one copy inside each of the mother's clones, so it is duplicated sequence.
- **Rejected, duplicated sequence:** a single clone shows both bases on the same copy, 2 or more reads each. Applies to every class.
- **A, new mutation of the mother:** confirmed if a clone of hers has 2 or more reads with the allele and the grandparents' clones have none (5 or more reads each). Not confirmed if both her clones have 5 or more reads on that copy and none with it. Otherwise not testable.
- **B, conversion:** confirmed if the child's clone reads on the child's copy carry the converted base (2 or more, all of them) and the parent's clone shows the parent's two copies with different bases. One read against: not confirmed.
- **C1, new base in part of the mother's blood:** confirmed if at least one of her clones carries it on that copy (2 or more reads, no read of the other base on that copy in that clone). If both clones have 5 or more reads on that copy and none with it: not confirmed, because a change in few cells cannot be told from an error this way.
- **C2, both bases of an inherited site on one copy:** confirmed if her two clones carry different bases on that copy. If both carry the same base, 4 or more reads each: consistent, not confirmed. 
- **C3, in part of a grandparent's blood and handed on:** the mutation is confirmed if the mother's clones carry it on the copy from that grandparent and the other grandparent's clone has none. Its presence in only part of the grandparent's blood rests on TagAlign's reads, unless the grandparent's clone lacks it (5 or more reads on that copy), which confirms it.
- **C4:** confirmed only if the grandparent's clone carries it; a clone without it says nothing.
- Under 2 reads where 2 are asked: not testable.

## Origin test for class C2, fixed 22:14 UTC Dec 25 2026, before any clone read of the genome-wide C2 candidates

Purpose: show that the second version on the offspring's haplotype derives from the transmitting parent's untransmitted homolog, with several informative variants that also distinguish it from the offspring's other homolog.

**Terms.** Offspring haplotype h was received from parent g. A marker is a variant at which g is heterozygous (SNV at GQ >= 20; small indels and repeat lengths are read as supporting evidence only). At each marker, T is the allele on g's transmitted homolog in the flanking sequence and N the allele on g's untransmitted homolog. O is the allele on the offspring's other homolog (haplotype 1-h). Reads assigned to h form two groups at a mixed marker: one carries T, one carries N.

**Mixed marker.** Both alleles of g on reads of haplotype h, each in 4 or more reads and 20% or more, haplotype 1-h with 10 or more reads of one base.

**Tract.** The maximal run of consecutive markers of g that are mixed on h and linked: among reads of h that span two adjacent mixed markers, 90% or more carry T at both or N at both. The tract is bounded on each side by the nearest marker at which reads of both groups carry one allele (90% or more of 3 or more reads per group). The maximal span is the distance between those two bounding markers.

**Ranks.**
1. *Origin shown by several markers.* Two or more linked mixed markers, and at one or more of them N differs from O. The N group then cannot be a copy of the offspring's other homolog, nor reads of that homolog assigned to the wrong haplotype.
2. *Several markers, origin not separable.* Two or more linked mixed markers, N equal to O at every one.
3. *Single marker, N differs from O.* Excludes the other homolog as donor at that base; a recurrent mutation to the parental allele remains formally possible.
4. *Single marker, N equal to O.* The untransmitted parental homolog and the offspring's other homolog are both possible donors.
5. *Unbounded.* No bounding marker within the reads on one or both sides.

**Screen for ranks 1 and 2 genome-wide.** Rule C2 as run keeps only isolated sites (it drops any site with another hit in the same person within 1 kb), so tracts with several markers are sought in the raw hits: two or more raw hits on the same person and haplotype within 10 kb, depth within 0.5 to 1.5 times the usual depth at each, and no raw hit of another family member within 1 kb. Linkage in reads is then read from the alignments at those places.

**Paralogous sequence.** Independent of rank, a candidate is rejected when a clone (one cell) carries both alleles on that haplotype (2 or more reads each), as fixed above. Ranks are assigned before the clones are read; the clone verdict is reported beside the rank and does not change it.

## Cell-line test of class C2 candidates of PAN027 (fixed 23:20 UTC, 25 December 2026, before any cell-line read at these sites was looked at)

Applies to candidates of PAN027 that the clones did not reject (verdicts "consistent, not confirmed" and "not testable"). The two known loci are in the list as positive controls. PAN028 has no cell-line reads and is not tested.

**Reads.** Cell-line HiFi reads of PAN027 aligned to her finished genome (v1.3.1, Human Pangenomics open bucket). The GRCh38 site is placed on the assembly haplotype that corresponds to h (paternal for haplotype 0, maternal for haplotype 1) by aligning 801 bp of GRCh38 around it; reads with mapping quality below 20 are not counted.

**Clone allele.** The allele carried on haplotype h by the clone reads (both clones together): one allele in 2 or more reads and no read of the other. Sites without a clone allele are not testable.

**Verdicts.**
- *Supported by the cell line:* the cell line carries the allele that the clones lack in 4 or more reads and in 75% or more of its reads of the two alleles on h.
- *Not supported:* the cell line carries the clones' allele in 75% or more of 8 or more reads.
- *Both alleles in the cell line:* each allele in 25% to 75% of 8 or more reads. Reported apart; the same mixture in a second DNA source by the same sequencing chemistry does not separate mosaicism from recurrent read error.
- *Not testable:* everything else (site not placed on her genome, fewer reads).

A supported site is a candidate at the evidence level of chr9:17,244,618 before its origin test, not a finding; each is then looked at read by read for repeats and paralogous sequence.

## Genotype comparison of clones and cell line, with control sites (fixed 23:29 UTC, 25 December 2026)

Written after the cell-line test above had been read (11 of 165 sites "supported", the two known loci among them) and before the reads of the comparison below were looked at. It is an extension and is reported as such.

**Why.** The haplotype-level test depends on assigning clone reads to haplotypes. A comparison of genotypes does not, and neighbouring ordinary heterozygous sites give the rate at which clones and cell line differ where the blood shows no mixture.

**Sites.** (1) The 165 class C2 candidates of PAN027 not rejected by the clones. (2) Control sites: every SNV at which TagAlign calls PAN027 heterozygous (GQ 20 or higher, biallelic) within 5 kb of one of the 165, the candidates themselves excluded.

**Clone genotype.** All reads of the two clones of PAN027 together, without haplotype assignment: heterozygous if each allele has 3 or more reads and the rarer one 25% or more; homozygous if one allele has 10 or more reads and the other none; otherwise unclear.

**Cell-line genotype.** HiFi reads of her cell line on both haplotypes of her finished genome together (mapping quality 20 or higher; the site placed on each haplotype separately): heterozygous if each allele has 4 or more reads and the rarer one 25% or more; homozygous if one allele has 16 or more reads and the other none; otherwise unclear.

**Verdict.** Discordant: one source heterozygous and the other homozygous. Concordant: the same genotype. Otherwise not comparable. The count of discordant control sites is reported beside the count of discordant candidates.
