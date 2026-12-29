# TagAlign on four CEPH 1463 members: rules fixed before any result
Written 2026-12-25T23:06:09Z, before any read of this family was aligned with TagAlign.

**Genomes**: NA12877, NA12878, NA12879, NA12886.
**Software**: TagAlign v3.5.0, commit a4922a0, 458-haplotype index, v3.2 models, second-model weight 0.40. No member of this family is in the index list we use; checked by name before the run.
**Reads**: all primary records of the public GRCh38 HiFi BAMs, returned to original strand with base qualities, no alignment kept. NA12877 and NA12878 are sampled to about 45x by a hash of the read name (seed fixed in the script); NA12879 and NA12886 use every read.

## A. The three loci of the public survey (known in advance, so this is confirmation, not discovery)
chr14:32,568,616 (NA12879); chr3:1,190,325 (NA12886); chr5:9,617,833 (NA12878).
Reads: primary, MAPQ>=20, base quality>=20. Each child read is assigned to the paternal or maternal haplotype from SNVs within 20 kb at which the parents' genotypes fix the origin, the tested site excluded (>=2 votes, <=1 against).
CONFIRMED if both alleles have >=4 reads and >=20% on the paternal haplotype, the maternal haplotype is >=95% one allele with >=8 reads, no third allele >5%, and the transmitting father's two homologs are each >=90% one allele with >=5 reads.
chr5: father NA12891 is not in this set, so his homologs come from the published genotypes; this locus can be confirmed in the child only.
NOT CONFIRMED otherwise; the counts are reported either way.

## B. Origin test
Consecutive heterozygous SNVs of the father, phased on his own reads, are read across the site on each child molecule: transmitted homolog, other homolog, and maternal alleles. Reported: tract bounds (last flanking marker on each side), number of variants inside the tract, and whether either allele is absent from the maternal homolog. TOP TIER needs >=2 variants that segregate together, match the father's other homolog, and differ from the maternal homolog at >=1.

## C. Genome-wide search in four gametes (two sperm of NA12877, two eggs of NA12878)
Same thresholds as survey/CRITERIA.md stages 1 to 3, run on TagAlign's alignments and calls (one technology; candidates by HiFi reads alone), with the checks that were post hoc in the survey now fixed in advance: reject linked differences absent from the transmitting parent (>=2), tandem repeats with period 1-80 bp (>=80% self-match around the site), split haplotype at >=1.4x the depth of the other, and a rarer allele seen at >=3% on unrelated haplotypes of the same base. Classes TEST, CONTROL 1, CONTROL 2 and BOTH HET are each reported, BOTH HET now counted with TEST when the transmitting parent is heterozygous and the reads show which haplotype is split.
The two loci of A in these gametes are reported as known; only others count as found by TagAlign.

## Wording
"Consistent with post-meiotic segregation of unrepaired heteroduplex DNA". The alternative, postzygotic gene conversion from the homologous chromosome, is named wherever an allele is shared with the maternal homolog.

## Order of the analysis (added 2026-12-25T23:11Z, before any TagAlign read of this family exists)
C, the genome-wide search over every testable gamete, is the primary analysis and is run and written down first, blind to the loci of A: they pass or fail C by the same thresholds as any other site, and the result states whether C finds them unaided. A and B follow. Loci are never aligned alone; only whole genomes are used.
The four genomes were chosen because the survey of published alignments placed the three loci in three of them. They therefore give no rate, and every report says how they were chosen. A rate needs all testable gametes of a set defined without reference to the survey result.
Reads: run_ceph1463.sh in this folder (md5 084ede61); restoring reads from the public BAM was tested on 502 primary records, 502 of 502 identical in sequence and quality to the original strand.

## D. Does TagAlign make the identification better? (added 2026-12-25T23:19Z, before any TagAlign read of this family exists; applies to whichever genomes are run)
**Same input to both arms.** Arm T: TagAlign's alignments. Arm P: the public alignments of the same people, cut to the same read names (same hash and fraction for sampled parents). Same reference coordinates, same gametes, same relatives available for the checks. The survey's 50 clusters are NOT the comparator: they come from 14 children, full depth and all relatives. Of those 50, 19 are in NA12877, 19 in NA12878, 3 in NA12879, 2 in NA12886 and 7 in the fourth generation; the three loci are in NA12878, NA12879 and NA12886.
**Candidate sites**: the union of the stage 1 sites from the published genotypes and from TagAlign's own calls, both filtered by the same stage 1 thresholds. Every site of the union is read in both arms, so neither caller decides what the other arm sees.
**Count**: clusters (sites of one child within 20 kb) that pass stages 1 to 3 of survey/CRITERIA.md BEFORE the added checks of section C, per arm. A second count is made after the added checks. Three outcomes per cluster: one of the three survey loci; rejected by an added check (duplicated sequence, tandem repeat, 1.4x depth, recurrent allele, mixed in a descendant) = artefact; neither = unresolved, listed one by one and never called false.
**Primary measure**: artefact clusters in arm T against arm P, paired by cluster, exact McNemar test, two-sided. **Beside it**: testable sites per arm, and sensitivity per arm from the same 350 simulated splits, since an arm that loses reads also loses artefacts.
**TagAlign is called better only if** it passes every survey locus that arm P passes, its artefact count is lower with P < 0.05, and its simulated sensitivity is not more than 5 percentage points below arm P. Any other result is reported as equal or worse, with the counts.
**Unaided search** (separate): stage 1 from TagAlign's own calls only, run blind; does it return the survey loci? Reported yes or no for each.
**Limits**: the added checks were devised on public alignments, so they may describe that arm's artefacts better. The loci were known from the public data, so discovery is not claimed for TagAlign.

## E. Indels, tandem repeats and structural variants (added 2026-12-25T23:44Z, before any TagAlign read of this family exists; run on HOLD)
Same question as for SNVs: do both alleles of the transmitting parent segregate on the child's single haplotype from that parent? Each class is counted and reported apart, with its own denominator and controls.
**Site**: transmitting parent heterozygous with two alleles that differ in length (or an inversion), each supported by >=5 reads on one homolog with >=90% purity; the other parent homozygous. The child's reads are assigned to haplotypes from SNVs outside the variant, never from the variant itself.
**Allele of a read** (reads that span the variant with >=100 bp aligned on both sides):
- Indel 1-49 bp outside repeats: exact length and sequence.
- Tandem repeat: length of the whole array between fixed flanks. Used only if the parent's two alleles differ by >=2 units and by >=3 times the spread (median absolute deviation) of read lengths on either parental homolog. A read counts for the nearer parental allele only within that spread. Homopolymers and arrays of 1-2 bp units are excluded.
- Structural variant >=50 bp: insertion or deletion length within 10% and breakpoints within the repeat-resolved interval; inserted sequence >=95% identical to the parental allele. Inversions need reads over at least one breakpoint in both orientations.
**Pass**: >=4 child reads and >=20% for EACH of the two parental alleles on the transmitted haplotype; the other haplotype >=95% one allele (>=90% for repeats) with >=8 reads; all checks of section C except the tandem-repeat filter, which would remove the class being tested.
**The decisive test for repeats**: both lengths must be the parent's two inherited alleles. A new length, or a ladder of lengths, is repeat instability after fertilization and is reported as such, never as heteroduplex. Stutter is measured in the parent's homozygous or single-homolog reads at the same locus.
**Controls**: the same split at loci where the transmitting parent is homozygous (CONTROL 1 and 2 as for SNVs). A class is reported as a signal only if its rate at heterozygous transmitting parents exceeds its control rate (Fisher exact test, P < 0.05); single loci are otherwise described one by one.
**Linked evidence**: SNVs inside the tract that switch with the variant are reported. An indel or structural variant with >=1 linked SNV matching the parent's other homolog, and differing from the other parent's haplotype, enters the top tier.
**Alternatives named**: postzygotic gene conversion from the other homolog, postzygotic repeat mutation, and a mapping or read-length bias against the longer allele. The share of spanning reads for each allele is given for the parent, where both alleles are expected at equal depth.
**Comparison of section D**: repeated per class, on the same reads in both alignments.

## Six genomes (added 2026-12-26T01:16Z, before any TagAlign read of this family exists)
NA12877, NA12878, NA12879, NA12886, NA12891, NA12892, whole genomes. This replaces the set of four above.
Why these six: they are the smallest set in which the transmitting parent of all three survey loci is sequenced, and they give six testable gametes (NA12878: one sperm of NA12891, one egg of NA12892; NA12879 and NA12886: one sperm of NA12877 and one egg of NA12878 each). Chosen with knowledge of the survey: no rate is claimed.
Reads: NA12877 115x, NA12878 114x and NA12892 64x (measured at four windows) are sampled to about 45x; NA12879, NA12886 and NA12891 (46x) are used whole.
chr5:9,617,833 can now be tested in full, father included. Sections C, D and E apply to all six gametes.

## How sections C and E are run (added 2026-12-26T01:22Z, before any TagAlign read of this family was opened)
Program: search/pms_search.py. Every testable site is read in the alignments; TagAlign's calls give only the parents' genotypes, the phasing SNVs and the positions of length variants. Changes from the text above, all made before results:
- The allele-share screen of stage 1 (binomial test) is dropped. The split is read directly on each haplotype: >=4 reads and >=20% for each allele, third allele <=5%, other haplotype >=8 reads and >=95% one allele. This gives an exact count of testable sites per class and gamete, and does not depend on how the caller weighs the alleles.
- Parental homologs are phased by the parent's own reads, not by transmission, so a site inside a crossover interval can be tested. Each homolog must carry one allele in >=90% of >=5 reads (lengths too).
- Votes for a haplotype come from SNVs within 20 kb, never from the tested variant.
- BOTH HET sites with resolved parental homologs are counted with TEST, and also given apart.
- Length variants: inversions, breakends and variants split over several alignments are not tested, and intervals over 1,200 bp are counted but skipped. Results are also given at the stricter St. Louis thresholds (>=6 reads and >=25%).
Test on the PUBLIC alignments (six windows of 200 kb, public genotypes): the three survey loci pass every condition, including both parental homologs; the other 8 sites (4 TEST, 4 CONTROL 1) fail the parental homolog condition.

## Depth check, corrected (added 2026-12-26T02:41Z, before any TagAlign search result exists)
Found while testing merge_pms.py on the public reads: the survey applied its 1.4x depth check only to the two deeply sequenced parents (NA12877, NA12878), and its note did not say so. Applied to everyone, it would have removed chr3:1,190,325 in NA12886 (20 against 13 reads, 1.5x), a ratio that chance gives often at that depth (one-sided binomial P = 0.15).
Rule used from here on, the same for everyone: the split haplotype has >=1.4x the depth of the other AND that excess has one-sided binomial P < 0.05. This wording was chosen knowing that the chr3 locus passes it on public reads. Results are also given with the plain 1.4x rule.
Scoring program: search/merge_pms.py.

## Depth reached (added 2026-12-26T03:26Z)
NA12877 came out at 35.4x (chr20), not 45x: the four sampled windows overestimated the depth of the full file (about 91x). The run was not changed. NA12878 is expected near 35-36x by the same fraction. All thresholds stay as they are; the result is read with the lower power.

## First result and second version of the search (written 2026-12-26T06:33Z, after the first result was seen, before the second run)
First run (pms_search.py, 14,385 windows, 2 skipped as too deep): all three survey loci pass every rule unaided. But 663 clusters pass at heterozygous transmitting parents (8.75 M testable sites) and 663 in the controls (8.23 M), P = 0.875. 499 of 573 passing CONTROL 2 sites and 545 of 588 TEST sites have the REFERENCE base as the rarer allele, and the example sites lie at the edge of homopolymers and short repeats: the substitution is written as an insertion plus a deletion in some reads and as a substitution in others. That is an alignment-representation artefact, not segregation. 91 sites pass in both siblings.
Changes in version 2, all applied to every class alike:
1. A base within 5 bp of an insertion or deletion of the same read is not used, neither for the test nor for haplotype votes. This is the rule of the St. Louis search (gw.py), left out of version 1 by oversight.
2. A homozygous parent must be pure in its own reads (>=95% of >=10). Version 1 tested the purity of heterozygous parents only, which let CONTROL 2 sites through.
3. A site that passes in both siblings is rejected (independent gametes).
4. Length variants: the difference must also be seen over a 300 bp wider interval, so that an insertion placed elsewhere in some reads is not counted; the controls are given apart for parents homozygous for the reference and for the variant length.
These changes were made after seeing the first result. Both results are reported. On the six public test windows the three survey loci pass and all other sites disappear.

## Independent technology: nanopore reads (written 2026-12-26T07:15Z, before any nanopore read was looked at)
Public nanopore alignments (platinum-pedigree-data/data/ont/mapped/GRCh38) at the four loci. Reads are placed on the two haplotypes by the family's SNVs within 20 kb (3 or more votes, at least 80% one way, the tested site left out). Supported: on the split haplotype both parental bases are seen in 2 or more reads and the rarer one is 10% or more, while the other haplotype of the same person, and the single-allele haplotypes of the parents, show the wrong base in clearly fewer reads. Not supported: 10 or more reads on the split haplotype and the rarer base absent or at the error level. Otherwise not testable.

## Enrichment of the four loci in published recombination intervals (written 2026-12-26T18:04Z, before the published breakpoint table was read for this test)
Existing data only. Known before this rule was written, and so not blind: chr14:32,568,616 lies at a published crossover of the same gamete (survey note), and chr5:9,617,833 lies at a switch between the homologs of NA12891 seen in reads. What the test adds is the expected fraction and whether the intervals stand without the site.
- Loci: the four loci of the genome-wide TagAlign search and no others. The search did not use crossover positions.
- Intervals: Supplementary Table 8 of Porubsky et al. 2025, sheet G2-G3, GRCh38 coordinates; rows of the same child and the same transmitting parent. A locus is INSIDE when its position lies within a published interval of its own gamete. Sensitivity: intervals widened by 5 kb on each side.
- Independence of the site: for a locus that is inside, the interval is redefined from the reads without the site: the nearest heterozygous variants of the transmitting parent on either side at which the reads of the child's inherited haplotype carry one parental homolog on the left and the other on the right (file four_loci_placement.txt). The locus counts only if it lies between those two variants.
- Expected fraction, per gamete: SNVs of the joint call set at which the transmitting parent is heterozygous (GQ >= 20) that fall in the published intervals of that gamete, over the testable sites of that gamete in the search (TEST plus BOTH HET, summary2.txt). The numerator is unfiltered and the denominator filtered, which raises the expected fraction and works against enrichment. Also given: the fraction of autosomal sequence inside the intervals. The larger of the two is used.
- Statistic: probability that k or more of the four loci are inside, each with its own gamete's expected fraction (exact, one-sided). Given for the six gametes together as well, because a locus could have been found in any of them.
- The two loci described by a maximal tract (chr3, chr4) are in the same test and counted as outside unless a published interval of their gamete contains them; for them the distance to the nearest published breakpoint of the gamete is given, and whether they are in the published list of conversion tracts (Supplementary Table 9).
- St. Louis loci (chr9:17,244,618 and chr6:169,488,146) are given apart with that family's own crossover list, if intervals defined without the site are on hand; they are not pooled.
- Fixed reading: four loci cannot give a rate. A P below 0.01 with two or more loci inside is reported as "more often at recombination sites than chance placement predicts"; one locus inside is reported as one locus.
- 2026-12-26T18:20Z, POST HOC, after the result of this test was seen. chr5:9,617,833 is outside the published intervals; the nearest one of its gamete is 102 kb to the right, and NA12891 has no heterozygous SNV in the joint call set between 9,617,965 and 9,718,168. Added check: public nanopore reads of NA12891 that span that whole segment, to tell whether the switch seen at 9,617,400 to 9,617,965 persists to 9,718,168 (then it is the published crossover, displaced) or reverts (then it is a short tract). Reported whatever it shows.
