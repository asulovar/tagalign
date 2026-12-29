# Rules for three comparisons on the same reads

Written 25 December 2026, before any call set was compared. The commit time of this file is the record. Nothing below changes after the first score; if something must change, the change and its reason are added at the end and both results are shown.

## Already seen before these rules
- Final TagAlign scores (a4922a0) against GIAB v4.2.1 for all five people, and against his HPRC assembly for HG005's repeats.
- Published scores: Clair3 on HG003 PAY87794, HG005 PAW88001 and other flowcells; DeepVariant 1.10 on HG003; Sniffles2 and others on HG002.
- Ten example loci where hosted pbsv fails. They were chosen for that and are not scored apart.
- GIAB's DeepVariant and GATK4 calls at the 156 and 441 benchmark errors.
Not seen: any count of pbsv or Sniffles2 against HG005's assembly.

## All checks
- TagAlign: frozen calls, commit a4922a0. No other caller is run. No result is used to change the caller.
- Autosomes only. PASS records only (or no filter).
- All calls, and calls with GQ 20 or higher where the file has GQ. A tool without GQ gets the first only.
- 95% intervals and paired differences: 1,000 bootstrap samples of 10 Mb blocks, seed 1, the same blocks for every tool. A difference counts when its interval excludes zero.
- Wins, losses and ties are all reported.

## Check 1. Small variants, five people, one flowcell each
- TagAlign and public Clair3 1.0.8 calls (Oxford Nanopore, 2025.01 release, sup) of HG003 PAY87794, HG004 PAY87778, HG005 PAW87816, HG006 PAY77227, HG007 PAY12990.
- hap.py 0.3.14 with vcfeval, GIAB v4.2.1 and its regions, for both.
- Main result: the difference in SNP F1 and in indel F1, all PASS calls, per person.
- Depth differs and is stated: TagAlign used 30x of 40.7x for HG003 and 30x of 35.6x for HG007, Clair3 all reads.

## Check 2. Structural variants and long repeats, HG005. THE MAIN CHECK
**Call sets.** HiFi: TagAlign and pbsv 2.3.0, both from GIAB's 15 and 20 kb chemistry 2 reads. Nanopore: TagAlign and Sniffles2 2.0.7, both from PAW87816. HiFi is compared with HiFi and nanopore with nanopore.

**Truth.** HPRC release 2 assembly of HG005 (hifiasm 0.19.9, trio, December 2024), read through the HPRC chain files to GRCh38 (Minigraph-Cactus). None of the compared callers built it. It is not free of shared data if HiFi reads of the same cells went into it; that is stated. HG005 is not in TagAlign's index.

**Places.**
1. Seeds are the interval of every record of 30 bp or more of the four call sets, and every gap of 30 bp or more in either chain.
2. A seed that touches a tandem repeat (GIAB stratification v3.3, AllTandemRepeats) grows to the whole repeat. 100 bp are added on both sides, and places that then touch are joined. All tools get the same places.
3. A place is scored when, on both haplotypes, exactly one chain of 100 kb or more spans it and both of its ends are aligned; when neither assembled stretch touches a region that HMM-Flagger v1.2.1 marks from HiFi or nanopore reads; and when it is 100 kb or shorter. The number left out is given.

**Allele length.** The true change is the length of the assembled stretch minus that of GRCh38. A tool's change is the sum of its records of 30 bp or more in the place, by genotype. DUP adds its length, INV adds none, BND is left out. Smaller records are not used for any tool. Phase is ignored for every tool: with several heterozygous records, the assignment to two alleles that fits the truth best is taken (12 heterozygotes at most; beyond that the order in the genotype field).

**Right.** Two called alleles are paired with the two true ones so that the number of right alleles is largest. An allele is right when the lengths differ by at most 10 bp or 5% of the true change, whichever is larger.
- Recall: of true alleles that change by 50 bp or more, the share that is right.
- Precision: of called alleles that change by 50 bp or more, the share that is right.
- A homozygous change is two alleles, so genotype counts.

**Main result.** F1 of right alleles, all PASS calls: TagAlign minus pbsv on HiFi, TagAlign minus Sniffles2 on nanopore.

**Also reported**, without changing the main result: right length within 1 bp and within 30%; a change of 50 bp or more seen at all in the place, whatever its length; tandem repeats and other places; sizes 50-249, 250-999, 1,000-4,999, 5,000 and more; places where the two true alleles differ from each other and both change; segmental duplications (stratification v3.3); GQ 20 or higher; every place inside GIAB v4.2.1 regions.
A second method on the same truth is not run here.

## Check 3. HG002, the public benchmark's own settings
- Final TagAlign HG002 calls, HiFi and nanopore, against T2T-Q100 v1.1 (28,188 SVs), Truvari 5.2, `--passonly -r 1000 --dup-to-ins -p 0 --sizemax 50000`, then refine with wfa, as in github.com/kcleal/SV_Benchmark_CMRG_GIAB.
- Sniffles2 2.0.7 calls of PAW70337 go through the same command. That page has Sniffles2 2.6.0 on other reads at 77.85, which shows how far our run reproduces theirs.
- Main result: refined F1 beside the page's table. HG002 trained TagAlign's networks and its reads differ, so this can only support, not decide.

## The 156 and 441 benchmark errors
- Counts right for TagAlign HiFi, TagAlign nanopore, and GIAB's own DeepVariant and GATK4 input call sets (versions read from their headers). Both lists are always shown together. The 156 were found where TagAlign disagrees with GIAB, and GIAB was built partly from these inputs, so that list favours TagAlign.

## Change 1, made after the first result of check 2 (25 December 2026)
**What was found.** The pbsv file that GIAB hosts has holes: no record of any kind, filtered ones included, over stretches such as chr16:0-6.26 Mb, chr19:0.08-5.75 Mb, chr18:0.11-4.89 Mb and chr20:0-4.1 Mb, where the assembly and both nanopore call sets have hundreds. A file that ends there says nothing about pbsv. The first result, with the holes counted against pbsv, was F1 89.94 for TagAlign and 78.49 for pbsv.
**The change.** In each pair, places inside a stretch of 1 Mb or more without any record in either file of that pair are left out for both tools. This is the main result from here on, because it is the fairer one to pbsv. The first result is still shown, and so is the same with 300 kb instead of 1 Mb.
**Depth.** pbsv used all seven cells (median depth 47 at its records). TagAlign used a 55% sample of the same reads (27.7x).
**Added check.** The assignment of heterozygous records that ignores phase helps a tool that writes more records. TagAlign is therefore also scored with its own phase kept, and the other tools as before.
