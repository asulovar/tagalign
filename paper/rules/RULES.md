# TagAlign-only search in the St. Louis family: rules, fixed before the run

Written Dec 25 2026, 19:45 UTC, before any step below was run.

**This is a recovery test, not a blind one.** We already know the family's events. The cutoffs below are general (genotype quality 20, usual depth, no trace in a parent) and none was set by looking at the known events.

**Inputs, and nothing else:** TagAlign v3.5.0 (a4922a0) calls of the four people on GRCh38 and TagAlign's own alignments. No genome assembly of the family at any step: not for candidates, not for phase, not for which copy was inherited. The GRCh38 reference sequence is used to name repeats.

**Limit known beforehand.** TagAlign's full alignment files were not at hand when this was written. On hand are TagAlign's alignments at the places of the published pages (297 MB). So steps 1 to 3 run genome-wide from the calls, and steps 4 to 7, which need reads, run only inside those places. For 4 to 7 the number of extra candidates is therefore counted inside the places and nowhere else.

## From the calls alone, all autosomes
1. **New single-base change in the mother.** Her call: one alternative base, genotype 0/1, PASS, quality 20 or more, depth between half and one and a half times her median, 25% to 75% of the reads with the new base. Both of her parents: no call of any kind within 5 bases.
2. **New small insertion or deletion (under 50 bases).** Same rule. It is a "repeat" when the inserted or deleted bases are one unit of a run of three or more units (or five or more of one base) in the reference at that place; otherwise "not in a repeat".
3. **Crossovers in the mother's egg.** Sites where the mother is 0/1 at quality 20 or more and her parents' calls show which parent gave the alternative base (one parent 1/1 or 0/1 at quality 20 or more, the other without a call, or one 1/1 and the other 0/1). The granddaughter received the alternative base where she is 1/1 at quality 20 or more, and the other where she has no call. A crossover is a change of copy with 20 or more sites in a row agreeing on each side. Shorter changes are listed apart as "short switches".
   Crossovers in the grandparents' sperm and egg cannot come from genotypes of one child. They need reads (step 5).

## From TagAlign's reads, inside the places on hand
4. **New mutations.** At each candidate of steps 1 and 2 that lies in a place on hand: reads of each grandparent with the new base or length. Confirmed when both have 10 or more reads and none with it.
5. **Crossovers and conversions in a grandparent's sperm or egg.** SNPs where that grandparent is 0/1 (quality 20 or more) and the calls say which base the mother received from them (the other grandparent is 1/1 or has no call, and the mother's genotype then fixes it). A grandparent's read that covers two or more such SNPs is "all handed on", "none handed on" or "mixed". Away from a crossover, no read is mixed. A crossover is a point where 3 or more reads, and 90% or more of those that cover it, hold handed-on bases on one side only. A conversion is a stretch of 1 to 20 SNPs with handed-on bases on both sides, where 3 or more reads and 90% or more hold the handed-on bases at the flanks but not inside.
6. **A site with two versions on one copy (mosaic or unfinished exchange).** In the mother: her reads are placed on her paternal or maternal copy by the SNPs of step 3's phasing that they cover (2 or more, at most one against). A site has two versions when one copy has 3 or more reads of each of two bases and each is 15% or more, and the other copy has 10 or more reads of one base only. In a grandparent the same, with the two copies told apart by the reads of step 5.
7. **Repeat lengths** (FOXK2 and the other long repeats): TagAlign's own length calls in the structural-variant files of parent and child. New when the child's length on that copy differs from both of the parent's by one unit or more and by more than 1% of the length.

## What is reported
For each class: how many of the known events the rules recover, how many candidates they raise beyond those, and any event they find that the assembly-based search did not have. Extra candidates are counted as raised. They are not called real unless reads of both grandparents were looked at.
