//! What the genotypes of the parents say about which allele of a call came from the father.

use std::collections::HashMap;
use std::io::{self, BufRead};
use std::ops::Range;
use std::path::Path;

use rayon::prelude::*;

use super::reads::Call;

/// Largest log-odds that the parents give one site.
const MAX_FAMILY_VOTE: f32 = 10.0;
/// Bounds of the chance that a parent's genotype is wrong, whatever its quality says.
const GENOTYPE_ERROR: Range<f32> = 0.002..0.5;
/// Chance that a parent carries an allele that its VCF lacks: SNVs, indels and SVs.
const MISSED: [f32; 3] = [0.01, 0.03, 0.08];
/// Chance that an allele of similar but not equal sequence is the same one.
const SIMILAR_ERROR: f32 = 0.1;
/// Changes of at least this many bases may differ in sequence and place between parent and child.
const MIN_SIMILAR: usize = 20;
/// The largest distance between two such changes, and the smallest ratio of their sizes.
const SIMILAR_DISTANCE: usize = 200;
const SIMILAR_SIZE: f32 = 0.9;
const MIN_SV: usize = 50;
/// Below this chance of the better order of alleles, the genotypes of the family contradict.
const CONTRADICTION: f32 = 0.05;

/// A changed stretch of the reference, without the bases that REF and ALT share at their ends.
#[derive(Clone, Copy, PartialEq, Debug)]
struct Change<'a> {
    start: usize,
    end: usize,
    alt: &'a [u8],
}

impl<'a> Change<'a> {
    /// `None` for a breakend or an allele without a sequence of its own (`*`).
    fn new(pos: usize, ref_allele: &[u8], alt: &'a [u8], end: Option<usize>) -> Option<Self> {
        if alt.starts_with(b"<") {
            return Some(Self { start: pos + 1, end: end?.max(pos + 1), alt });
        }
        if !alt.iter().all(u8::is_ascii_alphabetic) {
            return None;
        }
        let same = |(a, b): &(&u8, &u8)| a == b;
        let tail = ref_allele.iter().rev().zip(alt.iter().rev()).take_while(same).count();
        let (r, a) = (&ref_allele[..ref_allele.len() - tail], &alt[..alt.len() - tail]);
        let head = r.iter().zip(a).take_while(same).count();
        Some(Self { start: pos + head, end: pos + r.len(), alt: &a[head..] })
    }

    fn is_symbolic(&self) -> bool {
        self.alt.starts_with(b"<")
    }

    /// Net number of bases gained; for a symbolic allele the number of bases affected.
    fn growth(&self) -> isize {
        let span = (self.end - self.start) as isize;
        if self.is_symbolic() { span } else { self.alt.len() as isize - span }
    }

    /// 0 for a substitution, 1 for an indel, 2 for an SV.
    fn class(&self) -> usize {
        match self.growth().unsigned_abs() {
            0 => 0,
            n if n < MIN_SV => 1,
            _ => 2,
        }
    }

    /// Whether both can be calls of one allele that was written down a little differently.
    fn resembles(&self, other: &Self) -> bool {
        let (a, b) = (self.growth(), other.growth());
        let kind = |c: &Self| if c.is_symbolic() { c.alt } else { b"" };
        let (small, large) = (a.unsigned_abs().min(b.unsigned_abs()), a.unsigned_abs().max(b.unsigned_abs()));
        kind(self) == kind(other)
            && a.signum() == b.signum()
            && small >= MIN_SIMILAR
            && small as f32 >= SIMILAR_SIZE * large as f32
            && self.start.abs_diff(other.start) <= SIMILAR_DISTANCE
    }

    fn size(&self) -> usize {
        (self.end - self.start).max(self.alt.len())
    }

    /// Whether a haplotype with `other` has neither this change nor the reference in its place.
    /// A small change inside a long deletion still leaves that stretch undeleted.
    fn is_replaced_by(&self, other: &Self) -> bool {
        let overlap = self.start < other.end && other.start < self.end;
        let same_place = self.start == other.start && self.class() > 0;
        let comparable = 2 * other.size() >= self.size() && (self.class() == 0 || other.class() > 0);
        (overlap || same_place) && comparable || self.resembles(other)
    }
}

/// `INFO/END` as a 0-based exclusive coordinate.
pub fn info_end(info: &str) -> Option<usize> {
    info.split(';').find_map(|f| f.strip_prefix("END=")?.parse().ok())
}

/// The calls of one parent: per contig, the lines `POS REF ALT END GT GQ`.
pub struct Parent(HashMap<String, String>);

/// One allele that a parent carries.
struct Carried<'a> {
    change: Change<'a>,
    /// Share of the parent's copies that have the allele.
    share: f32,
    error: f32,
}

/// The alleles that a parent carries on one contig, by start.
pub struct ParentContig<'a> {
    alleles: Vec<Carried<'a>>,
    /// Longest stretch of reference that one of them replaces.
    longest: usize,
}

impl Parent {
    pub fn load(path: &Path) -> io::Result<Self> {
        let mut vcf = super::open_vcf(path)?;
        let mut contigs: HashMap<String, String> = HashMap::new();
        let mut line = String::new();
        while vcf.read_line(&mut line)? > 0 {
            if line.starts_with("#CHROM") {
                super::check_one_sample(&line, path)?;
            }
            if !line.starts_with('#') {
                let cols: Vec<&str> = line.trim_end().split('\t').collect();
                let [chrom, pos, _, ref_allele, alt, _, _, info, format, sample] = cols[..] else {
                    return Err(super::invalid(format!("malformed record in '{}'", path.display())));
                };
                let end = if alt.contains('<') { info_end(info) } else { None };
                let gq = format.split(':').position(|k| k == "GQ").and_then(|i| sample.split(':').nth(i));
                if !contigs.contains_key(chrom) {
                    contigs.insert(chrom.to_string(), String::new());
                }
                let text = contigs.get_mut(chrom).expect("just inserted");
                let gt = sample.split(':').next().unwrap_or(".");
                for field in [pos, ref_allele, alt, &end.unwrap_or(0).to_string(), gt] {
                    text.push_str(field);
                    text.push('\t');
                }
                text.push_str(gq.unwrap_or("."));
                text.push('\n');
            }
            line.clear();
        }
        Ok(Self(contigs))
    }

    pub fn contig(&self, chrom: &str) -> ParentContig<'_> {
        let text = self.0.get(chrom).map_or("", String::as_str);
        let lines: Vec<&str> = text.lines().collect();
        let mut alleles: Vec<Carried> = lines.par_iter().flat_map_iter(|l| carried(l)).collect();
        alleles.sort_by_key(|a| a.change.start);
        let longest = alleles.iter().map(|a| a.change.end - a.change.start).max().unwrap_or(0);
        ParentContig { alleles, longest }
    }
}

/// The alleles of one line that [`Parent::load`] kept.
fn carried(line: &str) -> Vec<Carried<'_>> {
    let cols: Vec<&str> = line.split('\t').collect();
    let [pos, ref_allele, alts, end, gt, gq] = cols[..] else {
        return Vec::new();
    };
    let Some(pos) = pos.parse::<usize>().ok().and_then(|p| p.checked_sub(1)) else {
        return Vec::new();
    };
    let copies: Vec<&str> = gt.split(['/', '|']).collect();
    let error = gq.parse::<f32>().map_or(0.05, |q| 10f32.powf(-q / 10.0));
    let error = error.clamp(GENOTYPE_ERROR.start, GENOTYPE_ERROR.end);
    (1..)
        .zip(alts.split(','))
        .filter_map(|(number, alt): (usize, &str)| {
            let n = copies.iter().filter(|c| c.parse() == Ok(number)).count();
            let change = Change::new(pos, ref_allele.as_bytes(), alt.as_bytes(), end.parse().ok())?;
            let share = n as f32 / copies.len() as f32;
            (n > 0).then_some(Carried { change, share, error })
        })
        .collect()
}

impl ParentContig<'_> {
    /// Chance that the parent passed on each of the two alleles of a call; `None` is the reference
    /// allele.
    fn passes(&self, alleles: [Option<Change>; 2]) -> [f32; 2] {
        // What the parent carries where the child's calls are.
        let mut nearby = Vec::new();
        for (i, allele) in alleles.iter().enumerate() {
            let Some(change) = allele else { continue };
            let reach = self.longest.max(SIMILAR_DISTANCE);
            let from = self.alleles.partition_point(|a| a.change.start + reach < change.start);
            let near = self.alleles[from..].iter();
            nearby.extend(
                near.take_while(|a| a.change.start <= change.end + SIMILAR_DISTANCE)
                    .filter(|a| change.is_replaced_by(&a.change))
                    .map(|a| (i, a)),
            );
        }
        let chance = |share: f32, error: f32| (1.0 - error) * share + 0.5 * error;
        let missed = |c: &Change| MISSED[c.class()];
        let passes = |i: usize| {
            let own = || nearby.iter().filter(move |n| n.0 == i).map(|n| n.1);
            let Some(change) = &alleles[i] else {
                let share: f32 = nearby.iter().map(|n| n.1.share).sum();
                let absent = alleles.iter().flatten().map(missed).fold(0.0, f32::max);
                let error = nearby.iter().map(|n| n.1.error).reduce(f32::max).unwrap_or(absent);
                return chance(1.0 - share.min(1.0), error);
            };
            let equal = own().filter(|a| a.change == *change);
            if let Some(best) = equal.max_by(|a, b| a.share.total_cmp(&b.share)) {
                return chance(best.share, best.error);
            }
            let similar = own().filter(|a| a.change.resembles(change));
            match similar.min_by_key(|a| a.change.growth().abs_diff(change.growth())) {
                Some(a) => chance(a.share, a.error.max(SIMILAR_ERROR)),
                None => chance(0.0, own().map(|a| a.error).fold(missed(change), f32::max)),
            }
        };
        [passes(0), passes(1)]
    }
}

/// The parents of the sample; at least one is known.
pub struct Family {
    pub father: Option<Parent>,
    pub mother: Option<Parent>,
}

/// What the parents say about the heterozygous calls of one contig.
#[derive(Default)]
pub struct FamilyVotes {
    /// Per call: log-odds that the first allele is the father's and the second the mother's.
    pub votes: Vec<f32>,
    /// SNVs compared, and how many of them the parents can hardly have passed on.
    pub snvs: usize,
    pub contradictions: usize,
}

impl Family {
    pub fn vote(&self, chrom: &str, calls: &[&Call]) -> FamilyVotes {
        let father = self.father.as_ref().map(|p| p.contig(chrom));
        let mother = self.mother.as_ref().map(|p| p.contig(chrom));
        // Vote, and the chance of the better order if the call is an SNV.
        let vote = |call: &&Call| -> (f32, Option<f32>) {
            let end = info_end(call.info);
            let alleles = call.alleles.map(|a| a.map(|alt| Change::new(call.pos, call.ref_allele, alt, end)));
            if alleles.contains(&Some(None)) {
                return (0.0, None);
            }
            let alleles = alleles.map(Option::flatten);
            let passes = |p: &Option<ParentContig>| p.as_ref().map_or([1.0; 2], |p| p.passes(alleles));
            let (from_father, from_mother) = (passes(&father), passes(&mother));
            let kept = from_father[0] * from_mother[1];
            let swapped = from_father[1] * from_mother[0];
            let vote = (kept / swapped).ln().clamp(-MAX_FAMILY_VOTE, MAX_FAMILY_VOTE);
            let is_snv = alleles.iter().flatten().all(|c| c.class() == 0);
            (vote, is_snv.then_some(kept.max(swapped)))
        };
        let votes: Vec<(f32, Option<f32>)> = calls.par_iter().map(vote).collect();
        FamilyVotes {
            snvs: votes.iter().filter(|v| v.1.is_some()).count(),
            contradictions: votes.iter().filter(|v| v.1.is_some_and(|p| p < CONTRADICTION)).count(),
            votes: votes.into_iter().map(|v| v.0).collect(),
        }
    }
}
