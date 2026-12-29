//! The heterozygous calls of a VCF as sites, and the votes of the reads that cover them.

use std::io;
use std::ops::Range;
use std::path::Path;

use rayon::prelude::*;

use super::solver::VoteTable;
use crate::bam::{stream_alignments, BamRecord, RegionFilter};
use crate::seed::Preset;

/// Reads are loaded in windows of this many reference bases.
const READ_WINDOW: u32 = 1_000_000;
/// Reference bases on each side of a small variant that its reads must cover.
const SMALL_PAD: usize = 6;
/// The same for a length-changing SV, whose placement by the aligner varies more.
const SV_PAD: usize = 100;
/// Calls that change at least this many bases count as SVs.
const MIN_SV: usize = 50;
/// Longer haplotype windows are compared by length alone.
const MAX_SEQUENCE: usize = 3000;
/// Calls next to a site whose alleles are considered in all combinations.
const MAX_NEAR_CALLS: usize = 3;
/// A soft clip this long, this close to an SV breakpoint, supports the SV.
const MIN_CLIP: u32 = 100;
const CLIP_SLOP: u32 = 50;

/// Largest vote (log-odds) of one read at one site.
pub const MAX_VOTE: f32 = 4.0;
/// Vote per base of net length, where only the length is compared.
const VOTE_PER_BASE: f32 = 0.1;
/// A PASS record with explicit alleles.
pub struct Call<'a> {
    pub record: usize,
    /// 0-based VCF position.
    pub pos: usize,
    pub ref_allele: &'a [u8],
    /// The two called alleles, lower VCF number first; `None` is the reference allele.
    pub alleles: [Option<&'a [u8]>; 2],
    pub info: &'a str,
}

/// How a read shows which of the two alleles it carries.
#[derive(Debug)]
enum Evidence {
    /// The base aligned to the site.
    Base([u8; 2]),
    /// Edit distance to the nearest haplotype with each allele inside the window.
    Sequence { haps: [Vec<Vec<u8>>; 2], vote_per_edit: f32 },
    /// The same for windows too long for that: distance in net length only.
    Length([Vec<usize>; 2]),
    /// Only a soft clip at the breakpoint shows the variant.
    Breakpoint,
    /// The reads are not looked at.
    Unknown,
}

/// One heterozygous record.
#[derive(Debug)]
pub struct Site {
    pub pos: u32,
    /// Reference window that a read must span.
    start: u32,
    end: u32,
    /// Whether a long soft clip at `pos` supports the second allele.
    clips: bool,
    evidence: Evidence,
}

/// Genotype `(first, second)` of a sample column, lower allele number first.
pub fn genotype(sample: &str) -> Option<(usize, usize)> {
    let gt = sample.split(':').next()?;
    let (a, b) = gt.split_once(['/', '|'])?;
    let (a, b): (usize, usize) = (a.parse().ok()?, b.parse().ok()?);
    Some((a.min(b), a.max(b)))
}

/// Number of bases by which an inserted or deleted `unit` that ends at `pos` can move to the right.
fn repeat_shift(ref_seq: &[u8], pos: usize, unit: &[u8]) -> usize {
    ref_seq[pos..].iter().zip(unit.iter().cycle()).take_while(|(r, u)| r == u).count()
}

/// Log-odds that one edit in a tract of `copies` repeat units is a true difference.
fn vote_per_edit(preset: Preset, copies: usize) -> f32 {
    let (base, growth) = match preset {
        Preset::Hifi | Preset::OntDuplex => (0.01, 0.0005),
        Preset::Ont => (0.02, 0.002),
    };
    let error = (base + growth * (copies * copies) as f32).min(0.4);
    ((1.0 - error) / error).ln()
}

/// Net log-odds that a link between neighbouring sites must reach. Links that rest on one or two
/// ONT reads are wrong more often than the votes suggest.
pub fn min_link_support(preset: Preset) -> f32 {
    match preset {
        Preset::Hifi | Preset::OntDuplex => 2.0,
        Preset::Ont => 3.0,
    }
}

impl<'a> Call<'a> {
    pub fn parse(record: usize, line: &'a str) -> Option<Self> {
        let mut cols = line.split('\t').skip(1);
        let pos = cols.next()?.parse::<usize>().ok()?.checked_sub(1)?;
        let ref_allele = cols.nth(1)?;
        let alts = cols.next()?;
        let filter = cols.nth(1)?;
        let info = cols.next()?;
        let (first, second) = genotype(cols.nth(1)?)?;
        let allele = |i: usize| match i {
            0 => Some(None),
            _ => alts.split(',').nth(i - 1).map(|a| Some(a.as_bytes())),
        };
        let alleles = [allele(first)?, allele(second)?];
        (matches!(filter, "PASS" | ".") && second > 0).then_some(Self {
            record,
            pos,
            ref_allele: ref_allele.as_bytes(),
            alleles,
            info,
        })
    }

    pub fn is_het(&self) -> bool {
        self.alleles[0] != self.alleles[1]
    }

    pub fn is_symbolic(&self) -> bool {
        self.alleles.iter().flatten().any(|a| !a.iter().all(u8::is_ascii_alphabetic))
    }

    fn end(&self) -> usize {
        self.pos + self.ref_allele.len()
    }

    /// Largest number of bases that a called allele changes.
    fn size(&self) -> usize {
        let change = |a: &[u8]| a.len().abs_diff(self.ref_allele.len()).max(1);
        self.alleles.iter().flatten().map(|a| change(a)).max().unwrap_or(0)
    }

    /// The bases that `allele` inserts or deletes.
    fn indel_unit(&self, allele: &'a [u8]) -> &'a [u8] {
        let common = allele.len().min(self.ref_allele.len());
        if allele.len() > common { &allele[common..] } else { &self.ref_allele[common..] }
    }

    /// Every sequence of `window` that carries allele `side` of this call, combined with any
    /// compatible choice of alleles of the calls `near` it.
    /// The first one carries only this call.
    fn haplotypes(
        &self,
        side: usize,
        near: &[&Call],
        ref_seq: &[u8],
        window: &Range<usize>,
    ) -> Vec<Vec<u8>> {
        type Edit<'e> = (Range<usize>, &'e [u8]);
        let own = self.alleles[side].map(|a| (self.pos..self.end(), a));
        let mut choices: Vec<Vec<Edit>> = vec![own.into_iter().collect()];
        for call in near {
            for k in 0..choices.len() {
                for (i, allele) in call.alleles.iter().enumerate() {
                    let Some(allele) = allele.filter(|_| i == 0 || call.is_het()) else {
                        continue;
                    };
                    let free = |e: &Edit| e.0.end <= call.pos || e.0.start >= call.end();
                    if choices[k].iter().all(free) {
                        let mut more = choices[k].clone();
                        more.push((call.pos..call.end(), allele));
                        choices.push(more);
                    }
                }
            }
        }
        let render = |mut edits: Vec<Edit>| {
            edits.sort_by_key(|e| e.0.start);
            let mut hap = Vec::with_capacity(window.len());
            let mut at = window.start;
            for (range, allele) in edits {
                hap.extend_from_slice(&ref_seq[at..range.start]);
                hap.extend_from_slice(allele);
                at = range.end;
            }
            hap.extend_from_slice(&ref_seq[at..window.end]);
            hap
        };
        choices.into_iter().map(render).collect()
    }

    /// The site of heterozygous call `calls[i]`; `calls` are sorted by position.
    pub fn site(calls: &[Call], i: usize, ref_seq: &[u8], preset: Preset) -> Site {
        let call = &calls[i];
        let first_is_ref = call.alleles[0].is_none();
        let site = |window: Range<usize>, clips, evidence| Site {
            pos: call.pos as u32,
            start: window.start as u32,
            end: window.end as u32,
            clips,
            evidence,
        };
        let overlapped = call.alleles.contains(&Some(b"*"));
        if overlapped || call.end() >= ref_seq.len() || (call.is_symbolic() && !first_is_ref) {
            return site(call.pos..call.pos + 1, false, Evidence::Unknown);
        }
        if call.is_symbolic() {
            let pad = MIN_CLIP as usize;
            return site(call.pos.saturating_sub(pad)..call.pos + pad, true, Evidence::Breakpoint);
        }
        let alleles = call.alleles.map(|a| a.unwrap_or(call.ref_allele));
        if call.ref_allele.len() == 1 && alleles.iter().all(|a| a.len() == 1) {
            return site(call.pos..call.pos + 1, false, Evidence::Base(alleles.map(|a| a[0])));
        }

        // The aligner may place an indel anywhere in its repeat, so the window covers the repeat.
        let (mut shift, mut copies) = (0, 0);
        for allele in alleles {
            let unit = call.indel_unit(allele);
            if !unit.is_empty() {
                let moved = repeat_shift(ref_seq, call.end(), unit);
                shift = shift.max(moved);
                copies = copies.max(moved / unit.len());
            }
        }
        let is_sv = call.size() >= MIN_SV;
        let pad = if is_sv { SV_PAD } else { SMALL_PAD };
        let window = call.pos.saturating_sub(pad)..(call.end() + shift + pad).min(ref_seq.len());

        // Other calls in the window change what a read with either allele looks like.
        let inside = |c: &&Call| c.pos >= window.start && c.end() <= window.end && !c.is_symbolic();
        let before = calls[..i].iter().rev().take_while(|c| c.pos >= window.start);
        let after = calls[i + 1..].iter().take_while(|c| c.pos < window.end);
        let mut near: Vec<&Call> = before.chain(after).filter(inside).collect();
        near.sort_by_key(|c| std::cmp::Reverse(c.size()));
        near.truncate(MAX_NEAR_CALLS);

        let mut haps = [0, 1].map(|side| call.haplotypes(side, &near, ref_seq, &window));
        // A second record of the same variant must not make the two sides look alike.
        for side in 0..2 {
            let other = haps[1 - side][0].clone();
            haps[side].retain(|hap| *hap != other);
        }
        let evidence = if haps.iter().flatten().any(|h| h.len() > MAX_SEQUENCE) {
            Evidence::Length(haps.map(|side| side.iter().map(Vec::len).collect()))
        } else {
            Evidence::Sequence { haps, vote_per_edit: vote_per_edit(preset, copies) }
        };
        site(window, is_sv && first_is_ref, evidence)
    }
}

/// Edit distance between two sequences (Myers' bit-vector algorithm in Hyyro's block form).
pub fn edit_distance(mut a: &[u8], mut b: &[u8]) -> usize {
    let common = a.iter().zip(b).take_while(|(x, y)| x == y).count();
    (a, b) = (&a[common..], &b[common..]);
    let common = a.iter().rev().zip(b.iter().rev()).take_while(|(x, y)| x == y).count();
    (a, b) = (&a[..a.len() - common], &b[..b.len() - common]);
    if a.is_empty() || b.is_empty() {
        return a.len().max(b.len());
    }
    /// One 64-row slice of a column: where the distance rises and falls from row to row.
    struct Block {
        matches: [u64; 4],
        up: u64,
        down: u64,
    }
    let code = |base: u8| (base >> 1 & 3) as usize; // distinct for A, C, G and T
    let mut blocks: Vec<Block> = a
        .chunks(64)
        .map(|rows| {
            let mut matches = [0; 4];
            for (i, &base) in rows.iter().enumerate() {
                matches[code(base)] |= 1 << i;
            }
            Block { matches, up: !0, down: 0 }
        })
        .collect();
    let last_row = (a.len() - 1) % 64;
    let last_block = blocks.len() - 1;
    let mut distance = a.len();
    for &base in b {
        // Change of the distance along the row above the block: +1, 0 or -1 as two flags.
        let (mut rises, mut falls) = (1, 0);
        for (i, block) in blocks.iter_mut().enumerate() {
            let matches = block.matches[code(base)];
            let vertical = matches | block.down;
            let matches = matches | falls;
            let horizontal = ((matches & block.up).wrapping_add(block.up) ^ block.up) | matches;
            let rise = block.down | !(horizontal | block.up);
            let fall = block.up & horizontal;
            if i == last_block {
                distance += (rise >> last_row & 1) as usize;
                distance -= (fall >> last_row & 1) as usize;
            }
            let (rise_in, fall_in) = (rise << 1 | rises, fall << 1 | falls);
            (rises, falls) = (rise >> 63, fall >> 63);
            block.up = fall_in | !(vertical | rise_in);
            block.down = rise_in & vertical;
        }
    }
    distance
}

/// Vote from the distances between a read and the two alleles: weaker if it resembles neither.
fn distance_vote([d0, d1]: [usize; 2], per_edit: f32) -> f32 {
    let margin = d1 as f32 - d0 as f32;
    let clarity = margin.abs() / d0.max(d1).max(1) as f32;
    (margin * per_edit).clamp(-MAX_VOTE, MAX_VOTE) * clarity
}

/// An aligned read with its CIGAR as gapless blocks, for look-ups by reference position.
struct ReadView<'a> {
    rec: &'a BamRecord,
    /// `(reference start, query start, length)`, ascending.
    blocks: Vec<(u32, u32, u32)>,
    /// Reference positions of long soft clips.
    clips: [Option<u32>; 2],
}

impl<'a> ReadView<'a> {
    fn new(rec: &'a BamRecord) -> Self {
        let (mut r, mut q) = (rec.pos, 0);
        let mut blocks = Vec::with_capacity(rec.cigar.len() / 2 + 1);
        for &(op, len) in &rec.cigar {
            match op {
                b'M' | b'=' | b'X' => {
                    blocks.push((r, q, len));
                    r += len;
                    q += len;
                }
                b'D' | b'N' => r += len,
                b'I' | b'S' => q += len,
                _ => {}
            }
        }
        let clip = |op: Option<&(u8, u32)>, at| {
            op.is_some_and(|&(op, len)| op == b'S' && len >= MIN_CLIP).then_some(at)
        };
        let clips = [clip(rec.cigar.first(), rec.pos), clip(rec.cigar.last(), rec.ref_end)];
        Self { rec, blocks, clips }
    }

    /// Query index of the base aligned to `pos`, or `Err` with the index of the next base if the
    /// read has a deletion there. `pos` must lie inside the alignment.
    fn query_at(&self, pos: u32) -> Result<usize, usize> {
        let block = self.blocks.partition_point(|b| b.0 <= pos).saturating_sub(1);
        let (r, q, len) = self.blocks[block];
        if pos < r + len { Ok((q + pos - r) as usize) } else { Err((q + len) as usize) }
    }

    /// Query range between the reference positions `start` and `end`, if the read spans both.
    fn query_range(&self, start: u32, end: u32) -> Option<(usize, usize)> {
        if start < self.rec.pos || end > self.rec.ref_end {
            return None;
        }
        let first = self.query_at(start).unwrap_or_else(|next| next);
        let last = self.query_at(end - 1).map_or_else(|next| next, |q| q + 1);
        (first <= last && last <= self.rec.seq.len()).then_some((first, last))
    }

    fn clipped_near(&self, pos: u32) -> bool {
        self.clips.iter().flatten().any(|c| c.abs_diff(pos) <= CLIP_SLOP)
    }

    /// Log-odds that the read carries the first allele of `site` rather than the second.
    fn vote(&self, site: &Site) -> Option<f32> {
        if site.clips && self.clipped_near(site.pos) {
            return Some(-MAX_VOTE);
        }
        let (first, last) = self.query_range(site.start, site.end)?;
        let read = &self.rec.seq[first..last];
        let vote = match &site.evidence {
            Evidence::Base(alleles) => {
                let side = alleles.iter().position(|a| read == [*a])?;
                let phred = self.rec.qual.get(first).map_or(20.0, |&q| q as f32);
                let vote = (phred * std::f32::consts::LN_10 / 10.0).min(MAX_VOTE);
                if side == 0 { vote } else { -vote }
            }
            Evidence::Sequence { haps, vote_per_edit } => {
                if read.len() > 2 * MAX_SEQUENCE {
                    return None;
                }
                let nearest = |haps: &Vec<Vec<u8>>| haps.iter().map(|h| edit_distance(read, h)).min();
                distance_vote([nearest(&haps[0])?, nearest(&haps[1])?], *vote_per_edit)
            }
            Evidence::Length(lens) => {
                let nearest = |lens: &Vec<usize>| lens.iter().map(|l| l.abs_diff(read.len())).min();
                distance_vote([nearest(&lens[0])?, nearest(&lens[1])?], VOTE_PER_BASE)
            }
            Evidence::Breakpoint => MAX_VOTE,
            Evidence::Unknown => return None,
        };
        (vote != 0.0).then_some(vote)
    }
}

/// Votes of all reads that cover at least two of `sites` (sorted by position), in BAM order.
pub fn collect_votes(
    bam_path: &Path,
    min_mapq: u8,
    chrom: &str,
    sites: &[Site],
) -> io::Result<VoteTable> {
    let (Some(first), Some(last)) = (sites.first(), sites.last()) else {
        return Ok(VoteTable::default());
    };
    let (start, end) = (first.pos, last.pos + 1);
    let windows: Vec<u32> = (start..end).step_by(READ_WINDOW as usize).collect();
    let parts: Vec<io::Result<VoteTable>> = windows
        .into_par_iter()
        .map(|lo| {
            let hi = lo.saturating_add(READ_WINDOW).min(end);
            let window = RegionFilter { chrom: chrom.to_string(), start: lo, end: hi };
            let mut table = VoteTable::default();
            stream_alignments(bam_path, Some(&window), 0, min_mapq, true, |_, rec| {
                // Each read belongs to the window that contains its start.
                let elsewhere = rec.pos < lo && lo != start;
                if elsewhere || rec.is_supplementary() || rec.is_secondary() || rec.seq.is_empty() {
                    return Ok(());
                }
                let from = sites.partition_point(|s| s.pos + CLIP_SLOP < rec.pos);
                let covered = sites[from..].iter().take_while(|s| s.pos <= rec.ref_end + CLIP_SLOP);
                let read = ReadView::new(&rec);
                let row_start = table.votes.len();
                for (i, site) in (from as u32..).zip(covered) {
                    table.votes.extend(read.vote(site).map(|vote| (i, vote)));
                }
                if table.votes.len() < row_start + 2 {
                    table.votes.truncate(row_start);
                } else {
                    table.ends.push(table.votes.len());
                }
                Ok(())
            })?;
            Ok(table)
        })
        .collect();
    let mut all = VoteTable::default();
    for part in parts {
        all.append(&part?);
    }
    Ok(all)
}
