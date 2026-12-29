//! Rejoin reads that the aligner split around one insertion, tandem duplication or deletion.

use crate::bam::BamRecord;
use std::collections::HashMap;

/// Longest inserted sequence bridged between two pieces of a read.
const MAX_INS: i64 = 50_000;
/// Longest deleted reference span bridged between two pieces of a read.
const MAX_DEL: i64 = 10_000;
/// Both pieces must cover at least this much reference after trimming their overlap.
const MIN_ANCHOR: i64 = 200;

/// Aligned part of one record on the strand of the primary: query coordinates include clipped
/// bases, so all pieces of a read share one coordinate system.
#[derive(Clone)]
struct Piece {
    q_start: i64,
    q_end: i64,
    r_start: i64,
    r_end: i64,
    ops: Vec<(u8, u32)>,
    is_primary: bool,
    joins: usize,
}

impl Piece {
    /// Returns the piece and the full read length (`None` if nothing is aligned).
    fn from_record(rec: &BamRecord) -> Option<(Self, i64)> {
        let clip = |o: &&(u8, u32)| matches!(o.0, b'S' | b'H');
        let lead: u32 = rec.cigar.iter().take_while(clip).map(|o| o.1).sum();
        let trail: u32 = rec.cigar.iter().rev().take_while(clip).map(|o| o.1).sum();
        let aligned = |o: &&(u8, u32)| !matches!(o.0, b'S' | b'H' | b'P');
        let ops: Vec<(u8, u32)> = rec.cigar.iter().filter(aligned).copied().collect();
        if ops.is_empty() {
            return None;
        }
        let on_query = |o: &&(u8, u32)| !matches!(o.0, b'D' | b'N');
        let q_len: u32 = ops.iter().filter(on_query).map(|o| o.1).sum();
        let piece = Piece {
            q_start: lead as i64,
            q_end: (lead + q_len) as i64,
            r_start: rec.pos as i64,
            r_end: rec.ref_end as i64,
            ops,
            is_primary: !rec.is_supplementary(),
            joins: 0,
        };
        Some((piece, (lead + q_len + trail) as i64))
    }

    /// Drop aligned columns from the left until the piece starts at or after `q_min` and `r_min`.
    fn trim_left(&mut self, q_min: i64, r_min: i64) {
        let mut used = 0usize;
        for (op, len) in &mut self.ops {
            let need = (q_min - self.q_start).max(r_min - self.r_start);
            if need <= 0 {
                break;
            }
            let full = *len as i64;
            let (dq, dr) = match *op {
                b'I' => (full, 0),
                b'D' | b'N' => (0, full),
                _ => (need.min(full), need.min(full)),
            };
            self.q_start += dq;
            self.r_start += dr;
            if dq.max(dr) < full {
                *len -= dq as u32;
                break;
            }
            used += 1;
        }
        self.ops.drain(..used);
    }

    /// Append `next`, which lies later in the read, if one insertion and/or deletion bridges them.
    fn try_join(&mut self, next: &Piece) -> bool {
        if next.q_start <= self.q_start || next.q_end <= self.q_end {
            return false;
        }
        let mut next = next.clone();
        next.trim_left(self.q_end, self.r_end);
        let ins = next.q_start - self.q_end;
        let del = next.r_start - self.r_end;
        if !(0..=MAX_INS).contains(&ins)
            || !(0..=MAX_DEL).contains(&del)
            || next.r_end - next.r_start < MIN_ANCHOR
            || self.r_end - self.r_start < MIN_ANCHOR
        {
            return false;
        }
        if del > 0 {
            self.ops.push((b'D', del as u32));
        }
        if ins > 0 {
            self.ops.push((b'I', ins as u32));
        }
        self.ops.append(&mut next.ops);
        self.q_end = next.q_end;
        self.r_end = next.r_end;
        self.is_primary |= next.is_primary;
        self.joins += 1;
        true
    }

    /// True if `flipped`, an opposite-strand piece, fills the read between `self` and `next` and
    /// aligns to the same locus. That is an inversion, not an insertion.
    fn inverted_before(&self, next: &Piece, flipped: &Piece) -> bool {
        const SLOP: i64 = 500;
        let between = flipped.q_end.min(next.q_start) - flipped.q_start.max(self.q_end);
        between >= 100
            && flipped.r_start < self.r_end.max(next.r_start) + SLOP
            && flipped.r_end > self.r_end.min(next.r_start) - SLOP
    }
}

/// Extend each primary record over the same-strand supplementary pieces of its read, with an
/// explicit `I`/`D` for the event between them. Returns the number of reads rejoined.
///
/// Aligners report an event as two records once it is too long for one gap, although the read still
/// spans it. After rejoining, the normal diploid path sees the event: exact allele length, both
/// alleles and the genotype come from the read consensus instead of breakpoint positions.
pub(super) fn stitch_split_reads(recs: &mut [BamRecord], min_mapq: u8) -> usize {
    let mut by_name: HashMap<&str, Vec<usize>> = HashMap::new();
    for (i, r) in recs.iter().enumerate() {
        if r.sa_tag.is_some() && !r.is_secondary() && r.mapq >= min_mapq {
            by_name.entry(r.qname.as_str()).or_default().push(i);
        }
    }
    let joined: Vec<(usize, Piece)> = by_name
        .values()
        .filter_map(|idx| join_primary(recs, idx))
        .collect();
    let n = joined.len();
    for (i, piece) in joined {
        let r = &mut recs[i];
        let tail = r.seq.len() as i64 - piece.q_end;
        r.pos = piece.r_start as u32;
        r.ref_end = piece.r_end as u32;
        r.cigar = piece.ops;
        if piece.q_start > 0 {
            r.cigar.insert(0, (b'S', piece.q_start as u32));
        }
        if tail > 0 {
            r.cigar.push((b'S', tail as u32));
        }
    }
    n
}

/// Join the pieces `idx` of one read around its primary record; `None` if nothing can be joined.
fn join_primary(recs: &[BamRecord], idx: &[usize]) -> Option<(usize, Piece)> {
    if idx.len() < 2 {
        return None;
    }
    let mut primaries = idx.iter().copied().filter(|&i| !recs[i].is_supplementary());
    let (Some(pi), None) = (primaries.next(), primaries.next()) else {
        return None;
    };
    let primary = &recs[pi];
    let q_len = primary.seq.len() as i64;
    let (mut pieces, mut flipped) = (Vec::new(), Vec::new());
    for rec in idx
        .iter()
        .map(|&i| &recs[i])
        .filter(|r| r.ref_id == primary.ref_id)
    {
        match Piece::from_record(rec) {
            Some((p, len)) if len == q_len && rec.is_rev() == primary.is_rev() => pieces.push(p),
            Some((mut p, len)) if len == q_len => {
                (p.q_start, p.q_end) = (q_len - p.q_end, q_len - p.q_start);
                flipped.push(p);
            }
            _ => {}
        }
    }
    pieces.sort_by_key(|p| (p.q_start, p.q_end));

    let mut pieces = pieces.into_iter();
    let mut run = pieces.next()?;
    for next in pieces {
        let inverted = flipped.iter().any(|f| run.inverted_before(&next, f));
        if !inverted && run.try_join(&next) {
            continue;
        }
        if run.is_primary {
            break;
        }
        run = next;
    }
    (run.is_primary && run.joins > 0).then_some((pi, run))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::call::tests::gen_dna;

    /// Primary and supplementary record of one read split at `ref_a_end` / `ref_b_start`.
    fn split_read(
        read: &[u8],
        q_split: (u32, u32),
        ref_a: (u32, u32),
        ref_b: (u32, u32),
    ) -> [BamRecord; 2] {
        let len = read.len() as u32;
        let base = BamRecord {
            qname: "r".into(),
            mapq: 60,
            sa_tag: Some("chr1,1,+,1M,60,0;".into()),
            ..Default::default()
        };
        [
            BamRecord {
                pos: ref_a.0,
                ref_end: ref_a.1,
                cigar: vec![(b'M', q_split.0), (b'S', len - q_split.0)],
                seq: read.to_vec(),
                ..base.clone()
            },
            BamRecord {
                flag: 0x800,
                pos: ref_b.0,
                ref_end: ref_b.1,
                cigar: vec![(b'H', q_split.1), (b'M', len - q_split.1)],
                ..base
            },
        ]
    }

    #[test]
    fn test_stitched_reads_carry_the_exact_event_length() {
        let ref_seq = gen_dna(9000, 0x5717_0001);
        let novel = gen_dna(3000, 0x5717_0002);
        // Insertion of 3,000 bp plus a 200 bp copy of the target site: the pieces overlap on the
        // reference, so breakpoint distance alone would report 3,000 instead of 3,200.
        let read = [&ref_seq[1000..4000], &novel[..], &ref_seq[3800..7000]].concat();
        let mut recs = split_read(&read, (3000, 6000), (1000, 4000), (3800, 7000));
        assert_eq!(stitch_split_reads(&mut recs, 10), 1);
        assert_eq!((recs[0].pos, recs[0].ref_end), (1000, 7000));
        assert_eq!(
            recs[0].cigar,
            vec![(b'M', 3000), (b'I', 3200), (b'M', 3000)]
        );

        // Deletion of 2,500 bp
        let read = [&ref_seq[1000..3000], &ref_seq[5500..7500]].concat();
        let mut recs = split_read(&read, (2000, 2000), (1000, 3000), (5500, 7500));
        assert_eq!(stitch_split_reads(&mut recs, 10), 1);
        assert_eq!(
            recs[0].cigar,
            vec![(b'M', 2000), (b'D', 2500), (b'M', 2000)]
        );

        // A poorly placed piece is not trusted
        let mut recs = split_read(&read, (2000, 2000), (1000, 3000), (5500, 7500));
        recs[1].mapq = 3;
        assert_eq!(stitch_split_reads(&mut recs, 10), 0);
    }
}
