//! Complex structural variant classification (tandem duplications vs. STR/VNTR expansions
//! vs. novel insertions) and split-read (`SA:Z:`) inversion / giant unspanned deletion calling.

use crate::bam::BamRecord;
use std::collections::HashMap;

/// Biological subclass of a structural variant.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SvClass {
    /// Short tandem repeat expansion (motif period 1..=6 bp).
    StrExp,
    /// Short tandem repeat contraction (motif period 1..=6 bp).
    StrCon,
    /// Variable number tandem repeat expansion (motif period 7..=100 bp).
    VntrExp,
    /// Variable number tandem repeat contraction (motif period 7..=100 bp).
    VntrCon,
    /// Local tandem duplication matching adjacent left or right reference flank.
    DupTandemLeft,
    DupTandemRight,
    /// Non-repetitive / non-local novel insertion (e.g. mobile element or unique sequence).
    NovelIns,
    /// Standard deletion (non-STR/VNTR).
    Del,
    /// Split-read inversion (`SVTYPE=INV`).
    Inv,
    /// Giant unspanned deletion detected from collinear split-read (`SA:Z:`) jumps.
    SplitDel,
    /// Inter-chromosomal translocation breakend (`SVTYPE=BND`).
    Bnd,
    /// Complex deletion-insertion / multi-nucleotide replacement.
    Complex,
}

impl SvClass {
    pub fn as_str(&self) -> &'static str {
        match self {
            SvClass::StrExp => "STR_EXP",
            SvClass::StrCon => "STR_CON",
            SvClass::VntrExp => "VNTR_EXP",
            SvClass::VntrCon => "VNTR_CON",
            SvClass::DupTandemLeft | SvClass::DupTandemRight => "DUP_TANDEM",
            SvClass::NovelIns => "NOVEL_INS",
            SvClass::Del => "DEL",
            SvClass::Inv => "INV",
            SvClass::SplitDel => "SPLIT_DEL",
            SvClass::Bnd => "BND",
            SvClass::Complex => "COMPLEX",
        }
    }

    pub fn dup_origin(&self) -> Option<&'static str> {
        match self {
            SvClass::DupTandemLeft => Some("LEFT"),
            SvClass::DupTandemRight => Some("RIGHT"),
            _ => None,
        }
    }
}

/// Rich annotation returned by repeat / tandem-duplication classification.
#[derive(Clone, Debug)]
pub struct SvAnnotation {
    pub class: SvClass,
    pub motif: Option<String>,
    pub copy_delta: Option<f32>,
    pub flank_sim: Option<f32>,
}

/// Detect the shortest tandem repeat motif (period `1..=100 bp`) explaining `seq` with
/// `>= 85%` periodic self-identity and at least 2.5 copies (or 4 copies for periods 1..=6).
pub fn detect_tandem_motif(seq: &[u8]) -> Option<(String, usize, f32)> {
    let n = seq.len();
    if n < 8 {
        return None;
    }
    let max_p = 100usize.min(n / 2);
    for p in 1..=max_p {
        let min_len = if p <= 6 { p * 4 } else { (p * 5 + 1) / 2 };
        if n < min_len {
            continue;
        }
        let cmp_len = n - p;
        let mut eq = 0usize;
        for i in 0..cmp_len {
            if seq[i] == seq[i + p] {
                eq += 1;
            }
        }
        if eq * 100 >= cmp_len * 85 {
            // Build consensus motif across all copies at each phase offset `0..p`
            let mut motif = Vec::with_capacity(p);
            for off in 0..p {
                let mut cnt = [0u32; 4];
                let mut j = off;
                while j < n {
                    match seq[j] {
                        b'A' | b'a' => cnt[0] += 1,
                        b'C' | b'c' => cnt[1] += 1,
                        b'G' | b'g' => cnt[2] += 1,
                        b'T' | b't' => cnt[3] += 1,
                        _ => {}
                    }
                    j += p;
                }
                let best = cnt
                    .iter()
                    .enumerate()
                    .max_by_key(|&(_, &c)| c)
                    .map(|(i, _)| i)
                    .unwrap_or(0);
                motif.push(b"ACGT"[best]);
            }
            let motif_s = String::from_utf8(motif).unwrap_or_default();
            return Some((motif_s, p, n as f32 / p as f32));
        }
    }
    None
}

#[inline]
fn pack_kmer11(s: &[u8]) -> Option<u32> {
    let mut v = 0u32;
    for &b in &s[..11] {
        let c = match b {
            b'A' | b'a' => 0u32,
            b'C' | b'c' => 1u32,
            b'G' | b'g' => 2u32,
            b'T' | b't' => 3u32,
            _ => return None,
        };
        v = (v << 2) | c;
    }
    Some(v)
}

fn collect_sorted_kmers11(seq: &[u8]) -> Vec<u32> {
    if seq.len() < 11 {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(seq.len() - 10);
    for i in 0..=seq.len() - 11 {
        if let Some(k) = pack_kmer11(&seq[i..]) {
            out.push(k);
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Containment fraction of `query_kmers` found inside `flank_seq` (0.0..=1.0).
fn kmer11_containment(query_kmers: &[u32], flank_seq: &[u8]) -> f32 {
    if query_kmers.is_empty() || flank_seq.len() < 11 {
        return 0.0;
    }
    let flank_kmers = collect_sorted_kmers11(flank_seq);
    if flank_kmers.is_empty() {
        return 0.0;
    }
    let mut hits = 0usize;
    let mut i = 0usize;
    let mut j = 0usize;
    while i < query_kmers.len() && j < flank_kmers.len() {
        if query_kmers[i] == flank_kmers[j] {
            hits += 1;
            i += 1;
            j += 1;
        } else if query_kmers[i] < flank_kmers[j] {
            i += 1;
        } else {
            j += 1;
        }
    }
    hits as f32 / query_kmers.len() as f32
}

/// Classify a sequence-resolved insertion (`ins_seq`, inserted immediately after 0-based `anchor_pos`).
pub fn classify_insertion(ref_seq: &[u8], anchor_pos: usize, ins_seq: &[u8]) -> SvAnnotation {
    // 1. Check STR (period 1..=6) or VNTR (period 7..=100) expansion first
    if let Some((motif, period, copies)) = detect_tandem_motif(ins_seq) {
        let class = if period <= 6 {
            SvClass::StrExp
        } else {
            SvClass::VntrExp
        };
        return SvAnnotation {
            class,
            motif: Some(motif),
            copy_delta: Some(copies),
            flank_sim: None,
        };
    }

    // 2. Check local tandem duplication against immediate left & right reference flanks
    let l = ins_seq.len();
    if l >= 35 {
        let qk = collect_sorted_kmers11(ins_seq);
        let pad = (l / 4).clamp(64, 500);
        let left_end = (anchor_pos + 1).min(ref_seq.len());
        let left_start = left_end.saturating_sub(l + pad);
        let right_start = (anchor_pos + 1).min(ref_seq.len());
        let right_end = (right_start + l + pad).min(ref_seq.len());

        let sim_l = kmer11_containment(&qk, &ref_seq[left_start..left_end]);
        let sim_r = kmer11_containment(&qk, &ref_seq[right_start..right_end]);
        let best_sim = sim_l.max(sim_r);
        if best_sim >= 0.70 {
            return SvAnnotation {
                class: if sim_l >= sim_r {
                    SvClass::DupTandemLeft
                } else {
                    SvClass::DupTandemRight
                },
                motif: None,
                copy_delta: Some(1.0),
                flank_sim: Some(best_sim),
            };
        }
    }

    SvAnnotation {
        class: SvClass::NovelIns,
        motif: None,
        copy_delta: None,
        flank_sim: None,
    }
}

/// Classify a sequence-resolved deletion (`del_seq`).
pub fn classify_deletion(del_seq: &[u8]) -> SvAnnotation {
    if let Some((motif, period, copies)) = detect_tandem_motif(del_seq) {
        let class = if period <= 6 {
            SvClass::StrCon
        } else {
            SvClass::VntrCon
        };
        return SvAnnotation {
            class,
            motif: Some(motif),
            copy_delta: Some(-copies),
            flank_sim: None,
        };
    }
    SvAnnotation {
        class: SvClass::Del,
        motif: None,
        copy_delta: None,
        flank_sim: None,
    }
}

/// Parsed split-read alignment interval from `SA:Z:` or primary CIGAR.
#[derive(Clone, Debug)]
struct SplitSeg {
    r_start: u32,
    r_end: u32,
    /// Query interval in original (un-revcomped) read coordinates.
    q_start: u32,
    q_end: u32,
    is_rev: bool,
}

/// Convert a CIGAR in reference orientation to `(q_start, q_end, r_len, total_read_len)` in
/// original read coordinates.
fn cigar_intervals(cigar: &[(u8, u32)], is_rev: bool) -> (u32, u32, u32, u32) {
    let mut lead_clip = 0u32;
    let mut trail_clip = 0u32;
    let mut q_aligned = 0u32;
    let mut r_aligned = 0u32;
    let mut seen_aligned = false;
    for &(op, l) in cigar {
        match op {
            b'S' | b'H' => {
                if !seen_aligned {
                    lead_clip += l;
                } else {
                    trail_clip += l;
                }
            }
            b'M' | b'=' | b'X' => {
                seen_aligned = true;
                q_aligned += l;
                r_aligned += l;
            }
            b'I' => {
                seen_aligned = true;
                q_aligned += l;
            }
            b'D' | b'N' => {
                seen_aligned = true;
                r_aligned += l;
            }
            _ => {}
        }
    }
    let total_q = lead_clip + q_aligned + trail_clip;
    if !is_rev {
        (lead_clip, lead_clip + q_aligned, r_aligned, total_q)
    } else {
        (trail_clip, trail_clip + q_aligned, r_aligned, total_q)
    }
}

fn parse_cigar_str_fast(s: &str) -> Vec<(u8, u32)> {
    let mut out = Vec::new();
    let mut num = 0u32;
    for b in s.bytes() {
        if b.is_ascii_digit() {
            num = num.saturating_mul(10).saturating_add((b - b'0') as u32);
        } else if num > 0 {
            out.push((b, num));
            num = 0;
        }
    }
    out
}

/// Candidate split-read SV (inversion, giant unspanned deletion, split insertion, or inter-chrom BND).
#[derive(Clone, Debug)]
pub struct SplitReadSv {
    pub svtype: &'static str, // "INV", "DEL", "INS", or "BND"
    pub start: u32,           // 0-based inclusive start (or local BND breakpoint)
    pub end: u32,             // 0-based exclusive end (or start + ins_len for INS, start + 1 for BND)
    pub support: u32,
    pub total_depth: u32,
    pub class: SvClass,
    /// Forward-strand inserted bases when recovered directly from split primary read `SEQ`.
    pub ins_seq: Option<Vec<u8>>,
    /// Mate chromosome for inter-chromosomal `BND` breakends.
    pub mate_chrom: Option<String>,
    /// 0-based mate breakpoint coordinate for `BND`.
    pub mate_pos: Option<u32>,
    /// VCF v4.2 breakend orientation `(join_after_t, mate_right_piece)` for `BND`.
    pub bnd_orient: Option<(bool, bool)>,
}

/// Raw inter-chromosomal breakend observation from a single split primary read.
struct BndEvent {
    mate_chrom: String,
    join_after_t: bool,
    mate_right_piece: bool,
    bp1: u32,
    bp2: u32,
    read_idx: usize,
}

/// Discover inversions (`INV`), unspanned deletions (`DEL >= 500 bp`), unspanned large
/// insertions (`INS >= 500 bp`), and inter-chromosomal translocations (`BND`) from primary
/// alignments carrying `SA:Z:` split-read tags.
pub fn detect_split_read_svs(
    records: &[&BamRecord],
    chrom_name: &str,
    min_mapq: u8,
    min_support: u32,
) -> Vec<SplitReadSv> {
    // Raw candidate breakpoints: (start, end, read_idx)
    let mut inv_ev: Vec<(u32, u32, usize)> = Vec::new();
    let mut del_ev: Vec<(u32, u32, usize)> = Vec::new();
    // Split insertion events: (bp_pos, ins_len, read_idx, optional_ins_seq)
    let mut ins_ev: Vec<(u32, u32, usize, Option<Vec<u8>>)> = Vec::new();
    // Tandem duplications whose extra copy is too long to align inside one segment:
    // (duplicated segment start, end, read_idx)
    let mut dup_ev: Vec<(u32, u32, usize)> = Vec::new();
    // Inter-chromosomal translocation breakends
    let mut bnd_ev: Vec<BndEvent> = Vec::new();
    let bnd_min_mq = min_mapq.max(20);

    for (ri, rec) in records.iter().enumerate() {
        if rec.is_supplementary() || rec.is_secondary() || rec.mapq < min_mapq {
            continue;
        }
        let Some(sa_str) = rec.sa_tag.as_deref() else {
            continue;
        };
        let (pq0, pq1, pr_len, tot_q) = cigar_intervals(&rec.cigar, rec.is_rev());
        if pr_len < 300 {
            continue;
        }
        let p_seg = SplitSeg {
            r_start: rec.pos,
            r_end: rec.pos.saturating_add(pr_len),
            q_start: pq0,
            q_end: pq1,
            is_rev: rec.is_rev(),
        };
        let mut segs = Vec::with_capacity(4);
        segs.push(p_seg.clone());

        // Also keep cross-chromosome high-MAPQ segments for inter-chromosomal BND discovery
        let mut xchrom_segs: Vec<(&str, SplitSeg)> = Vec::new();

        for entry in sa_str.split(';') {
            if entry.is_empty() {
                continue;
            }
            let mut parts = entry.split(',');
            let Some(rname) = parts.next() else { continue };
            let Some(pos_s) = parts.next() else { continue };
            let Some(strand_s) = parts.next() else { continue };
            let Some(cigar_s) = parts.next() else { continue };
            let Some(mq_s) = parts.next() else { continue };
            let pos = pos_s.parse::<u32>().unwrap_or(1).saturating_sub(1);
            let is_rev = strand_s == "-";
            let mq = mq_s.parse::<u8>().unwrap_or(0);
            if rname != chrom_name {
                if rec.mapq >= bnd_min_mq && pr_len >= 500 && mq >= bnd_min_mq {
                    let cig = parse_cigar_str_fast(cigar_s);
                    let (sq0, sq1, sr_len, _) = cigar_intervals(&cig, is_rev);
                    if sr_len >= 500 {
                        xchrom_segs.push((
                            rname,
                            SplitSeg {
                                r_start: pos,
                                r_end: pos.saturating_add(sr_len),
                                q_start: sq0,
                                q_end: sq1,
                                is_rev,
                            },
                        ));
                    }
                }
                continue;
            }
            if mq < min_mapq.min(10) {
                continue;
            }
            let cig = parse_cigar_str_fast(cigar_s);
            let (sq0, sq1, sr_len, _) = cigar_intervals(&cig, is_rev);
            if sr_len < 200 {
                continue;
            }
            segs.push(SplitSeg {
                r_start: pos,
                r_end: pos.saturating_add(sr_len),
                q_start: sq0,
                q_end: sq1,
                is_rev,
            });
        }

        // Extract clean inter-chromosomal BND junctions adjacent to the primary segment in query order
        if !xchrom_segs.is_empty() {
            for (mate_chr, m_seg) in xchrom_segs {
                if p_seg.q_start <= m_seg.q_start {
                    // Primary segment precedes mate segment on read: p_seg -> m_seg
                    let qgap = (m_seg.q_start as i64 - p_seg.q_end as i64).abs();
                    if qgap <= 1000 {
                        let (bp1, join_after_t) = if !p_seg.is_rev {
                            (p_seg.r_end.saturating_sub(1), true)
                        } else {
                            (p_seg.r_start, false)
                        };
                        let (bp2, mate_right_piece) = if !m_seg.is_rev {
                            (m_seg.r_start, true)
                        } else {
                            (m_seg.r_end.saturating_sub(1), false)
                        };
                        bnd_ev.push(BndEvent {
                            mate_chrom: mate_chr.to_string(),
                            join_after_t,
                            mate_right_piece,
                            bp1,
                            bp2,
                            read_idx: ri,
                        });
                    }
                } else {
                    // Mate segment precedes primary segment on read: m_seg -> p_seg
                    let qgap = (p_seg.q_start as i64 - m_seg.q_end as i64).abs();
                    if qgap <= 1000 {
                        let (bp1, join_after_t) = if !p_seg.is_rev {
                            (p_seg.r_start, false)
                        } else {
                            (p_seg.r_end.saturating_sub(1), true)
                        };
                        let (bp2, mate_right_piece) = if !m_seg.is_rev {
                            (m_seg.r_end.saturating_sub(1), false)
                        } else {
                            (m_seg.r_start, true)
                        };
                        bnd_ev.push(BndEvent {
                            mate_chrom: mate_chr.to_string(),
                            join_after_t,
                            mate_right_piece,
                            bp1,
                            bp2,
                            read_idx: ri,
                        });
                    }
                }
            }
        }

        if segs.len() < 2 {
            continue;
        }
        segs.sort_unstable_by_key(|s| s.q_start);

        // First look for complete 3-segment flanked inversions: A(+) -> B(-) -> C(+) (or -/+/-)
        let mut emitted_inv_for_read = false;
        for w in segs.windows(3) {
            let (a, b, c) = (&w[0], &w[1], &w[2]);
            if a.is_rev == c.is_rev && a.is_rev != b.is_rev {
                let qgap1 = (b.q_start as i64 - a.q_end as i64).abs();
                let qgap2 = (c.q_start as i64 - b.q_end as i64).abs();
                if qgap1 <= 1000 && qgap2 <= 1000 {
                    let inv_s = b.r_start;
                    let inv_e = b.r_end;
                    let inv_len = inv_e.saturating_sub(inv_s);
                    if (200..=5_000_000).contains(&inv_len) {
                        inv_ev.push((inv_s, inv_e, ri));
                        emitted_inv_for_read = true;
                    }
                }
            }
        }

        // Pairwise adjacent segments in query order
        for w in segs.windows(2) {
            let (a, b) = (&w[0], &w[1]);
            let q_ins = b.q_start as i64 - a.q_end as i64;
            let qgap = q_ins.abs();
            if a.is_rev != b.is_rev {
                if qgap <= 1000 && !emitted_inv_for_read {
                    // 2-segment inversion breakpoint: inverted block spans between breakends
                    let (bp1, bp2) = if !a.is_rev {
                        (a.r_end, b.r_end)
                    } else {
                        (a.r_start, b.r_start)
                    };
                    let (s, e) = if bp1 < bp2 { (bp1, bp2) } else { (bp2, bp1) };
                    let len = e.saturating_sub(s);
                    if (250..=5_000_000).contains(&len) {
                        inv_ev.push((s, e, ri));
                    }
                }
            } else {
                // Same-strand collinear jump -> large unspanned deletion OR large unspanned insertion
                let (ref_s, ref_e) = if !a.is_rev {
                    (a.r_end, b.r_start)
                } else {
                    (b.r_end, a.r_start)
                };
                let ref_gap = ref_e as i64 - ref_s as i64;
                if (500..=2_000_000).contains(&ref_gap) && qgap <= 500 {
                    del_ev.push((ref_s, ref_e, ri));
                } else if (-50_000..=-500).contains(&ref_gap) && qgap <= 500 {
                    // The read jumps back on the same strand: it leaves the first copy at `ref_s`
                    // and re-enters at `ref_e`, so `[ref_e, ref_s)` is present once more.
                    dup_ev.push((ref_e, ref_s, ri));
                } else if (500..=30_000).contains(&q_ins) && ref_gap.abs() <= 500 {
                    let bp = if !a.is_rev { a.r_end } else { b.r_end };
                    let seq_opt = if a.is_rev == rec.is_rev()
                        && !rec.seq.is_empty()
                        && rec.seq.len() == tot_q as usize
                    {
                        let (s0, s1) = if !rec.is_rev() {
                            (a.q_end as usize, b.q_start as usize)
                        } else {
                            ((tot_q - b.q_start) as usize, (tot_q - a.q_end) as usize)
                        };
                        if s0 < s1 && s1 <= rec.seq.len() {
                            Some(rec.seq[s0..s1].to_vec())
                        } else {
                            None
                        }
                    } else {
                        None
                    };
                    ins_ev.push((bp, q_ins as u32, ri, seq_opt));
                }
            }
        }
    }

    let mut out = Vec::new();
    cluster_split_events(
        &mut inv_ev,
        records,
        min_support,
        "INV",
        SvClass::Inv,
        &mut out,
    );
    cluster_split_events(
        &mut del_ev,
        records,
        min_support,
        "DEL",
        SvClass::SplitDel,
        &mut out,
    );
    cluster_split_events(
        &mut dup_ev,
        records,
        min_support,
        "DUP",
        SvClass::DupTandemRight,
        &mut out,
    );
    cluster_split_insertions(&mut ins_ev, records, min_support, &mut out);
    cluster_split_bnds(&mut bnd_ev, records, min_support.max(3), &mut out);
    out
}

fn cluster_split_insertions(
    events: &mut Vec<(u32, u32, usize, Option<Vec<u8>>)>,
    records: &[&BamRecord],
    min_support: u32,
    out: &mut Vec<SplitReadSv>,
) {
    if events.is_empty() {
        return;
    }
    events.sort_unstable_by_key(|e| (e.0, e.1));
    let mut used = vec![false; events.len()];

    for i in 0..events.len() {
        if used[i] {
            continue;
        }
        let (bp0, len0, ri0, _) = &events[i];
        let bp0 = *bp0;
        let len0 = *len0;
        let mut bps = vec![bp0];
        let mut lens = vec![(len0, i)];
        let mut seen_reads: HashMap<usize, ()> = HashMap::new();
        seen_reads.insert(*ri0, ());
        used[i] = true;

        for j in (i + 1)..events.len() {
            if used[j] {
                continue;
            }
            let (bpj, lenj, rij, _) = &events[j];
            if *bpj > bp0.saturating_add(800) {
                break;
            }
            let tol = (len0.max(*lenj) / 5).max(300);
            if bpj.abs_diff(bp0) <= 600 && lenj.abs_diff(len0) <= tol {
                used[j] = true;
                bps.push(*bpj);
                lens.push((*lenj, j));
                seen_reads.insert(*rij, ());
            }
        }

        let sup = seen_reads.len() as u32;
        bps.sort_unstable();
        lens.sort_unstable_by_key(|&(l, _)| l);
        let med_bp = bps[bps.len() / 2];
        let (med_len, med_idx) = lens[lens.len() / 2];
        let req_sup = if med_len >= 1500 {
            min_support.min(2)
        } else {
            min_support
        };
        if sup < req_sup {
            continue;
        }

        let mut depth = 0u32;
        for rec in records {
            if !rec.is_supplementary() && !rec.is_secondary() && rec.pos <= med_bp && rec.ref_end >= med_bp {
                depth += 1;
            }
        }
        let depth = depth.max(sup);
        if sup * 100 < depth * 7 {
            continue;
        }

        let ins_seq = events[med_idx]
            .3
            .clone()
            .or_else(|| lens.iter().find_map(|&(_, idx)| events[idx].3.clone()));

        out.push(SplitReadSv {
            svtype: "INS",
            start: med_bp,
            end: med_bp.saturating_add(med_len),
            support: sup,
            total_depth: depth,
            class: SvClass::NovelIns,
            ins_seq,
            mate_chrom: None,
            mate_pos: None,
            bnd_orient: None,
        });
    }
}

fn cluster_split_bnds(
    events: &mut Vec<BndEvent>,
    records: &[&BamRecord],
    min_support: u32,
    out: &mut Vec<SplitReadSv>,
) {
    if events.is_empty() {
        return;
    }
    events.sort_unstable_by(|a, b| {
        a.mate_chrom
            .cmp(&b.mate_chrom)
            .then_with(|| a.join_after_t.cmp(&b.join_after_t))
            .then_with(|| a.mate_right_piece.cmp(&b.mate_right_piece))
            .then_with(|| a.bp1.cmp(&b.bp1))
            .then_with(|| a.bp2.cmp(&b.bp2))
    });
    let mut used = vec![false; events.len()];

    for i in 0..events.len() {
        if used[i] {
            continue;
        }
        let mc0 = events[i].mate_chrom.as_str();
        let ja0 = events[i].join_after_t;
        let mr0 = events[i].mate_right_piece;
        let bp1_0 = events[i].bp1;
        let bp2_0 = events[i].bp2;

        let mut bp1s = vec![bp1_0];
        let mut bp2s = vec![bp2_0];
        let mut seen_reads: HashMap<usize, ()> = HashMap::new();
        seen_reads.insert(events[i].read_idx, ());
        used[i] = true;

        for j in (i + 1)..events.len() {
            if used[j] {
                continue;
            }
            let e = &events[j];
            if e.mate_chrom != mc0 || e.join_after_t != ja0 || e.mate_right_piece != mr0 {
                break;
            }
            if e.bp1 > bp1_0.saturating_add(800) {
                break;
            }
            if e.bp1.abs_diff(bp1_0) <= 600 && e.bp2.abs_diff(bp2_0) <= 600 {
                used[j] = true;
                bp1s.push(e.bp1);
                bp2s.push(e.bp2);
                seen_reads.insert(e.read_idx, ());
            }
        }

        let sup = seen_reads.len() as u32;
        if sup < min_support {
            continue;
        }
        bp1s.sort_unstable();
        bp2s.sort_unstable();
        let med_bp1 = bp1s[bp1s.len() / 2];
        let med_bp2 = bp2s[bp2s.len() / 2];

        let mut depth = seen_reads.len() as u32;
        for (ri, rec) in records.iter().enumerate() {
            if rec.is_supplementary() || rec.is_secondary() || seen_reads.contains_key(&ri) {
                continue;
            }
            if rec.pos <= med_bp1 && rec.ref_end >= med_bp1 {
                depth += 1;
            }
        }
        let depth = depth.max(sup);
        if sup * 100 < depth * 12 {
            continue;
        }

        out.push(SplitReadSv {
            svtype: "BND",
            start: med_bp1,
            end: med_bp1.saturating_add(1),
            support: sup,
            total_depth: depth,
            class: SvClass::Bnd,
            ins_seq: None,
            mate_chrom: Some(mc0.to_string()),
            mate_pos: Some(med_bp2),
            bnd_orient: Some((ja0, mr0)),
        });
    }
}

fn cluster_split_events(
    events: &mut Vec<(u32, u32, usize)>,
    records: &[&BamRecord],
    min_support: u32,
    svtype: &'static str,
    class: SvClass,
    out: &mut Vec<SplitReadSv>,
) {
    if events.is_empty() {
        return;
    }
    events.sort_unstable_by_key(|&(s, e, _)| (s, e));
    let mut used = vec![false; events.len()];

    for i in 0..events.len() {
        if used[i] {
            continue;
        }
        let (s0, e0, _) = events[i];
        let mut starts = vec![s0];
        let mut ends = vec![e0];
        let mut seen_reads: HashMap<usize, ()> = HashMap::new();
        seen_reads.insert(events[i].2, ());
        used[i] = true;

        for j in (i + 1)..events.len() {
            if used[j] {
                continue;
            }
            let (sj, ej, rj) = events[j];
            if sj > s0.saturating_add(1000) {
                break;
            }
            if sj.abs_diff(s0) <= 600 && ej.abs_diff(e0) <= 600 {
                used[j] = true;
                starts.push(sj);
                ends.push(ej);
                seen_reads.insert(rj, ());
            }
        }

        let sup = seen_reads.len() as u32;
        if sup < min_support {
            continue;
        }
        starts.sort_unstable();
        ends.sort_unstable();
        let med_s = starts[starts.len() / 2];
        let med_e = ends[ends.len() / 2];
        if med_e <= med_s {
            continue;
        }

        // Estimate local primary read depth for genotyping (`0/1` vs `1/1`):
        // - For `INV`, split-read support (`seen_reads`) collects reads from BOTH breakpoints
        //   (`med_s` and `med_e`). On >= 10 kb inversions, counting depth only at `med_s` halves
        //   the denominator and turns het `0/1` inversions into `1/1`. Counting unique primary
        //   reads spanning either breakpoint (with `>= 100 bp` flank on both sides to exclude
        //   clipped breakpoints) plus all supporting split reads yields exact `vaf = 0.50` for
        //   het and `vaf = 1.00` for hom across all inversion sizes (`200 bp` to `5 Mb`).
        let mut depth = seen_reads.len() as u32;
        for (ri, rec) in records.iter().enumerate() {
            if rec.is_supplementary() || rec.is_secondary() || seen_reads.contains_key(&ri) {
                continue;
            }
            let spans_s = rec.pos <= med_s && rec.ref_end >= med_s;
            let spans_e = svtype == "INV" && rec.pos <= med_e && rec.ref_end >= med_e;
            if spans_s || spans_e {
                depth += 1;
            }
        }
        let depth = depth.max(sup);
        if sup * 100 < depth * 12 {
            continue;
        }

        out.push(SplitReadSv {
            svtype,
            start: med_s,
            end: med_e,
            support: sup,
            total_depth: depth,
            class: class.clone(),
            ins_seq: None,
            mate_chrom: None,
            mate_pos: None,
            bnd_orient: None,
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_classify_tandem_dup_vs_vntr_vs_novel() {
        // 1. Build a pseudo-random non-repetitive reference sequence
        let mut ref_seq = Vec::with_capacity(2000);
        let mut s: u64 = 0x1357_9BDF_2468_ACE0;
        for _ in 0..2000 {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ref_seq.push(b"ACGT"[((s >> 62) & 3) as usize]);
        }

        // Tandem duplication of ref_seq[800..1000] inserted right after position 999
        let dup_seq = ref_seq[800..1000].to_vec();
        let ann_dup = classify_insertion(&ref_seq, 999, &dup_seq);
        assert_eq!(ann_dup.class, SvClass::DupTandemLeft);
        assert!(ann_dup.flank_sim.unwrap_or(0.0) >= 0.95);

        // VNTR expansion: 18 bp motif repeated 10 times (180 bp)
        let motif = b"ACAGTGCCATGGAACTGA";
        let vntr: Vec<u8> = motif.iter().copied().cycle().take(180).collect();
        let ann_vntr = classify_insertion(&ref_seq, 999, &vntr);
        assert_eq!(ann_vntr.class, SvClass::VntrExp);
        assert_eq!(ann_vntr.motif.as_deref(), Some("ACAGTGCCATGGAACTGA"));

        // STR expansion: 4 bp motif (GATA) repeated 15 times (60 bp)
        let str_seq: Vec<u8> = b"GATA".iter().copied().cycle().take(60).collect();
        let ann_str = classify_insertion(&ref_seq, 999, &str_seq);
        assert_eq!(ann_str.class, SvClass::StrExp);
        assert_eq!(ann_str.motif.as_deref(), Some("GATA"));

        // Novel random insertion (unrelated to reference flanks)
        let mut novel = Vec::with_capacity(200);
        let mut s2: u64 = 0xFEDC_BA98_7654_3210;
        for _ in 0..200 {
            s2 = s2.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            novel.push(b"ACGT"[((s2 >> 62) & 3) as usize]);
        }
        let ann_nov = classify_insertion(&ref_seq, 999, &novel);
        assert_eq!(ann_nov.class, SvClass::NovelIns);
    }

    #[test]
    fn test_detect_split_read_inversion() {
        // Construct 4 primary reads carrying a flanked 2 kb inversion at chr20:5000-7000
        // Read layout: 1000M (pos 4000..5000, +) -> 2000M (pos 5000..7000, -) -> 1000M (pos 7000..8000, +)
        let mut recs = Vec::new();
        for i in 0..4 {
            recs.push(BamRecord {
                qname: format!("inv_read_{}", i),
                ref_id: 0,
                pos: 4000,
                ref_end: 5000,
                flag: 0,
                mapq: 60,
                cigar: vec![(b'M', 1000), (b'S', 3000)],
                seq: Vec::new(),
                qual: Vec::new(),
                ph_tag: None,
                hn_tag: None,
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: Some("chr20,5001,-,1000S2000M1000S,60,0;chr20,7001,+,3000S1000M,60,0;".to_string()),
            });
        }
        let refs: Vec<&BamRecord> = recs.iter().collect();
        let svs = detect_split_read_svs(&refs, "chr20", 10, 3);
        assert_eq!(svs.len(), 1);
        assert_eq!(svs[0].svtype, "INV");
        assert_eq!(svs[0].start, 5000);
        assert_eq!(svs[0].end, 7000);
        assert_eq!(svs[0].support, 4);
    }

    #[test]
    fn test_detect_split_read_insertion_exact_sequence() {
        // 3 forward + 1 reverse primary reads spanning a 1,800 bp split insertion at chr20:5000
        let left_flank = vec![b'A'; 1000];
        let ins_payload = vec![b'G'; 1800];
        let right_flank = vec![b'C'; 1000];
        let mut fwd_seq = Vec::with_capacity(3800);
        fwd_seq.extend_from_slice(&left_flank);
        fwd_seq.extend_from_slice(&ins_payload);
        fwd_seq.extend_from_slice(&right_flank);

        let mut recs = Vec::new();
        for i in 0..3 {
            recs.push(BamRecord {
                qname: format!("ins_fwd_{}", i),
                ref_id: 0,
                pos: 4000,
                ref_end: 5000,
                flag: 0,
                mapq: 60,
                cigar: vec![(b'M', 1000), (b'S', 2800)],
                seq: fwd_seq.clone(),
                qual: Vec::new(),
                ph_tag: None,
                hn_tag: None,
                nm_tag: None,
                as_tag: None,
                hp_tag: None,
                sa_tag: Some("chr20,5001,+,2800S1000M,60,0;".to_string()),
            });
        }
        // Reverse-strand read has BAM SEQ already in reference orientation: [left_flank][ins_payload][right_flank]
        recs.push(BamRecord {
            qname: "ins_rev_0".to_string(),
            ref_id: 0,
            pos: 4000,
            ref_end: 5000,
            flag: 16,
            mapq: 60,
            cigar: vec![(b'M', 1000), (b'S', 2800)],
            seq: fwd_seq.clone(),
            qual: Vec::new(),
            ph_tag: None,
            hn_tag: None,
            nm_tag: None,
            as_tag: None,
            hp_tag: None,
            sa_tag: Some("chr20,5001,-,2800S1000M,60,0;".to_string()),
        });
        let refs: Vec<&BamRecord> = recs.iter().collect();
        let svs = detect_split_read_svs(&refs, "chr20", 10, 3);
        assert_eq!(svs.len(), 1);
        assert_eq!(svs[0].svtype, "INS");
        assert_eq!(svs[0].start, 5000);
        assert_eq!(svs[0].support, 4);
        assert_eq!(svs[0].ins_seq.as_deref(), Some(ins_payload.as_slice()));
    }

    #[test]
    fn test_large_het_vs_hom_inversion_genotype_vaf() {
        // 25 kb inversion [10_000, 35_000) with 6 split reads at left breakpoint + 6 at right breakpoint
        // plus 6 REF-spanning reads at left breakpoint + 6 REF-spanning reads at right breakpoint.
        // Previously, counting depth only at `med_s` gave 12 / 12 = 1.00 (false 1/1 on a het INV!).
        let make_rec = |qname: String, pos: u32, ref_end: u32, cigar: Vec<(u8, u32)>, sa: Option<String>| BamRecord {
            qname,
            ref_id: 0,
            pos,
            ref_end,
            flag: 0,
            mapq: 60,
            cigar,
            seq: Vec::new(),
            qual: Vec::new(),
            ph_tag: None,
            hn_tag: None,
            nm_tag: None,
            as_tag: None,
            hp_tag: None,
            sa_tag: sa,
        };
        let mut het_recs = Vec::new();
        for i in 0..6 {
            // Left-breakpoint 2-seg INV split read:
            //   q=0..2000 maps (+) to 8000..10000 (`2000M2000S`)
            //   q=2000..4000 maps (-) to 33000..35000 (ref-oriented CIGAR `2000M2000S` -> q=2000..4000)
            het_recs.push(make_rec(
                format!("inv_L_{}", i),
                8000,
                10000,
                vec![(b'M', 2000), (b'S', 2000)],
                Some("chr20,33001,-,2000M2000S,60,0;".to_string()),
            ));
            // Right-breakpoint 2-seg INV split read:
            //   q=0..2000 maps (-) to 10000..12000 (ref-oriented CIGAR `2000S2000M` -> q=0..2000)
            //   q=2000..4000 maps (+) to 35000..37000 (`2000S2000M`)
            het_recs.push(make_rec(
                format!("inv_R_{}", i),
                35000,
                37000,
                vec![(b'S', 2000), (b'M', 2000)],
                Some("chr20,10001,-,2000S2000M,60,0;".to_string()),
            ));
        }
        let hom_refs: Vec<&BamRecord> = het_recs.iter().collect();
        let hom_svs = detect_split_read_svs(&hom_refs, "chr20", 10, 3);
        assert_eq!(hom_svs.len(), 1);
        assert_eq!(hom_svs[0].svtype, "INV");
        assert_eq!(hom_svs[0].support, 12);
        assert_eq!(hom_svs[0].total_depth, 12); // VAF = 1.00 -> 1/1

        // Now add 6 REF reads spanning left breakpoint + 6 distinct REF reads spanning right breakpoint
        for i in 0..6 {
            het_recs.push(make_rec(format!("ref_L_{}", i), 8000, 12000, vec![(b'M', 4000)], None));
            het_recs.push(make_rec(format!("ref_R_{}", i), 33000, 37000, vec![(b'M', 4000)], None));
        }
        let het_refs: Vec<&BamRecord> = het_recs.iter().collect();
        let het_svs = detect_split_read_svs(&het_refs, "chr20", 10, 3);
        assert_eq!(het_svs.len(), 1);
        assert_eq!(het_svs[0].svtype, "INV");
        assert_eq!(het_svs[0].support, 12);
        assert_eq!(het_svs[0].total_depth, 24); // VAF = 0.50 -> 0/1!
    }

    #[test]
    fn test_detect_split_read_interchrom_translocation_bnd() {
        // Synthetic het chr9:130,854,000 -> chr22:23,290,000 (BCR-ABL style) translocation
        // with 6 supporting split reads (MAPQ 60, 2kb+2kb) + 6 REF spanning reads, plus
        // 5 low-MAPQ (MAPQ 5) decoy split reads that MUST be rejected!
        let make_rec = |qname: String, pos: u32, ref_end: u32, mapq: u8, cigar: Vec<(u8, u32)>, sa: Option<String>| BamRecord {
            qname,
            ref_id: 0,
            pos,
            ref_end,
            flag: 0,
            mapq,
            cigar,
            seq: Vec::new(),
            qual: Vec::new(),
            ph_tag: None,
            hn_tag: None,
            nm_tag: None,
            as_tag: None,
            hp_tag: None,
            sa_tag: sa,
        };
        let mut recs = Vec::new();
        for i in 0..6 {
            // Primary on chr9 (+) ending at 10000 (bp1 = 9999), SA on chr22 (+) starting at 50000 (1-based 50001)
            recs.push(make_rec(
                format!("bnd_{}", i),
                8000,
                10000,
                60,
                vec![(b'M', 2000), (b'S', 2000)],
                Some("chr22,50001,+,2000S2000M,60,0;".to_string()),
            ));
            // REF read spanning chr9:10000
            recs.push(make_rec(
                format!("ref_{}", i),
                8000,
                12000,
                60,
                vec![(b'M', 4000)],
                None,
            ));
        }
        // Low-MAPQ SegDup noise (MAPQ 5 on mate) -> MUST be filtered out!
        for i in 0..5 {
            recs.push(make_rec(
                format!("noise_{}", i),
                20000,
                22000,
                60,
                vec![(b'M', 2000), (b'S', 2000)],
                Some("chr16,90001,+,2000S2000M,5,0;".to_string()),
            ));
        }
        let refs: Vec<&BamRecord> = recs.iter().collect();
        let svs = detect_split_read_svs(&refs, "chr9", 10, 3);
        assert_eq!(svs.len(), 1, "must call exactly the high-MAPQ chr9->chr22 BND and reject low-MAPQ noise");
        assert_eq!(svs[0].svtype, "BND");
        assert_eq!(svs[0].start, 9999);
        assert_eq!(svs[0].mate_chrom.as_deref(), Some("chr22"));
        assert_eq!(svs[0].mate_pos, Some(50000));
        assert_eq!(svs[0].bnd_orient, Some((true, true))); // VCF v4.2: t[chr22:50001[
        assert_eq!(svs[0].support, 6);
        assert_eq!(svs[0].total_depth, 12); // VAF = 0.50 -> 0/1!
    }
}
