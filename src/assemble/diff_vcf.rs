//! Stage 2 — Module 4: `PAV`-Style Joint Diploid Assembly-to-Reference Diff (`diff_vcf.rs`).
//!
//! Aligns each polished haploid contig (`HP1` and `HP2`) directly against the target reference
//! (`GRCh38` or `T2T-CHM13v2.0`) via exact `k=19` minimizer anchoring + TagAlign's own 2-piece
//! convex Gotoh / compound-bubble aligner (`crate::extend::align_consensus_to_ref`), left-normalizes
//! every indel/STR/VNTR/SV, and merges `HP1` + `HP2` jointly into a single 100% mutually consistent
//! phased VCF (`1|0`, `0|1`, `1|1`, `1|2` + `PS` phase-block tag) plus split small-variant (`<50 bp`)
//! and SV (`>=50 bp`) VCFs!

use std::collections::{BTreeMap, HashMap};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use flate2::read::MultiGzDecoder;
use rayon::prelude::*;

use crate::assemble::mosaic::DraftContig;
use crate::bam::load_fasta;
use crate::extend::{align_consensus_to_ref, DpScratch, ScoreParams};
use crate::seed::Preset;

const DIFF_K: usize = 19;
const DIFF_W: usize = 11;

/// One left-normalized haploid variant extracted from aligning a single contig to the reference.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HapCall {
    pub chrom: String,
    /// 0-based inclusive VCF POS on reference.
    pub pos0: u32,
    pub ref_allele: Vec<u8>,
    pub alt_allele: Vec<u8>,
    pub hap_slot: u8, // 1 or 2
    pub ps_pos1: u32,
    pub sv_len: i32,
}

/// Summary counts from Module 4 joint diploid assembly-to-reference calling.
#[derive(Clone, Debug, Default)]
pub struct DiffVcfSummary {
    pub elapsed_secs: f64,
    pub total_records: usize,
    pub snps: usize,
    pub small_indels: usize,
    pub tr_5_49bp: usize,
    pub sv_ge50bp: usize,
    pub sv_ins: usize,
    pub sv_del: usize,
    pub sv_other: usize,
    pub multiallelic_1_2: usize,
}

#[inline]
fn hash64(mut x: u64) -> u64 {
    x = (!x).wrapping_add(x << 21);
    x ^= x >> 24;
    x = x.wrapping_add(x << 3).wrapping_add(x << 8);
    x ^= x >> 14;
    x = x.wrapping_add(x << 2).wrapping_add(x << 4);
    x ^= x >> 28;
    x = x.wrapping_add(x << 31);
    x
}

#[inline]
fn base2(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Forward-strand `(k=19, w=11)` minimizers `(hash, pos)` (contigs are already in ref orientation!).
fn extract_fwd_minimizers(seq: &[u8]) -> Vec<(u64, u32)> {
    let mut out = Vec::with_capacity(seq.len() / 6);
    if seq.len() < DIFF_K {
        return out;
    }
    let mask: u64 = (1u64 << (2 * DIFF_K)) - 1;
    let mut fwd: u64 = 0;
    let mut valid = 0usize;
    let mut ring: [(u64, u32); DIFF_W] = [(u64::MAX, 0); DIFF_W];
    let mut rlen = 0usize;
    let mut ridx = 0usize;
    let mut last_pos = u32::MAX;

    for (i, &b) in seq.iter().enumerate() {
        let Some(c) = base2(b) else {
            valid = 0;
            rlen = 0;
            continue;
        };
        fwd = ((fwd << 2) | c) & mask;
        valid += 1;
        if valid < DIFF_K {
            continue;
        }
        let pos = (i + 1 - DIFF_K) as u32;
        ring[ridx] = (hash64(fwd), pos);
        ridx = (ridx + 1) % DIFF_W;
        if rlen < DIFF_W {
            rlen += 1;
        }
        if rlen == DIFF_W {
            let mut best = (u64::MAX, 0u32);
            for &e in &ring {
                if e.0 < best.0 {
                    best = e;
                }
            }
            if best.1 != last_pos {
                out.push(best);
                last_pos = best.1;
            }
        }
    }
    out
}

/// Left-normalize `(pos0, ref_allele, alt_allele)` against full `ref_seq` per standard VCF 4.3 spec.
fn left_normalize_call(ref_seq: &[u8], mut pos0: usize, mut r: Vec<u8>, mut a: Vec<u8>) -> (u32, Vec<u8>, Vec<u8>) {
    // 1. Trim shared trailing bases (keeping >= 1 base if lengths differ and pos0 == 0)
    while r.len() > 1 && a.len() > 1 && r.last() == a.last() {
        r.pop();
        a.pop();
    }
    // 2. Shift left while last bases match and pos0 > 0 (standard Tan et al. parsimony!)
    while pos0 > 0 && r.len() != a.len() && r.last() == a.last() {
        r.pop();
        a.pop();
        if r.is_empty() || a.is_empty() {
            pos0 -= 1;
            let prev = ref_seq[pos0].to_ascii_uppercase();
            r.insert(0, prev);
            a.insert(0, prev);
        }
    }
    // 3. Trim any shared leading bases (keeping >= 1 base in both REF and ALT)
    let mut lead = 0usize;
    while r.len() - lead > 1 && a.len() - lead > 1 && r[lead] == a[lead] {
        lead += 1;
    }
    if lead > 0 {
        r.drain(..lead);
        a.drain(..lead);
        pos0 += lead;
    }
    (pos0 as u32, r, a)
}

/// Walk canonical `=`/`X`/`I`/`D` ops aligning `q_sub` to `r_sub` (starting at `ref_base0`)
/// and extract left-normalized `HapCall` records (SNPs, indels, STRs/VNTRs, and SVs).
fn extract_calls_from_ops(
    chrom: &str,
    full_ref: &[u8],
    ref_base0: usize,
    q_sub: &[u8],
    r_sub: &[u8],
    ops: &[(u8, usize)],
    hap_slot: u8,
    ps_pos1: u32,
    out: &mut Vec<HapCall>,
) {
    // Pre-pass: bridge micro-match interruptions (`<= 45 bp` of `=`/`X`) separating two same-sign
    // large indels (`>= 25 bp` `I`+`I` or `D`+`D`) inside tandem repeats / SVA retroposons!
    // We record indices of `=` ops that should be treated as internal to an SV bubble.
    let mut bridge_eq = vec![false; ops.len()];
    let mut k = 0usize;
    while k < ops.len() {
        let (op0, l0) = ops[k];
        if (op0 == b'I' || op0 == b'D') && l0 >= 25 {
            // Scan forward up to 45 bp of `=`/`X` looking for another `>= 25 bp` op of same sign
            let mut m = k + 1;
            let mut eq_bp = 0usize;
            while m < ops.len() && eq_bp <= 45 {
                let (opm, lm) = ops[m];
                if opm == op0 && lm >= 25 {
                    for b in (k + 1)..m {
                        if ops[b].0 == b'=' {
                            bridge_eq[b] = true;
                        }
                    }
                    break;
                } else if opm == b'=' || opm == b'X' || opm == b'M' {
                    eq_bp += lm;
                } else if lm < 25 {
                    eq_bp += lm;
                } else {
                    break;
                }
                m += 1;
            }
        }
        k += 1;
    }

    let mut qp = 0usize;
    let mut rp = 0usize;
    let mut oi = 0usize;

    while oi < ops.len() {
        let (op, l) = ops[oi];
        if op == b'=' && !bridge_eq[oi] {
            qp += l;
            rp += l;
            oi += 1;
            continue;
        }
        // Group adjacent non-'=' ops (and bridged micro-'=' inside large SVs) into one allelic bubble
        let q_start = qp;
        let r_start = rp;
        while oi < ops.len() && (ops[oi].0 != b'=' || bridge_eq[oi]) {
            let (cop, cl) = ops[oi];
            match cop {
                b'=' | b'X' | b'M' => {
                    qp += cl;
                    rp += cl;
                }
                b'I' => qp += cl,
                b'D' => rp += cl,
                _ => {}
            }
            oi += 1;
        }
        let q_end = qp.min(q_sub.len());
        let r_end = rp.min(r_sub.len());
        let q_seg = &q_sub[q_start..q_end];
        let r_seg = &r_sub[r_start..r_end];

        // Pure equal-length substitutions: decompose cleanly into individual SNPs (matching GIAB!)
        if q_seg.len() == r_seg.len() {
            for k in 0..q_seg.len() {
                let rb = r_seg[k].to_ascii_uppercase();
                let qb = q_seg[k].to_ascii_uppercase();
                if rb != qb && matches!(rb, b'A' | b'C' | b'G' | b'T') && matches!(qb, b'A' | b'C' | b'G' | b'T') {
                    out.push(HapCall {
                        chrom: chrom.to_string(),
                        pos0: (ref_base0 + r_start + k) as u32,
                        ref_allele: vec![rb],
                        alt_allele: vec![qb],
                        hap_slot,
                        ps_pos1,
                        sv_len: 0,
                    });
                }
            }
            continue;
        }

        // Indel / STR / VNTR / SV: prepend 1 anchor base before `ref_base0 + r_start`
        let abs_r0 = ref_base0 + r_start;
        if abs_r0 == 0 || abs_r0 > full_ref.len() {
            continue;
        }
        let anchor_pos = abs_r0 - 1;
        let anchor_b = full_ref[anchor_pos].to_ascii_uppercase();
        if !matches!(anchor_b, b'A' | b'C' | b'G' | b'T') {
            continue;
        }
        let mut r_all = Vec::with_capacity(1 + r_seg.len());
        let mut a_all = Vec::with_capacity(1 + q_seg.len());
        r_all.push(anchor_b);
        a_all.push(anchor_b);
        for &b in r_seg {
            r_all.push(b.to_ascii_uppercase());
        }
        for &b in q_seg {
            a_all.push(b.to_ascii_uppercase());
        }
        if r_all.iter().any(|&b| !matches!(b, b'A' | b'C' | b'G' | b'T'))
            || a_all.iter().any(|&b| !matches!(b, b'A' | b'C' | b'G' | b'T'))
        {
            continue;
        }
        let (norm_pos0, norm_r, norm_a) = left_normalize_call(full_ref, anchor_pos, r_all, a_all);
        if norm_r != norm_a {
            let sv_len = (norm_a.len() as i32) - (norm_r.len() as i32);
            out.push(HapCall {
                chrom: chrom.to_string(),
                pos0: norm_pos0,
                ref_allele: norm_r,
                alt_allele: norm_a,
                hap_slot,
                ps_pos1,
                sv_len,
            });
        }
    }
}

/// Align one haploid contig (`HP1` or `HP2`) to its reference span via unique `k=19` minimizer
/// anchoring + `align_consensus_to_ref` (2-piece convex Gotoh) on every divergent interval!
fn diff_single_contig(
    contig: &DraftContig,
    full_ref: &[u8],
    ps_pos1: u32,
    sp: ScoreParams,
    contig_bin_dp: Option<&[f64]>,
) -> Vec<HapCall> {
    let mut calls = Vec::new();
    if contig.seq.len() < 100 || full_ref.is_empty() {
        return calls;
    }
    let pad = 2_000u32;
    let win_r0 = contig.ref_start.saturating_sub(pad) as usize;
    let win_r1 = (contig.ref_end.saturating_add(pad) as usize).min(full_ref.len());
    if win_r0 >= win_r1 {
        return calls;
    }
    let ref_win = &full_ref[win_r0..win_r1];
    let q_seq = &contig.seq;

    // 1. Extract minimizers on `ref_win` and `q_seq`, keeping unique 1-to-1 anchors (`occ == 1`)!
    let r_mins = extract_fwd_minimizers(ref_win);
    let q_mins = extract_fwd_minimizers(q_seq);
    let mut r_map: HashMap<u64, u32> = HashMap::with_capacity(r_mins.len());
    let mut r_dup: HashMap<u64, u32> = HashMap::new();
    for &(h, rp) in &r_mins {
        if r_dup.contains_key(&h) {
            continue;
        }
        if r_map.insert(h, rp).is_some() {
            r_map.remove(&h);
            r_dup.insert(h, 1);
        }
    }
    let mut q_cnt: HashMap<u64, u32> = HashMap::with_capacity(q_mins.len());
    for &(h, _) in &q_mins {
        *q_cnt.entry(h).or_insert(0) += 1;
    }

    // Collect strictly unique 1-to-1 `(q_pos, r_pos)` anchor pairs
    let mut pairs: Vec<(usize, usize)> = Vec::with_capacity(q_mins.len());
    for &(h, qp) in &q_mins {
        if q_cnt.get(&h).copied().unwrap_or(0) != 1 {
            continue;
        }
        if let Some(&rp) = r_map.get(&h) {
            pairs.push((qp as usize, rp as usize));
        }
    }
    if pairs.len() < 2 {
        return calls;
    }

    // 2. O(N log N) Longest Increasing Subsequence (LIS) on `r_pos` (pairs already sorted by `q_pos`!)
    //    Guarantees 100% strictly collinear, zero-inversion anchor skeleton across the entire contig!
    let n = pairs.len();
    let mut tails: Vec<usize> = Vec::with_capacity(n); // indices into `pairs`
    let mut prev = vec![usize::MAX; n];
    for i in 0..n {
        let rp = pairs[i].1;
        let pos = tails.partition_point(|&ti| pairs[ti].1 < rp);
        if pos > 0 {
            prev[i] = tails[pos - 1];
        }
        if pos == tails.len() {
            tails.push(i);
        } else {
            tails[pos] = i;
        }
    }
    let mut chain: Vec<(usize, usize)> = Vec::with_capacity(tails.len());
    let mut cur = *tails.last().unwrap();
    while cur != usize::MAX {
        chain.push(pairs[cur]);
        cur = prev[cur];
    }
    chain.reverse();

    // Filter overlapping `DIFF_K` anchors
    let mut clean: Vec<(usize, usize)> = Vec::with_capacity(chain.len());
    for (q, r) in chain {
        if let Some(&(lq, lr)) = clean.last() {
            if q < lq + DIFF_K || r < lr + DIFF_K {
                continue;
            }
        }
        clean.push((q, r));
    }
    if clean.len() < 2 {
        return calls;
    }

    // Prune isolated "island" anchors inside tandem repeats / SVA bubbles whose diagonal jumps
    // by > 12 bp on BOTH sides (e.g., a stray unique 19-mer inside a 775 bp SVA insertion that
    // would otherwise shatter ONE insertion into two separate calls!).
    for _ in 0..2 {
        if clean.len() < 3 {
            break;
        }
        let mut filtered: Vec<(usize, usize)> = Vec::with_capacity(clean.len());
        filtered.push(clean[0]);
        for i in 1..(clean.len() - 1) {
            let d_prev = (clean[i - 1].0 as i64) - (clean[i - 1].1 as i64);
            let d_cur = (clean[i].0 as i64) - (clean[i].1 as i64);
            let d_next = (clean[i + 1].0 as i64) - (clean[i + 1].1 as i64);
            let jump_l = (d_cur - d_prev).abs();
            let jump_r = (d_next - d_cur).abs();
            // Drop singleton island if diagonal shifts >12 bp on both sides AND flanking span <= 15 kb
            let span_ok = (clean[i + 1].0 - clean[i - 1].0) <= 15_000
                && (clean[i + 1].1 - clean[i - 1].1) <= 15_000;
            if jump_l > 12 && jump_r > 12 && span_ok {
                continue;
            }
            filtered.push(clean[i]);
        }
        filtered.push(*clean.last().unwrap());
        if filtered.len() == clean.len() {
            break;
        }
        clean = filtered;
    }

    // 3. Walk intervals between consecutive collinear unique anchors:
    //    - Fast path (~99% of intervals): `q_sub == r_sub` -> 0 ns, 0 variants!
    //    - Divergent interval: exact `align_consensus_to_ref` (2-piece convex Gotoh + cluster polish)!
    let mut dp = DpScratch::new();
    dp.two_piece = true;
    dp.score = sp;
    let mut ops: Vec<(u8, usize)> = Vec::with_capacity(256);

    for w in clean.windows(2) {
        let (q0, r0) = w[0];
        let (q1, r1) = w[1];
        let qs = q0 + DIFF_K;
        let rs = r0 + DIFF_K;
        if qs > q1 || rs > r1 {
            continue;
        }
        let q_sub = &q_seq[qs..q1];
        let r_sub = &ref_win[rs..r1];
        if q_sub == r_sub {
            continue;
        }
        // Anti-hallucination gate: never emit unbacked HPRC donor calls from a post-polish 0x bin (<2.0x)!
        if let Some(bdp) = contig_bin_dp {
            let b = ((qs + q1) / 2) / 5000;
            if b < bdp.len() && bdp[b] < 2.0 {
                continue;
            }
        }
        // Guard against extreme unaligned breakpoints (> 80 kb jump inside a contig)
        if q_sub.len() > 80_000 || r_sub.len() > 80_000 {
            continue;
        }
        // Fast check for isolated SNPs when lengths are equal and mismatches <= 3
        if q_sub.len() == r_sub.len() {
            let mut mm = 0usize;
            for k in 0..q_sub.len() {
                if !q_sub[k].eq_ignore_ascii_case(&r_sub[k]) {
                    mm += 1;
                    if mm > 3 {
                        break;
                    }
                }
            }
            if mm <= 3 {
                for k in 0..q_sub.len() {
                    let rb = r_sub[k].to_ascii_uppercase();
                    let qb = q_sub[k].to_ascii_uppercase();
                    if rb != qb && matches!(rb, b'A' | b'C' | b'G' | b'T') && matches!(qb, b'A' | b'C' | b'G' | b'T') {
                        calls.push(HapCall {
                            chrom: contig.chrom.clone(),
                            pos0: (win_r0 + rs + k) as u32,
                            ref_allele: vec![rb],
                            alt_allele: vec![qb],
                            hap_slot: contig.hap_slot,
                            ps_pos1,
                            sv_len: 0,
                        });
                    }
                }
                continue;
            }
        }

        align_consensus_to_ref(q_sub, r_sub, &mut dp, &mut ops);
        extract_calls_from_ops(
            &contig.chrom,
            full_ref,
            win_r0 + rs,
            q_sub,
            r_sub,
            &ops,
            contig.hap_slot,
            ps_pos1,
            &mut calls,
        );
    }

    calls
}

/// Reusable streaming writers for Module 4 joint diploid phased VCF emission (`variants.phased.vcf`,
/// `small_variants.phased.vcf`, `sv_variants.phased.vcf`) so full-WGS assembly can stream one
/// chromosome at a time in ~6-8 GB peak RAM!
pub struct StreamingVcfWriters {
    w_all: BufWriter<File>,
    w_small: BufWriter<File>,
    w_sv: BufWriter<File>,
    pub summary: DiffVcfSummary,
}

impl StreamingVcfWriters {
    pub fn create(
        out_dir: &Path,
        contig_lens: &[(String, usize)],
        sample_name: &str,
    ) -> io::Result<Self> {
        let mut sorted_contigs: Vec<(&str, usize)> =
            contig_lens.iter().map(|(k, v)| (k.as_str(), *v)).collect();
        sorted_contigs.sort_by(|a, b| a.0.cmp(b.0));

        let write_header = |w: &mut BufWriter<File>| -> io::Result<()> {
            writeln!(w, "##fileformat=VCFv4.3")?;
            writeln!(w, "##source=TagAlign-assemble-v{}", env!("TAGALIGN_VERSION"))?;
            for &(cname, clen) in &sorted_contigs {
                writeln!(w, "##contig=<ID={},length={}>", cname, clen)?;
            }
            writeln!(w, "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Variant class (SNP,INS,DEL,COMPLEX)\">")?;
            writeln!(w, "##INFO=<ID=SVLEN,Number=.,Type=Integer,Description=\"Signed length change (ALT - REF)\">")?;
            writeln!(w, "##INFO=<ID=SOURCE,Number=1,Type=String,Description=\"Emitted jointly from polished diploid TagAlign assembly\">")?;
            writeln!(w, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Phased diploid genotype\">")?;
            writeln!(w, "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Phred-scaled genotype quality\">")?;
            writeln!(w, "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set 1-based start coordinate\">")?;
            writeln!(w, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}", sample_name)?;
            Ok(())
        };

        let mut w_all = BufWriter::new(File::create(out_dir.join("variants.phased.vcf"))?);
        let mut w_small = BufWriter::new(File::create(out_dir.join("small_variants.phased.vcf"))?);
        let mut w_sv = BufWriter::new(File::create(out_dir.join("sv_variants.phased.vcf"))?);
        write_header(&mut w_all)?;
        write_header(&mut w_small)?;
        write_header(&mut w_sv)?;

        Ok(Self {
            w_all,
            w_small,
            w_sv,
            summary: DiffVcfSummary::default(),
        })
    }

    /// Diff a batch of diploid contigs (one chromosome or full assembly) against `ref_seqs`
    /// and stream sorted, phased VCF records to all three writers.
    pub fn append_contigs(
        &mut self,
        hap1: &[DraftContig],
        hap2: &[DraftContig],
        ref_seqs: &HashMap<String, Vec<u8>>,
        preset: Preset,
        verified_bin_dp: Option<&HashMap<String, Vec<f64>>>,
    ) -> io::Result<()> {
        if hap1.is_empty() && hap2.is_empty() {
            return Ok(());
        }
        let t_call = Instant::now();
        let sp = ScoreParams::from_preset(preset);

        // Map `(chrom, block_id) -> canonical PS (1-based start of phase block)`
        let mut block_ps: HashMap<(String, usize), u32> = HashMap::new();
        for c in hap1.iter().chain(hap2.iter()) {
            let e = block_ps
                .entry((c.chrom.clone(), c.block_id))
                .or_insert(c.ref_start + 1);
            *e = (*e).min(c.ref_start + 1);
        }

        // Parallel contig-to-reference diff across ALL HP1 + HP2 contigs in this batch!
        let all_contigs: Vec<&DraftContig> = hap1.iter().chain(hap2.iter()).collect();
        let per_contig_calls: Vec<Vec<HapCall>> = all_contigs
            .par_iter()
            .map(|c| {
                let Some(rseq) = ref_seqs.get(&c.chrom) else {
                    return Vec::new();
                };
                let ps1 = block_ps
                    .get(&(c.chrom.clone(), c.block_id))
                    .copied()
                    .unwrap_or(c.ref_start + 1);
                let bdp = verified_bin_dp
                    .and_then(|m| m.get(&c.name))
                    .map(|v| v.as_slice());
                diff_single_contig(c, rseq, ps1, sp, bdp)
            })
            .collect();

        // Build per-chrom sorted merged reference coverage intervals for HP1 and HP2 so single-haplotig
        // loci emit honest `1|.` / `.|1` genotypes instead of assuming REF (`0`) on an uncovered haplotype!
        let build_cov = |contigs: &[DraftContig]| -> HashMap<String, Vec<(u32, u32)>> {
            let mut raw: HashMap<String, Vec<(u32, u32)>> = HashMap::new();
            for c in contigs {
                if c.ref_end <= c.ref_start {
                    continue;
                }
                if let Some(bdp) = verified_bin_dp.and_then(|m| m.get(&c.name)) {
                    if !bdp.is_empty() {
                        let span = (c.ref_end - c.ref_start) as u64;
                        let qlen = c.seq.len().max(1) as u64;
                        for (bi, &dp) in bdp.iter().enumerate() {
                            if dp < 2.0 {
                                continue;
                            }
                            let qs = (bi as u64) * 5000;
                            let qe = (((bi + 1) as u64) * 5000).min(qlen);
                            if qs >= qlen {
                                break;
                            }
                            let rs = c.ref_start + ((qs * span) / qlen) as u32;
                            let re = c.ref_start + ((qe * span + qlen - 1) / qlen) as u32;
                            if re > rs {
                                raw.entry(c.chrom.clone()).or_default().push((rs, re.min(c.ref_end)));
                            }
                        }
                        continue;
                    }
                }
                raw.entry(c.chrom.clone()).or_default().push((c.ref_start, c.ref_end));
            }
            let mut merged_cov: HashMap<String, Vec<(u32, u32)>> = HashMap::new();
            for (chr, mut ivs) in raw {
                ivs.sort_unstable();
                let mut out: Vec<(u32, u32)> = Vec::with_capacity(ivs.len());
                for (s, e) in ivs {
                    if let Some(last) = out.last_mut() {
                        if s <= last.1 {
                            if e > last.1 {
                                last.1 = e;
                            }
                            continue;
                        }
                    }
                    out.push((s, e));
                }
                merged_cov.insert(chr, out);
            }
            merged_cov
        };
        let cov_h1 = build_cov(hap1);
        let cov_h2 = build_cov(hap2);
        let is_covered = |cov: &HashMap<String, Vec<(u32, u32)>>, chrom: &str, pos0: u32| -> bool {
            let Some(ivs) = cov.get(chrom) else {
                return false;
            };
            let idx = ivs.partition_point(|&(s, _)| s <= pos0);
            idx > 0 && pos0 < ivs[idx - 1].1
        };

        // Group by `(chrom, pos0)` into sorted BTreeMap for clean VCF order & joint diploid merging
        let mut merged: BTreeMap<(String, u32), (Option<(Vec<u8>, Vec<u8>, u32)>, Option<(Vec<u8>, Vec<u8>, u32)>)> =
            BTreeMap::new();
        for calls in per_contig_calls {
            for c in calls {
                let entry = merged.entry((c.chrom, c.pos0)).or_insert((None, None));
                if c.hap_slot == 1 {
                    if entry.0.is_none() {
                        entry.0 = Some((c.ref_allele, c.alt_allele, c.ps_pos1));
                    }
                } else if entry.1.is_none() {
                    entry.1 = Some((c.ref_allele, c.alt_allele, c.ps_pos1));
                }
            }
        }

        let allele_is_sv = |r: &[u8], a: &[u8]| -> bool {
            ((a.len() as i32) - (r.len() as i32)).unsigned_abs() >= 50
        };
        let classify_svtype = |r: &[u8], a: &[u8]| -> (&'static str, i32) {
            let d = (a.len() as i32) - (r.len() as i32);
            let t = if r.len() == 1 && a.len() == 1 {
                "SNP"
            } else if d > 0 {
                "INS"
            } else if d < 0 {
                "DEL"
            } else {
                "COMPLEX"
            };
            (t, d)
        };

        for ((chrom, pos0), (h1_opt, h2_opt)) in merged {
            let pos1 = pos0 + 1;
            let h1_cov = h1_opt.is_some() || is_covered(&cov_h1, &chrom, pos0);
            let h2_cov = h2_opt.is_some() || is_covered(&cov_h2, &chrom, pos0);
            let gt_h1_only = if h2_cov { "1|0" } else { "1|." };
            let gt_h2_only = if h1_cov { "0|1" } else { ".|1" };

            // 1. Emit unified diploid VCF 4.3 record into `variants.phased.vcf`
            let (ref_b, alt_str, gt, ps1, max_abs_diff, signed_len, is_multi) = match (&h1_opt, &h2_opt) {
                (Some((r1, a1, ps)), None) => {
                    let d = (a1.len() as i32) - (r1.len() as i32);
                    (r1.clone(), String::from_utf8_lossy(a1).into_owned(), gt_h1_only, *ps, d.unsigned_abs() as usize, d, false)
                }
                (None, Some((r2, a2, ps))) => {
                    let d = (a2.len() as i32) - (r2.len() as i32);
                    (r2.clone(), String::from_utf8_lossy(a2).into_owned(), gt_h2_only, *ps, d.unsigned_abs() as usize, d, false)
                }
                (Some((r1, a1, ps)), Some((r2, a2, _))) => {
                    if r1 == r2 && a1 == a2 {
                        let d = (a1.len() as i32) - (r1.len() as i32);
                        (r1.clone(), String::from_utf8_lossy(a1).into_owned(), "1|1", *ps, d.unsigned_abs() as usize, d, false)
                    } else {
                        let (uni_r, u_a1, u_a2) = if r1.len() >= r2.len() {
                            let extra = &r1[r2.len()..];
                            let mut a2e = a2.clone();
                            a2e.extend_from_slice(extra);
                            (r1.clone(), a1.clone(), a2e)
                        } else {
                            let extra = &r2[r1.len()..];
                            let mut a1e = a1.clone();
                            a1e.extend_from_slice(extra);
                            (r2.clone(), a1e, a2.clone())
                        };
                        if u_a1 == u_a2 {
                            let d = (u_a1.len() as i32) - (uni_r.len() as i32);
                            (uni_r, String::from_utf8_lossy(&u_a1).into_owned(), "1|1", *ps, d.unsigned_abs() as usize, d, false)
                        } else {
                            let d1 = (u_a1.len() as i32) - (uni_r.len() as i32);
                            let d2 = (u_a2.len() as i32) - (uni_r.len() as i32);
                            let max_d = (d1.unsigned_abs()).max(d2.unsigned_abs()) as usize;
                            let s1 = String::from_utf8_lossy(&u_a1).into_owned();
                            let s2 = String::from_utf8_lossy(&u_a2).into_owned();
                            (uni_r, format!("{},{}", s1, s2), "1|2", *ps, max_d, if d1.abs() >= d2.abs() { d1 } else { d2 }, true)
                        }
                    }
                }
                (None, None) => continue,
            };

            let ref_str = String::from_utf8_lossy(&ref_b);
            let is_snp_all = ref_b.len() == 1 && !alt_str.split(',').any(|a| a.len() != 1);
            let is_sv_all = max_abs_diff >= 50;
            let svtype_all = if is_snp_all {
                "SNP"
            } else if signed_len > 0 {
                "INS"
            } else if signed_len < 0 {
                "DEL"
            } else {
                "COMPLEX"
            };

            self.summary.total_records += 1;
            if is_multi {
                self.summary.multiallelic_1_2 += 1;
            }
            if is_snp_all {
                self.summary.snps += 1;
            } else if is_sv_all {
                self.summary.sv_ge50bp += 1;
                match svtype_all {
                    "INS" => self.summary.sv_ins += 1,
                    "DEL" => self.summary.sv_del += 1,
                    _ => self.summary.sv_other += 1,
                }
            } else {
                self.summary.small_indels += 1;
                if max_abs_diff >= 5 {
                    self.summary.tr_5_49bp += 1;
                }
            }

            writeln!(
                self.w_all,
                "{}\t{}\t.\t{}\t{}\t60\tPASS\tSVTYPE={};SVLEN={};SOURCE=TAGALIGN_ASM\tGT:GQ:PS\t{}:60:{}",
                chrom, pos1, ref_str, alt_str, svtype_all, signed_len, gt, ps1
            )?;

            // 2. Route small (<50bp) and SV (>=50bp) alleles INDEPENDENTLY per haplotype so a 1bp SNP
            //    sharing an anchor POS with an 860bp DEL NEVER leaks as an SVLEN=0 record into `sv_variants.phased.vcf`!
            let h1_sv = h1_opt.as_ref().map_or(false, |(r, a, _)| allele_is_sv(r, a));
            let h2_sv = h2_opt.as_ref().map_or(false, |(r, a, _)| allele_is_sv(r, a));

            // 2a. Emit to `sv_variants.phased.vcf` (strictly `|SVLEN| >= 50`, biallelic-clean for Truvari!)
            match (
                if h1_sv { h1_opt.as_ref() } else { None },
                if h2_sv { h2_opt.as_ref() } else { None },
            ) {
                (Some((r1, a1, ps)), Some((r2, a2, _))) if r1 == r2 && a1 == a2 => {
                    let (st, sl) = classify_svtype(r1, a1);
                    writeln!(
                        self.w_sv,
                        "{}\t{}\t.\t{}\t{}\t60\tPASS\tSVTYPE={};SVLEN={};SOURCE=TAGALIGN_ASM\tGT:GQ:PS\t1|1:60:{}",
                        chrom, pos1, String::from_utf8_lossy(r1), String::from_utf8_lossy(a1), st, sl, ps
                    )?;
                }
                (sv1, sv2) => {
                    if let Some((r1, a1, ps)) = sv1 {
                        let (st, sl) = classify_svtype(r1, a1);
                        writeln!(
                            self.w_sv,
                            "{}\t{}\t.\t{}\t{}\t60\tPASS\tSVTYPE={};SVLEN={};SOURCE=TAGALIGN_ASM\tGT:GQ:PS\t{}:60:{}",
                            chrom, pos1, String::from_utf8_lossy(r1), String::from_utf8_lossy(a1), st, sl, gt_h1_only, ps
                        )?;
                    }
                    if let Some((r2, a2, ps)) = sv2 {
                        let (st, sl) = classify_svtype(r2, a2);
                        writeln!(
                            self.w_sv,
                            "{}\t{}\t.\t{}\t{}\t60\tPASS\tSVTYPE={};SVLEN={};SOURCE=TAGALIGN_ASM\tGT:GQ:PS\t{}:60:{}",
                            chrom, pos1, String::from_utf8_lossy(r2), String::from_utf8_lossy(a2), st, sl, gt_h2_only, ps
                        )?;
                    }
                }
            }

            // 2b. Emit to `small_variants.phased.vcf` (strictly `|SVLEN| < 50`)
            match (
                if !h1_sv { h1_opt.as_ref() } else { None },
                if !h2_sv { h2_opt.as_ref() } else { None },
            ) {
                (Some((r1, a1, ps)), None) => {
                    let (st, sl) = classify_svtype(r1, a1);
                    writeln!(
                        self.w_small,
                        "{}\t{}\t.\t{}\t{}\t60\tPASS\tSVTYPE={};SVLEN={};SOURCE=TAGALIGN_ASM\tGT:GQ:PS\t{}:60:{}",
                        chrom, pos1, String::from_utf8_lossy(r1), String::from_utf8_lossy(a1), st, sl, gt_h1_only, ps
                    )?;
                }
                (None, Some((r2, a2, ps))) => {
                    let (st, sl) = classify_svtype(r2, a2);
                    writeln!(
                        self.w_small,
                        "{}\t{}\t.\t{}\t{}\t60\tPASS\tSVTYPE={};SVLEN={};SOURCE=TAGALIGN_ASM\tGT:GQ:PS\t{}:60:{}",
                        chrom, pos1, String::from_utf8_lossy(r2), String::from_utf8_lossy(a2), st, sl, gt_h2_only, ps
                    )?;
                }
                (Some((r1, a1, ps)), Some((r2, a2, _))) => {
                    if r1 == r2 && a1 == a2 {
                        let (st, sl) = classify_svtype(r1, a1);
                        writeln!(
                            self.w_small,
                            "{}\t{}\t.\t{}\t{}\t60\tPASS\tSVTYPE={};SVLEN={};SOURCE=TAGALIGN_ASM\tGT:GQ:PS\t1|1:60:{}",
                            chrom, pos1, String::from_utf8_lossy(r1), String::from_utf8_lossy(a1), st, sl, ps
                        )?;
                    } else {
                        let (uni_r, u_a1, u_a2) = if r1.len() >= r2.len() {
                            let extra = &r1[r2.len()..];
                            let mut a2e = a2.clone();
                            a2e.extend_from_slice(extra);
                            (r1.clone(), a1.clone(), a2e)
                        } else {
                            let extra = &r2[r1.len()..];
                            let mut a1e = a1.clone();
                            a1e.extend_from_slice(extra);
                            (r2.clone(), a1e, a2.clone())
                        };
                        let d1 = (u_a1.len() as i32) - (uni_r.len() as i32);
                        let d2 = (u_a2.len() as i32) - (uni_r.len() as i32);
                        let sl = if d1.abs() >= d2.abs() { d1 } else { d2 };
                        let st = if uni_r.len() == 1 && u_a1.len() == 1 && u_a2.len() == 1 {
                            "SNP"
                        } else if sl > 0 {
                            "INS"
                        } else if sl < 0 {
                            "DEL"
                        } else {
                            "COMPLEX"
                        };
                        writeln!(
                            self.w_small,
                            "{}\t{}\t.\t{}\t{},{}\t60\tPASS\tSVTYPE={};SVLEN={};SOURCE=TAGALIGN_ASM\tGT:GQ:PS\t1|2:60:{}",
                            chrom,
                            pos1,
                            String::from_utf8_lossy(&uni_r),
                            String::from_utf8_lossy(&u_a1),
                            String::from_utf8_lossy(&u_a2),
                            st,
                            sl,
                            ps
                        )?;
                    }
                }
                (None, None) => {}
            }
        }
        self.summary.elapsed_secs += t_call.elapsed().as_secs_f64();
        Ok(())
    }

    pub fn finish(mut self) -> io::Result<DiffVcfSummary> {
        self.w_all.flush()?;
        self.w_small.flush()?;
        self.w_sv.flush()?;
        Ok(self.summary)
    }
}

/// Emit joint diploid phased pan-variant VCF (`variants.phased.vcf`), plus split
/// `small_variants.phased.vcf` (`< 50 bp`) and `sv_variants.phased.vcf` (`>= 50 bp`).
#[allow(dead_code)]
pub fn call_variants_from_diploid_assembly(
    hap1: &[DraftContig],
    hap2: &[DraftContig],
    ref_seqs: &HashMap<String, Vec<u8>>,
    sample_name: &str,
    preset: Preset,
    verified_bin_dp: Option<&HashMap<String, Vec<f64>>>,
    out_dir: &Path,
) -> io::Result<DiffVcfSummary> {
    let mut contig_lens: Vec<(String, usize)> =
        ref_seqs.iter().map(|(k, v)| (k.clone(), v.len())).collect();
    contig_lens.sort_by(|a, b| a.0.cmp(&b.0));
    let mut writers = StreamingVcfWriters::create(out_dir, &contig_lens, sample_name)?;
    writers.append_contigs(hap1, hap2, ref_seqs, preset, verified_bin_dp)?;
    writers.finish()
}

/// Configuration for standalone `tagalign diff-asm` (re-emitting 100%-consistent phased pan-variant
/// VCFs directly from polished or neurally-polished `hap1.fa` & `hap2.fa` without re-assembling!).
#[derive(Clone, Debug)]
pub struct DiffAsmConfig {
    pub hap1_fa: PathBuf,
    pub hap2_fa: PathBuf,
    pub ref_fa: PathBuf,
    pub out_dir: PathBuf,
    pub sample_name: String,
    pub preset: Preset,
    pub flagger_bed: Option<PathBuf>,
    pub region_chrom: Option<String>,
}

/// Parse TagAlign diploid assembly FASTA (plain `.fa` or gzipped `.fa.gz`), preserving all rich
/// header metadata (`chrom=... span=start-end hap=HP1|HP2 block=... switches=... mean_dp=...`).
pub fn load_draft_contigs_fasta(path: &Path, default_hap_slot: u8) -> io::Result<Vec<DraftContig>> {
    let f = File::open(path)?;
    let is_gz = path
        .to_str()
        .map(|s| s.ends_with(".gz") || s.ends_with(".bgz"))
        .unwrap_or(false);
    let reader: Box<dyn Read> = if is_gz {
        Box::new(MultiGzDecoder::new(f))
    } else {
        Box::new(f)
    };
    let br = BufReader::with_capacity(1 << 20, reader);
    let mut contigs: Vec<DraftContig> = Vec::new();
    let mut cur: Option<DraftContig> = None;

    for line_res in br.lines() {
        let ln = line_res?;
        let trimmed = ln.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(hdr) = trimmed.strip_prefix('>') {
            if let Some(mut prev) = cur.take() {
                if prev.ref_end == 0 {
                    prev.ref_end = prev.seq.len() as u32;
                }
                contigs.push(prev);
            }
            let mut toks = hdr.split_whitespace();
            let name = toks.next().unwrap_or("contig").to_string();
            let mut chrom = name
                .split("_pb")
                .next()
                .unwrap_or(&name)
                .to_string();
            let mut ref_start: u32 = 0;
            let mut ref_end: u32 = 0;
            let mut hap_slot: u8 = default_hap_slot;
            let mut block_id: usize = contigs.len() + 1;
            let mut n_switches: usize = 0;
            let mut n_seamless_switches: usize = 0;
            let mut mean_depth: f64 = 15.0;

            for kv in toks {
                if let Some(v) = kv.strip_prefix("chrom=") {
                    chrom = v.to_string();
                } else if let Some(v) = kv.strip_prefix("span=") {
                    if let Some((a, b)) = v.split_once('-') {
                        ref_start = a.parse().unwrap_or(0);
                        ref_end = b.parse().unwrap_or(0);
                    }
                } else if let Some(v) = kv.strip_prefix("hap=") {
                    if v.eq_ignore_ascii_case("HP1") || v == "1" {
                        hap_slot = 1;
                    } else if v.eq_ignore_ascii_case("HP2") || v == "2" {
                        hap_slot = 2;
                    }
                } else if let Some(v) = kv.strip_prefix("block=") {
                    block_id = v.parse().unwrap_or(block_id);
                } else if let Some(v) = kv.strip_prefix("switches=") {
                    n_switches = v.parse().unwrap_or(0);
                } else if let Some(v) = kv.strip_prefix("seamless=") {
                    n_seamless_switches = v.parse().unwrap_or(0);
                } else if let Some(v) = kv.strip_prefix("mean_dp=") {
                    mean_depth = v.parse().unwrap_or(15.0);
                }
            }
            cur = Some(DraftContig {
                name,
                chrom,
                hap_slot,
                block_id,
                ref_start,
                ref_end,
                n_switches,
                n_seamless_switches,
                mean_depth,
                seq: Vec::with_capacity(65_536),
            });
        } else if let Some(ref mut c) = cur {
            c.seq
                .extend(trimmed.bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    if let Some(mut prev) = cur.take() {
        if prev.ref_end == 0 {
            prev.ref_end = prev.seq.len() as u32;
        }
        contigs.push(prev);
    }
    Ok(contigs)
}

/// Load per-5kb-bin post-polish verified empirical read depth from `flagger_inloop.bed` so
/// standalone `tagalign diff-asm` enforces the exact same `>= 2.0x` anti-hallucination gate!
pub fn load_flagger_verified_dp(path: &Path) -> io::Result<HashMap<String, Vec<f64>>> {
    let br = BufReader::new(File::open(path)?);
    let mut map: HashMap<String, Vec<f64>> = HashMap::new();
    for line_res in br.lines() {
        let ln = line_res?;
        let t = ln.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let mut cols = t.split('\t');
        let Some(cname) = cols.next() else { continue };
        let Some(start_s) = cols.next() else { continue };
        let Some(_end_s) = cols.next() else { continue };
        let Some(_hap_s) = cols.next() else { continue };
        let Some(_cls_s) = cols.next() else { continue };
        let Some(dp_s) = cols.next() else { continue };
        let start: usize = start_s.parse().unwrap_or(0);
        let dp: f64 = dp_s.parse().unwrap_or(0.0);
        let bin_idx = start / 5000;
        let v = map.entry(cname.to_string()).or_default();
        if v.len() <= bin_idx {
            v.resize(bin_idx + 1, 0.0);
        }
        v[bin_idx] = dp;
    }
    Ok(map)
}

/// Standalone `tagalign diff-asm`: emit 100%-consistent phased pan-variant VCFs directly from
/// polished (or neurally-polished) diploid FASTAs `(hap1.fa, hap2.fa)` against `ref.fa`!
pub fn run_diff_asm(cfg: &DiffAsmConfig) -> io::Result<DiffVcfSummary> {
    let t0 = Instant::now();
    fs::create_dir_all(&cfg.out_dir)?;

    let mut hap1 = load_draft_contigs_fasta(&cfg.hap1_fa, 1)?;
    let mut hap2 = load_draft_contigs_fasta(&cfg.hap2_fa, 2)?;
    if let Some(ref only_c) = cfg.region_chrom {
        hap1.retain(|c| &c.chrom == only_c);
        hap2.retain(|c| &c.chrom == only_c);
    }
    let ref_seqs = load_fasta(&cfg.ref_fa, cfg.region_chrom.as_deref())?;
    let verified_dp = if let Some(ref fb) = cfg.flagger_bed {
        Some(load_flagger_verified_dp(fb)?)
    } else {
        None
    };

    let mut contig_lens: Vec<(String, usize)> =
        ref_seqs.iter().map(|(k, v)| (k.clone(), v.len())).collect();
    contig_lens.sort_by(|a, b| a.0.cmp(&b.0));

    // Group contigs by chromosome so multi-chrom WGS diffs stream cleanly in sorted contig order
    let mut h1_by_chr: BTreeMap<String, Vec<DraftContig>> = BTreeMap::new();
    let mut h2_by_chr: BTreeMap<String, Vec<DraftContig>> = BTreeMap::new();
    for c in hap1 {
        h1_by_chr.entry(c.chrom.clone()).or_default().push(c);
    }
    for c in hap2 {
        h2_by_chr.entry(c.chrom.clone()).or_default().push(c);
    }

    let mut writers = StreamingVcfWriters::create(&cfg.out_dir, &contig_lens, &cfg.sample_name)?;
    let empty: Vec<DraftContig> = Vec::new();
    for (chrom, _) in &contig_lens {
        let c1 = h1_by_chr.get(chrom).unwrap_or(&empty);
        let c2 = h2_by_chr.get(chrom).unwrap_or(&empty);
        if c1.is_empty() && c2.is_empty() {
            continue;
        }
        writers.append_contigs(c1, c2, &ref_seqs, cfg.preset, verified_dp.as_ref())?;
    }
    let dsum = writers.finish()?;
    let wall_s = t0.elapsed().as_secs_f64();

    let summary_json = format!(
        "{{\n\
  \"module\": \"tagalign_diff_asm\",\n\
  \"sample\": \"{}\",\n\
  \"preset\": \"{}\",\n\
  \"wall_secs\": {:.3},\n\
  \"diff_secs\": {:.3},\n\
  \"total_records\": {},\n\
  \"snps\": {},\n\
  \"small_indels_1_49bp\": {},\n\
  \"tr_5_49bp\": {},\n\
  \"sv_ge50bp\": {},\n\
  \"sv_ins\": {},\n\
  \"sv_del\": {},\n\
  \"sv_other\": {},\n\
  \"multiallelic_1_2\": {}\n\
}}\n",
        cfg.sample_name,
        cfg.preset.as_str(),
        wall_s,
        dsum.elapsed_secs,
        dsum.total_records,
        dsum.snps,
        dsum.small_indels,
        dsum.tr_5_49bp,
        dsum.sv_ge50bp,
        dsum.sv_ins,
        dsum.sv_del,
        dsum.sv_other,
        dsum.multiallelic_1_2,
    );
    fs::write(cfg.out_dir.join("diff_asm_summary.json"), &summary_json)?;
    eprintln!(
        "[tagalign diff-asm] Done in {:.2}s (diff={:.2}s) | total={} | SNPs={} | indels_1_49={} (TR_5_49={}) | SVs>=50bp={} (INS={} DEL={} OTH={}) | multiallelic_1|2={}",
        wall_s,
        dsum.elapsed_secs,
        dsum.total_records,
        dsum.snps,
        dsum.small_indels,
        dsum.tr_5_49bp,
        dsum.sv_ge50bp,
        dsum.sv_ins,
        dsum.sv_del,
        dsum.sv_other,
        dsum.multiallelic_1_2,
    );
    Ok(dsum)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_diff_vcf_joint_diploid_phased_snps_svs_and_compound_het() {
        let mut rng: u64 = 0xfeed_face_cafe_beef;
        let bases = [b'A', b'C', b'G', b'T'];
        let mut gen_bytes = |n: usize| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    rng = rng
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    bases[((rng >> 33) & 3) as usize]
                })
                .collect()
        };
        let ref_seq = gen_bytes(8000);
        let ins120 = gen_bytes(120);

        // HP1: hom SNP @1000, het SNP @2000, het +120bp INS @4000, compound-het +15bp INS @6000
        let mut hp1_seq = ref_seq.clone();
        hp1_seq[1000] = if hp1_seq[1000] == b'A' { b'G' } else { b'A' };
        hp1_seq[2000] = if hp1_seq[2000] == b'C' { b'T' } else { b'C' };
        let mut hp1_final = Vec::new();
        hp1_final.extend_from_slice(&hp1_seq[..4000]);
        hp1_final.extend_from_slice(&ins120);
        hp1_final.extend_from_slice(&hp1_seq[4000..6000]);
        hp1_final.extend_from_slice(b"ACGTTGCAAATTGGC"); // +15bp INS on HP1 @6000
        hp1_final.extend_from_slice(&hp1_seq[6000..]);

        // HP2: same hom SNP @1000, het -80bp DEL @3000..3080, compound-het +9bp INS @6000
        let mut hp2_seq = ref_seq.clone();
        hp2_seq[1000] = hp1_seq[1000];
        let mut hp2_final = Vec::new();
        hp2_final.extend_from_slice(&hp2_seq[..3000]);
        hp2_final.extend_from_slice(&hp2_seq[3080..6000]);
        hp2_final.extend_from_slice(b"GGCCAATTG"); // +9bp INS on HP2 @6000
        hp2_final.extend_from_slice(&hp2_seq[6000..]);

        let hap1 = vec![DraftContig {
            name: "chrT_pb0001_s01_hp1".to_string(),
            chrom: "chrT".to_string(),
            hap_slot: 1,
            block_id: 1,
            ref_start: 0,
            ref_end: 8000,
            n_switches: 0,
            n_seamless_switches: 0,
            mean_depth: 15.0,
            seq: hp1_final,
        }];
        let hap2 = vec![DraftContig {
            name: "chrT_pb0001_s01_hp2".to_string(),
            chrom: "chrT".to_string(),
            hap_slot: 2,
            block_id: 1,
            ref_start: 0,
            ref_end: 8000,
            n_switches: 0,
            n_seamless_switches: 0,
            mean_depth: 15.0,
            seq: hp2_final,
        }];

        let mut rmap = HashMap::new();
        rmap.insert("chrT".to_string(), ref_seq.clone());
        let tmp = std::env::temp_dir().join(format!("tagalign_diffvcf_{}", std::process::id()));
        std::fs::create_dir_all(&tmp).unwrap();

        let sum = call_variants_from_diploid_assembly(
            &hap1,
            &hap2,
            &rmap,
            "HG002",
            Preset::Hifi,
            None,
            &tmp,
        )
        .unwrap();
        let vcf = std::fs::read_to_string(tmp.join("variants.phased.vcf")).unwrap();

        // Also test standalone `run_diff_asm` round-trip (.fa + flagger_inloop.bed -> 0-byte identical VCF!)
        let fa_dir = tmp.join("rt");
        std::fs::create_dir_all(&fa_dir).unwrap();
        let h1_p = fa_dir.join("hap1.fa");
        let h2_p = fa_dir.join("hap2.fa");
        let ref_p = fa_dir.join("ref.fa");
        let fl_p = fa_dir.join("flagger_inloop.bed");
        fs::write(
            &h1_p,
            format!(
                ">{} chrom=chrT span=0-8000 hap=HP1 block=1 len={} switches=0 seamless=0 mean_dp=15.0\n{}\n",
                hap1[0].name,
                hap1[0].seq.len(),
                String::from_utf8_lossy(&hap1[0].seq)
            ),
        )
        .unwrap();
        fs::write(
            &h2_p,
            format!(
                ">{} chrom=chrT span=0-8000 hap=HP2 block=1 len={} switches=0 seamless=0 mean_dp=15.0\n{}\n",
                hap2[0].name,
                hap2[0].seq.len(),
                String::from_utf8_lossy(&hap2[0].seq)
            ),
        )
        .unwrap();
        fs::write(&ref_p, format!(">chrT\n{}\n", String::from_utf8_lossy(&ref_seq))).unwrap();
        fs::write(
            &fl_p,
            "#contig\tstart\tend\thap\tclass\tmean_dp\tdepth_ratio\tclip_reads\thet_psvs\tmean_edit_rate\n\
             chrT_pb0001_s01_hp1\t0\t5000\tHP1\tHAPLOID_CLEAN\t15.00\t1.000\t0\t0\t0.00100\n\
             chrT_pb0001_s01_hp1\t5000\t8135\tHP1\tHAPLOID_CLEAN\t15.00\t1.000\t0\t0\t0.00100\n\
             chrT_pb0001_s01_hp2\t0\t5000\tHP2\tHAPLOID_CLEAN\t15.00\t1.000\t0\t0\t0.00100\n\
             chrT_pb0001_s01_hp2\t5000\t7929\tHP2\tHAPLOID_CLEAN\t15.00\t1.000\t0\t0\t0.00100\n",
        )
        .unwrap();
        let out_rt = fa_dir.join("out");
        let rt_sum = run_diff_asm(&DiffAsmConfig {
            hap1_fa: h1_p,
            hap2_fa: h2_p,
            ref_fa: ref_p,
            out_dir: out_rt.clone(),
            sample_name: "HG002".to_string(),
            preset: Preset::Hifi,
            flagger_bed: Some(fl_p),
            region_chrom: None,
        })
        .unwrap();
        let vcf_rt = std::fs::read_to_string(out_rt.join("variants.phased.vcf")).unwrap();
        let _ = std::fs::remove_dir_all(&tmp);

        assert_eq!(vcf_rt, vcf, "standalone diff-asm must have 0-byte parity with in-loop assemble VCF!");
        assert_eq!(rt_sum.total_records, sum.total_records);
        assert_eq!(sum.snps, 2, "expected 2 SNPs (1 hom + 1 het): {}", vcf);
        assert_eq!(sum.sv_ge50bp, 2, "expected 2 SVs (+120 INS & -80 DEL): {}", vcf);
        assert_eq!(sum.sv_ins, 1);
        assert_eq!(sum.sv_del, 1);
        assert_eq!(sum.multiallelic_1_2, 1, "expected 1 compound-het 1|2 TR @6000: {}", vcf);
        assert!(vcf.contains("\t1|1:60:1\n"), "missing phased 1|1 hom SNP");
        assert!(vcf.contains("\t1|0:60:1\n"), "missing phased 1|0 het variant");
        assert!(vcf.contains("\t0|1:60:1\n"), "missing phased 0|1 het variant");
        assert!(vcf.contains("\t1|2:60:1\n"), "missing phased 1|2 compound-het TR");
    }

    #[test]
    fn test_single_haplotig_coverage_emits_missing_opposite_allele() {
        // Ref = 9000 bp:
        // - HP1 covers [3000..9000): SNP @4000 (covered by HP2 -> 1|0), SNP @7000 (HP2 uncovered -> 1|.), +120bp INS @8000 (HP2 uncovered -> 1|.)
        // - HP2 covers [0..6000):    SNP @1000 (HP1 uncovered -> .|1), SNP @5000 (covered by HP1 -> 0|1)
        let make_dna = |n: usize, mut s: u64| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[((s >> 33) & 3) as usize]
                })
                .collect()
        };
        let ref_seq = make_dna(9000, 0xCAFE_1234);
        let flip = |b: u8| if b == b'A' { b'G' } else { b'A' };
        let ins120 = make_dna(120, 0xBEEF_4321);

        let mut hp1_raw = ref_seq[3000..9000].to_vec();
        hp1_raw[1000] = flip(hp1_raw[1000]); // ref pos 4000
        hp1_raw[4000] = flip(hp1_raw[4000]); // ref pos 7000
        let mut hp1_seq = Vec::new();
        hp1_seq.extend_from_slice(&hp1_raw[..5000]); // up to ref pos 8000
        hp1_seq.extend_from_slice(&ins120);
        hp1_seq.extend_from_slice(&hp1_raw[5000..]);

        let mut hp2_seq = ref_seq[0..6000].to_vec();
        hp2_seq[1000] = flip(hp2_seq[1000]); // ref pos 1000
        hp2_seq[5000] = flip(hp2_seq[5000]); // ref pos 5000

        let hap1 = vec![DraftContig {
            name: "chrT_pb1_hp1".to_string(),
            chrom: "chrT".to_string(),
            hap_slot: 1,
            block_id: 1,
            ref_start: 3000,
            ref_end: 9000,
            n_switches: 0,
            n_seamless_switches: 0,
            mean_depth: 15.0,
            seq: hp1_seq,
        }];
        let hap2 = vec![DraftContig {
            name: "chrT_pb1_hp2".to_string(),
            chrom: "chrT".to_string(),
            hap_slot: 2,
            block_id: 1,
            ref_start: 0,
            ref_end: 6000,
            n_switches: 0,
            n_seamless_switches: 0,
            mean_depth: 15.0,
            seq: hp2_seq,
        }];

        let mut rmap = HashMap::new();
        rmap.insert("chrT".to_string(), ref_seq);
        let tmp = std::env::temp_dir().join(format!("tagalign_diffvcf_1dot_{}", std::process::id()));
        std::fs::create_dir_all(&tmp).unwrap();

        call_variants_from_diploid_assembly(&hap1, &hap2, &rmap, "HG002", Preset::Hifi, None, &tmp)
            .unwrap();
        let v_all = std::fs::read_to_string(tmp.join("variants.phased.vcf")).unwrap();
        let v_sm = std::fs::read_to_string(tmp.join("small_variants.phased.vcf")).unwrap();
        let v_sv = std::fs::read_to_string(tmp.join("sv_variants.phased.vcf")).unwrap();
        let _ = std::fs::remove_dir_all(&tmp);

        let gt_at = |vcf: &str, pos1: u32| -> Option<String> {
            for ln in vcf.lines() {
                if ln.starts_with('#') {
                    continue;
                }
                let cols: Vec<&str> = ln.split('\t').collect();
                if cols.len() >= 10 && cols[1].parse::<u32>().ok() == Some(pos1) {
                    return Some(cols[9].split(':').next().unwrap_or("").to_string());
                }
            }
            None
        };
        assert_eq!(gt_at(&v_all, 1001).as_deref(), Some(".|1"), "HP2-only SNP @1000 must be .|1");
        assert_eq!(gt_at(&v_all, 4001).as_deref(), Some("1|0"), "diploid-covered HP1 SNP @4000 must be 1|0");
        assert_eq!(gt_at(&v_all, 5001).as_deref(), Some("0|1"), "diploid-covered HP2 SNP @5000 must be 0|1");
        assert_eq!(gt_at(&v_all, 7001).as_deref(), Some("1|."), "HP1-only SNP @7000 must be 1|.");
        assert_eq!(gt_at(&v_sm, 1001).as_deref(), Some(".|1"), "small_variants must match .|1");
        assert_eq!(gt_at(&v_sm, 7001).as_deref(), Some("1|."), "small_variants must match 1|.");
        assert!(v_sv.contains("\t1|.:60:"), "HP1-only +120bp INS @8000 must emit 1|. in sv_variants.phased.vcf: {}", v_sv);
    }
}
