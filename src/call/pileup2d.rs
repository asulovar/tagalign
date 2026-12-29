//! Wave 6A — Targeted Pure-Rust 2D Read-Stack Tensor Extractor (`tagalign pileup2d`).
//!
//! Extracts compact, memory-mappable `(N_sites, MAX_READS=40, WIN=65, CH=12)` `int8` read-stack
//! images ONLY at the ~8% hard candidate loci (indels, homopolymers >= 6 bp, segmental
//! duplications, or low-confidence/ambiguous 1D calls) routed from fast `TagPolisher1D v3.2`.
//!
//! Every row is one real aligned read spanning the candidate locus, balanced across `HP1`/`HP2`
//! (never truncating `HP2` on high-coverage 50x-100x genomes!) and sorted deterministically by
//! `(HP [1, 2, 0], alt_at_center desc, hn_per_kb asc, -MAPQ, strand)` so 2D convolutions directly
//! observe per-read bases, base qualities, left-shifted indel lengths, strand, haplotype phase,
//! AND TagAlign's native pangenome alignment tags (`ph:Z:`, `hn:i:`, `NM - hn`).

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use rayon::prelude::*;

use crate::bam::{
    for_each_region_window, load_fasta, region_is_seekable, stream_alignments, BamRecord,
    ContigMeta, RegionFilter, REGION_PAD,
};
use crate::call::pileup::{
    base_to_idx, keep_train_read, left_shift_del_anchor, left_shift_ins_anchor,
    phase_reads_in_span,
};
use crate::seed::Preset;

pub const PILEUP2D_MAX_READS: usize = 40;
pub const PILEUP2D_WIN: usize = 65;
pub const PILEUP2D_CH: usize = 12;
pub const PILEUP2D_SCALE: f32 = 100.0;

pub const PILEUP2D_CHANNELS: [&str; PILEUP2D_CH] = [
    "read_base",
    "ref_base",
    "is_alt_or_indel",
    "base_qual",
    "mapq",
    "strand",
    "ins_len_signed",
    "del_len_signed",
    "read_hp",
    "is_alt_hap",
    "hn_per_kb",
    "hap_adv_per_kb",
];

/// Configuration for `tagalign pileup2d`.
#[derive(Clone, Debug)]
pub struct Pileup2dConfig {
    pub bam_path: PathBuf,
    pub ref_path: PathBuf,
    /// TSV of selected hard candidate sites (`chrom\tpos1\tref\talt1\talt2\t...`, e.g. from `pileup`).
    pub sites_tsv: PathBuf,
    pub out_prefix: PathBuf,
    pub preset: Preset,
    pub region: Option<RegionFilter>,
    pub window: usize,
    pub max_reads: usize,
    pub min_mapq: u8,
    pub max_indel_len: u32,
    /// Training-ONLY deterministic read retention fraction (strictly rejected unless sites carry labels >= 0).
    pub train_read_frac: f32,
    pub train_seed: u64,
    pub threads: usize,
}

impl Pileup2dConfig {
    pub fn for_preset(preset: Preset) -> Self {
        Self {
            bam_path: PathBuf::new(),
            ref_path: PathBuf::new(),
            sites_tsv: PathBuf::new(),
            out_prefix: PathBuf::new(),
            preset,
            region: None,
            window: PILEUP2D_WIN,
            max_reads: PILEUP2D_MAX_READS,
            min_mapq: 1,
            max_indel_len: 49,
            train_read_frac: 1.0,
            train_seed: 42,
            threads: 0,
        }
    }
}

/// Summary statistics returned by `run_pileup2d`.
#[derive(Clone, Debug, Default)]
pub struct Pileup2dStats {
    pub sites_requested: u64,
    pub sites_written: u64,
    pub total_read_rows_filled: u64,
    pub elapsed_secs: f64,
}

#[derive(Clone, Debug)]
struct TargetSite {
    pos0: u32,
    kind_code: u8,
    in_bed: u8,
    label: i32,
    raw_line: String,
}

#[inline]
fn q_i8(v: f32) -> i8 {
    (v * PILEUP2D_SCALE).round().clamp(-100.0, 100.0) as i8
}

#[inline]
fn base_code_i8(b: u8) -> i8 {
    match b {
        b'A' | b'a' => 20,
        b'C' | b'c' => 40,
        b'G' | b'g' => 60,
        b'T' | b't' => 80,
        _ => -20,
    }
}

#[inline]
fn qname_hash(qname: &str, salt: u64) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325 ^ salt;
    for b in qname.as_bytes() {
        h ^= *b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h ^= h >> 33;
    h = h.wrapping_mul(0xff51afd7ed558ccd);
    h ^ (h >> 33)
}

fn parse_target_site(line: String) -> Option<TargetSite> {
    let cols: Vec<&str> = line.split('\t').collect();
    let pos1 = cols.get(1)?.parse::<u32>().ok()?;
    let kind_code = match cols.get(8).copied().unwrap_or("SNP") {
        "INS" => 2,
        "DEL" => 3,
        "MULTI" => 4,
        _ => 1,
    };
    let in_bed = cols.get(13).and_then(|s| s.parse::<u8>().ok()).unwrap_or(1);
    let label = cols.get(14).and_then(|s| s.parse::<i32>().ok()).unwrap_or(-1);
    Some(TargetSite {
        pos0: pos1.saturating_sub(1),
        kind_code,
        in_bed,
        label,
        raw_line: line,
    })
}

fn load_target_sites(
    path: &Path,
    region: Option<&RegionFilter>,
) -> io::Result<(String, HashMap<String, Vec<TargetSite>>, bool)> {
    let f = File::open(path)?;
    let reader = BufReader::with_capacity(1 << 20, f);
    let mut header = String::from(
        "chrom\tpos1\tref\talt1\talt2\tdp\talt1_cnt\talt2_cnt\tkind\tmean_mapq\talt_hap_frac\talt_hn_kb\talt_hap_adv_kb\tin_bed\tlabel",
    );
    let mut by_chrom: HashMap<String, Vec<TargetSite>> = HashMap::new();
    let mut has_any_label = false;

    for (line_idx, line_res) in reader.lines().enumerate() {
        let line = line_res?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if line_idx == 0 {
            let first = line.split('\t').next().unwrap_or("");
            if first == "chrom" || first.eq_ignore_ascii_case("chr") {
                header = line;
                continue;
            }
        }
        let chrom = line.split('\t').next().unwrap_or("").to_string();
        let Some(site) = parse_target_site(line) else {
            continue;
        };
        if let Some(reg) = region {
            if chrom != reg.chrom || site.pos0 < reg.start || site.pos0 >= reg.end {
                continue;
            }
        }
        has_any_label |= site.label >= 0;
        by_chrom.entry(chrom).or_default().push(site);
    }
    for sites in by_chrom.values_mut() {
        sites.sort_unstable_by_key(|s| s.pos0);
    }
    Ok((header, by_chrom, has_any_label))
}

/// Select up to `max_reads` reads spanning `pos0` with strict diploid HP1/HP2 balance
/// (never truncating HP2 on high-coverage genomes) and deterministic ordering.
fn select_balanced_reads(
    pos0: u32,
    records: &[&BamRecord],
    read_hp: &[u8],
    max_reads: usize,
) -> Vec<(usize, u8)> {
    let mut hp1: Vec<(u64, usize)> = Vec::new();
    let mut hp2: Vec<(u64, usize)> = Vec::new();
    let mut hp0: Vec<(u64, usize)> = Vec::new();
    let salt = (pos0 as u64).wrapping_mul(0x9e3779b97f4a7c15);

    for (ri, rec) in records.iter().enumerate() {
        if rec.is_supplementary() || rec.is_secondary() || rec.is_unmapped() {
            continue;
        }
        if rec.pos > pos0 || rec.ref_end <= pos0 {
            continue;
        }
        let hp = read_hp.get(ri).copied().unwrap_or(0);
        let h = qname_hash(&rec.qname, salt);
        match hp {
            1 => hp1.push((h, ri)),
            2 => hp2.push((h, ri)),
            _ => hp0.push((h, ri)),
        }
    }

    let total = hp1.len() + hp2.len() + hp0.len();
    if total <= max_reads {
        let mut out = Vec::with_capacity(total);
        for (_, ri) in hp1 {
            out.push((ri, 1));
        }
        for (_, ri) in hp2 {
            out.push((ri, 2));
        }
        for (_, ri) in hp0 {
            out.push((ri, 0));
        }
        return out;
    }

    hp1.sort_unstable_by_key(|&(h, _)| h);
    hp2.sort_unstable_by_key(|&(h, _)| h);
    hp0.sort_unstable_by_key(|&(h, _)| h);

    // Balanced diploid allocation: give HP1 and HP2 equal half-quotas first, then fill leftover slots.
    let half = max_reads / 2;
    let mut take1 = hp1.len().min(half);
    let mut take2 = hp2.len().min(half);
    let mut rem = max_reads.saturating_sub(take1 + take2);

    if rem > 0 {
        let add1 = (hp1.len() - take1).min(rem);
        take1 += add1;
        rem -= add1;
    }
    if rem > 0 {
        let add2 = (hp2.len() - take2).min(rem);
        take2 += add2;
        rem -= add2;
    }
    let take0 = hp0.len().min(rem);

    let mut out = Vec::with_capacity(take1 + take2 + take0);
    for &(_, ri) in &hp1[..take1] {
        out.push((ri, 1));
    }
    for &(_, ri) in &hp2[..take2] {
        out.push((ri, 2));
    }
    for &(_, ri) in &hp0[..take0] {
        out.push((ri, 0));
    }
    out
}

/// Build one `(max_reads, win, 12)` `int8` 2D read-stack tensor centered at `pos0`.
/// Returns `(flat_tensor, n_rows_filled)`.
pub(crate) fn build_site_2d_tensor(
    pos0: u32,
    records: &[&BamRecord],
    read_hp: &[u8],
    ref_seq: &[u8],
    win: usize,
    max_reads: usize,
    max_indel_len: u32,
) -> (Vec<i8>, usize) {
    let half = (win / 2) as u32;
    let win_start_i = pos0 as i64 - half as i64;
    let win_end_i = win_start_i + win as i64;
    let selected = select_balanced_reads(pos0, records, read_hp, max_reads);
    if selected.is_empty() {
        return (vec![0i8; max_reads * win * PILEUP2D_CH], 0);
    }

    // Precompute reference base codes for [0..win)
    let mut ref_codes = vec![0i8; win];
    let mut ref_bases = vec![b'N'; win];
    for w in 0..win {
        let rp = win_start_i + w as i64;
        if rp >= 0 && (rp as usize) < ref_seq.len() {
            let rb = ref_seq[rp as usize].to_ascii_uppercase();
            ref_bases[w] = rb;
            ref_codes[w] = base_code_i8(rb);
        }
    }

    // Build per-read row buffer + sorting key so rows can be sorted cleanly by (HP, alt_at_center, hn, MAPQ, strand)
    struct BuiltRow {
        hp_rank: u8,
        alt_center: u8,
        hn_x100: u32,
        mapq: u8,
        is_rev: bool,
        qhash: u64,
        cells: Vec<i8>,
    }

    let center_w = half as usize;
    let mut rows: Vec<BuiltRow> = Vec::with_capacity(selected.len());

    for (ri, hp) in selected {
        let rec = records[ri];
        let mut cells = vec![0i8; win * PILEUP2D_CH];
        let mapq_i8 = q_i8((rec.mapq as f32 / 60.0).min(1.0));
        let strand_i8: i8 = if rec.is_rev() { -100 } else { 100 };
        let hp_i8: i8 = match hp {
            1 => 100,
            2 => -100,
            _ => 0,
        };
        let alt_hap_i8: i8 = if rec.is_alt_haplotype() { 100 } else { 0 };
        let rlen_kb = (rec.seq.len().max(100) as f32) / 1000.0;
        let hn_rate = rec
            .hn_tag
            .map(|hn| (hn.max(0) as f32) / rlen_kb)
            .unwrap_or(0.0);
        let hn_i8 = q_i8((hn_rate / 10.0).min(1.0));
        let hap_adv_i8 = match (rec.nm_tag, rec.hn_tag) {
            (Some(nm), Some(hn)) => q_i8((((nm - hn) as f32 / rlen_kb) / 5.0).clamp(-1.0, 1.0)),
            _ => 0,
        };
        let has_qual = rec.qual.len() == rec.seq.len();

        // Initialize every column in this active row with ref_base + pad sentinel (-100) on Ch2
        for w in 0..win {
            let off = w * PILEUP2D_CH;
            cells[off + 1] = ref_codes[w];
            cells[off + 2] = -100;
            cells[off + 4] = mapq_i8;
            cells[off + 5] = strand_i8;
            cells[off + 8] = hp_i8;
            cells[off + 9] = alt_hap_i8;
            cells[off + 10] = hn_i8;
            cells[off + 11] = hap_adv_i8;
        }

        let mut alt_center = 0u8;
        let mut rpos = rec.pos;
        let mut qpos = 0usize;
        let w_lo = win_start_i.max(0) as u32;
        let w_hi = win_end_i.max(0) as u32;

        for &(op, len) in &rec.cigar {
            match op {
                b'M' | b'=' | b'X' => {
                    let op_end = rpos.saturating_add(len);
                    if op_end > w_lo && rpos < w_hi {
                        let lo = rpos.max(w_lo);
                        let hi = op_end.min(w_hi);
                        let q_off = qpos + (lo - rpos) as usize;
                        for k in 0..(hi - lo) as usize {
                            let rp = lo as usize + k;
                            let qp = q_off + k;
                            if qp >= rec.seq.len() || rp >= ref_seq.len() {
                                break;
                            }
                            let w = (rp as i64 - win_start_i) as usize;
                            let off = w * PILEUP2D_CH;
                            let qb = rec.seq[qp].to_ascii_uppercase();
                            let rb = ref_bases[w];
                            cells[off] = base_code_i8(qb);
                            let is_mm = base_to_idx(qb).is_some() && qb != rb;
                            if is_mm {
                                cells[off + 2] = 100;
                                if w == center_w {
                                    alt_center = alt_center.max(1);
                                }
                            } else if cells[off + 2] < 0 {
                                cells[off + 2] = 0;
                            }
                            let bq = if has_qual { rec.qual[qp] } else { 30 };
                            cells[off + 3] = q_i8((bq as f32 / 60.0).min(1.0));
                        }
                    }
                    rpos = op_end;
                    qpos += len as usize;
                }
                b'I' => {
                    if len <= max_indel_len && rpos > 0 && rpos <= w_hi.saturating_add(64) {
                        let end_q = (qpos + len as usize).min(rec.seq.len());
                        if end_q > qpos {
                            let (anchor, _) =
                                left_shift_ins_anchor(rpos, &rec.seq[qpos..end_q], ref_seq, 0);
                            let ai = anchor as i64;
                            if ai >= win_start_i && ai < win_end_i {
                                let w = (ai - win_start_i) as usize;
                                let off = w * PILEUP2D_CH;
                                let enc = q_i8(((1.0 + len as f32).ln() / 4.0).min(1.0));
                                cells[off + 2] = 100;
                                if enc > cells[off + 6] {
                                    cells[off + 6] = enc;
                                }
                                if w == center_w {
                                    alt_center = 2;
                                }
                            }
                        }
                    }
                    qpos += len as usize;
                }
                b'D' => {
                    let op_end = rpos.saturating_add(len);
                    if len <= max_indel_len && rpos > 0 && rpos <= w_hi.saturating_add(64) {
                        let anchor = left_shift_del_anchor(rpos, len, ref_seq, 0);
                        let ai = anchor as i64;
                        if ai >= win_start_i && ai < win_end_i {
                            let w = (ai - win_start_i) as usize;
                            let off = w * PILEUP2D_CH;
                            let enc = -q_i8(((1.0 + len as f32).ln() / 4.0).min(1.0));
                            cells[off + 2] = 100;
                            if enc < cells[off + 7] {
                                cells[off + 7] = enc;
                            }
                            if w == center_w {
                                alt_center = 2;
                            }
                        }
                    }
                    if op_end > w_lo && rpos < w_hi {
                        let lo = rpos.max(w_lo);
                        let hi = op_end.min(w_hi);
                        for rp in lo..hi {
                            let w = (rp as i64 - win_start_i) as usize;
                            let off = w * PILEUP2D_CH;
                            cells[off] = 100; // DEL sentinel
                            cells[off + 2] = 100;
                            if cells[off + 7] == 0 {
                                cells[off + 7] = -50;
                            }
                        }
                    }
                    rpos = op_end;
                }
                b'N' => rpos = rpos.saturating_add(len),
                b'S' => qpos += len as usize,
                _ => {}
            }
        }

        let hp_rank = match hp {
            1 => 0,
            2 => 1,
            _ => 2,
        };
        rows.push(BuiltRow {
            hp_rank,
            alt_center,
            hn_x100: (hn_rate * 100.0).min(1_000_000.0) as u32,
            mapq: rec.mapq,
            is_rev: rec.is_rev(),
            qhash: qname_hash(&rec.qname, 0x123456789abcdef0),
            cells,
        });
    }

    rows.sort_unstable_by(|a, b| {
        a.hp_rank
            .cmp(&b.hp_rank)
            .then_with(|| b.alt_center.cmp(&a.alt_center))
            .then_with(|| a.hn_x100.cmp(&b.hn_x100))
            .then_with(|| b.mapq.cmp(&a.mapq))
            .then_with(|| a.is_rev.cmp(&b.is_rev))
            .then_with(|| a.qhash.cmp(&b.qhash))
    });

    let n_filled = rows.len().min(max_reads);
    let mut tensor = vec![0i8; max_reads * win * PILEUP2D_CH];
    let row_stride = win * PILEUP2D_CH;
    for (r_idx, row) in rows.into_iter().take(n_filled).enumerate() {
        tensor[r_idx * row_stride..(r_idx + 1) * row_stride].copy_from_slice(&row.cells);
    }
    (tensor, n_filled)
}

const STREAM_WIN: u32 = 4_000_000;
const SUB_CHUNK: u32 = 250_000;
/// Reads this far outside a chunk still help to phase it.
const PHASE_PAD: u32 = 10_000;

type WindowSites<'a> = Vec<Vec<(&'a TargetSite, Vec<i8>, usize)>>;

/// Pure, parallel half of a window: one tensor per target site in `[w_start, w_end)`.
#[allow(clippy::too_many_arguments)]
fn window_sites<'a>(
    cfg: &Pileup2dConfig,
    refs: &HashMap<String, Vec<u8>>,
    sites_by_chrom: &'a HashMap<String, Vec<TargetSite>>,
    tid: i32,
    w_start: u32,
    w_end: u32,
    recs: &[BamRecord],
    contigs: &[ContigMeta],
) -> WindowSites<'a> {
    if w_end <= w_start || recs.is_empty() {
        return Vec::new();
    }
    let Some(cm) = contigs.get(tid as usize) else {
        return Vec::new();
    };
    let Some(chrom_sites) = sites_by_chrom.get(&cm.name) else {
        return Vec::new();
    };
    let Some(ref_seq) = refs.get(&cm.name) else {
        return Vec::new();
    };
    let lo_idx = chrom_sites.partition_point(|s| s.pos0 < w_start);
    let hi_idx = chrom_sites.partition_point(|s| s.pos0 < w_end);
    if lo_idx >= hi_idx {
        return Vec::new();
    }
    let win_sites = &chrom_sites[lo_idx..hi_idx];

    // Group active target sites into 250 kb sub-chunks so we ONLY phase & extract chunks with hard sites!
    let mut chunks: Vec<(u32, u32, &[TargetSite])> = Vec::new();
    let mut si = 0usize;
    while si < win_sites.len() {
        let cs = (win_sites[si].pos0 / SUB_CHUNK) * SUB_CHUNK;
        let ce = cs.saturating_add(SUB_CHUNK).min(w_end);
        let mut sj = si + 1;
        while sj < win_sites.len() && win_sites[sj].pos0 < ce {
            sj += 1;
        }
        chunks.push((cs, ce, &win_sites[si..sj]));
        si = sj;
    }

    let rec_refs: Vec<&BamRecord> = recs.iter().collect();
    chunks
        .into_par_iter()
        .map(|(cs, ce, slice)| {
            let p_lo = cs.saturating_sub(PHASE_PAD);
            let p_hi = ce.saturating_add(PHASE_PAD).min(ref_seq.len() as u32);
            let chunk_recs: Vec<&BamRecord> = rec_refs
                .iter()
                .copied()
                .filter(|r| r.ref_end > p_lo && r.pos < p_hi)
                .collect();
            let read_hp = phase_reads_in_span(p_lo, p_hi, &chunk_recs, ref_seq);
            slice
                .iter()
                .map(|site| {
                    let (t, nf) = build_site_2d_tensor(
                        site.pos0,
                        &chunk_recs,
                        &read_hp,
                        ref_seq,
                        cfg.window,
                        cfg.max_reads,
                        cfg.max_indel_len,
                    );
                    (site, t, nf)
                })
                .collect()
        })
        .collect()
}

/// `run_pileup2d` without files, for calling: `rows` are candidate rows of the contig in
/// `cfg.region`; each window's `(index in rows, tensor)` goes to `emit` in genome order.
pub(crate) fn for_each_site_window<E>(
    cfg: &Pileup2dConfig,
    refs: &HashMap<String, Vec<u8>>,
    rows: &[(usize, &str)],
    mut emit: E,
) -> io::Result<()>
where
    E: FnMut(Vec<(usize, Vec<i8>)>) -> io::Result<()>,
{
    let reg = cfg.region.as_ref().expect("a region");
    let mut index_of: HashMap<&str, usize> = HashMap::with_capacity(rows.len());
    let mut sites: Vec<TargetSite> = Vec::with_capacity(rows.len());
    for &(i, row) in rows {
        index_of.insert(row, i);
        sites.extend(parse_target_site(row.to_string()));
    }
    sites.sort_unstable_by_key(|s| s.pos0);
    let sites_by_chrom = HashMap::from([(reg.chrom.clone(), sites)]);
    for_each_region_window(
        &cfg.bam_path,
        reg,
        STREAM_WIN,
        (cfg.window / 2) as u32 + PHASE_PAD,
        cfg.min_mapq,
        |_| true,
        |tid, ws, we, recs, cs| window_sites(cfg, refs, &sites_by_chrom, tid, ws, we, recs, cs),
        |_, groups, _| {
            let sites = groups.into_iter().flatten();
            emit(sites.map(|(s, t, _)| (index_of[s.raw_line.as_str()], t)).collect())
        },
    )?;
    Ok(())
}

/// Execute streaming targeted 2D read-stack extraction across selected hard sites.
pub fn run_pileup2d(cfg: &Pileup2dConfig) -> io::Result<Pileup2dStats> {
    if cfg.window < 3 || cfg.window % 2 == 0 || cfg.window > 255 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("--window must be an odd integer in [3, 255] (got {})", cfg.window),
        ));
    }
    if cfg.max_reads == 0 || cfg.max_reads > 256 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("--max-reads must be in [1, 256] (got {})", cfg.max_reads),
        ));
    }
    if !(0.05..=1.0).contains(&cfg.train_read_frac) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "--train-read-frac must be in [0.05, 1.0] (got {})",
                cfg.train_read_frac
            ),
        ));
    }

    let t0 = Instant::now();
    if cfg.threads > 0 {
        let _ = rayon::ThreadPoolBuilder::new()
            .num_threads(cfg.threads)
            .build_global();
    }

    let (header, sites_by_chrom, has_labels) =
        load_target_sites(&cfg.sites_tsv, cfg.region.as_ref())?;
    if cfg.train_read_frac < 1.0 && !has_labels {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--train-read-frac < 1.0 is strictly restricted to labeled training sites (label >= 0); never subsample reads at inference time",
        ));
    }

    let sites_requested: u64 = sites_by_chrom.values().map(|v| v.len() as u64).sum();
    let only_chrom = cfg.region.as_ref().map(|r| r.chrom.as_str());
    let refs = load_fasta(&cfg.ref_path, only_chrom)?;
    let (bam_contigs, _) = crate::bam::read_bam_header_info(&cfg.bam_path)?;
    super::all::check_reference(&bam_contigs, &refs, cfg.region.as_ref())?;

    let base = cfg.out_prefix.to_string_lossy().into_owned();
    let x_path = PathBuf::from(format!("{}.x2d.i8", base));
    let y_path = PathBuf::from(format!("{}.y2d.u8", base));
    let tsv_path = PathBuf::from(format!("{}.sites.tsv", base));
    let meta_path = PathBuf::from(format!("{}.meta.json", base));
    if let Some(parent) = x_path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)?;
        }
    }

    let mut x_writer = BufWriter::with_capacity(1 << 20, File::create(&x_path)?);
    let mut y_writer = if has_labels {
        Some(BufWriter::with_capacity(1 << 18, File::create(&y_path)?))
    } else {
        None
    };
    let mut tsv_writer = BufWriter::with_capacity(1 << 20, File::create(&tsv_path)?);
    writeln!(tsv_writer, "{}", header)?;

    let mut stats = Pileup2dStats {
        sites_requested,
        ..Default::default()
    };

    let half = (cfg.window / 2) as u32;

    let mut cur_tid: Option<i32> = None;
    let mut win_start: u32 = 0;
    let mut win_end: u32 = 0;
    let mut buf_recs: Vec<BamRecord> = Vec::new();

    let compute_window = |tid: i32, ws: u32, we: u32, recs: &[BamRecord], cs: &[ContigMeta]| {
        window_sites(cfg, &refs, &sites_by_chrom, tid, ws, we, recs, cs)
    };

    // Ordered half: must be called window by window in genome order.
    let mut write_window = |per_chunk: WindowSites<'_>, stats: &mut Pileup2dStats| -> io::Result<()> {
        for group in per_chunk {
            for (site, tensor, n_filled) in group {
                let raw_bytes: &[u8] = unsafe {
                    std::slice::from_raw_parts(tensor.as_ptr() as *const u8, tensor.len())
                };
                x_writer.write_all(raw_bytes)?;
                if let Some(yw) = y_writer.as_mut() {
                    let lbl_u8 = if site.label >= 0 {
                        site.label.min(255) as u8
                    } else {
                        255
                    };
                    yw.write_all(&[lbl_u8, site.in_bed, site.kind_code, 0])?;
                }
                writeln!(tsv_writer, "{}", site.raw_line)?;
                stats.sites_written += 1;
                stats.total_read_rows_filled += n_filled as u64;
            }
        }
        Ok(())
    };

    let margin = half + PHASE_PAD;
    let keep = |rec: &BamRecord| keep_train_read(&rec.qname, cfg.train_seed, cfg.train_read_frac);
    let seek_region = cfg
        .region
        .as_ref()
        .filter(|reg| region_is_seekable(&cfg.bam_path, reg));
    if let Some(reg) = seek_region {
        // Same windows and reads as the streaming loop below, read and built in parallel.
        for_each_region_window(
            &cfg.bam_path,
            reg,
            STREAM_WIN,
            margin,
            cfg.min_mapq,
            keep,
            &compute_window,
            |_, result, _| write_window(result, &mut stats),
        )?;
    } else {
        let mut flush_window = |tid: i32,
                                ws: u32,
                                we: u32,
                                recs: &[BamRecord],
                                cs: &[ContigMeta],
                                stats: &mut Pileup2dStats| {
            write_window(compute_window(tid, ws, we, recs, cs), stats)
        };
        let contigs = stream_alignments(
            &cfg.bam_path,
            cfg.region.as_ref(),
            REGION_PAD,
            cfg.min_mapq,
            true,
            |cs, rec| {
                if rec.is_supplementary() || rec.is_secondary() || rec.is_unmapped() {
                    return Ok(());
                }
                if !keep(&rec) {
                    return Ok(());
                }
                if cur_tid != Some(rec.ref_id) {
                    if let Some(old_tid) = cur_tid {
                        let old_len = cs.get(old_tid as usize).map(|c| c.len).unwrap_or(win_end);
                        let mut ws = win_start;
                        while ws < old_len && !buf_recs.is_empty() {
                            let we = ws.saturating_add(STREAM_WIN).min(old_len);
                            flush_window(old_tid, ws, we, &buf_recs, cs, &mut stats)?;
                            buf_recs.retain(|r| r.ref_end > we.saturating_sub(margin));
                            ws = we;
                        }
                        buf_recs.clear();
                    }
                    cur_tid = Some(rec.ref_id);
                    let start0 = match &cfg.region {
                        Some(reg)
                            if cs.get(rec.ref_id as usize).map(|c| c.name.as_str())
                                == Some(reg.chrom.as_str()) =>
                        {
                            reg.start
                        }
                        _ => (rec.pos / STREAM_WIN) * STREAM_WIN,
                    };
                    win_start = start0;
                    win_end = start0.saturating_add(STREAM_WIN);
                }

                while rec.pos >= win_end.saturating_add(margin) {
                    if let Some(tid) = cur_tid {
                        flush_window(tid, win_start, win_end, &buf_recs, cs, &mut stats)?;
                        buf_recs.retain(|r| r.ref_end > win_end.saturating_sub(margin));
                        win_start = win_end;
                        win_end = win_start.saturating_add(STREAM_WIN);
                    } else {
                        break;
                    }
                }
                buf_recs.push(rec);
                Ok(())
            },
        )?;

        if let Some(old_tid) = cur_tid {
            let old_len = contigs.get(old_tid as usize).map(|c| c.len).unwrap_or(win_end);
            let max_end = match &cfg.region {
                Some(reg)
                    if contigs.get(old_tid as usize).map(|c| c.name.as_str())
                        == Some(reg.chrom.as_str()) =>
                {
                    reg.end.min(old_len)
                }
                _ => old_len,
            };
            let mut ws = win_start;
            while ws < max_end && !buf_recs.is_empty() {
                let we = ws.saturating_add(STREAM_WIN).min(max_end);
                flush_window(old_tid, ws, we, &buf_recs, &contigs, &mut stats)?;
                buf_recs.retain(|r| r.ref_end > we.saturating_sub(margin));
                ws = we;
            }
        }
    }

    x_writer.flush()?;
    if let Some(mut yw) = y_writer {
        yw.flush()?;
    }
    tsv_writer.flush()?;

    stats.elapsed_secs = t0.elapsed().as_secs_f64();
    let preset_name = match cfg.preset {
        Preset::Hifi => "hifi",
        Preset::Ont => "ont",
        Preset::OntDuplex => "ont-duplex",
    };
    let ch_json: Vec<String> = PILEUP2D_CHANNELS
        .iter()
        .map(|s| format!("\"{}\"", s))
        .collect();
    let mean_rows = if stats.sites_written > 0 {
        stats.total_read_rows_filled as f64 / stats.sites_written as f64
    } else {
        0.0
    };
    let meta_json = format!(
        "{{\n\
         \x20 \"format\": \"TAGPIL2D01\",\n\
         \x20 \"preset\": \"{}\",\n\
         \x20 \"dtype\": \"int8\",\n\
         \x20 \"scale\": {},\n\
         \x20 \"shape\": [{}, {}, {}, {}],\n\
         \x20 \"has_labels\": {},\n\
         \x20 \"channels\": [{}],\n\
         \x20 \"sites_requested\": {},\n\
         \x20 \"sites_written\": {},\n\
         \x20 \"mean_reads_per_site\": {:.2},\n\
         \x20 \"elapsed_secs\": {:.3}\n\
         }}\n",
        preset_name,
        PILEUP2D_SCALE,
        stats.sites_written,
        cfg.max_reads,
        cfg.window,
        PILEUP2D_CH,
        has_labels,
        ch_json.join(", "),
        stats.sites_requested,
        stats.sites_written,
        mean_rows,
        stats.elapsed_secs,
    );
    std::fs::write(&meta_path, meta_json)?;

    eprintln!(
        "[tagalign pileup2d] Wrote {}/{} hard-site 2D tensors ({}x{}x{}, mean {:.1} reads/site) in {:.2}s",
        stats.sites_written,
        stats.sites_requested,
        cfg.max_reads,
        cfg.window,
        PILEUP2D_CH,
        mean_rows,
        stats.elapsed_secs
    );
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_pileup2d_hp_sorted_homopolymer_and_native_tags() {
        let mut ref_seq = vec![b'G'; 240];
        ref_seq[100] = b'C';
        for p in 101..111 {
            ref_seq[p] = b'A';
        }
        ref_seq[111] = b'T';

        let mut recs = Vec::new();
        // 8 HP1 reads with right-shifted +1A insertion inside homopolymer (HPRC alt-hap, hn=0, NM=1)
        for i in 0..8 {
            let ins_at = 104usize;
            let mut seq = ref_seq[..ins_at].to_vec();
            seq.push(b'A');
            seq.extend_from_slice(&ref_seq[ins_at..]);
            recs.push(BamRecord {
                qname: format!("hp1_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 240,
                flag: if i % 2 == 0 { 0 } else { 16 },
                mapq: 60,
                cigar: vec![(b'M', ins_at as u32), (b'I', 1), (b'M', (240 - ins_at) as u32)],
                seq,
                qual: vec![42; 241],
                ph_tag: Some("HG00438#1#chr20:0-240".to_string()),
                hn_tag: Some(0),
                nm_tag: Some(1),
                as_tag: Some(460),
                hp_tag: Some(1),
                sa_tag: None,
            });
        }
        // 8 HP2 reference reads (GRCh38, hn=0, NM=0)
        for i in 0..8 {
            recs.push(BamRecord {
                qname: format!("hp2_{}", i),
                ref_id: 0,
                pos: 0,
                ref_end: 240,
                flag: if i % 2 == 0 { 0 } else { 16 },
                mapq: 60,
                cigar: vec![(b'M', 240)],
                seq: ref_seq.clone(),
                qual: vec![40; 240],
                ph_tag: Some("GRCh38#0#chr20:0-240".to_string()),
                hn_tag: Some(0),
                nm_tag: Some(0),
                as_tag: Some(480),
                hp_tag: Some(2),
                sa_tag: None,
            });
        }

        let rec_refs: Vec<&BamRecord> = recs.iter().collect();
        let read_hp: Vec<u8> = recs.iter().map(|r| r.hp_tag.unwrap_or(0)).collect();
        let (t, nf) = build_site_2d_tensor(100, &rec_refs, &read_hp, &ref_seq, 65, 40, 49);
        assert_eq!(nf, 16);
        assert_eq!(t.len(), 40 * 65 * PILEUP2D_CH);

        let row_stride = 65 * PILEUP2D_CH;
        let center_off = 32 * PILEUP2D_CH;
        // Top 8 rows MUST be HP1 (+100), carrying left-shifted +1A insertion at center (col 32) and is_alt_hap=+100!
        for r in 0..8 {
            let off = r * row_stride + center_off;
            assert_eq!(t[off + 8], 100, "row {} must be HP1", r);
            assert_eq!(t[off + 9], 100, "row {} must carry HPRC alt-hap flag", r);
            assert!(t[off + 6] > 10, "row {} must encode left-shifted +1A insertion", r);
            assert!(t[off + 11] > 0, "row {} must encode positive NM-hn haplotype advantage", r);
        }
        // Rows 8..16 MUST be HP2 (-100) with zero insertion and ref match!
        for r in 8..16 {
            let off = r * row_stride + center_off;
            assert_eq!(t[off + 8], -100, "row {} must be HP2", r);
            assert_eq!(t[off + 9], 0, "row {} must be GRCh38 ref", r);
            assert_eq!(t[off + 6], 0, "row {} must have no insertion", r);
        }
        // Remaining rows 16..40 MUST be clean zero padding!
        assert_eq!(t[16 * row_stride + center_off + 1], 0);
    }

    #[test]
    fn test_pileup2d_balanced_diploid_cap_at_high_coverage() {
        // 80x diploid site (40 HP1 + 40 HP2) with max_reads = 40 MUST select 20 HP1 + 20 HP2 (never drop HP2!).
        let ref_seq = vec![b'A'; 200];
        let mut recs = Vec::new();
        for hp in [1u8, 2u8] {
            for i in 0..40 {
                recs.push(BamRecord {
                    qname: format!("h{}_r{}", hp, i),
                    ref_id: 0,
                    pos: 0,
                    ref_end: 200,
                    flag: 0,
                    mapq: 60,
                    cigar: vec![(b'M', 200)],
                    seq: ref_seq.clone(),
                    qual: vec![40; 200],
                    ph_tag: None,
                    hn_tag: None,
                    nm_tag: Some(0),
                    as_tag: Some(400),
                    hp_tag: Some(hp),
                    sa_tag: None,
                });
            }
        }
        let rec_refs: Vec<&BamRecord> = recs.iter().collect();
        let read_hp: Vec<u8> = recs.iter().map(|r| r.hp_tag.unwrap()).collect();
        let selected = select_balanced_reads(100, &rec_refs, &read_hp, 40);
        assert_eq!(selected.len(), 40);
        let n1 = selected.iter().filter(|&&(_, h)| h == 1).count();
        let n2 = selected.iter().filter(|&&(_, h)| h == 2).count();
        assert_eq!(n1, 20);
        assert_eq!(n2, 20);
    }
}
