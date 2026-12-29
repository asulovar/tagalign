//! Pure-Rust aligned BAM / SAM & reference FASTA loader for `tagalign call`.
//!
//! Zero external C/htslib dependencies: decodes coordinate-sorted BAM (via bgzip/pigz or
//! in-process `flate2::bufread::MultiGzDecoder`) and plain SAM, preserving full CIGARs
//! (including `CG:B,I` long CIGARs), read sequences, MAPQ, flags, `SA:Z:` split-read tags,
//! and TagAlign native pangenome tags (`ph:Z:`, `hn:i:`, `HP:i:`).

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};

const GZ_MAGIC: [u8; 2] = [0x1f, 0x8b];
const BAM_SEQ_CODES: [u8; 16] = *b"=ACMGRSVTWYHKDBN";
const BAM_CIGAR_OPS: [u8; 9] = *b"MIDNSHP=X";
const BAM_MAX_RECORD: usize = 128 * 1024 * 1024;

/// Parsed reference contig metadata from BAM header.
#[derive(Clone, Debug)]
pub struct ContigMeta {
    pub name: String,
    pub len: u32,
}

/// Compact parsed alignment record for variant calling.
#[derive(Clone, Debug, Default)]
#[allow(dead_code)]
pub struct BamRecord {
    pub qname: String,
    pub ref_id: i32,
    /// 0-based inclusive start coordinate on reference.
    pub pos: u32,
    /// 0-based exclusive end coordinate on reference.
    pub ref_end: u32,
    pub flag: u16,
    pub mapq: u8,
    /// Compact `(op_ascii, len)` CIGAR operations (`M`, `I`, `D`, `N`, `S`, `H`, `P`, `=`, `X`).
    pub cigar: Vec<(u8, u32)>,
    /// Uppercase ASCII read sequence in reference orientation (as stored in BAM/SAM).
    pub seq: Vec<u8>,
    /// Raw Phred base qualities (0..=93), populated when requested by pileup extraction.
    pub qual: Vec<u8>,
    /// TagAlign native pangenome haplotype tag (`ph:Z:sample#hap#contig:start-end`), if present.
    pub ph_tag: Option<String>,
    /// TagAlign native haplotype edit count (`hn:i:`), if present.
    pub hn_tag: Option<i32>,
    /// GRCh38 edit distance tag (`NM:i:`), if present.
    pub nm_tag: Option<i32>,
    /// Alignment score tag (`AS:i:`), if present.
    pub as_tag: Option<i32>,
    /// Pre-assigned haplotype phase (`HP:i:1` or `HP:i:2`), if present.
    pub hp_tag: Option<u8>,
    /// Supplementary split-read tag (`SA:Z:...`), if present.
    pub sa_tag: Option<String>,
}

#[allow(dead_code)]
impl BamRecord {
    #[inline]
    pub fn is_rev(&self) -> bool {
        (self.flag & 0x10) != 0
    }
    #[inline]
    pub fn is_unmapped(&self) -> bool {
        (self.flag & 0x4) != 0
    }
    #[inline]
    pub fn is_secondary(&self) -> bool {
        (self.flag & 0x100) != 0
    }
    #[inline]
    pub fn is_supplementary(&self) -> bool {
        (self.flag & 0x800) != 0
    }
    /// Returns true if `ph:Z:` indicates an alternate pangenome haplotype rather than linear reference.
    #[inline]
    pub fn is_alt_haplotype(&self) -> bool {
        match self.ph_tag.as_deref() {
            Some(ph) => {
                !ph.starts_with("GRCh38") && !ph.starts_with("CHM13") && !ph.starts_with("REF")
            }
            None => false,
        }
    }
    /// Extract canonical sample#haplotype prefix from `ph:Z:` (e.g., `HG01175#1`).
    pub fn ph_sample_hap(&self) -> Option<&str> {
        let ph = self.ph_tag.as_deref()?;
        let mut hashes = 0usize;
        for (i, b) in ph.bytes().enumerate() {
            if b == b'#' {
                hashes += 1;
                if hashes == 2 {
                    return Some(&ph[..i]);
                }
            } else if b == b':' {
                return Some(&ph[..i]);
            }
        }
        Some(ph)
    }
}

/// Optional target genomic region (`chrom`, 0-based `start`, 0-based exclusive `end`).
#[derive(Clone, Debug)]
pub struct RegionFilter {
    pub chrom: String,
    pub start: u32,
    pub end: u32,
}

impl RegionFilter {
    /// Parse `chr20` or `chr20:15000000-27000000` (1-based inclusive CLI syntax -> 0-based half-open).
    pub fn parse(spec: &str) -> Result<Self, String> {
        if let Some((chr, range)) = spec.split_once(':') {
            let (s_str, e_str) = range
                .split_once('-')
                .ok_or_else(|| format!("invalid region '{}' (expected chrom:start-end)", spec))?;
            let s: u32 = s_str
                .replace(',', "")
                .parse()
                .map_err(|_| format!("invalid region start '{}'", s_str))?;
            let e: u32 = e_str
                .replace(',', "")
                .parse()
                .map_err(|_| format!("invalid region end '{}'", e_str))?;
            if e <= s {
                return Err(format!("region end {} must exceed start {}", e, s));
            }
            Ok(Self {
                chrom: chr.to_string(),
                start: s.saturating_sub(1),
                end: e,
            })
        } else {
            Ok(Self {
                chrom: spec.to_string(),
                start: 0,
                end: u32::MAX,
            })
        }
    }
}

fn spawn_gz_decompressor(path: &Path) -> io::Result<Option<Child>> {
    let n_threads = std::thread::available_parallelism()
        .map(|n| n.get().clamp(2, 16))
        .unwrap_or(4)
        .to_string();
    let candidates: [(&str, Vec<&str>); 3] = [
        ("bgzip", vec!["-d", "-c", "-@", &n_threads]),
        ("pigz", vec!["-d", "-c"]),
        ("gzip", vec!["-d", "-c"]),
    ];
    for (prog, args) in &candidates {
        match Command::new(prog)
            .args(args)
            .arg(path)
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
        {
            Ok(child) => return Ok(Some(child)),
            Err(e) if e.kind() == io::ErrorKind::NotFound => continue,
            Err(_) => continue,
        }
    }
    Ok(None)
}

fn read_exact_or_eof<R: Read>(r: &mut R, buf: &mut [u8]) -> io::Result<bool> {
    let mut off = 0usize;
    while off < buf.len() {
        match r.read(&mut buf[off..]) {
            Ok(0) => {
                if off == 0 {
                    return Ok(false);
                }
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "truncated BAM record",
                ));
            }
            Ok(n) => off += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    Ok(true)
}

fn read_u32_le<R: Read>(r: &mut R) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

#[inline]
fn cigar_ref_len(cigar: &[(u8, u32)]) -> u32 {
    let mut r = 0u32;
    for &(op, l) in cigar {
        if matches!(op, b'M' | b'D' | b'N' | b'=' | b'X') {
            r = r.saturating_add(l);
        }
    }
    r
}

struct BamAux {
    ph_tag: Option<String>,
    hn_tag: Option<i32>,
    nm_tag: Option<i32>,
    as_tag: Option<i32>,
    hp_tag: Option<u8>,
    sa_tag: Option<String>,
}

/// Parse BAM auxiliary tags (`ph:Z:`, `hn:i:`, `NM:i:`, `AS:i:`, `HP:i:`, `SA:Z:`, and `CG:B,I`).
fn parse_bam_aux(aux: &[u8], cigar: &mut Vec<(u8, u32)>) -> BamAux {
    let mut out = BamAux {
        ph_tag: None,
        hn_tag: None,
        nm_tag: None,
        as_tag: None,
        hp_tag: None,
        sa_tag: None,
    };
    let mut i = 0usize;
    let n = aux.len();
    while i + 3 <= n {
        let t0 = aux[i];
        let t1 = aux[i + 1];
        let vtype = aux[i + 2];
        i += 3;
        match vtype {
            b'A' | b'c' | b'C' => {
                if i + 1 > n {
                    break;
                }
                let val_i32 = if vtype == b'c' {
                    (aux[i] as i8) as i32
                } else {
                    aux[i] as i32
                };
                match (t0, t1) {
                    (b'h', b'n') => out.hn_tag = Some(val_i32),
                    (b'N', b'M') => out.nm_tag = Some(val_i32),
                    (b'A', b'S') => out.as_tag = Some(val_i32),
                    (b'H', b'P') if val_i32 == 1 || val_i32 == 2 => out.hp_tag = Some(val_i32 as u8),
                    _ => {}
                }
                i += 1;
            }
            b's' | b'S' => {
                if i + 2 > n {
                    break;
                }
                let val_i32 = if vtype == b's' {
                    i16::from_le_bytes([aux[i], aux[i + 1]]) as i32
                } else {
                    u16::from_le_bytes([aux[i], aux[i + 1]]) as i32
                };
                match (t0, t1) {
                    (b'h', b'n') => out.hn_tag = Some(val_i32),
                    (b'N', b'M') => out.nm_tag = Some(val_i32),
                    (b'A', b'S') => out.as_tag = Some(val_i32),
                    (b'H', b'P') if val_i32 == 1 || val_i32 == 2 => out.hp_tag = Some(val_i32 as u8),
                    _ => {}
                }
                i += 2;
            }
            b'i' | b'I' | b'f' => {
                if i + 4 > n {
                    break;
                }
                if vtype != b'f' {
                    let val_i32 = i32::from_le_bytes([aux[i], aux[i + 1], aux[i + 2], aux[i + 3]]);
                    match (t0, t1) {
                        (b'h', b'n') => out.hn_tag = Some(val_i32),
                        (b'N', b'M') => out.nm_tag = Some(val_i32),
                        (b'A', b'S') => out.as_tag = Some(val_i32),
                        (b'H', b'P') if val_i32 == 1 || val_i32 == 2 => {
                            out.hp_tag = Some(val_i32 as u8);
                        }
                        _ => {}
                    }
                }
                i += 4;
            }
            b'Z' | b'H' => {
                let start = i;
                let rel_end = aux[start..].iter().position(|&b| b == 0).unwrap_or(n - start);
                let s_bytes = &aux[start..start + rel_end];
                i = (start + rel_end + 1).min(n);
                if (t0, t1) == (b'p', b'h') {
                    out.ph_tag = Some(String::from_utf8_lossy(s_bytes).into_owned());
                } else if (t0, t1) == (b'S', b'A') {
                    out.sa_tag = Some(String::from_utf8_lossy(s_bytes).into_owned());
                }
            }
            b'B' => {
                if i + 5 > n {
                    break;
                }
                let elem_t = aux[i];
                let count =
                    u32::from_le_bytes([aux[i + 1], aux[i + 2], aux[i + 3], aux[i + 4]]) as usize;
                i += 5;
                let elem_sz = match elem_t {
                    b'c' | b'C' => 1usize,
                    b's' | b'S' => 2usize,
                    b'i' | b'I' | b'f' => 4usize,
                    _ => break,
                };
                let byte_len = count.saturating_mul(elem_sz);
                if i + byte_len > n {
                    break;
                }
                // Handle BAM long-CIGAR encoding (`CG:B,I,...`)
                if (t0, t1) == (b'C', b'G') && (elem_t == b'I' || elem_t == b'i') {
                    cigar.clear();
                    cigar.reserve(count);
                    for k in 0..count {
                        let off = i + k * 4;
                        let raw = u32::from_le_bytes([
                            aux[off],
                            aux[off + 1],
                            aux[off + 2],
                            aux[off + 3],
                        ]);
                        let op_code = (raw & 0xf) as usize;
                        let len = raw >> 4;
                        if op_code < BAM_CIGAR_OPS.len() && len > 0 {
                            cigar.push((BAM_CIGAR_OPS[op_code], len));
                        }
                    }
                }
                i += byte_len;
            }
            _ => break,
        }
    }
    out
}

fn read_u64_le<R: Read>(r: &mut R) -> io::Result<u64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
}

/// Locate a `.bai` index beside `bam_path` (`<path>.bai` or `<stem>.bai`).
fn find_bai_path(bam_path: &Path) -> Option<PathBuf> {
    let mut p1 = bam_path.as_os_str().to_os_string();
    p1.push(".bai");
    let c1 = PathBuf::from(p1);
    if c1.is_file() {
        return Some(c1);
    }
    let c2 = bam_path.with_extension("bai");
    if c2 != bam_path && c2.is_file() {
        return Some(c2);
    }
    None
}

/// O(1) SAMv1 Section 5.3 BAI bin overlap check for 0-based inclusive `[beg, end_incl]`.
#[inline]
fn bai_bin_overlaps(bin: u32, beg: u32, end_incl: u32) -> bool {
    if bin == 0 {
        true
    } else if bin < 9 {
        let lo = 1 + (beg >> 26);
        let hi = 1 + (end_incl >> 26);
        bin >= lo && bin <= hi
    } else if bin < 73 {
        let lo = 9 + (beg >> 23);
        let hi = 9 + (end_incl >> 23);
        bin >= lo && bin <= hi
    } else if bin < 585 {
        let lo = 73 + (beg >> 20);
        let hi = 73 + (end_incl >> 20);
        bin >= lo && bin <= hi
    } else if bin < 4681 {
        let lo = 585 + (beg >> 17);
        let hi = 585 + (end_incl >> 17);
        bin >= lo && bin <= hi
    } else if bin < 37449 {
        let lo = 4681 + (beg >> 14);
        let hi = 4681 + (end_incl >> 14);
        bin >= lo && bin <= hi
    } else {
        false // pseudo-bin 37450 holds per-contig mapped/unmapped metadata
    }
}

/// Parse a SAMv1 `.bai` file and return the earliest guaranteed lossless BGZF virtual
/// file offset `(coffset << 16) | uoffset` for alignments overlapping `[reg_lo, reg_hi)`
/// on `target_tid`. Returns `Ok(None)` if the index proves zero alignments overlap.
fn bai_start_voffset(
    bai_path: &Path,
    target_tid: usize,
    reg_lo: u32,
    reg_hi: u32,
) -> io::Result<Option<u64>> {
    let mut r = BufReader::with_capacity(256 * 1024, File::open(bai_path)?);
    let mut magic = [0u8; 4];
    r.read_exact(&mut magic)?;
    if &magic != b"BAI\x01" {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BAI magic",
        ));
    }
    let n_ref = read_u32_le(&mut r)? as usize;
    if target_tid >= n_ref {
        return Ok(None);
    }

    let end_incl = reg_hi.saturating_sub(1).min((1u32 << 29) - 1);
    let beg = reg_lo.min(end_incl);

    for tid in 0..=target_tid {
        let n_bin = read_u32_le(&mut r)? as usize;
        if tid < target_tid {
            for _ in 0..n_bin {
                let _bin = read_u32_le(&mut r)?;
                let n_chunk = read_u32_le(&mut r)? as u64;
                io::copy(&mut (&mut r).take(n_chunk * 16), &mut io::sink())?;
            }
            let n_intv = read_u32_le(&mut r)? as u64;
            io::copy(&mut (&mut r).take(n_intv * 8), &mut io::sink())?;
            continue;
        }

        // Target contig: gather chunks from overlapping BAI bins
        let mut chunks: Vec<(u64, u64)> = Vec::new();
        for _ in 0..n_bin {
            let bin = read_u32_le(&mut r)?;
            let n_chunk = read_u32_le(&mut r)? as usize;
            if bai_bin_overlaps(bin, beg, end_incl) {
                chunks.reserve(n_chunk);
                for _ in 0..n_chunk {
                    let cbeg = read_u64_le(&mut r)?;
                    let cend = read_u64_le(&mut r)?;
                    chunks.push((cbeg, cend));
                }
            } else {
                io::copy(&mut (&mut r).take((n_chunk as u64) * 16), &mut io::sink())?;
            }
        }
        let n_intv = read_u32_le(&mut r)? as usize;
        let intv_idx = (beg >> 14) as usize;
        let mut min_linear = 0u64;
        for i in 0..n_intv {
            let voff = read_u64_le(&mut r)?;
            if i == intv_idx {
                min_linear = voff;
            }
        }

        // Keep only chunks extending past the linear-index floor (lossless per SAMv1 §5.1.2)
        let mut min_beg: Option<u64> = None;
        for &(cbeg, cend) in &chunks {
            if min_linear > 0 && cend <= min_linear {
                continue;
            }
            min_beg = Some(match min_beg {
                Some(cur) => cur.min(cbeg),
                None => cbeg,
            });
        }
        return Ok(min_beg.map(|b| b.max(min_linear)));
    }
    Ok(None)
}

/// Parse BAM binary header (magic, `@HD` sort order, and contig table).
fn read_bam_header<R: Read>(r: &mut R) -> io::Result<(Vec<ContigMeta>, bool)> {
    let mut magic = [0u8; 4];
    r.read_exact(&mut magic)?;
    if &magic != b"BAM\x01" {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "not a valid BAM file (missing BAM\\x01 magic)",
        ));
    }
    let l_text = read_u32_le(r)? as usize;
    let mut hdr_text = vec![0u8; l_text.min(4 * 1024 * 1024)];
    if l_text <= hdr_text.len() {
        r.read_exact(&mut hdr_text)?;
    } else {
        r.read_exact(&mut hdr_text)?;
        io::copy(&mut r.take((l_text - hdr_text.len()) as u64), &mut io::sink())?;
    }
    let is_coord_sorted = String::from_utf8_lossy(&hdr_text).contains("SO:coordinate");

    let n_ref = read_u32_le(r)? as usize;
    let mut contigs = Vec::with_capacity(n_ref);
    for _ in 0..n_ref {
        let l_name = read_u32_le(r)? as usize;
        let mut name_buf = vec![0u8; l_name];
        r.read_exact(&mut name_buf)?;
        let len = read_u32_le(r)?;
        let end = name_buf.iter().position(|&b| b == 0).unwrap_or(l_name);
        let name = String::from_utf8_lossy(&name_buf[..end]).into_owned();
        contigs.push(ContigMeta { name, len });
    }
    Ok((contigs, is_coord_sorted))
}

/// Returns true if a coordinate-sorted `.bai` index exists alongside `path`.
pub fn has_bai_index(path: &Path) -> bool {
    find_bai_path(path).is_some()
}

/// True when `reg` can be read by seeking: a BAM with a readable `.bai` that knows the contig.
pub fn region_is_seekable(path: &Path, reg: &RegionFilter) -> bool {
    let Some(bai) = find_bai_path(path) else {
        return false;
    };
    let Ok(contigs) = read_bam_contigs(path) else {
        return false;
    };
    contigs
        .iter()
        .position(|c| c.name == reg.chrom)
        .is_some_and(|tid| bai_start_voffset(&bai, tid, reg.start, reg.end).is_ok())
}

/// How far outside a requested region the streaming callers look for reads.
pub const REGION_PAD: u32 = 25_000;

/// Process one indexed region in `win_len` windows: reads are loaded and `work` runs in parallel,
/// `emit` runs in window order. A window sees every primary read overlapping
/// `[start - margin, start + win_len + margin)`, in file order (the first window reaches back
/// `REGION_PAD`, as the streaming readers do). At most one window per rayon thread is in memory.
#[allow(clippy::too_many_arguments)]
pub fn for_each_region_window<T, K, W, E>(
    path: &Path,
    reg: &RegionFilter,
    win_len: u32,
    margin: u32,
    min_mapq: u8,
    keep: K,
    work: W,
    mut emit: E,
) -> io::Result<Vec<ContigMeta>>
where
    T: Send,
    K: Fn(&BamRecord) -> bool + Sync,
    W: Fn(i32, u32, u32, &[BamRecord], &[ContigMeta]) -> T + Sync,
    E: FnMut(i32, T, &[ContigMeta]) -> io::Result<()>,
{
    use rayon::prelude::*;

    let contigs = read_bam_contigs(path)?;
    let tid = contigs.iter().position(|c| c.name == reg.chrom).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("region chromosome '{}' not found in BAM header", reg.chrom),
        )
    })?;
    let end = reg.end.min(contigs[tid].len);
    let windows: Vec<(u32, u32)> = (reg.start..end)
        .step_by(win_len as usize)
        .map(|ws| (ws, ws.saturating_add(win_len).min(end)))
        .collect();
    for batch in windows.chunks(rayon::current_num_threads().max(1)) {
        let results: Vec<io::Result<T>> = batch
            .par_iter()
            .map(|&(ws, we)| {
                let back = if ws == reg.start { margin.max(REGION_PAD) } else { margin };
                let sub = RegionFilter {
                    chrom: reg.chrom.clone(),
                    start: ws.saturating_sub(back),
                    end: ws.saturating_add(win_len).saturating_add(margin),
                };
                let mut recs = Vec::new();
                stream_alignments(path, Some(&sub), 0, min_mapq, true, |_, rec| {
                    if !(rec.is_supplementary() || rec.is_secondary() || rec.is_unmapped())
                        && keep(&rec)
                    {
                        recs.push(rec);
                    }
                    Ok(())
                })?;
                Ok(work(tid as i32, ws, we, &recs, &contigs))
            })
            .collect();
        for r in results {
            emit(tid as i32, r?, &contigs)?;
        }
    }
    Ok(contigs)
}

/// Read only the header contig table and coordinate-sort flag (`SO:coordinate`) in < 1 ms.
pub fn read_bam_header_info(path: &Path) -> io::Result<(Vec<ContigMeta>, bool)> {
    let mut f = File::open(path)?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    drop(f);
    if n >= 2 && magic == GZ_MAGIC {
        let f_hdr = BufReader::with_capacity(64 * 1024, File::open(path)?);
        let mut dec = flate2::bufread::MultiGzDecoder::new(f_hdr);
        read_bam_header(&mut dec)
    } else {
        let r = BufReader::with_capacity(64 * 1024, File::open(path)?);
        let mut contigs = Vec::new();
        let mut is_sorted = false;
        for line_res in r.lines() {
            let line = line_res?;
            if line.starts_with("@HD\t") {
                if line.contains("SO:coordinate") {
                    is_sorted = true;
                }
            } else if line.starts_with("@SQ\t") {
                let mut sn = None;
                let mut ln = 0u32;
                for tok in line.split('\t').skip(1) {
                    if let Some(v) = tok.strip_prefix("SN:") {
                        sn = Some(v.to_string());
                    } else if let Some(v) = tok.strip_prefix("LN:") {
                        ln = v.parse().unwrap_or(0);
                    }
                }
                if let Some(name) = sn {
                    contigs.push(ContigMeta { name, len: ln });
                }
            } else if !line.starts_with('@') {
                break;
            }
        }
        Ok((contigs, is_sorted))
    }
}

/// Read only the header contig table (`@SQ` / BAM ref list) in < 1 ms without scanning records.
#[allow(dead_code)]
pub fn read_bam_contigs(path: &Path) -> io::Result<Vec<ContigMeta>> {
    Ok(read_bam_header_info(path)?.0)
}

/// Stream aligned primary & supplementary records from a BAM or SAM file without holding
/// the whole genome in memory. Automatically uses pure-Rust `.bai` BGZF random-access
/// seeking when `region` is specified and a `.bai` index is present. `on_record` receives
/// the header contig table and each passing record; returns the final contig list.
pub fn stream_alignments<FR>(
    path: &Path,
    region: Option<&RegionFilter>,
    pad: u32,
    min_mapq: u8,
    include_qual: bool,
    on_record: FR,
) -> io::Result<Vec<ContigMeta>>
where
    FR: FnMut(&[ContigMeta], BamRecord) -> io::Result<()>,
{
    let mut f = File::open(path).map_err(|e| {
        io::Error::new(
            e.kind(),
            format!("cannot open alignment file '{}': {}", path.display(), e),
        )
    })?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    drop(f);

    if n >= 2 && magic == GZ_MAGIC {
        // Fast path: pure-Rust .bai BGZF random-access seek when querying a region!
        if let (Some(reg), Some(bai_path)) = (region, find_bai_path(path)) {
            let f_hdr = BufReader::with_capacity(64 * 1024, File::open(path)?);
            let mut dec_hdr = flate2::bufread::MultiGzDecoder::new(f_hdr);
            let (contigs, _is_sorted) = read_bam_header(&mut dec_hdr)?;
            let target_tid = contigs
                .iter()
                .position(|c| c.name == reg.chrom)
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("region chromosome '{}' not found in BAM header", reg.chrom),
                    )
                })?;
            let reg_lo = reg.start.saturating_sub(pad);
            let reg_hi = reg.end.saturating_add(pad).min(contigs[target_tid].len);
            if let Ok(voff_opt) = bai_start_voffset(&bai_path, target_tid, reg_lo, reg_hi) {
                let Some(start_voff) = voff_opt else {
                    return Ok(contigs); // Proven zero overlapping records in region
                };
                let coffset = start_voff >> 16;
                let uoffset = start_voff & 0xffff;
                let mut f_seek = File::open(path)?;
                f_seek.seek(SeekFrom::Start(coffset))?;
                let mut dec = flate2::bufread::MultiGzDecoder::new(BufReader::with_capacity(
                    1 << 20,
                    f_seek,
                ));
                if uoffset > 0 {
                    io::copy(&mut (&mut dec).take(uoffset), &mut io::sink())?;
                }
                return read_bam_records(
                    dec,
                    contigs,
                    true, // .bai only exists for coordinate-sorted BAMs
                    Some(target_tid as i32),
                    reg_lo,
                    reg_hi,
                    true,
                    min_mapq,
                    include_qual,
                    on_record,
                );
            }
        }

        // Full-genome (or unindexed BAM) path: parallel bgzip decompressor -> BAM stream
        let (reader, mut child): (Box<dyn Read>, Option<Child>) =
            if let Some(mut ch) = spawn_gz_decompressor(path)? {
                let stdout = ch.stdout.take().ok_or_else(|| {
                    io::Error::new(io::ErrorKind::Other, "failed to capture bgzip stdout")
                })?;
                (Box::new(BufReader::with_capacity(1 << 20, stdout)), Some(ch))
            } else {
                let f2 = BufReader::with_capacity(1 << 20, File::open(path)?);
                (Box::new(flate2::bufread::MultiGzDecoder::new(f2)), None)
            };
        let res = read_bam_stream(reader, region, pad, min_mapq, include_qual, on_record);
        if let Some(mut ch) = child.take() {
            let _ = ch.kill();
            let _ = ch.wait();
        }
        res
    } else {
        // Plain SAM
        let f2 = BufReader::with_capacity(1 << 20, File::open(path)?);
        read_sam_stream(f2, region, pad, min_mapq, include_qual, on_record)
    }
}

/// Load aligned primary & supplementary records from a BAM or SAM file with optional base qualities.
/// Optionally filters to `region` (with +/- `pad` bp so reads overlapping the region edges are kept)
/// and `min_mapq`. Secondary & unmapped reads are always skipped.
pub fn load_alignments_opts(
    path: &Path,
    region: Option<&RegionFilter>,
    pad: u32,
    min_mapq: u8,
    include_qual: bool,
) -> io::Result<(Vec<ContigMeta>, Vec<BamRecord>)> {
    let mut records = Vec::new();
    let contigs = stream_alignments(path, region, pad, min_mapq, include_qual, |_cs, rec| {
        records.push(rec);
        Ok(())
    })?;
    Ok((contigs, records))
}

/// Load aligned primary & supplementary records from a BAM or SAM file (without base qualities).
pub fn load_alignments(
    path: &Path,
    region: Option<&RegionFilter>,
    pad: u32,
    min_mapq: u8,
) -> io::Result<(Vec<ContigMeta>, Vec<BamRecord>)> {
    load_alignments_opts(path, region, pad, min_mapq, false)
}

fn read_bam_stream<R, FR>(
    mut r: R,
    region: Option<&RegionFilter>,
    pad: u32,
    min_mapq: u8,
    include_qual: bool,
    on_record: FR,
) -> io::Result<Vec<ContigMeta>>
where
    R: Read,
    FR: FnMut(&[ContigMeta], BamRecord) -> io::Result<()>,
{
    let (contigs, is_coord_sorted) = read_bam_header(&mut r)?;

    let target_tid: Option<i32> = if let Some(reg) = region {
        let idx = contigs
            .iter()
            .position(|c| c.name == reg.chrom)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("region chromosome '{}' not found in BAM header", reg.chrom),
                )
            })?;
        Some(idx as i32)
    } else {
        None
    };

    let (reg_lo, reg_hi) = match region {
        Some(reg) => (reg.start.saturating_sub(pad), reg.end.saturating_add(pad)),
        None => (0, u32::MAX),
    };

    read_bam_records(
        r,
        contigs,
        is_coord_sorted,
        target_tid,
        reg_lo,
        reg_hi,
        region.is_some(),
        min_mapq,
        include_qual,
        on_record,
    )
}

#[allow(clippy::too_many_arguments)]
fn read_bam_records<R, FR>(
    mut r: R,
    contigs: Vec<ContigMeta>,
    is_coord_sorted: bool,
    target_tid: Option<i32>,
    reg_lo: u32,
    reg_hi: u32,
    has_region: bool,
    min_mapq: u8,
    include_qual: bool,
    mut on_record: FR,
) -> io::Result<Vec<ContigMeta>>
where
    R: Read,
    FR: FnMut(&[ContigMeta], BamRecord) -> io::Result<()>,
{
    let mut block = Vec::with_capacity(65536);
    let mut sz = [0u8; 4];
    while read_exact_or_eof(&mut r, &mut sz)? {
        let block_size = u32::from_le_bytes(sz) as usize;
        if !(32..=BAM_MAX_RECORD).contains(&block_size) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid BAM record size {}", block_size),
            ));
        }
        block.resize(block_size, 0);
        r.read_exact(&mut block)?;

        let ref_id = i32::from_le_bytes([block[0], block[1], block[2], block[3]]);
        let pos_i32 = i32::from_le_bytes([block[4], block[5], block[6], block[7]]);
        let l_read_name = block[8] as usize;
        let mapq = block[9];
        let n_cigar = u16::from_le_bytes([block[12], block[13]]) as usize;
        let flag = u16::from_le_bytes([block[14], block[15]]);
        let l_seq = u32::from_le_bytes([block[16], block[17], block[18], block[19]]) as usize;

        if let Some(tid) = target_tid {
            if is_coord_sorted {
                if ref_id < 0 || ref_id > tid {
                    break;
                }
                if ref_id == tid && pos_i32 >= 0 && (pos_i32 as u32) >= reg_hi {
                    break;
                }
            }
            if ref_id != tid {
                continue;
            }
            if pos_i32 >= 0 && (pos_i32 as u32) >= reg_hi {
                continue;
            }
        }

        // Skip unmapped, secondary, QC-fail, duplicate
        if ref_id < 0 || pos_i32 < 0 || (flag & 0x704) != 0 {
            continue;
        }
        if mapq < min_mapq && (flag & 0x800) == 0 {
            continue;
        }

        let name_off = 32usize;
        let cigar_off = name_off + l_read_name;
        let seq_off = cigar_off + 4 * n_cigar;
        let qual_off = seq_off + (l_seq + 1) / 2;
        let aux_off = qual_off + l_seq;
        if aux_off > block_size {
            continue;
        }

        let mut cigar = Vec::with_capacity(n_cigar);
        for k in 0..n_cigar {
            let off = cigar_off + k * 4;
            let raw = u32::from_le_bytes([
                block[off],
                block[off + 1],
                block[off + 2],
                block[off + 3],
            ]);
            let op_code = (raw & 0xf) as usize;
            let len = raw >> 4;
            if op_code < BAM_CIGAR_OPS.len() && len > 0 {
                cigar.push((BAM_CIGAR_OPS[op_code], len));
            }
        }

        let aux = parse_bam_aux(&block[aux_off..block_size], &mut cigar);
        let pos = pos_i32 as u32;
        let ref_end = pos.saturating_add(cigar_ref_len(&cigar));
        if has_region && (ref_end <= reg_lo || pos >= reg_hi) {
            continue;
        }

        let name_bytes = &block[name_off..name_off + l_read_name];
        let name_end = name_bytes.iter().position(|&b| b == 0).unwrap_or(l_read_name);
        let qname = String::from_utf8_lossy(&name_bytes[..name_end]).into_owned();

        let mut seq = vec![0u8; l_seq];
        let pairs = l_seq / 2;
        let src_bytes = &block[seq_off..seq_off + pairs];
        for (dst, &byte) in seq.chunks_exact_mut(2).zip(src_bytes.iter()) {
            dst[0] = BAM_SEQ_CODES[(byte >> 4) as usize];
            dst[1] = BAM_SEQ_CODES[(byte & 0x0f) as usize];
        }
        if (l_seq & 1) != 0 {
            seq[l_seq - 1] = BAM_SEQ_CODES[(block[seq_off + pairs] >> 4) as usize];
        }

        let qual = if include_qual && l_seq > 0 {
            let qslice = &block[qual_off..qual_off + l_seq];
            if qslice.first() == Some(&0xff) && qslice.iter().all(|&b| b == 0xff) {
                Vec::new()
            } else {
                qslice.iter().map(|&b| b.min(93)).collect()
            }
        } else {
            Vec::new()
        };

        on_record(
            &contigs,
            BamRecord {
                qname,
                ref_id,
                pos,
                ref_end,
                flag,
                mapq,
                cigar,
                seq,
                qual,
                ph_tag: aux.ph_tag,
                hn_tag: aux.hn_tag,
                nm_tag: aux.nm_tag,
                as_tag: aux.as_tag,
                hp_tag: aux.hp_tag,
                sa_tag: aux.sa_tag,
            },
        )?;
    }
    Ok(contigs)
}

fn parse_cigar_str(s: &str) -> Vec<(u8, u32)> {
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

fn read_sam_stream<R, FR>(
    r: R,
    region: Option<&RegionFilter>,
    pad: u32,
    min_mapq: u8,
    include_qual: bool,
    mut on_record: FR,
) -> io::Result<Vec<ContigMeta>>
where
    R: BufRead,
    FR: FnMut(&[ContigMeta], BamRecord) -> io::Result<()>,
{
    let mut contigs = Vec::new();
    let mut name_to_tid: HashMap<String, i32> = HashMap::new();
    let (reg_lo, reg_hi) = match region {
        Some(reg) => (reg.start.saturating_sub(pad), reg.end.saturating_add(pad)),
        None => (0, u32::MAX),
    };

    for line_res in r.lines() {
        let line = line_res?;
        if line.is_empty() {
            continue;
        }
        if line.starts_with("@SQ\t") {
            let mut sn = None;
            let mut ln = 0u32;
            for tok in line.split('\t').skip(1) {
                if let Some(v) = tok.strip_prefix("SN:") {
                    sn = Some(v.to_string());
                } else if let Some(v) = tok.strip_prefix("LN:") {
                    ln = v.parse().unwrap_or(0);
                }
            }
            if let Some(name) = sn {
                let tid = contigs.len() as i32;
                name_to_tid.insert(name.clone(), tid);
                contigs.push(ContigMeta { name, len: ln });
            }
            continue;
        }
        if line.starts_with('@') {
            continue;
        }
        let mut cols = line.split('\t');
        let Some(qname) = cols.next() else { continue };
        let Some(flag_s) = cols.next() else { continue };
        let Some(rname) = cols.next() else { continue };
        let Some(pos_s) = cols.next() else { continue };
        let Some(mapq_s) = cols.next() else { continue };
        let Some(cigar_s) = cols.next() else { continue };
        let _rnext = cols.next();
        let _pnext = cols.next();
        let _tlen = cols.next();
        let Some(seq_s) = cols.next() else { continue };
        let qual_s = cols.next().unwrap_or("*");

        let flag: u16 = flag_s.parse().unwrap_or(4);
        if (flag & 0x704) != 0 || rname == "*" || cigar_s == "*" {
            continue;
        }
        let mapq: u8 = mapq_s.parse().unwrap_or(0);
        if mapq < min_mapq && (flag & 0x800) == 0 {
            continue;
        }
        if let Some(reg) = region {
            if rname != reg.chrom {
                continue;
            }
        }
        let pos = pos_s.parse::<u32>().unwrap_or(1).saturating_sub(1);
        let cigar = parse_cigar_str(cigar_s);
        let ref_end = pos.saturating_add(cigar_ref_len(&cigar));
        if region.is_some() && (ref_end <= reg_lo || pos >= reg_hi) {
            continue;
        }
        let tid = *name_to_tid.entry(rname.to_string()).or_insert_with(|| {
            let id = contigs.len() as i32;
            contigs.push(ContigMeta {
                name: rname.to_string(),
                len: ref_end,
            });
            id
        });
        let mut ph_tag = None;
        let mut hn_tag = None;
        let mut nm_tag = None;
        let mut as_tag = None;
        let mut hp_tag = None;
        let mut sa_tag = None;
        for tag in cols {
            if let Some(v) = tag.strip_prefix("ph:Z:") {
                ph_tag = Some(v.to_string());
            } else if let Some(v) = tag.strip_prefix("hn:i:") {
                hn_tag = v.parse().ok();
            } else if let Some(v) = tag.strip_prefix("NM:i:") {
                nm_tag = v.parse().ok();
            } else if let Some(v) = tag.strip_prefix("AS:i:") {
                as_tag = v.parse().ok();
            } else if let Some(v) = tag.strip_prefix("HP:i:") {
                if let Ok(h) = v.parse::<u8>() {
                    if h == 1 || h == 2 {
                        hp_tag = Some(h);
                    }
                }
            } else if let Some(v) = tag.strip_prefix("SA:Z:") {
                sa_tag = Some(v.to_string());
            }
        }
        let seq = if seq_s == "*" {
            Vec::new()
        } else {
            seq_s.bytes().map(|b| b.to_ascii_uppercase()).collect()
        };
        let qual = if include_qual && qual_s != "*" && qual_s.len() == seq.len() {
            qual_s.bytes().map(|b| b.saturating_sub(33).min(93)).collect()
        } else {
            Vec::new()
        };
        on_record(
            &contigs,
            BamRecord {
                qname: qname.to_string(),
                ref_id: tid,
                pos,
                ref_end,
                flag,
                mapq,
                cigar,
                seq,
                qual,
                ph_tag,
                hn_tag,
                nm_tag,
                as_tag,
                hp_tag,
                sa_tag,
            },
        )?;
    }
    Ok(contigs)
}

/// Read one contig of an uncompressed FASTA by seeking through `<path>.fai`. Returns `None` when
/// the index is missing, older than the FASTA, or does not describe this contig exactly, so the
/// caller can fall back to a full scan.
fn load_fasta_contig_by_fai(path: &Path, chrom: &str) -> io::Result<Option<Vec<u8>>> {
    let mut fai = path.as_os_str().to_owned();
    fai.push(".fai");
    let Ok(text) = std::fs::read_to_string(&fai) else {
        return Ok(None);
    };
    let mtime = |p: &Path| std::fs::metadata(p).and_then(|m| m.modified()).ok();
    if mtime(Path::new(&fai)) < mtime(path) {
        return Ok(None);
    }
    let Some(f) = text
        .lines()
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .find(|f| f.len() >= 5 && f[0] == chrom)
    else {
        return Ok(None);
    };
    let nums: Vec<usize> = f[1..5].iter().filter_map(|x| x.parse().ok()).collect();
    let &[len, offset, line_bases, line_width] = nums.as_slice() else {
        return Ok(None);
    };
    if len == 0 || line_bases == 0 || line_width <= line_bases {
        return Ok(None);
    }
    let raw_len = len + (len - 1) / line_bases * (line_width - line_bases);
    let mut file = File::open(path)?;
    file.seek(SeekFrom::Start(offset as u64))?;
    let mut raw = vec![0u8; raw_len];
    if file.read_exact(&mut raw).is_err() {
        return Ok(None);
    }
    let mut seq = Vec::with_capacity(len);
    for line in raw.chunks(line_width) {
        seq.extend_from_slice(&line[..line.len().min(line_bases)]);
    }
    if seq.len() != len || seq.iter().any(|b| !b.is_ascii_graphic() || *b == b'>') {
        return Ok(None);
    }
    seq.make_ascii_uppercase();
    Ok(Some(seq))
}

/// Load reference FASTA contigs into uppercase ASCII byte buffers.
/// If `only_chrom` is `Some(c)`, skips storing other contigs to keep RAM tiny.
pub fn load_fasta(path: &Path, only_chrom: Option<&str>) -> io::Result<HashMap<String, Vec<u8>>> {
    let mut f = File::open(path).map_err(|e| {
        io::Error::new(
            e.kind(),
            format!("cannot open reference FASTA '{}': {}", path.display(), e),
        )
    })?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    drop(f);

    if let (Some(chrom), true) = (only_chrom, magic != GZ_MAGIC) {
        if let Some(seq) = load_fasta_contig_by_fai(path, chrom)? {
            return Ok(HashMap::from([(chrom.to_string(), seq)]));
        }
    }

    let reader: Box<dyn BufRead> = if n >= 2 && magic == GZ_MAGIC {
        let f2 = BufReader::with_capacity(1 << 20, File::open(path)?);
        Box::new(BufReader::with_capacity(
            1 << 20,
            flate2::bufread::MultiGzDecoder::new(f2),
        ))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, File::open(path)?))
    };

    let mut out: HashMap<String, Vec<u8>> = HashMap::new();
    let mut cur_name: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::new();
    let mut keep = false;

    for line_res in reader.lines() {
        let line = line_res?;
        if let Some(rest) = line.strip_prefix('>') {
            if keep {
                if let Some(name) = cur_name.take() {
                    out.insert(name, std::mem::take(&mut cur_seq));
                }
            }
            let name = rest.split_whitespace().next().unwrap_or("").to_string();
            keep = only_chrom.map(|c| c == name).unwrap_or(true);
            cur_name = Some(name);
            cur_seq.clear();
        } else if keep {
            cur_seq.extend(line.trim_end().bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    if keep {
        if let Some(name) = cur_name {
            out.insert(name, cur_seq);
        }
    }
    Ok(out)
}
