//! Sorted, indexed BAM output for `tagalign align -o out.bam`, so that no other tool is needed
//! between alignment and calling.
//!
//! SAM records are packed into BAM records and sorted in memory. When they outgrow `RUN_BYTES`
//! they are saved beside the output as a sorted run. At the end the runs are merged into the BAM
//! file, and the `.bai` index is built on the way.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap, HashMap, VecDeque};
use std::fs::{self, File};
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{sync_channel, Receiver};
use std::thread;

use rayon::prelude::*;

use crate::bgzf::{bgzf_block, BGZF_EOF, BLOCK};

/// Packed records held in memory before a sorted run is saved.
const RUN_BYTES: usize = 2 << 30;
/// Records are saved to a run in pieces of about this size, compressed one by one.
const FRAME_BYTES: usize = 4 << 20;
/// BGZF blocks compressed together.
const BLOCKS_PER_BATCH: usize = 256;
/// Bin of a record without a position, as htslib writes it.
const UNMAPPED_BIN: u16 = 4680;
/// Bin that holds the record counts of a reference in a `.bai` file.
const COUNTS_BIN: u32 = 37450;
/// Operations a BAM record can hold in its own CIGAR field.
const MAX_CIGAR_OPS: usize = 65535;

fn bad(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

/// Smallest bin that holds `[beg, end)`.
fn reg2bin(beg: u32, end: u32) -> u16 {
    let end = end - 1;
    for (shift, first) in [(14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)] {
        if beg >> shift == end >> shift {
            return (first + (beg >> shift)) as u16;
        }
    }
    0
}

/// `(packed operations, reference bases covered)` of a CIGAR string.
fn parse_cigar(text: &str) -> Option<(Vec<u32>, u32)> {
    let mut ops = Vec::new();
    let (mut len, mut ref_len) = (0u32, 0u32);
    if text == "*" {
        return Some((ops, 0));
    }
    for b in text.bytes() {
        if b.is_ascii_digit() {
            len = len.checked_mul(10)?.checked_add((b - b'0') as u32)?;
            continue;
        }
        let op = b"MIDNSHP=X".iter().position(|&o| o == b)? as u32;
        if len >= 1 << 28 {
            return None;
        }
        if matches!(op, 0 | 2 | 3 | 7 | 8) {
            ref_len += len;
        }
        ops.push(len << 4 | op);
        len = 0;
    }
    Some((ops, ref_len))
}

fn push_int_tag(value: i64, out: &mut Vec<u8>) -> Option<()> {
    match value {
        -128..=-1 => out.extend([b'c', value as i8 as u8]),
        0..=255 => out.extend([b'C', value as u8]),
        -32768..=-129 => (out.push(b's'), out.extend((value as i16).to_le_bytes())).1,
        256..=65535 => (out.push(b'S'), out.extend((value as u16).to_le_bytes())).1,
        _ if value < 0 => (out.push(b'i'), out.extend(i32::try_from(value).ok()?.to_le_bytes())).1,
        _ => (out.push(b'I'), out.extend(u32::try_from(value).ok()?.to_le_bytes())).1,
    }
    Some(())
}

/// Pack one `TAG:TYPE:VALUE` field.
fn push_tag(field: &str, out: &mut Vec<u8>) -> Option<()> {
    let b = field.as_bytes();
    if b.len() < 5 || b[2] != b':' || b[4] != b':' {
        return None;
    }
    let value = &field[5..];
    out.extend(&b[..2]);
    match b[3] {
        b'i' => push_int_tag(value.parse().ok()?, out)?,
        b'A' if value.len() == 1 => out.extend([b'A', value.as_bytes()[0]]),
        b'f' => (out.push(b'f'), out.extend(value.parse::<f32>().ok()?.to_le_bytes())).1,
        kind @ (b'Z' | b'H') => {
            out.push(kind);
            out.extend(value.as_bytes());
            out.push(0);
        }
        b'B' => {
            let mut items = value.split(',');
            let kind = items.next()?.bytes().next()?;
            let items: Vec<&str> = items.collect();
            out.extend([b'B', kind]);
            out.extend((items.len() as u32).to_le_bytes());
            for item in items {
                match kind {
                    b'c' => out.extend(item.parse::<i8>().ok()?.to_le_bytes()),
                    b'C' => out.extend(item.parse::<u8>().ok()?.to_le_bytes()),
                    b's' => out.extend(item.parse::<i16>().ok()?.to_le_bytes()),
                    b'S' => out.extend(item.parse::<u16>().ok()?.to_le_bytes()),
                    b'i' => out.extend(item.parse::<i32>().ok()?.to_le_bytes()),
                    b'I' => out.extend(item.parse::<u32>().ok()?.to_le_bytes()),
                    b'f' => out.extend(item.parse::<f32>().ok()?.to_le_bytes()),
                    _ => return None,
                }
            }
        }
        _ => return None,
    }
    Some(())
}

/// Append one SAM line to `out` as a BAM record, with its length in front.
fn push_record(line: &str, tids: &HashMap<String, i32>, out: &mut Vec<u8>) -> Option<()> {
    let mut cols = line.split('\t');
    let name = cols.next()?;
    let flag: u16 = cols.next()?.parse().ok()?;
    let tid_of = |name: &str| if name == "*" { Some(-1) } else { tids.get(name).copied() };
    let tid = tid_of(cols.next()?)?;
    let pos = cols.next()?.parse::<i32>().ok()? - 1;
    let mapq: u8 = cols.next()?.parse().ok()?;
    let (mut cigar, ref_len) = parse_cigar(cols.next()?)?;
    let mate_tid = match cols.next()? {
        "=" => tid,
        mate => tid_of(mate)?,
    };
    let mate_pos = cols.next()?.parse::<i32>().ok()? - 1;
    let insert: i32 = cols.next()?.parse().ok()?;
    let seq = Some(cols.next()?).filter(|s| *s != "*").unwrap_or("").as_bytes();
    let qual = Some(cols.next()?).filter(|q| *q != "*").unwrap_or("").as_bytes();
    if name.is_empty() || name.len() > 254 || !(qual.is_empty() || qual.len() == seq.len()) {
        return None;
    }
    let bin = if tid < 0 || pos < 0 {
        UNMAPPED_BIN
    } else {
        reg2bin(pos as u32, pos as u32 + ref_len.max(1))
    };
    // A CIGAR too long for its field goes into the CG tag, behind a placeholder.
    let long_cigar = (cigar.len() > MAX_CIGAR_OPS).then(|| {
        let placeholder = vec![(seq.len() as u32) << 4 | 4, ref_len << 4 | 3];
        std::mem::replace(&mut cigar, placeholder)
    });

    let start = out.len();
    out.extend([0; 4]);
    out.extend(tid.to_le_bytes());
    out.extend(pos.to_le_bytes());
    out.extend([name.len() as u8 + 1, mapq]);
    out.extend(bin.to_le_bytes());
    out.extend((cigar.len() as u16).to_le_bytes());
    out.extend(flag.to_le_bytes());
    out.extend((seq.len() as u32).to_le_bytes());
    out.extend(mate_tid.to_le_bytes());
    out.extend(mate_pos.to_le_bytes());
    out.extend(insert.to_le_bytes());
    out.extend(name.as_bytes());
    out.push(0);
    cigar.iter().for_each(|op| out.extend(op.to_le_bytes()));
    let code = |base: u8| b"=ACMGRSVTWYHKDBN".iter().position(|&c| c == base.to_ascii_uppercase()).unwrap_or(15) as u8;
    out.extend(seq.chunks(2).map(|pair| code(pair[0]) << 4 | pair.get(1).map_or(0, |&b| code(b))));
    if qual.is_empty() {
        out.resize(out.len() + seq.len(), 0xff);
    } else {
        out.extend(qual.iter().map(|q| q.saturating_sub(33)));
    }
    for field in cols {
        push_tag(field, out)?;
    }
    if let Some(ops) = long_cigar {
        out.extend(b"CGBI");
        out.extend((ops.len() as u32).to_le_bytes());
        ops.iter().for_each(|op| out.extend(op.to_le_bytes()));
    }
    let len = (out.len() - start - 4) as u32;
    out[start..start + 4].copy_from_slice(&len.to_le_bytes());
    Some(())
}

fn le_i32(bytes: &[u8], at: usize) -> i32 {
    i32::from_le_bytes(bytes[at..at + 4].try_into().unwrap())
}

/// What sorting and indexing need from a packed record (without its length in front).
struct Core {
    tid: i32,
    pos: i32,
    flag: u16,
}

impl Core {
    fn of(record: &[u8]) -> Self {
        Self {
            tid: le_i32(record, 0),
            pos: le_i32(record, 4),
            flag: u16::from_le_bytes([record[14], record[15]]),
        }
    }

    /// The order of `samtools sort`: reference, position, strand; no position goes last.
    fn sort_key(&self) -> u64 {
        (self.tid as u32 as u64) << 32 | ((self.pos + 1) as u32 as u64) << 1 | (self.flag >> 4 & 1) as u64
    }

    /// Reference bases `[beg, end)` of the record.
    fn span(&self, record: &[u8]) -> (u32, u32) {
        let n_cigar = u16::from_le_bytes([record[12], record[13]]) as usize;
        let cigar_at = 32 + record[8] as usize;
        let ref_len: u32 = (0..n_cigar)
            .map(|i| u32::from_le_bytes(record[cigar_at + 4 * i..cigar_at + 4 * i + 4].try_into().unwrap()))
            .filter(|op| matches!(op & 0xf, 0 | 2 | 3 | 7 | 8))
            .map(|op| op >> 4)
            .sum();
        (self.pos as u32, self.pos as u32 + ref_len.max(1))
    }
}

/// The `.bai` entries of one reference.
#[derive(Default)]
struct RefIndex {
    bins: BTreeMap<u32, Vec<(u64, u64)>>,
    linear: Vec<u64>,
    file_span: Option<(u64, u64)>,
    mapped: u64,
    unmapped: u64,
}

impl RefIndex {
    fn add(&mut self, bin: u32, (beg, end): (u32, u32), is_mapped: bool, (start, stop): (u64, u64)) {
        let chunks = self.bins.entry(bin).or_default();
        match chunks.last_mut() {
            Some(last) if last.1 == start => last.1 = stop,
            _ => chunks.push((start, stop)),
        }
        for window in (beg >> 14)..=((end - 1) >> 14) {
            if self.linear.len() <= window as usize {
                self.linear.resize(window as usize + 1, u64::MAX);
            }
            let slot = &mut self.linear[window as usize];
            *slot = start.min(*slot);
        }
        self.file_span = Some((self.file_span.map_or(start, |s| s.0), stop));
        *(if is_mapped { &mut self.mapped } else { &mut self.unmapped }) += 1;
    }

    fn write(mut self, out: &mut Vec<u8>) {
        let Some(file_span) = self.file_span else {
            out.extend([0; 8]);
            return;
        };
        // A window without records points to the next one that has some.
        for i in (1..self.linear.len()).rev() {
            if self.linear[i - 1] == u64::MAX {
                self.linear[i - 1] = self.linear[i];
            }
        }
        self.bins.insert(COUNTS_BIN, vec![file_span, (self.mapped, self.unmapped)]);
        out.extend((self.bins.len() as u32).to_le_bytes());
        for (bin, chunks) in &self.bins {
            out.extend(bin.to_le_bytes());
            out.extend((chunks.len() as u32).to_le_bytes());
            chunks.iter().for_each(|(a, b)| (out.extend(a.to_le_bytes()), out.extend(b.to_le_bytes())).1);
        }
        out.extend((self.linear.len() as u32).to_le_bytes());
        self.linear.iter().for_each(|v| out.extend(v.to_le_bytes()));
    }
}

/// A record that is written but whose BGZF blocks are not: its place in the file is not known yet.
struct Unplaced {
    core: Core,
    bin: u32,
    span: (u32, u32),
    /// Uncompressed bytes of the file before and after the record.
    start: u64,
    end: u64,
}

/// A BAM file under construction, with its index.
struct BamFile {
    file: BufWriter<File>,
    pending: Vec<u8>,
    /// File offset of every block written so far, then of the end.
    offsets: Vec<u64>,
    written: u64,
    unplaced: VecDeque<Unplaced>,
    n_ref: usize,
    /// The finished part of the `.bai` file, and the reference being added to it.
    bai: Vec<u8>,
    tid: usize,
    current: RefIndex,
    no_position: u64,
}

impl BamFile {
    fn create(path: &Path, header: &[u8], n_ref: usize) -> io::Result<Self> {
        let mut bai = b"BAI\x01".to_vec();
        bai.extend((n_ref as u32).to_le_bytes());
        Ok(Self {
            file: BufWriter::with_capacity(1 << 20, File::create(path)?),
            pending: header.to_vec(),
            offsets: vec![0],
            written: header.len() as u64,
            unplaced: VecDeque::new(),
            n_ref,
            bai,
            tid: 0,
            current: RefIndex::default(),
            no_position: 0,
        })
    }

    /// `record` comes with its length in front, and in sorted order.
    fn push(&mut self, record: &[u8]) -> io::Result<()> {
        let core = Core::of(&record[4..]);
        let (span, bin) = (core.span(&record[4..]), u16::from_le_bytes([record[14], record[15]]) as u32);
        let start = self.written;
        self.pending.extend_from_slice(record);
        self.written += record.len() as u64;
        self.unplaced.push_back(Unplaced { core, bin, span, start, end: self.written });
        if self.pending.len() >= BLOCK * BLOCKS_PER_BATCH {
            self.flush_blocks(false)?;
        }
        Ok(())
    }

    fn flush_blocks(&mut self, all: bool) -> io::Result<()> {
        let n = if all { self.pending.len() } else { self.pending.len() / BLOCK * BLOCK };
        let blocks: Vec<Vec<u8>> =
            self.pending[..n].par_chunks(BLOCK).map(bgzf_block).collect::<io::Result<_>>()?;
        for b in blocks {
            self.file.write_all(&b)?;
            self.offsets.push(self.offsets[self.offsets.len() - 1] + b.len() as u64);
        }
        self.pending.drain(..n);
        let known = (self.offsets.len() - 1) as u64 * BLOCK as u64;
        while self.unplaced.front().is_some_and(|r| all || r.end <= known) {
            let r = self.unplaced.pop_front().unwrap();
            let place = (self.voffset(r.start), self.voffset(r.end));
            self.index(r, place);
        }
        Ok(())
    }

    /// BGZF virtual offset of uncompressed byte `at` of the file.
    fn voffset(&self, at: u64) -> u64 {
        self.offsets[(at / BLOCK as u64) as usize] << 16 | at % BLOCK as u64
    }

    fn index(&mut self, r: Unplaced, place: (u64, u64)) {
        if r.core.tid < 0 || r.core.pos < 0 {
            self.no_position += 1;
            return;
        }
        while self.tid < r.core.tid as usize {
            std::mem::take(&mut self.current).write(&mut self.bai);
            self.tid += 1;
        }
        self.current.add(r.bin, r.span, r.core.flag & 4 == 0, place);
    }

    fn finish(mut self, bai_path: &Path) -> io::Result<()> {
        self.flush_blocks(true)?;
        self.file.write_all(&BGZF_EOF)?;
        self.file.flush()?;
        for _ in self.tid..self.n_ref {
            std::mem::take(&mut self.current).write(&mut self.bai);
        }
        self.bai.extend(self.no_position.to_le_bytes());
        fs::write(bai_path, &self.bai)
    }
}

/// A saved run, read back in order by a thread of its own.
struct Run {
    frames: Receiver<io::Result<Vec<u8>>>,
    frame: Vec<u8>,
    /// The current record is `frame[at..next]`, with its length in front.
    at: usize,
    next: usize,
}

impl Run {
    fn open(path: &Path) -> io::Result<Self> {
        let mut file = BufReader::with_capacity(1 << 20, File::open(path)?);
        let (tx, frames) = sync_channel(1);
        thread::spawn(move || loop {
            let mut len = [0; 4];
            let frame = match file.read_exact(&mut len) {
                Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => return,
                Err(e) => Err(e),
                Ok(()) => {
                    let mut frame = Vec::new();
                    let packed = (&mut file).take(u32::from_le_bytes(len) as u64);
                    flate2::read::DeflateDecoder::new(packed).read_to_end(&mut frame).map(|_| frame)
                }
            };
            if frame.is_err() | tx.send(frame).is_err() {
                return;
            }
        });
        Ok(Self { frames, frame: Vec::new(), at: 0, next: 0 })
    }

    /// Move to the next record and return its sort key, or `None` at the end.
    fn advance(&mut self) -> io::Result<Option<u64>> {
        if self.next == self.frame.len() {
            let Ok(frame) = self.frames.recv() else {
                return Ok(None);
            };
            (self.frame, self.next) = (frame?, 0);
        }
        self.at = self.next;
        self.next += 4 + le_i32(&self.frame, self.at) as usize;
        Ok(Some(Core::of(&self.frame[self.at + 4..]).sort_key()))
    }

    fn record(&self) -> &[u8] {
        &self.frame[self.at..self.next]
    }
}

/// Collects SAM records and writes them as a sorted BAM file with a `.bai` index.
pub struct BamSorter {
    path: PathBuf,
    header: Vec<u8>,
    tids: HashMap<String, i32>,
    /// Packed records, each with its length in front.
    records: Vec<u8>,
    /// `(sort key, offset in records)`, in the order of arrival.
    order: Vec<(u64, usize)>,
    run_bytes: usize,
    run_dir: PathBuf,
    runs: Vec<PathBuf>,
}

impl BamSorter {
    /// `sam_header` is the header as SAM text; its sort order is replaced.
    pub fn create(path: &Path, sam_header: &str) -> io::Result<Self> {
        let text = sam_header.replacen("SO:unsorted", "SO:coordinate", 1);
        let mut refs = Vec::new();
        let mut tids = HashMap::new();
        for line in text.lines().filter(|l| l.starts_with("@SQ\t")) {
            let field = |key: &str| line.split('\t').find_map(|f| f.strip_prefix(key));
            let (Some(name), Some(len)) = (field("SN:"), field("LN:").and_then(|l| l.parse::<u32>().ok())) else {
                return Err(bad(format!("malformed header line: {line}")));
            };
            tids.insert(name.to_string(), tids.len() as i32);
            refs.extend((name.len() as u32 + 1).to_le_bytes());
            refs.extend(name.as_bytes());
            refs.push(0);
            refs.extend(len.to_le_bytes());
        }
        let mut header = b"BAM\x01".to_vec();
        header.extend((text.len() as u32).to_le_bytes());
        header.extend(text.as_bytes());
        header.extend((tids.len() as u32).to_le_bytes());
        header.extend(refs);
        // Fail now, not after the alignment, if the folder cannot be written to.
        File::create(Self::part_path(path))
            .map_err(|e| io::Error::new(e.kind(), format!("cannot write '{}': {e}", path.display())))?;
        Ok(Self {
            path: path.to_path_buf(),
            header,
            tids,
            records: Vec::new(),
            order: Vec::new(),
            run_bytes: RUN_BYTES,
            run_dir: PathBuf::from(format!("{}.sort.tmp", path.display())),
            runs: Vec::new(),
        })
    }

    /// The file is written under this name and renamed when it is complete.
    fn part_path(path: &Path) -> PathBuf {
        PathBuf::from(format!("{}.part", path.display()))
    }

    /// Add SAM records; each string holds whole lines.
    pub fn push(&mut self, sam: &[String]) -> io::Result<()> {
        let tids = &self.tids;
        let packed: Vec<Vec<u8>> = sam
            .par_iter()
            .map(|text| {
                let mut out = Vec::with_capacity(text.len());
                for line in text.lines() {
                    push_record(line, tids, &mut out).ok_or_else(|| {
                        let start: String = line.chars().take(200).collect();
                        bad(format!("cannot write this alignment as BAM: {start}"))
                    })?;
                }
                Ok(out)
            })
            .collect::<io::Result<_>>()?;
        for records in packed {
            let mut at = 0;
            while at < records.len() {
                let key = Core::of(&records[at + 4..]).sort_key();
                self.order.push((key, self.records.len() + at));
                at += 4 + le_i32(&records, at) as usize;
            }
            self.records.extend(records);
            if self.records.len() >= self.run_bytes {
                self.save_run()?;
            }
        }
        Ok(())
    }

    fn record(&self, at: usize) -> &[u8] {
        &self.records[at..at + 4 + le_i32(&self.records, at) as usize]
    }

    /// Sort what is in memory; records with equal keys keep the order of arrival.
    fn sort(&mut self) {
        self.order.par_sort_by_key(|&(key, _)| key);
    }

    fn save_run(&mut self) -> io::Result<()> {
        self.sort();
        fs::create_dir_all(&self.run_dir)?;
        let path = self.run_dir.join(format!("{}.run", self.runs.len()));
        let mut file = BufWriter::with_capacity(1 << 20, File::create(&path)?);
        self.runs.push(path);
        let mut frames: Vec<&[(u64, usize)]> = Vec::new();
        let (mut first, mut bytes) = (0, 0);
        for (i, &(_, at)) in self.order.iter().enumerate() {
            bytes += self.record(at).len();
            if bytes >= FRAME_BYTES || i + 1 == self.order.len() {
                frames.push(&self.order[first..=i]);
                (first, bytes) = (i + 1, 0);
            }
        }
        for group in frames.chunks(32) {
            let packed: Vec<Vec<u8>> = group
                .par_iter()
                .map(|frame| {
                    let mut enc = flate2::write::DeflateEncoder::new(Vec::new(), flate2::Compression::fast());
                    frame.iter().try_for_each(|&(_, at)| enc.write_all(self.record(at)))?;
                    enc.finish()
                })
                .collect::<io::Result<_>>()?;
            for frame in packed {
                file.write_all(&(frame.len() as u32).to_le_bytes())?;
                file.write_all(&frame)?;
            }
        }
        file.flush()?;
        self.records.clear();
        self.order.clear();
        Ok(())
    }

    /// Write the BAM file and its index. Returns the number of records.
    pub fn finish(mut self) -> io::Result<u64> {
        let part = Self::part_path(&self.path);
        let mut out = BamFile::create(&part, &self.header, self.tids.len())?;
        let mut n = 0u64;
        if self.runs.is_empty() {
            self.sort();
            for &(_, at) in &self.order {
                out.push(self.record(at))?;
            }
            n = self.order.len() as u64;
        } else {
            if !self.order.is_empty() {
                self.save_run()?;
            }
            self.records = Vec::new();
            let mut runs: Vec<Run> = self.runs.iter().map(|p| Run::open(p)).collect::<io::Result<_>>()?;
            // Equal keys leave in the order of the runs, which is the order of arrival.
            let mut heap = BinaryHeap::new();
            for (i, run) in runs.iter_mut().enumerate() {
                heap.extend(run.advance()?.map(|key| Reverse((key, i))));
            }
            while let Some(Reverse((_, i))) = heap.pop() {
                out.push(runs[i].record())?;
                n += 1;
                heap.extend(runs[i].advance()?.map(|key| Reverse((key, i))));
            }
        }
        out.finish(&PathBuf::from(format!("{}.bai", self.path.display())))?;
        fs::rename(&part, &self.path)?;
        Ok(n)
    }
}

impl Drop for BamSorter {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.run_dir);
        let _ = fs::remove_file(Self::part_path(&self.path));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam::{load_alignments, read_bam_header_info, RegionFilter};

    const HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c1\tLN:5000000\n@SQ\tSN:c2\tLN:900\n";

    fn sam(name: &str, flag: u16, chrom: &str, pos: u32, cigar: &str, len: usize) -> String {
        let seq: String = (0..len).map(|i| b"ACGT"[(i * 7 + pos as usize) % 4] as char).collect();
        format!("{name}\t{flag}\t{chrom}\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\t{}\tNM:i:300\thn:i:-2\tph:Z:x\n", "I".repeat(len))
    }

    fn sorter(name: &str, run_bytes: usize) -> BamSorter {
        let path = std::env::temp_dir().join(format!("tagalign_bam_out_{}_{name}.bam", std::process::id()));
        let mut s = BamSorter::create(&path, HEADER).unwrap();
        s.run_bytes = run_bytes;
        s
    }

    #[test]
    fn test_record_fields_and_tags() {
        let tids = HashMap::from([("c2".to_string(), 1)]);
        let mut rec = Vec::new();
        let line = "r\t16\tc2\t101\t7\t2S3=1X2D1I\t*\t0\t0\tACGTACN\tIIIIII!\tNM:i:-3\tXB:B:S,1,700\tXA:A:q";
        push_record(line, &tids, &mut rec).unwrap();
        assert_eq!(le_i32(&rec, 0) as usize, rec.len() - 4);
        let core = Core::of(&rec[4..]);
        assert_eq!((core.tid, core.pos, core.flag), (1, 100, 16));
        assert_eq!(core.span(&rec[4..]), (100, 106));
        assert_eq!(core.sort_key(), 1 << 32 | 101 << 1 | 1);
        let tail = &rec[4 + 32 + 2 + 5 * 4..];
        assert_eq!(&tail[..4], [0x12, 0x48, 0x12, 0xf0]);
        assert_eq!(&tail[4..11], [40, 40, 40, 40, 40, 40, 0]);
        assert_eq!(&tail[11..], b"NMc\xfdXBBS\x02\0\0\0\x01\0\xbc\x02XAAq");
        assert!(push_record("r\t0\tc9\t1\t0\t1=\t*\t0\t0\tA\tI", &tids, &mut rec).is_none());
        assert!(push_record("r\t0\tc2\t1\t0\t1Q\t*\t0\t0\tA\tI", &tids, &mut rec).is_none());
    }

    #[test]
    fn test_long_cigar_goes_into_a_tag() {
        let tids = HashMap::from([("c1".to_string(), 0)]);
        let cigar = "1=1X".repeat(40_000);
        let mut rec = Vec::new();
        push_record(&sam("long", 0, "c1", 10, &cigar, 80_000), &tids, &mut rec).unwrap();
        let body = &rec[4..];
        assert_eq!(u16::from_le_bytes([body[12], body[13]]), 2);
        assert_eq!(Core::of(body).span(body), (9, 80_009));
        let cigar_at = 32 + body[8] as usize;
        assert_eq!(le_i32(body, cigar_at), 80_000 << 4 | 4);
        assert_eq!(le_i32(body, cigar_at + 4), 80_000 << 4 | 3);
    }

    /// Sort in memory and through saved runs; both must read back sorted, complete and indexed.
    #[test]
    fn test_sorted_bam_reads_back_and_index_finds_regions() {
        let mut lines = Vec::new();
        for i in 0..3000u32 {
            let pos = (i * 7919) % 4_000_000 + 1;
            lines.push(sam(&format!("r{i}"), if i % 3 == 0 { 16 } else { 0 }, "c1", pos, "900=", 900));
        }
        lines.push(sam("tie_b", 0, "c2", 5, "9=", 9));
        lines.push(sam("tie_a", 0, "c2", 5, "9=", 9));
        lines.push("none\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n".to_string());
        let mut bytes = Vec::new();
        for (name, run_bytes) in [("memory", usize::MAX), ("runs", 400_000)] {
            let mut s = sorter(name, run_bytes);
            let path = s.path.clone();
            lines.chunks(100).for_each(|c| s.push(&[c.concat()]).unwrap());
            assert_eq!(s.runs.is_empty(), name == "memory");
            assert_eq!(s.finish().unwrap(), 3003);

            let (contigs, sorted) = read_bam_header_info(&path).unwrap();
            assert!(sorted && contigs.len() == 2 && contigs[1].len == 900);
            let (_, all) = load_alignments(&path, None, 0, 0).unwrap();
            assert_eq!(all.len(), 3002);
            assert!(all.windows(2).all(|w| (w[0].ref_id, w[0].pos) <= (w[1].ref_id, w[1].pos)));
            let ties: Vec<&str> = all.iter().filter(|r| r.ref_id == 1).map(|r| r.qname.as_str()).collect();
            assert_eq!(ties, ["tie_b", "tie_a"]);
            let read = &all[all.len() - 3];
            assert_eq!((read.nm_tag, read.hn_tag, read.ph_tag.as_deref()), (Some(300), Some(-2), Some("x")));

            for (lo, hi) in [(0u32, 1000), (1_234_000, 1_300_000), (3_990_000, 5_000_000)] {
                let region = RegionFilter { chrom: "c1".to_string(), start: lo, end: hi };
                let (_, found) = load_alignments(&path, Some(&region), 0, 0).unwrap();
                let want = all.iter().filter(|r| r.ref_id == 0 && r.pos < hi && r.ref_end > lo).count();
                assert!(want > 0 && found.len() == want, "{lo}-{hi}: {} of {want}", found.len());
            }
            assert!(!s_exists(&path, ".part") && !s_exists(&path, ".sort.tmp"));
            let this = fs::read(&path).unwrap();
            assert!(bytes.is_empty() || bytes == this, "runs and memory give different files");
            bytes = this;
            fs::remove_file(format!("{}.bai", path.display())).unwrap();
            fs::remove_file(path).unwrap();
        }
    }

    fn s_exists(path: &Path, suffix: &str) -> bool {
        Path::new(&format!("{}{suffix}", path.display())).exists()
    }
}
