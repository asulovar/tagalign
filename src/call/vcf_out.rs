//! VCF output: plain text, or BGZF with a tabix index when the file name ends in `.gz`.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use rayon::prelude::*;

use crate::bgzf::{bgzf_block, BGZF_EOF, BLOCK};

/// Blocks compressed together.
const BLOCKS_PER_BATCH: usize = 256;

/// Text bytes `[start, end)` hold a record of contig `tid` over reference bases `[beg, stop)`.
struct Entry {
    tid: usize,
    beg: u32,
    stop: u32,
    start: u64,
    end: u64,
}

struct Bgzf {
    path: PathBuf,
    file: BufWriter<File>,
    pending: Vec<u8>,
    /// File offset of every block written so far, then of the end.
    offsets: Vec<u64>,
    text_len: u64,
    names: Vec<String>,
    entries: Vec<Entry>,
}

impl Bgzf {
    fn flush_blocks(&mut self, all: bool) -> io::Result<()> {
        let n = if all { self.pending.len() } else { self.pending.len() / BLOCK * BLOCK };
        let blocks: Vec<Vec<u8>> =
            self.pending[..n].par_chunks(BLOCK).map(bgzf_block).collect::<io::Result<_>>()?;
        for b in blocks {
            self.file.write_all(&b)?;
            self.offsets.push(self.offsets[self.offsets.len() - 1] + b.len() as u64);
        }
        self.pending.drain(..n);
        Ok(())
    }

    fn push(&mut self, text: &str) -> io::Result<()> {
        self.pending.extend_from_slice(text.as_bytes());
        self.text_len += text.len() as u64;
        if self.pending.len() >= BLOCK * BLOCKS_PER_BATCH {
            self.flush_blocks(false)?;
        }
        Ok(())
    }

    /// BGZF virtual offset of byte `at` of the text.
    fn voffset(&self, at: u64) -> u64 {
        self.offsets[(at / BLOCK as u64) as usize] << 16 | at % BLOCK as u64
    }

    fn tabix_index(&self) -> Vec<u8> {
        let mut idx = b"TBI\x01".to_vec();
        let names: Vec<u8> = self.names.iter().flat_map(|n| [n.as_bytes(), b"\0"].concat()).collect();
        // Format VCF, columns of name and position, no end column, comment character, no skipped lines.
        for v in [self.names.len() as i32, 2, 1, 2, 0, '#' as i32, 0, names.len() as i32] {
            idx.extend(v.to_le_bytes());
        }
        idx.extend(names);
        for tid in 0..self.names.len() {
            let mut bins: BTreeMap<u32, Vec<(u64, u64)>> = BTreeMap::new();
            let mut linear: Vec<u64> = Vec::new();
            let lo = self.entries.partition_point(|e| e.tid < tid);
            for e in self.entries[lo..].iter().take_while(|e| e.tid == tid) {
                let (start, end) = (self.voffset(e.start), self.voffset(e.end));
                let chunks = bins.entry(reg2bin(e.beg, e.stop)).or_default();
                match chunks.last_mut() {
                    Some(last) if last.1 >> 16 == start >> 16 || last.1 == start => last.1 = end,
                    _ => chunks.push((start, end)),
                }
                for w in (e.beg >> 14)..=((e.stop - 1) >> 14) {
                    if linear.len() <= w as usize {
                        linear.resize(w as usize + 1, u64::MAX);
                    }
                    let slot = &mut linear[w as usize];
                    *slot = start.min(*slot);
                }
            }
            // A window without records points to the next one that has some.
            for i in (1..linear.len()).rev() {
                if linear[i - 1] == u64::MAX {
                    linear[i - 1] = linear[i];
                }
            }
            idx.extend((bins.len() as i32).to_le_bytes());
            for (bin, chunks) in &bins {
                idx.extend(bin.to_le_bytes());
                idx.extend((chunks.len() as i32).to_le_bytes());
                for (a, b) in chunks {
                    idx.extend(a.to_le_bytes());
                    idx.extend(b.to_le_bytes());
                }
            }
            idx.extend((linear.len() as i32).to_le_bytes());
            linear.iter().for_each(|v| idx.extend(v.to_le_bytes()));
        }
        idx
    }

    fn finish(mut self) -> io::Result<()> {
        self.flush_blocks(true)?;
        self.file.write_all(&BGZF_EOF)?;
        self.file.flush()?;
        let tbi = PathBuf::from(format!("{}.tbi", self.path.display()));
        let mut out = File::create(tbi)?;
        let index = self.tabix_index();
        for b in index.par_chunks(BLOCK).map(bgzf_block).collect::<io::Result<Vec<_>>>()? {
            out.write_all(&b)?;
        }
        out.write_all(&BGZF_EOF)
    }
}

/// Smallest bin of the UCSC binning scheme that holds `[beg, end)`.
fn reg2bin(beg: u32, end: u32) -> u32 {
    let end = end - 1;
    for (shift, first) in [(14, 4681), (17, 585), (20, 73), (23, 9), (26, 1)] {
        if beg >> shift == end >> shift {
            return first + (beg >> shift);
        }
    }
    0
}

/// Reference bases `[beg, end)` of a VCF line: `INFO/END` when given, else the REF allele.
pub fn record_span(line: &str) -> Option<(u32, u32)> {
    let mut cols = line.split('\t').skip(1);
    let beg = cols.next()?.parse::<u32>().ok()?.saturating_sub(1);
    let ref_len = cols.nth(1)?.len() as u32;
    let info = cols.nth(3)?;
    let end = info.split(';').find_map(|f| f.strip_prefix("END=")?.parse::<u32>().ok());
    Some((beg, end.filter(|&e| e > beg).unwrap_or(beg + ref_len.max(1))))
}

enum Sink {
    Text(Box<dyn Write + Send>),
    Bgzf(Box<Bgzf>),
}

/// Writes a VCF whose records arrive sorted, one contig after another.
pub struct VcfWriter(Sink);

impl VcfWriter {
    /// `None` writes to standard output.
    pub fn create(path: Option<&Path>) -> io::Result<Self> {
        let Some(path) = path else {
            return Ok(Self(Sink::Text(Box::new(BufWriter::new(io::stdout())))));
        };
        let file = BufWriter::with_capacity(1 << 20, File::create(path)?);
        Ok(Self(if path.extension().is_some_and(|e| e == "gz") {
            Sink::Bgzf(Box::new(Bgzf {
                path: path.to_path_buf(),
                file,
                pending: Vec::new(),
                offsets: vec![0],
                text_len: 0,
                names: Vec::new(),
                entries: Vec::new(),
            }))
        } else {
            Sink::Text(Box::new(file))
        }))
    }

    pub fn header(&mut self, text: &str) -> io::Result<()> {
        match &mut self.0 {
            Sink::Text(w) => w.write_all(text.as_bytes()),
            Sink::Bgzf(b) => b.push(text),
        }
    }

    /// `line` is one record with its line end.
    pub fn record(&mut self, chrom: &str, line: &str) -> io::Result<()> {
        match &mut self.0 {
            Sink::Text(w) => w.write_all(line.as_bytes()),
            Sink::Bgzf(b) => {
                if b.names.last().is_none_or(|n| n != chrom) {
                    b.names.push(chrom.to_string());
                }
                let start = b.text_len;
                b.push(line)?;
                let (beg, stop) =
                    record_span(line).ok_or_else(|| io::Error::other("malformed VCF record"))?;
                b.entries.push(Entry { tid: b.names.len() - 1, beg, stop, start, end: b.text_len });
                Ok(())
            }
        }
    }

    pub fn finish(self) -> io::Result<()> {
        match self.0 {
            Sink::Text(mut w) => w.flush(),
            Sink::Bgzf(b) => b.finish(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read;

    #[test]
    fn test_record_span_and_bins() {
        assert_eq!(record_span("c\t11\t.\tACG\tA\t5\tPASS\t.\tGT\t0/1\n"), Some((10, 13)));
        assert_eq!(record_span("c\t11\t.\tA\t<INV>\t5\tPASS\tSVTYPE=INV;END=90\tGT\t0/1\n"), Some((10, 90)));
        assert_eq!(reg2bin(0, 1), 4681);
        assert_eq!(reg2bin(16_383, 16_385), 585);
        assert_eq!(reg2bin(0, 1 << 29), 0);
    }

    #[test]
    fn test_bgzf_text_and_virtual_offsets() {
        let path = std::env::temp_dir().join(format!("tagalign_vcf_out_{}.vcf.gz", std::process::id()));
        let mut w = VcfWriter::create(Some(&path)).unwrap();
        w.header("##x\n").unwrap();
        let mut want = String::from("##x\n");
        for (chrom, n) in [("c1", 9000u32), ("c2", 500)] {
            for i in 0..n {
                let line = format!("{chrom}\t{}\t.\tA\tG\t9\tPASS\t.\tGT:GQ:DP:AD\t0/1:9:9:{i}\n", i * 100 + 1);
                w.record(chrom, &line).unwrap();
                want.push_str(&line);
            }
        }
        w.finish().unwrap();
        let mut got = String::new();
        flate2::read::MultiGzDecoder::new(File::open(&path).unwrap()).read_to_string(&mut got).unwrap();
        assert_eq!(got, want);
        let tbi = PathBuf::from(format!("{}.tbi", path.display()));
        let mut idx = Vec::new();
        flate2::read::MultiGzDecoder::new(File::open(&tbi).unwrap()).read_to_end(&mut idx).unwrap();
        assert_eq!(&idx[..8], b"TBI\x01\x02\0\0\0");
        std::fs::remove_file(path).unwrap();
        std::fs::remove_file(tbi).unwrap();
    }
}
