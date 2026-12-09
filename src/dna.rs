//! DNA alphabet encoding, reverse complement, and fast FASTQ streaming reader.

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

/// Alphabet size: 0=EOF (unique smallest sentinel), 1=haplotype separator, 2='A', 3='C', 4='G', 5='T', 6='N'
pub const ALPHABET_SIZE: usize = 7;
pub const SYM_EOF: u8 = 0;
pub const SYM_SEP: u8 = 1;

/// Encode ASCII nucleotide byte into 2..=6 (0=EOF, 1=SEP).
#[inline(always)]
pub fn encode_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 2,
        b'C' | b'c' => 3,
        b'G' | b'g' => 4,
        b'T' | b't' => 5,
        _ => 6, // N or ambiguous
    }
}

/// Encode ASCII DNA base into 2-bit value 0..=3, returning None for N/other.
#[allow(dead_code)]
#[inline(always)]
pub fn encode_2bit(b: u8) -> Option<usize> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Complement an ASCII DNA base.
#[inline(always)]
pub fn comp_ascii(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' => b'A',
        _ => b'N',
    }
}

/// Reverse-complement an ASCII DNA sequence.
pub fn revcomp_ascii(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    for &b in seq.iter().rev() {
        out.push(comp_ascii(b));
    }
    out
}

/// Encode an ASCII DNA slice into 2..=6 symbols into `out`.
pub fn encode_seq_into(seq: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(seq.len());
    for &b in seq {
        out.push(encode_base(b));
    }
}

/// Reverse-complement an already-encoded (2..=6) sequence into `out`.
pub fn revcomp_encoded_into(enc: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(enc.len());
    for &c in enc.iter().rev() {
        let rc = match c {
            2 => 5,
            3 => 4,
            4 => 3,
            5 => 2,
            other => other,
        };
        out.push(rc);
    }
}

#[derive(Clone, Debug)]
pub struct FastqRecord {
    pub name: String,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

/// Simple, fast FASTQ reader supporting plain FASTQ files.
pub struct FastqReader {
    reader: BufReader<File>,
    line_buf: Vec<u8>,
}

impl FastqReader {
    pub fn open(path: &Path) -> std::io::Result<Self> {
        let f = File::open(path)?;
        Ok(Self {
            reader: BufReader::with_capacity(1 << 20, f),
            line_buf: Vec::with_capacity(32768),
        })
    }

    pub fn next_batch(&mut self, max_records: usize) -> std::io::Result<Vec<FastqRecord>> {
        let mut batch = Vec::with_capacity(max_records);
        while batch.len() < max_records {
            self.line_buf.clear();
            let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
            if n == 0 {
                break;
            }
            // Strip leading '@' and trailing whitespace, take first token as read name
            let name_bytes = trim_eol(&self.line_buf);
            let name_slice = if name_bytes.first() == Some(&b'@') {
                &name_bytes[1..]
            } else {
                name_bytes
            };
            let end = name_slice
                .iter()
                .position(|&b| b == b' ' || b == b'\t')
                .unwrap_or(name_slice.len());
            let name = String::from_utf8_lossy(&name_slice[..end]).into_owned();

            // Line 2: sequence
            self.line_buf.clear();
            self.reader.read_until(b'\n', &mut self.line_buf)?;
            let seq = trim_eol(&self.line_buf).to_ascii_uppercase();

            // Line 3: '+'
            self.line_buf.clear();
            self.reader.read_until(b'\n', &mut self.line_buf)?;

            // Line 4: qual
            self.line_buf.clear();
            self.reader.read_until(b'\n', &mut self.line_buf)?;
            let qual = trim_eol(&self.line_buf).to_vec();

            batch.push(FastqRecord { name, seq, qual });
        }
        Ok(batch)
    }
}

#[inline]
fn trim_eol(mut s: &[u8]) -> &[u8] {
    while let Some(&last) = s.last() {
        if last == b'\n' || last == b'\r' {
            s = &s[..s.len() - 1];
        } else {
            break;
        }
    }
    s
}
