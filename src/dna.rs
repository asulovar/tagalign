//! DNA alphabet encoding, reverse complement, and streaming FASTQ reader (plain + gzip).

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

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;
use std::process::{Child, Command, Stdio};

/// FASTQ reader supporting both plain-text and gzip-compressed (`.fq.gz` / `.fastq.gz`) files.
pub struct FastqReader {
    reader: BufReader<Box<dyn Read>>,
    child: Option<Child>,
    line_buf: Vec<u8>,
    saw_any_record: bool,
}

impl Drop for FastqReader {
    fn drop(&mut self) {
        if let Some(mut child) = self.child.take() {
            let _ = child.kill();
            let _ = child.wait();
        }
    }
}

impl FastqReader {
    pub fn open(path: &Path) -> io::Result<Self> {
        if path == Path::new("-") {
            return Ok(Self {
                reader: BufReader::with_capacity(1 << 20, Box::new(io::stdin())),
                child: None,
                line_buf: Vec::with_capacity(32768),
                saw_any_record: false,
            });
        }
        let mut f = File::open(path)?;
        let mut magic = [0u8; 2];
        let n = f.read(&mut magic)?;
        if n >= 2 && magic == [0x1f, 0x8b] {
            drop(f);
            let mut child = Command::new("gzip")
                .arg("-dc")
                .arg(path)
                .stdout(Stdio::piped())
                .stderr(Stdio::piped())
                .spawn()
                .map_err(|e| {
                    io::Error::new(
                        e.kind(),
                        format!(
                            "Input '{}' is gzip-compressed, but failed to spawn `gzip -dc`: {}",
                            path.display(),
                            e
                        ),
                    )
                })?;
            let stdout = child.stdout.take().ok_or_else(|| {
                io::Error::new(io::ErrorKind::Other, "Failed to capture gzip stdout")
            })?;
            Ok(Self {
                reader: BufReader::with_capacity(1 << 20, Box::new(stdout)),
                child: Some(child),
                line_buf: Vec::with_capacity(32768),
                saw_any_record: false,
            })
        } else {
            // Re-open plain FASTQ from byte 0
            drop(f);
            let f2 = File::open(path)?;
            Ok(Self {
                reader: BufReader::with_capacity(1 << 20, Box::new(f2)),
                child: None,
                line_buf: Vec::with_capacity(32768),
                saw_any_record: false,
            })
        }
    }

    pub fn next_batch(&mut self, max_records: usize) -> io::Result<Vec<FastqRecord>> {
        let mut batch = Vec::with_capacity(max_records);
        while batch.len() < max_records {
            self.line_buf.clear();
            let n = self.reader.read_until(b'\n', &mut self.line_buf)?;
            if n == 0 {
                break;
            }
            let name_bytes = trim_eol(&self.line_buf);
            if name_bytes.is_empty() {
                continue;
            }
            if name_bytes[0] != b'@' {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "Invalid FASTQ header (expected '@' prefix, got byte 0x{:02x})",
                        name_bytes[0]
                    ),
                ));
            }
            self.saw_any_record = true;
            let name_slice = &name_bytes[1..];
            let end = name_slice
                .iter()
                .position(|&b| b == b' ' || b == b'\t')
                .unwrap_or(name_slice.len());
            let name = String::from_utf8_lossy(&name_slice[..end]).into_owned();

            // Line 2: sequence
            self.line_buf.clear();
            let n2 = self.reader.read_until(b'\n', &mut self.line_buf)?;
            if n2 == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("Truncated FASTQ record '{}' (missing sequence line)", name),
                ));
            }
            let seq = trim_eol(&self.line_buf).to_ascii_uppercase();

            // Line 3: '+'
            self.line_buf.clear();
            let n3 = self.reader.read_until(b'\n', &mut self.line_buf)?;
            if n3 == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("Truncated FASTQ record '{}' (missing '+' separator)", name),
                ));
            }

            // Line 4: qual
            self.line_buf.clear();
            let n4 = self.reader.read_until(b'\n', &mut self.line_buf)?;
            if n4 == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("Truncated FASTQ record '{}' (missing quality line)", name),
                ));
            }
            let qual = trim_eol(&self.line_buf).to_vec();

            batch.push(FastqRecord { name, seq, qual });
        }
        // Check gzip child exit status on EOF
        if batch.is_empty() {
            if let Some(mut child) = self.child.take() {
                let status = child.wait()?;
                if !status.success() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("gzip decompression failed with status {}", status),
                    ));
                }
            }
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
