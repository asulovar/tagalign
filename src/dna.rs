//! DNA alphabet encoding, reverse complement, and streaming read input (FASTQ, FASTA, BAM; plain + gzip).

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
    pub comment: Option<String>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;
use std::process::{Child, Command, Stdio};

/// Input format, detected from the first byte of the (decompressed) stream.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum ReadFormat {
    Fastq,
    Fasta,
    Bam,
}

/// Streaming read input. Accepts FASTQ, FASTA or BAM (unaligned or aligned), each optionally
/// gzip/BGZF-compressed, from a file or standard input. The format is detected from the
/// content, not the file name.
pub struct FastqReader {
    reader: BufReader<Box<dyn Read + Send>>,
    child: Option<Child>,
    line_buf: Vec<u8>,
    saw_any_record: bool,
    format: Option<ReadFormat>,
}

impl Drop for FastqReader {
    fn drop(&mut self) {
        if let Some(mut child) = self.child.take() {
            let _ = child.kill();
            let _ = child.wait();
        }
    }
}

/// Start an external parallel decompressor if one is installed. `Ok(None)` means none of
/// them is on PATH, in which case the caller falls back to the built-in decoder.
fn spawn_gz_decompressor(path: &Path) -> io::Result<Option<Child>> {
    // Prefer parallel BGZF/gzip decompressors (`bgzip -dc -@ 8`, then `pigz -dc -p 8`)
    // so 32+ alignment threads are never starved by single-threaded gzip decoding.
    for (bin, args) in [
        ("bgzip", &["-dc", "-@", "8"][..]),
        ("pigz", &["-dc", "-p", "8"][..]),
        ("gzip", &["-dc"][..]),
    ] {
        match Command::new(bin)
            .args(args)
            .arg(path)
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
        {
            Ok(child) => return Ok(Some(child)),
            Err(e) if e.kind() == io::ErrorKind::NotFound => continue,
            Err(e) => {
                return Err(io::Error::new(
                    e.kind(),
                    format!(
                        "Input '{}' is gzip-compressed, but failed to spawn `{}`: {}",
                        path.display(),
                        bin,
                        e
                    ),
                ));
            }
        }
    }
    Ok(None)
}

const GZ_MAGIC: [u8; 2] = [0x1f, 0x8b];
const BAM_SEQ_CODES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
/// Largest BAM record accepted (guards against garbage block sizes in corrupt input).
const BAM_MAX_RECORD: usize = 1 << 30;

fn bad_data(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

/// Fill `buf` completely. Returns `Ok(false)` on a clean end of input before the first
/// byte, and an error if the input ends part-way through.
fn read_exact_or_eof<R: Read>(r: &mut R, buf: &mut [u8], what: &str) -> io::Result<bool> {
    let mut got = 0;
    while got < buf.len() {
        match r.read(&mut buf[got..]) {
            Ok(0) => {
                if got == 0 {
                    return Ok(false);
                }
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!("Truncated BAM input (in {})", what),
                ));
            }
            Ok(n) => got += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(true)
}

fn read_exact_bam<R: Read>(r: &mut R, buf: &mut [u8], what: &str) -> io::Result<()> {
    if read_exact_or_eof(r, buf, what)? {
        Ok(())
    } else {
        Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            format!("Truncated BAM input (missing {})", what),
        ))
    }
}

impl FastqReader {
    const BUF_CAP: usize = 8 << 20; // 8 MiB read buffer for high-throughput WGS streaming

    fn from_stream(inner: Box<dyn Read + Send>, child: Option<Child>) -> Self {
        Self {
            reader: BufReader::with_capacity(Self::BUF_CAP, inner),
            child,
            line_buf: Vec::with_capacity(32768),
            saw_any_record: false,
            format: None,
        }
    }

    pub fn open(path: &Path) -> io::Result<Self> {
        if path == Path::new("-") {
            // Sniff standard input for gzip so `cat reads.fq.gz | tagalign align --reads -` works.
            let mut stdin = BufReader::with_capacity(1 << 16, io::stdin());
            let is_gz = stdin.fill_buf()?.starts_with(&GZ_MAGIC);
            return Ok(if is_gz {
                Self::from_stream(Box::new(flate2::bufread::MultiGzDecoder::new(stdin)), None)
            } else {
                Self::from_stream(Box::new(stdin), None)
            });
        }
        let mut f = File::open(path).map_err(|e| {
            io::Error::new(e.kind(), format!("cannot open reads '{}': {}", path.display(), e))
        })?;
        let mut magic = [0u8; 2];
        let n = f.read(&mut magic)?;
        drop(f);
        if n >= 2 && magic == GZ_MAGIC {
            if let Some(mut child) = spawn_gz_decompressor(path)? {
                let stdout = child.stdout.take().ok_or_else(|| {
                    io::Error::new(io::ErrorKind::Other, "Failed to capture decompressor stdout")
                })?;
                return Ok(Self::from_stream(Box::new(stdout), Some(child)));
            }
            // No bgzip, pigz or gzip on PATH: decode in-process (single-threaded).
            let f2 = BufReader::with_capacity(1 << 20, File::open(path)?);
            return Ok(Self::from_stream(
                Box::new(flate2::bufread::MultiGzDecoder::new(f2)),
                None,
            ));
        }
        // Plain input: re-open from byte 0
        Ok(Self::from_stream(Box::new(File::open(path)?), None))
    }

    /// Decide the input format from the first non-blank byte, consuming nothing but blank lines.
    fn detect_format(&mut self) -> io::Result<Option<ReadFormat>> {
        loop {
            let buf = self.reader.fill_buf()?;
            let Some(&b0) = buf.first() else {
                return Ok(None);
            };
            match b0 {
                b'\n' | b'\r' => self.reader.consume(1),
                b'@' => return Ok(Some(ReadFormat::Fastq)),
                b'>' => return Ok(Some(ReadFormat::Fasta)),
                b'B' => {
                    let mut magic = [0u8; 4];
                    read_exact_bam(&mut self.reader, &mut magic, "magic")?;
                    if &magic != b"BAM\x01" {
                        return Err(bad_data(
                            "Unrecognized read input (expected FASTQ, FASTA or BAM)".to_string(),
                        ));
                    }
                    self.skip_bam_header()?;
                    return Ok(Some(ReadFormat::Bam));
                }
                other => {
                    return Err(bad_data(format!(
                        "Unrecognized read input: expected FASTQ ('@'), FASTA ('>') or BAM, \
                         but the first byte is 0x{:02x}. CRAM is not supported; convert with \
                         `samtools fastq` and pipe to `--reads -`",
                        other
                    )));
                }
            }
        }
    }

    fn read_u32(&mut self, what: &str) -> io::Result<u32> {
        let mut b = [0u8; 4];
        read_exact_bam(&mut self.reader, &mut b, what)?;
        Ok(u32::from_le_bytes(b))
    }

    fn skip_bytes(&mut self, n: u64, what: &str) -> io::Result<()> {
        let copied = io::copy(&mut (&mut self.reader).take(n), &mut io::sink())?;
        if copied != n {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!("Truncated BAM input (in {})", what),
            ));
        }
        Ok(())
    }

    /// Skip the BAM header text and reference dictionary (the magic is already consumed).
    fn skip_bam_header(&mut self) -> io::Result<()> {
        let l_text = self.read_u32("header length")? as u64;
        self.skip_bytes(l_text, "header text")?;
        let n_ref = self.read_u32("reference count")?;
        for _ in 0..n_ref {
            let l_name = self.read_u32("reference name length")? as u64;
            self.skip_bytes(l_name + 4, "reference entry")?;
        }
        Ok(())
    }

    /// Read BAM records as reads in their original sequencing orientation. Secondary and
    /// supplementary records are skipped so each read is aligned once.
    fn next_batch_bam(&mut self, max_records: usize) -> io::Result<Vec<FastqRecord>> {
        let mut batch = Vec::with_capacity(max_records);
        let mut block = Vec::new();
        while batch.len() < max_records {
            let mut sz = [0u8; 4];
            if !read_exact_or_eof(&mut self.reader, &mut sz, "record size")? {
                break;
            }
            let block_size = u32::from_le_bytes(sz) as usize;
            if !(32..=BAM_MAX_RECORD).contains(&block_size) {
                return Err(bad_data(format!("Invalid BAM record size {}", block_size)));
            }
            block.resize(block_size, 0);
            read_exact_bam(&mut self.reader, &mut block, "record")?;
            let l_read_name = block[8] as usize;
            let n_cigar = u16::from_le_bytes([block[12], block[13]]) as usize;
            let flag = u16::from_le_bytes([block[14], block[15]]);
            let l_seq = u32::from_le_bytes([block[16], block[17], block[18], block[19]]) as usize;
            let name_off = 32;
            let seq_off = name_off + l_read_name + 4 * n_cigar;
            let qual_off = seq_off + (l_seq + 1) / 2;
            if qual_off + l_seq > block_size {
                return Err(bad_data("Corrupt BAM record (fields exceed record size)".to_string()));
            }
            self.saw_any_record = true;
            if flag & 0x900 != 0 {
                continue; // secondary or supplementary
            }
            let name_bytes = &block[name_off..name_off + l_read_name];
            let name_end = name_bytes.iter().position(|&b| b == 0).unwrap_or(l_read_name);
            let name = String::from_utf8_lossy(&name_bytes[..name_end]).into_owned();
            let mut seq = Vec::with_capacity(l_seq);
            for i in 0..l_seq {
                let byte = block[seq_off + i / 2];
                let code = if i % 2 == 0 { byte >> 4 } else { byte & 0x0f };
                seq.push(BAM_SEQ_CODES[code as usize]);
            }
            let raw_qual = &block[qual_off..qual_off + l_seq];
            let mut qual: Vec<u8> = if raw_qual.first() == Some(&0xff) {
                Vec::new() // qualities absent
            } else {
                raw_qual.iter().map(|&q| q.min(93) + 33).collect()
            };
            if flag & 0x10 != 0 {
                // Stored reverse-complemented by a previous aligner: restore the read as sequenced.
                seq = revcomp_ascii(&seq);
                qual.reverse();
            }
            batch.push(FastqRecord {
                name,
                comment: None,
                seq,
                qual,
            });
        }
        Ok(batch)
    }

    fn next_batch_fasta(&mut self, max_records: usize) -> io::Result<Vec<FastqRecord>> {
        let mut batch = Vec::with_capacity(max_records);
        while batch.len() < max_records {
            self.line_buf.clear();
            if self.reader.read_until(b'\n', &mut self.line_buf)? == 0 {
                break;
            }
            let header = trim_eol(&self.line_buf);
            if header.is_empty() {
                continue;
            }
            if header[0] != b'>' {
                return Err(bad_data(format!(
                    "Invalid FASTA header (expected '>' prefix, got byte 0x{:02x})",
                    header[0]
                )));
            }
            self.saw_any_record = true;
            let (name, comment) = split_name_comment(&header[1..]);
            let mut seq = Vec::new();
            loop {
                let buf = self.reader.fill_buf()?;
                if buf.is_empty() || buf[0] == b'>' {
                    break;
                }
                self.line_buf.clear();
                self.reader.read_until(b'\n', &mut self.line_buf)?;
                seq.extend(trim_eol(&self.line_buf).iter().map(|b| b.to_ascii_uppercase()));
            }
            batch.push(FastqRecord {
                name,
                comment,
                seq,
                qual: Vec::new(),
            });
        }
        Ok(batch)
    }

    pub fn next_batch(&mut self, max_records: usize) -> io::Result<Vec<FastqRecord>> {
        if self.format.is_none() {
            self.format = self.detect_format()?;
        }
        let batch = match self.format {
            None => Vec::new(),
            Some(ReadFormat::Fastq) => self.next_batch_fastq(max_records)?,
            Some(ReadFormat::Fasta) => self.next_batch_fasta(max_records)?,
            Some(ReadFormat::Bam) => self.next_batch_bam(max_records)?,
        };
        // Check decompressor exit status on EOF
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

    fn next_batch_fastq(&mut self, max_records: usize) -> io::Result<Vec<FastqRecord>> {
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
            let (name, comment) = split_name_comment(&name_bytes[1..]);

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

            batch.push(FastqRecord {
                name,
                comment,
                seq,
                qual,
            });
        }
        Ok(batch)
    }
}

/// Split a FASTQ/FASTA header (without its '@' or '>') into the read name and optional comment.
fn split_name_comment(name_slice: &[u8]) -> (String, Option<String>) {
    let end = name_slice
        .iter()
        .position(|&b| b == b' ' || b == b'\t')
        .unwrap_or(name_slice.len());
    let name = String::from_utf8_lossy(&name_slice[..end]).into_owned();
    let mut cstart = end;
    while cstart < name_slice.len() && (name_slice[cstart] == b' ' || name_slice[cstart] == b'\t') {
        cstart += 1;
    }
    let comment = if cstart < name_slice.len() {
        Some(String::from_utf8_lossy(&name_slice[cstart..]).into_owned())
    } else {
        None
    };
    (name, comment)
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
