//! BGZF, the block-wise gzip format of BAM files and of indexed VCF files.

use std::io::{self, Write};

/// Uncompressed bytes per BGZF block, as htslib writes them.
pub const BLOCK: usize = 0xff00;
pub const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0, 0, 0,
    0, 0,
];

/// One BGZF block that holds `data`, which must not be longer than `BLOCK`.
pub fn bgzf_block(data: &[u8]) -> io::Result<Vec<u8>> {
    let mut out = vec![0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0, 0, 0];
    let mut enc = flate2::write::DeflateEncoder::new(&mut out, flate2::Compression::new(6));
    enc.write_all(data)?;
    enc.finish()?;
    let mut crc = flate2::Crc::new();
    crc.update(data);
    out.extend(crc.sum().to_le_bytes());
    out.extend((data.len() as u32).to_le_bytes());
    let size = u16::try_from(out.len() - 1)
        .map_err(|_| io::Error::other("BGZF block does not fit in 64 KiB"))?;
    out[16..18].copy_from_slice(&size.to_le_bytes());
    Ok(out)
}
