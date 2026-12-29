//! Reads from the web: `--reads` takes `https://`, `s3://` and `gs://` addresses of public files
//! and run accessions (`SRR...`, `ERR...`, `DRR...`), and streams them without a local copy.
//!
//! Files are fetched in blocks over several connections and handed on in order, so one slow
//! connection does not hold back the aligner and a dropped one resumes where it stopped.

use std::io::{self, BufReader, Read};
use std::sync::mpsc::{channel, sync_channel, Receiver, Sender};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::Duration;

use ureq::http::Response;
use ureq::tls::{RootCerts, TlsConfig};
use ureq::{Agent, Body};

/// Bytes per block and connections per file: at most about 130 MB is held in memory.
const BLOCK: u64 = 8 << 20;
const CONNECTIONS: usize = 8;
/// Failures in a row, without a single new byte, before giving up.
const MAX_FAILURES: u32 = 6;
const RUN_LOOKUP: &str = "https://www.ebi.ac.uk/ena/portal/api/filereport";

type Bytes = io::Result<Vec<u8>>;

/// A web address and how to name it in messages: queries can hold access keys, so they are left out.
#[derive(Clone, Debug, PartialEq)]
struct Address(String);

impl std::fmt::Display for Address {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str(without_query(&self.0))
    }
}

/// `text` without the query of a web address, which can hold access keys.
pub fn without_query(text: &str) -> &str {
    let is_web = text.starts_with("https://") || text.starts_with("http://");
    match text.split_once('?') {
        Some((address, _)) if is_web => address,
        _ => text,
    }
}

fn invalid(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, msg)
}

/// Percent-encode an object name, keeping `/`.
fn encode_key(key: &str) -> String {
    key.bytes()
        .map(|b| match b {
            b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' | b'/' | b'-' | b'_' | b'.' | b'~' => (b as char).to_string(),
            _ => format!("%{b:02X}"),
        })
        .collect()
}

/// The web address of `spec`, or `None` if it does not look like one.
fn web_address(spec: &str) -> io::Result<Option<Address>> {
    let Some((scheme, rest)) = spec.split_once("://") else {
        return Ok(None);
    };
    let object = || match rest.split_once('/') {
        Some((bucket, key)) if !bucket.is_empty() && !key.is_empty() => Ok((bucket, encode_key(key))),
        _ => Err(invalid(format!("'{spec}' is not a file (expected {scheme}://bucket/name)"))),
    };
    Ok(Some(Address(match scheme {
        "https" | "http" => spec.to_string(),
        "gs" => {
            let (bucket, key) = object()?;
            format!("https://storage.googleapis.com/{bucket}/{key}")
        }
        "s3" => {
            let (bucket, key) = object()?;
            format!("https://{bucket}.s3.amazonaws.com/{key}")
        }
        _ => {
            return Err(invalid(format!(
                "cannot read from {scheme}:// addresses (use https://, s3:// or gs://)"
            )))
        }
    })))
}

fn is_run_accession(spec: &str) -> bool {
    let digits = ["SRR", "ERR", "DRR"].iter().find_map(|p| spec.strip_prefix(p));
    digits.is_some_and(|d| d.len() >= 5 && d.bytes().all(|b| b.is_ascii_digit()))
}

fn new_agent() -> Agent {
    let tls = TlsConfig::builder().root_certs(RootCerts::PlatformVerifier).build();
    Agent::config_builder()
        .tls_config(tls)
        .http_status_as_error(false)
        .timeout_connect(Some(Duration::from_secs(30)))
        .timeout_recv_response(Some(Duration::from_secs(60)))
        .timeout_recv_body(Some(Duration::from_secs(300)))
        .user_agent(concat!("tagalign/", env!("CARGO_PKG_VERSION")))
        .build()
        .into()
}

fn status_error(address: &Address, status: u16) -> io::Error {
    let on_hugging_face = matches!(host(&address.0), "huggingface.co" | "hf.co");
    let (kind, why) = match status {
        401 | 403 | 404 if on_hugging_face => (
            io::ErrorKind::PermissionDenied,
            "there is no such file, or it is private; for a private repository, \
             set HF_TOKEN to an access token that may read it",
        ),
        401 | 403 => (
            io::ErrorKind::PermissionDenied,
            "the file is private or does not exist; for a private file, give a signed https:// address",
        ),
        404 | 410 => (io::ErrorKind::NotFound, "there is no such file"),
        408 | 429 | 500..=599 => (io::ErrorKind::ConnectionAborted, "the server is not available"),
        _ => (io::ErrorKind::InvalidData, "unexpected answer from the server"),
    };
    io::Error::new(kind, format!("cannot read '{address}': {why} (HTTP {status})"))
}

/// Trying again cannot help when the server refused the request itself.
fn is_final(e: &io::Error) -> bool {
    use io::ErrorKind::*;
    matches!(e.kind(), PermissionDenied | NotFound | InvalidData | InvalidInput)
}

/// Host name of a web address, in lower case.
fn host(address: &str) -> &str {
    let rest = address.split_once("://").map_or(address, |(_, rest)| rest);
    let authority = rest.split(['/', '?', '#']).next().unwrap_or("");
    let host = authority.rsplit_once('@').map_or(authority, |(_, host)| host);
    host.split(':').next().unwrap_or("")
}

/// The `Authorization` header for a private file: the Hugging Face token (`HF_TOKEN`), sent
/// over https to huggingface.co and to no other host. A redirect to another host drops it.
fn authorization(address: &str, token: Option<&str>) -> Option<String> {
    let token = token.map(str::trim).filter(|t| !t.is_empty())?;
    let host = host(address).to_ascii_lowercase();
    let trusted = address.starts_with("https://") && (host == "huggingface.co" || host == "hf.co");
    (trusted || (cfg!(test) && host == "localhost")).then(|| format!("Bearer {token}"))
}

fn request(agent: &Agent, address: &Address, range: Option<(u64, u64)>) -> io::Result<Response<Body>> {
    // Encodings would change byte positions, and gzip files must arrive as they are.
    let mut req = agent.get(&address.0).header("Accept-Encoding", "identity");
    if let Some(value) = authorization(&address.0, std::env::var("HF_TOKEN").ok().as_deref()) {
        req = req.header("Authorization", value);
    }
    if let Some((from, to)) = range {
        req = req.header("Range", format!("bytes={from}-{to}"));
    }
    req.call().map_err(|e| match e {
        ureq::Error::Io(e) => io::Error::new(e.kind(), format!("cannot reach '{address}': {e}")),
        ureq::Error::BadUri(_) => invalid(format!("'{address}' is not a valid address")),
        e => io::Error::other(format!("cannot reach '{address}': {e}")),
    })
}

fn header(resp: &Response<Body>, name: &str) -> Option<String> {
    Some(resp.headers().get(name)?.to_str().ok()?.to_string())
}

/// `(first byte, file size)` of a partial response.
fn content_range(resp: &Response<Body>) -> Option<(u64, u64)> {
    let value = header(resp, "content-range")?;
    let (range, size) = value.strip_prefix("bytes ")?.split_once('/')?;
    Some((range.split_once('-')?.0.parse().ok()?, size.parse().ok()?))
}

/// Run `attempt` until it is done, waiting longer after each failure. `attempt` says how many
/// bytes it added; any progress starts the count again.
fn with_retries(mut attempt: impl FnMut() -> (u64, io::Result<()>)) -> io::Result<()> {
    let mut failures = 0;
    loop {
        let (added, result) = attempt();
        let Err(e) = result else {
            return Ok(());
        };
        failures = if added > 0 { 1 } else { failures + 1 };
        if is_final(&e) || failures >= MAX_FAILURES {
            return Err(e);
        }
        thread::sleep(Duration::from_millis(250 << failures));
    }
}

/// What must stay the same while a file is read in blocks.
struct RemoteFile {
    agent: Agent,
    address: Address,
    size: u64,
    etag: Option<String>,
}

impl RemoteFile {
    fn block(&self, from: u64) -> Bytes {
        let to = (from + BLOCK).min(self.size);
        let mut buf = Vec::with_capacity((to - from) as usize);
        with_retries(|| {
            let before = buf.len();
            let result = self.append(from, to, &mut buf);
            ((buf.len() - before) as u64, result)
        })?;
        Ok(buf)
    }

    fn append(&self, from: u64, to: u64, buf: &mut Vec<u8>) -> io::Result<()> {
        let at = from + buf.len() as u64;
        let resp = request(&self.agent, &self.address, Some((at, to - 1)))?;
        if resp.status() != 206 {
            return Err(status_error(&self.address, resp.status().as_u16()));
        }
        if content_range(&resp) != Some((at, self.size)) || header(&resp, "etag") != self.etag {
            let msg = format!("'{}' changed while it was read", self.address);
            return Err(io::Error::new(io::ErrorKind::InvalidData, msg));
        }
        resp.into_body().into_reader().take(to - at).read_to_end(buf)?;
        if (buf.len() as u64) < to - from {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!("connection to '{}' ended early", self.address),
            ));
        }
        Ok(())
    }
}

/// The blocks of a file, in order.
struct BlockReader {
    blocks: Receiver<Receiver<Bytes>>,
    current: io::Cursor<Vec<u8>>,
    left: u64,
}

impl BlockReader {
    /// Read the file from byte `offset` on.
    fn start(file: RemoteFile, offset: u64) -> Self {
        let left = file.size - offset;
        let file = Arc::new(file);
        // The bounded queue stops the download while the aligner is busy.
        let (block_tx, blocks) = sync_channel::<Receiver<Bytes>>(CONNECTIONS);
        let (job_tx, job_rx) = sync_channel::<(u64, Sender<Bytes>)>(0);
        let job_rx = Arc::new(Mutex::new(job_rx));
        for _ in 0..CONNECTIONS.min(left.div_ceil(BLOCK) as usize) {
            let (file, job_rx) = (file.clone(), job_rx.clone());
            thread::spawn(move || loop {
                let job = job_rx.lock().unwrap().recv();
                let Ok((from, done)) = job else {
                    return;
                };
                let _ = done.send(file.block(from));
            });
        }
        thread::spawn(move || {
            for from in (offset..file.size).step_by(BLOCK as usize) {
                let (done, block) = channel();
                if block_tx.send(block).is_err() || job_tx.send((from, done)).is_err() {
                    return;
                }
            }
        });
        Self { blocks, current: io::Cursor::default(), left }
    }
}

impl Read for BlockReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        loop {
            let n = self.current.read(out)?;
            if n > 0 {
                self.left -= n as u64;
                return Ok(n);
            }
            if self.left == 0 {
                return Ok(0);
            }
            let next = self.blocks.recv().and_then(|b| b.recv());
            self.current = io::Cursor::new(next.map_err(|_| io::Error::other("download stopped"))??);
        }
    }
}

pub fn human_size(bytes: u64) -> String {
    match bytes {
        0..1_000_000 => format!("{:.0} kB", bytes as f64 / 1e3),
        1_000_000..1_000_000_000 => format!("{:.0} MB", bytes as f64 / 1e6),
        _ => format!("{:.1} GB", bytes as f64 / 1e9),
    }
}

/// Open the file at a web address from byte `offset` on, still compressed if it is.
fn open_address(agent: &Agent, address: &Address, offset: u64) -> io::Result<Box<dyn Read + Send>> {
    let mut first = None;
    with_retries(|| {
        let result = request(agent, address, Some((0, 0))).and_then(|resp| {
            match resp.status().as_u16() {
                200 | 206 => first = Some(resp),
                416 => {} // an empty file has no first byte
                status => return Err(status_error(address, status)),
            }
            Ok(())
        });
        (0, result)
    })?;
    let Some(resp) = first else {
        return Ok(Box::new(io::empty()));
    };
    if let (206, Some((0, size))) = (resp.status().as_u16(), content_range(&resp)) {
        eprintln!("[tagalign] streaming {address} ({})", human_size(size));
        let etag = header(&resp, "etag");
        let file = RemoteFile { agent: agent.clone(), address: address.clone(), size, etag };
        return Ok(Box::new(BlockReader::start(file, offset.min(size))));
    }
    if offset > 0 {
        let msg = format!("'{address}' cannot be read from the middle");
        return Err(io::Error::new(io::ErrorKind::Unsupported, msg));
    }
    // The server sends whole files only. The body timeout must not cut a long download short.
    eprintln!("[tagalign] streaming {address} (this server cannot resume a dropped connection)");
    let mut whole = agent.get(&address.0).config().timeout_recv_body(None).build();
    if let Some(value) = authorization(&address.0, std::env::var("HF_TOKEN").ok().as_deref()) {
        whole = whole.header("Authorization", value);
    }
    let resp = whole
        .header("Accept-Encoding", "identity")
        .call()
        .map_err(|e| io::Error::other(format!("cannot reach '{address}': {e}")))?;
    Ok(Box::new(resp.into_body().into_reader()))
}

/// The files of a sequencing run, from the tab-separated answer of the European Nucleotide Archive.
fn parse_run_files(run: &str, text: &str) -> io::Result<Vec<Address>> {
    let not_found = || {
        io::Error::new(
            io::ErrorKind::NotFound,
            format!("no FASTQ files found for run '{run}' in the European Nucleotide Archive"),
        )
    };
    let mut lines = text.lines();
    let names: Vec<&str> = lines.next().ok_or_else(not_found)?.split('\t').collect();
    let row: Vec<&str> = lines.next().ok_or_else(not_found)?.split('\t').collect();
    let field = |name: &str| {
        let i = names.iter().position(|n| *n == name)?;
        row.get(i).copied().filter(|v| !v.is_empty())
    };
    if let Some(platform) = field("instrument_platform") {
        if !matches!(platform, "PACBIO_SMRT" | "OXFORD_NANOPORE") {
            return Err(invalid(format!(
                "run '{run}' is from {platform}; TagAlign aligns PacBio HiFi and Oxford Nanopore reads"
            )));
        }
    }
    let files = field("fastq_ftp").ok_or_else(not_found)?;
    Ok(files.split(';').filter(|f| !f.is_empty()).map(|f| Address(format!("https://{f}"))).collect())
}

fn run_files(agent: &Agent, lookup: &str, run: &str) -> io::Result<Vec<Address>> {
    let address = Address(format!(
        "{lookup}?accession={run}&result=read_run&fields=run_accession,instrument_platform,fastq_ftp&format=tsv"
    ));
    let mut text = String::new();
    with_retries(|| {
        let result = request(agent, &address, None).and_then(|resp| match resp.status().as_u16() {
            200 => {
                text = resp.into_body().read_to_string().map_err(io::Error::other)?;
                Ok(())
            }
            204 => Ok(()),
            status => Err(status_error(&address, status)),
        });
        (0, result)
    })?;
    parse_run_files(run, &text)
}

/// One file after another. The next one is opened when the last one has ended.
struct FileChain {
    agent: Agent,
    waiting: std::vec::IntoIter<Address>,
    current: Box<dyn Read + Send>,
}

impl Read for FileChain {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        loop {
            let n = self.current.read(out)?;
            if n > 0 || out.is_empty() {
                return Ok(n);
            }
            let Some(address) = self.waiting.next() else {
                return Ok(0);
            };
            self.current = open_address(&self.agent, &address, 0)?;
        }
    }
}

/// Open the file at the web address `spec` from byte `offset` on; `None` if it is not one.
/// Fails with `Unsupported` if the server can only send the file from its start.
pub fn open_at(spec: &str, offset: u64) -> io::Result<Option<Box<dyn Read + Send>>> {
    match web_address(spec)? {
        Some(address) => open_address(&new_agent(), &address, offset).map(Some),
        None => Ok(None),
    }
}

/// Open `spec` if it is a web address or a run accession; `None` means it is a local path.
pub fn open(spec: &str) -> io::Result<Option<Box<dyn Read + Send>>> {
    if std::path::Path::new(spec).exists() {
        return Ok(None);
    }
    if let Some(address) = web_address(spec)? {
        return open_address(&new_agent(), &address, 0).map(Some);
    }
    if !is_run_accession(spec) {
        return Ok(None);
    }
    let agent = new_agent();
    let mut files = run_files(&agent, RUN_LOOKUP, spec)?.into_iter();
    let first = files.next().map_or_else(|| Ok(Box::new(io::empty()) as _), |a| open_address(&agent, &a, 0))?;
    Ok(Some(Box::new(BufReader::new(FileChain { agent, waiting: files, current: first }))))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{BufRead, Write};
    use std::net::TcpListener;
    use std::sync::atomic::{AtomicUsize, Ordering};

    /// Serve `data` at every address. Every third ranged answer stops halfway.
    fn serve(data: Vec<u8>, ranges: bool) -> (String, Arc<AtomicUsize>) {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let address = format!("http://{}/reads.fq.gz?key=secret", listener.local_addr().unwrap());
        let (count, data) = (Arc::new(AtomicUsize::new(0)), Arc::new(data));
        let requests = count.clone();
        thread::spawn(move || {
            for stream in listener.incoming() {
                let (mut stream, data) = (stream.unwrap(), data.clone());
                let n = requests.fetch_add(1, Ordering::SeqCst);
                thread::spawn(move || {
                    let mut range = None;
                    for line in BufReader::new(stream.try_clone().unwrap()).lines() {
                        let line = line.unwrap().to_ascii_lowercase();
                        if let Some(r) = line.strip_prefix("range: bytes=") {
                            let (a, b) = r.split_once('-').unwrap();
                            range = Some((a.parse::<usize>().unwrap(), b.parse::<usize>().unwrap()));
                        }
                        if line.is_empty() {
                            break;
                        }
                    }
                    let (head, body) = match range.filter(|_| ranges) {
                        Some((a, b)) => {
                            let b = b.min(data.len() - 1);
                            let head = format!("206 Partial Content\r\nContent-Range: bytes {a}-{b}/{}", data.len());
                            (head, &data[a..=b])
                        }
                        None => ("200 OK".to_string(), &data[..]),
                    };
                    let len = body.len();
                    let sent = if ranges && n % 3 == 2 { &body[..len / 2] } else { body };
                    let _ = write!(stream, "HTTP/1.1 {head}\r\nETag: \"1\"\r\nContent-Length: {len}\r\nConnection: close\r\n\r\n");
                    let _ = stream.write_all(sent);
                });
            }
        });
        (address, count)
    }

    fn noise(len: usize) -> Vec<u8> {
        (0..len as u64).map(|i| (i.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 56) as u8).collect()
    }

    #[test]
    fn test_blocks_survive_dropped_connections() {
        let data = noise(3 * BLOCK as usize + 12_345);
        let (address, requests) = serve(data.clone(), true);
        let mut got = Vec::new();
        open(&address).unwrap().unwrap().read_to_end(&mut got).unwrap();
        assert!(got == data, "bytes differ");
        assert!(requests.load(Ordering::SeqCst) > 5, "no block was resumed");
    }

    #[test]
    fn test_token_goes_to_hugging_face_only() {
        let token = Some(" hf_abc\n");
        let sent = |address| authorization(address, token);
        assert_eq!(sent("https://huggingface.co/a/b/resolve/main/x.tidx").as_deref(), Some("Bearer hf_abc"));
        assert_eq!(sent("https://HuggingFace.co:443/a"), Some("Bearer hf_abc".to_string()));
        for other in [
            "http://huggingface.co/a",
            "https://huggingface.co.evil.org/a",
            "https://evil.org/huggingface.co/a",
            "https://huggingface.co@evil.org/a",
            "https://cdn-lfs.hf.co/a",
            "https://storage.googleapis.com/b/k",
        ] {
            assert_eq!(sent(other), None, "{other}");
        }
        assert_eq!(authorization("https://huggingface.co/a", Some(" ")), None);
        assert_eq!(authorization("https://huggingface.co/a", None), None);
        let private = status_error(&Address("https://huggingface.co/a/b".into()), 404).to_string();
        assert!(private.contains("HF_TOKEN"), "{private}");
    }

    #[test]
    fn test_read_from_the_middle() {
        let data = noise(2 * BLOCK as usize + 99);
        let (address, _) = serve(data.clone(), true);
        for offset in [0, 5, BLOCK as usize + 1, data.len()] {
            let mut got = Vec::new();
            open_at(&address, offset as u64).unwrap().unwrap().read_to_end(&mut got).unwrap();
            assert!(got == data[offset..], "from byte {offset}");
        }
        let whole_files_only = serve(data, false).0;
        let error = open_at(&whole_files_only, 5).err().unwrap();
        assert_eq!(error.kind(), io::ErrorKind::Unsupported);
        assert!(open_at("local.fq", 0).unwrap().is_none());
    }

    #[test]
    fn test_server_without_ranges() {
        let data = noise(300_000);
        let mut got = Vec::new();
        open(&serve(data.clone(), false).0).unwrap().unwrap().read_to_end(&mut got).unwrap();
        assert!(got == data);
    }

    #[test]
    fn test_addresses() {
        let web = |s: &str| web_address(s).unwrap().unwrap().0;
        assert_eq!(web("gs://b/a b/c+.fq"), "https://storage.googleapis.com/b/a%20b/c%2B.fq");
        assert_eq!(web("s3://bucket/x/y.bam"), "https://bucket.s3.amazonaws.com/x/y.bam");
        assert_eq!(web("https://h/x?sig=1"), "https://h/x?sig=1");
        assert_eq!(Address("https://h/x?sig=1".into()).to_string(), "https://h/x");
        assert_eq!(without_query("odd?name.fq"), "odd?name.fq");
        assert_eq!(web_address("reads.fq").unwrap(), None);
        assert!(web_address("s3://bucket").is_err());
        assert!(web_address("ftp://h/x").is_err());
        assert!(is_run_accession("SRR12345678") && !is_run_accession("SRR12.fq") && !is_run_accession("SRX123456"));
    }

    #[test]
    fn test_run_files() {
        let head = "run_accession\tinstrument_platform\tfastq_ftp\n";
        let files = parse_run_files("ERR1", &format!("{head}ERR1\tPACBIO_SMRT\th/a.fastq.gz;h/b.fastq.gz\n"));
        assert_eq!(files.unwrap(), [Address("https://h/a.fastq.gz".into()), Address("https://h/b.fastq.gz".into())]);
        let error = |text: &str| parse_run_files("ERR1", text).unwrap_err().to_string();
        assert!(error(&format!("{head}ERR1\tILLUMINA\th/a.fastq.gz\n")).contains("ILLUMINA"));
        assert!(error(&format!("{head}ERR1\tPACBIO_SMRT\t\n")).contains("no FASTQ files"));
        assert!(error("").contains("no FASTQ files"));
    }
}
