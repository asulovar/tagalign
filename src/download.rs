//! `tagalign download`: ready-made indexes and their references, kept in one folder and then
//! used by name (`--index grch38`).
//!
//! A set of files is described by a list, `manifest.tsv`, with one file per line:
//! role (`index`, `reference` or `file`), SHA-256, size in bytes, path, and optionally the address
//! of the file if it is not beside the list.

use std::fs::{self, File, OpenOptions};
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::path::{Component, Path, PathBuf};
use std::time::{Duration, Instant};

use sha2::{Digest, Sha256};

use crate::remote::{self, human_size};

/// Where the lists are when neither `--from` nor `TAGALIGN_DATA_URL` says so. Set when building.
const BUILT_IN_SOURCE: Option<&str> = match option_env!("TAGALIGN_DATA_URL") {
    Some(address) => Some(address),
    None => Some(RELEASE_SOURCE),
};
/// The Hugging Face dataset that holds the released indexes, one folder per name.
const RELEASE_SOURCE: &str = "https://huggingface.co/datasets/RVC/tagalign-data/resolve/main";
const LIST_NAME: &str = "manifest.tsv";
const MAX_LIST_BYTES: u64 = 16 << 20;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Role {
    Index,
    Reference,
    Other,
}

#[derive(Debug, PartialEq)]
struct Entry {
    role: Role,
    sha256: String,
    bytes: u64,
    path: String,
    address: Option<String>,
}

fn invalid(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

/// A path that stays inside the folder it is joined to.
fn is_safe_path(path: &str) -> bool {
    !path.is_empty()
        && !path.contains('\\')
        && Path::new(path).components().all(|c| matches!(c, Component::Normal(_)))
}

fn parse_list(text: &str) -> io::Result<Vec<Entry>> {
    let mut entries = Vec::new();
    for line in text.lines().map(str::trim_end).filter(|l| !l.is_empty() && !l.starts_with('#')) {
        let cols: Vec<&str> = line.split('\t').collect();
        let entry = match cols[..] {
            [role, sha256, bytes, path] | [role, sha256, bytes, path, _] => Entry {
                role: match role {
                    "index" => Role::Index,
                    "reference" => Role::Reference,
                    "file" => Role::Other,
                    _ => return Err(invalid(format!("unknown kind of file '{role}' in the list"))),
                },
                sha256: sha256.to_ascii_lowercase(),
                bytes: bytes.parse().map_err(|_| invalid(format!("'{bytes}' is not a file size")))?,
                path: path.to_string(),
                address: cols.get(4).map(|a| a.to_string()),
            },
            _ => return Err(invalid(format!("the list has a line that is not a file: {line}"))),
        };
        if entry.sha256.len() != 64 || !entry.sha256.bytes().all(|b| b.is_ascii_hexdigit()) {
            return Err(invalid(format!("'{}' has no SHA-256 checksum in the list", entry.path)));
        }
        if !is_safe_path(&entry.path) || entry.path == LIST_NAME {
            return Err(invalid(format!("the list names a file outside its folder: {}", entry.path)));
        }
        entries.push(entry);
    }
    for role in [Role::Index, Role::Reference] {
        if entries.iter().filter(|e| e.role == role).count() > 1 {
            return Err(invalid("the list names more than one index or reference".to_string()));
        }
    }
    if entries.is_empty() {
        return Err(invalid("the list names no files".to_string()));
    }
    Ok(entries)
}

fn is_web(spec: &str) -> bool {
    spec.contains("://")
}

/// The address of `path` beside the list at `list`.
fn beside(list: &str, path: &str) -> String {
    if is_web(list) {
        let folder = remote::without_query(list).rsplit_once('/').map_or("", |(folder, _)| folder);
        format!("{folder}/{path}")
    } else {
        Path::new(list).with_file_name(path).to_string_lossy().into_owned()
    }
}

/// The folder that holds the downloaded sets.
pub fn data_dir() -> io::Result<PathBuf> {
    let var = |name: &str| std::env::var_os(name).filter(|v| !v.is_empty()).map(PathBuf::from);
    var("TAGALIGN_DATA")
        .or_else(|| Some(var("XDG_DATA_HOME")?.join("tagalign")))
        .or_else(|| Some(var("HOME")?.join(".local/share/tagalign")))
        .ok_or_else(|| io::Error::other("no folder for downloads: set TAGALIGN_DATA or give --dir"))
}

/// The file with `role` of the downloaded set `spec`; `None` if `spec` is a path, not a name.
/// A folder of the same name in the working folder does not hide a downloaded set.
pub fn named(spec: &str, role: Role) -> io::Result<Option<PathBuf>> {
    if spec.is_empty() || spec.contains(['/', '\\']) || Path::new(spec).is_file() {
        return Ok(None);
    }
    let Ok(folder) = data_dir().map(|d| d.join(spec)) else {
        return Ok(None);
    };
    let Ok(text) = fs::read_to_string(folder.join(LIST_NAME)) else {
        if spec.contains('.') {
            return Ok(None);
        }
        return Err(io::Error::new(
            io::ErrorKind::NotFound,
            format!("'{spec}' is not a file, and nothing with this name is downloaded: run 'tagalign download {spec}'"),
        ));
    };
    match parse_list(&text)?.into_iter().find(|e| e.role == role) {
        Some(entry) => Ok(Some(folder.join(entry.path))),
        None => {
            let what = if role == Role::Index { "index" } else { "reference genome" };
            Err(invalid(format!("the downloaded '{spec}' holds no {what}")))
        }
    }
}

/// Replace the names of downloaded sets among the arguments of `command` by their files.
pub fn resolve_args(command: &str, args: &[String]) -> io::Result<Vec<String>> {
    let flags: &[(&str, Role)] = match command {
        "align" | "align-wgs" => &[
            ("--index", Role::Index),
            ("-i", Role::Index),
            ("--wgs", Role::Index),
            ("-w", Role::Index),
            ("--ref", Role::Reference),
        ],
        "call" | "phase" => &[("--ref", Role::Reference), ("-r", Role::Reference)],
        _ => &[],
    };
    let mut out = args.to_vec();
    for i in 1..out.len() {
        if let Some((_, role)) = flags.iter().find(|(flag, _)| *flag == args[i - 1]) {
            if let Some(path) = named(&args[i], *role)? {
                out[i] = path.to_string_lossy().into_owned();
            }
        }
    }
    Ok(out)
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

/// Open `source` at byte `offset`.
fn open_source(source: &str, offset: u64) -> io::Result<Box<dyn Read>> {
    if let Some(input) = remote::open_at(source, offset)? {
        return Ok(input);
    }
    let mut file = File::open(source)
        .map_err(|e| io::Error::new(e.kind(), format!("cannot read '{source}': {e}")))?;
    file.seek(SeekFrom::Start(offset))?;
    Ok(Box::new(file))
}

/// Fetch one file to `dest`, continuing a part that an earlier run left, and check it.
fn fetch(source: &str, dest: &Path, entry: &Entry) -> io::Result<()> {
    if dest.metadata().is_ok_and(|m| m.len() == entry.bytes) {
        eprintln!("[tagalign download] {}: already here", entry.path);
        return Ok(());
    }
    if let Some(folder) = dest.parent() {
        fs::create_dir_all(folder)?;
    }
    let part = PathBuf::from(format!("{}.part", dest.display()));
    let mut out = OpenOptions::new().create(true).truncate(false).read(true).write(true).open(&part)?;
    let mut have = Some(out.metadata()?.len()).filter(|&n| n <= entry.bytes).unwrap_or(0);
    let mut input = match open_source(source, have) {
        // This server sends whole files only: start again.
        Err(e) if e.kind() == io::ErrorKind::Unsupported && have > 0 => {
            have = 0;
            open_source(source, 0)?
        }
        other => other?,
    };
    out.set_len(have)?;
    let mut sha = Sha256::new();
    let mut buf = vec![0u8; 1 << 20];
    // What an earlier run fetched is part of the checksum.
    let mut left = have;
    while left > 0 {
        let n = out.read(&mut buf[..left.min(1 << 20) as usize])?;
        if n == 0 {
            return Err(io::Error::other(format!("cannot read '{}' again", part.display())));
        }
        sha.update(&buf[..n]);
        left -= n as u64;
    }
    let mut shown = Instant::now();
    loop {
        let n = input.read(&mut buf)?;
        if n == 0 {
            break;
        }
        out.write_all(&buf[..n])?;
        sha.update(&buf[..n]);
        have += n as u64;
        if shown.elapsed() > Duration::from_secs(15) {
            eprintln!(
                "[tagalign download] {}: {} of {}",
                entry.path,
                human_size(have),
                human_size(entry.bytes)
            );
            shown = Instant::now();
        }
    }
    out.flush()?;
    drop(out);
    if have != entry.bytes || hex(&sha.finalize()) != entry.sha256 {
        fs::remove_file(&part)?;
        return Err(invalid(format!(
            "'{}' arrived damaged (its size or checksum is not the listed one); run the command again",
            entry.path
        )));
    }
    fs::rename(&part, dest)
}

/// Fetch the set `name` from the list at `list` into `folder`.
fn download(name: &str, list: &str, folder: &Path) -> io::Result<()> {
    let mut text = String::new();
    match remote::open_at(list, 0)? {
        Some(input) => input.take(MAX_LIST_BYTES).read_to_string(&mut text)?,
        None => File::open(list)
            .map_err(|e| io::Error::new(e.kind(), format!("cannot read '{list}': {e}")))?
            .take(MAX_LIST_BYTES)
            .read_to_string(&mut text)?,
    };
    let entries = parse_list(&text)?;
    let total: u64 = entries.iter().map(|e| e.bytes).sum();
    eprintln!(
        "[tagalign download] {name}: {} file(s), {}, into {}",
        entries.len(),
        human_size(total),
        folder.display()
    );
    fs::create_dir_all(folder)?;
    for entry in &entries {
        let source = match &entry.address {
            // A list from the web must not make this computer copy its own files.
            Some(address) if is_web(list) && !is_web(address) => {
                return Err(invalid(format!("the list gives no web address for '{}'", entry.path)));
            }
            Some(address) => address.clone(),
            None => beside(list, &entry.path),
        };
        fetch(&source, &folder.join(&entry.path), entry)?;
    }
    // The list goes in last: with it, the set is complete and can be used by name.
    let part = folder.join(format!("{LIST_NAME}.part"));
    fs::write(&part, &text)?;
    fs::rename(part, folder.join(LIST_NAME))
}

pub const HELP: &str = "\
Download a ready-made index with its reference genome, once. Afterwards use it by name,
for example '--index grch38'.

Usage:
  tagalign download <name> [options]

Names:
  grch38                458 human haplotypes, GRCh38 coordinates (98 GB)
  chm13                 458 human haplotypes, T2T-CHM13 coordinates (114 GB)

Options:
      --from <LIST>     Address or path of the list of files (manifest.tsv) to download from
      --dir <DIR>       Folder for downloads [$TAGALIGN_DATA, or ~/.local/share/tagalign]
  -h, --help            Show this help and exit

For a private Hugging Face repository, set HF_TOKEN to an access token that may read it.
The token is sent to huggingface.co only.

Every file is checked against its SHA-256 checksum. A download that was interrupted
continues where it stopped when the command is run again.";

pub fn cmd_download(args: &[String]) -> io::Result<()> {
    let (mut name, mut from, mut dir) = (None, None, None);
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => crate::help_exit("download"),
            "--from" => from = Some(crate::next_arg(args, &mut i, "--from").to_string()),
            "--dir" => dir = Some(PathBuf::from(crate::next_arg(args, &mut i, "--dir"))),
            other if other.starts_with('-') || name.is_some() => {
                crate::cli_err(&format!("unknown argument '{other}' for download"))
            }
            other => name = Some(other.to_string()),
        }
        i += 1;
    }
    let name = name.unwrap_or_else(|| {
        crate::cli_err("give the name of what to download, for example 'tagalign download grch38'")
    });
    if !is_safe_path(&name) || name.contains('/') {
        crate::cli_err(&format!("'{name}' is not a name"));
    }
    let list = match from {
        Some(list) => list,
        None => {
            let base = std::env::var("TAGALIGN_DATA_URL").ok().filter(|v| !v.is_empty());
            let base = base.as_deref().or(BUILT_IN_SOURCE).ok_or_else(|| {
                io::Error::other(
                    "this build of TagAlign has no download address: \
                     give --from <address or path of a manifest.tsv>",
                )
            })?;
            format!("{}/{name}/{LIST_NAME}", base.trim_end_matches('/'))
        }
    };
    let folder = match dir {
        Some(dir) => dir,
        None => data_dir()?,
    }
    .join(&name);
    download(&name, &list, &folder)?;
    eprintln!("[tagalign download] done: {}", folder.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const SHA: &str = "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad";

    #[test]
    fn test_list_is_checked() {
        let list = format!("# kind\tsha256\tbytes\tpath\nindex\t{SHA}\t3\tg.wgs\nfile\t{SHA}\t3\tparts/chr1.tidx\thttps://h/x\n");
        let entries = parse_list(&list).unwrap();
        assert_eq!(entries.len(), 2);
        assert_eq!((entries[0].role, entries[0].bytes, entries[0].path.as_str()), (Role::Index, 3, "g.wgs"));
        assert_eq!(entries[1].address.as_deref(), Some("https://h/x"));
        for bad in [
            format!("index\t{SHA}\t3\t../g.wgs\n"),
            format!("index\t{SHA}\t3\t/etc/g.wgs\n"),
            format!("index\t{SHA}\t3\tmanifest.tsv\n"),
            format!("index\t{SHA}\t3\ta\nindex\t{SHA}\t3\tb\n"),
            format!("index\tabc\t3\tg.wgs\n"),
            format!("index\t{SHA}\tmany\tg.wgs\n"),
            format!("program\t{SHA}\t3\tg.wgs\n"),
            "# nothing\n".to_string(),
        ] {
            assert!(parse_list(&bad).is_err(), "accepted: {bad}");
        }
    }

    #[test]
    fn test_addresses_beside_the_list() {
        assert_eq!(beside("https://h/sets/grch38/manifest.tsv?key=1", "a/b.tidx"), "https://h/sets/grch38/a/b.tidx");
        assert_eq!(beside("/data/grch38/manifest.tsv", "g.wgs"), "/data/grch38/g.wgs");
    }

    /// A part left by an earlier run is continued; a damaged file is refused and removed.
    #[test]
    fn test_fetch_continues_and_checks() {
        let dir = std::env::temp_dir().join(format!("tagalign_download_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let source = dir.join("source");
        fs::write(&source, b"abc").unwrap();
        let entry = |sha: &str| Entry { role: Role::Other, sha256: sha.into(), bytes: 3, path: "f".into(), address: None };
        let dest = dir.join("sub/f");
        fs::create_dir_all(dir.join("sub")).unwrap();
        fs::write(dir.join("sub/f.part"), b"ab").unwrap();
        fetch(source.to_str().unwrap(), &dest, &entry(SHA)).unwrap();
        assert_eq!(fs::read(&dest).unwrap(), b"abc");
        assert!(!dir.join("sub/f.part").exists());

        let other = dir.join("g");
        let error = fetch(source.to_str().unwrap(), &other, &entry(&SHA.replace('b', "c"))).unwrap_err();
        assert!(error.to_string().contains("damaged"), "{error}");
        assert!(!other.exists() && !dir.join("g.part").exists());
        fs::remove_dir_all(dir).unwrap();
    }
}
