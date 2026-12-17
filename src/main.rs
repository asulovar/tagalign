mod chain;
mod dna;
mod extend;
mod gfa;
mod index;
mod pfp;
mod sais;
mod seed;
mod wgs;

use crate::dna::FastqReader;
use crate::extend::{
    format_paf_ext, format_sa_entry, format_sam_ext, format_sam_header_with_rg,
    format_sam_unmapped_rg, Alignment, ExtendScratch, SamFormatOpts, ScoreParams,
};
use crate::gfa::PangenomeGraph;
use crate::index::{TagIndex, TAG_SAMPLE_RATE};
use crate::seed::{Preset, SeedParams, SeedScratch};
use crate::wgs::{
    align_read_on_shard, calibrate_paralog_mapq, interval_overlap, AlignOpts, WgsIndex,
};
use rayon::prelude::*;
use std::env;
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;
use std::sync::mpsc;
use std::thread;
use std::time::Instant;

const PIPELINE_BATCH_SIZE: usize = 2048;
const PIPELINE_QUEUE_DEPTH: usize = 4;

struct ReadStat {
    bases: u64,
    mapped: u64,
    supps: u64,
    multi_routed: u64,
    zero_vote: u64,
    decoy_absorbed: u64,
    unmapped_no_hit: u64,
    ext_attempts: u64,
    ext_failed: u64,
    mapq_reversed: u64,
    route_ns: u64,
    seed_ns: u64,
    chain_ns: u64,
    ext_ns: u64,
}

fn spawn_fastq_reader(
    mut reader: FastqReader,
) -> (
    mpsc::Receiver<io::Result<Vec<crate::dna::FastqRecord>>>,
    thread::JoinHandle<()>,
) {
    let (tx, rx) = mpsc::sync_channel(PIPELINE_QUEUE_DEPTH);
    let handle = thread::spawn(move || loop {
        match reader.next_batch(PIPELINE_BATCH_SIZE) {
            Ok(batch) if batch.is_empty() => break,
            Ok(batch) => {
                if tx.send(Ok(batch)).is_err() {
                    break;
                }
            }
            Err(e) => {
                let _ = tx.send(Err(e));
                break;
            }
        }
    });
    (rx, handle)
}

fn spawn_stdout_writer(
    header: Option<String>,
) -> (
    mpsc::SyncSender<Vec<String>>,
    thread::JoinHandle<io::Result<()>>,
) {
    let (tx, rx) = mpsc::sync_channel::<Vec<String>>(PIPELINE_QUEUE_DEPTH);
    let handle = thread::spawn(move || -> io::Result<()> {
        let stdout = io::stdout();
        let mut out_w = BufWriter::with_capacity(16 << 20, stdout.lock());
        if let Some(hdr) = header {
            out_w.write_all(hdr.as_bytes())?;
        }
        for batch in rx {
            for s in batch {
                if !s.is_empty() {
                    out_w.write_all(s.as_bytes())?;
                }
            }
        }
        out_w.flush()
    });
    (tx, handle)
}

const USAGE_BODY: &str = "\
Usage:
  tagalign <command> [options]

Commands:
  index       Build a single-chromosome index (.tidx) from a pangenome GFA
  align       Align reads to an index (.tidx or whole-genome .wgs)
  build-wgs   Combine per-chromosome .tidx indexes into a whole-genome index (.wgs)
  align-wgs   Same as 'align'; kept for existing pipelines
  upgrade     Rewrite an older .tidx in the current on-disk format
  selftest    Check this installation on a built-in miniature pangenome

Quick start:
  tagalign index --gfa panel.gfa --ref-prefix GRCh38 --out panel.tidx
  tagalign align --index panel.tidx --reads reads.fastq.gz -x hifi --format sam > out.sam

Presets (-x / --preset):
  hifi        PacBio HiFi / CCS reads (default: stride 300, affine +2/-8, O1=12,E1=4,O2=52,E2=2)
  ont         Oxford Nanopore R10.4.1 simplex reads (stride 80, k_min=15, affine +2/-4, O1=4,E1=2,O2=24,E2=1)
  ont-duplex  Oxford Nanopore R10.4.1 duplex reads (stride 180, k_min=17, affine +2/-6, O1=8,E1=4,O2=48,E2=2)

Options:
  -h, --help     Show this help and exit
  -V, --version  Show version and exit

Run 'tagalign <command> --help' for the options of one command.";

const HELP_INDEX: &str = "\
Build a single-chromosome index (.tidx) from a pangenome GFA.

Usage:
  tagalign index --gfa <in.gfa> --out <out.tidx> [options]

Required:
  -g, --gfa <FILE>      Input GFA with S lines and P or W haplotype paths
  -o, --out <FILE>      Output index file

Options:
      --ref-prefix <S>  Text that identifies the reference path name [GRCh38]
      --max-haps <N>    Keep only the first N haplotypes, reference included [all]
      --tag-rate <N>    Store one position tag every N bases, 1 to 128. Larger
                        values give a smaller index and slower lookups [16]
      --pfp             Force the prefix-free parsing builder (low RAM, large panels)
      --sais            Force the SA-IS builder (fast, small panels)
                        The builder is chosen from the panel size by default.
      --no-canonicalize Keep the GFA's node orientations as written
  -h, --help            Show this help and exit

Example:
  tagalign index --gfa chr20.gfa --ref-prefix GRCh38 --out chr20.tidx";

const ALIGN_COMMON_OPTS: &str = "\
\x20 -x, --preset <P>      Read type: hifi, ont or ont-duplex [hifi]
  -t, --threads <N>     Worker threads [all available cores]
  -f, --format <F>      Output format: paf or sam [paf]
      --MD              Add the MD tag to SAM records
  -R, --rg <LINE>       SAM read group, e.g. '@RG\\tID:run1\\tSM:HG002'
  -y, --copy-comment    Copy FASTQ header comments to the output records
      --cigar-m         Write M in CIGAR strings instead of = and X
      --secondary <N>   Emit up to N secondary alignments (FLAG 256) [0]
      --no-supplementary
                        Do not emit split-read supplementary records (FLAG 2048)
      --stride <N>      Distance in bases between seed probes on a read.
                        Overrides the preset; smaller is more sensitive and slower";

const ALIGN_ADVANCED_OPTS: &str = "\
Advanced:
      --single-piece-gap  Use a one-piece affine gap model instead of two-piece
      --no-polish         Skip the alignment polishing step";

fn usage_text() -> String {
    format!(
        "tagalign v{} — Graphless Compressed Pangenome Long-Read Aligner (HiFi & ONT)\n\n{}",
        env!("CARGO_PKG_VERSION"),
        USAGE_BODY
    )
}

/// Help text for one subcommand, or `None` if the name is not a subcommand.
fn command_help(cmd: &str) -> Option<String> {
    match cmd {
        "index" => Some(HELP_INDEX.to_string()),
        "align" => Some(format!(
            "Align reads to a .tidx or whole-genome .wgs index. Output goes to standard output.\n\
             \n\
             Usage:\n  tagalign align --index <in.tidx|genome.wgs> --reads <reads|-> [options]\n\
             \n\
             Required:\n\
             \x20 -i, --index <FILE>    Index from 'tagalign index' (.tidx) or 'tagalign build-wgs'\n\
             \x20                       (.wgs). The kind is detected from the file\n\
             \x20 -r, --reads <FILE>    FASTQ, FASTA or BAM, optionally gzipped; '-' reads\n\
             \x20                       standard input. The format is detected from the content\n\
             \n\
             Options:\n{}\n\
             \x20     --ref-name <NAME> Reference name to write instead of the indexed path name\n\
             \x20                       (.tidx indexes only)\n\
             \x20 -h, --help            Show this help and exit\n\
             \n{}\n\
             \n\
             Example:\n\
             \x20 tagalign align --index chr20.tidx --reads reads.fastq.gz -x hifi -t 8 \\\n\
             \x20   --format sam --MD | samtools sort -o out.bam -",
            ALIGN_COMMON_OPTS, ALIGN_ADVANCED_OPTS
        )),
        "align-wgs" => Some(format!(
            "Align reads to a whole-genome .wgs index. Output goes to standard output.\n\
             \n\
             Usage:\n  tagalign align-wgs --wgs <genome.wgs> --reads <reads|-> [options]\n\
             \n\
             Required:\n\
             \x20 -w, --wgs <FILE>      Index from 'tagalign build-wgs' (.wgs). A .tidx is accepted too\n\
             \x20 -r, --reads <FILE>    FASTQ, FASTA or BAM, optionally gzipped; '-' reads\n\
             \x20                       standard input. The format is detected from the content\n\
             \n\
             Options:\n{}\n\
             \x20 -h, --help            Show this help and exit\n\
             \n{}\n\
             \n\
             Example:\n\
             \x20 tagalign align-wgs --wgs genome.wgs --reads reads.fastq.gz -x hifi -t 24 \\\n\
             \x20   --format sam --MD | samtools sort -o out.bam -",
            ALIGN_COMMON_OPTS, ALIGN_ADVANCED_OPTS
        )),
        "build-wgs" => Some(
            "Combine per-chromosome .tidx indexes into one whole-genome index (.wgs).\n\
             \n\
             Usage:\n  tagalign build-wgs --manifest <chroms.tsv> --out <genome.wgs> [options]\n\
             \n\
             Required:\n\
             \x20 -m, --manifest <FILE> Tab-separated file: chromosome name, then .tidx path.\n\
             \x20                       Relative paths are resolved from the manifest's folder\n\
             \x20 -o, --out <FILE>      Output whole-genome index\n\
             \n\
             Options:\n\
             \x20 -w, --window <N>      Minimizer window used to route reads to chromosomes [61]\n\
             \x20 -h, --help            Show this help and exit"
                .to_string(),
        ),
        "upgrade" => Some(
            "Rewrite an older .tidx index in the current on-disk format.\n\
             \n\
             Usage:\n  tagalign upgrade --in <old.tidx> --out <new.tidx>\n\
             \n\
             Required:\n\
             \x20 -i, --in <FILE>       Existing index\n\
             \x20 -o, --out <FILE>      Upgraded index to write\n\
             \n\
             Options:\n\
             \x20 -h, --help            Show this help and exit"
                .to_string(),
        ),
        "selftest" => Some(
            "Check this installation. Builds an index from a built-in miniature pangenome,\n\
             aligns 13 built-in reads and verifies the result. Takes under a second and\n\
             needs no input files or network access.\n\
             \n\
             Usage:\n  tagalign selftest\n\
             \n\
             Exit status is 0 on PASS and 1 on FAIL."
                .to_string(),
        ),
        _ => None,
    }
}

/// Worker threads when `-t` is not given: every core the process may use.
fn default_threads() -> usize {
    thread::available_parallelism().map(|n| n.get()).unwrap_or(2)
}

#[derive(PartialEq, Eq, Clone, Copy)]
enum IndexKind {
    Tidx,
    Wgs,
}

/// Decide whether a path is a single `.tidx` index or a whole-genome `.wgs` manifest by
/// looking at its first bytes. `None` if it is unreadable or neither (the loader reports it).
fn sniff_index_kind(path: &str) -> Option<IndexKind> {
    use std::io::Read;
    let mut head = [0u8; 13];
    let n = std::fs::File::open(path).ok()?.read(&mut head).ok()?;
    let head = &head[..n];
    if head.starts_with(b"#TAGIDX05_WGS") {
        Some(IndexKind::Wgs)
    } else if head.starts_with(b"TAGIDX") {
        Some(IndexKind::Tidx)
    } else {
        None
    }
}

/// `align` and `align-wgs` accept either index kind. If the file given to one command is the
/// other kind, return the arguments rewritten for the command that handles it.
fn reroute_align_args(args: &[String], from_wgs_cmd: bool) -> Option<Vec<String>> {
    let (flags, want, to_flag): (&[&str], IndexKind, &str) = if from_wgs_cmd {
        (&["--wgs", "-w"], IndexKind::Tidx, "--index")
    } else {
        (&["--index", "-i"], IndexKind::Wgs, "--wgs")
    };
    let pos = args.iter().position(|a| flags.contains(&a.as_str()))?;
    if sniff_index_kind(args.get(pos + 1)?) != Some(want) {
        return None;
    }
    if !from_wgs_cmd && args.iter().any(|a| a == "--ref-name") {
        cli_err("--ref-name applies to a single .tidx index, not a whole-genome .wgs index");
    }
    let mut out = args.to_vec();
    out[pos] = to_flag.to_string();
    Some(out)
}

const SELFTEST_GFA: &[u8] = include_bytes!("../testdata/mini_pangenome.gfa");
const SELFTEST_READS: &[u8] = include_bytes!("../testdata/mini_reads.fastq.gz");

/// Index and align the built-in miniature dataset with this binary and verify the output.
fn cmd_selftest(args: &[String]) -> io::Result<()> {
    for a in args {
        match a.as_str() {
            "-h" | "--help" => help_exit("selftest"),
            other => cli_err(&format!("unknown argument '{}' for selftest", other)),
        }
    }
    let t0 = Instant::now();
    let dir = env::temp_dir().join(format!("tagalign_selftest_{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let result = selftest_in(&dir);
    let _ = std::fs::remove_dir_all(&dir);
    match result {
        Ok(summary) => {
            println!(
                "tagalign selftest: PASS ({}) in {:.2}s",
                summary,
                t0.elapsed().as_secs_f64()
            );
            Ok(())
        }
        Err(e) => {
            println!("tagalign selftest: FAIL");
            Err(e)
        }
    }
}

fn selftest_in(dir: &std::path::Path) -> io::Result<String> {
    use std::process::Command;
    let fail = |msg: String| io::Error::new(io::ErrorKind::Other, msg);
    let exe = env::current_exe()?;
    let gfa = dir.join("mini.gfa");
    let reads = dir.join("mini_reads.fastq.gz");
    let idx = dir.join("mini.tidx");
    std::fs::write(&gfa, SELFTEST_GFA)?;
    std::fs::write(&reads, SELFTEST_READS)?;

    let o = Command::new(&exe)
        .args(["index", "--ref-prefix", "REF", "--gfa"])
        .arg(&gfa)
        .arg("--out")
        .arg(&idx)
        .output()?;
    if !o.status.success() {
        return Err(fail(format!(
            "selftest: index step failed:\n{}",
            String::from_utf8_lossy(&o.stderr)
        )));
    }
    let o = Command::new(&exe)
        .args(["align", "-x", "hifi", "-t", "2", "--format", "sam", "--MD", "--index"])
        .arg(&idx)
        .arg("--reads")
        .arg(&reads)
        .output()?;
    if !o.status.success() {
        return Err(fail(format!(
            "selftest: align step failed:\n{}",
            String::from_utf8_lossy(&o.stderr)
        )));
    }
    let sam = String::from_utf8_lossy(&o.stdout);
    let (mut primary, mut mapped, mut found_ins) = (0usize, 0usize, false);
    for line in sam.lines().filter(|l| !l.starts_with('@')) {
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 11 {
            return Err(fail(format!("selftest: malformed SAM record: {}", line)));
        }
        let flag: u32 = f[1]
            .parse()
            .map_err(|_| fail(format!("selftest: bad SAM flag in: {}", line)))?;
        if flag & 0x900 != 0 {
            continue;
        }
        primary += 1;
        if flag & 4 == 0 {
            mapped += 1;
        }
        if f[0] == "read_09_hap2_fwd" && f[5].contains("120I") {
            found_ins = true;
        }
    }
    if primary != 13 || mapped != 12 {
        return Err(fail(format!(
            "selftest: expected 12 of 13 reads mapped, got {} of {}",
            mapped, primary
        )));
    }
    if !found_ins {
        return Err(fail(
            "selftest: the 120 bp insertion in read_09_hap2_fwd was not reported".to_string(),
        ));
    }
    Ok("12 of 13 reads mapped, 120 bp insertion found".to_string())
}

/// Print a subcommand's help to stdout and exit 0 (the user asked for it).
fn help_exit(cmd: &str) -> ! {
    println!("{}", command_help(cmd).unwrap_or_else(usage_text));
    std::process::exit(0);
}

fn cli_err(msg: &str) -> ! {
    eprintln!("tagalign: error: {}", msg);
    eprintln!("Run 'tagalign --help' or 'tagalign <command> --help' for usage.");
    std::process::exit(2);
}

fn next_arg<'a>(args: &'a [String], i: &mut usize, flag: &str) -> &'a str {
    *i += 1;
    if *i >= args.len() {
        cli_err(&format!("missing value for {}", flag));
    }
    &args[*i]
}

fn parse_usize_arg(val: &str, flag: &str) -> usize {
    val.parse::<usize>()
        .unwrap_or_else(|_| cli_err(&format!("invalid integer '{}' for {}", val, flag)))
}

fn parse_preset_arg(val: &str) -> Preset {
    Preset::from_str(val).unwrap_or_else(|| {
        cli_err(&format!(
            "unsupported preset '{}' (expected 'hifi', 'ont', or 'ont-duplex')",
            val
        ))
    })
}

/// Parse a minimap2-compatible `-R '@RG\tID:sample1\tSM:HG002'` read-group line.
/// Returns `(unescaped_header_line, rg_id)`.
fn parse_rg_arg(raw: &str) -> (String, String) {
    let header_line = raw.replace("\\t", "\t");
    if !header_line.starts_with("@RG\t") {
        cli_err(&format!(
            "invalid -R/--rg line '{}': must start with '@RG\\t'",
            raw
        ));
    }
    let mut rg_id: Option<String> = None;
    for field in header_line.split('\t').skip(1) {
        if let Some(id) = field.strip_prefix("ID:") {
            if !id.is_empty() {
                rg_id = Some(id.to_string());
                break;
            }
        }
    }
    let id = rg_id.unwrap_or_else(|| {
        cli_err(&format!(
            "invalid -R/--rg line '{}': missing non-empty 'ID:' tag",
            raw
        ))
    });
    (header_line, id)
}

/// Format primary + supplementary (`flag 2048` + mutual `SA:Z:`) + secondary (`flag 256`) alignments
/// for a single read in either SAM or PAF format.
struct EmittedAln<'a> {
    aln: &'a Alignment,
    ph_span: (&'a str, u32, u32),
    t_ovr: Option<&'a str>,
}

impl<'a> EmittedAln<'a> {
    #[inline]
    fn from_graph(
        aln: &'a Alignment,
        graph: &'a PangenomeGraph,
        t_ovr: Option<&'a str>,
    ) -> Self {
        let ph_span = graph.resolve_hap_source(aln.hap_id as usize, aln.hap_start, aln.hap_end);
        Self {
            aln,
            ph_span,
            t_ovr,
        }
    }
}

fn emit_read_records(
    primary: &EmittedAln<'_>,
    supplementaries: &[EmittedAln<'_>],
    secondaries: &[EmittedAln<'_>],
    read_seq: &[u8],
    read_qual: &[u8],
    emit_sam: bool,
    sam_opts: SamFormatOpts<'_>,
    out: &mut String,
) {
    if !emit_sam {
        format_paf_ext(primary.aln, primary.ph_span, primary.t_ovr, 'P', out);
        for s in supplementaries {
            format_paf_ext(s.aln, s.ph_span, s.t_ovr, 'S', out);
        }
        for s in secondaries {
            format_paf_ext(s.aln, s.ph_span, s.t_ovr, 'S', out);
        }
        return;
    }

    // Build mutual SA:Z: tags across primary + supplementaries per SAM v1.6 specification.
    if supplementaries.is_empty() {
        format_sam_ext(
            primary.aln,
            primary.ph_span,
            primary.t_ovr,
            read_seq,
            read_qual,
            0,
            None,
            sam_opts,
            out,
        );
    } else {
        let mut entries: Vec<String> = Vec::with_capacity(1 + supplementaries.len());
        entries.push(format_sa_entry(primary.aln, primary.t_ovr, sam_opts.use_m_cigar));
        for s in supplementaries {
            entries.push(format_sa_entry(s.aln, s.t_ovr, sam_opts.use_m_cigar));
        }

        // Primary record: SA:Z: lists all supplementaries
        let mut prim_sa = String::new();
        for e in &entries[1..] {
            prim_sa.push_str(e);
        }
        format_sam_ext(
            primary.aln,
            primary.ph_span,
            primary.t_ovr,
            read_seq,
            read_qual,
            0,
            Some(&prim_sa),
            sam_opts,
            out,
        );

        // Each supplementary record (flag 2048): SA:Z: lists primary + all other supplementaries
        let mut supp_sa = String::new();
        for (idx_s, s) in supplementaries.iter().enumerate() {
            let my_i = idx_s + 1;
            supp_sa.clear();
            for (j, e) in entries.iter().enumerate() {
                if j != my_i {
                    supp_sa.push_str(e);
                }
            }
            format_sam_ext(
                s.aln,
                s.ph_span,
                s.t_ovr,
                read_seq,
                read_qual,
                2048,
                Some(&supp_sa),
                sam_opts,
                out,
            );
        }
    }

    // Secondary paralog records (flag 256, SEQ=*, QUAL=*)
    for s in secondaries {
        format_sam_ext(
            s.aln,
            s.ph_span,
            s.t_ovr,
            read_seq,
            read_qual,
            256,
            None,
            sam_opts,
            out,
        );
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!("{}", usage_text());
        std::process::exit(2);
    }
    let full_cmd = args.join(" ");

    let res = match args[1].as_str() {
        "-h" | "--help" => {
            println!("{}", usage_text());
            std::process::exit(0);
        }
        // `tagalign help` and `tagalign help <command>`
        "help" => match args.get(2) {
            None => {
                println!("{}", usage_text());
                std::process::exit(0);
            }
            Some(c) if command_help(c).is_some() => help_exit(c),
            Some(c) => cli_err(&format!("unknown command '{}'", c)),
        },
        "-V" | "--version" => {
            println!("tagalign {}", env!("CARGO_PKG_VERSION"));
            std::process::exit(0);
        }
        "index" => cmd_index(&args[2..]),
        "align" => match reroute_align_args(&args[2..], false) {
            Some(wgs_args) => cmd_align_wgs(&wgs_args, &full_cmd),
            None => cmd_align(&args[2..], &full_cmd),
        },
        "upgrade" => cmd_upgrade(&args[2..]),
        "build-wgs" => cmd_build_wgs(&args[2..]),
        "align-wgs" => match reroute_align_args(&args[2..], true) {
            Some(tidx_args) => cmd_align(&tidx_args, &full_cmd),
            None => cmd_align_wgs(&args[2..], &full_cmd),
        },
        "selftest" => cmd_selftest(&args[2..]),
        other if other.starts_with('-') => cli_err(&format!(
            "unknown option '{}' (expected a command first, e.g. 'tagalign align ...')",
            other
        )),
        other => cli_err(&format!("unknown command '{}'", other)),
    };

    if let Err(e) = res {
        eprintln!("tagalign: error: {}", e);
        std::process::exit(1);
    }
}

fn cmd_upgrade(args: &[String]) -> io::Result<()> {
    let mut in_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => help_exit("upgrade"),
            "--in" | "-i" => {
                let v = next_arg(args, &mut i, "--in");
                in_path = Some(PathBuf::from(v));
            }
            "--out" | "-o" => {
                let v = next_arg(args, &mut i, "--out");
                out_path = Some(PathBuf::from(v));
            }
            other => cli_err(&format!("unknown argument '{}' for upgrade", other)),
        }
        i += 1;
    }
    let in_path = in_path.unwrap_or_else(|| cli_err("--in is required for upgrade"));
    let out_path = out_path.unwrap_or_else(|| cli_err("--out is required for upgrade"));
    let t0 = Instant::now();
    let idx = TagIndex::load(&in_path)?;
    eprintln!(
        "[tagalign upgrade] Loaded {} ({} rows, {} haps) in {:.2}s",
        in_path.display(),
        idx.rows.len(),
        idx.graph.num_haps(),
        t0.elapsed().as_secs_f64()
    );
    let ts = Instant::now();
    idx.save(&out_path)?;
    eprintln!(
        "[tagalign upgrade] Saved zero-copy TAGIDX05 {} in {:.2}s",
        out_path.display(),
        ts.elapsed().as_secs_f64()
    );
    Ok(())
}

fn cmd_index(args: &[String]) -> io::Result<()> {
    let mut gfa_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut ref_prefix = String::from("GRCh38");
    let mut max_haps: Option<usize> = None;
    let mut force_mode: Option<&'static str> = None;
    let mut canonicalize = true;
    let mut tag_rate: u32 = TAG_SAMPLE_RATE;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => help_exit("index"),
            "--gfa" | "-g" => {
                let v = next_arg(args, &mut i, "--gfa");
                gfa_path = Some(PathBuf::from(v));
            }
            "--out" | "-o" => {
                let v = next_arg(args, &mut i, "--out");
                out_path = Some(PathBuf::from(v));
            }
            "--ref-prefix" => {
                ref_prefix = next_arg(args, &mut i, "--ref-prefix").to_string();
            }
            "--max-haps" => {
                let v = next_arg(args, &mut i, "--max-haps");
                let n = parse_usize_arg(v, "--max-haps");
                if n == 0 {
                    cli_err("--max-haps must be >= 1");
                }
                max_haps = Some(n);
            }
            "--tag-rate" => {
                let v = next_arg(args, &mut i, "--tag-rate");
                let n = parse_usize_arg(v, "--tag-rate");
                if n == 0 || n > 128 {
                    cli_err("--tag-rate must be between 1 and 128");
                }
                tag_rate = n as u32;
            }
            "--pfp" => {
                force_mode = Some("pfp");
            }
            "--sais" => {
                force_mode = Some("sais");
            }
            "--no-canonicalize" => {
                canonicalize = false;
            }
            other => cli_err(&format!("unknown argument '{}' for index", other)),
        }
        i += 1;
    }

    let gfa_path = gfa_path.unwrap_or_else(|| cli_err("--gfa is required for index"));
    let out_path = out_path.unwrap_or_else(|| cli_err("--out is required for index"));

    let t0 = Instant::now();
    let graph = PangenomeGraph::from_gfa_opts(&gfa_path, &ref_prefix, max_haps, canonicalize)?;
    eprintln!(
        "[tagalign index] Parsed GFA ({} nodes, {} logical haps, ref={} {} bp, canonicalize={}, tag_rate={}) in {:.2}s",
        graph.nodes.len(),
        graph.hap_names.len(),
        graph.ref_name,
        graph.ref_len,
        canonicalize,
        tag_rate,
        t0.elapsed().as_secs_f64()
    );

    let idx = match force_mode {
        Some("pfp") => TagIndex::build_pfp_with_rate(graph, tag_rate),
        Some("sais") => TagIndex::build_sais_with_rate(graph, tag_rate),
        _ => TagIndex::build_with_rate(graph, tag_rate),
    };
    let ts = Instant::now();
    idx.save(&out_path)?;
    eprintln!(
        "[tagalign index] Saved {} in {:.2}s (total {:.2}s)",
        out_path.display(),
        ts.elapsed().as_secs_f64(),
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

fn cmd_align(args: &[String], full_cmd: &str) -> io::Result<()> {
    let mut idx_path: Option<PathBuf> = None;
    let mut reads_path: Option<PathBuf> = None;
    let mut threads: usize = default_threads();
    let mut preset = Preset::Hifi;
    let mut stride_override: Option<usize> = None;
    let mut out_fmt = String::from("paf");
    let mut ref_name_override: Option<String> = None;
    let mut two_piece = true;
    let mut polish = true;
    let mut emit_md = false;
    let mut use_m_cigar = false;
    let mut copy_comment = false;
    let mut rg_raw: Option<String> = None;
    let mut align_opts = AlignOpts::default();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => help_exit("align"),
            "--index" | "-i" => {
                let v = next_arg(args, &mut i, "--index");
                idx_path = Some(PathBuf::from(v));
            }
            "--reads" | "-r" => {
                let v = next_arg(args, &mut i, "--reads");
                reads_path = Some(PathBuf::from(v));
            }
            "-x" | "--preset" => {
                let v = next_arg(args, &mut i, "-x/--preset");
                preset = parse_preset_arg(v);
            }
            "-t" | "--threads" => {
                let v = next_arg(args, &mut i, "--threads");
                threads = parse_usize_arg(v, "--threads").max(1);
            }
            "--stride" => {
                let v = next_arg(args, &mut i, "--stride");
                stride_override = Some(parse_usize_arg(v, "--stride").max(1));
            }
            "--format" | "-f" => {
                out_fmt = next_arg(args, &mut i, "--format").to_ascii_lowercase();
            }
            "--ref-name" => {
                ref_name_override = Some(next_arg(args, &mut i, "--ref-name").to_string());
            }
            "-R" | "--rg" => {
                rg_raw = Some(next_arg(args, &mut i, "-R/--rg").to_string());
            }
            "--MD" => {
                emit_md = true;
            }
            "-y" | "--copy-comment" => {
                copy_comment = true;
            }
            "--cigar-m" => {
                use_m_cigar = true;
            }
            "--no-supplementary" => {
                align_opts.emit_supplementary = false;
            }
            "--secondary" => {
                let v = next_arg(args, &mut i, "--secondary");
                align_opts.max_secondary = parse_usize_arg(v, "--secondary");
            }
            "--single-piece-gap" => {
                two_piece = false;
            }
            "--no-polish" => {
                polish = false;
            }
            other => cli_err(&format!("unknown argument '{}' for align", other)),
        }
        i += 1;
    }

    let idx_path = idx_path.unwrap_or_else(|| cli_err("--index is required for align"));
    let reads_path = reads_path.unwrap_or_else(|| cli_err("--reads is required for align"));
    let emit_sam = match out_fmt.as_str() {
        "sam" => true,
        "paf" => false,
        other => cli_err(&format!(
            "unsupported --format '{}' (expected 'sam' or 'paf')",
            other
        )),
    };
    let rg_parsed = rg_raw.as_deref().map(parse_rg_arg);
    let rg_line = rg_parsed.as_ref().map(|(l, _)| l.as_str());
    let rg_id = rg_parsed.as_ref().map(|(_, id)| id.as_str());

    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()
        .map_err(|e| io::Error::new(io::ErrorKind::Other, format!("thread pool error: {}", e)))?;

    let t_load = Instant::now();
    let idx = TagIndex::load(&idx_path)?;
    let mut seed_params = SeedParams::from_preset(preset);
    if let Some(st) = stride_override {
        seed_params.stride = st;
    }
    let score_params = ScoreParams::from_preset(preset);
    eprintln!(
        "[tagalign align] Loaded mmap index ({} Move-TAG rows, k={}, rate={}, {} haps) in {:.4}s | preset={} stride={} supp={} sec={}",
        idx.rows.len(),
        idx.kmer_k,
        idx.sample_rate,
        idx.graph.hap_names.len(),
        t_load.elapsed().as_secs_f64(),
        preset.as_str(),
        seed_params.stride,
        align_opts.emit_supplementary,
        align_opts.max_secondary,
    );

    let t_map = Instant::now();
    let reader = FastqReader::open(&reads_path)?;
    let hdr_ref_name = ref_name_override.as_deref().unwrap_or(&idx.graph.ref_name);
    let header = if emit_sam {
        Some(format_sam_header_with_rg(
            &[(hdr_ref_name, idx.graph.ref_len)],
            rg_line,
            Some(full_cmd),
        ))
    } else {
        None
    };

    let (rx_batches, reader_handle) = spawn_fastq_reader(reader);
    let (tx_out, writer_handle) = spawn_stdout_writer(header);

    let mut total_reads = 0u64;
    let mut total_bases = 0u64;
    let mut mapped_reads = 0u64;
    let mut supp_count = 0u64;
    let mut ext_attempts = 0u64;
    let mut ext_failed = 0u64;
    let mut mapq_reversals = 0u64;
    let mut seed_ns = 0u64;
    let mut chain_ns = 0u64;
    let mut ext_ns = 0u64;
    let t_ovr = ref_name_override.as_deref();

    for batch_res in rx_batches {
        let batch = batch_res?;
        let batch_out: Vec<(String, ReadStat)> = batch
            .par_iter()
            .map_init(
                || {
                    let mut es = ExtendScratch::new();
                    es.dp.two_piece = two_piece;
                    es.dp.score = score_params;
                    es.polish = polish;
                    es.emit_md = emit_md;
                    (SeedScratch::new(), es)
                },
                |(s_scratch, e_scratch), rec| {
                    let ea0 = e_scratch.ext_attempts;
                    let ef0 = e_scratch.ext_failed;
                    let (res, s_ns, c_ns, e_ns) = align_read_on_shard(
                        &idx,
                        rec,
                        &seed_params,
                        align_opts,
                        s_scratch,
                        e_scratch,
                    );
                    let ea_d = e_scratch.ext_attempts - ea0;
                    let ef_d = e_scratch.ext_failed - ef0;

                    let comment = if copy_comment {
                        rec.comment.as_deref()
                    } else {
                        None
                    };
                    let sam_opts = SamFormatOpts {
                        rg_id,
                        use_m_cigar,
                        comment,
                    };

                    let mut line = String::new();
                    let (mapped, supps_n) = if let Some(prim) = &res.primary {
                        let prim_e = EmittedAln::from_graph(prim, &idx.graph, t_ovr);
                        let supps: Vec<EmittedAln<'_>> = res
                            .supplementaries
                            .iter()
                            .map(|a| EmittedAln::from_graph(a, &idx.graph, t_ovr))
                            .collect();
                        let secs: Vec<EmittedAln<'_>> = res
                            .secondaries
                            .iter()
                            .map(|a| EmittedAln::from_graph(a, &idx.graph, t_ovr))
                            .collect();
                        emit_read_records(
                            &prim_e,
                            &supps,
                            &secs,
                            &rec.seq,
                            &rec.qual,
                            emit_sam,
                            sam_opts,
                            &mut line,
                        );
                        (1u64, res.supplementaries.len() as u64)
                    } else {
                        if emit_sam {
                            format_sam_unmapped_rg(
                                &rec.name,
                                &rec.seq,
                                &rec.qual,
                                rg_id,
                                comment,
                                &mut line,
                            );
                        }
                        (0u64, 0u64)
                    };
                    (
                        line,
                        ReadStat {
                            bases: rec.seq.len() as u64,
                            mapped,
                            supps: supps_n,
                            multi_routed: 0,
                            zero_vote: 0,
                            decoy_absorbed: 0,
                            unmapped_no_hit: 1 - mapped,
                            ext_attempts: ea_d,
                            ext_failed: ef_d,
                            mapq_reversed: res.mapq_reversed as u64,
                            route_ns: 0,
                            seed_ns: s_ns,
                            chain_ns: c_ns,
                            ext_ns: e_ns,
                        },
                    )
                },
            )
            .collect();

        let mut lines = Vec::with_capacity(batch_out.len());
        for (line, st) in batch_out {
            total_reads += 1;
            total_bases += st.bases;
            mapped_reads += st.mapped;
            supp_count += st.supps;
            ext_attempts += st.ext_attempts;
            ext_failed += st.ext_failed;
            mapq_reversals += st.mapq_reversed;
            seed_ns += st.seed_ns;
            chain_ns += st.chain_ns;
            ext_ns += st.ext_ns;
            lines.push(line);
        }
        if tx_out.send(lines).is_err() {
            break;
        }
    }
    drop(tx_out);
    let _ = reader_handle.join();
    writer_handle
        .join()
        .map_err(|_| io::Error::new(io::ErrorKind::Other, "stdout writer thread panicked"))??;

    let wall_s = t_map.elapsed().as_secs_f64();
    let n_mbp = total_bases as f64 / 1e6;
    eprintln!(
        "[tagalign align] Mapped {}/{} reads ({:.2} Mbp, {} supp, ext_failed={}/{}, mapq_rev={}) in {:.3}s ({:.2} Mbp/s wall) | stage sum: seed={:.3}s chain={:.3}s extend={:.3}s",
        mapped_reads,
        total_reads,
        n_mbp,
        supp_count,
        ext_failed,
        ext_attempts,
        mapq_reversals,
        wall_s,
        n_mbp / wall_s.max(1e-6),
        seed_ns as f64 / 1e9,
        chain_ns as f64 / 1e9,
        ext_ns as f64 / 1e9,
    );

    Ok(())
}

fn cmd_build_wgs(args: &[String]) -> io::Result<()> {
    let mut manifest_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut window_w: usize = 61;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => help_exit("build-wgs"),
            "--manifest" | "-m" => {
                let v = next_arg(args, &mut i, "--manifest");
                manifest_path = Some(PathBuf::from(v));
            }
            "--out" | "-o" => {
                let v = next_arg(args, &mut i, "--out");
                out_path = Some(PathBuf::from(v));
            }
            "--window" | "-w" => {
                let v = next_arg(args, &mut i, "--window");
                window_w = parse_usize_arg(v, "--window").max(1);
            }
            other => cli_err(&format!("unknown argument '{}' for build-wgs", other)),
        }
        i += 1;
    }

    let manifest_path =
        manifest_path.unwrap_or_else(|| cli_err("--manifest is required for build-wgs"));
    let out_path = out_path.unwrap_or_else(|| cli_err("--out is required for build-wgs"));
    let t0 = Instant::now();
    WgsIndex::build_and_save(&manifest_path, &out_path, window_w)?;
    eprintln!(
        "[tagalign build-wgs] Built multi-chromosome WGS index {} (w={}) in {:.2}s",
        out_path.display(),
        window_w,
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

fn cmd_align_wgs(args: &[String], full_cmd: &str) -> io::Result<()> {
    let mut wgs_path: Option<PathBuf> = None;
    let mut reads_path: Option<PathBuf> = None;
    let mut threads: usize = default_threads();
    let mut preset = Preset::Hifi;
    let mut stride_override: Option<usize> = None;
    let mut out_fmt = String::from("paf");
    let mut two_piece = true;
    let mut polish = true;
    let mut emit_md = false;
    let mut use_m_cigar = false;
    let mut copy_comment = false;
    let mut rg_raw: Option<String> = None;
    let mut align_opts = AlignOpts::default();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => help_exit("align-wgs"),
            "--wgs" | "-w" => {
                let v = next_arg(args, &mut i, "--wgs");
                wgs_path = Some(PathBuf::from(v));
            }
            "--reads" | "-r" => {
                let v = next_arg(args, &mut i, "--reads");
                reads_path = Some(PathBuf::from(v));
            }
            "-x" | "--preset" => {
                let v = next_arg(args, &mut i, "-x/--preset");
                preset = parse_preset_arg(v);
            }
            "-t" | "--threads" => {
                let v = next_arg(args, &mut i, "--threads");
                threads = parse_usize_arg(v, "--threads").max(1);
            }
            "--stride" => {
                let v = next_arg(args, &mut i, "--stride");
                stride_override = Some(parse_usize_arg(v, "--stride").max(1));
            }
            "--format" | "-f" => {
                out_fmt = next_arg(args, &mut i, "--format").to_ascii_lowercase();
            }
            "-R" | "--rg" => {
                rg_raw = Some(next_arg(args, &mut i, "-R/--rg").to_string());
            }
            "--MD" => {
                emit_md = true;
            }
            "-y" | "--copy-comment" => {
                copy_comment = true;
            }
            "--cigar-m" => {
                use_m_cigar = true;
            }
            "--no-supplementary" => {
                align_opts.emit_supplementary = false;
            }
            "--secondary" => {
                let v = next_arg(args, &mut i, "--secondary");
                align_opts.max_secondary = parse_usize_arg(v, "--secondary");
            }
            "--single-piece-gap" => {
                two_piece = false;
            }
            "--no-polish" => {
                polish = false;
            }
            other => cli_err(&format!("unknown argument '{}' for align-wgs", other)),
        }
        i += 1;
    }

    let wgs_path = wgs_path.unwrap_or_else(|| cli_err("--wgs is required for align-wgs"));
    let reads_path = reads_path.unwrap_or_else(|| cli_err("--reads is required for align-wgs"));
    let emit_sam = match out_fmt.as_str() {
        "sam" => true,
        "paf" => false,
        other => cli_err(&format!(
            "unsupported --format '{}' (expected 'sam' or 'paf')",
            other
        )),
    };
    let rg_parsed = rg_raw.as_deref().map(parse_rg_arg);
    let rg_line = rg_parsed.as_ref().map(|(l, _)| l.as_str());
    let rg_id = rg_parsed.as_ref().map(|(_, id)| id.as_str());

    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()
        .map_err(|e| io::Error::new(io::ErrorKind::Other, format!("thread pool error: {}", e)))?;

    let t_load = Instant::now();
    let wgs = WgsIndex::load(&wgs_path)?;
    let mut seed_params = SeedParams::from_preset(preset);
    if let Some(st) = stride_override {
        seed_params.stride = st;
    }
    let score_params = ScoreParams::from_preset(preset);

    let total_rows: usize = wgs.shards.iter().map(|s| s.rows.len()).sum();
    let total_ref_mb: f64 = wgs
        .shards
        .iter()
        .map(|s| s.graph.ref_len as f64)
        .sum::<f64>()
        / 1e6;
    let mut b_rows = 0u64;
    let mut b_kmer = 0u64;
    let mut b_ckpts = 0u64;
    let mut b_nodes = 0u64;
    let mut b_seqs = 0u64;
    let mut b_walks = 0u64;
    let mut b_offs = 0u64;
    let mut b_hckpts = 0u64;
    for s in &wgs.shards {
        b_rows += (s.rows.len() * std::mem::size_of::<crate::index::MoveTagRow>()) as u64;
        b_kmer += (s.kmer_table.len() * std::mem::size_of::<crate::index::KmerInterval>()) as u64;
        b_ckpts += ((s.next_char_run.len() + s.prev_char_run.len()) * std::mem::size_of::<[u32; 4]>()) as u64;
        b_nodes += (s.graph.nodes.len() * std::mem::size_of::<crate::gfa::NodeMeta>()) as u64;
        b_seqs += s.graph.node_seqs.len() as u64;
        b_walks += (s.graph.hap_walk_data.len() * std::mem::size_of::<u32>()) as u64;
        b_offs += (s.graph.hap_offset_data.len() * std::mem::size_of::<u32>()) as u64;
        b_hckpts += (s.graph.hap_ckpt_data.len() * std::mem::size_of::<crate::gfa::RefHapCkpt>()) as u64;
    }
    let gib = (1024.0_f64).powi(3);
    let b_tot = b_rows + b_kmer + b_ckpts + b_nodes + b_seqs + b_walks + b_offs + b_hckpts;
    eprintln!(
        "[tagalign align-wgs] Loaded {} zero-copy mmap chrom shards ({:.2} Mb ref, {} Move-TAG rows, router w={}) in {:.4}s | preset={} stride={} supp={} sec={}",
        wgs.shards.len(),
        total_ref_mb,
        total_rows,
        wgs.router.window_w,
        t_load.elapsed().as_secs_f64(),
        preset.as_str(),
        seed_params.stride,
        align_opts.emit_supplementary,
        align_opts.max_secondary,
    );
    eprintln!(
        "[tagalign align-wgs] Index section bytes (GiB): rows={:.3} kmer_tbl={:.3} char_ckpts={:.3} nodes={:.3} node_seqs={:.3} hap_walks={:.3} hap_offsets={:.3} hap_ckpts={:.3} total={:.3}",
        b_rows as f64 / gib,
        b_kmer as f64 / gib,
        b_ckpts as f64 / gib,
        b_nodes as f64 / gib,
        b_seqs as f64 / gib,
        b_walks as f64 / gib,
        b_offs as f64 / gib,
        b_hckpts as f64 / gib,
        b_tot as f64 / gib,
    );

    let is_decoy_chrom = |name: &str| -> bool {
        name.starts_with("decoy")
            || name.starts_with("chrDecoy")
            || name.eq_ignore_ascii_case("chrUn_decoys")
    };

    let t_map = Instant::now();
    let reader = FastqReader::open(&reads_path)?;
    let header = if emit_sam {
        let contigs: Vec<(&str, u32)> = wgs
            .chrom_names
            .iter()
            .zip(wgs.shards.iter())
            .filter(|(n, _)| !is_decoy_chrom(n))
            .map(|(n, s)| (n.as_str(), s.graph.ref_len))
            .collect();
        Some(format_sam_header_with_rg(&contigs, rg_line, Some(full_cmd)))
    } else {
        None
    };

    let (rx_batches, reader_handle) = spawn_fastq_reader(reader);
    let (tx_out, writer_handle) = spawn_stdout_writer(header);

    let mut total_reads = 0u64;
    let mut total_bases = 0u64;
    let mut mapped_reads = 0u64;
    let mut supp_count = 0u64;
    let mut multi_routed = 0u64;
    let mut zero_vote_reads = 0u64;
    let mut decoy_absorbed = 0u64;
    let mut unmapped_no_hit = 0u64;
    let mut ext_attempts = 0u64;
    let mut ext_failed = 0u64;
    let mut mapq_reversals = 0u64;
    let mut route_ns = 0u64;
    let mut seed_ns = 0u64;
    let mut chain_ns = 0u64;
    let mut ext_ns = 0u64;

    for batch_res in rx_batches {
        let batch = batch_res?;
        let batch_out: Vec<(String, ReadStat)> = batch
            .par_iter()
            .map_init(
                || {
                    let mut es = ExtendScratch::new();
                    es.dp.two_piece = two_piece;
                    es.dp.score = score_params;
                    es.polish = polish;
                    es.emit_md = emit_md;
                    (SeedScratch::new(), es)
                },
                |(s_scratch, e_scratch), rec| {
                    let ea0 = e_scratch.ext_attempts;
                    let ef0 = e_scratch.ext_failed;
                    let tr0 = Instant::now();
                    let (cand_chroms, n_cands) = wgs.router.route_read(&rec.seq);
                    let r_ns = tr0.elapsed().as_nanos() as u64;
                    let is_multi = if n_cands > 1 { 1u64 } else { 0u64 };
                    let is_zero_vote = if n_cands == 0 { 1u64 } else { 0u64 };

                    let mut shard_hits: Vec<(usize, crate::wgs::ShardAlignResult)> =
                        Vec::with_capacity(n_cands);
                    let mut s_ns_sum = 0u64;
                    let mut c_ns_sum = 0u64;
                    let mut e_ns_sum = 0u64;
                    let mut mq_rev = 0u64;

                    for &ci in &cand_chroms[..n_cands] {
                        let (res, s_ns, c_ns, e_ns) = align_read_on_shard(
                            &wgs.shards[ci],
                            rec,
                            &seed_params,
                            align_opts,
                            s_scratch,
                            e_scratch,
                        );
                        s_ns_sum += s_ns;
                        c_ns_sum += c_ns;
                        e_ns_sum += e_ns;
                        if res.mapq_reversed {
                            mq_rev += 1;
                        }

                        if res.primary.is_some() {
                            shard_hits.push((ci, res));
                        }
                    }
                    let ea_d = e_scratch.ext_attempts - ea0;
                    let ef_d = e_scratch.ext_failed - ef0;

                    let comment = if copy_comment {
                        rec.comment.as_deref()
                    } else {
                        None
                    };
                    let sam_opts = SamFormatOpts {
                        rg_id,
                        use_m_cigar,
                        comment,
                    };

                    let mut line = String::new();
                    if shard_hits.is_empty() {
                        if emit_sam {
                            format_sam_unmapped_rg(
                                &rec.name,
                                &rec.seq,
                                &rec.qual,
                                rg_id,
                                comment,
                                &mut line,
                            );
                        }
                        return (
                            line,
                            ReadStat {
                                bases: rec.seq.len() as u64,
                                mapped: 0,
                                supps: 0,
                                multi_routed: is_multi,
                                zero_vote: is_zero_vote,
                                decoy_absorbed: 0,
                                unmapped_no_hit: 1,
                                ext_attempts: ea_d,
                                ext_failed: ef_d,
                                mapq_reversed: mq_rev,
                                route_ns: r_ns,
                                seed_ns: s_ns_sum,
                                chain_ns: c_ns_sum,
                                ext_ns: e_ns_sum,
                            },
                        );
                    }

                    // Select highest-scoring chromosome shard as primary
                    let mut win_pos = 0usize;
                    for k in 1..shard_hits.len() {
                        let s_cur = shard_hits[k].1.primary.as_ref().unwrap().hap_score;
                        let s_win = shard_hits[win_pos].1.primary.as_ref().unwrap().hap_score;
                        if s_cur > s_win {
                            win_pos = k;
                        }
                    }
                    let (win_ci, mut win_res) = shard_hits.swap_remove(win_pos);

                    // Decoy-sink shard absorption: if a read aligns best to a linear decoy sink
                    // (hs38d1 / chrUn_* / *_random / chrEBV / chrM), do not force it onto a primary
                    // chr1-22 SegDup paralog; emit unmapped (FLAG 4) to keep @SQ 100% GRCh38-primary clean.
                    if is_decoy_chrom(&wgs.chrom_names[win_ci]) {
                        if emit_sam {
                            format_sam_unmapped_rg(
                                &rec.name,
                                &rec.seq,
                                &rec.qual,
                                rg_id,
                                comment,
                                &mut line,
                            );
                        }
                        return (
                            line,
                            ReadStat {
                                bases: rec.seq.len() as u64,
                                mapped: 0,
                                supps: 0,
                                multi_routed: is_multi,
                                zero_vote: is_zero_vote,
                                decoy_absorbed: 1,
                                unmapped_no_hit: 0,
                                ext_attempts: ea_d,
                                ext_failed: ef_d,
                                mapq_reversed: mq_rev,
                                route_ns: r_ns,
                                seed_ns: s_ns_sum,
                                chain_ns: c_ns_sum,
                                ext_ns: e_ns_sum,
                            },
                        );
                    }

                    let mut primary = win_res.primary.take().unwrap();

                    // Inspect runner-up chromosomes:
                    // - Overlapping hits (including decoy-sink shards!) calibrate cross-chromosome paralog MAPQ
                    // - Non-overlapping primary-chrom hits become inter-chromosomal translocation supplementaries!
                    let mut placed: Vec<(usize, usize)> = vec![(primary.q_start, primary.q_end)];
                    for s in &win_res.supplementaries {
                        placed.push((s.q_start, s.q_end));
                    }
                    let mut cross_supps: Vec<(usize, Alignment)> = Vec::new();
                    let mut cross_secs: Vec<(usize, Alignment)> = Vec::new();
                    let mut second_overlap_score = i64::MIN;
                    let mut n_cross_close = 0usize;

                    for (ci, mut other_res) in shard_hits {
                        let other_is_decoy = is_decoy_chrom(&wgs.chrom_names[ci]);
                        if let Some(other_aln) = other_res.primary.take() {
                            let olen = other_aln.q_end.saturating_sub(other_aln.q_start);
                            let mut ov = 0usize;
                            for &p in &placed {
                                ov += interval_overlap((other_aln.q_start, other_aln.q_end), p);
                            }
                            if !other_is_decoy
                                && align_opts.emit_supplementary
                                && olen >= 350
                                && other_aln.aln_score >= 120
                                && ov * 5 <= olen
                                && win_res.supplementaries.len() + cross_supps.len() < 3
                            {
                                placed.push((other_aln.q_start, other_aln.q_end));
                                cross_supps.push((ci, other_aln));
                            } else {
                                second_overlap_score = second_overlap_score.max(other_aln.hap_score);
                                if (primary.hap_score - other_aln.hap_score).max(0) * 20
                                    <= primary.hap_score.max(1)
                                {
                                    n_cross_close += 1;
                                }
                                if !other_is_decoy
                                    && align_opts.max_secondary > 0
                                    && other_aln.hap_score >= (primary.hap_score * 80) / 100
                                    && win_res.secondaries.len() + cross_secs.len()
                                        < align_opts.max_secondary
                                {
                                    cross_secs.push((ci, other_aln));
                                }
                            }
                        }
                    }

                    if second_overlap_score > i64::MIN {
                        let cross_mq = calibrate_paralog_mapq(
                            primary.hap_score,
                            second_overlap_score,
                            n_cross_close.max(1),
                        );
                        primary.mapq = primary.mapq.min(cross_mq);
                    }

                    let total_supps = (win_res.supplementaries.len() + cross_supps.len()) as u64;

                    let prim_e = EmittedAln::from_graph(
                        &primary,
                        &wgs.shards[win_ci].graph,
                        Some(wgs.chrom_names[win_ci].as_str()),
                    );
                    let mut supps: Vec<EmittedAln<'_>> =
                        Vec::with_capacity(win_res.supplementaries.len() + cross_supps.len());
                    for a in &win_res.supplementaries {
                        supps.push(EmittedAln::from_graph(
                            a,
                            &wgs.shards[win_ci].graph,
                            Some(wgs.chrom_names[win_ci].as_str()),
                        ));
                    }
                    for (ci, a) in &cross_supps {
                        supps.push(EmittedAln::from_graph(
                            a,
                            &wgs.shards[*ci].graph,
                            Some(wgs.chrom_names[*ci].as_str()),
                        ));
                    }
                    let mut secs: Vec<EmittedAln<'_>> =
                        Vec::with_capacity(win_res.secondaries.len() + cross_secs.len());
                    for a in &win_res.secondaries {
                        secs.push(EmittedAln::from_graph(
                            a,
                            &wgs.shards[win_ci].graph,
                            Some(wgs.chrom_names[win_ci].as_str()),
                        ));
                    }
                    for (ci, a) in &cross_secs {
                        secs.push(EmittedAln::from_graph(
                            a,
                            &wgs.shards[*ci].graph,
                            Some(wgs.chrom_names[*ci].as_str()),
                        ));
                    }

                    emit_read_records(
                        &prim_e,
                        &supps,
                        &secs,
                        &rec.seq,
                        &rec.qual,
                        emit_sam,
                        sam_opts,
                        &mut line,
                    );
                    (
                        line,
                        ReadStat {
                            bases: rec.seq.len() as u64,
                            mapped: 1,
                            supps: total_supps,
                            multi_routed: is_multi,
                            zero_vote: is_zero_vote,
                            decoy_absorbed: 0,
                            unmapped_no_hit: 0,
                            ext_attempts: ea_d,
                            ext_failed: ef_d,
                            mapq_reversed: mq_rev,
                            route_ns: r_ns,
                            seed_ns: s_ns_sum,
                            chain_ns: c_ns_sum,
                            ext_ns: e_ns_sum,
                        },
                    )
                },
            )
            .collect();

        let mut lines = Vec::with_capacity(batch_out.len());
        for (line, st) in batch_out {
            total_reads += 1;
            total_bases += st.bases;
            mapped_reads += st.mapped;
            supp_count += st.supps;
            multi_routed += st.multi_routed;
            zero_vote_reads += st.zero_vote;
            decoy_absorbed += st.decoy_absorbed;
            unmapped_no_hit += st.unmapped_no_hit;
            ext_attempts += st.ext_attempts;
            ext_failed += st.ext_failed;
            mapq_reversals += st.mapq_reversed;
            route_ns += st.route_ns;
            seed_ns += st.seed_ns;
            chain_ns += st.chain_ns;
            ext_ns += st.ext_ns;
            lines.push(line);
        }
        if tx_out.send(lines).is_err() {
            break;
        }
    }
    drop(tx_out);
    let _ = reader_handle.join();
    writer_handle
        .join()
        .map_err(|_| io::Error::new(io::ErrorKind::Other, "stdout writer thread panicked"))??;

    let wall_s = t_map.elapsed().as_secs_f64();
    let n_mbp = total_bases as f64 / 1e6;
    eprintln!(
        "[tagalign align-wgs] Mapped {}/{} reads ({:.2} Mbp, {} supp, multi_chr_disambig={}, decoy_absorbed={}, unmapped_no_hit={}, zero_vote={}, ext_failed={}/{}, mapq_rev={}) in {:.3}s ({:.2} Mbp/s wall) | stage sum: route={:.3}s seed={:.3}s chain={:.3}s extend={:.3}s",
        mapped_reads,
        total_reads,
        n_mbp,
        supp_count,
        multi_routed,
        decoy_absorbed,
        unmapped_no_hit,
        zero_vote_reads,
        ext_failed,
        ext_attempts,
        mapq_reversals,
        wall_s,
        n_mbp / wall_s.max(1e-6),
        route_ns as f64 / 1e9,
        seed_ns as f64 / 1e9,
        chain_ns as f64 / 1e9,
        ext_ns as f64 / 1e9,
    );

    Ok(())
}
