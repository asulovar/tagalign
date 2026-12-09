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
    format_paf, format_sam, format_sam_header, format_sam_header_multi, format_sam_unmapped,
    ExtendScratch,
};
use crate::gfa::PangenomeGraph;
use crate::index::TagIndex;
use crate::seed::{SeedParams, SeedScratch};
use crate::wgs::{align_read_on_shard, WgsIndex};
use rayon::prelude::*;
use std::env;
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

fn print_usage() {
    eprintln!(
        "tagalign v{} — Graphless Compressed Pangenome HiFi Aligner\n\
         \n\
         Usage:\n\
           tagalign index     --gfa <in.gfa> --out <out.tidx> [--ref-prefix GRCh38] [--max-haps N] [--pfp|--sais] [--no-canonicalize]\n\
           tagalign align     --index <in.tidx> --reads <in.fastq[.gz]> [-t <threads>] [--stride 300] [--format paf|sam] [--ref-name NAME] [--single-piece-gap] [--no-polish]\n\
           tagalign upgrade   --in <old.tidx> --out <new_v5.tidx>\n\
           tagalign build-wgs --manifest <chroms.tsv> --out <genome.wgs> [--window 61]\n\
           tagalign align-wgs --wgs <genome.wgs> --reads <in.fastq[.gz]> [-t <threads>] [--stride 300] [--format paf|sam] [--single-piece-gap] [--no-polish]\n\
         \n\
         Options:\n\
           -h, --help         Show this help message and exit\n\
           -V, --version      Show version and exit",
        env!("CARGO_PKG_VERSION")
    );
}

fn cli_err(msg: &str) -> ! {
    eprintln!("tagalign: error: {}", msg);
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

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_usage();
        std::process::exit(2);
    }

    let res = match args[1].as_str() {
        "-h" | "--help" | "help" => {
            print_usage();
            std::process::exit(0);
        }
        "-V" | "--version" => {
            println!("tagalign {}", env!("CARGO_PKG_VERSION"));
            std::process::exit(0);
        }
        "index" => cmd_index(&args[2..]),
        "align" => cmd_align(&args[2..]),
        "upgrade" => cmd_upgrade(&args[2..]),
        "build-wgs" => cmd_build_wgs(&args[2..]),
        "align-wgs" => cmd_align_wgs(&args[2..]),
        other => {
            eprintln!("tagalign: error: unknown subcommand '{}'\n", other);
            print_usage();
            std::process::exit(2);
        }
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
            "-h" | "--help" => {
                print_usage();
                std::process::exit(0);
            }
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

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_usage();
                std::process::exit(0);
            }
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
        "[tagalign index] Parsed GFA ({} nodes, {} logical haps, ref={} {} bp, canonicalize={}) in {:.2}s",
        graph.nodes.len(),
        graph.hap_names.len(),
        graph.ref_name,
        graph.ref_len,
        canonicalize,
        t0.elapsed().as_secs_f64()
    );

    let idx = match force_mode {
        Some("pfp") => TagIndex::build_pfp(graph),
        Some("sais") => TagIndex::build_sais(graph),
        _ => TagIndex::build(graph),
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

fn cmd_align(args: &[String]) -> io::Result<()> {
    let mut idx_path: Option<PathBuf> = None;
    let mut reads_path: Option<PathBuf> = None;
    let mut threads: usize = 2;
    let mut stride: usize = 300;
    let mut out_fmt = String::from("paf");
    let mut ref_name_override: Option<String> = None;
    let mut two_piece = true;
    let mut polish = true;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_usage();
                std::process::exit(0);
            }
            "--index" | "-i" => {
                let v = next_arg(args, &mut i, "--index");
                idx_path = Some(PathBuf::from(v));
            }
            "--reads" | "-r" => {
                let v = next_arg(args, &mut i, "--reads");
                reads_path = Some(PathBuf::from(v));
            }
            "-t" | "--threads" => {
                let v = next_arg(args, &mut i, "--threads");
                threads = parse_usize_arg(v, "--threads").max(1);
            }
            "--stride" => {
                let v = next_arg(args, &mut i, "--stride");
                stride = parse_usize_arg(v, "--stride").max(1);
            }
            "--format" | "-f" => {
                out_fmt = next_arg(args, &mut i, "--format").to_ascii_lowercase();
            }
            "--ref-name" => {
                ref_name_override = Some(next_arg(args, &mut i, "--ref-name").to_string());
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
        other => cli_err(&format!("unsupported --format '{}' (expected 'sam' or 'paf')", other)),
    };

    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()
        .map_err(|e| io::Error::new(io::ErrorKind::Other, format!("thread pool error: {}", e)))?;

    let t_load = Instant::now();
    let idx = TagIndex::load(&idx_path)?;
    eprintln!(
        "[tagalign align] Loaded mmap index ({} Sampled Move-TAG rows, k={}, {} haps) in {:.4}s",
        idx.rows.len(),
        idx.kmer_k,
        idx.graph.hap_names.len(),
        t_load.elapsed().as_secs_f64()
    );

    let seed_params = SeedParams {
        stride,
        ..Default::default()
    };

    let t_map = Instant::now();
    let mut reader = FastqReader::open(&reads_path)?;
    let stdout = io::stdout();
    let mut out_w = BufWriter::with_capacity(4 << 20, stdout.lock());

    let hdr_ref_name = ref_name_override.as_deref().unwrap_or(&idx.graph.ref_name);
    if emit_sam {
        let hdr = format_sam_header(hdr_ref_name, idx.graph.ref_len);
        out_w.write_all(hdr.as_bytes())?;
    }

    let total_reads = AtomicU64::new(0);
    let total_bases = AtomicU64::new(0);
    let mapped_reads = AtomicU64::new(0);
    let seed_ns = AtomicU64::new(0);
    let chain_ns = AtomicU64::new(0);
    let ext_ns = AtomicU64::new(0);
    let t_ovr = ref_name_override.as_deref();

    loop {
        let batch = reader.next_batch(512)?;
        if batch.is_empty() {
            break;
        }

        let outputs: Vec<String> = batch
            .par_iter()
            .map_init(
                || {
                    let mut es = ExtendScratch::new();
                    es.dp.two_piece = two_piece;
                    es.polish = polish;
                    (SeedScratch::new(), es)
                },
                |(s_scratch, e_scratch), rec| {
                    total_reads.fetch_add(1, Ordering::Relaxed);
                    total_bases.fetch_add(rec.seq.len() as u64, Ordering::Relaxed);
                    let (winning_aln, s_ns, c_ns, e_ns) =
                        align_read_on_shard(&idx, rec, &seed_params, s_scratch, e_scratch);
                    seed_ns.fetch_add(s_ns, Ordering::Relaxed);
                    chain_ns.fetch_add(c_ns, Ordering::Relaxed);
                    ext_ns.fetch_add(e_ns, Ordering::Relaxed);

                    let mut line = String::new();
                    if let Some(aln) = winning_aln {
                        mapped_reads.fetch_add(1, Ordering::Relaxed);
                        let hname = &idx.graph.hap_names[aln.hap_id as usize];
                        if emit_sam {
                            format_sam(&aln, hname, t_ovr, &rec.seq, &rec.qual, &mut line);
                        } else {
                            format_paf(&aln, hname, t_ovr, &mut line);
                        }
                    } else if emit_sam {
                        format_sam_unmapped(&rec.name, &rec.seq, &rec.qual, &mut line);
                    }
                    line
                },
            )
            .collect();

        for s in outputs {
            if !s.is_empty() {
                out_w.write_all(s.as_bytes())?;
            }
        }
    }
    out_w.flush()?;

    let wall_s = t_map.elapsed().as_secs_f64();
    let n_reads = total_reads.load(Ordering::Relaxed);
    let n_mapped = mapped_reads.load(Ordering::Relaxed);
    let n_mbp = total_bases.load(Ordering::Relaxed) as f64 / 1e6;
    eprintln!(
        "[tagalign align] Mapped {}/{} reads ({:.2} Mbp) in {:.3}s ({:.2} Mbp/s wall) | stage CPU: seed={:.3}s chain={:.3}s extend={:.3}s",
        n_mapped,
        n_reads,
        n_mbp,
        wall_s,
        n_mbp / wall_s.max(1e-6),
        seed_ns.load(Ordering::Relaxed) as f64 / 1e9,
        chain_ns.load(Ordering::Relaxed) as f64 / 1e9,
        ext_ns.load(Ordering::Relaxed) as f64 / 1e9,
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
            "-h" | "--help" => {
                print_usage();
                std::process::exit(0);
            }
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

    let manifest_path = manifest_path.unwrap_or_else(|| cli_err("--manifest is required for build-wgs"));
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

fn cmd_align_wgs(args: &[String]) -> io::Result<()> {
    let mut wgs_path: Option<PathBuf> = None;
    let mut reads_path: Option<PathBuf> = None;
    let mut threads: usize = 2;
    let mut stride: usize = 300;
    let mut out_fmt = String::from("paf");
    let mut two_piece = true;
    let mut polish = true;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => {
                print_usage();
                std::process::exit(0);
            }
            "--wgs" | "-w" => {
                let v = next_arg(args, &mut i, "--wgs");
                wgs_path = Some(PathBuf::from(v));
            }
            "--reads" | "-r" => {
                let v = next_arg(args, &mut i, "--reads");
                reads_path = Some(PathBuf::from(v));
            }
            "-t" | "--threads" => {
                let v = next_arg(args, &mut i, "--threads");
                threads = parse_usize_arg(v, "--threads").max(1);
            }
            "--stride" => {
                let v = next_arg(args, &mut i, "--stride");
                stride = parse_usize_arg(v, "--stride").max(1);
            }
            "--format" | "-f" => {
                out_fmt = next_arg(args, &mut i, "--format").to_ascii_lowercase();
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
        other => cli_err(&format!("unsupported --format '{}' (expected 'sam' or 'paf')", other)),
    };

    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()
        .map_err(|e| io::Error::new(io::ErrorKind::Other, format!("thread pool error: {}", e)))?;

    let t_load = Instant::now();
    let wgs = WgsIndex::load(&wgs_path)?;
    let total_rows: usize = wgs.shards.iter().map(|s| s.rows.len()).sum();
    let total_ref_mb: f64 = wgs.shards.iter().map(|s| s.graph.ref_len as f64).sum::<f64>() / 1e6;
    eprintln!(
        "[tagalign align-wgs] Loaded {} zero-copy mmap chrom shards ({:.2} Mb ref, {} Move-TAG rows, router w={}) in {:.4}s",
        wgs.shards.len(),
        total_ref_mb,
        total_rows,
        wgs.router.window_w,
        t_load.elapsed().as_secs_f64()
    );

    let seed_params = SeedParams {
        stride,
        ..Default::default()
    };

    let t_map = Instant::now();
    let mut reader = FastqReader::open(&reads_path)?;
    let stdout = io::stdout();
    let mut out_w = BufWriter::with_capacity(4 << 20, stdout.lock());

    if emit_sam {
        let contigs: Vec<(&str, u32)> = wgs
            .chrom_names
            .iter()
            .zip(wgs.shards.iter())
            .map(|(n, s)| (n.as_str(), s.graph.ref_len))
            .collect();
        let hdr = format_sam_header_multi(&contigs);
        out_w.write_all(hdr.as_bytes())?;
    }

    let total_reads = AtomicU64::new(0);
    let total_bases = AtomicU64::new(0);
    let mapped_reads = AtomicU64::new(0);
    let multi_routed = AtomicU64::new(0);
    let route_ns = AtomicU64::new(0);
    let seed_ns = AtomicU64::new(0);
    let chain_ns = AtomicU64::new(0);
    let ext_ns = AtomicU64::new(0);

    loop {
        let batch = reader.next_batch(512)?;
        if batch.is_empty() {
            break;
        }

        let outputs: Vec<String> = batch
            .par_iter()
            .map_init(
                || {
                    let mut es = ExtendScratch::new();
                    es.dp.two_piece = two_piece;
                    es.polish = polish;
                    (SeedScratch::new(), es)
                },
                |(s_scratch, e_scratch), rec| {
                    total_reads.fetch_add(1, Ordering::Relaxed);
                    total_bases.fetch_add(rec.seq.len() as u64, Ordering::Relaxed);

                    let tr0 = Instant::now();
                    let (cand_chroms, n_cands) = wgs.router.route_read(&rec.seq);
                    route_ns.fetch_add(tr0.elapsed().as_nanos() as u64, Ordering::Relaxed);
                    if n_cands > 1 {
                        multi_routed.fetch_add(1, Ordering::Relaxed);
                    }

                    let mut best_res: Option<(usize, crate::extend::Alignment)> = None;
                    let mut second_hap_score = i64::MIN;

                    for &ci in &cand_chroms[..n_cands] {
                        let (aln_opt, s_ns, c_ns, e_ns) = align_read_on_shard(
                            &wgs.shards[ci],
                            rec,
                            &seed_params,
                            s_scratch,
                            e_scratch,
                        );
                        seed_ns.fetch_add(s_ns, Ordering::Relaxed);
                        chain_ns.fetch_add(c_ns, Ordering::Relaxed);
                        ext_ns.fetch_add(e_ns, Ordering::Relaxed);

                        if let Some(aln) = aln_opt {
                            match &best_res {
                                None => best_res = Some((ci, aln)),
                                Some((_, prev)) => {
                                    if aln.hap_score > prev.hap_score {
                                        second_hap_score = second_hap_score.max(prev.hap_score);
                                        best_res = Some((ci, aln));
                                    } else {
                                        second_hap_score = second_hap_score.max(aln.hap_score);
                                    }
                                }
                            }
                        }
                    }

                    let mut line = String::new();
                    if let Some((win_ci, mut aln)) = best_res {
                        // Cross-chromosome paralog MAPQ calibration when >=2 chroms aligned
                        if second_hap_score > i64::MIN {
                            let diff = (aln.hap_score - second_hap_score).max(0);
                            let cross_mq = if diff >= 300 {
                                60u8
                            } else if diff == 0 {
                                0u8
                            } else {
                                ((diff * 55) / 300).clamp(1, 55) as u8
                            };
                            aln.mapq = aln.mapq.min(cross_mq);
                        }
                        mapped_reads.fetch_add(1, Ordering::Relaxed);
                        let cname = wgs.chrom_names[win_ci].as_str();
                        let hname = &wgs.shards[win_ci].graph.hap_names[aln.hap_id as usize];
                        if emit_sam {
                            format_sam(&aln, hname, Some(cname), &rec.seq, &rec.qual, &mut line);
                        } else {
                            format_paf(&aln, hname, Some(cname), &mut line);
                        }
                    } else if emit_sam {
                        format_sam_unmapped(&rec.name, &rec.seq, &rec.qual, &mut line);
                    }
                    line
                },
            )
            .collect();

        for s in outputs {
            if !s.is_empty() {
                out_w.write_all(s.as_bytes())?;
            }
        }
    }
    out_w.flush()?;

    let wall_s = t_map.elapsed().as_secs_f64();
    let n_reads = total_reads.load(Ordering::Relaxed);
    let n_mapped = mapped_reads.load(Ordering::Relaxed);
    let n_mbp = total_bases.load(Ordering::Relaxed) as f64 / 1e6;
    eprintln!(
        "[tagalign align-wgs] Mapped {}/{} reads ({:.2} Mbp, multi_chr_disambig={}) in {:.3}s ({:.2} Mbp/s wall) | stage CPU: route={:.3}s seed={:.3}s chain={:.3}s extend={:.3}s",
        n_mapped,
        n_reads,
        n_mbp,
        multi_routed.load(Ordering::Relaxed),
        wall_s,
        n_mbp / wall_s.max(1e-6),
        route_ns.load(Ordering::Relaxed) as f64 / 1e9,
        seed_ns.load(Ordering::Relaxed) as f64 / 1e9,
        chain_ns.load(Ordering::Relaxed) as f64 / 1e9,
        ext_ns.load(Ordering::Relaxed) as f64 / 1e9,
    );

    Ok(())
}
