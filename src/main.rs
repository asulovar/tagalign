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
    format_paf, format_sam, format_sam_header, format_sam_header_multi, ExtendScratch,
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
        "tagalign v{} — Graphless Compressed Pangenome Aligner\n\
         \n\
         Usage:\n\
           tagalign index     --gfa <in.gfa> --out <out.tidx> [--ref-prefix GRCh38] [--max-haps N] [--pfp|--sais]\n\
           tagalign align     --index <in.tidx> --reads <in.fastq> [-t <threads>] [--stride 300] [--format paf|sam] [--ref-name NAME]\n\
           tagalign upgrade   --in <old.tidx> --out <new_v4.tidx>\n\
           tagalign build-wgs --manifest <chroms.tsv> --out <genome.wgs> [--window 61]\n\
           tagalign align-wgs --wgs <genome.wgs> --reads <in.fastq> [-t <threads>] [--stride 300] [--format paf|sam]\n",
        env!("CARGO_PKG_VERSION")
    );
}

fn main() -> io::Result<()> {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        print_usage();
        std::process::exit(1);
    }

    match args[1].as_str() {
        "index" => cmd_index(&args[2..]),
        "align" => cmd_align(&args[2..]),
        "upgrade" => cmd_upgrade(&args[2..]),
        "build-wgs" => cmd_build_wgs(&args[2..]),
        "align-wgs" => cmd_align_wgs(&args[2..]),
        _ => {
            print_usage();
            std::process::exit(1);
        }
    }
}

fn cmd_upgrade(args: &[String]) -> io::Result<()> {
    let mut in_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--in" | "-i" => {
                i += 1;
                in_path = Some(PathBuf::from(&args[i]));
            }
            "--out" | "-o" => {
                i += 1;
                out_path = Some(PathBuf::from(&args[i]));
            }
            other => {
                eprintln!("Unknown argument: {}", other);
                std::process::exit(1);
            }
        }
        i += 1;
    }
    let in_path = in_path.expect("--in is required");
    let out_path = out_path.expect("--out is required");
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
        "[tagalign upgrade] Saved zero-copy TAGIDX04 {} in {:.2}s",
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

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--gfa" | "-g" => {
                i += 1;
                gfa_path = Some(PathBuf::from(&args[i]));
            }
            "--out" | "-o" => {
                i += 1;
                out_path = Some(PathBuf::from(&args[i]));
            }
            "--ref-prefix" => {
                i += 1;
                ref_prefix = args[i].clone();
            }
            "--max-haps" => {
                i += 1;
                max_haps = Some(args[i].parse().expect("valid --max-haps integer"));
            }
            "--pfp" => {
                force_mode = Some("pfp");
            }
            "--sais" => {
                force_mode = Some("sais");
            }
            other => {
                eprintln!("Unknown argument: {}", other);
                std::process::exit(1);
            }
        }
        i += 1;
    }

    let gfa_path = gfa_path.expect("--gfa is required");
    let out_path = out_path.expect("--out is required");

    let t0 = Instant::now();
    let graph = PangenomeGraph::from_gfa(&gfa_path, &ref_prefix, max_haps)?;
    eprintln!(
        "[tagalign index] Parsed GFA ({} nodes, {} logical haps, ref={} {} bp) in {:.2}s",
        graph.nodes.len(),
        graph.hap_names.len(),
        graph.ref_name,
        graph.ref_len,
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

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--index" | "-i" => {
                i += 1;
                idx_path = Some(PathBuf::from(&args[i]));
            }
            "--reads" | "-r" => {
                i += 1;
                reads_path = Some(PathBuf::from(&args[i]));
            }
            "-t" | "--threads" => {
                i += 1;
                threads = args[i].parse().expect("valid thread count");
            }
            "--stride" => {
                i += 1;
                stride = args[i].parse().expect("valid stride");
            }
            "--format" | "-f" => {
                i += 1;
                out_fmt = args[i].to_ascii_lowercase();
            }
            "--ref-name" => {
                i += 1;
                ref_name_override = Some(args[i].clone());
            }
            other => {
                eprintln!("Unknown argument: {}", other);
                std::process::exit(1);
            }
        }
        i += 1;
    }

    let idx_path = idx_path.expect("--index is required");
    let reads_path = reads_path.expect("--reads is required");
    let emit_sam = out_fmt == "sam";

    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()
        .expect("build rayon threadpool");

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
                || (SeedScratch::new(), ExtendScratch::new()),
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
            "--manifest" | "-m" => {
                i += 1;
                manifest_path = Some(PathBuf::from(&args[i]));
            }
            "--out" | "-o" => {
                i += 1;
                out_path = Some(PathBuf::from(&args[i]));
            }
            "--window" | "-w" => {
                i += 1;
                window_w = args[i].parse().expect("valid --window integer");
            }
            other => {
                eprintln!("Unknown argument: {}", other);
                std::process::exit(1);
            }
        }
        i += 1;
    }

    let manifest_path = manifest_path.expect("--manifest is required");
    let out_path = out_path.expect("--out is required");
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

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--wgs" | "-w" => {
                i += 1;
                wgs_path = Some(PathBuf::from(&args[i]));
            }
            "--reads" | "-r" => {
                i += 1;
                reads_path = Some(PathBuf::from(&args[i]));
            }
            "-t" | "--threads" => {
                i += 1;
                threads = args[i].parse().expect("valid thread count");
            }
            "--stride" => {
                i += 1;
                stride = args[i].parse().expect("valid stride");
            }
            "--format" | "-f" => {
                i += 1;
                out_fmt = args[i].to_ascii_lowercase();
            }
            other => {
                eprintln!("Unknown argument: {}", other);
                std::process::exit(1);
            }
        }
        i += 1;
    }

    let wgs_path = wgs_path.expect("--wgs is required");
    let reads_path = reads_path.expect("--reads is required");
    let emit_sam = out_fmt == "sam";

    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()
        .expect("build rayon threadpool");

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
                || (SeedScratch::new(), ExtendScratch::new()),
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
