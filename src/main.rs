mod assemble;
mod bam;
mod bam_out;
mod bgzf;
mod call;
mod chain;
mod dna;
mod download;
mod extend;
mod finish;
mod gfa;
mod gpu;
mod index;
mod pfp;
mod phase;
mod remote;
mod run;
mod sais;
mod seed;
mod wgs;

use crate::call::{CallKind, Device, Sex};
use crate::dna::FastqReader;
use crate::extend::{
    format_paf_ext, format_sa_entry, format_sam_ext, format_sam_header_with_rg,
    format_sam_unmapped_rg, Alignment, SamFormatOpts, ScoreParams,
};
use crate::finish::{finish_batch, ExtendOpts, FinishTimes};
use crate::gfa::PangenomeGraph;
use crate::index::{TagIndex, TAG_SAMPLE_RATE};
use crate::seed::{Preset, SeedParams, SeedScratch};
use crate::wgs::{
    align_read_on_shard, calibrate_paralog_mapq, interval_overlap, seed_and_chain_chunk_gpu,
    seed_and_chain_on_shard, AlignOpts, PreparedShardAlign, ShardAlignResult, WgsIndex,
};
use rayon::prelude::*;
use std::env;
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{mpsc, Arc, Mutex};
use std::thread;
use std::time::Instant;

const PIPELINE_BATCH_SIZE: usize = 2048;
const PIPELINE_GPU_BATCH_SIZE: usize = 16384;
const PIPELINE_CHROM_SUPER_BATCH: usize = 65_536;
const PIPELINE_QUEUE_DEPTH: usize = 4;
/// Chunks of reads extended and formatted at the same time with `--gpu`. While one lane waits
/// for the GPU, the others pack the next launch or write SAM text.
const PIPELINE_GPU_LANES: usize = 3;

#[derive(Default)]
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

fn spawn_fastq_reader_bounded(
    mut reader: FastqReader,
    batch_size: usize,
    queue_depth: usize,
) -> (
    mpsc::Receiver<io::Result<Vec<crate::dna::FastqRecord>>>,
    thread::JoinHandle<()>,
) {
    let (tx, rx) = mpsc::sync_channel(queue_depth.max(1));
    let handle = thread::spawn(move || loop {
        match reader.next_batch(batch_size) {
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

fn spawn_fastq_reader(
    reader: FastqReader,
    batch_size: usize,
) -> (
    mpsc::Receiver<io::Result<Vec<crate::dna::FastqRecord>>>,
    thread::JoinHandle<()>,
) {
    spawn_fastq_reader_bounded(reader, batch_size, PIPELINE_QUEUE_DEPTH)
}

/// Where `align` writes its records.
enum AlignOut {
    Stdout,
    Text(PathBuf),
    /// A sorted BAM file with its index.
    Bam(PathBuf),
}

/// What `align` writes and where, from `--format` and `--out`: `(SAM records, destination)`.
fn align_output(format: Option<&str>, out: Option<PathBuf>) -> (bool, AlignOut) {
    let by_name = out.as_deref().and_then(|p| p.extension()?.to_str()).map(str::to_ascii_lowercase);
    let format = match (format, &out, by_name.as_deref()) {
        (Some(f), _, _) => f,
        (None, None, _) => "paf",
        (None, Some(_), Some(f @ ("bam" | "sam" | "paf"))) => f,
        (None, Some(p), _) => cli_err(&format!(
            "cannot tell the format of '{}' from its name: end it in .bam, .sam or .paf, or give --format",
            p.display()
        )),
    };
    match (format, out) {
        ("bam", Some(p)) => (true, AlignOut::Bam(p)),
        ("bam", None) => cli_err("--format bam needs --out <file.bam>"),
        ("sam", out) => (true, out.map_or(AlignOut::Stdout, AlignOut::Text)),
        ("paf", out) => (false, out.map_or(AlignOut::Stdout, AlignOut::Text)),
        (other, _) => cli_err(&format!(
            "unsupported --format '{}' (expected 'paf', 'sam' or 'bam')",
            other
        )),
    }
}

/// The read group line: `--rg` as given, or one made from `--sample`.
fn read_group_arg(rg: Option<String>, sample: Option<&str>, preset: Preset) -> Option<String> {
    let Some(sample) = sample else {
        return rg;
    };
    if rg.is_some() {
        cli_err("give --sample or -R/--rg, not both");
    }
    if sample.is_empty() || sample.contains(|c: char| c.is_whitespace() || c.is_control()) {
        cli_err(&format!("invalid --sample '{}': a name without spaces is needed", sample));
    }
    let platform = if preset == Preset::Hifi { "PACBIO" } else { "ONT" };
    Some(format!("@RG\\tID:{sample}\\tSM:{sample}\\tPL:{platform}"))
}

/// Reads counted by `align`.
#[derive(Clone, Copy)]
struct AlignSummary {
    reads: u64,
    mapped: u64,
    bases: u64,
}

/// Start the thread that writes the records. A BAM file is completed only if `all_sent` is set
/// when the channel closes, so that a failed run does not leave a file that looks whole.
fn spawn_writer(
    header: Option<String>,
    out: AlignOut,
    all_sent: Arc<AtomicBool>,
) -> (
    mpsc::SyncSender<Vec<String>>,
    thread::JoinHandle<io::Result<()>>,
) {
    let (tx, rx) = mpsc::sync_channel::<Vec<String>>(PIPELINE_QUEUE_DEPTH);
    let handle = thread::spawn(move || -> io::Result<()> {
        let sink: Box<dyn Write> = match out {
            AlignOut::Bam(path) => {
                let mut bam = bam_out::BamSorter::create(&path, &header.unwrap_or_default())?;
                for batch in rx {
                    bam.push(&batch)?;
                }
                if !all_sent.load(Ordering::SeqCst) {
                    return Err(io::Error::other("alignment stopped early"));
                }
                let t = Instant::now();
                let n = bam.finish()?;
                eprintln!(
                    "[tagalign align] Wrote {} sorted records to {} and its index in {:.1}s",
                    n,
                    path.display(),
                    t.elapsed().as_secs_f64()
                );
                return Ok(());
            }
            AlignOut::Text(path) => Box::new(std::fs::File::create(&path).map_err(|e| {
                io::Error::new(e.kind(), format!("cannot write '{}': {}", path.display(), e))
            })?),
            AlignOut::Stdout => Box::new(io::stdout().lock()),
        };
        let mut out_w = BufWriter::with_capacity(16 << 20, sink);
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

Core Commands:
  run         Reads to a sorted BAM and a VCF in one step: align, then call
  download    Fetch a ready-made index with its reference genome, to use by name
  align       Align HiFi or ONT reads to a pangenome index (.tidx or whole-genome .wgs; CPU or --gpu)
  call        Call SNPs, indels, tandem repeats & structural variants from a sorted BAM
  phase       Phase the calls of a VCF with the parents' VCFs, the reads, or both
  index       Build a single-chromosome Move-TAG index (.tidx) from a pangenome GFA
  build-wgs   Combine per-chromosome .tidx indexes into a zero-copy whole-genome index (.wgs)
  assemble    Build personalized diploid phased assemblies (hap1.fa / hap2.fa) from pangenome alignments
  diff-asm    Emit unified phased pan-variant VCFs directly from polished diploid assemblies (hap1/2.fa)
  pileup      Extract 56-channel phased & pangenome-tagged 1D pileup tensors for TagPolisher1D
  pileup2d    Extract targeted 12-channel 2D read-stack tensors at hard sites for TagPolisher2D

Utility & Compatibility:
  align-wgs   Alias for 'align' (kept for existing scripts; 'align' auto-detects .tidx and .wgs)
  upgrade     Rewrite an older .tidx into the current on-disk format
  selftest    Verify this installation on a built-in miniature pangenome

Quick start (CPU or NVIDIA CUDA GPU):
  # Reads to variants against 458 haplotypes (add --gpu on CUDA builds)
  tagalign download grch38
  tagalign run --reads reads.fastq.gz -x hifi --index grch38 --out sample

  # The same in two steps
  tagalign align --index grch38 --reads reads.fastq.gz -x hifi --sample NA12345 -o sample.bam
  tagalign call --bam sample.bam --ref grch38 -x hifi -o sample.vcf.gz

Presets (-x / --preset):
  hifi        PacBio HiFi / CCS reads (stride 300, affine +2/-8, O1=12,E1=4,O2=52,E2=2)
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
\x20 -o, --out <FILE>      Output file [standard output]. A name ending in .bam gives a
                        sorted BAM file with its index (.bai); .sam and .paf give text.
                        Sorting needs about as much free space again beside the file
  -x, --preset <P>      Read type: hifi, ont or ont-duplex [hifi]
  -t, --threads <N>     Worker threads [all available cores]
  -f, --format <F>      Output format: paf, sam or bam [from the name of --out; else paf]
      --sample <NAME>   Sample name: adds a read group with this name
      --ref <FILE>      Reference genome FASTA: stop before aligning if it is not the one
                        the index was built from
      --MD              Add the MD tag to SAM records
  -R, --rg <LINE>       SAM read group, e.g. '@RG\\tID:run1\\tSM:HG002'
  -y, --copy-comment    Copy FASTQ header comments to the output records
      --cigar-m         Write M in CIGAR strings instead of = and X
      --secondary <N>   Emit up to N secondary alignments (FLAG 256) [0]
      --no-supplementary
                        Do not emit split-read supplementary records (FLAG 2048)
      --stride <N>      Distance in bases between seed probes on a read.
                        Overrides the preset; smaller is more sensitive and slower
      --gpu             Offload Move-TAG seeding (HBM3) and 2-piece Gotoh DP to NVIDIA CUDA GPU
                        (requires --features cuda build; exact CPU fallback otherwise)";

const ALIGN_ADVANCED_OPTS: &str = "\
Advanced:
      --single-piece-gap  Use a one-piece affine gap model instead of two-piece
      --no-polish         Skip the alignment polishing step
      --no-gpu-seed       Keep Move-TAG seeding on CPU when --gpu is enabled (A/B benchmark)
      --no-chrom-grouped  Disable two-pass chromosome-grouped hot-shard WGS scheduling
      --super-batch <N>   Reads per chromosome-grouped WGS super-batch [65536]
      --gpu-lanes <N>     Read chunks extended and formatted at once with --gpu [3]";

fn usage_text() -> String {
    format!(
        "tagalign v{} — Graphless Pangenome Long-Read Aligner & Variant Caller (CPU & CUDA GPU)\n\n{}",
        env!("TAGALIGN_VERSION"),
        USAGE_BODY
    )
}

/// Help text for one subcommand, or `None` if the name is not a subcommand.
fn command_help(cmd: &str) -> Option<String> {
    match cmd {
        "index" => Some(HELP_INDEX.to_string()),
        "run" => Some(run::HELP.to_string()),
        "download" => Some(download::HELP.to_string()),
        "align" => Some(format!(
            "Align reads to a .tidx or whole-genome .wgs index.\n\
             \n\
             Usage:\n  tagalign align --index <in.tidx|genome.wgs> --reads <reads|-> [options]\n\
             \n\
             Required:\n\
             \x20 -i, --index <FILE>    Index from 'tagalign index' (.tidx) or 'tagalign build-wgs'\n\
             \x20                       (.wgs), or the name of a downloaded one (grch38, chm13)\n\
             \x20 -r, --reads <FILE>    FASTQ, FASTA or BAM, optionally gzipped; '-' reads\n\
             \x20                       standard input. The format is detected from the content.\n\
             \x20                       Also streams from https://, s3:// and gs:// addresses of\n\
             \x20                       public files, and from run accessions (SRR, ERR, DRR)\n\
             \n\
             Options:\n{}\n\
             \x20     --ref-name <NAME> Reference name to write instead of the indexed path name\n\
             \x20                       (.tidx indexes only)\n\
             \x20 -h, --help            Show this help and exit\n\
             \n{}\n\
             \n\
             Example:\n\
             \x20 tagalign align --index chr20.tidx --reads reads.fastq.gz -x hifi -o out.bam",
            ALIGN_COMMON_OPTS, ALIGN_ADVANCED_OPTS
        )),
        "align-wgs" => Some(format!(
            "Align reads to a whole-genome .wgs index.\n\
             \n\
             Usage:\n  tagalign align-wgs --wgs <genome.wgs> --reads <reads|-> [options]\n\
             \n\
             Required:\n\
             \x20 -w, --wgs <FILE>      Index from 'tagalign build-wgs' (.wgs). A .tidx is accepted too\n\
             \x20 -r, --reads <FILE>    FASTQ, FASTA or BAM, optionally gzipped; '-' reads\n\
             \x20                       standard input. The format is detected from the content.\n\
             \x20                       Also streams from https://, s3:// and gs:// addresses of\n\
             \x20                       public files, and from run accessions (SRR, ERR, DRR)\n\
             \n\
             Options:\n{}\n\
             \x20     --chrom-grouped   Group super-batches by chromosome shard for hot L3/TLB locality [on]\n\
             \x20     --no-chrom-grouped  Disable chromosome grouping (legacy per-read order)\n\
             \x20     --super-batch <N> Reads buffered per chromosome-grouped super-batch [65536]\n\
             \x20 -h, --help            Show this help and exit\n\
             \n{}\n\
             \n\
             Example:\n\
             \x20 tagalign align-wgs --wgs genome.wgs --reads reads.fastq.gz -x hifi -o out.bam",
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
        "call" => Some(
            "Call SNPs, indels, tandem repeats, duplications, inversions and other structural\n\
             variants from aligned long reads, into one VCF.\n\
             \n\
             Usage:\n  tagalign call --bam <in.bam> --ref <ref.fa> [options]\n\
             \n\
             Required:\n\
             \x20 -b, --bam <FILE>      Sorted BAM file with its index (.bai). '--only sv' also takes\n\
             \x20                       SAM and BAM files without one\n\
             \x20 -r, --ref <FILE>      Reference genome FASTA (optionally gzipped), or the name of a\n\
             \x20                       downloaded index (grch38, chm13) for its reference\n\
             \n\
             Options:\n\
             \x20 -o, --out <FILE>      Output VCF [standard output]. A name ending in .gz is\n\
             \x20                       compressed and indexed (.tbi)\n\
             \x20     --only <KIND>     Call one kind alone: small (SNPs and indels) or sv [both]\n\
             \x20 -x, --preset <P>      Read type: hifi, ont or ont-duplex [hifi]\n\
             \x20     --sex <SEX>       male: one copy of X and Y outside the pseudoautosomal regions;\n\
             \x20                       female: calls on Y get the filter AbsentY; auto: decided from\n\
             \x20                       the SNPs on X, so give it with --only sv or --region [auto]\n\
             \x20     --par <BED>       Pseudoautosomal regions on X and Y [built in for GRCh38 and\n\
             \x20                       T2T-CHM13v2.0]. Calls in the repeated parts of Y get the\n\
             \x20                       filter UnreliableY; on T2T-CHM13v2.0 all of Y does\n\
             \x20     --device <D>      Where the SNP and indel networks run: gpu, cpu, or auto, which\n\
             \x20                       uses an NVIDIA GPU if it can and the CPU otherwise [auto].\n\
             \x20                       A GPU needs ONNX Runtime with CUDA; ORT_DYLIB_PATH names its\n\
             \x20                       library or folder\n\
             \x20     --models <DIR>    Use your own SNP and indel models from this folder [built in]\n\
             \x20     --region <REG>    Restrict calling to chrom or chrom:start-end\n\
             \x20     --tandem-repeats <BED>\n\
             \x20                       Optional tandem repeat BED to monitor for expansions/contractions\n\
             \x20     --min-sv-len <N>  Minimum structural variant length in bp [30; 50 with --only sv]\n\
             \x20     --min-support <N> Minimum supporting reads per haplotype [3]\n\
             \x20     --min-mapq <N>    Minimum primary alignment MAPQ [10]\n\
             \x20     --emit-nested-small\n\
             \x20                       With --only sv: also emit phased SNPs and small indels\n\
             \x20                       inside SV windows\n\
             \x20     --ignore-hp       Phase each window from its reads alone, ignoring HP tags\n\
             \x20     --phase-reads <FILE>\n\
             \x20                       Write which reads carry each phased heterozygous SV (TSV)\n\
             \x20     --sample <NAME>   Sample column name in output VCF [SAMPLE]\n\
             \x20 -t, --threads <N>     Worker threads [all available cores]\n\
             \x20 -h, --help            Show this help and exit\n\
             \n\
             Example:\n\
             \x20 tagalign call --bam aligned.bam --ref GRCh38.fa -x hifi -o sample.vcf.gz"
                .to_string(),
        ),
        "pileup" => Some(
            "Extract streaming 1D pileup + HP1/HP2-phased + native pangenome-tag (ph:Z:, hn:i:) tensors (N x 65 x 56)\n\
             at SNP and small-indel candidate sites for TagPolisher1D training and inference.\n\
             \n\
             Usage:\n  tagalign pileup --bam <in.bam|in.sam> --ref <ref.fa> --out <prefix> [options]\n\
             \n\
             Required:\n\
             \x20 -b, --bam <FILE>        Coordinate-sorted BAM or SAM file\n\
             \x20 -r, --ref <FILE>        Reference genome FASTA (optionally gzipped)\n\
             \x20 -o, --out <PREFIX>      Output prefix (<p>.x.i16, <p>.cand.tsv, <p>.meta.json, [<p>.y.u8])\n\
             \n\
             Options:\n\
             \x20 -x, --preset <P>        Read type: hifi, ont or ont-duplex [hifi]\n\
             \x20     --region <REG>      Restrict extraction to chrom or chrom:start-end\n\
             \x20     --window <N>        Odd context window width in bp [65; use 33 for legacy v3.1 checkpoints]\n\
             \x20     --truth-vcf <VCF>   Optional GIAB truth VCF(.gz) to write <p>.y.u8 labels & recall audit\n\
             \x20     --truth-bed <BED>   Optional GIAB confident BED(.gz) paired with --truth-vcf\n\
             \x20     --train-read-frac <F> Training-only read fraction (0.05..1.0; requires --truth-vcf) [1.0]\n\
             \x20     --train-seed <N>    Deterministic hash seed for --train-read-frac [42]\n\
             \x20     --legacy-log-depth  Emit legacy unbounded ln(1+DP)/5 on Ch20 (v3.1 checkpoints only)\n\
             \x20     --min-mapq <N>      Minimum alignment MAPQ [1]\n\
             \x20     --min-dp <N>        Minimum column depth [4]\n\
             \x20     --min-alt <N>       Minimum supporting reads for a candidate allele [2]\n\
             \x20     --min-snp-af <F>    Minimum SNP allele fraction [preset: 0.08 hifi / 0.09 ont]\n\
             \x20     --min-indel-af <F>  Minimum indel allele fraction [preset: 0.08 hifi / 0.10 ont]\n\
             \x20 -t, --threads <N>       Worker threads [all available cores]\n\
             \x20 -h, --help              Show this help and exit\n\
             \n\
             Example:\n\
             \x20 tagalign pileup --bam hg002.bam --ref GRCh38.fa --truth-vcf giab.vcf.gz --truth-bed giab.bed -o train/hg002"
                .to_string(),
        ),
        "phase" => Some(
            "Phase the heterozygous calls of a VCF: SNPs, indels and structural variants together.\n\
             Use the VCF files of the parents, the reads of the sample, or best both: parents give the\n\
             phase along whole chromosomes and the parent of origin, reads settle the calls that\n\
             parents cannot, such as new mutations and sites where all three are heterozygous.\n\
             \n\
             Phased genotypes become 0|1 or 1|0 and get a phase set (PS). With parents, PM is FAMILY\n\
             where the first allele came from the father and the second from the mother, and READS\n\
             where reads link the calls but the parent is unknown.\n\
             \n\
             Usage:\n\
             \x20 tagalign phase --vcf <in.vcf.gz> --father <vcf> --mother <vcf> --bam <bam> --ref <fa> --out <out.vcf.gz>\n\
             \n\
             Required:\n\
             \x20 -v, --vcf <FILE>      Calls of one sample, sorted (plain or gzipped)\n\
             \x20 -o, --out <FILE>      Output VCF; compressed and indexed if the name ends in .gz\n\
             \n\
             Evidence (at least one parent, or --bam with --ref):\n\
             \x20     --father <FILE>   Calls of the father, on the same reference\n\
             \x20     --mother <FILE>   Calls of the mother, on the same reference\n\
             \x20 -b, --bam <FILE>      Sorted BAM file of the sample with a .bai index\n\
             \x20 -r, --ref <FILE>      Reference FASTA of the BAM file (plain or gzipped)\n\
             \n\
             Options:\n\
             \x20 -x, --preset <P>      Read type: hifi, ont or ont-duplex [hifi]\n\
             \x20     --region <REG>    Phase only chrom or chrom:start-end; other records stay as they are\n\
             \x20     --min-mapq <N>    Ignore reads with a lower mapping quality [20]\n\
             \x20 -t, --threads <N>     Worker threads [all available cores]\n\
             \x20 -h, --help            Show this help and exit"
                .to_string(),
        ),
        "pileup2d" => Some(
            "Extract targeted 12-channel 2D read-stack tensors (N x 40 x 65 x 12, int8) at hard candidate sites\n\
             (indels, homopolymers, SegDups, low-confidence 1D calls) for TagPolisher2D.\n\
             \n\
             Usage:\n  tagalign pileup2d --bam <in.bam|in.sam> --ref <ref.fa> --sites <sites.tsv> --out <prefix> [options]\n\
             \n\
             Required:\n\
             \x20 -b, --bam <FILE>        Coordinate-sorted BAM or SAM file\n\
             \x20 -r, --ref <FILE>        Reference genome FASTA (optionally gzipped)\n\
             \x20 -s, --sites <TSV>       Selected hard candidate TSV (from 'tagalign pileup' or TagPolisher1D)\n\
             \x20 -o, --out <PREFIX>      Output prefix (<p>.x2d.i8, <p>.sites.tsv, <p>.meta.json, [<p>.y2d.u8])\n\
             \n\
             Options:\n\
             \x20 -x, --preset <P>        Read type: hifi, ont or ont-duplex [hifi]\n\
             \x20     --region <REG>      Restrict extraction to chrom or chrom:start-end\n\
             \x20     --window <N>        Odd context window width in bp [65]\n\
             \x20     --max-reads <N>     Balanced diploid read-row budget per site [40]\n\
             \x20     --train-read-frac <F> Training-only read fraction (0.05..1.0; requires labeled --sites) [1.0]\n\
             \x20     --train-seed <N>    Deterministic hash seed for --train-read-frac [42]\n\
             \x20     --min-mapq <N>      Minimum alignment MAPQ [1]\n\
             \x20 -t, --threads <N>       Worker threads [all available cores]\n\
             \x20 -h, --help              Show this help and exit"
                .to_string(),
        ),
        "assemble" => Some(
            "Build polished personalized diploid phased assemblies (hap1_polished.fa / hap2_polished.fa)\n\
             using connected-component read phasing, walk-equivalence Li-Stephens Viterbi\n\
             haplotype selection, exact shared-node pangenome stitching, closed-loop competitive\n\
             self-realignment (In-Loop Flagger + POA surgery), and optional joint phased VCF diff.\n\
             \n\
             Usage:\n  tagalign assemble --index <in.tidx|genome.wgs> --bam <aligned.bam> --out-dir <DIR> [options]\n\
             \n\
             Required:\n\
             \x20 -i, --index <FILE>      Pangenome index (.tidx or .wgs)\n\
             \x20 -b, --bam <FILE>        TagAlign BAM/SAM carrying ph:Z: and hn:i: tags\n\
             \x20 -o, --out-dir <DIR>     Output directory (hap1_polished.fa, hap2_polished.fa, hap1/2_draft.fa,\n\
             \x20                         mosaic_blocks.tsv, phase_blocks.bed, flagger_inloop.bed, assemble_summary.json)\n\
             \n\
             Options:\n\
             \x20 -r, --ref <FILE>        Optional reference FASTA to also emit joint phased VCFs\n\
             \x20                         (variants.phased.vcf, small_variants.phased.vcf, sv_variants.phased.vcf)\n\
             \x20     --sample <NAME>     Sample name in emitted VCFs [SAMPLE]\n\
             \x20 -x, --preset <P>        Read type: hifi, ont or ont-duplex [hifi]\n\
             \x20     --region <REG>      Restrict assembly to chrom or chrom:start-end\n\
             \x20     --bin-size <N>      Viterbi genomic bin width in bp [5000]\n\
             \x20     --switch-penalty <F> Li-Stephens recombination switch penalty [8.0]\n\
             \x20     --polish-rounds <N> Closed-loop competitive self-realignment + POA polish rounds [2]\n\
             \x20     --emit-self-sam     Also write coordinate-sorted haploid self-alignments\n\
             \x20                         (self_hp1.sam / self_hp2.sam) for zero-realignment neural polish\n\
             \x20     --min-depth <N>     Hard anti-hallucination depth floor per bin [2]\n\
             \x20     --min-mapq <N>      Minimum alignment MAPQ [1]\n\
             \x20 -t, --threads <N>       Worker threads [all available cores]\n\
             \x20 -h, --help              Show this help and exit"
                .to_string(),
        ),
        "diff-asm" => Some(
            "Emit unified, mutually consistent phased pan-variant VCFs (SNPs, indels, STRs/VNTRs, SVs)\n\
             directly from polished or neurally-polished diploid assemblies (hap1.fa & hap2.fa).\n\
             \n\
             Usage:\n  tagalign diff-asm --hap1 <hap1.fa[.gz]> --hap2 <hap2.fa[.gz]> --ref <ref.fa> --out-dir <DIR> [options]\n\
             \n\
             Required:\n\
             \x20     --hap1 <FILE>       Haplotype 1 assembly FASTA (.fa or .fa.gz)\n\
             \x20     --hap2 <FILE>       Haplotype 2 assembly FASTA (.fa or .fa.gz)\n\
             \x20 -r, --ref <FILE>        Target reference FASTA (GRCh38.fa or chm13v2.0.fa)\n\
             \x20 -o, --out-dir <DIR>     Output directory (variants.phased.vcf, small_variants.phased.vcf,\n\
             \x20                         sv_variants.phased.vcf, diff_asm_summary.json)\n\
             \n\
             Options:\n\
             \x20     --flagger <BED>     Optional flagger_inloop.bed to enforce >=2.0x verified depth\n\
             \x20     --sample <NAME>     Sample name in emitted VCF headers [SAMPLE]\n\
             \x20 -x, --preset <P>        Scoring preset: hifi, ont or ont-duplex [hifi]\n\
             \x20     --chrom <NAME>      Optional single chromosome filter\n\
             \x20 -t, --threads <N>       Worker threads [all available cores]\n\
             \x20 -h, --help              Show this help and exit"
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
    // Goes into the BAM header, so without the keys of signed addresses.
    let shown: Vec<&str> = args.iter().map(|a| remote::without_query(a)).collect();
    let full_cmd = shown.join(" ");

    let args = match download::resolve_args(&args[1], &args[2..]) {
        Ok(rest) => [&args[..2], &rest[..]].concat(),
        Err(e) => {
            eprintln!("tagalign: error: {}", e);
            std::process::exit(1);
        }
    };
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
            println!("tagalign {}", env!("TAGALIGN_VERSION"));
            std::process::exit(0);
        }
        "index" => cmd_index(&args[2..]),
        "align" => match reroute_align_args(&args[2..], false) {
            Some(wgs_args) => cmd_align_wgs(&wgs_args, &full_cmd),
            None => cmd_align(&args[2..], &full_cmd),
        }
        .map(drop),
        "upgrade" => cmd_upgrade(&args[2..]),
        "build-wgs" => cmd_build_wgs(&args[2..]),
        "align-wgs" => match reroute_align_args(&args[2..], true) {
            Some(tidx_args) => cmd_align(&tidx_args, &full_cmd),
            None => cmd_align_wgs(&args[2..], &full_cmd),
        }
        .map(drop),
        "call" => cmd_call(&args[2..]),
        "run" => run::cmd_run(&args[2..], &full_cmd),
        "download" => download::cmd_download(&args[2..]),
        "assemble" => cmd_assemble(&args[2..]),
        "diff-asm" => cmd_diff_asm(&args[2..]),
        "pileup" => cmd_pileup(&args[2..]),
        "phase" => cmd_phase(&args[2..]),
        "pileup2d" => cmd_pileup2d(&args[2..]),
        "selftest" => cmd_selftest(&args[2..]),
        other if other.starts_with('-') => cli_err(&format!(
            "unknown option '{}' (expected a command first, e.g. 'tagalign align ...')",
            other
        )),
        other => cli_err(&format!("unknown command '{}'", other)),
    };

    if let Err(e) = res {
        eprintln!("tagalign: error: {}", e);
        crate::call::exit_if_runtime_loaded(1);
        std::process::exit(1);
    }
    crate::call::exit_if_runtime_loaded(0);
}

fn cmd_assemble(args: &[String]) -> io::Result<()> {
    let mut preset = Preset::Hifi;
    let mut idx_path: Option<PathBuf> = None;
    let mut bam_path: Option<PathBuf> = None;
    let mut ref_path: Option<PathBuf> = None;
    let mut sample_name: Option<String> = None;
    let mut out_dir: Option<PathBuf> = None;
    let mut region_str: Option<String> = None;
    let mut bin_size: Option<u32> = None;
    let mut switch_penalty: Option<f64> = None;
    let mut polish_rounds: Option<usize> = None;
    let mut emit_self_sam = false;
    let mut min_depth: Option<u32> = None;
    let mut min_mapq: Option<u8> = None;
    let mut threads = default_threads();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => help_exit("assemble"),
            "-i" | "--index" => idx_path = Some(PathBuf::from(next_arg(args, &mut i, "--index"))),
            "-b" | "--bam" => bam_path = Some(PathBuf::from(next_arg(args, &mut i, "--bam"))),
            "-r" | "--ref" => ref_path = Some(PathBuf::from(next_arg(args, &mut i, "--ref"))),
            "--sample" => sample_name = Some(next_arg(args, &mut i, "--sample").to_string()),
            "-o" | "--out-dir" => out_dir = Some(PathBuf::from(next_arg(args, &mut i, "--out-dir"))),
            "-x" | "--preset" => preset = parse_preset_arg(next_arg(args, &mut i, "--preset")),
            "--region" => region_str = Some(next_arg(args, &mut i, "--region").to_string()),
            "--bin-size" => {
                bin_size = Some(parse_usize_arg(next_arg(args, &mut i, "--bin-size"), "--bin-size").max(500) as u32);
            }
            "--switch-penalty" => {
                let v = next_arg(args, &mut i, "--switch-penalty");
                let parsed: f64 = v
                    .parse()
                    .unwrap_or_else(|_| cli_err(&format!("invalid float '{}' for --switch-penalty", v)));
                switch_penalty = Some(parsed.max(0.0));
            }
            "--polish-rounds" => {
                polish_rounds = Some(parse_usize_arg(next_arg(args, &mut i, "--polish-rounds"), "--polish-rounds"));
            }
            "--emit-self-sam" => emit_self_sam = true,
            "--min-depth" => {
                min_depth = Some(parse_usize_arg(next_arg(args, &mut i, "--min-depth"), "--min-depth").max(1) as u32);
            }
            "--min-mapq" => {
                min_mapq = Some(parse_usize_arg(next_arg(args, &mut i, "--min-mapq"), "--min-mapq").min(255) as u8);
            }
            "-t" | "--threads" => {
                threads = parse_usize_arg(next_arg(args, &mut i, "--threads"), "--threads").max(1);
            }
            other => cli_err(&format!("unknown argument '{}' for assemble", other)),
        }
        i += 1;
    }

    let mut cfg = crate::assemble::AssembleConfig::for_preset(preset);
    cfg.index_path = idx_path.unwrap_or_else(|| cli_err("--index is required for assemble"));
    cfg.bam_path = bam_path.unwrap_or_else(|| cli_err("--bam is required for assemble"));
    cfg.ref_path = ref_path;
    if let Some(sm) = sample_name {
        cfg.sample_name = sm;
    }
    cfg.out_dir = out_dir.unwrap_or_else(|| cli_err("--out-dir is required for assemble"));
    cfg.threads = threads;
    cfg.emit_self_sam = emit_self_sam;
    if let Some(bs) = bin_size {
        cfg.mosaic.bin_size = bs;
    }
    if let Some(sp) = switch_penalty {
        cfg.mosaic.switch_penalty = sp;
    }
    if let Some(pr) = polish_rounds {
        cfg.polish.rounds = pr;
    }
    if let Some(md) = min_depth {
        cfg.mosaic.min_depth = md;
    }
    if let Some(mq) = min_mapq {
        cfg.mosaic.min_mapq = mq;
    }
    if let Some(rs) = region_str {
        cfg.region = Some(
            crate::bam::RegionFilter::parse(&rs)
                .unwrap_or_else(|e| cli_err(&format!("invalid --region '{}': {}", rs, e))),
        );
    }

    rayon::ThreadPoolBuilder::new()
        .num_threads(cfg.threads)
        .build_global()
        .map_err(|e| io::Error::new(io::ErrorKind::Other, format!("thread pool error: {}", e)))?;

    crate::assemble::run_assemble(&cfg)
}

fn cmd_diff_asm(args: &[String]) -> io::Result<()> {
    let mut hap1_fa: Option<PathBuf> = None;
    let mut hap2_fa: Option<PathBuf> = None;
    let mut ref_fa: Option<PathBuf> = None;
    let mut out_dir: Option<PathBuf> = None;
    let mut flagger_bed: Option<PathBuf> = None;
    let mut sample_name = "SAMPLE".to_string();
    let mut preset = Preset::Hifi;
    let mut region_chrom: Option<String> = None;
    let mut threads = default_threads();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => help_exit("diff-asm"),
            "--hap1" => hap1_fa = Some(PathBuf::from(next_arg(args, &mut i, "--hap1"))),
            "--hap2" => hap2_fa = Some(PathBuf::from(next_arg(args, &mut i, "--hap2"))),
            "-r" | "--ref" => ref_fa = Some(PathBuf::from(next_arg(args, &mut i, "--ref"))),
            "-o" | "--out-dir" => out_dir = Some(PathBuf::from(next_arg(args, &mut i, "--out-dir"))),
            "--flagger" => flagger_bed = Some(PathBuf::from(next_arg(args, &mut i, "--flagger"))),
            "--sample" => sample_name = next_arg(args, &mut i, "--sample").to_string(),
            "-x" | "--preset" => preset = parse_preset_arg(next_arg(args, &mut i, "--preset")),
            "--chrom" => region_chrom = Some(next_arg(args, &mut i, "--chrom").to_string()),
            "-t" | "--threads" => {
                threads = parse_usize_arg(next_arg(args, &mut i, "--threads"), "--threads").max(1);
            }
            other => cli_err(&format!("unknown argument '{}' for diff-asm", other)),
        }
        i += 1;
    }

    let cfg = crate::assemble::diff_vcf::DiffAsmConfig {
        hap1_fa: hap1_fa.unwrap_or_else(|| cli_err("--hap1 is required for diff-asm")),
        hap2_fa: hap2_fa.unwrap_or_else(|| cli_err("--hap2 is required for diff-asm")),
        ref_fa: ref_fa.unwrap_or_else(|| cli_err("--ref is required for diff-asm")),
        out_dir: out_dir.unwrap_or_else(|| cli_err("--out-dir is required for diff-asm")),
        sample_name,
        preset,
        flagger_bed,
        region_chrom,
    };

    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()
        .map_err(|e| io::Error::new(io::ErrorKind::Other, format!("thread pool error: {}", e)))?;

    let _summary = crate::assemble::diff_vcf::run_diff_asm(&cfg)?;
    Ok(())
}

fn cmd_call(args: &[String]) -> io::Result<()> {
    let mut cfg = crate::call::CallConfig::default();
    cfg.threads = default_threads();
    let mut bam_path: Option<PathBuf> = None;
    let mut ref_path: Option<PathBuf> = None;
    let mut min_sv_len: Option<usize> = None;

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => help_exit("call"),
            "-b" | "--bam" => {
                let v = next_arg(args, &mut i, "--bam");
                bam_path = Some(PathBuf::from(v));
            }
            "-r" | "--ref" => {
                let v = next_arg(args, &mut i, "--ref");
                ref_path = Some(PathBuf::from(v));
            }
            "-o" | "--out" => {
                let v = next_arg(args, &mut i, "--out");
                cfg.out_path = Some(PathBuf::from(v));
            }
            "-x" | "--preset" => {
                let v = next_arg(args, &mut i, "--preset");
                cfg.preset = Preset::from_str(v).unwrap_or_else(|| {
                    cli_err(&format!(
                        "unknown preset '{}' (expected hifi, ont, or ont-duplex)",
                        v
                    ))
                });
            }
            "--device" => {
                let v = next_arg(args, &mut i, "--device");
                cfg.device = Device::parse(v).unwrap_or_else(|| {
                    cli_err(&format!("unknown device '{}' (expected auto, gpu or cpu)", v))
                });
            }
            "--region" => {
                let v = next_arg(args, &mut i, "--region");
                cfg.region = Some(
                    crate::bam::RegionFilter::parse(v).unwrap_or_else(|e| cli_err(&e)),
                );
            }
            "--tandem-repeats" => {
                let v = next_arg(args, &mut i, "--tandem-repeats");
                cfg.tandem_repeats_bed = Some(PathBuf::from(v));
            }
            "--min-sv-len" => {
                let v = next_arg(args, &mut i, "--min-sv-len");
                min_sv_len = Some(
                    v.parse()
                        .unwrap_or_else(|_| cli_err(&format!("invalid --min-sv-len '{}'", v))),
                );
            }
            "--models" => {
                cfg.models_dir = Some(next_arg(args, &mut i, "--models").into());
            }
            "--only" => {
                cfg.kind = match next_arg(args, &mut i, "--only") {
                    "sv" => CallKind::Sv,
                    "small" => CallKind::Small,
                    v => cli_err(&format!("unknown --only '{}' (expected small or sv)", v)),
                };
            }
            "--sex" => {
                cfg.sex = match next_arg(args, &mut i, "--sex") {
                    "auto" => None,
                    "male" => Some(Sex::Male),
                    "female" => Some(Sex::Female),
                    v => cli_err(&format!("unknown --sex '{}' (expected auto, male or female)", v)),
                };
            }
            "--par" => {
                cfg.par_bed = Some(next_arg(args, &mut i, "--par").into());
            }
            "--min-support" => {
                let v = next_arg(args, &mut i, "--min-support");
                cfg.min_support = v
                    .parse()
                    .unwrap_or_else(|_| cli_err(&format!("invalid --min-support '{}'", v)));
            }
            "--min-mapq" => {
                let v = next_arg(args, &mut i, "--min-mapq");
                cfg.min_mapq = v
                    .parse()
                    .unwrap_or_else(|_| cli_err(&format!("invalid --min-mapq '{}'", v)));
            }
            "--phase-reads" => {
                cfg.phase_reads_path = Some(next_arg(args, &mut i, "--phase-reads").into());
            }
            "--ignore-hp" => {
                cfg.ignore_hp = true;
            }
            "--emit-nested-small" => {
                cfg.emit_nested_small = true;
            }
            "--sample" => {
                cfg.sample_name = next_arg(args, &mut i, "--sample").to_string();
            }
            "-t" | "--threads" => {
                let v = next_arg(args, &mut i, "--threads");
                cfg.threads = v
                    .parse()
                    .unwrap_or_else(|_| cli_err(&format!("invalid --threads '{}'", v)));
            }
            other => cli_err(&format!("unknown argument '{}' for call", other)),
        }
        i += 1;
    }

    cfg.bam_path = bam_path.unwrap_or_else(|| cli_err("--bam is required for call"));
    cfg.ref_path = ref_path.unwrap_or_else(|| cli_err("--ref is required for call"));
    // Beside the SNP and indel calls, 30-49 bp SVs fill in what the small-variant caller misses.
    cfg.min_sv_len = min_sv_len.unwrap_or(if cfg.kind == CallKind::Sv { 50 } else { 30 });
    if cfg.emit_nested_small && cfg.kind != CallKind::Sv {
        cli_err("--emit-nested-small needs --only sv");
    }
    if cfg.models_dir.is_some() && cfg.kind == CallKind::Sv {
        cli_err("--models needs SNP and indel calling");
    }
    if cfg.phase_reads_path.is_some() && cfg.kind == CallKind::Small {
        cli_err("--phase-reads needs structural variant calling");
    }
    crate::call::run_call(&cfg)
}

fn cmd_pileup(args: &[String]) -> io::Result<()> {
    let mut preset = Preset::Hifi;
    let mut bam_path: Option<PathBuf> = None;
    let mut ref_path: Option<PathBuf> = None;
    let mut out_prefix: Option<PathBuf> = None;
    let mut region = None;
    let mut truth_vcf = None;
    let mut truth_bed = None;
    let mut window: Option<usize> = None;
    let mut legacy_log_depth = false;
    let mut train_read_frac: Option<f32> = None;
    let mut train_seed: Option<u64> = None;
    let mut min_mapq: Option<u8> = None;
    let mut min_dp: Option<u16> = None;
    let mut min_alt: Option<u16> = None;
    let mut min_snp_af: Option<f32> = None;
    let mut min_indel_af: Option<f32> = None;
    let mut threads = default_threads();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => help_exit("pileup"),
            "-b" | "--bam" => bam_path = Some(PathBuf::from(next_arg(args, &mut i, "--bam"))),
            "-r" | "--ref" => ref_path = Some(PathBuf::from(next_arg(args, &mut i, "--ref"))),
            "-o" | "--out" => out_prefix = Some(PathBuf::from(next_arg(args, &mut i, "--out"))),
            "-x" | "--preset" => {
                let v = next_arg(args, &mut i, "--preset");
                preset = Preset::from_str(v).unwrap_or_else(|| {
                    cli_err(&format!(
                        "unknown preset '{}' (expected hifi, ont, or ont-duplex)",
                        v
                    ))
                });
            }
            "--region" => {
                let v = next_arg(args, &mut i, "--region");
                region = Some(crate::bam::RegionFilter::parse(v).unwrap_or_else(|e| cli_err(&e)));
            }
            "--window" => {
                let v = next_arg(args, &mut i, "--window");
                window = Some(
                    v.parse()
                        .unwrap_or_else(|_| cli_err(&format!("invalid --window '{}'", v))),
                );
            }
            "--legacy-log-depth" => legacy_log_depth = true,
            "--train-read-frac" => {
                let v = next_arg(args, &mut i, "--train-read-frac");
                train_read_frac = Some(
                    v.parse()
                        .unwrap_or_else(|_| cli_err(&format!("invalid --train-read-frac '{}'", v))),
                );
            }
            "--train-seed" => {
                let v = next_arg(args, &mut i, "--train-seed");
                train_seed = Some(
                    v.parse()
                        .unwrap_or_else(|_| cli_err(&format!("invalid --train-seed '{}'", v))),
                );
            }
            "--truth-vcf" => {
                truth_vcf = Some(PathBuf::from(next_arg(args, &mut i, "--truth-vcf")));
            }
            "--truth-bed" => {
                truth_bed = Some(PathBuf::from(next_arg(args, &mut i, "--truth-bed")));
            }
            "--min-mapq" => {
                let v = next_arg(args, &mut i, "--min-mapq");
                min_mapq = Some(
                    v.parse()
                        .unwrap_or_else(|_| cli_err(&format!("invalid --min-mapq '{}'", v))),
                );
            }
            "--min-dp" => {
                let v = next_arg(args, &mut i, "--min-dp");
                min_dp = Some(
                    v.parse()
                        .unwrap_or_else(|_| cli_err(&format!("invalid --min-dp '{}'", v))),
                );
            }
            "--min-alt" => {
                let v = next_arg(args, &mut i, "--min-alt");
                min_alt = Some(
                    v.parse()
                        .unwrap_or_else(|_| cli_err(&format!("invalid --min-alt '{}'", v))),
                );
            }
            "--min-snp-af" => {
                let v = next_arg(args, &mut i, "--min-snp-af");
                min_snp_af = Some(
                    v.parse()
                        .unwrap_or_else(|_| cli_err(&format!("invalid --min-snp-af '{}'", v))),
                );
            }
            "--min-indel-af" => {
                let v = next_arg(args, &mut i, "--min-indel-af");
                min_indel_af = Some(
                    v.parse()
                        .unwrap_or_else(|_| cli_err(&format!("invalid --min-indel-af '{}'", v))),
                );
            }
            "-t" | "--threads" => {
                let v = next_arg(args, &mut i, "--threads");
                threads = v
                    .parse()
                    .unwrap_or_else(|_| cli_err(&format!("invalid --threads '{}'", v)));
            }
            other => cli_err(&format!("unknown argument '{}' for pileup", other)),
        }
        i += 1;
    }

    let mut cfg = crate::call::pileup::PileupConfig::for_preset(preset);
    cfg.bam_path = bam_path.unwrap_or_else(|| cli_err("--bam is required for pileup"));
    cfg.ref_path = ref_path.unwrap_or_else(|| cli_err("--ref is required for pileup"));
    cfg.out_prefix = out_prefix.unwrap_or_else(|| cli_err("--out is required for pileup"));
    cfg.region = region;
    cfg.truth_vcf = truth_vcf;
    cfg.truth_bed = truth_bed;
    cfg.legacy_log_depth = legacy_log_depth;
    cfg.threads = threads;
    if let Some(v) = window {
        cfg.window = v;
    }
    if let Some(v) = train_read_frac {
        cfg.train_read_frac = v;
    }
    if let Some(v) = train_seed {
        cfg.train_seed = v;
    }
    if let Some(v) = min_mapq {
        cfg.min_mapq = v;
    }
    if let Some(v) = min_dp {
        cfg.min_dp = v;
    }
    if let Some(v) = min_alt {
        cfg.min_alt_count = v;
    }
    if let Some(v) = min_snp_af {
        cfg.min_snp_af = v;
    }
    if let Some(v) = min_indel_af {
        cfg.min_indel_af = v;
    }
    let _ = crate::call::pileup::run_pileup(&cfg)?;
    Ok(())
}

fn cmd_phase(args: &[String]) -> io::Result<()> {
    let mut preset = Preset::Hifi;
    let mut vcf_path: Option<PathBuf> = None;
    let mut bam_path: Option<PathBuf> = None;
    let mut ref_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut father = None;
    let mut mother = None;
    let mut region = None;
    let mut min_mapq = 20;
    let mut threads = default_threads();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => help_exit("phase"),
            "-v" | "--vcf" => vcf_path = Some(PathBuf::from(next_arg(args, &mut i, "--vcf"))),
            "-b" | "--bam" => bam_path = Some(PathBuf::from(next_arg(args, &mut i, "--bam"))),
            "-r" | "--ref" => ref_path = Some(PathBuf::from(next_arg(args, &mut i, "--ref"))),
            "-o" | "--out" => out_path = Some(PathBuf::from(next_arg(args, &mut i, "--out"))),
            "--father" => father = Some(PathBuf::from(next_arg(args, &mut i, "--father"))),
            "--mother" => mother = Some(PathBuf::from(next_arg(args, &mut i, "--mother"))),
            "-x" | "--preset" => {
                let v = next_arg(args, &mut i, "--preset");
                preset = Preset::from_str(v).unwrap_or_else(|| {
                    cli_err(&format!(
                        "unknown preset '{}' (expected hifi, ont, or ont-duplex)",
                        v
                    ))
                });
            }
            "--region" => {
                let v = next_arg(args, &mut i, "--region");
                region = Some(crate::bam::RegionFilter::parse(v).unwrap_or_else(|e| cli_err(&e)));
            }
            "--min-mapq" => {
                let v = next_arg(args, &mut i, "--min-mapq");
                min_mapq = v
                    .parse()
                    .unwrap_or_else(|_| cli_err(&format!("invalid --min-mapq '{}'", v)));
            }
            "-t" | "--threads" => {
                let v = next_arg(args, &mut i, "--threads");
                threads = v
                    .parse()
                    .unwrap_or_else(|_| cli_err(&format!("invalid --threads '{}'", v)));
            }
            other => cli_err(&format!("unknown argument '{}' for phase", other)),
        }
        i += 1;
    }

    let reads = match (bam_path, ref_path) {
        (Some(bam_path), Some(ref_path)) => {
            Some(crate::phase::ReadsConfig { bam_path, ref_path, preset, min_mapq })
        }
        (Some(_), None) => cli_err("--bam needs --ref, the reference the reads are aligned to"),
        _ => None,
    };
    if reads.is_none() && father.is_none() && mother.is_none() {
        cli_err("phase needs --father, --mother or --bam");
    }
    crate::phase::run_phase(&crate::phase::PhaseConfig {
        vcf_path: vcf_path.unwrap_or_else(|| cli_err("--vcf is required for phase")),
        out_path: out_path.unwrap_or_else(|| cli_err("--out is required for phase")),
        reads,
        father,
        mother,
        region,
        threads,
    })
}

fn cmd_pileup2d(args: &[String]) -> io::Result<()> {
    let mut preset = Preset::Hifi;
    let mut bam_path: Option<PathBuf> = None;
    let mut ref_path: Option<PathBuf> = None;
    let mut sites_tsv: Option<PathBuf> = None;
    let mut out_prefix: Option<PathBuf> = None;
    let mut region = None;
    let mut window: Option<usize> = None;
    let mut max_reads: Option<usize> = None;
    let mut min_mapq: Option<u8> = None;
    let mut train_read_frac: Option<f32> = None;
    let mut train_seed: Option<u64> = None;
    let mut threads = default_threads();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => help_exit("pileup2d"),
            "-b" | "--bam" => bam_path = Some(PathBuf::from(next_arg(args, &mut i, "--bam"))),
            "-r" | "--ref" => ref_path = Some(PathBuf::from(next_arg(args, &mut i, "--ref"))),
            "-s" | "--sites" => sites_tsv = Some(PathBuf::from(next_arg(args, &mut i, "--sites"))),
            "-o" | "--out" => out_prefix = Some(PathBuf::from(next_arg(args, &mut i, "--out"))),
            "-x" | "--preset" => {
                let v = next_arg(args, &mut i, "--preset");
                preset = Preset::from_str(v).unwrap_or_else(|| {
                    cli_err(&format!(
                        "unknown preset '{}' (expected hifi, ont, or ont-duplex)",
                        v
                    ))
                });
            }
            "--region" => {
                let v = next_arg(args, &mut i, "--region");
                region = Some(crate::bam::RegionFilter::parse(v).unwrap_or_else(|e| cli_err(&e)));
            }
            "--window" => {
                let v = next_arg(args, &mut i, "--window");
                window = Some(
                    v.parse()
                        .unwrap_or_else(|_| cli_err(&format!("invalid --window '{}'", v))),
                );
            }
            "--max-reads" => {
                let v = next_arg(args, &mut i, "--max-reads");
                max_reads = Some(
                    v.parse()
                        .unwrap_or_else(|_| cli_err(&format!("invalid --max-reads '{}'", v))),
                );
            }
            "--min-mapq" => {
                let v = next_arg(args, &mut i, "--min-mapq");
                min_mapq = Some(
                    v.parse()
                        .unwrap_or_else(|_| cli_err(&format!("invalid --min-mapq '{}'", v))),
                );
            }
            "--train-read-frac" => {
                let v = next_arg(args, &mut i, "--train-read-frac");
                train_read_frac = Some(
                    v.parse()
                        .unwrap_or_else(|_| cli_err(&format!("invalid --train-read-frac '{}'", v))),
                );
            }
            "--train-seed" => {
                let v = next_arg(args, &mut i, "--train-seed");
                train_seed = Some(
                    v.parse()
                        .unwrap_or_else(|_| cli_err(&format!("invalid --train-seed '{}'", v))),
                );
            }
            "-t" | "--threads" => {
                let v = next_arg(args, &mut i, "--threads");
                threads = v
                    .parse()
                    .unwrap_or_else(|_| cli_err(&format!("invalid --threads '{}'", v)));
            }
            other => cli_err(&format!("unknown argument '{}' for pileup2d", other)),
        }
        i += 1;
    }

    let mut cfg = crate::call::pileup2d::Pileup2dConfig::for_preset(preset);
    cfg.bam_path = bam_path.unwrap_or_else(|| cli_err("--bam is required for pileup2d"));
    cfg.ref_path = ref_path.unwrap_or_else(|| cli_err("--ref is required for pileup2d"));
    cfg.sites_tsv = sites_tsv.unwrap_or_else(|| cli_err("--sites is required for pileup2d"));
    cfg.out_prefix = out_prefix.unwrap_or_else(|| cli_err("--out is required for pileup2d"));
    cfg.region = region;
    cfg.threads = threads;
    if let Some(v) = window {
        cfg.window = v;
    }
    if let Some(v) = max_reads {
        cfg.max_reads = v;
    }
    if let Some(v) = min_mapq {
        cfg.min_mapq = v;
    }
    if let Some(v) = train_read_frac {
        cfg.train_read_frac = v;
    }
    if let Some(v) = train_seed {
        cfg.train_seed = v;
    }
    let _ = crate::call::pileup2d::run_pileup2d(&cfg)?;
    Ok(())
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
    let mut idx = TagIndex::load(&in_path)?;
    eprintln!(
        "[tagalign upgrade] Loaded {} ({} rows, {} haps) in {:.2}s",
        in_path.display(),
        idx.rows.len(),
        idx.graph.num_haps(),
        t0.elapsed().as_secs_f64()
    );
    idx.graph.compress_walks();
    let ts = Instant::now();
    idx.save(&out_path)?;
    eprintln!(
        "[tagalign upgrade] Saved zero-copy TAGIDX07 {} in {:.2}s",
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

fn cmd_align(args: &[String], full_cmd: &str) -> io::Result<AlignSummary> {
    let mut idx_path: Option<PathBuf> = None;
    let mut reads_path: Option<PathBuf> = None;
    let mut threads: usize = default_threads();
    let mut preset = Preset::Hifi;
    let mut stride_override: Option<usize> = None;
    let mut out_fmt: Option<String> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut sample: Option<String> = None;
    let mut check_ref: Option<PathBuf> = None;
    let mut ref_name_override: Option<String> = None;
    let mut two_piece = true;
    let mut polish = true;
    let mut emit_md = false;
    let mut use_m_cigar = false;
    let mut copy_comment = false;
    let mut use_gpu = false;
    let mut use_gpu_seed = true;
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
                out_fmt = Some(next_arg(args, &mut i, "--format").to_ascii_lowercase());
            }
            "-o" | "--out" => {
                out_path = Some(PathBuf::from(next_arg(args, &mut i, "--out")));
            }
            "--sample" => {
                sample = Some(next_arg(args, &mut i, "--sample").to_string());
            }
            "--ref" => {
                check_ref = Some(PathBuf::from(next_arg(args, &mut i, "--ref")));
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
            "--gpu" => {
                use_gpu = true;
            }
            "--no-gpu-seed" => {
                use_gpu_seed = false;
            }
            other => cli_err(&format!("unknown argument '{}' for align", other)),
        }
        i += 1;
    }

    let idx_path = idx_path.unwrap_or_else(|| cli_err("--index is required for align"));
    let reads_path = reads_path.unwrap_or_else(|| cli_err("--reads is required for align"));
    let (emit_sam, out) = align_output(out_fmt.as_deref(), out_path);
    let all_sent = Arc::new(AtomicBool::new(false));
    let rg_raw = read_group_arg(rg_raw, sample.as_deref(), preset);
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
    let gpu_broker = if use_gpu {
        if !two_piece {
            eprintln!("[tagalign align] Note: --gpu requires two-piece gap model; running CPU single-piece gap.");
            None
        } else {
            eprintln!(
                "[tagalign align] GPU Gotoh broker enabled (backend={})",
                if gpu::cuda_compiled() { "CUDA" } else { "CPU-fallback (rebuild with --features cuda for NVIDIA GPU)" }
            );
            Some(gpu::GpuGotohBroker::start(score_params, 64, threads))
        }
    } else {
        None
    };
    let gpu_seeder = if gpu_broker.is_some() && use_gpu_seed {
        Some(gpu::GpuMoveTagSeeder::new())
    } else {
        None
    };
    eprintln!(
        "[tagalign align] Loaded mmap index ({} Move-TAG rows, k={}, rate={}, {} haps) in {:.4}s | preset={} stride={} supp={} sec={} gpu={} gpu_seed={}",
        idx.rows.len(),
        idx.kmer_k,
        idx.sample_rate,
        idx.graph.hap_names.len(),
        t_load.elapsed().as_secs_f64(),
        preset.as_str(),
        seed_params.stride,
        align_opts.emit_supplementary,
        align_opts.max_secondary,
        gpu_broker.is_some(),
        gpu_seeder.is_some(),
    );

    let t_map = Instant::now();
    // An index of one chromosome names it by its path in the pangenome ("GRCh38#0#chr20"), while
    // the reference genome calls it "chr20". When the reference holds only the plain name, write
    // that one, as --ref-name chr20 would.
    if ref_name_override.is_none() {
        if let Some(reference) = &check_ref {
            ref_name_override = run::plain_reference_name(&idx.graph.ref_name, reference)?;
        }
    }
    let hdr_ref_name = ref_name_override.as_deref().unwrap_or(&idx.graph.ref_name);
    if let Some(reference) = &check_ref {
        run::check_reference(&[(hdr_ref_name, idx.graph.ref_len)], reference)?;
    }
    let reader = FastqReader::open(&reads_path)?;
    let header = if emit_sam {
        Some(format_sam_header_with_rg(
            &[(hdr_ref_name, idx.graph.ref_len)],
            rg_line,
            Some(full_cmd),
        ))
    } else {
        None
    };

    let batch_sz = if gpu_broker.is_some() {
        PIPELINE_GPU_BATCH_SIZE
    } else {
        PIPELINE_BATCH_SIZE
    };
    let (rx_batches, reader_handle) = spawn_fastq_reader(reader, batch_sz);
    let (tx_out, writer_handle) = spawn_writer(header, out, Arc::clone(&all_sent));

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

    let ext_opts = ExtendOpts {
        two_piece,
        score: score_params,
        polish,
        emit_md,
    };
    let format_single = |rec: &crate::dna::FastqRecord,
                         res: ShardAlignResult,
                         s_ns: u64,
                         c_ns: u64,
                         e_ns: u64|
     -> (String, ReadStat) {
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
                ext_attempts: res.ext_attempts,
                ext_failed: res.ext_failed,
                mapq_reversed: res.mapq_reversed as u64,
                route_ns: 0,
                seed_ns: s_ns,
                chain_ns: c_ns,
                ext_ns: e_ns,
            },
        )
    };

    for batch_res in rx_batches {
        let batch = batch_res?;
        let batch_out: Vec<(String, ReadStat)> = if let Some(ref broker) = gpu_broker {
            // Phase 1: GPU HBM3 Move-TAG seeding (Wave 6C.2) or parallel CPU seeding across 4,096 reads
            let prepared: Vec<PreparedShardAlign> = if let Some(ref seeder) = gpu_seeder {
                let read_refs: Vec<&crate::dna::FastqRecord> = batch.iter().collect();
                seed_and_chain_chunk_gpu(&idx, &read_refs, &seed_params, align_opts, seeder)?
            } else {
                batch
                    .par_iter()
                    .map_init(SeedScratch::new, |s_scratch, rec| {
                        seed_and_chain_on_shard(&idx, rec, &seed_params, align_opts, s_scratch)
                    })
                    .collect()
            };

            // Phase 2: base-level extension of all reads in shared GPU launches, then SAM format.
            let times: Vec<(u64, u64)> =
                prepared.iter().map(|ps| (ps.seed_ns, ps.chain_ns)).collect();
            let items = prepared.into_iter().enumerate().map(|(ri, ps)| (ri, 0, ps)).collect();
            let (results, t) = finish_batch(
                &batch,
                std::slice::from_ref(&idx),
                items,
                &seed_params,
                align_opts,
                ext_opts,
                broker,
            )?;
            ext_ns += t.extend_ns + t.decide_ns;
            batch
                .par_iter()
                .zip(results.into_par_iter())
                .zip(times.into_par_iter())
                .map(|((rec, (_, _, res)), (s_ns, c_ns))| format_single(rec, res, s_ns, c_ns, 0))
                .collect()
        } else {
            batch
                .par_iter()
                .map_init(
                    || (SeedScratch::new(), ext_opts.scratch()),
                    |(s_scratch, e_scratch), rec| {
                        let (res, s_ns, c_ns, e_ns) = align_read_on_shard(
                            &idx,
                            rec,
                            &seed_params,
                            align_opts,
                            s_scratch,
                            e_scratch,
                        );
                        format_single(rec, res, s_ns, c_ns, e_ns)
                    },
                )
                .collect()
        };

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
    all_sent.store(true, Ordering::SeqCst);
    drop(tx_out);
    let _ = reader_handle.join();
    writer_handle
        .join()
        .map_err(|_| io::Error::new(io::ErrorKind::Other, "output writer thread panicked"))??;

    let wall_s = t_map.elapsed().as_secs_f64();
    let n_mbp = total_bases as f64 / 1e6;
    if let Some(seeder) = &gpu_seeder {
        eprintln!(
            "[tagalign align] GPU Move-TAG Seed stats: {}",
            seeder.summary()
        );
        seeder.shutdown();
    }
    if let Some(broker) = &gpu_broker {
        let (gpu_tasks, gpu_batches) = broker.stats();
        let avg_b = if gpu_batches > 0 {
            gpu_tasks as f64 / gpu_batches as f64
        } else {
            0.0
        };
        eprintln!(
            "[tagalign align] GPU Gotoh stats: tasks={} batches={} avg_batch={:.1} gpu_secs={:.2}s ({})",
            gpu_tasks,
            gpu_batches,
            avg_b,
            broker.gpu_secs(),
            broker.breakdown()
        );
        broker.shutdown();
    }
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

    Ok(AlignSummary { reads: total_reads, mapped: mapped_reads, bases: total_bases })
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

/// Candidate chromosomes of one read, and the thread time spent on it per stage.
#[derive(Clone, Copy, Default)]
struct ReadTimes {
    n_cands: usize,
    route_ns: u64,
    seed_ns: u64,
    chain_ns: u64,
    ext_ns: u64,
}

impl ReadTimes {
    fn add(&mut self, seed_ns: u64, chain_ns: u64, ext_ns: u64) {
        self.seed_ns += seed_ns;
        self.chain_ns += chain_ns;
        self.ext_ns += ext_ns;
    }
}

fn route_timed(wgs: &WgsIndex, rec: &crate::dna::FastqRecord) -> ([usize; 8], ReadTimes) {
    let t0 = Instant::now();
    let (cands, n_cands) = wgs.router.route_read(&rec.seq);
    let times = ReadTimes {
        n_cands,
        route_ns: t0.elapsed().as_nanos() as u64,
        ..ReadTimes::default()
    };
    (cands, times)
}

/// Reads that are seeded and chained, ready for batched extension.
struct SeededChunk {
    reads: Vec<crate::dna::FastqRecord>,
    times: Vec<ReadTimes>,
    /// `(read, chromosome shard, chains)`, by read and then by routing rank.
    items: Vec<(usize, usize, PreparedShardAlign)>,
}

/// Route every read, then list `(read, routing rank)` per chromosome, so that one chromosome's
/// index is used at a time and stays in the caches or in GPU memory.
fn group_by_chromosome(
    wgs: &WgsIndex,
    batch: &[crate::dna::FastqRecord],
) -> (Vec<ReadTimes>, Vec<Vec<(usize, usize)>>) {
    let routed: Vec<([usize; 8], ReadTimes)> =
        batch.par_iter().map(|rec| route_timed(wgs, rec)).collect();
    let mut buckets: Vec<Vec<(usize, usize)>> = vec![Vec::new(); wgs.shards.len()];
    for (ri, (cands, times)) in routed.iter().enumerate() {
        for (rank, &ci) in cands[..times.n_cands].iter().enumerate() {
            buckets[ci].push((ri, rank));
        }
    }
    (routed.into_iter().map(|(_, t)| t).collect(), buckets)
}

/// One empty slot per read and candidate chromosome.
fn empty_slots<T>(times: &[ReadTimes]) -> Vec<Vec<Option<T>>> {
    times.iter().map(|t| (0..t.n_cands).map(|_| None).collect()).collect()
}

/// Seed and chain a super-batch one chromosome at a time (on the GPU when `seeder` is given),
/// and hand it back in chunks of `PIPELINE_GPU_BATCH_SIZE` reads.
fn seed_by_chromosome(
    wgs: &WgsIndex,
    batch: Vec<crate::dna::FastqRecord>,
    seed_params: &SeedParams,
    opts: AlignOpts,
    seeder: Option<&gpu::GpuMoveTagSeeder>,
) -> io::Result<Vec<SeededChunk>> {
    let (times, buckets) = group_by_chromosome(wgs, &batch);
    let mut slots: Vec<Vec<Option<(usize, PreparedShardAlign)>>> = empty_slots(&times);
    for (ci, bucket) in buckets.into_iter().enumerate() {
        let shard = &wgs.shards[ci];
        for chunk in bucket.chunks(PIPELINE_GPU_BATCH_SIZE) {
            let prepared: Vec<PreparedShardAlign> = if let Some(seeder) = seeder {
                let reads: Vec<&crate::dna::FastqRecord> =
                    chunk.iter().map(|&(ri, _)| &batch[ri]).collect();
                seed_and_chain_chunk_gpu(shard, &reads, seed_params, opts, seeder)?
            } else {
                chunk
                    .par_iter()
                    .map_init(SeedScratch::new, |scratch, &(ri, _)| {
                        seed_and_chain_on_shard(shard, &batch[ri], seed_params, opts, scratch)
                    })
                    .collect()
            };
            for (&(ri, rank), ps) in chunk.iter().zip(prepared) {
                slots[ri][rank] = Some((ci, ps));
            }
        }
    }

    let mut chunks = Vec::with_capacity(batch.len().div_ceil(PIPELINE_GPU_BATCH_SIZE));
    let (mut reads, mut times, mut slots) = (batch.into_iter(), times.into_iter(), slots.into_iter());
    loop {
        let reads: Vec<_> = reads.by_ref().take(PIPELINE_GPU_BATCH_SIZE).collect();
        if reads.is_empty() {
            return Ok(chunks);
        }
        let items = slots.by_ref().take(reads.len()).collect();
        chunks.push(seeded_chunk(reads, times.by_ref().take(PIPELINE_GPU_BATCH_SIZE).collect(), items));
    }
}

/// Seed and chain on the CPU, read by read (`--no-chrom-grouped`).
fn seed_by_read(
    wgs: &WgsIndex,
    batch: Vec<crate::dna::FastqRecord>,
    seed_params: &SeedParams,
    opts: AlignOpts,
) -> Vec<SeededChunk> {
    let (times, slots) = batch
        .par_iter()
        .map_init(SeedScratch::new, |scratch, rec| {
            let (cands, times) = route_timed(wgs, rec);
            let slots = cands[..times.n_cands]
                .iter()
                .map(|&ci| {
                    let ps = seed_and_chain_on_shard(&wgs.shards[ci], rec, seed_params, opts, scratch);
                    Some((ci, ps))
                })
                .collect();
            (times, slots)
        })
        .unzip();
    vec![seeded_chunk(batch, times, slots)]
}

fn seeded_chunk(
    reads: Vec<crate::dna::FastqRecord>,
    mut times: Vec<ReadTimes>,
    slots: Vec<Vec<Option<(usize, PreparedShardAlign)>>>,
) -> SeededChunk {
    let mut items = Vec::with_capacity(reads.len() * 2);
    for (ri, slots) in slots.into_iter().enumerate() {
        for (ci, ps) in slots.into_iter().flatten() {
            times[ri].add(ps.seed_ns, ps.chain_ns, 0);
            items.push((ri, ci, ps));
        }
    }
    SeededChunk { reads, times, items }
}

/// Align a super-batch on the CPU, one chromosome at a time.
fn align_by_chromosome(
    wgs: &WgsIndex,
    batch: &[crate::dna::FastqRecord],
    seed_params: &SeedParams,
    opts: AlignOpts,
    ext: ExtendOpts,
) -> Vec<(Vec<(usize, ShardAlignResult)>, ReadTimes)> {
    let (mut times, buckets) = group_by_chromosome(wgs, batch);
    let mut slots: Vec<Vec<Option<(usize, ShardAlignResult)>>> = empty_slots(&times);
    for (ci, bucket) in buckets.into_iter().enumerate() {
        let aligned: Vec<(ShardAlignResult, u64, u64, u64)> = bucket
            .par_iter()
            .map_init(
                || (SeedScratch::new(), ext.scratch()),
                |(s, e), &(ri, _)| {
                    align_read_on_shard(&wgs.shards[ci], &batch[ri], seed_params, opts, s, e)
                },
            )
            .collect();
        for ((ri, rank), (res, s_ns, c_ns, e_ns)) in bucket.into_iter().zip(aligned) {
            times[ri].add(s_ns, c_ns, e_ns);
            slots[ri][rank] = Some((ci, res));
        }
    }
    slots
        .into_iter()
        .map(|s| s.into_iter().flatten().collect())
        .zip(times)
        .collect()
}

fn cmd_align_wgs(args: &[String], full_cmd: &str) -> io::Result<AlignSummary> {
    let mut wgs_path: Option<PathBuf> = None;
    let mut reads_path: Option<PathBuf> = None;
    let mut threads: usize = default_threads();
    let mut preset = Preset::Hifi;
    let mut stride_override: Option<usize> = None;
    let mut out_fmt: Option<String> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut sample: Option<String> = None;
    let mut check_ref: Option<PathBuf> = None;
    let mut two_piece = true;
    let mut polish = true;
    let mut emit_md = false;
    let mut use_m_cigar = false;
    let mut copy_comment = false;
    let mut use_gpu = false;
    let mut use_gpu_seed = true;
    let mut chrom_grouped = true;
    let mut super_batch = PIPELINE_CHROM_SUPER_BATCH;
    let mut gpu_lanes = PIPELINE_GPU_LANES;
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
                out_fmt = Some(next_arg(args, &mut i, "--format").to_ascii_lowercase());
            }
            "-o" | "--out" => {
                out_path = Some(PathBuf::from(next_arg(args, &mut i, "--out")));
            }
            "--sample" => {
                sample = Some(next_arg(args, &mut i, "--sample").to_string());
            }
            "--ref" => {
                check_ref = Some(PathBuf::from(next_arg(args, &mut i, "--ref")));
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
            "--gpu" => {
                use_gpu = true;
            }
            "--no-gpu-seed" => {
                use_gpu_seed = false;
            }
            "--chrom-grouped" => {
                chrom_grouped = true;
            }
            "--no-chrom-grouped" => {
                chrom_grouped = false;
            }
            "--super-batch" => {
                let v = next_arg(args, &mut i, "--super-batch");
                super_batch = parse_usize_arg(v, "--super-batch").max(256);
            }
            "--gpu-lanes" => {
                let v = next_arg(args, &mut i, "--gpu-lanes");
                gpu_lanes = parse_usize_arg(v, "--gpu-lanes").max(1);
            }
            other => cli_err(&format!("unknown argument '{}' for align-wgs", other)),
        }
        i += 1;
    }

    let wgs_path = wgs_path.unwrap_or_else(|| cli_err("--wgs is required for align-wgs"));
    let reads_path = reads_path.unwrap_or_else(|| cli_err("--reads is required for align-wgs"));
    let (emit_sam, out) = align_output(out_fmt.as_deref(), out_path);
    let all_sent = Arc::new(AtomicBool::new(false));
    let rg_raw = read_group_arg(rg_raw, sample.as_deref(), preset);
    let rg_parsed = rg_raw.as_deref().map(parse_rg_arg);
    let rg_line = rg_parsed.as_ref().map(|(l, _)| l.as_str());
    let rg_id = rg_parsed.as_ref().map(|(_, id)| id.as_str());

    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()
        .map_err(|e| io::Error::new(io::ErrorKind::Other, format!("thread pool error: {}", e)))?;

    let t_load = Instant::now();
    let wgs = WgsIndex::load(&wgs_path)?;
    let use_chrom_grouped = chrom_grouped && !wgs.shards.is_empty();
    let mut seed_params = SeedParams::from_preset(preset);
    if let Some(st) = stride_override {
        seed_params.stride = st;
    }
    let score_params = ScoreParams::from_preset(preset);
    let gpu_broker = if use_gpu {
        if !two_piece {
            eprintln!("[tagalign align-wgs] Note: --gpu requires two-piece gap model; running CPU single-piece gap.");
            None
        } else {
            eprintln!(
                "[tagalign align-wgs] GPU Gotoh broker enabled (backend={})",
                if gpu::cuda_compiled() { "CUDA" } else { "CPU-fallback (rebuild with --features cuda for NVIDIA GPU)" }
            );
            Some(gpu::GpuGotohBroker::start(score_params, 64, threads))
        }
    } else {
        None
    };
    let gpu_seeder = if gpu_broker.is_some() && use_gpu_seed && use_chrom_grouped {
        Some(gpu::GpuMoveTagSeeder::new())
    } else {
        None
    };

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
        b_walks += s.graph.walk_bytes();
        b_offs += s.graph.offset_bytes();
        b_hckpts += (s.graph.hap_ckpt_data.len() * std::mem::size_of::<crate::gfa::RefHapCkpt>()) as u64;
    }
    let gib = (1024.0_f64).powi(3);
    let b_tot = b_rows + b_kmer + b_ckpts + b_nodes + b_seqs + b_walks + b_offs + b_hckpts;
    eprintln!(
        "[tagalign align-wgs] Loaded {} zero-copy mmap chrom shards ({:.2} Mb ref, {} Move-TAG rows, router w={}) in {:.4}s | preset={} stride={} supp={} sec={} gpu={} gpu_seed={} chrom_grouped={} super_batch={}",
        wgs.shards.len(),
        total_ref_mb,
        total_rows,
        wgs.router.window_w,
        t_load.elapsed().as_secs_f64(),
        preset.as_str(),
        seed_params.stride,
        align_opts.emit_supplementary,
        align_opts.max_secondary,
        gpu_broker.is_some(),
        gpu_seeder.is_some(),
        use_chrom_grouped,
        if use_chrom_grouped { super_batch } else { if gpu_broker.is_some() { PIPELINE_GPU_BATCH_SIZE } else { PIPELINE_BATCH_SIZE } },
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
    let contigs: Vec<(&str, u32)> = wgs
        .chrom_names
        .iter()
        .zip(wgs.shards.iter())
        .filter(|(n, _)| !is_decoy_chrom(n))
        .map(|(n, s)| (n.as_str(), s.graph.ref_len))
        .collect();
    if let Some(reference) = &check_ref {
        run::check_reference(&contigs, reference)?;
    }
    let reader = FastqReader::open(&reads_path)?;
    let header = emit_sam.then(|| format_sam_header_with_rg(&contigs, rg_line, Some(full_cmd)));

    let (rx_batches, reader_handle) = if use_chrom_grouped {
        spawn_fastq_reader_bounded(reader, super_batch, 1)
    } else {
        let batch_sz = if gpu_broker.is_some() {
            PIPELINE_GPU_BATCH_SIZE
        } else {
            PIPELINE_BATCH_SIZE
        };
        spawn_fastq_reader(reader, batch_sz)
    };
    let (tx_out, writer_handle) = spawn_writer(header, out, Arc::clone(&all_sent));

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

    let ext_opts = ExtendOpts {
        two_piece,
        score: score_params,
        polish,
        emit_md,
    };
    // Turn a read's results on its candidate chromosomes into output records.
    let format_wgs_read = |rec: &crate::dna::FastqRecord,
                           results: Vec<(usize, ShardAlignResult)>,
                           times: ReadTimes|
     -> (String, ReadStat) {
        let mut stat = ReadStat {
            bases: rec.seq.len() as u64,
            multi_routed: (times.n_cands > 1) as u64,
            zero_vote: (times.n_cands == 0) as u64,
            ext_attempts: results.iter().map(|(_, r)| r.ext_attempts).sum(),
            ext_failed: results.iter().map(|(_, r)| r.ext_failed).sum(),
            mapq_reversed: results.iter().filter(|(_, r)| r.mapq_reversed).count() as u64,
            route_ns: times.route_ns,
            seed_ns: times.seed_ns,
            chain_ns: times.chain_ns,
            ext_ns: times.ext_ns,
            ..ReadStat::default()
        };
        let mut shard_hits: Vec<(usize, ShardAlignResult)> =
            results.into_iter().filter(|(_, r)| r.primary.is_some()).collect();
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
            stat.unmapped_no_hit = 1;
            return (line, stat);
        }

        // Select highest-scoring chromosome shard as primary
        let mut win_pos = 0usize;
        for k in 1..shard_hits.len() {
            let a_cur = shard_hits[k].1.primary.as_ref().unwrap();
            let a_win = shard_hits[win_pos].1.primary.as_ref().unwrap();
            if (a_cur.rank_score(), a_cur.aln_score) > (a_win.rank_score(), a_win.aln_score) {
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
            stat.decoy_absorbed = 1;
            return (line, stat);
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
        let prim_rank = primary.rank_score();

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
                    let other_rank = other_aln.rank_score();
                    second_overlap_score = second_overlap_score.max(other_rank);
                    if (prim_rank - other_rank).max(0) * 20 <= prim_rank.max(1) {
                        n_cross_close += 1;
                    }
                    if !other_is_decoy
                        && align_opts.max_secondary > 0
                        && other_rank >= (prim_rank * 80) / 100
                        && win_res.secondaries.len() + cross_secs.len() < align_opts.max_secondary
                    {
                        cross_secs.push((ci, other_aln));
                    }
                }
            }
        }

        if second_overlap_score > i64::MIN {
            let cross_mq = calibrate_paralog_mapq(
                prim_rank,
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
        stat.mapped = 1;
        stat.supps = total_supps;
        (line, stat)
    };

    // Add up one batch and pass its records on. Returns false when the output was closed.
    let mut tally = |batch_out: Vec<(String, ReadStat)>| -> bool {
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
        tx_out.send(lines).is_ok()
    };

    if let Some(broker) = &gpu_broker {
        // Three things overlap: seeding of the next super-batch, extension and SAM formatting
        // of `gpu_lanes` chunks, and the writer. Output keeps the input order.
        let seeder = gpu_seeder.as_deref();
        let seed_batch = |batch| {
            if use_chrom_grouped {
                seed_by_chromosome(&wgs, batch, &seed_params, align_opts, seeder)
            } else {
                Ok(seed_by_read(&wgs, batch, &seed_params, align_opts))
            }
        };
        let finish_chunk = |chunk: SeededChunk| -> io::Result<(Vec<(String, ReadStat)>, FinishTimes)> {
            let SeededChunk { reads, times, items } = chunk;
            let (results, t) = finish_batch(
                &reads, &wgs.shards, items, &seed_params, align_opts, ext_opts, broker,
            )?;
            let mut per_read: Vec<Vec<(usize, ShardAlignResult)>> = Vec::new();
            per_read.resize_with(reads.len(), Vec::new);
            for (ri, ci, res) in results {
                per_read[ri].push((ci, res));
            }
            let out = reads
                .par_iter()
                .zip(per_read)
                .zip(times)
                .map(|((rec, results), times)| format_wgs_read(rec, results, times))
                .collect();
            Ok((out, t))
        };
        let mut finish_times = FinishTimes::default();
        thread::scope(|scope| -> io::Result<()> {
            let (tx_seeded, rx_seeded) = mpsc::sync_channel::<(usize, io::Result<SeededChunk>)>(
                super_batch.div_ceil(PIPELINE_GPU_BATCH_SIZE),
            );
            let (tx_done, rx_done) = mpsc::sync_channel(gpu_lanes);
            scope.spawn(move || {
                let mut n_sent = 0usize;
                for batch in rx_batches {
                    let chunks: Vec<io::Result<SeededChunk>> = match batch.and_then(&seed_batch) {
                        Ok(chunks) => chunks.into_iter().map(Ok).collect(),
                        Err(e) => vec![Err(e)],
                    };
                    for chunk in chunks {
                        let failed = chunk.is_err();
                        if tx_seeded.send((n_sent, chunk)).is_err() || failed {
                            return;
                        }
                        n_sent += 1;
                    }
                }
            });
            // Only the lanes hold the receiver, so when they stop, the seeding thread does too.
            let rx_seeded = Arc::new(Mutex::new(rx_seeded));
            for _ in 0..gpu_lanes {
                let (rx_seeded, tx_done) = (Arc::clone(&rx_seeded), tx_done.clone());
                let finish_chunk = &finish_chunk;
                scope.spawn(move || loop {
                    let next = rx_seeded.lock().unwrap().recv();
                    let Ok((n, chunk)) = next else { return };
                    if tx_done.send((n, chunk.and_then(finish_chunk))).is_err() {
                        return;
                    }
                });
            }
            drop((rx_seeded, tx_done));

            let mut early = std::collections::BTreeMap::new();
            let mut next = 0usize;
            for (n, done) in rx_done {
                early.insert(n, done?);
                while let Some((out, t)) = early.remove(&next) {
                    next += 1;
                    finish_times.extend_ns += t.extend_ns;
                    finish_times.decide_ns += t.decide_ns;
                    if !tally(out) {
                        return Ok(());
                    }
                }
            }
            Ok(())
        })?;
        ext_ns += finish_times.extend_ns + finish_times.decide_ns;
        eprintln!(
            "[tagalign align-wgs] GPU lanes: {} | summed lane time: extend={:.2}s rank_and_rescue={:.2}s",
            gpu_lanes,
            finish_times.extend_ns as f64 / 1e9,
            finish_times.decide_ns as f64 / 1e9,
        );
    } else {
        for batch in rx_batches {
            let batch = batch?;
            let batch_out = if use_chrom_grouped {
                align_by_chromosome(&wgs, &batch, &seed_params, align_opts, ext_opts)
                    .into_par_iter()
                    .zip(&batch)
                    .map(|((results, times), rec)| format_wgs_read(rec, results, times))
                    .collect()
            } else {
                batch
                    .par_iter()
                    .map_init(
                        || (SeedScratch::new(), ext_opts.scratch()),
                        |(s_scratch, e_scratch), rec| {
                            let (cands, mut times) = route_timed(&wgs, rec);
                            let mut results = Vec::with_capacity(times.n_cands);
                            for &ci in &cands[..times.n_cands] {
                                let (res, s_ns, c_ns, e_ns) = align_read_on_shard(
                                    &wgs.shards[ci],
                                    rec,
                                    &seed_params,
                                    align_opts,
                                    s_scratch,
                                    e_scratch,
                                );
                                times.add(s_ns, c_ns, e_ns);
                                results.push((ci, res));
                            }
                            format_wgs_read(rec, results, times)
                        },
                    )
                    .collect()
            };
            if !tally(batch_out) {
                break;
            }
        }
    }
    all_sent.store(true, Ordering::SeqCst);
    drop(tx_out);
    let _ = reader_handle.join();
    writer_handle
        .join()
        .map_err(|_| io::Error::new(io::ErrorKind::Other, "output writer thread panicked"))??;

    let wall_s = t_map.elapsed().as_secs_f64();
    let n_mbp = total_bases as f64 / 1e6;
    if let Some(seeder) = &gpu_seeder {
        eprintln!(
            "[tagalign align-wgs] GPU Move-TAG Seed stats: {}",
            seeder.summary()
        );
        seeder.shutdown();
    }
    if let Some(broker) = &gpu_broker {
        let (gpu_tasks, gpu_batches) = broker.stats();
        let avg_b = if gpu_batches > 0 {
            gpu_tasks as f64 / gpu_batches as f64
        } else {
            0.0
        };
        eprintln!(
            "[tagalign align-wgs] GPU Gotoh stats: tasks={} batches={} avg_batch={:.1} gpu_secs={:.2}s ({})",
            gpu_tasks,
            gpu_batches,
            avg_b,
            broker.gpu_secs(),
            broker.breakdown()
        );
        broker.shutdown();
    }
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

    Ok(AlignSummary { reads: total_reads, mapped: mapped_reads, bases: total_bases })
}
