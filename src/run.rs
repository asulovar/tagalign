//! `tagalign run`: reads to a sorted BAM file and a VCF file in one command.

use std::collections::{BTreeMap, HashMap};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::time::Instant;

use crate::bam::RegionFilter;
use crate::call::{CallConfig, Device, Sex};
use crate::download::{self, Role};
use crate::seed::Preset;
use crate::{cli_err, next_arg, AlignSummary};

pub const HELP: &str = "\
Align reads and call variants in one step: reads in, a sorted BAM file and a VCF file out.

Usage:
  tagalign run --reads <reads> --index <index> --out <DIR> [options]

Required:
  -r, --reads <FILE>    FASTQ, FASTA or BAM, optionally gzipped; a web or cloud address
                        (https://, s3://, gs://); or a run accession (SRR, ERR, DRR)
  -i, --index <INDEX>   A downloaded index by name (grch38, chm13; see 'tagalign download'),
                        or an index file (.wgs or .tidx)
  -o, --out <DIR>       Folder for the results; created if needed

Options:
      --ref <FILE>      Reference genome FASTA of the index. Needed with an index file;
                        a downloaded index brings its own
      --sample <NAME>   Sample name, used in the BAM, the VCF and the file names
                        [the name of the --out folder]
  -x, --preset <P>      Read type: hifi, ont or ont-duplex [hifi]
  -t, --threads <N>     Worker threads [all available cores]
      --gpu             Align on an NVIDIA GPU (needs a build with --features cuda)
      --device <D>      Where the SNP and indel networks run: gpu, cpu or auto [auto]
                        (see 'tagalign call --help')
      --sex <SEX>       male, female or auto: how X and Y are called [auto, from the
                        SNPs on X]
      --par <BED>       Pseudoautosomal regions on X and Y [built in for GRCh38 and
                        T2T-CHM13v2.0]
      --region <REG>    Call variants in chrom or chrom:start-end only
      --models <DIR>    Use your own SNP and indel models from this folder [built in]
      --ref-name <NAME> Reference name to write (single .tidx index only)
  -h, --help            Show this help and exit

Results, for --sample NA12345:
  <DIR>/NA12345.bam            Sorted alignments, with index (.bai)
  <DIR>/NA12345.vcf.gz         SNPs, indels, tandem repeats and structural variants, with
                               index (.tbi)
  <DIR>/NA12345.summary.json   Reads aligned, variants per class and time per step

If the BAM file is already there, alignment is skipped and only the variants are called.

Example:
  tagalign run --reads sample.fastq.gz -x hifi --index grch38 --out sample";

/// Sequence names and lengths of a FASTA file, from its `.fai` index if there is one.
pub fn reference_lengths(path: &Path) -> io::Result<HashMap<String, u64>> {
    let cannot = |e: io::Error| {
        io::Error::new(e.kind(), format!("cannot read reference FASTA '{}': {e}", path.display()))
    };
    let mut lengths = HashMap::new();
    if let Ok(fai) = fs::read_to_string(format!("{}.fai", path.display())) {
        for line in fai.lines() {
            let mut cols = line.split('\t');
            if let (Some(name), Some(Ok(len))) = (cols.next(), cols.next().map(str::parse)) {
                lengths.insert(name.to_string(), len);
            }
        }
        if !lengths.is_empty() {
            return Ok(lengths);
        }
    }
    let mut file = BufReader::with_capacity(1 << 20, File::open(path).map_err(cannot)?);
    let is_gzip = file.fill_buf().map_err(cannot)?.starts_with(&[0x1f, 0x8b]);
    let mut text: Box<dyn BufRead> = if is_gzip {
        Box::new(BufReader::with_capacity(1 << 20, flate2::bufread::MultiGzDecoder::new(file)))
    } else {
        Box::new(file)
    };
    let (mut line, mut name) = (Vec::new(), None);
    loop {
        line.clear();
        if text.read_until(b'\n', &mut line).map_err(cannot)? == 0 {
            return Ok(lengths);
        }
        let bases = line.trim_ascii_end();
        if let Some(header) = bases.strip_prefix(b">") {
            let header = String::from_utf8_lossy(header);
            name = header.split_whitespace().next().map(str::to_string);
            name.clone().map(|n| lengths.insert(n, 0));
        } else if let Some(len) = name.as_ref().and_then(|n| lengths.get_mut(n)) {
            *len += bases.len() as u64;
        }
    }
}

/// The last part of a pangenome path name ("GRCh38#0#chr20" gives "chr20") when the reference
/// holds that part and not the whole name.
pub fn plain_reference_name(indexed: &str, reference: &Path) -> io::Result<Option<String>> {
    let Some((_, plain)) = indexed.rsplit_once('#') else {
        return Ok(None);
    };
    let lengths = reference_lengths(reference)?;
    Ok((!lengths.contains_key(indexed) && lengths.contains_key(plain)).then(|| plain.to_string()))
}

/// Stop before the alignment when the reference is not the one the index was built from.
pub fn check_reference(contigs: &[(&str, u32)], reference: &Path) -> io::Result<()> {
    let lengths = reference_lengths(reference)?;
    let mismatch = |msg: String| {
        let advice = "give the reference genome that the index was built from";
        io::Error::new(io::ErrorKind::InvalidInput, format!("{msg}; {advice}"))
    };
    let mut shared = 0;
    for &(name, len) in contigs {
        match lengths.get(name) {
            Some(&in_fasta) if in_fasta != len as u64 => {
                return Err(mismatch(format!(
                    "'{name}' has {len} bases in the index but {in_fasta} in '{}'",
                    reference.display()
                )));
            }
            Some(_) => shared += 1,
            None => {}
        }
    }
    if shared == 0 {
        return Err(mismatch(format!("no sequence of the index is in '{}'", reference.display())));
    }
    Ok(())
}

/// Passing records of a VCF file per class of variant.
fn count_variants(vcf: &Path) -> io::Result<BTreeMap<&'static str, u64>> {
    let file = BufReader::new(File::open(vcf)?);
    let text = BufReader::with_capacity(1 << 20, flate2::bufread::MultiGzDecoder::new(file));
    let mut counts = BTreeMap::new();
    for line in text.lines() {
        let line = line?;
        let cols: Vec<&str> = line.splitn(9, '\t').collect();
        if line.starts_with('#') || cols.len() < 8 || cols[6] != "PASS" {
            continue;
        }
        let info = |key: &str| cols[7].split(';').find_map(|f| f.strip_prefix(key));
        let class = match info("SVCLASS=").or(info("SVTYPE=")) {
            None if cols[3].len() == 1 && cols[4].split(',').all(|a| a.len() == 1) => "snps",
            None => "indels",
            Some(c) if c.starts_with("STR_") || c.starts_with("VNTR_") => "tandem_repeats",
            Some("DUP_TANDEM" | "DUP") => "duplications",
            Some("NOVEL_INS" | "INS") => "insertions",
            Some("DEL" | "SPLIT_DEL") => "deletions",
            Some("INV") => "inversions",
            Some("BND") => "breakends",
            Some(_) => "complex",
        };
        *counts.entry(class).or_insert(0) += 1;
    }
    Ok(counts)
}

fn json_text(text: &str) -> String {
    let mut out = String::from("\"");
    for c in text.chars() {
        match c {
            '"' | '\\' => out.extend(['\\', c]),
            c if c.is_control() => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out + "\""
}

struct Summary<'a> {
    sample: &'a str,
    preset: Preset,
    reads: Option<AlignSummary>,
    variants: BTreeMap<&'static str, u64>,
    /// Seconds for the alignment (if it ran), the calling and everything.
    seconds: (Option<f64>, f64, f64),
    files: [&'a Path; 2],
}

impl Summary<'_> {
    fn to_json(&self) -> String {
        let mut out = format!(
            "{{\n  \"tagalign_version\": {},\n  \"sample\": {},\n  \"preset\": {},\n",
            json_text(env!("TAGALIGN_VERSION")),
            json_text(self.sample),
            json_text(self.preset.as_str())
        );
        if let Some(r) = self.reads {
            out += &format!(
                "  \"reads\": {{\"total\": {}, \"aligned\": {}, \"bases\": {}}},\n",
                r.reads, r.mapped, r.bases
            );
        }
        let variants: Vec<String> = self.variants.iter().map(|(k, n)| format!("\"{k}\": {n}")).collect();
        out += &format!("  \"passing_variants\": {{{}}},\n", variants.join(", "));
        let align = self.seconds.0.map_or(String::new(), |s| format!("\"align\": {s:.1}, "));
        out += &format!(
            "  \"seconds\": {{{align}\"call\": {:.1}, \"total\": {:.1}}},\n",
            self.seconds.1, self.seconds.2
        );
        let [bam, vcf] = self.files.map(|p| json_text(&p.to_string_lossy()));
        out + &format!("  \"bam\": {bam},\n  \"vcf\": {vcf}\n}}\n")
    }
}

pub fn cmd_run(args: &[String], full_cmd: &str) -> io::Result<()> {
    let (mut reads, mut index, mut reference, mut out_dir) = (None, None, None, None);
    let (mut sample, mut ref_name, mut threads, mut gpu) = (None, None, None, false);
    let mut preset = Preset::Hifi;
    let mut call = CallConfig::default();
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "--help" => crate::help_exit("run"),
            "-r" | "--reads" => reads = Some(next_arg(args, &mut i, "--reads").to_string()),
            "-i" | "--index" => index = Some(next_arg(args, &mut i, "--index").to_string()),
            "--ref" => reference = Some(next_arg(args, &mut i, "--ref").to_string()),
            "-o" | "--out" => out_dir = Some(PathBuf::from(next_arg(args, &mut i, "--out"))),
            "--sample" => sample = Some(next_arg(args, &mut i, "--sample").to_string()),
            "--ref-name" => ref_name = Some(next_arg(args, &mut i, "--ref-name").to_string()),
            "-x" | "--preset" => preset = crate::parse_preset_arg(next_arg(args, &mut i, "--preset")),
            "-t" | "--threads" => {
                threads = Some(crate::parse_usize_arg(next_arg(args, &mut i, "--threads"), "--threads").max(1));
            }
            "--gpu" => gpu = true,
            "--region" => {
                let v = next_arg(args, &mut i, "--region");
                call.region = Some(RegionFilter::parse(v).unwrap_or_else(|e| cli_err(&e)));
            }
            "--models" => call.models_dir = Some(next_arg(args, &mut i, "--models").into()),
            "--sex" => {
                call.sex = match next_arg(args, &mut i, "--sex") {
                    "auto" => None,
                    "male" => Some(Sex::Male),
                    "female" => Some(Sex::Female),
                    v => cli_err(&format!("unknown --sex '{}' (expected auto, male or female)", v)),
                };
            }
            "--par" => call.par_bed = Some(next_arg(args, &mut i, "--par").into()),
            "--device" => {
                let v = next_arg(args, &mut i, "--device");
                call.device = Device::parse(v).unwrap_or_else(|| {
                    cli_err(&format!("unknown device '{}' (expected auto, gpu or cpu)", v))
                });
            }
            other => cli_err(&format!("unknown argument '{}' for run", other)),
        }
        i += 1;
    }
    let reads = reads.unwrap_or_else(|| cli_err("--reads is required for run"));
    let index = index.unwrap_or_else(|| cli_err("--index is required for run"));
    let out_dir = out_dir.unwrap_or_else(|| cli_err("--out is required for run"));
    let threads = threads.unwrap_or_else(crate::default_threads);

    let index_path = download::named(&index, Role::Index)?;
    let ref_path = match (&reference, &index_path) {
        (Some(r), _) => download::named(r, Role::Reference)?.unwrap_or_else(|| PathBuf::from(r)),
        (None, Some(_)) => download::named(&index, Role::Reference)?.unwrap(),
        (None, None) => cli_err("--ref is required for run when --index is a file"),
    };
    let index_path = index_path.unwrap_or_else(|| PathBuf::from(&index));
    let sample = match sample {
        Some(s) => s,
        None => fs::canonicalize(&out_dir)
            .ok()
            .or_else(|| Some(std::env::current_dir().ok()?.join(&out_dir)))
            .and_then(|p| Some(p.file_name()?.to_string_lossy().into_owned()))
            .unwrap_or_else(|| cli_err("give --sample: the --out folder has no name to use")),
    };
    if sample.contains(['/', '\\']) || sample.starts_with('.') {
        cli_err(&format!("invalid --sample '{}': it is used in file names", sample));
    }
    if let Some(dir) = call.models_dir.as_deref().filter(|d| !d.is_dir()) {
        cli_err(&format!("--models '{}' is not a folder", dir.display()));
    }

    fs::create_dir_all(&out_dir)
        .map_err(|e| io::Error::new(e.kind(), format!("cannot create '{}': {e}", out_dir.display())))?;
    let file = |ending: &str| out_dir.join(format!("{sample}.{ending}"));
    let (bam, vcf, summary_path) = (file("bam"), file("vcf.gz"), file("summary.json"));
    let t0 = Instant::now();

    let mut align_stats = None;
    let bai = PathBuf::from(format!("{}.bai", bam.display()));
    if bam.is_file() && bai.is_file() {
        eprintln!(
            "[tagalign run] {} is already there: not aligning again (delete it to align again)",
            bam.display()
        );
    } else {
        let mut align: Vec<String> = ["--index", &index_path.to_string_lossy(), "--reads", &reads]
            .map(str::to_string)
            .to_vec();
        align.extend(["-x", preset.as_str(), "-t", &threads.to_string(), "--MD"].map(str::to_string));
        align.extend(["--sample", &sample, "--ref", &ref_path.to_string_lossy()].map(str::to_string));
        align.extend(["-o".to_string(), bam.to_string_lossy().into_owned()]);
        if let Some(name) = ref_name {
            align.extend(["--ref-name".to_string(), name]);
        }
        if gpu {
            align.push("--gpu".to_string());
        }
        eprintln!("[tagalign run] step 1 of 2: aligning to {}", bam.display());
        let stats = match crate::reroute_align_args(&align, false) {
            Some(whole_genome) => crate::cmd_align_wgs(&whole_genome, full_cmd),
            None => crate::cmd_align(&align, full_cmd),
        }?;
        align_stats = Some((stats, t0.elapsed().as_secs_f64()));
    }

    eprintln!("[tagalign run] step 2 of 2: calling variants into {}", vcf.display());
    let t_call = Instant::now();
    call.bam_path = bam.clone();
    call.ref_path = ref_path;
    call.out_path = Some(vcf.clone());
    call.preset = preset;
    call.sample_name = sample.clone();
    call.threads = threads;
    call.min_sv_len = 30;
    crate::call::run_call(&call)?;

    let summary = Summary {
        sample: &sample,
        preset,
        reads: align_stats.map(|(stats, _)| stats),
        variants: count_variants(&vcf)?,
        seconds: (align_stats.map(|(_, s)| s), t_call.elapsed().as_secs_f64(), t0.elapsed().as_secs_f64()),
        files: [&bam, &vcf],
    };
    fs::write(&summary_path, summary.to_json())?;
    eprintln!("[tagalign run] done in {:.0}s: {}", summary.seconds.2, summary_path.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_reference_is_checked_with_and_without_fai() {
        let dir = std::env::temp_dir().join(format!("tagalign_run_{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("r.fa");
        fs::write(&fasta, ">c1 first\nACGT\nAC\n>c2\nA\n").unwrap();
        let lengths = reference_lengths(&fasta).unwrap();
        assert_eq!((lengths["c1"], lengths["c2"], lengths.len()), (6, 1, 2));
        assert!(check_reference(&[("c1", 6), ("decoy", 9)], &fasta).is_ok());
        let wrong_length = check_reference(&[("c1", 7)], &fasta).unwrap_err().to_string();
        assert!(wrong_length.contains("7 bases in the index but 6"), "{wrong_length}");
        assert!(check_reference(&[("chr1", 6)], &fasta).is_err());
        fs::write(dir.join("r.fa.fai"), "c1\t7\t10\t4\t5\n").unwrap();
        assert!(check_reference(&[("c1", 7)], &fasta).is_ok());
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn test_summary_is_json() {
        let variants = BTreeMap::from([("snps", 3), ("tandem_repeats", 1)]);
        let (bam, vcf) = (Path::new("o/a \"b\".bam"), Path::new("o/a.vcf.gz"));
        let reads = Some(AlignSummary { reads: 9, mapped: 8, bases: 70 });
        let s = Summary { sample: "a", preset: Preset::Ont, reads, variants, seconds: (Some(1.0), 2.0, 3.04), files: [bam, vcf] };
        let json = s.to_json();
        assert!(json.contains("\"reads\": {\"total\": 9, \"aligned\": 8, \"bases\": 70}"), "{json}");
        assert!(json.contains("\"passing_variants\": {\"snps\": 3, \"tandem_repeats\": 1}"));
        assert!(json.contains("\"seconds\": {\"align\": 1.0, \"call\": 2.0, \"total\": 3.0}"));
        assert!(json.contains(r#""bam": "o/a \"b\".bam""#));
    }
}
