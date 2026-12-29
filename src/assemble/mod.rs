//! Stage 2 — `tagalign assemble`: Pangenome-Guided Personalized Diploid Assembly (`hap1.fa` / `hap2.fa`),
//! Closed-Loop Self-Realignment (`In-Loop Flagger`), Breakpoint Surgery, and Joint Pan-Variant Calling.
//!
//! Architecture:
//! - **Module 1 (`mosaic.rs` — LIVE):** Connected-component diploid phasing (honest ROH breaks) +
//!   Walk-Equivalence `O(B*H)` Li-Stephens Viterbi HMM + Exact Shared-Node GFA Stitching +
//!   Anti-Hallucination `min_depth` floor + Pre-Self-Alignment Flagger diagnostics.
//! - **Module 2 & 3A (`self_align.rs` — LIVE):** Native fast 2-haplotype competitive self-realignment
//!   against `(hap1_draft.fa, hap2_draft.fa)` with Round-1 phase-guided symmetry breaking + Round 2+
//!   pure unguided competitive verification, built-in `In-Loop Flagger`, haploid SNP/indel polishing,
//!   and pure-haplotype POA SV surgery!
//! - **Module 4 (`diff_vcf.rs` — LIVE):** `PAV`-style joint diploid assembly-to-reference diff
//!   emitting one 100% mutually consistent phased pan-variant VCF (`1|0`, `0|1`, `1|1`, `1|2` + `PS`)
//!   covering SNPs, indels, catalog-free STRs/VNTRs, and SVs directly from polished `(hap1, hap2)`!

pub mod diff_vcf;
pub mod mosaic;
pub mod self_align;

use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{self, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use crate::bam::{
    has_bai_index, load_alignments_opts, load_fasta, read_bam_contigs, BamRecord, RegionFilter,
};
use crate::gfa::PangenomeGraph;
use crate::index::TagIndex;
use crate::seed::Preset;
use crate::wgs::WgsIndex;

use diff_vcf::{DiffVcfSummary, StreamingVcfWriters};
use mosaic::{
    assemble_mosaic_region, compute_n50, DraftContig, MosaicConfig, MosaicResult, PreFlaggerClass,
};
use self_align::{
    self_align_and_polish_round, self_align_and_polish_round_with_sam, PolishConfig,
    SelfPolishRoundReport,
};

fn is_wgs_file(path: &Path) -> io::Result<bool> {
    let mut head = [0u8; 13];
    let n = File::open(path)?.read(&mut head)?;
    Ok(head[..n].starts_with(b"#TAGIDX05_WGS"))
}

/// Configuration for `tagalign assemble`.
#[derive(Clone, Debug)]
pub struct AssembleConfig {
    pub index_path: PathBuf,
    pub bam_path: PathBuf,
    pub ref_path: Option<PathBuf>,
    pub sample_name: String,
    pub out_dir: PathBuf,
    pub region: Option<RegionFilter>,
    pub preset: Preset,
    pub threads: usize,
    pub emit_self_sam: bool,
    pub mosaic: MosaicConfig,
    pub polish: PolishConfig,
}

impl AssembleConfig {
    pub fn for_preset(preset: Preset) -> Self {
        let mut mosaic = MosaicConfig::default();
        if matches!(preset, Preset::Ont) {
            mosaic.high_div_hn_per_kb = 25.0;
        }
        Self {
            index_path: PathBuf::new(),
            bam_path: PathBuf::new(),
            ref_path: None,
            sample_name: "SAMPLE".to_string(),
            out_dir: PathBuf::new(),
            region: None,
            preset,
            threads: 0,
            emit_self_sam: false,
            mosaic,
            polish: PolishConfig::for_preset(preset),
        }
    }
}

fn write_fasta_contigs_to(w: &mut BufWriter<File>, contigs: &[DraftContig]) -> io::Result<()> {
    for c in contigs {
        writeln!(
            w,
            ">{} chrom={} span={}-{} hap=HP{} block={} len={} switches={} seamless={} mean_dp={:.1}",
            c.name,
            c.chrom,
            c.ref_start,
            c.ref_end,
            c.hap_slot,
            c.block_id,
            c.seq.len(),
            c.n_switches,
            c.n_seamless_switches,
            c.mean_depth
        )?;
        for chunk in c.seq.chunks(80) {
            w.write_all(chunk)?;
            w.write_all(b"\n")?;
        }
    }
    Ok(())
}

/// Exact multi-chromosome aggregator for per-round `SelfPolishRoundReport` telemetry.
struct RoundAgg {
    round: usize,
    elapsed_secs: f64,
    reads_mapped: usize,
    hp1_reads: usize,
    hp2_reads: usize,
    tie_reads: usize,
    med_dp_samples: Vec<f64>,
    tot_matches: u64,
    tot_aln_len: u64,
    perfect_0edit_reads: usize,
    low_edit_reads: usize,
    clipped_ge400bp_reads: usize,
    snps_polished: usize,
    small_indels_polished: usize,
    poa_sv_splices: usize,
    flagger_clean_bins: usize,
    flagger_collapsed_bins: usize,
    flagger_phase_bleed_bins: usize,
    flagger_clip_bins: usize,
    flagger_low_bins: usize,
    flagger_zero_bins: usize,
}

impl RoundAgg {
    fn new(round: usize) -> Self {
        Self {
            round,
            elapsed_secs: 0.0,
            reads_mapped: 0,
            hp1_reads: 0,
            hp2_reads: 0,
            tie_reads: 0,
            med_dp_samples: Vec::new(),
            tot_matches: 0,
            tot_aln_len: 0,
            perfect_0edit_reads: 0,
            low_edit_reads: 0,
            clipped_ge400bp_reads: 0,
            snps_polished: 0,
            small_indels_polished: 0,
            poa_sv_splices: 0,
            flagger_clean_bins: 0,
            flagger_collapsed_bins: 0,
            flagger_phase_bleed_bins: 0,
            flagger_clip_bins: 0,
            flagger_low_bins: 0,
            flagger_zero_bins: 0,
        }
    }

    fn add(&mut self, r: &SelfPolishRoundReport) {
        self.elapsed_secs += r.elapsed_secs;
        self.reads_mapped += r.reads_mapped;
        self.hp1_reads += r.hp1_reads;
        self.hp2_reads += r.hp2_reads;
        self.tie_reads += r.tie_reads;
        if r.median_haploid_dp > 0.0 {
            self.med_dp_samples.push(r.median_haploid_dp);
        }
        self.tot_matches += r.tot_matches;
        self.tot_aln_len += r.tot_aln_len;
        self.perfect_0edit_reads += r.perfect_0edit_reads;
        self.low_edit_reads += r.low_edit_reads;
        self.clipped_ge400bp_reads += r.clipped_ge400bp_reads;
        self.snps_polished += r.snps_polished;
        self.small_indels_polished += r.small_indels_polished;
        self.poa_sv_splices += r.poa_sv_splices;
        self.flagger_clean_bins += r.flagger_clean_bins;
        self.flagger_collapsed_bins += r.flagger_collapsed_bins;
        self.flagger_phase_bleed_bins += r.flagger_phase_bleed_bins;
        self.flagger_clip_bins += r.flagger_clip_bins;
        self.flagger_low_bins += r.flagger_low_bins;
        self.flagger_zero_bins += r.flagger_zero_bins;
    }

    fn finalize(mut self) -> SelfPolishRoundReport {
        self.med_dp_samples
            .sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let med_dp = if self.med_dp_samples.is_empty() {
            0.0
        } else {
            self.med_dp_samples[self.med_dp_samples.len() / 2]
        };
        let id_frac = self.tot_matches as f64 / self.tot_aln_len.max(1) as f64;
        let err_rate = (1.0 - id_frac).max(1e-7);
        let emp_qv = -10.0 * err_rate.log10();
        let tot_bins = (self.flagger_clean_bins
            + self.flagger_collapsed_bins
            + self.flagger_phase_bleed_bins
            + self.flagger_clip_bins
            + self.flagger_low_bins
            + self.flagger_zero_bins)
            .max(1);
        SelfPolishRoundReport {
            round: self.round,
            elapsed_secs: self.elapsed_secs,
            reads_mapped: self.reads_mapped,
            hp1_reads: self.hp1_reads,
            hp2_reads: self.hp2_reads,
            tie_reads: self.tie_reads,
            median_haploid_dp: med_dp,
            tot_matches: self.tot_matches,
            tot_aln_len: self.tot_aln_len,
            identity_pct: 100.0 * id_frac,
            empirical_read_qv: emp_qv,
            perfect_0edit_reads: self.perfect_0edit_reads,
            low_edit_reads: self.low_edit_reads,
            low_edit_le2per10kb_pct: 100.0 * (self.low_edit_reads as f64)
                / (self.reads_mapped.max(1) as f64),
            clipped_ge400bp_reads: self.clipped_ge400bp_reads,
            snps_polished: self.snps_polished,
            small_indels_polished: self.small_indels_polished,
            poa_sv_splices: self.poa_sv_splices,
            flagger_clean_bins: self.flagger_clean_bins,
            flagger_collapsed_bins: self.flagger_collapsed_bins,
            flagger_phase_bleed_bins: self.flagger_phase_bleed_bins,
            flagger_clip_bins: self.flagger_clip_bins,
            flagger_low_bins: self.flagger_low_bins,
            flagger_zero_bins: self.flagger_zero_bins,
            flagger_haploid_clean_pct: 100.0 * (self.flagger_clean_bins as f64) / (tot_bins as f64),
        }
    }
}

/// Streaming output writers + global WGS metrics accumulator shared across all chromosomes.
struct AssembleStreamState {
    w_hp1_draft: BufWriter<File>,
    w_hp2_draft: BufWriter<File>,
    w_mosaic: BufWriter<File>,
    w_pb: BufWriter<File>,
    w_fpre: BufWriter<File>,
    w_hp1_pol: Option<BufWriter<File>>,
    w_hp2_pol: Option<BufWriter<File>>,
    w_finloop: Option<BufWriter<File>>,
    w_sam1_body: Option<BufWriter<File>>,
    w_sam2_body: Option<BufWriter<File>>,
    hp1_sq: Vec<(String, usize)>,
    hp2_sq: Vec<(String, usize)>,
    vcf_writers: Option<StreamingVcfWriters>,
    round_aggs: Vec<RoundAgg>,
    hp1_lens: Vec<usize>,
    hp2_lens: Vec<usize>,
    pb_lens: Vec<usize>,
    total_switches: usize,
    total_seamless: usize,
    alt_hap_bp: usize,
    total_seg_bp: usize,
    total_reads_used: usize,
    phased_reads: usize,
    total_hets: usize,
    total_pbs: usize,
    cut_agree_sum: f64,
    cut_agree_cnt: usize,
    med_dp_samples: Vec<f64>,
    n_clean: usize,
    n_zero: usize,
    n_clip: usize,
    n_collapse: usize,
    n_div: usize,
}

impl AssembleStreamState {
    fn create(
        cfg: &AssembleConfig,
        ref_seqs: Option<&HashMap<String, Vec<u8>>>,
    ) -> io::Result<Self> {
        let w_hp1_draft = BufWriter::new(File::create(cfg.out_dir.join("hap1_draft.fa"))?);
        let w_hp2_draft = BufWriter::new(File::create(cfg.out_dir.join("hap2_draft.fa"))?);

        let mut w_mosaic = BufWriter::new(File::create(cfg.out_dir.join("mosaic_blocks.tsv"))?);
        writeln!(
            w_mosaic,
            "contig\thap\tblock_id\tref_start\tref_end\tdonor_idx\tdonor_hap\thap_start\thap_end\tseq_len\tmean_dp\tmean_hn_per_kb\tseamless_stitch"
        )?;

        let mut w_pb = BufWriter::new(File::create(cfg.out_dir.join("phase_blocks.bed"))?);
        writeln!(
            w_pb,
            "#chrom\tstart\tend\tblock_id\tn_hets\tn_hp1\tn_hp2\tcut_agreement"
        )?;

        let mut w_fpre = BufWriter::new(File::create(cfg.out_dir.join("flagger_pre.bed"))?);
        writeln!(
            w_fpre,
            "#chrom\tstart\tend\tclass\ttotal_dp\thp1_dp\thp2_dp\tdepth_ratio\tclip_reads\tmean_hn_per_kb"
        )?;

        let (w_hp1_pol, w_hp2_pol, w_finloop) = if cfg.polish.rounds > 0 {
            let p1 = BufWriter::new(File::create(cfg.out_dir.join("hap1_polished.fa"))?);
            let p2 = BufWriter::new(File::create(cfg.out_dir.join("hap2_polished.fa"))?);
            let mut fi = BufWriter::new(File::create(cfg.out_dir.join("flagger_inloop.bed"))?);
            writeln!(
                fi,
                "#contig\tstart\tend\thap\tclass\tmean_dp\tdepth_ratio\tclip_reads\thet_psvs\tmean_edit_rate"
            )?;
            (Some(p1), Some(p2), Some(fi))
        } else {
            (None, None, None)
        };

        let (w_sam1_body, w_sam2_body) = if cfg.emit_self_sam && cfg.polish.rounds > 0 {
            (
                Some(BufWriter::with_capacity(
                    1 << 20,
                    File::create(cfg.out_dir.join(".self_hp1.body.sam"))?,
                )),
                Some(BufWriter::with_capacity(
                    1 << 20,
                    File::create(cfg.out_dir.join(".self_hp2.body.sam"))?,
                )),
            )
        } else {
            (None, None)
        };

        let vcf_writers = if let Some(rseqs) = ref_seqs {
            let mut contig_lens: Vec<(String, usize)> =
                rseqs.iter().map(|(k, v)| (k.clone(), v.len())).collect();
            contig_lens.sort_by(|a, b| a.0.cmp(&b.0));
            Some(StreamingVcfWriters::create(
                &cfg.out_dir,
                &contig_lens,
                &cfg.sample_name,
            )?)
        } else {
            None
        };

        let n_aggs = if cfg.polish.rounds > 0 {
            cfg.polish.rounds + 1
        } else {
            0
        };
        let round_aggs = (1..=n_aggs).map(RoundAgg::new).collect();

        Ok(Self {
            w_hp1_draft,
            w_hp2_draft,
            w_mosaic,
            w_pb,
            w_fpre,
            w_hp1_pol,
            w_hp2_pol,
            w_finloop,
            w_sam1_body,
            w_sam2_body,
            hp1_sq: Vec::new(),
            hp2_sq: Vec::new(),
            vcf_writers,
            round_aggs,
            hp1_lens: Vec::new(),
            hp2_lens: Vec::new(),
            pb_lens: Vec::new(),
            total_switches: 0,
            total_seamless: 0,
            alt_hap_bp: 0,
            total_seg_bp: 0,
            total_reads_used: 0,
            phased_reads: 0,
            total_hets: 0,
            total_pbs: 0,
            cut_agree_sum: 0.0,
            cut_agree_cnt: 0,
            med_dp_samples: Vec::new(),
            n_clean: 0,
            n_zero: 0,
            n_clip: 0,
            n_collapse: 0,
            n_div: 0,
        })
    }

    /// Finish polishing, verification, VCF diff, and disk streaming for ONE chromosome
    /// (called right after dropping that chromosome's `.tidx` shard!).
    fn process_chrom_after_mosaic(
        &mut self,
        res: MosaicResult,
        crecs: &[&BamRecord],
        ref_seqs: Option<&HashMap<String, Vec<u8>>>,
        cfg: &AssembleConfig,
        log_prefix: &str,
    ) -> io::Result<()> {
        let mut hp1 = res.hap1_contigs;
        let mut hp2 = res.hap2_contigs;
        let read_hp = res.read_hp;

        // 1. Stream raw Module 1 drafts + metadata
        write_fasta_contigs_to(&mut self.w_hp1_draft, &hp1)?;
        write_fasta_contigs_to(&mut self.w_hp2_draft, &hp2)?;

        for s in &res.segments {
            if s.donor_hap_idx != 0 {
                self.alt_hap_bp += s.seq_len;
            }
            self.total_seg_bp += s.seq_len;
            writeln!(
                self.w_mosaic,
                "{}\tHP{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.3}\t{}",
                s.contig_name,
                s.hap_slot,
                s.block_id,
                s.ref_start,
                s.ref_end,
                s.donor_hap_idx,
                s.donor_hap_name,
                s.hap_start,
                s.hap_end,
                s.seq_len,
                s.mean_depth,
                s.mean_hn_per_kb,
                if s.seamless_node_stitch { 1 } else { 0 }
            )?;
        }

        for pb in &res.phase_blocks {
            self.pb_lens
                .push(pb.ref_end.saturating_sub(pb.ref_start) as usize);
            self.cut_agree_sum += pb.cut_agreement;
            self.cut_agree_cnt += 1;
            writeln!(
                self.w_pb,
                "{}\t{}\t{}\tPB{}\t{}\t{}\t{}\t{:.5}",
                res.chrom,
                pb.ref_start,
                pb.ref_end,
                pb.block_id,
                pb.n_hets,
                pb.n_hp1_reads,
                pb.n_hp2_reads,
                pb.cut_agreement
            )?;
        }

        for fb in &res.flagger_bins {
            match fb.class {
                PreFlaggerClass::CleanHaploid => self.n_clean += 1,
                PreFlaggerClass::ZeroSupport => self.n_zero += 1,
                PreFlaggerClass::BreakpointClip => self.n_clip += 1,
                PreFlaggerClass::CollapsedCandidate => self.n_collapse += 1,
                PreFlaggerClass::HighDivergence => self.n_div += 1,
            }
            writeln!(
                self.w_fpre,
                "{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.2}\t{:.3}\t{}\t{:.3}",
                fb.chrom,
                fb.ref_start,
                fb.ref_end,
                fb.class.as_str(),
                fb.total_dp,
                fb.hp1_dp,
                fb.hp2_dp,
                fb.depth_ratio,
                fb.clip_reads,
                fb.mean_hn_per_kb
            )?;
        }

        self.total_reads_used += res.total_reads_used;
        self.phased_reads += res.phased_reads;
        self.total_hets += res.n_het_anchors;
        self.total_pbs += res.phase_blocks.len();
        if res.median_diploid_dp > 0.0 {
            self.med_dp_samples.push(res.median_diploid_dp);
        }

        // 2. Module 2 & 3A: Closed-Loop Competitive Diploid Self-Realignment + Polish + Verification
        let mut verified_bin_dp: HashMap<String, Vec<f64>> = HashMap::new();
        if cfg.polish.rounds > 0 && !hp1.is_empty() && !crecs.is_empty() {
            for r_idx in 1..=cfg.polish.rounds {
                let hints = if r_idx == 1 {
                    Some(read_hp.as_slice())
                } else {
                    None
                };
                let (rep, _bins) = self_align_and_polish_round(
                    r_idx,
                    &mut hp1,
                    &mut hp2,
                    crecs,
                    hints,
                    &cfg.polish,
                    true,
                );
                eprintln!(
                    "[tagalign assemble]{} Self-Align & Polish Round {}/{} ({:.2}s, {}) | mapped={} (HP1={} HP2={} tie={}) | med_hap_dp={:.1}x | id={:.4}% (QV={:.2}) | 0-edit={} | fixes: {} SNPs, {} indels, {} POA-SVs | Flagger_CLEAN={:.2}% (coll={} bleed={} clip={})",
                    log_prefix,
                    r_idx,
                    cfg.polish.rounds,
                    rep.elapsed_secs,
                    if hints.is_some() { "phase-partition" } else { "unguided" },
                    rep.reads_mapped,
                    rep.hp1_reads,
                    rep.hp2_reads,
                    rep.tie_reads,
                    rep.median_haploid_dp,
                    rep.identity_pct,
                    rep.empirical_read_qv,
                    rep.perfect_0edit_reads,
                    rep.snps_polished,
                    rep.small_indels_polished,
                    rep.poa_sv_splices,
                    rep.flagger_haploid_clean_pct,
                    rep.flagger_collapsed_bins,
                    rep.flagger_phase_bleed_bins,
                    rep.flagger_clip_bins,
                );
                self.round_aggs[r_idx - 1].add(&rep);
            }

            let sam_pair = match (&mut self.w_sam1_body, &mut self.w_sam2_body) {
                (Some(w1), Some(w2)) => Some((w1, w2)),
                _ => None,
            };
            let (vrep, final_inloop_bins) = self_align_and_polish_round_with_sam(
                cfg.polish.rounds + 1,
                &mut hp1,
                &mut hp2,
                crecs,
                None,
                &cfg.polish,
                false,
                sam_pair,
            )?;
            eprintln!(
                "[tagalign assemble]{} Post-Polish Verification ({:.2}s, unguided) | mapped={} (HP1={} HP2={}) | id={:.4}% (QV={:.2}) | 0-edit={} | <=2/10kb={:.2}% | interior_clips>=400bp={} | Flagger_CLEAN={:.2}% (coll={} bleed={} clip={} low={} zero={})",
                log_prefix,
                vrep.elapsed_secs,
                vrep.reads_mapped,
                vrep.hp1_reads,
                vrep.hp2_reads,
                vrep.identity_pct,
                vrep.empirical_read_qv,
                vrep.perfect_0edit_reads,
                vrep.low_edit_le2per10kb_pct,
                vrep.clipped_ge400bp_reads,
                vrep.flagger_haploid_clean_pct,
                vrep.flagger_collapsed_bins,
                vrep.flagger_phase_bleed_bins,
                vrep.flagger_clip_bins,
                vrep.flagger_low_bins,
                vrep.flagger_zero_bins,
            );
            self.round_aggs[cfg.polish.rounds].add(&vrep);

            if let Some(ref mut w1) = self.w_hp1_pol {
                write_fasta_contigs_to(w1, &hp1)?;
            }
            if let Some(ref mut w2) = self.w_hp2_pol {
                write_fasta_contigs_to(w2, &hp2)?;
            }
            if let Some(ref mut fi) = self.w_finloop {
                for b in &final_inloop_bins {
                    verified_bin_dp
                        .entry(b.contig_name.clone())
                        .or_default()
                        .push(b.mean_dp);
                    writeln!(
                        fi,
                        "{}\t{}\t{}\tHP{}\t{}\t{:.2}\t{:.3}\t{}\t{}\t{:.5}",
                        b.contig_name,
                        b.start,
                        b.end,
                        b.hap_slot,
                        b.class.as_str(),
                        b.mean_dp,
                        b.depth_ratio,
                        b.clip_reads,
                        b.het_psv_sites,
                        b.mean_edit_rate
                    )?;
                }
            }
        }

        // 3. Record post-polish contig lengths, @SQ headers & mosaic stitch totals
        for c in &hp1 {
            self.hp1_lens.push(c.seq.len());
            self.hp1_sq.push((c.name.clone(), c.seq.len()));
            self.total_switches += c.n_switches;
            self.total_seamless += c.n_seamless_switches;
        }
        for c in &hp2 {
            self.hp2_lens.push(c.seq.len());
            self.hp2_sq.push((c.name.clone(), c.seq.len()));
            self.total_switches += c.n_switches;
            self.total_seamless += c.n_seamless_switches;
        }

        // 4. Module 4: Stream Joint Phased VCF Diff for this chromosome
        if let (Some(vw), Some(rseqs)) = (&mut self.vcf_writers, ref_seqs) {
            let dp_opt = if verified_bin_dp.is_empty() {
                None
            } else {
                Some(&verified_bin_dp)
            };
            vw.append_contigs(&hp1, &hp2, rseqs, cfg.preset, dp_opt)?;
        }

        Ok(())
    }
}

fn assemble_chrom_graph(
    graph: &PangenomeGraph,
    chrom: &str,
    r_start: u32,
    r_end: u32,
    crecs: &[&BamRecord],
    cfg: &AssembleConfig,
) -> io::Result<MosaicResult> {
    assemble_mosaic_region(graph, chrom, r_start, r_end, crecs, &cfg.mosaic)
}

/// Run `tagalign assemble` (Module 1 Mosaic + Module 2/3A Closed-Loop Polish + Module 4 Joint Phased VCF).
/// Automatically activates **Chromosome-Streaming WGS Mode (`~6-8 GB` peak RAM)** whenever given a
/// `.wgs` manifest + indexed `.bam`/`.bai` with no `--region` restriction!
pub fn run_assemble(cfg: &AssembleConfig) -> io::Result<()> {
    let t0 = Instant::now();
    fs::create_dir_all(&cfg.out_dir)?;

    let is_wgs = is_wgs_file(&cfg.index_path)?;

    // Load target reference sequences upfront if `--ref` is provided so VCF headers get exact `##contig` lengths.
    let ref_seqs: Option<HashMap<String, Vec<u8>>> = if let Some(ref ref_fa) = cfg.ref_path {
        let only_chrom = cfg.region.as_ref().map(|r| r.chrom.as_str());
        Some(load_fasta(ref_fa, only_chrom)?)
    } else {
        None
    };

    let mut state = AssembleStreamState::create(cfg, ref_seqs.as_ref())?;

    if is_wgs && cfg.region.is_none() && has_bai_index(&cfg.bam_path) {
        // =========================================================================
        // NATIVE CHROMOSOME-STREAMING WGS MODE (~6-8 GB peak RAM across 24 chroms!)
        // =========================================================================
        let bam_contigs: HashSet<String> = read_bam_contigs(&cfg.bam_path)?
            .into_iter()
            .map(|c| c.name)
            .collect();
        let shard_entries = WgsIndex::read_manifest_shards(&cfg.index_path)?;
        eprintln!(
            "[tagalign assemble] Chromosome-Streaming WGS mode enabled ({} manifest shards, pure-Rust .bai seek, ~6-8 GB peak RAM)",
            shard_entries.len()
        );
        for (s_idx, (cname, shard_path)) in shard_entries.iter().enumerate() {
            if !bam_contigs.contains(cname) {
                continue;
            }
            let tc = Instant::now();
            let shard = TagIndex::load(shard_path)?;
            let ref_len = shard.graph.ref_len;
            let reg = RegionFilter {
                chrom: cname.clone(),
                start: 0,
                end: ref_len,
            };
            let (_cmeta, chrom_records) =
                load_alignments_opts(&cfg.bam_path, Some(&reg), 20_000, 0, cfg.emit_self_sam)?;
            if chrom_records.is_empty() {
                drop(shard);
                continue;
            }
            eprintln!(
                "[tagalign assemble] [{}/{}] {} ({:.2} Mb): loaded {} records in {:.2}s",
                s_idx + 1,
                shard_entries.len(),
                cname,
                ref_len as f64 / 1e6,
                chrom_records.len(),
                tc.elapsed().as_secs_f64()
            );
            let crec_refs: Vec<&BamRecord> = chrom_records.iter().collect();
            let res = assemble_chrom_graph(&shard.graph, cname, 0, ref_len, &crec_refs, cfg)?;
            // Drop shard mmap IMMEDIATELY before Module 2 self-realignment & polishing!
            drop(shard);
            let pfx = format!(" [{}]", cname);
            state.process_chrom_after_mosaic(res, &crec_refs, ref_seqs.as_ref(), cfg, &pfx)?;
            // `chrom_records` & contigs drop cleanly here before advancing to next chromosome!
        }
    } else {
        // =========================================================================
        // SINGLE-REGION, SINGLE-SHARD `.tidx`, OR UNINDEXED SAM/BAM MODE
        // =========================================================================
        eprintln!(
            "[tagalign assemble] Loading BAM alignments from {} ...",
            cfg.bam_path.display()
        );
        let (contigs, all_records) = load_alignments_opts(
            &cfg.bam_path,
            cfg.region.as_ref(),
            20_000,
            0,
            cfg.emit_self_sam,
        )?;
        eprintln!(
            "[tagalign assemble] Loaded {} primary/supp records across {} contigs in {:.2}s",
            all_records.len(),
            contigs.len(),
            t0.elapsed().as_secs_f64()
        );

        let mut recs_by_chrom: HashMap<String, Vec<&BamRecord>> = HashMap::new();
        for rec in &all_records {
            if rec.ref_id >= 0 && (rec.ref_id as usize) < contigs.len() {
                let cname = &contigs[rec.ref_id as usize].name;
                recs_by_chrom.entry(cname.clone()).or_default().push(rec);
            }
        }

        if is_wgs {
            let shard_entries = WgsIndex::read_manifest_shards(&cfg.index_path)?;
            for (cname, shard_path) in shard_entries {
                if let Some(reg) = &cfg.region {
                    if reg.chrom != cname {
                        continue;
                    }
                }
                let Some(crecs) = recs_by_chrom.get(&cname) else {
                    continue;
                };
                let shard = TagIndex::load(&shard_path)?;
                let (r_start, r_end) = match &cfg.region {
                    Some(reg) => (reg.start, reg.end.min(shard.graph.ref_len)),
                    None => (0, shard.graph.ref_len),
                };
                let res =
                    assemble_chrom_graph(&shard.graph, &cname, r_start, r_end, crecs, cfg)?;
                drop(shard);
                let pfx = if cfg.region.is_some() {
                    String::new()
                } else {
                    format!(" [{}]", cname)
                };
                state.process_chrom_after_mosaic(res, crecs, ref_seqs.as_ref(), cfg, &pfx)?;
            }
        } else {
            let idx = TagIndex::load(&cfg.index_path)?;
            let target_chrom = if let Some(reg) = &cfg.region {
                reg.chrom.clone()
            } else if recs_by_chrom.contains_key(&idx.graph.ref_name) {
                idx.graph.ref_name.clone()
            } else {
                recs_by_chrom
                    .iter()
                    .max_by_key(|(_, v)| v.len())
                    .map(|(k, _)| k.clone())
                    .unwrap_or_else(|| idx.graph.ref_name.clone())
            };
            let crecs: &[&BamRecord] = recs_by_chrom
                .get(&target_chrom)
                .map(|v| v.as_slice())
                .unwrap_or(&[]);
            let (r_start, r_end) = match &cfg.region {
                Some(reg) => (reg.start, reg.end.min(idx.graph.ref_len)),
                None => {
                    if let (Some(mn), Some(mx)) = (
                        crecs.iter().map(|r| r.pos).min(),
                        crecs.iter().map(|r| r.ref_end).max(),
                    ) {
                        (mn, mx.min(idx.graph.ref_len))
                    } else {
                        (0, idx.graph.ref_len)
                    }
                }
            };
            let res =
                assemble_chrom_graph(&idx.graph, &target_chrom, r_start, r_end, crecs, cfg)?;
            drop(idx);
            state.process_chrom_after_mosaic(res, crecs, ref_seqs.as_ref(), cfg, "")?;
        }
    }

    // Flush all streaming writers cleanly
    state.w_hp1_draft.flush()?;
    state.w_hp2_draft.flush()?;
    state.w_mosaic.flush()?;
    state.w_pb.flush()?;
    state.w_fpre.flush()?;
    if let Some(ref mut w) = state.w_hp1_pol {
        w.flush()?;
    }
    if let Some(ref mut w) = state.w_hp2_pol {
        w.flush()?;
    }
    if let Some(ref mut w) = state.w_finloop {
        w.flush()?;
    }
    // Finalize standalone SAM-v1.6-valid `self_hp1.sam` & `self_hp2.sam` with complete `@SQ` headers!
    if let (Some(mut w1), Some(mut w2)) = (state.w_sam1_body.take(), state.w_sam2_body.take()) {
        w1.flush()?;
        w2.flush()?;
        drop(w1);
        drop(w2);
        let finalize_sam =
            |body_name: &str, out_name: &str, sq: &[(String, usize)]| -> io::Result<()> {
                let body_p = cfg.out_dir.join(body_name);
                let out_p = cfg.out_dir.join(out_name);
                let mut out = BufWriter::with_capacity(1 << 20, File::create(&out_p)?);
                writeln!(out, "@HD\tVN:1.6\tSO:coordinate")?;
                for (name, len) in sq {
                    writeln!(out, "@SQ\tSN:{}\tLN:{}", name, len)?;
                }
                writeln!(out, "@PG\tID:tagalign\tPN:tagalign\tVN:{}", env!("TAGALIGN_VERSION"))?;
                let mut body = File::open(&body_p)?;
                io::copy(&mut body, &mut out)?;
                out.flush()?;
                let _ = fs::remove_file(&body_p);
                Ok(())
            };
        finalize_sam(".self_hp1.body.sam", "self_hp1.sam", &state.hp1_sq)?;
        finalize_sam(".self_hp2.body.sam", "self_hp2.sam", &state.hp2_sq)?;
        eprintln!(
            "[tagalign assemble] Emitted haploid self-alignments -> self_hp1.sam ({} contigs) & self_hp2.sam ({} contigs)",
            state.hp1_sq.len(),
            state.hp2_sq.len(),
        );
    }

    let diff_sum: Option<DiffVcfSummary> = if let Some(vw) = state.vcf_writers.take() {
        let dsum = vw.finish()?;
        eprintln!(
            "[tagalign assemble] Joint Phased VCF Diff ({:.2}s) | total={} | SNPs={} | indels_1_49={} (TR_5_49={}) | SVs>=50bp={} (INS={} DEL={} OTH={}) | multiallelic_1|2={}",
            dsum.elapsed_secs,
            dsum.total_records,
            dsum.snps,
            dsum.small_indels,
            dsum.tr_5_49bp,
            dsum.sv_ge50bp,
            dsum.sv_ins,
            dsum.sv_del,
            dsum.sv_other,
            dsum.multiallelic_1_2,
        );
        Some(dsum)
    } else {
        None
    };

    // Finalize exact multi-chromosome summary metrics & export `assemble_summary.json`
    let polish_reports: Vec<SelfPolishRoundReport> = state
        .round_aggs
        .into_iter()
        .filter(|a| a.reads_mapped > 0)
        .map(RoundAgg::finalize)
        .collect();

    let hp1_contigs = state.hp1_lens.len();
    let hp2_contigs = state.hp2_lens.len();
    let hp1_bp: usize = state.hp1_lens.iter().sum();
    let hp2_bp: usize = state.hp2_lens.iter().sum();
    let hp1_n50 = compute_n50(state.hp1_lens);
    let hp2_n50 = compute_n50(state.hp2_lens);
    let pb_n50 = compute_n50(state.pb_lens);
    let alt_hap_pct = if state.total_seg_bp > 0 {
        100.0 * (state.alt_hap_bp as f64) / (state.total_seg_bp as f64)
    } else {
        0.0
    };
    let mean_cut_agree = if state.cut_agree_cnt > 0 {
        state.cut_agree_sum / state.cut_agree_cnt as f64
    } else {
        0.0
    };
    state
        .med_dp_samples
        .sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let med_dp = if state.med_dp_samples.is_empty() {
        0.0
    } else {
        state.med_dp_samples[state.med_dp_samples.len() / 2]
    };
    let tot_bins = (state.n_clean + state.n_zero + state.n_clip + state.n_collapse + state.n_div)
        .max(1);
    let wall_s = t0.elapsed().as_secs_f64();

    let mut rounds_json = String::from("[\n");
    for (idx, r) in polish_reports.iter().enumerate() {
        let comma = if idx + 1 < polish_reports.len() { "," } else { "" };
        rounds_json.push_str(&format!(
            "    {{\n\
      \"round\": {},\n\
      \"elapsed_secs\": {:.3},\n\
      \"reads_mapped\": {},\n\
      \"hp1_reads\": {},\n\
      \"hp2_reads\": {},\n\
      \"tie_reads\": {},\n\
      \"median_haploid_dp\": {:.2},\n\
      \"identity_pct\": {:.4},\n\
      \"empirical_read_qv\": {:.2},\n\
      \"perfect_0edit_reads\": {},\n\
      \"low_edit_le2per10kb_pct\": {:.2},\n\
      \"interior_clipped_ge400bp_reads\": {},\n\
      \"snps_polished\": {},\n\
      \"small_indels_polished\": {},\n\
      \"poa_sv_splices\": {},\n\
      \"flagger_haploid_clean_pct\": {:.2},\n\
      \"flagger_collapsed_bins\": {},\n\
      \"flagger_phase_bleed_bins\": {},\n\
      \"flagger_clip_bins\": {},\n\
      \"flagger_low_bins\": {},\n\
      \"flagger_zero_bins\": {}\n\
    }}{}\n",
            r.round,
            r.elapsed_secs,
            r.reads_mapped,
            r.hp1_reads,
            r.hp2_reads,
            r.tie_reads,
            r.median_haploid_dp,
            r.identity_pct,
            r.empirical_read_qv,
            r.perfect_0edit_reads,
            r.low_edit_le2per10kb_pct,
            r.clipped_ge400bp_reads,
            r.snps_polished,
            r.small_indels_polished,
            r.poa_sv_splices,
            r.flagger_haploid_clean_pct,
            r.flagger_collapsed_bins,
            r.flagger_phase_bleed_bins,
            r.flagger_clip_bins,
            r.flagger_low_bins,
            r.flagger_zero_bins,
            comma,
        ));
    }
    rounds_json.push_str("  ]");

    let diff_json = if let Some(d) = &diff_sum {
        format!(
            "{{\n\
    \"elapsed_secs\": {:.3},\n\
    \"total_records\": {},\n\
    \"snps\": {},\n\
    \"small_indels_1_49bp\": {},\n\
    \"tr_5_49bp\": {},\n\
    \"sv_ge50bp\": {},\n\
    \"sv_ins\": {},\n\
    \"sv_del\": {},\n\
    \"sv_other\": {},\n\
    \"multiallelic_1_2\": {}\n\
  }}",
            d.elapsed_secs,
            d.total_records,
            d.snps,
            d.small_indels,
            d.tr_5_49bp,
            d.sv_ge50bp,
            d.sv_ins,
            d.sv_del,
            d.sv_other,
            d.multiallelic_1_2,
        )
    } else {
        "null".to_string()
    };

    let summary_json = format!(
        "{{\n\
  \"module\": \"tagalign_assemble_v3_mosaic_polish_diffvcf\",\n\
  \"preset\": \"{}\",\n\
  \"bin_size\": {},\n\
  \"switch_penalty\": {:.2},\n\
  \"polish_rounds\": {},\n\
  \"wall_secs\": {:.3},\n\
  \"median_diploid_dp\": {:.2},\n\
  \"total_reads_used\": {},\n\
  \"phased_reads\": {},\n\
  \"phased_read_pct\": {:.2},\n\
  \"n_het_anchors\": {},\n\
  \"n_phase_blocks\": {},\n\
  \"phase_block_n50_bp\": {},\n\
  \"mean_phase_cut_agreement\": {:.5},\n\
  \"hap1_contigs\": {},\n\
  \"hap1_total_bp\": {},\n\
  \"hap1_n50_bp\": {},\n\
  \"hap2_contigs\": {},\n\
  \"hap2_total_bp\": {},\n\
  \"hap2_n50_bp\": {},\n\
  \"total_mosaic_switches\": {},\n\
  \"seamless_shared_node_switches\": {},\n\
  \"alt_hprc_haplotype_bp_pct\": {:.2},\n\
  \"flagger_pre_bins\": {{\n\
    \"CLEAN_HAPLOID\": {},\n\
    \"ZERO_SUPPORT\": {},\n\
    \"BREAKPOINT_CLIP\": {},\n\
    \"COLLAPSED_CANDIDATE\": {},\n\
    \"HIGH_DIVERGENCE\": {},\n\
    \"surgery_candidate_pct\": {:.2}\n\
  }},\n\
  \"self_polish_rounds\": {},\n\
  \"joint_phased_vcf\": {}\n\
}}\n",
        cfg.preset.as_str(),
        cfg.mosaic.bin_size,
        cfg.mosaic.switch_penalty,
        cfg.polish.rounds,
        wall_s,
        med_dp,
        state.total_reads_used,
        state.phased_reads,
        if state.total_reads_used > 0 {
            100.0 * state.phased_reads as f64 / state.total_reads_used as f64
        } else {
            0.0
        },
        state.total_hets,
        state.total_pbs,
        pb_n50,
        mean_cut_agree,
        hp1_contigs,
        hp1_bp,
        hp1_n50,
        hp2_contigs,
        hp2_bp,
        hp2_n50,
        state.total_switches,
        state.total_seamless,
        alt_hap_pct,
        state.n_clean,
        state.n_zero,
        state.n_clip,
        state.n_collapse,
        state.n_div,
        100.0 * ((state.n_clip + state.n_collapse + state.n_div) as f64) / (tot_bins as f64),
        rounds_json,
        diff_json,
    );
    fs::write(cfg.out_dir.join("assemble_summary.json"), &summary_json)?;

    eprintln!(
        "[tagalign assemble] Total wall={:.2}s | HP1: {} contigs ({:.2} Mb, N50={:.2} Mb) | HP2: {} contigs ({:.2} Mb, N50={:.2} Mb) | seamless={}/{}",
        wall_s,
        hp1_contigs,
        hp1_bp as f64 / 1e6,
        hp1_n50 as f64 / 1e6,
        hp2_contigs,
        hp2_bp as f64 / 1e6,
        hp2_n50 as f64 / 1e6,
        state.total_seamless,
        state.total_switches,
    );
    Ok(())
}
