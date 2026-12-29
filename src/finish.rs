//! From prepared chains to final alignments: which chains still need base-level extension, and
//! what their alignments mean for the read's primary, MAPQ, supplementary and secondary records.
//!
//! A read asks for extensions in rounds, because later requests depend on earlier results
//! (inverted-paralog rescue, dense re-seeding, split-read segments). `ShardFinish` holds a read
//! between rounds, so the CPU path can extend one chain at a time while the GPU path collects
//! the requests of thousands of reads into one launch. Both paths make the same decisions.

use std::io;
use std::time::Instant;

use rayon::prelude::*;

use crate::chain::{chain_anchors, Chain};
use crate::dna::FastqRecord;
use crate::extend::{
    eval_chains_all_cands_gpu, extend_and_format, Alignment, ChainEvalJob, ExtendScratch,
    ScoreParams,
};
use crate::gpu::GpuGotohBroker;
use crate::index::TagIndex;
use crate::seed::{rescue_other_strand, seed_read, Preset, SeedParams, SeedScratch};
use crate::wgs::{
    calibrate_paralog_mapq, chain_fwd_span, interval_overlap, max_placed_overlap, AlignOpts,
    PreparedShardAlign, ShardAlignResult,
};

const MAX_SUPPLEMENTARY: usize = 3;
const MIN_SUPPLEMENTARY_LEN: usize = 350;
const MIN_SUPPLEMENTARY_SCORE: i32 = 120;
/// Rescued chains extended per rescue.
const MAX_RESCUE_EXTENSIONS: usize = 4;

/// One chain that needs base-level extension, and the best competing chain score for its MAPQ.
#[derive(Clone, Copy)]
struct Request {
    chain: usize,
    second_best_score: i32,
}

#[derive(Clone, Copy, PartialEq)]
enum Stage {
    /// Primary against its overlapping competitors.
    TopK,
    /// Chains found by seeding the strand that was skipped at first.
    OppositeStrand,
    /// Chains found by re-seeding a divergent HiFi read at a denser stride.
    DenseSeeds,
    Supplementary,
    Secondary,
    Done,
}

struct ShardFinish {
    ps: PreparedShardAlign,
    stage: Stage,
    requests: Vec<Request>,
    /// Ask for every chain a stage might need at once. A few of those extensions can turn out
    /// to be unnecessary and are then ignored, so the result is the same either way.
    batched: bool,

    /// TopK: results for the competitors in `ps.eval_comp_indices`, consumed in order.
    evaluated: std::vec::IntoIter<Option<Alignment>>,
    next_eval: usize,
    next_comp: usize,
    candidates: Vec<(usize, Alignment)>,

    winner: Option<Alignment>,
    winner_chain: usize,
    runner_up: Option<(usize, Alignment)>,

    /// Supplementary and Secondary: next chain to look at.
    next_chain: usize,
    placed: Vec<(usize, usize)>,
    runner_up_chain: Option<usize>,
    res: ShardAlignResult,
}

/// The read and settings a `ShardFinish` belongs to.
#[derive(Clone, Copy)]
struct Ctx<'a> {
    idx: &'a TagIndex,
    rec: &'a FastqRecord,
    seed_params: &'a SeedParams,
    opts: AlignOpts,
}

/// Same place on the reference: the read reached it through another haplotype, not another copy.
fn same_locus(a: &Alignment, b: &Alignment) -> bool {
    let ov = interval_overlap((a.t_start, a.t_end), (b.t_start, b.t_end));
    let min_len = a
        .t_end
        .saturating_sub(a.t_start)
        .max(1)
        .min(b.t_end.saturating_sub(b.t_start).max(1));
    ov * 10 >= min_len * 8 && a.t_start.abs_diff(b.t_start) <= 1000
}

impl ShardFinish {
    fn new(ps: PreparedShardAlign, batched: bool) -> Self {
        let mut requests = Vec::new();
        if !ps.chains.is_empty() {
            let second_best_score = ps.untested_second_score;
            requests.extend(
                std::iter::once(0)
                    .chain(ps.eval_comp_indices.iter().copied())
                    .map(|chain| Request { chain, second_best_score }),
            );
        }
        Self {
            stage: if ps.chains.is_empty() { Stage::Done } else { Stage::TopK },
            ps,
            requests,
            batched,
            evaluated: Vec::new().into_iter(),
            next_eval: 0,
            next_comp: 0,
            candidates: Vec::new(),
            winner: None,
            winner_chain: 0,
            runner_up: None,
            next_chain: 0,
            placed: Vec::new(),
            runner_up_chain: None,
            res: ShardAlignResult::default(),
        }
    }

    /// Take the alignments for `self.requests`, in order, and run until the next requests.
    /// The read is finished when no requests are left.
    fn advance(&mut self, cx: Ctx<'_>, results: Vec<Option<Alignment>>, scratch: &mut SeedScratch) {
        let requests = std::mem::take(&mut self.requests);
        debug_assert_eq!(requests.len(), results.len());
        match self.stage {
            Stage::TopK => self.take_top_k(&requests, results),
            Stage::OppositeStrand | Stage::DenseSeeds => self.take_rescued(&requests, results),
            Stage::Supplementary => self.take_supplementary(cx, &requests, results),
            Stage::Secondary => self.take_secondary(cx, &requests, results),
            Stage::Done => return,
        }
        while self.requests.is_empty() && self.stage != Stage::Done {
            self.stage = match self.stage {
                Stage::TopK => {
                    if self.request_fallback() {
                        return;
                    }
                    let candidates = std::mem::take(&mut self.candidates);
                    if candidates.is_empty() {
                        Stage::Done
                    } else {
                        self.rank(candidates, self.ps.n_untested_close);
                        self.cap_untested_satellite();
                        self.request_opposite_strand(cx, scratch);
                        Stage::OppositeStrand
                    }
                }
                Stage::OppositeStrand => {
                    self.request_dense_seeds(cx, scratch);
                    Stage::DenseSeeds
                }
                Stage::DenseSeeds => {
                    let w = self.winner.as_ref().unwrap();
                    self.placed.push((w.q_start, w.q_end));
                    Stage::Supplementary
                }
                Stage::Supplementary => {
                    if self.request_supplementary(cx) {
                        return;
                    }
                    self.start_secondaries(cx);
                    Stage::Secondary
                }
                Stage::Secondary => {
                    if self.request_secondary(cx) {
                        return;
                    }
                    self.res.primary = self.winner.take();
                    Stage::Done
                }
                Stage::Done => Stage::Done,
            };
        }
    }

    fn count(&mut self, aln: &Option<Alignment>) {
        self.res.ext_attempts += 1;
        self.res.ext_failed += aln.is_none() as u64;
    }

    fn take_top_k(&mut self, requests: &[Request], results: Vec<Option<Alignment>>) {
        for r in &results {
            self.count(r);
        }
        let mut results = results.into_iter();
        // The first round starts with chain 0; later rounds hold one fallback competitor.
        if let Some(a) = results.next().flatten() {
            self.candidates.push((requests[0].chain, a));
        }
        if requests[0].chain == 0 {
            self.evaluated = results;
        }
    }

    /// Walk the competitors in chain order. One that is too weak to have been evaluated is only
    /// extended when nothing before it aligned. Returns true if that happened.
    fn request_fallback(&mut self) -> bool {
        while let Some(&ci) = self.ps.comp_indices.get(self.next_comp) {
            self.next_comp += 1;
            if self.ps.eval_comp_indices.get(self.next_eval) == Some(&ci) {
                self.next_eval += 1;
                if let Some(a) = self.evaluated.next().flatten() {
                    self.candidates.push((ci, a));
                }
            } else if self.candidates.is_empty() {
                self.requests.push(Request {
                    chain: ci,
                    second_best_score: self.ps.untested_second_score,
                });
                return true;
            }
        }
        false
    }

    /// Pick the winner by projection-aware `rank_score()` and set its MAPQ from the best
    /// alignment at another locus. Same-locus alignments (a parallel bubble or an inverted
    /// haplotype walk) never lower a read's own MAPQ; tandem copies >1 kb away do.
    fn rank(&mut self, mut candidates: Vec<(usize, Alignment)>, n_untested_close: usize) {
        candidates.sort_by(|a, b| {
            (b.1.rank_score(), b.1.aln_score).cmp(&(a.1.rank_score(), a.1.aln_score))
        });
        let mut ranked = candidates.into_iter();
        let (win_ci, mut winner) = ranked.next().unwrap();
        self.res.mapq_reversed |= win_ci != self.winner_chain;
        let others: Vec<(usize, Alignment)> =
            ranked.filter(|(_, a)| !same_locus(&winner, a)).collect();
        if let Some((_, runner)) = others.first() {
            let best = winner.rank_score();
            let n_close = others
                .iter()
                .filter(|(_, a)| (best - a.rank_score()).max(0) * 20 <= best.max(1))
                .count();
            let mapq = calibrate_paralog_mapq(best, runner.rank_score(), n_close + n_untested_close);
            winner.mapq = winner.mapq.min(mapq);
        }
        self.runner_up = others.into_iter().next();
        self.winner = Some(winner);
        self.winner_chain = win_ci;
    }

    fn cap_untested_satellite(&mut self) {
        if self.ps.chains[self.winner_chain].unique_anchors == 0 && self.ps.n_untested_close > 0 {
            let w = self.winner.as_mut().unwrap();
            w.mapq = w.mapq.min(5);
        }
    }

    fn take_rescued(&mut self, requests: &[Request], results: Vec<Option<Alignment>>) {
        for r in &results {
            self.count(r);
        }
        let rescued: Vec<(usize, Alignment)> = requests
            .iter()
            .zip(results)
            .filter_map(|(req, a)| a.map(|a| (req.chain, a)))
            .collect();
        if rescued.is_empty() {
            return;
        }
        let mut candidates = vec![(self.winner_chain, self.winner.take().unwrap())];
        candidates.extend(self.runner_up.take());
        candidates.extend(rescued);
        self.rank(candidates, 0);
    }

    /// Add rescued chains and ask for the first few that overlap the winner on the read.
    fn request_rescued(&mut self, chains: Vec<Chain>, qlen: usize) {
        let w = self.winner.as_ref().unwrap();
        let cur = (w.q_start, w.q_end);
        let cur_len = cur.1.saturating_sub(cur.0).max(1);
        let first = self.ps.chains.len();
        self.ps.chains.extend(chains);
        self.requests.extend(
            (first..self.ps.chains.len())
                .filter(|&ci| {
                    let span = chain_fwd_span(&self.ps.chains[ci], qlen);
                    let len = span.1.saturating_sub(span.0).max(1);
                    interval_overlap(cur, span) * 100 >= cur_len.min(len) * 30
                })
                .take(MAX_RESCUE_EXTENSIONS)
                .map(|chain| Request { chain, second_best_score: 0 }),
        );
    }

    /// Post-extension inverted-paralog rescue: if only one strand was seeded and the primary
    /// shows substantial base-substitution divergence (>=0.5% pure `X` on HiFi, ignoring normal
    /// <30 bp tandem-repeat indels) or excess donor-vs-GRCh38 PSV substitutions, seed the
    /// opposite strand so inverted SegDup paralogs are never missed.
    fn request_opposite_strand(&mut self, cx: Ctx<'_>, scratch: &mut SeedScratch) {
        if self.ps.seeded_fwd && self.ps.seeded_rev {
            return;
        }
        let w = self.winner.as_ref().unwrap();
        let aln_len = w.q_end.saturating_sub(w.q_start).max(1);
        let excess = w.ref_sub_x.saturating_sub(w.hap_sub_x);
        let high_excess_psv = excess >= 50 && excess * 200 >= aln_len;
        let high_sub_div = match cx.seed_params.preset {
            Preset::Hifi => w.ref_sub_x >= 35 && w.ref_sub_x * 200 >= aln_len,
            Preset::OntDuplex => w.ref_sub_x >= 45 && w.ref_sub_x * 100 >= aln_len,
            Preset::Ont => high_excess_psv,
        };
        if !(high_sub_div || high_excess_psv) {
            return;
        }
        scratch.prepare_rescue_seq(&cx.rec.seq, self.ps.seeded_fwd, self.ps.seeded_rev);
        let is_rev = scratch.seeded_fwd;
        if !rescue_other_strand(cx.idx, cx.seed_params, scratch) {
            return;
        }
        let anchors = if is_rev { &mut scratch.anchors_rev } else { &mut scratch.anchors_fwd };
        let chains = chain_anchors(&cx.idx.graph, anchors, is_rev, self.ps.max_chains_per_strand);
        self.request_rescued(chains, cx.rec.seq.len());
    }

    /// Rare high-divergence dense-stride rescue (<0.5% of genome-wide HiFi reads): if a confident
    /// (`MQ >= 10`) HiFi primary still shows >=2.0% pure base-substitution divergence (`>=120`
    /// `X`, characteristic of a divergent paralog when sparse stride=300 missed a higher-identity
    /// CHM13/donor copy or GRCh38-gap bridge), re-seed at stride=100 and re-evaluate.
    fn request_dense_seeds(&mut self, cx: Ctx<'_>, scratch: &mut SeedScratch) {
        if !matches!(cx.seed_params.preset, Preset::Hifi) || cx.seed_params.stride <= 120 {
            return;
        }
        let w = self.winner.as_ref().unwrap();
        let chain = &self.ps.chains[self.winner_chain];
        let has_non_satellite = chain.unique_anchors > 0
            || chain.anchors.iter().filter(|a| a.multiplicity <= 8).count() >= 4;
        let aln_len = w.q_end.saturating_sub(w.q_start).max(1);
        let already_unique_high_hap = chain.unique_anchors >= 4 && w.hap_sub_x * 200 < aln_len;
        if !has_non_satellite
            || already_unique_high_hap
            || w.mapq < 10
            || w.ref_sub_x < 120
            || w.ref_sub_x * 50 < aln_len
        {
            return;
        }
        let mut dense = *cx.seed_params;
        dense.stride = 100;
        seed_read(cx.idx, &cx.rec.seq, &dense, scratch);
        let (graph, max) = (&cx.idx.graph, self.ps.max_chains_per_strand);
        let mut chains = chain_anchors(graph, &mut scratch.anchors_fwd, false, max);
        chains.extend(chain_anchors(graph, &mut scratch.anchors_rev, true, max));
        chains.sort_unstable_by(|a, b| b.score.cmp(&a.score));
        self.request_rescued(chains, cx.rec.seq.len());
    }

    fn overlaps_placed(&self, span: (usize, usize)) -> bool {
        max_placed_overlap(span, &self.placed) * 5 > span.1.saturating_sub(span.0)
    }

    /// Split-read alignments (flag 2048 + SA:Z:, critical for inversions, tandem DUPs and giant
    /// SVs). Same-locus satellite self-loops are blocked by the anchor and length limits.
    fn request_supplementary(&mut self, cx: Ctx<'_>) -> bool {
        if !cx.opts.emit_supplementary || self.res.supplementaries.len() >= MAX_SUPPLEMENTARY {
            return false;
        }
        let qlen = cx.rec.seq.len();
        while self.next_chain < self.ps.chains.len() && (self.batched || self.requests.is_empty()) {
            let ci = self.next_chain;
            self.next_chain += 1;
            let c = &self.ps.chains[ci];
            let span = chain_fwd_span(c, qlen);
            let len = span.1.saturating_sub(span.0);
            if ci == self.winner_chain
                || len < MIN_SUPPLEMENTARY_LEN
                || (c.unique_anchors < 2 && !(c.anchors.len() >= 3 && len >= 600))
                || self.overlaps_placed(span)
            {
                continue;
            }
            // Any chain competing for this segment lowers the segment's MAPQ.
            let second_best_score = self
                .ps
                .chains
                .iter()
                .enumerate()
                .filter(|&(oj, _)| oj != ci && oj != self.winner_chain)
                .filter(|(_, oc)| {
                    let ospan = chain_fwd_span(oc, qlen);
                    let olen = ospan.1.saturating_sub(ospan.0).max(1);
                    interval_overlap(span, ospan) * 100 >= len.min(olen) * 30
                })
                .map(|(_, oc)| oc.score)
                .fold(0, i32::max);
            self.requests.push(Request { chain: ci, second_best_score });
        }
        !self.requests.is_empty()
    }

    fn take_supplementary(
        &mut self,
        cx: Ctx<'_>,
        requests: &[Request],
        results: Vec<Option<Alignment>>,
    ) {
        for (req, aln) in requests.iter().zip(results) {
            let span = chain_fwd_span(&self.ps.chains[req.chain], cx.rec.seq.len());
            if self.res.supplementaries.len() >= MAX_SUPPLEMENTARY || self.overlaps_placed(span) {
                continue; // an earlier segment of this batch took its place
            }
            self.count(&aln);
            let Some(supp) = aln else { continue };
            let span = (supp.q_start, supp.q_end);
            if span.1.saturating_sub(span.0) >= MIN_SUPPLEMENTARY_LEN
                && supp.aln_score >= MIN_SUPPLEMENTARY_SCORE
                && !self.overlaps_placed(span)
            {
                self.placed.push(span);
                self.res.supplementaries.push(supp);
            }
        }
    }

    fn min_secondary_score(&self) -> i64 {
        (self.winner.as_ref().unwrap().hap_score * 80) / 100
    }

    fn start_secondaries(&mut self, cx: Ctx<'_>) {
        self.next_chain = 0;
        if cx.opts.max_secondary > 0 && self.ps.chains.len() >= 2 {
            if let Some((ci, loser)) = self.runner_up.take() {
                if loser.hap_score >= self.min_secondary_score() {
                    self.runner_up_chain = Some(ci);
                    self.res.secondaries.push(loser);
                }
            }
        }
    }

    /// Optional secondary paralog alignments (flag 256, `--secondary N`).
    fn request_secondary(&mut self, cx: Ctx<'_>) -> bool {
        if self.res.secondaries.len() >= cx.opts.max_secondary {
            return false;
        }
        let w = self.winner.as_ref().unwrap();
        let primary_span = (w.q_start, w.q_end);
        let win_score = self.ps.chains[self.winner_chain].score;
        while self.next_chain < self.ps.chains.len() && (self.batched || self.requests.is_empty()) {
            let ci = self.next_chain;
            self.next_chain += 1;
            if ci == self.winner_chain || self.runner_up_chain == Some(ci) {
                continue;
            }
            let c = &self.ps.chains[ci];
            let span = chain_fwd_span(c, cx.rec.seq.len());
            let len = span.1.saturating_sub(span.0).max(1);
            if interval_overlap(primary_span, span) * 100 >= len * 50
                && c.score * 100 >= win_score * 75
            {
                self.requests.push(Request { chain: ci, second_best_score: win_score });
            }
        }
        !self.requests.is_empty()
    }

    fn take_secondary(
        &mut self,
        cx: Ctx<'_>,
        requests: &[Request],
        results: Vec<Option<Alignment>>,
    ) {
        let min_score = self.min_secondary_score();
        debug_assert_eq!(requests.len(), results.len());
        for aln in results {
            if self.res.secondaries.len() >= cx.opts.max_secondary {
                break;
            }
            self.count(&aln);
            let Some(sec) = aln else { continue };
            if sec.hap_score >= min_score
                && !same_locus(&sec, self.winner.as_ref().unwrap())
                && !self.res.secondaries.iter().any(|s| same_locus(&sec, s))
            {
                self.res.secondaries.push(sec);
            }
        }
    }
}

/// Finish one read on the CPU, extending one chain at a time.
pub fn finish_read(
    idx: &TagIndex,
    rec: &FastqRecord,
    seed_params: &SeedParams,
    opts: AlignOpts,
    ps: PreparedShardAlign,
    s_scratch: &mut SeedScratch,
    e_scratch: &mut ExtendScratch,
) -> ShardAlignResult {
    let cx = Ctx { idx, rec, seed_params, opts };
    let mut state = ShardFinish::new(ps, false);
    while !state.requests.is_empty() {
        let results = state
            .requests
            .iter()
            .map(|r| {
                let chain = &state.ps.chains[r.chain];
                extend_and_format(idx, &rec.name, &rec.seq, chain, r.second_best_score, e_scratch)
            })
            .collect();
        state.advance(cx, results, s_scratch);
    }
    state.res
}

/// How extensions are scored and reported.
#[derive(Clone, Copy)]
pub struct ExtendOpts {
    pub two_piece: bool,
    pub score: ScoreParams,
    pub polish: bool,
    pub emit_md: bool,
}

impl ExtendOpts {
    pub fn scratch(&self) -> ExtendScratch {
        let mut es = ExtendScratch::new();
        es.dp.two_piece = self.two_piece;
        es.dp.score = self.score;
        es.polish = self.polish;
        es.emit_md = self.emit_md;
        es
    }
}

/// Wall time of `finish_batch`, split by who was working.
#[derive(Clone, Copy, Default)]
pub struct FinishTimes {
    /// Batched extension: GPU calls plus the packing and stitching around them.
    pub extend_ns: u64,
    /// Ranking and rescue seeding between rounds.
    pub decide_ns: u64,
}

/// Finish many reads together: every round sends all open requests to the batched extender.
/// `items` holds `(index into reads, shard, prepared chains)`; results keep that order.
#[allow(clippy::too_many_arguments)]
pub fn finish_batch(
    reads: &[FastqRecord],
    shards: &[TagIndex],
    items: Vec<(usize, usize, PreparedShardAlign)>,
    seed_params: &SeedParams,
    opts: AlignOpts,
    ext: ExtendOpts,
    broker: &GpuGotohBroker,
) -> io::Result<(Vec<(usize, usize, ShardAlignResult)>, FinishTimes)> {
    let mut times = FinishTimes::default();
    let mut states: Vec<(usize, usize, ShardFinish)> = items
        .into_iter()
        .map(|(ri, ci, ps)| (ri, ci, ShardFinish::new(ps, true)))
        .collect();
    loop {
        let t0 = Instant::now();
        let jobs: Vec<ChainEvalJob<'_>> = states
            .iter()
            .flat_map(|(ri, ci, st)| {
                st.requests.iter().map(|r| ChainEvalJob {
                    idx: &shards[*ci],
                    q_name: &reads[*ri].name,
                    read_ascii: &reads[*ri].seq,
                    best: &st.ps.chains[r.chain],
                    second_best_score: r.second_best_score,
                })
            })
            .collect();
        if jobs.is_empty() {
            break;
        }
        let alns = eval_chains_all_cands_gpu(
            &jobs, ext.two_piece, ext.score, ext.polish, ext.emit_md, broker,
        )?;
        times.extend_ns += t0.elapsed().as_nanos() as u64;

        let t0 = Instant::now();
        let mut alns = alns.into_iter();
        let open: Vec<(&mut (usize, usize, ShardFinish), Vec<Option<Alignment>>)> = states
            .iter_mut()
            .filter(|(_, _, st)| !st.requests.is_empty())
            .map(|s| {
                let n = s.2.requests.len();
                (s, alns.by_ref().take(n).collect())
            })
            .collect();
        open.into_par_iter().for_each_init(SeedScratch::new, |scratch, ((ri, ci, st), results)| {
            let cx = Ctx { idx: &shards[*ci], rec: &reads[*ri], seed_params, opts };
            st.advance(cx, results, scratch);
        });
        times.decide_ns += t0.elapsed().as_nanos() as u64;
    }
    Ok((states.into_iter().map(|(ri, ci, st)| (ri, ci, st.res)).collect(), times))
}
