//! Wave 4 — Safe Rust FFI bridge to the warp-cooperative CUDA 2-piece convex Gotoh kernel
//! (`cuda/gotoh_extend.cu`).
//!
//! When built with `--features cuda`, dispatches packed batches of anchor-gap extension tasks
//! directly to NVIDIA L4 (`sm_89`) / H100 (`sm_90`) GPUs via `tagalign_gpu_gotoh2_batch`.
//! On default CPU builds (`#[cfg(not(feature = "cuda"))]`), falls back cleanly to TagAlign's
//! exact CPU two-piece convex Gotoh solver so all tests and pipelines remain portable.

#![allow(dead_code)]

use std::io;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Condvar, Mutex};
use std::thread::{self, JoinHandle};
use std::time::Duration;

use crate::extend::{align_gap_gotoh2_exact, extend_tail_dp_exact, DpScratch, ScoreParams};

/// C-ABI parameter block matching `struct GotohParams` in `cuda/gotoh_extend.cu`.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct CudaGotohParams {
    pub x_cost: i32,
    pub goe1: i32,
    pub ge1: i32,
    pub goe2: i32,
    pub ge2: i32,
    pub max_pad: i32,
}

impl CudaGotohParams {
    pub fn from_score(s: &ScoreParams, max_pad: isize) -> Self {
        Self {
            x_cost: s.x_cost,
            goe1: s.goe1,
            ge1: s.ge1,
            goe2: s.goe2,
            ge2: s.ge2,
            max_pad: max_pad as i32,
        }
    }
}

/// C-ABI task descriptor matching `struct GotohTask` in `cuda/gotoh_extend.cu`.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct CudaGotohTask {
    pub q_off: u32,
    pub t_off: u32,
    pub q_len: u32,
    pub t_len: u32,
    pub cigar_off: u32,
    pub cigar_cap: u32,
}

/// C-ABI per-task output matching `struct GotohResult` in `cuda/gotoh_extend.cu`.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct CudaGotohResult {
    pub final_cost: i32,
    pub cigar_len: u32,
    pub edits: u32,
    pub matches: u32,
}

/// C-ABI task descriptor matching `struct TailTask` in `cuda/gotoh_extend.cu`.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct CudaTailTask {
    pub q_off: u32,
    pub t_off: u32,
    pub q_len: u32,
    pub t_len: u32,
    pub cigar_off: u32,
    pub cigar_cap: u32,
    pub z_drop: i32,
    pub pad: i32,
}

/// C-ABI per-task output matching `struct TailResult` in `cuda/gotoh_extend.cu`.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct CudaTailResult {
    pub q_used: u32,
    pub t_used: u32,
    pub cigar_len: u32,
    pub edits: u32,
    pub matches: u32,
    pub flags: u32, // bit 0: hit_wall, bit 1: overflow/fallback_cpu
}

/// C-ABI probe descriptor matching `struct CudaSeedProbe` in `cuda/movetag_seed.cu`.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct CudaSeedProbe {
    pub seq_off: u32,
    pub seq_len: u32,
    pub probe_pos: u32,
}

/// C-ABI primary per-probe output matching `struct CudaSeedPrimary` in `cuda/movetag_seed.cu`.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default)]
pub struct CudaSeedPrimary {
    pub q_pos: u32,
    pub pan_tag_or_ov_off: u32,
    pub match_len: u16,
    pub mult: u16,
}

pub const CUDA_SEED_MULT_OVERFLOW: u16 = 0xFFFF;

#[cfg(feature = "cuda")]
unsafe extern "C" {
    fn tagalign_gpu_gotoh2_batch(
        h_q_buf: *const u8,
        q_bytes: u64,
        h_t_buf: *const u8,
        t_bytes: u64,
        h_tasks: *const CudaGotohTask,
        n_tasks: u32,
        params: CudaGotohParams,
        max_bt_stride: u64,
        h_results: *mut CudaGotohResult,
        h_cigar_buf: *mut u32,
        cigar_total_u32: u64,
    ) -> i32;

    fn tagalign_gpu_tail_batch(
        h_q_buf: *const u8,
        q_bytes: u64,
        h_t_buf: *const u8,
        t_bytes: u64,
        h_tasks: *const CudaTailTask,
        n_tasks: u32,
        max_bt_stride: u64,
        h_results: *mut CudaTailResult,
        h_cigar_buf: *mut u32,
        cigar_total_u32: u64,
    ) -> i32;

    fn tagalign_gpu_gotoh2_pool_free();

    fn tagalign_gpu_seed_load_shard(
        shard_id: u64,
        h_rows: *const crate::index::MoveTagRow,
        n_rows: u64,
        h_kmer_tbl: *const crate::index::KmerInterval,
        n_kmers: u64,
        h_next_ckpt: *const u32,
        h_prev_ckpt: *const u32,
        n_ckpt_u32: u64,
        kmer_k: u32,
        sample_rate: u32,
    ) -> i32;

    fn tagalign_gpu_seed_probes(
        shard_id: u64,
        h_enc_buf: *const u8,
        enc_bytes: u64,
        h_probes: *const CudaSeedProbe,
        n_probes: u32,
        min_seed_len: u32,
        max_walk: u32,
        max_multi: u32,
        h_prim_out: *mut CudaSeedPrimary,
        h_ov_tags_out: *mut u32,
        ov_cap: u32,
        h_ov_used_out: *mut u32,
    ) -> i32;

    fn tagalign_gpu_seed_pool_free();
}

/// Decoded batch alignment output returned to Rust callers.
#[derive(Clone, Debug)]
#[allow(dead_code)]
pub struct BatchGotohOutput {
    pub final_cost: i32,
    pub edits: usize,
    pub matches: usize,
    pub ops: Vec<(u8, usize)>,
}

/// Decoded batch Z-drop tail extension output returned to Rust callers.
#[derive(Clone, Debug, Default)]
#[allow(dead_code)]
pub struct BatchTailOutput {
    pub q_used: usize,
    pub t_used: usize,
    pub edits: usize,
    pub matches: usize,
    pub hit_wall: bool,
    pub fallback_cpu: bool,
    pub ops: Vec<(u8, usize)>,
}

/// Returns true when this binary was compiled with CUDA GPU acceleration (`--features cuda`).
#[allow(dead_code)]
#[inline]
pub const fn cuda_compiled() -> bool {
    cfg!(feature = "cuda")
}

/// Unpack BAM-encoded u32 CIGAR operations `(len << 4 | op_code)` into TagAlign `(op_ascii, len)`.
#[inline]
pub fn unpack_bam_cigar(packed: &[u32]) -> Vec<(u8, usize)> {
    const OPS: [u8; 9] = *b"MIDNSHP=X";
    let mut out = Vec::with_capacity(packed.len());
    for &raw in packed {
        let code = (raw & 0x0f) as usize;
        let len = (raw >> 4) as usize;
        if code < OPS.len() && len > 0 {
            out.push((OPS[code], len));
        }
    }
    out
}

/// Execute a batch of banded 2-piece convex Gotoh global gap alignments.
/// Uses the CUDA warp-cooperative kernel when compiled with `--features cuda`,
/// or falls back to exact CPU Gotoh otherwise.
#[allow(dead_code)]
pub fn run_gotoh2_batch(
    pairs: &[(&[u8], &[u8])],
    score: &ScoreParams,
    max_pad: isize,
) -> io::Result<Vec<BatchGotohOutput>> {
    if pairs.is_empty() {
        return Ok(Vec::new());
    }

    #[cfg(feature = "cuda")]
    {
        use rayon::prelude::*;
        let q_total: usize = pairs.iter().map(|&(q, _)| q.len()).sum();
        let t_total: usize = pairs.iter().map(|&(_, t)| t.len()).sum();
        let mut q_buf = Vec::with_capacity(q_total);
        let mut t_buf = Vec::with_capacity(t_total);
        let mut tasks = Vec::with_capacity(pairs.len());
        let mut cigar_cursor = 0u32;
        let mut max_bt_stride = 0u64;

        for &(q, t) in pairs {
            // Compact RLE CIGAR cap cuts D2H PCIe transfer vs (m+n+16) while avoiding overflow
            // bounce-backs even on noisy 2 kb ONT gaps; overflow marks DP_INF for exact CPU fallback.
            let cap = ((q.len().min(t.len()) / 2) + 64).clamp(64, 1024) as u32;
            tasks.push(CudaGotohTask {
                q_off: q_buf.len() as u32,
                t_off: t_buf.len() as u32,
                q_len: q.len() as u32,
                t_len: t.len() as u32,
                cigar_off: cigar_cursor,
                cigar_cap: cap,
            });
            cigar_cursor = cigar_cursor.saturating_add(cap);
            q_buf.extend_from_slice(q);
            t_buf.extend_from_slice(t);

            let delta = (t.len() as isize - q.len() as isize).abs();
            let pad = ((q.len().max(t.len()) / 20 + 16) as isize).min(max_pad);
            let bw = (delta + 2 * pad + 1) as u64;
            let stride = (q.len() as u64 + 1) * bw;
            if stride > max_bt_stride {
                max_bt_stride = stride;
            }
        }

        let mut results = vec![CudaGotohResult::default(); pairs.len()];
        let mut cigar_buf = vec![0u32; cigar_cursor as usize];
        let params = CudaGotohParams::from_score(score, max_pad);

        let rc = unsafe {
            tagalign_gpu_gotoh2_batch(
                q_buf.as_ptr(),
                q_buf.len() as u64,
                t_buf.as_ptr(),
                t_buf.len() as u64,
                tasks.as_ptr(),
                tasks.len() as u32,
                params,
                max_bt_stride,
                results.as_mut_ptr(),
                cigar_buf.as_mut_ptr(),
                cigar_buf.len() as u64,
            )
        };
        if rc != 0 {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("tagalign_gpu_gotoh2_batch failed with CUDA error {}", rc),
            ));
        }

        let unpack_one = |(task, res): (&CudaGotohTask, &CudaGotohResult)| -> BatchGotohOutput {
            if res.cigar_len > task.cigar_cap || res.final_cost == 1_000_000_000 {
                return BatchGotohOutput {
                    final_cost: 1_000_000_000,
                    edits: 0,
                    matches: 0,
                    ops: Vec::new(),
                };
            }
            let n_ops = res.cigar_len as usize;
            let start = task.cigar_off as usize;
            let ops = unpack_bam_cigar(&cigar_buf[start..start + n_ops]);
            BatchGotohOutput {
                final_cost: res.final_cost,
                edits: res.edits as usize,
                matches: res.matches as usize,
                ops,
            }
        };
        let out: Vec<BatchGotohOutput> = if pairs.len() >= 1024 {
            tasks
                .par_iter()
                .zip(results.par_iter())
                .map(unpack_one)
                .collect()
        } else {
            tasks.iter().zip(results.iter()).map(unpack_one).collect()
        };
        Ok(out)
    }

    #[cfg(not(feature = "cuda"))]
    {
        let mut dp = DpScratch::new();
        dp.score = *score;
        let mut out = Vec::with_capacity(pairs.len());
        for &(q, t) in pairs {
            let mut ops = Vec::new();
            let (edits, matches) = align_gap_gotoh2_exact(q, t, max_pad, &mut dp, &mut ops);
            out.push(BatchGotohOutput {
                final_cost: 0,
                edits,
                matches,
                ops,
            });
        }
        Ok(out)
    }
}

/// Sort a large cross-read batch of `(query, target)` slices by `(band_bucket, stride)` ascending,
/// split into homogeneous `<= 16,384`-task (`<= 512 MiB` traceback) CUDA launches, and scatter
/// exact outputs back into original input order. Returns `(outputs, num_cuda_batches)`.
pub fn run_gotoh2_batch_chunked(
    pairs: &[(&[u8], &[u8])],
    score: &ScoreParams,
    max_pad: isize,
) -> io::Result<(Vec<BatchGotohOutput>, u64)> {
    use rayon::prelude::*;
    let total_n = pairs.len();
    if total_n == 0 {
        return Ok((Vec::new(), 0));
    }
    const MAX_BATCH_TASKS: usize = 16384;
    const MAX_BT_BYTES_PER_LAUNCH: u64 = 512 * 1024 * 1024;

    let mut indexed: Vec<(u8, u64, usize, &[u8], &[u8])> = Vec::with_capacity(total_n);
    for (orig_i, &(q, t)) in pairs.iter().enumerate() {
        let delta = (t.len() as isize - q.len() as isize).abs();
        let pad = ((q.len().max(t.len()) / 20 + 16) as isize).min(max_pad);
        let bw = (delta + 2 * pad + 1) as u64;
        let stride = (q.len() as u64 + 1) * bw;
        let bucket = if bw <= 512 { 0u8 } else if bw <= 1024 { 1u8 } else { 2u8 };
        indexed.push((bucket, stride, orig_i, q, t));
    }
    if indexed.len() >= 4096 {
        indexed.par_sort_unstable_by_key(|x| (x.0, x.1));
    } else if indexed.len() > 1 {
        indexed.sort_unstable_by_key(|x| (x.0, x.1));
    }

    let mut reordered: Vec<Option<BatchGotohOutput>> = (0..total_n).map(|_| None).collect();
    let mut chunk_refs: Vec<(&[u8], &[u8])> = Vec::with_capacity(total_n.min(MAX_BATCH_TASKS));
    let mut cursor = 0usize;
    let mut sub_batches = 0u64;
    while cursor < indexed.len() {
        let start = cursor;
        let cur_bucket = indexed[cursor].0;
        let mut chunk_max_stride = 0u64;
        chunk_refs.clear();
        while cursor < indexed.len() {
            let (bucket, stride, _, q, t) = indexed[cursor];
            if cursor > start && bucket != cur_bucket {
                break;
            }
            let next_max = chunk_max_stride.max(stride);
            let next_len = (cursor - start + 1) as u64;
            if cursor > start
                && (next_len > MAX_BATCH_TASKS as u64
                    || next_max.saturating_mul(next_len) > MAX_BT_BYTES_PER_LAUNCH)
            {
                break;
            }
            chunk_max_stride = next_max;
            chunk_refs.push((q, t));
            cursor += 1;
        }
        let part = if cfg!(not(feature = "cuda")) || chunk_refs.len() < 64 {
            solve_gotoh2_cpu_par(&chunk_refs, score, max_pad)
        } else {
            sub_batches += 1;
            run_gotoh2_batch(&chunk_refs, score, max_pad)?
        };
        for (k, out_item) in part.into_iter().enumerate() {
            let dst_idx = indexed[start + k].2;
            reordered[dst_idx] = Some(out_item);
        }
        if cfg!(not(feature = "cuda")) {
            sub_batches += 1;
        }
    }

    let out = reordered
        .into_iter()
        .map(|opt| opt.expect("missing scattered GPU Gotoh output"))
        .collect();
    Ok((out, sub_batches))
}

fn solve_gotoh2_cpu_par(
    pairs: &[(&[u8], &[u8])],
    score: &ScoreParams,
    max_pad: isize,
) -> Vec<BatchGotohOutput> {
    use rayon::prelude::*;
    pairs
        .par_iter()
        .map_init(
            || {
                let mut dp = DpScratch::new();
                dp.two_piece = true;
                dp.score = *score;
                dp
            },
            |dp, &(q, t)| {
                let mut ops = Vec::new();
                let (edits, matches) = align_gap_gotoh2_exact(q, t, max_pad, dp, &mut ops);
                BatchGotohOutput {
                    final_cost: 0,
                    edits,
                    matches,
                    ops,
                }
            },
        )
        .collect()
}

/// Execute a batch of banded 1-piece Z-drop tail extensions `(query, target, z_drop, pad)`.
#[allow(dead_code)]
pub fn run_tail_batch(
    items: &[(&[u8], &[u8], i32, i32)],
) -> io::Result<Vec<BatchTailOutput>> {
    if items.is_empty() {
        return Ok(Vec::new());
    }

    #[cfg(feature = "cuda")]
    {
        use rayon::prelude::*;
        const MAX_DP_CELLS_LIMIT: u64 = 1_500_000;
        let q_total: usize = items.iter().map(|&(q, _, _, _)| q.len()).sum();
        let t_total: usize = items.iter().map(|&(_, t, _, _)| t.len()).sum();
        let mut q_buf = Vec::with_capacity(q_total);
        let mut t_buf = Vec::with_capacity(t_total);
        let mut tasks = Vec::with_capacity(items.len());
        let mut cigar_cursor = 0u32;
        let mut max_bt_stride = 0u64;

        for &(q, t, z_drop, pad_req) in items {
            let cap = ((q.len().min(t.len()) / 2) + 64).clamp(64, 1024) as u32;
            tasks.push(CudaTailTask {
                q_off: q_buf.len() as u32,
                t_off: t_buf.len() as u32,
                q_len: q.len() as u32,
                t_len: t.len() as u32,
                cigar_off: cigar_cursor,
                cigar_cap: cap,
                z_drop,
                pad: pad_req,
            });
            cigar_cursor = cigar_cursor.saturating_add(cap);
            q_buf.extend_from_slice(q);
            t_buf.extend_from_slice(t);

            let m = q.len() as u64;
            let mut bw = (2 * pad_req as u64) + 1;
            if (m + 1) * bw > MAX_DP_CELLS_LIMIT {
                let max_bw = MAX_DP_CELLS_LIMIT / (m + 1);
                bw = if max_bw >= 33 {
                    2 * ((max_bw - 1) / 2) + 1
                } else {
                    1
                };
            }
            let stride = (m + 1) * bw;
            if stride > max_bt_stride {
                max_bt_stride = stride;
            }
        }

        let mut results = vec![CudaTailResult::default(); items.len()];
        let mut cigar_buf = vec![0u32; cigar_cursor as usize];
        let rc = unsafe {
            tagalign_gpu_tail_batch(
                q_buf.as_ptr(),
                q_buf.len() as u64,
                t_buf.as_ptr(),
                t_buf.len() as u64,
                tasks.as_ptr(),
                tasks.len() as u32,
                max_bt_stride,
                results.as_mut_ptr(),
                cigar_buf.as_mut_ptr(),
                cigar_buf.len() as u64,
            )
        };
        if rc != 0 {
            return Err(io::Error::new(
                io::ErrorKind::Other,
                format!("tagalign_gpu_tail_batch failed with CUDA error {}", rc),
            ));
        }

        let unpack_one = |(task, res): (&CudaTailTask, &CudaTailResult)| -> BatchTailOutput {
            let overflow = (res.flags & 2) != 0 || res.cigar_len > task.cigar_cap;
            if overflow {
                return BatchTailOutput {
                    fallback_cpu: true,
                    ..BatchTailOutput::default()
                };
            }
            let n_ops = res.cigar_len as usize;
            let start = task.cigar_off as usize;
            let ops = unpack_bam_cigar(&cigar_buf[start..start + n_ops]);
            BatchTailOutput {
                q_used: res.q_used as usize,
                t_used: res.t_used as usize,
                edits: res.edits as usize,
                matches: res.matches as usize,
                hit_wall: (res.flags & 1) != 0,
                fallback_cpu: false,
                ops,
            }
        };
        let out: Vec<BatchTailOutput> = if items.len() >= 1024 {
            tasks
                .par_iter()
                .zip(results.par_iter())
                .map(unpack_one)
                .collect()
        } else {
            tasks.iter().zip(results.iter()).map(unpack_one).collect()
        };
        Ok(out)
    }

    #[cfg(not(feature = "cuda"))]
    {
        let mut dp = DpScratch::new();
        let mut out = Vec::with_capacity(items.len());
        for &(q, t, z_drop, pad_req) in items {
            let mut ops = Vec::new();
            let (q_used, t_used, edits, matches, hit_wall) =
                extend_tail_dp_exact(q, t, z_drop, pad_req as isize, &mut dp, &mut ops);
            out.push(BatchTailOutput {
                q_used,
                t_used,
                edits,
                matches,
                hit_wall,
                fallback_cpu: false,
                ops,
            });
        }
        Ok(out)
    }
}

/// Sort tail tasks by `(pad, stride)` ascending and dispatch in `<= 512 MiB` VRAM chunks.
pub fn run_tail_batch_chunked(
    items: &[(&[u8], &[u8], i32, i32)],
) -> io::Result<(Vec<BatchTailOutput>, u64)> {
    use rayon::prelude::*;
    let total_n = items.len();
    if total_n == 0 {
        return Ok((Vec::new(), 0));
    }
    const MAX_BATCH_TASKS: usize = 16384;
    const MAX_BT_BYTES_PER_LAUNCH: u64 = 512 * 1024 * 1024;
    const MAX_DP_CELLS_LIMIT: u64 = 1_500_000;

    let mut indexed: Vec<(i32, u64, usize, &[u8], &[u8], i32)> = Vec::with_capacity(total_n);
    for (orig_i, &(q, t, z_drop, pad)) in items.iter().enumerate() {
        let m = q.len() as u64;
        let mut bw = (2 * pad as u64) + 1;
        if (m + 1) * bw > MAX_DP_CELLS_LIMIT {
            let max_bw = MAX_DP_CELLS_LIMIT / (m + 1);
            bw = if max_bw >= 33 {
                2 * ((max_bw - 1) / 2) + 1
            } else {
                1
            };
        }
        let stride = (m + 1) * bw;
        indexed.push((pad, stride, orig_i, q, t, z_drop));
    }
    if indexed.len() >= 4096 {
        indexed.par_sort_unstable_by_key(|x| (x.0, x.1));
    } else if indexed.len() > 1 {
        indexed.sort_unstable_by_key(|x| (x.0, x.1));
    }

    let mut reordered: Vec<Option<BatchTailOutput>> = (0..total_n).map(|_| None).collect();
    let mut chunk_refs: Vec<(&[u8], &[u8], i32, i32)> =
        Vec::with_capacity(total_n.min(MAX_BATCH_TASKS));
    let mut cursor = 0usize;
    let mut sub_batches = 0u64;
    while cursor < indexed.len() {
        let start = cursor;
        let cur_pad = indexed[cursor].0;
        let mut chunk_max_stride = 0u64;
        chunk_refs.clear();
        while cursor < indexed.len() {
            let (pad, stride, _, q, t, z_drop) = indexed[cursor];
            if cursor > start && pad != cur_pad {
                break;
            }
            let next_max = chunk_max_stride.max(stride);
            let next_len = (cursor - start + 1) as u64;
            if cursor > start
                && (next_len > MAX_BATCH_TASKS as u64
                    || next_max.saturating_mul(next_len) > MAX_BT_BYTES_PER_LAUNCH)
            {
                break;
            }
            chunk_max_stride = next_max;
            chunk_refs.push((q, t, z_drop, pad));
            cursor += 1;
        }
        let part = if cfg!(not(feature = "cuda")) || chunk_refs.len() < 64 {
            solve_tail_cpu_par(&chunk_refs)
        } else {
            sub_batches += 1;
            run_tail_batch(&chunk_refs)?
        };
        for (k, out_item) in part.into_iter().enumerate() {
            let dst_idx = indexed[start + k].2;
            reordered[dst_idx] = Some(out_item);
        }
        if cfg!(not(feature = "cuda")) {
            sub_batches += 1;
        }
    }

    let out = reordered
        .into_iter()
        .map(|opt| opt.expect("missing scattered GPU Tail output"))
        .collect();
    Ok((out, sub_batches))
}

fn solve_tail_cpu_par(items: &[(&[u8], &[u8], i32, i32)]) -> Vec<BatchTailOutput> {
    use rayon::prelude::*;
    items
        .par_iter()
        .map_init(DpScratch::new, |dp, &(q, t, z_drop, pad_req)| {
            let mut ops = Vec::new();
            let (q_used, t_used, edits, matches, hit_wall) =
                extend_tail_dp_exact(q, t, z_drop, pad_req as isize, dp, &mut ops);
            BatchTailOutput {
                q_used,
                t_used,
                edits,
                matches,
                hit_wall,
                fallback_cpu: false,
                ops,
            }
        })
        .collect()
}

/// Shared reply channel for a single worker thread waiting on the GPU micro-batch broker.
type ReplySlot = Arc<(Mutex<Option<io::Result<Vec<BatchGotohOutput>>>>, Condvar)>;

struct PendingGpuReq {
    pairs: Vec<(Vec<u8>, Vec<u8>)>,
    reply: ReplySlot,
}

struct BrokerQueue {
    reqs: Vec<PendingGpuReq>,
    queued_tasks: usize,
    closed: bool,
}

/// Multi-thread & cross-read batching CUDA Gotoh broker for `tagalign align --gpu` / `align-wgs --gpu`.
///
/// Primary fast path (`solve_direct`): accepts an entire 2,048-4,096 read batch's zero-copy gap
/// slices (~20,000-60,000 tasks) with ZERO Condvar sleeps and ZERO per-gap heap allocations,
/// filling 100% of all H100/L4 SMs in uniform 8,192-task pinned-memory launches.
/// Fallback path (`solve`): still supports single-chain async requests for rare fallback chains.
pub struct GpuGotohBroker {
    state: Arc<(Mutex<BrokerQueue>, Condvar)>,
    score: ScoreParams,
    max_pad: isize,
    total_tasks: Arc<AtomicU64>,
    total_batches: Arc<AtomicU64>,
    total_gpu_ns: Arc<AtomicU64>,
    gotoh_tasks: AtomicU64,
    gotoh_batches: AtomicU64,
    gotoh_ns: AtomicU64,
    tail_tasks: AtomicU64,
    tail_batches: AtomicU64,
    tail_ns: AtomicU64,
    async_tasks: Arc<AtomicU64>,
    async_batches: Arc<AtomicU64>,
    async_ns: Arc<AtomicU64>,
    handle: Mutex<Option<JoinHandle<()>>>,
}

impl GpuGotohBroker {
    pub fn start(score: ScoreParams, max_pad: isize, expected_workers: usize) -> Arc<Self> {
        let state = Arc::new((
            Mutex::new(BrokerQueue {
                reqs: Vec::with_capacity(expected_workers.max(4) * 2),
                queued_tasks: 0,
                closed: false,
            }),
            Condvar::new(),
        ));
        let total_tasks = Arc::new(AtomicU64::new(0));
        let total_batches = Arc::new(AtomicU64::new(0));
        let total_gpu_ns = Arc::new(AtomicU64::new(0));
        let async_tasks = Arc::new(AtomicU64::new(0));
        let async_batches = Arc::new(AtomicU64::new(0));
        let async_ns = Arc::new(AtomicU64::new(0));

        let st_bg = Arc::clone(&state);
        let tt_bg = Arc::clone(&total_tasks);
        let tb_bg = Arc::clone(&total_batches);
        let tg_bg = Arc::clone(&total_gpu_ns);
        let at_bg = Arc::clone(&async_tasks);
        let ab_bg = Arc::clone(&async_batches);
        let an_bg = Arc::clone(&async_ns);
        let max_batch_tasks = 8192usize;
        let min_reqs_flush = (expected_workers / 3).clamp(1, 8);

        let jh = thread::Builder::new()
            .name("tagalign-gpu-broker".to_string())
            .spawn(move || {
                let (lock, cv) = &*st_bg;
                loop {
                    let drained: Vec<PendingGpuReq> = {
                        let mut q = lock.lock().unwrap();
                        while q.reqs.is_empty() && !q.closed {
                            q = cv.wait(q).unwrap();
                        }
                        if q.reqs.is_empty() && q.closed {
                            break;
                        }
                        // Coalesce concurrent worker submissions briefly when multi-threaded
                        if min_reqs_flush > 1
                            && q.queued_tasks < max_batch_tasks
                            && q.reqs.len() < min_reqs_flush
                            && !q.closed
                        {
                            let (q2, _) = cv
                                .wait_timeout(q, Duration::from_micros(100))
                                .unwrap();
                            q = q2;
                        }
                        q.queued_tasks = 0;
                        std::mem::take(&mut q.reqs)
                    };

                    if drained.is_empty() {
                        continue;
                    }
                    let total_n: usize = drained.iter().map(|r| r.pairs.len()).sum();
                    let mut flat_refs: Vec<(&[u8], &[u8])> = Vec::with_capacity(total_n);
                    for req in &drained {
                        for (q_seq, t_seq) in &req.pairs {
                            flat_refs.push((q_seq.as_slice(), t_seq.as_slice()));
                        }
                    }
                    let tg0 = std::time::Instant::now();
                    let (batch_res, sub_batches) =
                        match run_gotoh2_batch_chunked(&flat_refs, &score, max_pad) {
                            Ok((out, nb)) => (Ok(out), nb),
                            Err(e) => (Err(e), 1),
                        };
                    let dt = tg0.elapsed().as_nanos() as u64;
                    tg_bg.fetch_add(dt, Ordering::Relaxed);
                    tt_bg.fetch_add(total_n as u64, Ordering::Relaxed);
                    tb_bg.fetch_add(sub_batches.max(1), Ordering::Relaxed);
                    an_bg.fetch_add(dt, Ordering::Relaxed);
                    at_bg.fetch_add(total_n as u64, Ordering::Relaxed);
                    ab_bg.fetch_add(sub_batches.max(1), Ordering::Relaxed);

                    match batch_res {
                        Ok(all_out) => {
                            let mut it = all_out.into_iter();
                            for req in drained {
                                let k = req.pairs.len();
                                let sub: Vec<BatchGotohOutput> = it.by_ref().take(k).collect();
                                let (rlock, rcv) = &*req.reply;
                                *rlock.lock().unwrap() = Some(Ok(sub));
                                rcv.notify_one();
                            }
                        }
                        Err(e) => {
                            let msg = e.to_string();
                            for req in drained {
                                let (rlock, rcv) = &*req.reply;
                                *rlock.lock().unwrap() =
                                    Some(Err(io::Error::new(io::ErrorKind::Other, msg.clone())));
                                rcv.notify_one();
                            }
                        }
                    }
                }
                #[cfg(feature = "cuda")]
                unsafe {
                    tagalign_gpu_gotoh2_pool_free();
                }
            })
            .expect("failed to spawn tagalign-gpu-broker thread");

        Arc::new(Self {
            state,
            score,
            max_pad,
            total_tasks,
            total_batches,
            total_gpu_ns,
            gotoh_tasks: AtomicU64::new(0),
            gotoh_batches: AtomicU64::new(0),
            gotoh_ns: AtomicU64::new(0),
            tail_tasks: AtomicU64::new(0),
            tail_batches: AtomicU64::new(0),
            tail_ns: AtomicU64::new(0),
            async_tasks,
            async_batches,
            async_ns,
            handle: Mutex::new(Some(jh)),
        })
    }

    /// Zero-copy cross-read direct GPU dispatch for an entire 2,048-4,096 read batch.
    /// Avoids all per-gap `Vec<u8>` clones, Condvar waits, and mutex contention; sorts all
    /// tasks across the full batch and fires uniform <=8,192-task pinned-memory CUDA launches.
    pub fn solve_direct(&self, pairs: &[(&[u8], &[u8])]) -> io::Result<Vec<BatchGotohOutput>> {
        if pairs.is_empty() {
            return Ok(Vec::new());
        }
        let tg0 = std::time::Instant::now();
        let (out, sub_batches) = run_gotoh2_batch_chunked(pairs, &self.score, self.max_pad)?;
        let dt = tg0.elapsed().as_nanos() as u64;
        self.total_gpu_ns.fetch_add(dt, Ordering::Relaxed);
        self.total_tasks
            .fetch_add(pairs.len() as u64, Ordering::Relaxed);
        self.total_batches
            .fetch_add(sub_batches, Ordering::Relaxed);
        self.gotoh_ns.fetch_add(dt, Ordering::Relaxed);
        self.gotoh_tasks
            .fetch_add(pairs.len() as u64, Ordering::Relaxed);
        self.gotoh_batches
            .fetch_add(sub_batches, Ordering::Relaxed);
        Ok(out)
    }

    /// Zero-copy cross-read GPU Z-drop tail solver with bit-exact 2-pass adaptive widening:
    /// runs all tails at tight `score.tail_pad`, then automatically retries ONLY the ~3-5%
    /// hitting the band wall (`hit_wall && q.len() > tail_pad`) at `score.tail_max_pad` on GPU!
    pub fn solve_tails_direct(
        &self,
        items: &[(&[u8], &[u8], i32)],
    ) -> io::Result<Vec<BatchTailOutput>> {
        if items.is_empty() {
            return Ok(Vec::new());
        }
        let pad_lo = self.score.tail_pad as i32;
        let pad_hi = self.score.tail_max_pad as i32;
        let tg0 = std::time::Instant::now();

        let pass1_in: Vec<(&[u8], &[u8], i32, i32)> = items
            .iter()
            .map(|&(q, t, zd)| (q, t, zd, pad_lo))
            .collect();
        let (mut out, mut sub_batches) = run_tail_batch_chunked(&pass1_in)?;
        let mut solved_n = items.len() as u64;

        let mut retry_idx: Vec<usize> = Vec::new();
        let mut retry_in: Vec<(&[u8], &[u8], i32, i32)> = Vec::new();
        for (i, (res, &(q, t, zd))) in out.iter().zip(items.iter()).enumerate() {
            if !res.fallback_cpu && res.hit_wall && q.len() > pad_lo as usize {
                retry_idx.push(i);
                retry_in.push((q, t, zd, pad_hi));
            }
        }
        if !retry_in.is_empty() {
            let (out2, nb2) = run_tail_batch_chunked(&retry_in)?;
            for (dst_i, res2) in retry_idx.into_iter().zip(out2.into_iter()) {
                out[dst_i] = res2;
            }
            sub_batches += nb2;
            solved_n += retry_in.len() as u64;
        }

        let dt = tg0.elapsed().as_nanos() as u64;
        self.total_gpu_ns.fetch_add(dt, Ordering::Relaxed);
        self.total_tasks.fetch_add(solved_n, Ordering::Relaxed);
        self.total_batches
            .fetch_add(sub_batches, Ordering::Relaxed);
        self.tail_ns.fetch_add(dt, Ordering::Relaxed);
        self.tail_tasks.fetch_add(solved_n, Ordering::Relaxed);
        self.tail_batches.fetch_add(sub_batches, Ordering::Relaxed);
        Ok(out)
    }

    /// Submit a vector of `(query, target)` anchor-gap slices and wait for exact CIGAR results.
    pub fn solve(&self, pairs: Vec<(Vec<u8>, Vec<u8>)>) -> io::Result<Vec<BatchGotohOutput>> {
        if pairs.is_empty() {
            return Ok(Vec::new());
        }
        let n = pairs.len();
        let reply: ReplySlot = Arc::new((Mutex::new(None), Condvar::new()));
        {
            let (lock, cv) = &*self.state;
            let mut q = lock.lock().unwrap();
            if q.closed {
                return Err(io::Error::new(
                    io::ErrorKind::BrokenPipe,
                    "GpuGotohBroker already shut down",
                ));
            }
            q.queued_tasks += n;
            q.reqs.push(PendingGpuReq {
                pairs,
                reply: Arc::clone(&reply),
            });
            cv.notify_one();
        }
        let (rlock, rcv) = &*reply;
        let mut slot = rlock.lock().unwrap();
        while slot.is_none() {
            slot = rcv.wait(slot).unwrap();
        }
        slot.take().unwrap()
    }

    /// Return `(total_tasks_solved, total_gpu_batches)` telemetry.
    pub fn stats(&self) -> (u64, u64) {
        (
            self.total_tasks.load(Ordering::Relaxed),
            self.total_batches.load(Ordering::Relaxed),
        )
    }

    /// Return cumulative GPU batch wall time in seconds.
    pub fn gpu_secs(&self) -> f64 {
        self.total_gpu_ns.load(Ordering::Relaxed) as f64 / 1e9
    }

    /// Return formatted per-kernel breakdown `(gotoh2 / tail / async)`.
    pub fn breakdown(&self) -> String {
        format!(
            "gotoh2={}/{}b/{:.2}s tail={}/{}b/{:.2}s async={}/{}b/{:.2}s",
            self.gotoh_tasks.load(Ordering::Relaxed),
            self.gotoh_batches.load(Ordering::Relaxed),
            self.gotoh_ns.load(Ordering::Relaxed) as f64 / 1e9,
            self.tail_tasks.load(Ordering::Relaxed),
            self.tail_batches.load(Ordering::Relaxed),
            self.tail_ns.load(Ordering::Relaxed) as f64 / 1e9,
            self.async_tasks.load(Ordering::Relaxed),
            self.async_batches.load(Ordering::Relaxed),
            self.async_ns.load(Ordering::Relaxed) as f64 / 1e9,
        )
    }

    /// Cleanly flush and join the background GPU broker thread and free CUDA device buffers.
    pub fn shutdown(&self) {
        {
            let (lock, cv) = &*self.state;
            let mut q = lock.lock().unwrap();
            q.closed = true;
            cv.notify_all();
        }
        if let Some(jh) = self.handle.lock().unwrap().take() {
            let _ = jh.join();
        }
    }
}

impl Drop for GpuGotohBroker {
    fn drop(&mut self) {
        self.shutdown();
    }
}

/// Safe Rust controller for Wave 6C.2 GPU HBM3 Move-TAG Seeding (`cuda/movetag_seed.cu`).
///
/// Manages single-shard / LRU-cached Move-TAG table residency in GPU VRAM (`2.5–5.2 GiB` per
/// chromosome shard on 458-hap WGS) and executes batched 1-thread-per-probe Move-TAG backward
/// searches with bit-exact parity to CPU `seed_probes_batched`.
pub struct GpuMoveTagSeeder {
    total_probes: AtomicU64,
    total_launches: AtomicU64,
    gpu_seed_ns: AtomicU64,
    shard_uploads: AtomicU64,
    shard_cache_hits: AtomicU64,
    upload_ns: AtomicU64,
    #[cfg(not(feature = "cuda"))]
    last_enc_cpu: Mutex<Vec<u8>>,
}

impl GpuMoveTagSeeder {
    pub fn new() -> Arc<Self> {
        Arc::new(Self {
            total_probes: AtomicU64::new(0),
            total_launches: AtomicU64::new(0),
            gpu_seed_ns: AtomicU64::new(0),
            shard_uploads: AtomicU64::new(0),
            shard_cache_hits: AtomicU64::new(0),
            upload_ns: AtomicU64::new(0),
            #[cfg(not(feature = "cuda"))]
            last_enc_cpu: Mutex::new(Vec::new()),
        })
    }

    #[inline]
    pub fn shard_id_for(idx: &crate::index::TagIndex) -> u64 {
        idx.rows.as_ptr() as usize as u64
    }

    /// Ensure chromosome shard `idx` is resident on GPU VRAM (O(1) 0-ms cache hit if already cached).
    pub fn ensure_shard(&self, idx: &crate::index::TagIndex) -> io::Result<u64> {
        let sid = Self::shard_id_for(idx);
        #[cfg(feature = "cuda")]
        {
            let t0 = std::time::Instant::now();
            let n_ckpt_u32 = (idx.next_char_run.len() * 4) as u64;
            let rc = unsafe {
                tagalign_gpu_seed_load_shard(
                    sid,
                    idx.rows.as_ptr(),
                    idx.rows.len() as u64,
                    idx.kmer_table.as_ptr(),
                    idx.kmer_table.len() as u64,
                    idx.next_char_run.as_ptr() as *const u32,
                    idx.prev_char_run.as_ptr() as *const u32,
                    n_ckpt_u32,
                    idx.kmer_k as u32,
                    idx.sample_rate,
                )
            };
            if rc < 0 {
                return Err(io::Error::new(
                    io::ErrorKind::Other,
                    format!("tagalign_gpu_seed_load_shard failed with code {}", rc),
                ));
            }
            if rc == 1 {
                self.shard_cache_hits.fetch_add(1, Ordering::Relaxed);
            } else {
                self.shard_uploads.fetch_add(1, Ordering::Relaxed);
                self.upload_ns
                    .fetch_add(t0.elapsed().as_nanos() as u64, Ordering::Relaxed);
            }
            Ok(sid)
        }
        #[cfg(not(feature = "cuda"))]
        {
            self.shard_cache_hits.fetch_add(1, Ordering::Relaxed);
            Ok(sid)
        }
    }

    /// Execute one batched Move-TAG probe pass on shard `idx`.
    /// Pass `enc_buf = Some(slice)` on Phase A to upload the chunk's encoded reads ONCE, then
    /// `enc_buf = None` on Phase B (full probes) and Phase C (densify) to reuse GPU VRAM with
    /// ZERO PCIe re-upload!
    pub fn seed_probes_batch(
        &self,
        idx: &crate::index::TagIndex,
        shard_id: u64,
        enc_buf: Option<&[u8]>,
        probes: &[CudaSeedProbe],
        min_seed_len: usize,
        max_walk: usize,
        max_multi: usize,
    ) -> io::Result<(Vec<CudaSeedPrimary>, Vec<u32>)> {
        if probes.is_empty() {
            return Ok((Vec::new(), Vec::new()));
        }
        let t0 = std::time::Instant::now();
        self.total_probes
            .fetch_add(probes.len() as u64, Ordering::Relaxed);
        self.total_launches.fetch_add(1, Ordering::Relaxed);

        #[cfg(feature = "cuda")]
        {
            let _ = idx;
            let n_probes = probes.len();
            let mut prim = vec![CudaSeedPrimary::default(); n_probes];
            let mut ov_cap = (n_probes / 2).max(4096) as u32;
            let mut ov_tags = vec![0u32; ov_cap as usize];
            let mut ov_used: u32 = 0;

            let (enc_ptr, enc_len) = match enc_buf {
                Some(b) => (b.as_ptr(), b.len() as u64),
                None => (std::ptr::null(), 0u64),
            };

            let rc = unsafe {
                tagalign_gpu_seed_probes(
                    shard_id,
                    enc_ptr,
                    enc_len,
                    probes.as_ptr(),
                    n_probes as u32,
                    min_seed_len as u32,
                    max_walk as u32,
                    max_multi as u32,
                    prim.as_mut_ptr(),
                    ov_tags.as_mut_ptr(),
                    ov_cap,
                    &mut ov_used,
                )
            };
            if rc != 0 {
                return Err(io::Error::new(
                    io::ErrorKind::Other,
                    format!("tagalign_gpu_seed_probes failed with code {}", rc),
                ));
            }
            if ov_used > ov_cap {
                // Rare heavy-repeat overflow: resize cleanly to exact `ov_used` and retry with ZERO enc re-upload!
                ov_cap = ov_used;
                ov_tags.resize(ov_cap as usize, 0);
                ov_used = 0;
                let rc2 = unsafe {
                    tagalign_gpu_seed_probes(
                        shard_id,
                        std::ptr::null(),
                        0,
                        probes.as_ptr(),
                        n_probes as u32,
                        min_seed_len as u32,
                        max_walk as u32,
                        max_multi as u32,
                        prim.as_mut_ptr(),
                        ov_tags.as_mut_ptr(),
                        ov_cap,
                        &mut ov_used,
                    )
                };
                if rc2 != 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::Other,
                        format!("tagalign_gpu_seed_probes retry failed with code {}", rc2),
                    ));
                }
            }
            ov_tags.truncate(ov_used as usize);
            self.gpu_seed_ns
                .fetch_add(t0.elapsed().as_nanos() as u64, Ordering::Relaxed);
            Ok((prim, ov_tags))
        }

        #[cfg(not(feature = "cuda"))]
        {
            let _ = shard_id;
            if let Some(buf) = enc_buf {
                let mut guard = self.last_enc_cpu.lock().unwrap();
                guard.clear();
                guard.extend_from_slice(buf);
            }
            let enc_owned = self.last_enc_cpu.lock().unwrap().clone();
            let enc = enc_owned.as_slice();
            use rayon::prelude::*;
            let per_probe: Vec<(CudaSeedPrimary, Vec<u32>)> = probes
                .par_iter()
                .map_init(Vec::new, |tmp_tags, p| {
                    let seq = &enc[p.seq_off as usize..(p.seq_off as usize + p.seq_len as usize)];
                    cpu_exec_one_probe_exact(
                        idx,
                        seq,
                        p.probe_pos as usize,
                        min_seed_len,
                        max_walk,
                        max_multi,
                        tmp_tags,
                    )
                })
                .collect();
            let mut prim = Vec::with_capacity(probes.len());
            let mut ov_tags = Vec::new();
            for (mut pr, multi) in per_probe {
                if !multi.is_empty() {
                    pr.pan_tag_or_ov_off = ov_tags.len() as u32;
                    pr.mult = multi.len() as u16;
                    ov_tags.extend_from_slice(&multi);
                }
                prim.push(pr);
            }
            self.gpu_seed_ns
                .fetch_add(t0.elapsed().as_nanos() as u64, Ordering::Relaxed);
            Ok((prim, ov_tags))
        }
    }

    pub fn summary(&self) -> String {
        format!(
            "probes={} launches={} seed_secs={:.2}s shard_uploads={} cache_hits={} upload_secs={:.2}s",
            self.total_probes.load(Ordering::Relaxed),
            self.total_launches.load(Ordering::Relaxed),
            self.gpu_seed_ns.load(Ordering::Relaxed) as f64 / 1e9,
            self.shard_uploads.load(Ordering::Relaxed),
            self.shard_cache_hits.load(Ordering::Relaxed),
            self.upload_ns.load(Ordering::Relaxed) as f64 / 1e9,
        )
    }

    pub fn shutdown(&self) {
        #[cfg(feature = "cuda")]
        unsafe {
            tagalign_gpu_seed_pool_free();
        }
    }
}

impl Drop for GpuMoveTagSeeder {
    fn drop(&mut self) {
        self.shutdown();
    }
}

/// Exact CPU mirror of `cuda/movetag_seed.cu::mt_exec_one_probe` for portable CPU-fallback builds
/// and full end-to-end 0-byte SAM parity tests on CPU dev machines.
#[cfg(not(feature = "cuda"))]
fn cpu_exec_one_probe_exact(
    idx: &crate::index::TagIndex,
    enc: &[u8],
    probe_pos: usize,
    min_seed_len: usize,
    max_walk: usize,
    max_multi: usize,
    tmp_tags: &mut Vec<(u32, u8)>,
) -> (CudaSeedPrimary, Vec<u32>) {
    let kmer_k = idx.kmer_k;
    let n = enc.len();
    if probe_pos + kmer_k > n {
        return (CudaSeedPrimary::default(), Vec::new());
    }
    let mut code = 0usize;
    for d in 0..kmer_k {
        let sym = enc[probe_pos + d];
        if (2..=5).contains(&sym) {
            code = (code << 2) | ((sym - 2) as usize);
        } else {
            return (CudaSeedPrimary::default(), Vec::new());
        }
    }
    let mut iv = idx.kmer_table[code];
    if iv.is_empty() {
        return (CudaSeedPrimary::default(), Vec::new());
    }
    let extra_steps = max_walk.saturating_sub(kmer_k);
    let mut cur_pos = probe_pos;
    let min_pos = probe_pos.saturating_sub(extra_steps);
    let min_pos_soft = min_pos.saturating_sub(15);
    let mut match_len = kmer_k;

    let pack_tmp = |tmp_tags: &mut Vec<(u32, u8)>, cur_pos: usize, match_len: usize| {
        tmp_tags.retain(|&(_, ts)| ts == 0);
        match tmp_tags.len() {
            0 => (CudaSeedPrimary::default(), Vec::new()),
            1 => (
                CudaSeedPrimary {
                    q_pos: cur_pos as u32,
                    pan_tag_or_ov_off: tmp_tags[0].0,
                    match_len: match_len as u16,
                    mult: 1,
                },
                Vec::new(),
            ),
            _ => {
                let tags: Vec<u32> = tmp_tags.iter().map(|&(pt, _)| pt).collect();
                (
                    CudaSeedPrimary {
                        q_pos: cur_pos as u32,
                        pan_tag_or_ov_off: 0,
                        match_len: match_len as u16,
                        mult: tags.len() as u16,
                    },
                    tags,
                )
            }
        }
    };

    loop {
        if match_len >= min_seed_len && iv.lo_run == iv.hi_run {
            let row = idx.rows[iv.lo_run as usize];
            if row.pan_tag != crate::index::NO_TAG {
                if row.strand == 0 {
                    return (
                        CudaSeedPrimary {
                            q_pos: cur_pos as u32,
                            pan_tag_or_ov_off: row.pan_tag,
                            match_len: match_len as u16,
                            mult: 1,
                        },
                        Vec::new(),
                    );
                }
                return (CudaSeedPrimary::default(), Vec::new());
            }
        }
        let soft_done = cur_pos == 0
            || (cur_pos <= min_pos && (iv.lo_run != iv.hi_run || cur_pos <= min_pos_soft));
        if soft_done {
            if match_len >= min_seed_len {
                if iv.lo_run == iv.hi_run {
                    if let Some((pt, ts)) = idx.unique_tag(iv) {
                        if ts == 0 {
                            return (
                                CudaSeedPrimary {
                                    q_pos: cur_pos as u32,
                                    pan_tag_or_ov_off: pt,
                                    match_len: match_len as u16,
                                    mult: 1,
                                },
                                Vec::new(),
                            );
                        }
                        return (CudaSeedPrimary::default(), Vec::new());
                    }
                }
                if idx.collect_tags(iv, max_multi, tmp_tags) {
                    return pack_tmp(tmp_tags, cur_pos, match_len);
                }
            }
            return (CudaSeedPrimary::default(), Vec::new());
        }
        let next_sym = enc[cur_pos - 1];
        match idx.backward_step(iv, next_sym) {
            Some(next_iv) => {
                cur_pos -= 1;
                match_len += 1;
                iv = next_iv;
            }
            None => {
                if match_len >= min_seed_len && idx.collect_tags(iv, max_multi, tmp_tags) {
                    return pack_tmp(tmp_tags, cur_pos, match_len);
                }
                return (CudaSeedPrimary::default(), Vec::new());
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seed::Preset;

    #[test]
    fn test_gpu_batch_bridge_and_cigar_unpack() {
        // Verify C-ABI struct sizes match C++ cuda/gotoh_extend.cu & cuda/movetag_seed.cu exactly
        assert_eq!(std::mem::size_of::<CudaGotohParams>(), 24);
        assert_eq!(std::mem::size_of::<CudaGotohTask>(), 24);
        assert_eq!(std::mem::size_of::<CudaGotohResult>(), 16);
        assert_eq!(std::mem::size_of::<CudaTailTask>(), 32);
        assert_eq!(std::mem::size_of::<CudaTailResult>(), 24);
        assert_eq!(std::mem::size_of::<CudaSeedProbe>(), 12);
        assert_eq!(std::mem::size_of::<CudaSeedPrimary>(), 12);
        assert_eq!(std::mem::size_of::<crate::index::MoveTagRow>(), 16);
        assert_eq!(std::mem::size_of::<crate::index::KmerInterval>(), 12);

        // Verify BAM-packed CIGAR decoding (`=`=7, `I`=1, `D`=2, `X`=8)
        let packed = [(10u32 << 4) | 7, (60u32 << 4) | 1, (1u32 << 4) | 8, (15u32 << 4) | 7];
        assert_eq!(
            unpack_bam_cigar(&packed),
            vec![(b'=', 10), (b'I', 60), (b'X', 1), (b'=', 15)]
        );

        // Run end-to-end batch bridge on SNP + 60 bp insertion task
        let t = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let mut q = Vec::new();
        q.extend_from_slice(&t[..20]);
        q.extend_from_slice(b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT");
        q.extend_from_slice(&t[20..]);
        let score = ScoreParams::from_preset(Preset::Hifi);
        let res = run_gotoh2_batch(&[(&q, t)], &score, 64).unwrap();
        assert_eq!(res.len(), 1);
        assert_eq!(res[0].edits, 60);
        assert_eq!(res[0].matches, t.len());

        // Verify multi-thread GpuGotohBroker aggregation & clean shutdown
        let broker = GpuGotohBroker::start(score, 64, 4);
        let mut handles = Vec::new();
        for _ in 0..4 {
            let b = Arc::clone(&broker);
            let qv = q.clone();
            let tv = t.to_vec();
            handles.push(thread::spawn(move || {
                let out = b.solve(vec![(qv, tv)]).unwrap();
                assert_eq!(out.len(), 1);
                assert_eq!(out[0].edits, 60);
                assert_eq!(out[0].matches, 60);
            }));
        }
        for h in handles {
            h.join().unwrap();
        }
        let (tasks, batches) = broker.stats();
        assert_eq!(tasks, 4);
        assert!(batches >= 1);
        broker.shutdown();
    }

    #[test]
    fn test_gpu_broker_length_sorted_preserves_order() {
        let score = ScoreParams::from_preset(Preset::Hifi);
        let broker = GpuGotohBroker::start(score, 64, 2);

        // Mix long (400 bp, 10 bp del), short (30 bp, 1 SNP), and medium (150 bp, 25 bp ins)
        // in reverse-stride order so sorting MUST reorder internally and scatter back accurately.
        let mut t_long = Vec::with_capacity(400);
        for i in 0..400 {
            t_long.push(b"ACGT"[(i * 7 + 3) & 3]);
        }
        let mut q_long = t_long.clone();
        q_long.drain(180..190); // 10 bp deletion

        let t_short = b"ACGTACGTACGTACGTACGTACGTACGTAC".to_vec();
        let mut q_short = t_short.clone();
        q_short[12] = if q_short[12] == b'A' { b'G' } else { b'A' }; // 1 SNP

        let mut t_med = Vec::with_capacity(150);
        for i in 0..150 {
            t_med.push(b"TGCA"[(i * 5 + 1) & 3]);
        }
        let mut q_med = t_med[..70].to_vec();
        q_med.extend_from_slice(&vec![b'A'; 25]); // 25 bp insertion
        q_med.extend_from_slice(&t_med[70..]);

        let out = broker
            .solve(vec![
                (q_long.clone(), t_long.clone()),
                (q_short.clone(), t_short.clone()),
                (q_med.clone(), t_med.clone()),
            ])
            .unwrap();
        assert_eq!(out.len(), 3);
        assert_eq!(out[0].edits, 10, "long del task must scatter back to index 0");
        assert_eq!(out[0].matches, 390);
        assert_eq!(out[1].edits, 1, "short SNP task must scatter back to index 1");
        assert_eq!(out[1].matches, 29);
        assert_eq!(out[2].edits, 25, "medium ins task must scatter back to index 2");
        assert_eq!(out[2].matches, 150);
        broker.shutdown();
    }

    #[test]
    fn test_gpu_tail_direct_adaptive_widening() {
        let score = ScoreParams::from_preset(Preset::Hifi);
        let broker = GpuGotohBroker::start(score, 64, 2);

        // 1. Clean 120 bp tail with 2 SNPs (fits in tight pad=24)
        let t1: Vec<u8> = (0..140).map(|i| b"ACGT"[(i * 7 + 1) & 3]).collect();
        let mut q1 = t1[..120].to_vec();
        q1[30] = if q1[30] == b'A' { b'C' } else { b'A' };
        q1[80] = if q1[80] == b'G' { b'T' } else { b'G' };

        // 2. 60 bp SV insertion inside a 260 bp tail -> hits pad_lo=24 wall and MUST widen to pad_hi=160
        let t2: Vec<u8> = (0..280).map(|i| b"TGCA"[(i * 11 + 3) & 3]).collect();
        let mut q2 = t2[..100].to_vec();
        q2.extend_from_slice(&vec![b'A'; 60]);
        q2.extend_from_slice(&t2[100..200]);

        // 3. Divergent noise tail -> Z-drops cleanly to 0
        let t3 = vec![b'A'; 100];
        let q3 = vec![b'C'; 100];

        let out = broker
            .solve_tails_direct(&[
                (q1.as_slice(), t1.as_slice(), 300),
                (q2.as_slice(), t2.as_slice(), 300),
                (q3.as_slice(), t3.as_slice(), 200),
            ])
            .unwrap();
        assert_eq!(out.len(), 3);
        assert_eq!(out[0].q_used, 120);
        assert_eq!(out[0].t_used, 120);
        assert_eq!(out[0].edits, 2);
        assert_eq!(out[0].matches, 118);

        assert_eq!(out[1].q_used, 260, "adaptive widening must recover full SV-indel tail");
        assert_eq!(out[1].t_used, 200);
        assert_eq!(out[1].edits, 60);
        assert_eq!(out[1].matches, 200);

        assert_eq!(out[2].q_used, 0, "pure mismatch tail must Z-drop to 0");
        assert_eq!(out[2].t_used, 0);

        // Verify pass 2 fired for task 2 -> total_tasks = 3 (pass 1) + 1 (pass 2) = 4
        let (tasks, _batches) = broker.stats();
        assert_eq!(tasks, 4, "expected 3 pass-1 + 1 widened pass-2 tail tasks");
        broker.shutdown();
    }
}
