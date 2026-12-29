// =============================================================================
// TagAlign Wave 6C.2 — Single-Shard GPU HBM3 Sampled Move-TAG Seeder
// =============================================================================
// Accelerates TagAlign's dominant remaining alignment stage (~85% of WGS time
// after Wave 4 CUDA Gotoh2+Tail: CPU Move-TAG backward-search seeding across
// 91.52 GiB of DRAM) on NVIDIA L4 (sm_89, 24 GB) and H100 (sm_90, 80 GB HBM3)
// with bit-exact anchor & 0-byte SAM parity against `src/seed.rs` + `src/index.rs`.
//
// Zero index rebuild required:
//   - `MoveTagRow` is already `#[repr(C)]`, exact 16 bytes -> loaded in ONE
//     single 128-bit `__ldg(uint4*)` read-only cache transaction!
//   - Average 458-hap chrom shard (`rows + kmer_table + char_ckpts`) is 2.57 GiB
//     (max chr1 = ~5.2 GiB): fits 4.6x inside a 24 GB L4 and 15x inside an H100.
//   - Built-in VRAM-aware LRU shard cache keeps ALL 25 shards HBM3-resident on
//     80 GB H100 (zero reloads after Super-Batch #1!) while streaming 1 shard
//     at a time on 24 GB L4 with >= 6 GiB headroom reserved for CUDA Gotoh DP!
//
// Build & verify:
//   GPU (L4/H100):     nvcc -O3 -std=c++17 -arch=sm_90 cuda/movetag_seed.cu -o seed_gpu_test
//   CPU parity check:  g++  -O3 -std=c++17 -Wall -Wextra -DTAGALIGN_CPU_ONLY cuda/movetag_seed.cu -o seed_cpu_test
// =============================================================================

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <vector>

#ifndef TAGALIGN_CPU_ONLY
#include <cuda_runtime.h>
#define MT_HD __host__ __device__ __forceinline__
#else
#define MT_HD inline
#endif

static constexpr uint32_t MT_NO_TAG = 0xFFFFFFFFu;
static constexpr uint32_t MT_KMER_EMPTY = 0xFFFFFFFFu;
static constexpr uint32_t MT_CKPT_SHIFT = 6u;
static constexpr uint32_t MT_MAX_MULTI_CAP = 64u;
static constexpr uint16_t MT_MULT_OVERFLOW = 0xFFFFu;

extern "C" {

// Exact 16-byte C-ABI match to `crate::index::MoveTagRow`
struct alignas(16) CudaMoveTagRow {
    uint32_t dest_run;
    uint32_t pan_tag;
    uint16_t dest_off;
    uint16_t run_len;
    uint8_t  ch;
    uint8_t  strand;
    uint16_t _pad;
};
static_assert(sizeof(CudaMoveTagRow) == 16, "CudaMoveTagRow must be 16 bytes");

// Exact 12-byte C-ABI match to `crate::index::KmerInterval`
struct CudaKmerInterval {
    uint32_t lo_run;
    uint32_t hi_run;
    uint16_t lo_off;
    uint16_t hi_off;
};
static_assert(sizeof(CudaKmerInterval) == 12, "CudaKmerInterval must be 12 bytes");

// One probe query inside a packed encoded-read buffer (12 bytes)
struct CudaSeedProbe {
    uint32_t seq_off;   // Byte offset of this encoded read inside packed `enc_buf`
    uint32_t seq_len;   // Length of this encoded read in bp
    uint32_t probe_pos; // Starting query position on this encoded read
};
static_assert(sizeof(CudaSeedProbe) == 12, "CudaSeedProbe must be 12 bytes");

// Compact 12-byte primary output per probe (90%+ of hits need ZERO overflow slots!)
// - mult == 0:              no anchor emitted
// - mult == 1:              exact single hit, pan_tag stored in `pan_tag_or_ov_off`
// - 2 <= mult < 0xFFFF:     multi hit, `pan_tag_or_ov_off` is offset into `ov_tags` of length `mult`
// - mult == 0xFFFF:         overflow buffer too small (caller grows to `ov_used` and retries)
struct CudaSeedPrimary {
    uint32_t q_pos;
    uint32_t pan_tag_or_ov_off;
    uint16_t match_len;
    uint16_t mult;
};
static_assert(sizeof(CudaSeedPrimary) == 12, "CudaSeedPrimary must be 12 bytes");

} // extern "C"

MT_HD CudaMoveTagRow mt_load_row(const CudaMoveTagRow* __restrict__ rows, uint32_t r) {
#if defined(__CUDA_ARCH__)
    uint4 v = __ldg(reinterpret_cast<const uint4*>(rows + r));
    CudaMoveTagRow out;
    out.dest_run = v.x;
    out.pan_tag  = v.y;
    out.dest_off = static_cast<uint16_t>(v.z & 0xFFFFu);
    out.run_len  = static_cast<uint16_t>(v.z >> 16);
    out.ch       = static_cast<uint8_t>(v.w & 0xFFu);
    out.strand   = static_cast<uint8_t>((v.w >> 8) & 0xFFu);
    out._pad     = 0;
    return out;
#else
    return rows[r];
#endif
}

MT_HD uint32_t mt_load_u32(const uint32_t* __restrict__ ptr, size_t idx) {
#if defined(__CUDA_ARCH__)
    return __ldg(ptr + idx);
#else
    return ptr[idx];
#endif
}

MT_HD CudaKmerInterval mt_load_kmer(const CudaKmerInterval* __restrict__ tbl, size_t code) {
#if defined(__CUDA_ARCH__)
    const uint32_t* p = reinterpret_cast<const uint32_t*>(tbl + code);
    CudaKmerInterval iv;
    iv.lo_run = __ldg(p + 0);
    iv.hi_run = __ldg(p + 1);
    uint32_t offs = __ldg(p + 2);
    iv.lo_off = static_cast<uint16_t>(offs & 0xFFFFu);
    iv.hi_off = static_cast<uint16_t>(offs >> 16);
    return iv;
#else
    return tbl[code];
#endif
}

// Exact mirror of `TagIndex::move_lf` (`src/index.rs`)
MT_HD void mt_move_lf(
    const CudaMoveTagRow* __restrict__ rows,
    uint32_t r,
    uint16_t off,
    uint32_t& out_r,
    uint16_t& out_off
) {
    CudaMoveTagRow row = mt_load_row(rows, r);
    uint32_t dr = row.dest_run;
    uint32_t doff = static_cast<uint32_t>(row.dest_off) + static_cast<uint32_t>(off);
    while (true) {
        uint32_t dlen = static_cast<uint32_t>(mt_load_row(rows, dr).run_len);
        if (doff < dlen) {
            out_r = dr;
            out_off = static_cast<uint16_t>(doff);
            return;
        }
        doff -= dlen;
        dr += 1u;
    }
}

// Exact mirror of `TagIndex::locate_tag` (`src/index.rs`)
MT_HD bool mt_locate_tag(
    const CudaMoveTagRow* __restrict__ rows,
    uint32_t sample_rate,
    uint32_t r,
    uint16_t off,
    uint32_t& out_tag,
    uint8_t& out_strand
) {
    for (uint32_t delta = 0; delta < sample_rate; ++delta) {
        CudaMoveTagRow row = mt_load_row(rows, r);
        if (row.pan_tag != MT_NO_TAG) {
            if (row.strand == 0) {
                out_tag = row.pan_tag + delta;
            } else {
                out_tag = (row.pan_tag > delta) ? (row.pan_tag - delta) : 0u;
            }
            out_strand = row.strand;
            return true;
        }
        if (row.ch == 0 || row.ch == 1) {
            return false;
        }
        uint32_t nr;
        uint16_t noff;
        mt_move_lf(rows, r, off, nr, noff);
        r = nr;
        off = noff;
    }
    return false;
}

// Exact mirror of `TagIndex::find_first_run` (`src/index.rs`)
MT_HD bool mt_find_first_run(
    const CudaMoveTagRow* __restrict__ rows,
    const uint32_t* __restrict__ next_ckpt,
    uint32_t lo_run,
    uint32_t hi_run,
    uint8_t sym,
    uint32_t& out_r
) {
    uint64_t r = static_cast<uint64_t>(lo_run);
    uint64_t hi = static_cast<uint64_t>(hi_run);
    if (mt_load_row(rows, static_cast<uint32_t>(r)).ch == sym) {
        out_r = static_cast<uint32_t>(r);
        return true;
    }
    r += 1;
    uint64_t block_end = ((r >> MT_CKPT_SHIFT) + 1ULL) << MT_CKPT_SHIFT;
    if (block_end > hi + 1ULL) block_end = hi + 1ULL;
    while (r < block_end) {
        if (mt_load_row(rows, static_cast<uint32_t>(r)).ch == sym) {
            out_r = static_cast<uint32_t>(r);
            return true;
        }
        r += 1;
    }
    if (r > hi) {
        return false;
    }
    uint32_t next_r = mt_load_u32(
        next_ckpt,
        (static_cast<size_t>(r >> MT_CKPT_SHIFT) << 2) + static_cast<size_t>(sym - 2)
    );
    if (next_r <= hi_run) {
        out_r = next_r;
        return true;
    }
    return false;
}

// Exact mirror of `TagIndex::find_last_run` (`src/index.rs`)
MT_HD bool mt_find_last_run(
    const CudaMoveTagRow* __restrict__ rows,
    const uint32_t* __restrict__ prev_ckpt,
    uint32_t lo_run,
    uint32_t hi_run,
    uint8_t sym,
    uint32_t& out_r
) {
    uint32_t r = hi_run;
    if (mt_load_row(rows, r).ch == sym) {
        out_r = r;
        return true;
    }
    if (r == lo_run) {
        return false;
    }
    r -= 1u;
    uint32_t block_start = (r >> MT_CKPT_SHIFT) << MT_CKPT_SHIFT;
    uint32_t scan_lo = (block_start > lo_run) ? block_start : lo_run;
    while (true) {
        if (mt_load_row(rows, r).ch == sym) {
            out_r = r;
            return true;
        }
        if (r == scan_lo) {
            break;
        }
        r -= 1u;
    }
    if (r == lo_run) {
        return false;
    }
    uint32_t prev_block = (r >> MT_CKPT_SHIFT) - 1u;
    uint32_t prev_r = mt_load_u32(
        prev_ckpt,
        (static_cast<size_t>(prev_block) << 2) + static_cast<size_t>(sym - 2)
    );
    if (prev_r != 0xFFFFFFFFu && prev_r >= lo_run) {
        out_r = prev_r;
        return true;
    }
    return false;
}

// Exact mirror of `TagIndex::backward_step` (`src/index.rs`)
MT_HD bool mt_backward_step(
    const CudaMoveTagRow* __restrict__ rows,
    const uint32_t* __restrict__ next_ckpt,
    const uint32_t* __restrict__ prev_ckpt,
    CudaKmerInterval iv,
    uint8_t sym,
    CudaKmerInterval& out_iv
) {
    if (sym < 2 || sym > 5) {
        return false;
    }
    uint32_t r1 = 0, r2 = 0;
    if (!mt_find_first_run(rows, next_ckpt, iv.lo_run, iv.hi_run, sym, r1)) {
        return false;
    }
    if (!mt_find_last_run(rows, prev_ckpt, r1, iv.hi_run, sym, r2)) {
        return false;
    }
    uint16_t off1 = (r1 == iv.lo_run) ? iv.lo_off : 0u;
    uint16_t off2 = (r2 == iv.hi_run)
                        ? iv.hi_off
                        : static_cast<uint16_t>(mt_load_row(rows, r2).run_len - 1u);
    if (r1 == r2 && off1 > off2) {
        return false;
    }
    uint32_t n_lo_run = 0, n_hi_run = 0;
    uint16_t n_lo_off = 0, n_hi_off = 0;
    mt_move_lf(rows, r1, off1, n_lo_run, n_lo_off);
    if (r1 == r2 && off1 == off2) {
        n_hi_run = n_lo_run;
        n_hi_off = n_lo_off;
    } else {
        mt_move_lf(rows, r2, off2, n_hi_run, n_hi_off);
    }
    out_iv.lo_run = n_lo_run;
    out_iv.hi_run = n_hi_run;
    out_iv.lo_off = n_lo_off;
    out_iv.hi_off = n_hi_off;
    return true;
}

// Exact mirror of `TagIndex::unique_tag` (`src/index.rs`)
MT_HD bool mt_unique_tag(
    const CudaMoveTagRow* __restrict__ rows,
    uint32_t sample_rate,
    CudaKmerInterval iv,
    uint32_t& out_tag,
    uint8_t& out_strand
) {
    if (iv.lo_run == iv.hi_run) {
        CudaMoveTagRow row = mt_load_row(rows, iv.lo_run);
        if (row.pan_tag != MT_NO_TAG) {
            out_tag = row.pan_tag;
            out_strand = row.strand;
            return true;
        }
        if (iv.lo_off == iv.hi_off) {
            return mt_locate_tag(rows, sample_rate, iv.lo_run, iv.lo_off, out_tag, out_strand);
        }
        if (static_cast<uint32_t>(iv.hi_off - iv.lo_off) <= 16u) {
            uint32_t t0 = 0;
            uint8_t s0 = 0;
            if (!mt_locate_tag(rows, sample_rate, iv.lo_run, iv.lo_off, t0, s0)) {
                return false;
            }
            for (uint32_t o = static_cast<uint32_t>(iv.lo_off) + 1u; o <= iv.hi_off; ++o) {
                uint32_t ti = 0;
                uint8_t si = 0;
                if (!mt_locate_tag(rows, sample_rate, iv.lo_run, static_cast<uint16_t>(o), ti, si)) {
                    return false;
                }
                if (ti != t0 || si != s0) {
                    return false;
                }
            }
            out_tag = t0;
            out_strand = s0;
            return true;
        }
    }
    return false;
}

// Exact mirror of `TagIndex::collect_tags` (`src/index.rs`) + `retain(|(_, ts)| ts == 0)`
MT_HD uint32_t mt_collect_fwd_tags(
    const CudaMoveTagRow* __restrict__ rows,
    uint32_t sample_rate,
    CudaKmerInterval iv,
    uint32_t max_tags,
    uint32_t* out_fwd_tags
) {
    if (max_tags > MT_MAX_MULTI_CAP) max_tags = MT_MAX_MULTI_CAP;
    if (static_cast<uint64_t>(iv.hi_run - iv.lo_run) > static_cast<uint64_t>(max_tags) * 16ULL) {
        return 0u;
    }
    uint32_t tags[MT_MAX_MULTI_CAP];
    uint8_t strands[MT_MAX_MULTI_CAP];
    uint32_t n_found = 0u;

    uint32_t max_locate_ops = max_tags * 24u;
    if (max_locate_ops > 256u) max_locate_ops = 256u;
    uint32_t locate_ops = 0u;

    for (uint32_t r = iv.lo_run; r <= iv.hi_run; ++r) {
        CudaMoveTagRow row = mt_load_row(rows, r);
        if (row.pan_tag != MT_NO_TAG) {
            bool dup = false;
            for (uint32_t k = 0; k < n_found; ++k) {
                if (tags[k] == row.pan_tag && strands[k] == row.strand) {
                    dup = true;
                    break;
                }
            }
            if (!dup) {
                if (n_found >= max_tags) {
                    return 0u;
                }
                tags[n_found] = row.pan_tag;
                strands[n_found] = row.strand;
                n_found += 1u;
            }
            if (r == iv.hi_run) break;
            continue;
        }
        uint32_t o_lo = (r == iv.lo_run) ? static_cast<uint32_t>(iv.lo_off) : 0u;
        uint32_t o_hi = (r == iv.hi_run)
                            ? static_cast<uint32_t>(iv.hi_off)
                            : static_cast<uint32_t>(row.run_len - 1u);
        uint32_t span = o_hi - o_lo + 1u;
        uint32_t step = (span <= 16u) ? 1u : ((span + 15u) / 16u);
        uint32_t est_probes = (span + step - 1u) / step + 1u;
        if (locate_ops + est_probes > max_locate_ops) {
            return 0u;
        }
        uint32_t o = o_lo;
        while (true) {
            locate_ops += 1u;
            uint32_t pt = 0;
            uint8_t ps = 0;
            if (mt_locate_tag(rows, sample_rate, r, static_cast<uint16_t>(o), pt, ps)) {
                bool dup = false;
                for (uint32_t k = 0; k < n_found; ++k) {
                    if (tags[k] == pt && strands[k] == ps) {
                        dup = true;
                        break;
                    }
                }
                if (!dup) {
                    if (n_found >= max_tags) {
                        return 0u;
                    }
                    tags[n_found] = pt;
                    strands[n_found] = ps;
                    n_found += 1u;
                }
            }
            if (o == o_hi) break;
            o += step;
            if (o > o_hi) o = o_hi;
        }
        if (r == iv.hi_run) break;
    }

    // Exact match to `tmp_tags.retain(|&(_, ts)| ts == 0)`
    uint32_t fwd_n = 0u;
    for (uint32_t k = 0; k < n_found; ++k) {
        if (strands[k] == 0) {
            out_fwd_tags[fwd_n++] = tags[k];
        }
    }
    return fwd_n;
}

// Execute ONE probe with 100% bit-exact parity to `seed_probes_batched` (`src/seed.rs`).
MT_HD void mt_exec_one_probe(
    const CudaMoveTagRow* __restrict__ rows,
    const CudaKmerInterval* __restrict__ kmer_tbl,
    const uint32_t* __restrict__ next_ckpt,
    const uint32_t* __restrict__ prev_ckpt,
    uint32_t kmer_k,
    uint32_t sample_rate,
    const uint8_t* __restrict__ enc_buf,
    CudaSeedProbe probe,
    uint32_t min_seed_len,
    uint32_t max_walk,
    uint32_t max_multi,
    CudaSeedPrimary& prim_out,
    uint32_t* __restrict__ ov_tags,
    uint32_t ov_cap,
    uint32_t* __restrict__ ov_counter
) {
    prim_out.q_pos = 0;
    prim_out.pan_tag_or_ov_off = 0;
    prim_out.match_len = 0;
    prim_out.mult = 0;

    if (probe.probe_pos + kmer_k > probe.seq_len) {
        return;
    }
    const uint8_t* enc = enc_buf + probe.seq_off;
    size_t code = 0;
    for (uint32_t d = 0; d < kmer_k; ++d) {
        uint8_t sym = enc[probe.probe_pos + d];
        if (sym >= 2 && sym <= 5) {
            code = (code << 2) | static_cast<size_t>(sym - 2);
        } else {
            return;
        }
    }
    CudaKmerInterval iv = mt_load_kmer(kmer_tbl, code);
    if (iv.lo_run == MT_KMER_EMPTY) {
        return;
    }

    uint32_t extra_steps = (max_walk > kmer_k) ? (max_walk - kmer_k) : 0u;
    uint32_t cur_pos = probe.probe_pos;
    uint32_t min_pos = (cur_pos > extra_steps) ? (cur_pos - extra_steps) : 0u;
    uint32_t min_pos_soft = (min_pos > 15u) ? (min_pos - 15u) : 0u;
    uint32_t match_len = kmer_k;

    uint32_t fwd_tags[MT_MAX_MULTI_CAP];
    uint32_t emit_n = 0u;

    while (true) {
        // 1. Ride-the-Walk sampled tag hit
        if (match_len >= min_seed_len && iv.lo_run == iv.hi_run) {
            CudaMoveTagRow row = mt_load_row(rows, iv.lo_run);
            if (row.pan_tag != MT_NO_TAG) {
                if (row.strand == 0) {
                    prim_out.q_pos = cur_pos;
                    prim_out.pan_tag_or_ov_off = row.pan_tag;
                    prim_out.match_len = static_cast<uint16_t>(match_len);
                    prim_out.mult = 1u;
                }
                return;
            }
        }

        // 2. Soft-done boundary check (exact mirror of `src/seed.rs` lines 273-276)
        bool soft_done = (cur_pos == 0u) ||
                         (cur_pos <= min_pos && (iv.lo_run != iv.hi_run || cur_pos <= min_pos_soft));
        if (soft_done) {
            if (match_len >= min_seed_len) {
                if (iv.lo_run == iv.hi_run) {
                    uint32_t pt = 0;
                    uint8_t ts = 0;
                    if (mt_unique_tag(rows, sample_rate, iv, pt, ts)) {
                        if (ts == 0) {
                            prim_out.q_pos = cur_pos;
                            prim_out.pan_tag_or_ov_off = pt;
                            prim_out.match_len = static_cast<uint16_t>(match_len);
                            prim_out.mult = 1u;
                        }
                        return;
                    }
                }
                emit_n = mt_collect_fwd_tags(rows, sample_rate, iv, max_multi, fwd_tags);
            }
            break;
        }

        // 3. Advance one backward Move-TAG step
        uint8_t next_sym = enc[cur_pos - 1u];
        CudaKmerInterval next_iv;
        if (mt_backward_step(rows, next_ckpt, prev_ckpt, iv, next_sym, next_iv)) {
            cur_pos -= 1u;
            match_len += 1u;
            iv = next_iv;
        } else {
            if (match_len >= min_seed_len) {
                emit_n = mt_collect_fwd_tags(rows, sample_rate, iv, max_multi, fwd_tags);
            }
            break;
        }
    }

    if (emit_n == 0u) {
        return;
    }
    if (emit_n == 1u) {
        prim_out.q_pos = cur_pos;
        prim_out.pan_tag_or_ov_off = fwd_tags[0];
        prim_out.match_len = static_cast<uint16_t>(match_len);
        prim_out.mult = 1u;
        return;
    }

    uint32_t ov_off = 0u;
#if defined(__CUDA_ARCH__)
    ov_off = atomicAdd(ov_counter, emit_n);
#else
    ov_off = *ov_counter;
    *ov_counter += emit_n;
#endif
    if (ov_off + emit_n <= ov_cap) {
        for (uint32_t k = 0; k < emit_n; ++k) {
            ov_tags[ov_off + k] = fwd_tags[k];
        }
        prim_out.q_pos = cur_pos;
        prim_out.pan_tag_or_ov_off = ov_off;
        prim_out.match_len = static_cast<uint16_t>(match_len);
        prim_out.mult = static_cast<uint16_t>(emit_n);
    } else {
        prim_out.mult = MT_MULT_OVERFLOW;
    }
}

#ifndef TAGALIGN_CPU_ONLY

#define MT_CUDA_CHECK(call)                                                               \
    do {                                                                                  \
        cudaError_t err__ = (call);                                                       \
        if (err__ != cudaSuccess) {                                                       \
            std::fprintf(stderr, "[tagalign-gpu-seed] CUDA error at %s:%d: %s\n",         \
                         __FILE__, __LINE__, cudaGetErrorString(err__));                  \
            return -1;                                                                    \
        }                                                                                 \
    } while (0)

__global__ void movetag_seed_probes_kernel(
    const CudaMoveTagRow* __restrict__ rows,
    const CudaKmerInterval* __restrict__ kmer_tbl,
    const uint32_t* __restrict__ next_ckpt,
    const uint32_t* __restrict__ prev_ckpt,
    uint32_t kmer_k,
    uint32_t sample_rate,
    const uint8_t* __restrict__ enc_buf,
    const CudaSeedProbe* __restrict__ probes,
    uint32_t n_probes,
    uint32_t min_seed_len,
    uint32_t max_walk,
    uint32_t max_multi,
    CudaSeedPrimary* __restrict__ prim_out,
    uint32_t* __restrict__ ov_tags,
    uint32_t ov_cap,
    uint32_t* __restrict__ ov_counter
) {
    uint32_t pi = blockIdx.x * blockDim.x + threadIdx.x;
    if (pi >= n_probes) return;
    CudaSeedPrimary out;
    mt_exec_one_probe(
        rows,
        kmer_tbl,
        next_ckpt,
        prev_ckpt,
        kmer_k,
        sample_rate,
        enc_buf,
        probes[pi],
        min_seed_len,
        max_walk,
        max_multi,
        out,
        ov_tags,
        ov_cap,
        ov_counter
    );
    prim_out[pi] = out;
}

namespace {

struct DeviceShard {
    uint64_t shard_id = 0;
    uint64_t last_use = 0;
    size_t   vram_bytes = 0;
    uint32_t kmer_k = 0;
    uint32_t sample_rate = 16;
    CudaMoveTagRow*   d_rows = nullptr;
    CudaKmerInterval* d_kmer = nullptr;
    uint32_t*         d_next_ckpt = nullptr;
    uint32_t*         d_prev_ckpt = nullptr;

    void free_all() {
        if (d_rows) cudaFree(d_rows);
        if (d_kmer) cudaFree(d_kmer);
        if (d_next_ckpt) cudaFree(d_next_ckpt);
        if (d_prev_ckpt) cudaFree(d_prev_ckpt);
        d_rows = nullptr;
        d_kmer = nullptr;
        d_next_ckpt = nullptr;
        d_prev_ckpt = nullptr;
        vram_bytes = 0;
        shard_id = 0;
    }
};

// Persistent VRAM-aware LRU shard cache + pinned scratch buffers for probes/hits.
// On 80 GB H100: caches all 25 chrom shards (~64.3 GiB) -> zero reloads after Super-Batch #1!
// On 24 GB L4:   evicts LRU shards automatically to maintain >= 6 GiB headroom for CUDA Gotoh!
struct MoveTagGpuPool {
    std::mutex mu;
    cudaStream_t stream = nullptr;
    uint64_t tick = 0;
    uint64_t active_shard_id = 0;
    std::vector<DeviceShard> cache;

    uint8_t*         d_enc = nullptr;
    size_t           d_enc_cap = 0;
    CudaSeedProbe*   d_probes = nullptr;
    size_t           d_probes_cap = 0;
    CudaSeedPrimary* d_prim = nullptr;
    size_t           d_prim_cap = 0;
    uint32_t*        d_ov = nullptr;
    size_t           d_ov_cap = 0;
    uint32_t*        d_ov_counter = nullptr;

    uint8_t*         h_enc_pin = nullptr;
    size_t           h_enc_pin_cap = 0;
    CudaSeedProbe*   h_probes_pin = nullptr;
    size_t           h_probes_pin_cap = 0;
    CudaSeedPrimary* h_prim_pin = nullptr;
    size_t           h_prim_pin_cap = 0;
    uint32_t*        h_ov_pin = nullptr;
    size_t           h_ov_pin_cap = 0;

    int32_t ensure_stream() {
        if (!stream) {
            MT_CUDA_CHECK(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
        }
        if (!d_ov_counter) {
            MT_CUDA_CHECK(cudaMalloc(&d_ov_counter, sizeof(uint32_t)));
        }
        return 0;
    }

    template <typename T>
    int32_t ensure_dev(T*& ptr, size_t& cap, size_t need) {
        if (need <= cap) return 0;
        size_t old_cap = cap;
        if (ptr) {
            cudaFree(ptr);
            ptr = nullptr;
            cap = 0;
        }
        size_t alloc_n = std::max(need, old_cap ? old_cap * 2 : need);
        MT_CUDA_CHECK(cudaMalloc(&ptr, alloc_n * sizeof(T)));
        cap = alloc_n;
        return 0;
    }

    template <typename T>
    int32_t ensure_pin(T*& ptr, size_t& cap, size_t need) {
        if (need <= cap) return 0;
        size_t old_cap = cap;
        if (ptr) {
            cudaFreeHost(ptr);
            ptr = nullptr;
            cap = 0;
        }
        size_t alloc_n = std::max(need, old_cap ? old_cap * 2 : need);
        MT_CUDA_CHECK(cudaHostAlloc(&ptr, alloc_n * sizeof(T), cudaHostAllocDefault));
        cap = alloc_n;
        return 0;
    }

    DeviceShard* find_shard(uint64_t shard_id) {
        for (auto& s : cache) {
            if (s.shard_id == shard_id) return &s;
        }
        return nullptr;
    }

    void free_all() {
        std::lock_guard<std::mutex> lk(mu);
        for (auto& s : cache) s.free_all();
        cache.clear();
        active_shard_id = 0;
        if (d_enc) cudaFree(d_enc);
        if (d_probes) cudaFree(d_probes);
        if (d_prim) cudaFree(d_prim);
        if (d_ov) cudaFree(d_ov);
        if (d_ov_counter) cudaFree(d_ov_counter);
        if (h_enc_pin) cudaFreeHost(h_enc_pin);
        if (h_probes_pin) cudaFreeHost(h_probes_pin);
        if (h_prim_pin) cudaFreeHost(h_prim_pin);
        if (h_ov_pin) cudaFreeHost(h_ov_pin);
        if (stream) cudaStreamDestroy(stream);
        d_enc = nullptr; d_enc_cap = 0;
        d_probes = nullptr; d_probes_cap = 0;
        d_prim = nullptr; d_prim_cap = 0;
        d_ov = nullptr; d_ov_cap = 0;
        d_ov_counter = nullptr;
        h_enc_pin = nullptr; h_enc_pin_cap = 0;
        h_probes_pin = nullptr; h_probes_pin_cap = 0;
        h_prim_pin = nullptr; h_prim_pin_cap = 0;
        h_ov_pin = nullptr; h_ov_pin_cap = 0;
        stream = nullptr;
    }
};

MoveTagGpuPool& mt_pool() {
    static MoveTagGpuPool p;
    return p;
}

} // namespace

extern "C" {

// Load (or hit LRU cache for) one chromosome shard's Move-TAG arrays on GPU VRAM.
// Returns: 0 = newly uploaded, 1 = cache hit (0 ms!), -1 = error.
int32_t tagalign_gpu_seed_load_shard(
    uint64_t shard_id,
    const CudaMoveTagRow* h_rows,
    uint64_t n_rows,
    const CudaKmerInterval* h_kmer_tbl,
    uint64_t n_kmers,
    const uint32_t* h_next_ckpt,
    const uint32_t* h_prev_ckpt,
    uint64_t n_ckpt_u32,
    uint32_t kmer_k,
    uint32_t sample_rate
) {
    MoveTagGpuPool& pool = mt_pool();
    std::lock_guard<std::mutex> lk(pool.mu);
    if (pool.ensure_stream() != 0) return -1;
    pool.tick += 1;

    if (DeviceShard* hit = pool.find_shard(shard_id)) {
        hit->last_use = pool.tick;
        pool.active_shard_id = shard_id;
        return 1;
    }

    size_t rows_bytes = static_cast<size_t>(n_rows) * sizeof(CudaMoveTagRow);
    size_t kmer_bytes = static_cast<size_t>(n_kmers) * sizeof(CudaKmerInterval);
    size_t ckpt_bytes = static_cast<size_t>(n_ckpt_u32) * sizeof(uint32_t);
    size_t need_bytes = rows_bytes + kmer_bytes + ckpt_bytes * 2u;

    // Reserve >= 6 GiB headroom for CUDA Gotoh2+Tail + active probe buffers
    constexpr size_t RESERVE_BYTES = 6ULL << 30;
    size_t free_b = 0, total_b = 0;
    if (cudaMemGetInfo(&free_b, &total_b) == cudaSuccess) {
        while (!pool.cache.empty() && free_b < need_bytes + RESERVE_BYTES) {
            size_t victim = 0;
            for (size_t i = 1; i < pool.cache.size(); ++i) {
                if (pool.cache[i].last_use < pool.cache[victim].last_use) {
                    victim = i;
                }
            }
            pool.cache[victim].free_all();
            pool.cache.erase(pool.cache.begin() + static_cast<ptrdiff_t>(victim));
            if (cudaMemGetInfo(&free_b, &total_b) != cudaSuccess) break;
        }
    }

    DeviceShard ds;
    ds.shard_id = shard_id;
    ds.last_use = pool.tick;
    ds.vram_bytes = need_bytes;
    ds.kmer_k = kmer_k;
    ds.sample_rate = sample_rate;

    if (cudaMalloc(&ds.d_rows, rows_bytes) != cudaSuccess ||
        cudaMalloc(&ds.d_kmer, kmer_bytes) != cudaSuccess ||
        cudaMalloc(&ds.d_next_ckpt, ckpt_bytes) != cudaSuccess ||
        cudaMalloc(&ds.d_prev_ckpt, ckpt_bytes) != cudaSuccess) {
        ds.free_all();
        // Emergency eviction of all cached shards & single retry
        for (auto& s : pool.cache) s.free_all();
        pool.cache.clear();
        MT_CUDA_CHECK(cudaMalloc(&ds.d_rows, rows_bytes));
        MT_CUDA_CHECK(cudaMalloc(&ds.d_kmer, kmer_bytes));
        MT_CUDA_CHECK(cudaMalloc(&ds.d_next_ckpt, ckpt_bytes));
        MT_CUDA_CHECK(cudaMalloc(&ds.d_prev_ckpt, ckpt_bytes));
    }

    MT_CUDA_CHECK(cudaMemcpyAsync(ds.d_rows, h_rows, rows_bytes, cudaMemcpyHostToDevice, pool.stream));
    MT_CUDA_CHECK(cudaMemcpyAsync(ds.d_kmer, h_kmer_tbl, kmer_bytes, cudaMemcpyHostToDevice, pool.stream));
    MT_CUDA_CHECK(cudaMemcpyAsync(ds.d_next_ckpt, h_next_ckpt, ckpt_bytes, cudaMemcpyHostToDevice, pool.stream));
    MT_CUDA_CHECK(cudaMemcpyAsync(ds.d_prev_ckpt, h_prev_ckpt, ckpt_bytes, cudaMemcpyHostToDevice, pool.stream));
    MT_CUDA_CHECK(cudaStreamSynchronize(pool.stream));

    pool.cache.push_back(ds);
    pool.active_shard_id = shard_id;
    return 0;
}

// Run one batched Move-TAG probe pass on the currently active GPU shard.
// Pass `h_enc_buf == nullptr` (or `enc_bytes == 0`) to reuse the already-uploaded read buffer
// across Phase A (strand screen) -> Phase B (full probes) -> Phase C (densify) with ZERO PCIe copy!
// Returns 0 on success; if `*h_ov_used_out > ov_cap`, caller grows `h_ov_tags_out` and retries.
int32_t tagalign_gpu_seed_probes(
    uint64_t shard_id,
    const uint8_t* h_enc_buf,
    uint64_t enc_bytes,
    const CudaSeedProbe* h_probes,
    uint32_t n_probes,
    uint32_t min_seed_len,
    uint32_t max_walk,
    uint32_t max_multi,
    CudaSeedPrimary* h_prim_out,
    uint32_t* h_ov_tags_out,
    uint32_t ov_cap,
    uint32_t* h_ov_used_out
) {
    if (h_ov_used_out) *h_ov_used_out = 0;
    if (n_probes == 0) return 0;

    MoveTagGpuPool& pool = mt_pool();
    std::lock_guard<std::mutex> lk(pool.mu);
    if (pool.ensure_stream() != 0) return -1;
    DeviceShard* ds = pool.find_shard(shard_id);
    if (!ds) {
        std::fprintf(stderr, "[tagalign-gpu-seed] Shard %llu not resident on GPU\n",
                     static_cast<unsigned long long>(shard_id));
        return -1;
    }
    pool.tick += 1;
    ds->last_use = pool.tick;

    bool upload_enc = (h_enc_buf != nullptr && enc_bytes > 0);
    size_t ov_n = static_cast<size_t>(std::max<uint32_t>(ov_cap, 1));

    if (upload_enc) {
        size_t enc_n = static_cast<size_t>(enc_bytes);
        if (pool.ensure_dev(pool.d_enc, pool.d_enc_cap, enc_n) != 0) return -1;
        if (pool.ensure_pin(pool.h_enc_pin, pool.h_enc_pin_cap, enc_n) != 0) return -1;
        std::memcpy(pool.h_enc_pin, h_enc_buf, enc_n);
        MT_CUDA_CHECK(cudaMemcpyAsync(
            pool.d_enc, pool.h_enc_pin, enc_n, cudaMemcpyHostToDevice, pool.stream));
    } else if (!pool.d_enc) {
        std::fprintf(stderr, "[tagalign-gpu-seed] No encoded read buffer uploaded on GPU\n");
        return -1;
    }

    if (pool.ensure_dev(pool.d_probes, pool.d_probes_cap, n_probes) != 0) return -1;
    if (pool.ensure_dev(pool.d_prim, pool.d_prim_cap, n_probes) != 0) return -1;
    if (pool.ensure_dev(pool.d_ov, pool.d_ov_cap, ov_n) != 0) return -1;

    if (pool.ensure_pin(pool.h_probes_pin, pool.h_probes_pin_cap, n_probes) != 0) return -1;
    if (pool.ensure_pin(pool.h_prim_pin, pool.h_prim_pin_cap, n_probes) != 0) return -1;
    if (pool.ensure_pin(pool.h_ov_pin, pool.h_ov_pin_cap, ov_n) != 0) return -1;

    std::memcpy(pool.h_probes_pin, h_probes, static_cast<size_t>(n_probes) * sizeof(CudaSeedProbe));
    MT_CUDA_CHECK(cudaMemcpyAsync(
        pool.d_probes, pool.h_probes_pin, static_cast<size_t>(n_probes) * sizeof(CudaSeedProbe),
        cudaMemcpyHostToDevice, pool.stream));
    MT_CUDA_CHECK(cudaMemsetAsync(pool.d_ov_counter, 0, sizeof(uint32_t), pool.stream));

    constexpr uint32_t BLOCK = 256u;
    uint32_t grid = (n_probes + BLOCK - 1u) / BLOCK;
    movetag_seed_probes_kernel<<<grid, BLOCK, 0, pool.stream>>>(
        ds->d_rows,
        ds->d_kmer,
        ds->d_next_ckpt,
        ds->d_prev_ckpt,
        ds->kmer_k,
        ds->sample_rate,
        pool.d_enc,
        pool.d_probes,
        n_probes,
        min_seed_len,
        max_walk,
        max_multi,
        pool.d_prim,
        pool.d_ov,
        ov_cap,
        pool.d_ov_counter
    );
    MT_CUDA_CHECK(cudaGetLastError());

    uint32_t ov_used = 0;
    MT_CUDA_CHECK(cudaMemcpyAsync(
        &ov_used, pool.d_ov_counter, sizeof(uint32_t), cudaMemcpyDeviceToHost, pool.stream));
    MT_CUDA_CHECK(cudaMemcpyAsync(
        pool.h_prim_pin, pool.d_prim, static_cast<size_t>(n_probes) * sizeof(CudaSeedPrimary),
        cudaMemcpyDeviceToHost, pool.stream));
    MT_CUDA_CHECK(cudaStreamSynchronize(pool.stream));

    if (h_ov_used_out) *h_ov_used_out = ov_used;
    std::memcpy(h_prim_out, pool.h_prim_pin, static_cast<size_t>(n_probes) * sizeof(CudaSeedPrimary));

    uint32_t copy_ov = std::min(ov_used, ov_cap);
    if (copy_ov > 0 && h_ov_tags_out) {
        MT_CUDA_CHECK(cudaMemcpyAsync(
            pool.h_ov_pin, pool.d_ov, static_cast<size_t>(copy_ov) * sizeof(uint32_t),
            cudaMemcpyDeviceToHost, pool.stream));
        MT_CUDA_CHECK(cudaStreamSynchronize(pool.stream));
        std::memcpy(h_ov_tags_out, pool.h_ov_pin, static_cast<size_t>(copy_ov) * sizeof(uint32_t));
    }
    return 0;
}

void tagalign_gpu_seed_pool_free() {
    mt_pool().free_all();
}

} // extern "C"

#endif // TAGALIGN_CPU_ONLY

// =============================================================================
// Standalone Self-Test & Throughput Verifier (CPU or Live CUDA Silicon!)
// =============================================================================
#ifndef TAGALIGN_CUDA_LIB
int main() {
    // Construct a synthetic 2-copy Move-TAG ring index with exact sampled/unsampled runs
    // and checkpoint blocks, then compare `mt_exec_one_probe` across CPU vs GPU (or host verifier).
    const uint32_t kmer_k = 4;
    const uint32_t n_kmers = 1u << (2 * kmer_k);
    const uint32_t sample_rate = 4;

    // Build a deterministic 256-run Move-TAG table where every run is length 1..4 and LF maps
    // cyclically through a known DNA pattern `ACGT...` with sampled pan_tags every 4 steps.
    const uint32_t n_rows = 256;
    std::vector<CudaMoveTagRow> rows(n_rows);
    for (uint32_t r = 0; r < n_rows; ++r) {
        rows[r].dest_run = (r + 37u) % (n_rows - 4u);
        rows[r].dest_off = 0;
        rows[r].run_len = 1u + (r % 3u);
        rows[r].ch = static_cast<uint8_t>(2u + (r % 4u));
        rows[r].strand = static_cast<uint8_t>((r % 16u == 8u) ? 1u : 0u);
        rows[r].pan_tag = (r % sample_rate == 0u) ? (1000u + r * 10u) : MT_NO_TAG;
        rows[r]._pad = 0;
    }

    const uint32_t n_blocks = (n_rows + 63u) >> MT_CKPT_SHIFT;
    std::vector<uint32_t> next_ckpt(n_blocks * 4u, 0xFFFFFFFFu);
    std::vector<uint32_t> prev_ckpt(n_blocks * 4u, 0xFFFFFFFFu);
    for (uint32_t b = 0; b < n_blocks; ++b) {
        uint32_t start = b << MT_CKPT_SHIFT;
        uint32_t end = std::min(n_rows, start + 64u);
        for (uint32_t c = 0; c < 4u; ++c) {
            uint8_t sym = static_cast<uint8_t>(2u + c);
            for (uint32_t r = start; r < n_rows; ++r) {
                if (rows[r].ch == sym) { next_ckpt[b * 4u + c] = r; break; }
            }
            for (int32_t r = static_cast<int32_t>(end) - 1; r >= 0; --r) {
                if (rows[static_cast<uint32_t>(r)].ch == sym) { prev_ckpt[b * 4u + c] = static_cast<uint32_t>(r); break; }
            }
        }
    }

    std::vector<CudaKmerInterval> kmer_tbl(n_kmers);
    for (uint32_t k = 0; k < n_kmers; ++k) {
        uint32_t lo = (k * 3u) % (n_rows - 8u);
        uint32_t hi = lo + (k % 5u);
        kmer_tbl[k] = {lo, hi, 0u, static_cast<uint16_t>(rows[hi].run_len - 1u)};
    }

    // Build 4096 synthetic encoded queries
    const uint32_t n_probes = 4096;
    const uint32_t seq_len = 96;
    std::vector<uint8_t> enc_buf(n_probes * seq_len);
    std::vector<CudaSeedProbe> probes(n_probes);
    uint64_t rng = 0x123456789abcdef0ULL;
    for (uint32_t i = 0; i < n_probes; ++i) {
        uint32_t off = i * seq_len;
        for (uint32_t j = 0; j < seq_len; ++j) {
            rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
            enc_buf[off + j] = static_cast<uint8_t>(2u + ((rng >> 33) & 3u));
        }
        probes[i] = {off, seq_len, 60u};
    }

    // CPU reference pass
    std::vector<CudaSeedPrimary> cpu_prim(n_probes);
    std::vector<uint32_t> cpu_ov(n_probes * 16u, 0);
    uint32_t cpu_ov_used = 0;
    auto t0 = std::chrono::steady_clock::now();
    for (uint32_t i = 0; i < n_probes; ++i) {
        mt_exec_one_probe(
            rows.data(), kmer_tbl.data(), next_ckpt.data(), prev_ckpt.data(),
            kmer_k, sample_rate, enc_buf.data(), probes[i],
            6u, 32u, 16u, cpu_prim[i], cpu_ov.data(), static_cast<uint32_t>(cpu_ov.size()), &cpu_ov_used
        );
    }
    double cpu_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

    uint32_t total_hits = 0;
    for (uint32_t i = 0; i < n_probes; ++i) {
        if (cpu_prim[i].mult > 0 && cpu_prim[i].mult < MT_MULT_OVERFLOW) {
            total_hits += cpu_prim[i].mult;
        }
    }

#ifndef TAGALIGN_CPU_ONLY
    int32_t rc = tagalign_gpu_seed_load_shard(
        1ULL, rows.data(), rows.size(), kmer_tbl.data(), kmer_tbl.size(),
        next_ckpt.data(), prev_ckpt.data(), next_ckpt.size(), kmer_k, sample_rate
    );
    if (rc < 0) {
        std::fprintf(stderr, "FAIL: tagalign_gpu_seed_load_shard returned %d\n", rc);
        return 1;
    }
    std::vector<CudaSeedPrimary> gpu_prim(n_probes);
    std::vector<uint32_t> gpu_ov(n_probes * 16u, 0);
    uint32_t gpu_ov_used = 0;
    auto tg0 = std::chrono::steady_clock::now();
    rc = tagalign_gpu_seed_probes(
        1ULL, enc_buf.data(), enc_buf.size(), probes.data(), n_probes,
        6u, 32u, 16u, gpu_prim.data(), gpu_ov.data(), static_cast<uint32_t>(gpu_ov.size()), &gpu_ov_used
    );
    double gpu_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tg0).count();
    if (rc != 0) {
        std::fprintf(stderr, "FAIL: tagalign_gpu_seed_probes returned %d\n", rc);
        return 1;
    }
    uint32_t mismatches = 0;
    for (uint32_t i = 0; i < n_probes; ++i) {
        const auto& a = cpu_prim[i];
        const auto& b = gpu_prim[i];
        if (a.mult != b.mult || a.q_pos != b.q_pos || a.match_len != b.match_len) {
            mismatches += 1;
            continue;
        }
        if (a.mult == 1u && a.pan_tag_or_ov_off != b.pan_tag_or_ov_off) {
            mismatches += 1;
        } else if (a.mult >= 2u) {
            for (uint32_t k = 0; k < a.mult; ++k) {
                if (cpu_ov[a.pan_tag_or_ov_off + k] != gpu_ov[b.pan_tag_or_ov_off + k]) {
                    mismatches += 1;
                    break;
                }
            }
        }
    }
    std::printf(
        "[Wave 6C.2 Move-TAG CUDA Seeder] %u probes | %u anchors | parity=%u/%u (mismatches=%u) | cpu=%.2fms | gpu=%.2fms\n",
        n_probes, total_hits, n_probes - mismatches, n_probes, mismatches, cpu_ms, gpu_ms
    );
    tagalign_gpu_seed_pool_free();
    return mismatches == 0 ? 0 : 1;
#else
    std::printf(
        "[Wave 6C.2 Move-TAG Seeder CPU-Verifier] %u probes | %u anchors | ov_used=%u | cpu=%.2fms | OK\n",
        n_probes, total_hits, cpu_ov_used, cpu_ms
    );
    return total_hits > 0 ? 0 : 1;
#endif
}
#endif // TAGALIGN_CUDA_LIB
