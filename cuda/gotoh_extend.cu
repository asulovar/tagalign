// =============================================================================
// TagAlign: Warp-Cooperative Anti-Diagonal 2-Piece Convex Gotoh Kernel
// =============================================================================
// Accelerates TagAlign's dominant CPU bottleneck (88.4% of align-wgs worker time:
// banded two-piece convex affine-gap DP extension from `src/extend.rs`) on
// NVIDIA L4 (sm_89) and H100 (sm_90) GPUs with bit-exact score & traceback parity.
//
// Mathematical recurrence (identical to `src/extend.rs::affine_align_global_with_limits`):
//   Cost minimization (S(i,j) = (i+j) - H(i,j)), tie-breaking favors diagonal (M)
//   for canonical left-alignment and `ext <= open` for gap continuation:
//     F1(i,j) = min(F1(i-1,j) + ge1, H(i-1,j) + goe1)
//     F2(i,j) = min(F2(i-1,j) + ge2, H(i-1,j) + goe2)
//     E1(i,j) = min(E1(i,j-1) + ge1, H(i,j-1) + goe1)
//     E2(i,j) = min(E2(i,j-1) + ge2, H(i,j-1) + goe2)
//     H(i,j)  = min(H(i-1,j-1) + sub(qi,rj), E1(i,j), F1(i,j), E2(i,j), F2(i,j))
//
// Anti-diagonal parallelism:
//   Along anti-diagonal d = i + j, every cell (i, j) depends ONLY on d-1 and d-2.
//   A single 32-thread CUDA warp processes one alignment task cooperatively across
//   the band using fast on-chip shared memory (3 rolling diagonals) and emits exact
//   compact 7-bit traceback + CIGAR ops `(op_code | (len << 4))`.
//
// Build & verify:
//   GPU (NVIDIA L4):   nvcc -O3 -std=c++17 -arch=sm_89 cuda/gotoh_extend.cu -o gotoh_gpu_test
//   GPU (NVIDIA H100): nvcc -O3 -std=c++17 -arch=sm_90 cuda/gotoh_extend.cu -o gotoh_gpu_test
//   CPU parity check:  g++  -O3 -std=c++17 -DTAGALIGN_CPU_ONLY cuda/gotoh_extend.cu -o gotoh_cpu_test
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
#endif

static constexpr int32_t DP_INF = 1000000000;
static constexpr int32_t MAX_SHMEM_BAND = 2177;     // Covers ALL <=2048 bp gaps regardless of SV delta!
static constexpr int32_t TAIL_MAX_SHMEM_BAND = 513; // Covers ALL tail pads up to ONT tail_max_pad=256
static constexpr int32_t TAIL_X_COST = 6;
static constexpr int32_t TAIL_GOE = 8;
static constexpr int32_t TAIL_GAP_EXT = 2;
static constexpr uint64_t MAX_DP_CELLS_LIMIT = 1500000ULL;

// C-ABI descriptor for one banded 2-piece convex Gotoh extension task in a batch.
extern "C" {

struct GotohParams {
    int32_t x_cost;   // HiFi: 10, ONT-Duplex: 8, ONT: 6
    int32_t goe1;     // HiFi: 17, ONT-Duplex: 13, ONT: 7
    int32_t ge1;      // HiFi: 5,  ONT-Duplex: 5,  ONT: 3
    int32_t goe2;     // HiFi: 55, ONT-Duplex: 51, ONT: 26
    int32_t ge2;      // HiFi: 3,  ONT-Duplex: 3,  ONT: 2
    int32_t max_pad;  // HiFi/aligner: 64, caller consensus: 192
};

struct GotohTask {
    uint32_t q_off;     // Byte offset into packed query buffer
    uint32_t t_off;     // Byte offset into packed target buffer
    uint32_t q_len;     // Query segment length m
    uint32_t t_len;     // Target segment length n
    uint32_t cigar_off; // Output slot offset into packed CIGAR u32 buffer
    uint32_t cigar_cap; // Max CIGAR ops available for this task
};

struct GotohResult {
    int32_t final_cost;  // H(m, n) exact min-cost (or DP_INF if skipped/overflow)
    uint32_t cigar_len;  // Number of BAM-packed u32 CIGAR ops emitted (len<<4 | op)
    uint32_t edits;      // Total mismatches + indels
    uint32_t matches;    // Total exact base matches
};

struct TailTask {
    uint32_t q_off;
    uint32_t t_off;
    uint32_t q_len;
    uint32_t t_len;
    uint32_t cigar_off;
    uint32_t cigar_cap;
    int32_t  z_drop;
    int32_t  pad;
};

struct TailResult {
    uint32_t q_used;
    uint32_t t_used;
    uint32_t cigar_len;
    uint32_t edits;
    uint32_t matches;
    uint32_t flags;      // bit 0: hit_wall, bit 1: overflow/fallback_cpu
};

} // extern "C"

#ifdef __CUDACC__
#define TA_HD __host__ __device__
#else
#define TA_HD
#endif

// BAM CIGAR op codes matching TagAlign (`=`=7, `X`=8, `I`=1, `D`=2)
TA_HD static inline constexpr uint32_t pack_cigar(uint32_t op, uint32_t len) {
    return (len << 4) | (op & 0xFu);
}

// =============================================================================
// Exact CPU Reference Implementation (row-by-row, identical to src/extend.rs)
// =============================================================================
#ifndef TAGALIGN_CUDA_LIB
static void cpu_gotoh2_reference(
    const uint8_t* q,
    uint32_t m,
    const uint8_t* t,
    uint32_t n,
    const GotohParams& p,
    GotohResult* res,
    uint32_t* out_cigar,
    uint32_t cigar_cap
) {
    if (m == 0 && n == 0) {
        *res = {0, 0, 0, 0};
        return;
    }
    int32_t delta = static_cast<int32_t>(n) - static_cast<int32_t>(m);
    int32_t pad = std::min(static_cast<int32_t>(std::max(m, n) / 20 + 16), p.max_pad);
    int32_t shift_lo = std::min(delta, 0) - pad;
    int32_t shift_hi = std::max(delta, 0) + pad;
    uint32_t band_w = static_cast<uint32_t>(shift_hi - shift_lo + 1);

    std::vector<int32_t> prev_h(n + 1, DP_INF), prev_f1(n + 1, DP_INF), prev_f2(n + 1, DP_INF);
    std::vector<int32_t> cur_h(n + 1, DP_INF), cur_f1(n + 1, DP_INF), cur_f2(n + 1, DP_INF);
    std::vector<uint8_t> bt(static_cast<size_t>(m + 1) * band_w, 0);

    int32_t hi0 = std::min(shift_hi, static_cast<int32_t>(n));
    prev_h[0] = 0;
    bt[static_cast<size_t>(-shift_lo)] = 0;
    for (int32_t j = 1; j <= hi0; ++j) {
        int32_t e1 = p.goe1 + (j - 1) * p.ge1;
        int32_t e2 = p.goe2 + (j - 1) * p.ge2;
        uint8_t bh0 = (e1 <= e2) ? 1 : 3;
        prev_h[j] = (e1 <= e2) ? e1 : e2;
        bt[static_cast<size_t>(j - shift_lo)] = bh0 | ((j > 1) ? (8 | 32) : 0);
    }

    for (uint32_t i = 1; i <= m; ++i) {
        uint8_t qi = q[i - 1];
        int32_t col_base = static_cast<int32_t>(i) + shift_lo;
        int32_t lo_i = std::max(col_base, 0);
        int32_t hi_i = std::min(static_cast<int32_t>(i) + shift_hi, static_cast<int32_t>(n));
        size_t row_off = static_cast<size_t>(i) * band_w;

        int32_t e1_val = DP_INF, e2_val = DP_INF;
        for (int32_t j = lo_i; j <= hi_i; ++j) {
            int32_t open_f1 = prev_h[j] + p.goe1;
            int32_t ext_f1  = prev_f1[j] + p.ge1;
            int32_t f1_val  = (ext_f1 <= open_f1) ? ext_f1 : open_f1;
            uint8_t bt_f1   = (ext_f1 <= open_f1) ? 16 : 0;

            int32_t open_f2 = prev_h[j] + p.goe2;
            int32_t ext_f2  = prev_f2[j] + p.ge2;
            int32_t f2_val  = (ext_f2 <= open_f2) ? ext_f2 : open_f2;
            uint8_t bt_f2   = (ext_f2 <= open_f2) ? 64 : 0;

            uint8_t bt_e1 = 0, bt_e2 = 0;
            if (j > lo_i) {
                int32_t open_e1 = cur_h[j - 1] + p.goe1;
                int32_t ext_e1  = e1_val + p.ge1;
                if (ext_e1 <= open_e1) { e1_val = ext_e1; bt_e1 = 8; }
                else { e1_val = open_e1; bt_e1 = 0; }

                int32_t open_e2 = cur_h[j - 1] + p.goe2;
                int32_t ext_e2  = e2_val + p.ge2;
                if (ext_e2 <= open_e2) { e2_val = ext_e2; bt_e2 = 32; }
                else { e2_val = open_e2; bt_e2 = 0; }
            } else {
                e1_val = DP_INF;
                e2_val = DP_INF;
            }

            int32_t sub = DP_INF;
            if (j > 0) {
                int32_t cost = (qi == t[j - 1]) ? 0 : p.x_cost;
                sub = prev_h[j - 1] + cost;
            }

            int32_t h_val = sub;
            uint8_t bh = 0;
            if (e1_val < h_val) { h_val = e1_val; bh = 1; }
            if (f1_val < h_val) { h_val = f1_val; bh = 2; }
            if (e2_val < h_val) { h_val = e2_val; bh = 3; }
            if (f2_val < h_val) { h_val = f2_val; bh = 4; }

            cur_h[j] = h_val;
            cur_f1[j] = f1_val;
            cur_f2[j] = f2_val;
            bt[row_off + static_cast<size_t>(j - col_base)] = bh | bt_e1 | bt_f1 | bt_e2 | bt_f2;
        }
        if (hi_i + 1 <= static_cast<int32_t>(n)) {
            cur_h[hi_i + 1] = DP_INF;
            cur_f1[hi_i + 1] = DP_INF;
            cur_f2[hi_i + 1] = DP_INF;
        }
        if (lo_i > 0) {
            cur_h[lo_i - 1] = DP_INF;
            cur_f1[lo_i - 1] = DP_INF;
            cur_f2[lo_i - 1] = DP_INF;
        }
        std::swap(prev_h, cur_h);
        std::swap(prev_f1, cur_f1);
        std::swap(prev_f2, cur_f2);
    }

    // Traceback (identical to src/extend.rs)
    std::vector<uint32_t> rev_ops;
    int32_t i = static_cast<int32_t>(m);
    int32_t j = static_cast<int32_t>(n);
    uint8_t state = 0;
    uint32_t edits = 0, matches = 0;
    while (i > 0 || j > 0) {
        uint8_t code = bt[static_cast<size_t>(i) * band_w + static_cast<size_t>(j - (i + shift_lo))];
        if (state == 0) state = code & 7;
        uint32_t op = 7;
        if (state == 0) {
            bool eq = (q[i - 1] == t[j - 1]);
            op = eq ? 7 : 8;
            if (eq) ++matches; else ++edits;
            --i; --j;
        } else if (state == 1) {
            op = 2; ++edits; --j; // D
            if ((code & 8) == 0) state = 0;
        } else if (state == 2) {
            op = 1; ++edits; --i; // I
            if ((code & 16) == 0) state = 0;
        } else if (state == 3) {
            op = 2; ++edits; --j; // D2
            if ((code & 32) == 0) state = 0;
        } else {
            op = 1; ++edits; --i; // I2
            if ((code & 64) == 0) state = 0;
        }
        if (!rev_ops.empty() && (rev_ops.back() & 0xFu) == op) {
            rev_ops.back() += (1u << 4);
        } else {
            rev_ops.push_back(pack_cigar(op, 1));
        }
    }
    uint32_t n_ops = static_cast<uint32_t>(rev_ops.size());
    if (out_cigar && cigar_cap >= n_ops) {
        for (uint32_t k = 0; k < n_ops; ++k) {
            out_cigar[k] = rev_ops[n_ops - 1 - k];
        }
    }
    *res = {prev_h[n], n_ops, edits, matches};
}
#endif // !TAGALIGN_CUDA_LIB

// =============================================================================
// Anti-Diagonal Banded 2-Piece Convex Gotoh (shared math for CPU check & CUDA)
// =============================================================================
// Indexing: each cell (i, j) in the band has band-offset `b = (j - i) - shift_lo`
// in `[0, band_w - 1]`. Notice:
//   - (i-1, j-1) has the EXACT SAME band offset `b` on diagonal `d - 2`!
//   - (i-1, j)   has band offset `b + 1` on diagonal `d - 1`!
//   - (i, j-1)   has band offset `b - 1` on diagonal `d - 1`!
// That property makes warp-cooperative shared-memory access 100% coalesced and
// bank-conflict-free!

#ifndef TAGALIGN_CPU_ONLY

__global__ void gotoh2_banded_antidiag_kernel(
    const uint8_t* __restrict__ q_buf,
    const uint8_t* __restrict__ t_buf,
    const GotohTask* __restrict__ tasks,
    uint32_t n_tasks,
    GotohParams p,
    int32_t shmem_w_half,
    uint8_t* __restrict__ bt_workspace,
    uint64_t bt_stride_per_task,
    GotohResult* __restrict__ results,
    uint32_t* __restrict__ cigar_buf
) {
    // 1 warp (32 threads) per alignment task
    const uint32_t warp_id = (blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    const uint32_t lane    = threadIdx.x & 31u;
    const uint32_t warp_in_block = threadIdx.x >> 5;
    if (warp_id >= n_tasks) return;

    const GotohTask task = tasks[warp_id];
    const uint32_t m = task.q_len;
    const uint32_t n = task.t_len;
    const uint8_t* q = q_buf + task.q_off;
    const uint8_t* t = t_buf + task.t_off;

    if (m == 0 && n == 0) {
        if (lane == 0) results[warp_id] = {0, 0, 0, 0};
        return;
    }

    const int32_t delta    = static_cast<int32_t>(n) - static_cast<int32_t>(m);
    const int32_t pad      = min(static_cast<int32_t>(max(m, n) / 20u + 16u), p.max_pad);
    const int32_t shift_lo = min(delta, 0) - pad;
    const int32_t shift_hi = max(delta, 0) + pad;
    const int32_t band_w   = shift_hi - shift_lo + 1;
    const int32_t k_cap    = (band_w + 1) >> 1;

    if (k_cap > shmem_w_half || band_w > MAX_SHMEM_BAND ||
        static_cast<uint64_t>(m + 1) * band_w > bt_stride_per_task) {
        if (lane == 0) results[warp_id] = {DP_INF, 0, 0, 0};
        return;
    }

    // Parity-compressed dynamic shared memory per warp:
    // On diagonal d, only band offsets b = 2*k + parity are active (parity = (d + shift_lo) & 1).
    // Indexing by k = b >> 1 halves shmem footprint, eliminates idle lanes (100% warp utilization),
    // and removes 2-way shmem bank conflicts.
    extern __shared__ int32_t smem[];
    const int32_t W = shmem_w_half;
    int32_t* base = smem + static_cast<size_t>(warp_in_block) * (11 * W);
    int32_t* H_ring[3]  = { base + 0*W, base + 1*W, base + 2*W };
    int32_t* E1_ring[2] = { base + 3*W, base + 4*W };
    int32_t* E2_ring[2] = { base + 5*W, base + 6*W };
    int32_t* F1_ring[2] = { base + 7*W, base + 8*W };
    int32_t* F2_ring[2] = { base + 9*W, base + 10*W };

    for (int32_t k = lane; k < k_cap; k += 32) {
        H_ring[0][k] = DP_INF; H_ring[1][k] = DP_INF; H_ring[2][k] = DP_INF;
        E1_ring[0][k] = DP_INF; E1_ring[1][k] = DP_INF;
        E2_ring[0][k] = DP_INF; E2_ring[1][k] = DP_INF;
        F1_ring[0][k] = DP_INF; F1_ring[1][k] = DP_INF;
        F2_ring[0][k] = DP_INF; F2_ring[1][k] = DP_INF;
    }
    __syncwarp();

    uint8_t* bt = bt_workspace + static_cast<uint64_t>(warp_id) * bt_stride_per_task;

    // Diagonal d = 0 -> cell (0, 0) at band offset b0 = -shift_lo (compressed slot k0 = b0 >> 1)
    if (lane == 0) {
        int32_t b0 = -shift_lo;
        H_ring[0][b0 >> 1] = 0;
        bt[b0] = 0;
    }
    __syncwarp();

    const int32_t max_d = static_cast<int32_t>(m + n);
    for (int32_t d = 1; d <= max_d; ++d) {
        int32_t* cur_H  = H_ring[d % 3];
        const int32_t* p1_H  = H_ring[(d + 2) % 3];
        const int32_t* p2_H  = H_ring[(d + 1) % 3];
        int32_t* cur_E1 = E1_ring[d & 1];
        const int32_t* p1_E1 = E1_ring[(d - 1) & 1];
        int32_t* cur_E2 = E2_ring[d & 1];
        const int32_t* p1_E2 = E2_ring[(d - 1) & 1];
        int32_t* cur_F1 = F1_ring[d & 1];
        const int32_t* p1_F1 = F1_ring[(d - 1) & 1];
        int32_t* cur_F2 = F2_ring[d & 1];
        const int32_t* p1_F2 = F2_ring[(d - 1) & 1];

        const int32_t parity = (d + shift_lo) & 1;
        const int32_t n_k    = (band_w - parity + 1) >> 1;
        for (int32_t k = lane; k < n_k; k += 32) {
            const int32_t b = (k << 1) + parity;
            const int32_t j = (d + b + shift_lo) >> 1;
            const int32_t i = d - j;
            if (i < 0 || i > static_cast<int32_t>(m) || j < 0 || j > static_cast<int32_t>(n)) {
                cur_H[k] = DP_INF; cur_E1[k] = DP_INF; cur_E2[k] = DP_INF;
                cur_F1[k] = DP_INF; cur_F2[k] = DP_INF;
                continue;
            }

            if (i == 0) {
                int32_t e1 = p.goe1 + (j - 1) * p.ge1;
                int32_t e2 = p.goe2 + (j - 1) * p.ge2;
                uint8_t bh0 = (e1 <= e2) ? 1 : 3;
                cur_H[k]  = (e1 <= e2) ? e1 : e2;
                cur_E1[k] = e1;
                cur_E2[k] = e2;
                cur_F1[k] = DP_INF;
                cur_F2[k] = DP_INF;
                bt[b] = bh0 | ((j > 1) ? (8 | 32) : 0);
                continue;
            }

            // Up dependency (i-1, j) -> b + 1 on d - 1 -> compressed index k_up = k + parity
            int32_t f1_val = DP_INF, f2_val = DP_INF;
            uint8_t bt_f1 = 0, bt_f2 = 0;
            if (b + 1 < band_w) {
                const int32_t k_up = k + parity;
                int32_t ph_up = p1_H[k_up];
                int32_t open1 = ph_up + p.goe1;
                int32_t ext1  = p1_F1[k_up] + p.ge1;
                if (ext1 <= open1) { f1_val = ext1; bt_f1 = 16; } else { f1_val = open1; }

                int32_t open2 = ph_up + p.goe2;
                int32_t ext2  = p1_F2[k_up] + p.ge2;
                if (ext2 <= open2) { f2_val = ext2; bt_f2 = 64; } else { f2_val = open2; }
            }

            // Left dependency (i, j-1) -> b - 1 on d - 1 -> compressed index k_left = k - (1 - parity)
            int32_t e1_val = DP_INF, e2_val = DP_INF;
            uint8_t bt_e1 = 0, bt_e2 = 0;
            if (j > 0 && b > 0) {
                const int32_t k_left = k - (1 - parity);
                int32_t ch_left = p1_H[k_left];
                int32_t open1   = ch_left + p.goe1;
                int32_t ext1    = p1_E1[k_left] + p.ge1;
                if (ext1 <= open1) { e1_val = ext1; bt_e1 = 8; } else { e1_val = open1; }

                int32_t open2   = ch_left + p.goe2;
                int32_t ext2    = p1_E2[k_left] + p.ge2;
                if (ext2 <= open2) { e2_val = ext2; bt_e2 = 32; } else { e2_val = open2; }
            }

            // Diagonal dependency (i-1, j-1) -> same band b on d - 2 -> exact same slot k
            int32_t sub = DP_INF;
            if (j > 0) {
                int32_t cost = (q[i - 1] == t[j - 1]) ? 0 : p.x_cost;
                sub = p2_H[k] + cost;
            }

            int32_t h_val = sub;
            uint8_t bh = 0;
            if (e1_val < h_val) { h_val = e1_val; bh = 1; }
            if (f1_val < h_val) { h_val = f1_val; bh = 2; }
            if (e2_val < h_val) { h_val = e2_val; bh = 3; }
            if (f2_val < h_val) { h_val = f2_val; bh = 4; }

            cur_H[k]  = h_val;
            cur_E1[k] = e1_val;
            cur_E2[k] = e2_val;
            cur_F1[k] = f1_val;
            cur_F2[k] = f2_val;
            bt[static_cast<size_t>(i) * band_w + b] = bh | bt_e1 | bt_f1 | bt_e2 | bt_f2;
        }
        __syncwarp();
    }

    // Lane 0 performs exact traceback and writes forward-order packed CIGAR ops
    if (lane == 0) {
        int32_t b_end = delta - shift_lo;
        int32_t final_cost = H_ring[max_d % 3][b_end >> 1];
        int32_t i = static_cast<int32_t>(m);
        int32_t j = static_cast<int32_t>(n);
        uint8_t state = 0;
        uint32_t edits = 0, matches = 0, n_ops = 0;
        uint32_t* out = cigar_buf + task.cigar_off;
        const uint32_t cap = task.cigar_cap;

        while (i > 0 || j > 0) {
            uint8_t code = bt[static_cast<size_t>(i) * band_w + (j - i - shift_lo)];
            if (state == 0) state = code & 7;
            uint32_t op = 7;
            if (state == 0) {
                bool eq = (q[i - 1] == t[j - 1]);
                op = eq ? 7 : 8;
                if (eq) ++matches; else ++edits;
                --i; --j;
            } else if (state == 1) {
                op = 2; ++edits; --j;
                if ((code & 8) == 0) state = 0;
            } else if (state == 2) {
                op = 1; ++edits; --i;
                if ((code & 16) == 0) state = 0;
            } else if (state == 3) {
                op = 2; ++edits; --j;
                if ((code & 32) == 0) state = 0;
            } else {
                op = 1; ++edits; --i;
                if ((code & 64) == 0) state = 0;
            }
            if (n_ops > 0 && n_ops <= cap && (out[n_ops - 1] & 0xFu) == op) {
                out[n_ops - 1] += (1u << 4);
            } else {
                if (n_ops < cap) out[n_ops] = pack_cigar(op, 1);
                ++n_ops;
            }
        }
        // Reverse CIGAR in place to forward reference order
        if (n_ops <= cap) {
            for (uint32_t k = 0; k < n_ops / 2; ++k) {
                uint32_t tmp = out[k];
                out[k] = out[n_ops - 1 - k];
                out[n_ops - 1 - k] = tmp;
            }
        }
        results[warp_id] = {final_cost, n_ops, edits, matches};
    }
}

// =============================================================================
// Warp-Cooperative Anti-Diagonal 1-Piece Z-Drop Tail Extension Kernel
// Bit-exact mirror of `src/extend.rs::affine_extend_tail_dp` (X=6, GOE=8, E=2).
// =============================================================================
__global__ void tail_banded_antidiag_kernel(
    const uint8_t* __restrict__ q_buf,
    const uint8_t* __restrict__ t_buf,
    const TailTask* __restrict__ tasks,
    uint32_t n_tasks,
    int32_t shmem_w_half,
    int32_t row_ring_size,
    uint8_t* __restrict__ bt_workspace,
    uint64_t bt_stride_per_task,
    TailResult* __restrict__ results,
    uint32_t* __restrict__ cigar_buf
) {
    const uint32_t warp_id = (blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    const uint32_t lane    = threadIdx.x & 31u;
    const uint32_t warp_in_block = threadIdx.x >> 5;
    if (warp_id >= n_tasks) return;

    const TailTask task = tasks[warp_id];
    const int32_t m = static_cast<int32_t>(task.q_len);
    const int32_t n = static_cast<int32_t>(task.t_len);
    if (m <= 0 || n <= 0) {
        if (lane == 0) results[warp_id] = {0, 0, 0, 0, 0, 0};
        return;
    }

    int32_t pad = task.pad;
    int32_t band_w = 2 * pad + 1;
    if (static_cast<uint64_t>(m + 1) * static_cast<uint64_t>(band_w) > MAX_DP_CELLS_LIMIT) {
        int32_t max_bw = static_cast<int32_t>(MAX_DP_CELLS_LIMIT / static_cast<uint64_t>(m + 1));
        if (max_bw < 33) {
            if (lane == 0) results[warp_id] = {0, 0, 0, 0, 0, 0};
            return;
        }
        pad = (max_bw - 1) / 2;
        band_w = 2 * pad + 1;
    }

    const int32_t shift_lo = -pad;
    const int32_t k_cap = (band_w + 1) >> 1;
    if (k_cap > shmem_w_half || band_w > TAIL_MAX_SHMEM_BAND ||
        pad + 4 > row_ring_size ||
        static_cast<uint64_t>(m + 1) * static_cast<uint64_t>(band_w) > bt_stride_per_task) {
        if (lane == 0) results[warp_id] = {0, 0, 0, 0, 0, 2u}; // fallback CPU
        return;
    }

    const uint8_t* q = q_buf + task.q_off;
    const uint8_t* t = t_buf + task.t_off;

    // Shared memory per warp: 7*W (H[3], E[2], F[2]) + 2*R (row_max_s, row_best_j) + 4 (ctrl)
    extern __shared__ int32_t smem[];
    const int32_t W = shmem_w_half;
    const int32_t R = row_ring_size;
    const int32_t row_mask = R - 1;
    const size_t warp_stride = static_cast<size_t>(7 * W + 2 * R + 4);
    int32_t* base = smem + static_cast<size_t>(warp_in_block) * warp_stride;
    int32_t* H_ring[3] = { base + 0 * W, base + 1 * W, base + 2 * W };
    int32_t* E_ring[2] = { base + 3 * W, base + 4 * W };
    int32_t* F_ring[2] = { base + 5 * W, base + 6 * W };
    int32_t* row_max_s = base + 7 * W;
    int32_t* row_best_j = row_max_s + R;
    int32_t* stop_flag = row_best_j + R;

    for (int32_t k = lane; k < k_cap; k += 32) {
        H_ring[0][k] = DP_INF; H_ring[1][k] = DP_INF; H_ring[2][k] = DP_INF;
        E_ring[0][k] = DP_INF; E_ring[1][k] = DP_INF;
        F_ring[0][k] = DP_INF; F_ring[1][k] = DP_INF;
    }
    for (int32_t r = lane; r < R; r += 32) {
        row_max_s[r] = INT32_MIN;
        row_best_j[r] = 0;
    }

    uint8_t* bt = bt_workspace + static_cast<uint64_t>(warp_id) * bt_stride_per_task;
    if (lane == 0) {
        const int32_t b0 = -shift_lo; // pad
        H_ring[0][b0 >> 1] = 0;
        bt[b0] = 0;
        *stop_flag = 0;
    }
    __syncwarp();

    int32_t best_s = 0;
    int32_t best_i = 0;
    int32_t best_j = 0;
    int32_t best_end_s = INT32_MIN;
    int32_t best_end_j = 0;
    int32_t next_row = 1;
    const int32_t max_row = min(m, n + pad);
    const int32_t max_d = max_row + min(n, max_row + pad);

    for (int32_t d = 1; d <= max_d; ++d) {
        int32_t* cur_H = H_ring[d % 3];
        const int32_t* p1_H = H_ring[(d + 2) % 3];
        const int32_t* p2_H = H_ring[(d + 1) % 3];
        int32_t* cur_E = E_ring[d & 1];
        const int32_t* p1_E = E_ring[(d - 1) & 1];
        int32_t* cur_F = F_ring[d & 1];
        const int32_t* p1_F = F_ring[(d - 1) & 1];

        const int32_t parity = (d + shift_lo) & 1;
        const int32_t n_k = (band_w - parity + 1) >> 1;
        for (int32_t k = lane; k < n_k; k += 32) {
            const int32_t b = (k << 1) + parity;
            const int32_t j = (d + b + shift_lo) >> 1;
            const int32_t i = d - j;
            if (i < 0 || i > m || j < 0 || j > n) {
                cur_H[k] = DP_INF;
                cur_E[k] = DP_INF;
                cur_F[k] = DP_INF;
                continue;
            }
            if (i == 0) {
                // j in 1..=min(pad, n)
                const int32_t h0 = TAIL_GOE + (j - 1) * TAIL_GAP_EXT;
                cur_H[k] = h0;
                cur_E[k] = DP_INF;
                cur_F[k] = DP_INF;
                bt[b] = static_cast<uint8_t>(1u | ((j > 1) ? 4u : 0u));
                continue;
            }

            // Up dependency (i-1, j) -> b + 1 on d - 1
            int32_t f_val = DP_INF;
            uint8_t bt_f = 0;
            if (b + 1 < band_w) {
                const int32_t k_up = k + parity;
                const int32_t open_f = p1_H[k_up] + TAIL_GOE;
                const int32_t ext_f  = p1_F[k_up] + TAIL_GAP_EXT;
                if (ext_f <= open_f) { f_val = ext_f; bt_f = 8u; } else { f_val = open_f; }
            }

            // Left dependency (i, j-1) -> b - 1 on d - 1
            const int32_t lo_i = (i - pad > 0) ? (i - pad) : 0;
            int32_t e_val = DP_INF;
            uint8_t bt_e = 0;
            if (j > lo_i && b > 0) {
                const int32_t k_left = k - (1 - parity);
                const int32_t open_e = p1_H[k_left] + TAIL_GOE;
                const int32_t ext_e  = p1_E[k_left] + TAIL_GAP_EXT;
                if (ext_e <= open_e) { e_val = ext_e; bt_e = 4u; } else { e_val = open_e; }
            }

            // Diagonal dependency (i-1, j-1) -> same band b on d - 2
            int32_t sub = DP_INF;
            if (j > 0) {
                const int32_t cost = (q[i - 1] == t[j - 1]) ? 0 : TAIL_X_COST;
                sub = p2_H[k] + cost;
            }

            int32_t h_val;
            uint8_t bh;
            if (sub <= e_val && sub <= f_val) { h_val = sub; bh = 0u; }
            else if (e_val <= f_val)          { h_val = e_val; bh = 1u; }
            else                              { h_val = f_val; bh = 2u; }

            cur_H[k] = h_val;
            cur_E[k] = e_val;
            cur_F[k] = f_val;
            bt[static_cast<size_t>(i) * static_cast<size_t>(band_w) + static_cast<size_t>(b)] = bh | bt_e | bt_f;

            // Every lane on diagonal d has a distinct row i (since i + j = d) -> race-free!
            const int32_t slot = i & row_mask;
            if (j == lo_i) {
                row_max_s[slot] = INT32_MIN;
                row_best_j[slot] = 0;
            }
            if (h_val < DP_INF / 2) {
                const int32_t s = i + j - h_val;
                if (s > row_max_s[slot]) {
                    row_max_s[slot] = s;
                    row_best_j[slot] = j;
                }
            }
        }
        __syncwarp();

        if (lane == 0) {
            while (next_row <= max_row) {
                const int32_t hi_r = min(n, next_row + pad);
                if (next_row + hi_r > d) break;
                const int32_t slot = next_row & row_mask;
                const int32_t rms = row_max_s[slot];
                const int32_t rbj = row_best_j[slot];
                if (rms > best_s) {
                    best_s = rms;
                    best_i = next_row;
                    best_j = rbj;
                }
                if (next_row == m && rms > best_end_s) {
                    best_end_s = rms;
                    best_end_j = rbj;
                }
                if (next_row > 16 && static_cast<int64_t>(rms) + static_cast<int64_t>(task.z_drop) < static_cast<int64_t>(best_s)) {
                    *stop_flag = 1;
                    break;
                }
                ++next_row;
            }
        }
        __syncwarp();
        if (*stop_flag) break;
    }

    if (lane == 0) {
        int32_t end_i = 0, end_j = 0;
        if (best_end_s > 0 && static_cast<int64_t>(best_end_s) + 24 >= static_cast<int64_t>(best_s)) {
            end_i = m;
            end_j = best_end_j;
        } else if (best_s >= 16 && best_i > 0 && best_j > 0) {
            end_i = best_i;
            end_j = best_j;
        } else {
            results[warp_id] = {0, 0, 0, 0, 0, 0};
            return;
        }

        const uint32_t hit_wall = ((abs(end_j - end_i) + 4) >= pad) ? 1u : 0u;
        int32_t i = end_i;
        int32_t j = end_j;
        uint8_t state = 0;
        uint32_t edits = 0, matches = 0, n_ops = 0;
        uint32_t* out = cigar_buf + task.cigar_off;
        const uint32_t cap = task.cigar_cap;

        while (i > 0 || j > 0) {
            const uint8_t code = bt[static_cast<size_t>(i) * static_cast<size_t>(band_w) + static_cast<size_t>(j - i - shift_lo)];
            if (state == 0) state = code & 3u;
            uint32_t op = 7u;
            if (state == 0) {
                const bool eq = (q[i - 1] == t[j - 1]);
                op = eq ? 7u : 8u;
                if (eq) ++matches; else ++edits;
                --i; --j;
            } else if (state == 1) {
                op = 2u; ++edits; --j;
                if ((code & 4u) == 0) state = 0;
            } else {
                op = 1u; ++edits; --i;
                if ((code & 8u) == 0) state = 0;
            }
            if (n_ops > 0 && n_ops <= cap && (out[n_ops - 1] & 0xFu) == op) {
                out[n_ops - 1] += (1u << 4);
            } else {
                if (n_ops < cap) out[n_ops] = pack_cigar(op, 1);
                ++n_ops;
            }
        }
        uint32_t flags = hit_wall;
        if (n_ops <= cap) {
            for (uint32_t k = 0; k < n_ops / 2; ++k) {
                uint32_t tmp = out[k];
                out[k] = out[n_ops - 1 - k];
                out[n_ops - 1 - k] = tmp;
            }
        } else {
            flags |= 2u; // CIGAR overflow -> CPU fallback
        }
        results[warp_id] = {
            static_cast<uint32_t>(end_i),
            static_cast<uint32_t>(end_j),
            n_ops,
            edits,
            matches,
            flags
        };
    }
}

namespace {

struct GotohGpuPool {
    std::mutex mu;
    cudaStream_t stream = nullptr;
    // Persistent device buffers
    uint8_t* d_q = nullptr;
    size_t cap_q = 0;
    uint8_t* d_t = nullptr;
    size_t cap_t = 0;
    GotohTask* d_tasks = nullptr;
    size_t cap_tasks = 0;
    uint8_t* d_bt = nullptr;
    size_t cap_bt = 0;
    GotohResult* d_res = nullptr;
    size_t cap_res = 0;
    uint32_t* d_cig = nullptr;
    size_t cap_cig = 0;
    TailTask* d_ttasks = nullptr;
    size_t cap_ttasks = 0;
    TailResult* d_tres = nullptr;
    size_t cap_tres = 0;
    // Persistent pinned host staging buffers (full PCIe DMA bandwidth, zero pageable sync stalls)
    uint8_t* p_q = nullptr;
    size_t pcap_q = 0;
    uint8_t* p_t = nullptr;
    size_t pcap_t = 0;
    GotohTask* p_tasks = nullptr;
    size_t pcap_tasks = 0;
    GotohResult* p_res = nullptr;
    size_t pcap_res = 0;
    uint32_t* p_cig = nullptr;
    size_t pcap_cig = 0;
    TailTask* p_ttasks = nullptr;
    size_t pcap_ttasks = 0;
    TailResult* p_tres = nullptr;
    size_t pcap_tres = 0;
    size_t configured_shmem = 49152;
    size_t configured_tail_shmem = 49152;

    template <typename T>
    static cudaError_t ensure(T** ptr, size_t* cap, size_t need) {
        size_t req = need ? need : 1;
        if (req <= *cap && *ptr != nullptr) return cudaSuccess;
        if (*ptr != nullptr) {
            cudaFree(*ptr);
            *ptr = nullptr;
            *cap = 0;
        }
        size_t alloc_n = req + (req >> 2); // +25% headroom to minimize reallocations
        cudaError_t err = cudaMalloc(ptr, alloc_n * sizeof(T));
        if (err == cudaSuccess) *cap = alloc_n;
        return err;
    }

    template <typename T>
    static cudaError_t ensure_pinned(T** ptr, size_t* cap, size_t need) {
        size_t req = need ? need : 1;
        if (req <= *cap && *ptr != nullptr) return cudaSuccess;
        if (*ptr != nullptr) {
            cudaFreeHost(*ptr);
            *ptr = nullptr;
            *cap = 0;
        }
        size_t alloc_n = req + (req >> 2);
        cudaError_t err = cudaHostAlloc(reinterpret_cast<void**>(ptr), alloc_n * sizeof(T), cudaHostAllocDefault);
        if (err == cudaSuccess) *cap = alloc_n;
        return err;
    }

    void release_locked() {
        if (d_q) { cudaFree(d_q); d_q = nullptr; cap_q = 0; }
        if (d_t) { cudaFree(d_t); d_t = nullptr; cap_t = 0; }
        if (d_tasks) { cudaFree(d_tasks); d_tasks = nullptr; cap_tasks = 0; }
        if (d_bt) { cudaFree(d_bt); d_bt = nullptr; cap_bt = 0; }
        if (d_res) { cudaFree(d_res); d_res = nullptr; cap_res = 0; }
        if (d_cig) { cudaFree(d_cig); d_cig = nullptr; cap_cig = 0; }
        if (d_ttasks) { cudaFree(d_ttasks); d_ttasks = nullptr; cap_ttasks = 0; }
        if (d_tres) { cudaFree(d_tres); d_tres = nullptr; cap_tres = 0; }
        if (p_q) { cudaFreeHost(p_q); p_q = nullptr; pcap_q = 0; }
        if (p_t) { cudaFreeHost(p_t); p_t = nullptr; pcap_t = 0; }
        if (p_tasks) { cudaFreeHost(p_tasks); p_tasks = nullptr; pcap_tasks = 0; }
        if (p_res) { cudaFreeHost(p_res); p_res = nullptr; pcap_res = 0; }
        if (p_cig) { cudaFreeHost(p_cig); p_cig = nullptr; pcap_cig = 0; }
        if (p_ttasks) { cudaFreeHost(p_ttasks); p_ttasks = nullptr; pcap_ttasks = 0; }
        if (p_tres) { cudaFreeHost(p_tres); p_tres = nullptr; pcap_tres = 0; }
        if (stream) { cudaStreamDestroy(stream); stream = nullptr; }
    }

    ~GotohGpuPool() {
        // Note: CUDA driver may already be shutting down at process exit; ignore teardown errors.
        release_locked();
    }
};

static GotohGpuPool& global_gpu_pool() {
    static GotohGpuPool pool;
    return pool;
}

} // namespace

extern "C" void tagalign_gpu_gotoh2_pool_free() {
    GotohGpuPool& pool = global_gpu_pool();
    std::lock_guard<std::mutex> lock(pool.mu);
    pool.release_locked();
}

extern "C" int tagalign_gpu_gotoh2_batch(
    const uint8_t* h_q_buf,
    uint64_t q_bytes,
    const uint8_t* h_t_buf,
    uint64_t t_bytes,
    const GotohTask* h_tasks,
    uint32_t n_tasks,
    GotohParams params,
    uint64_t max_bt_stride,
    GotohResult* h_results,
    uint32_t* h_cigar_buf,
    uint64_t cigar_total_u32
) {
    if (n_tasks == 0) return 0;

    // Dynamically size parity-compressed shared memory & warps_per_block so narrow gaps
    // keep max SM occupancy (4 warps/block) while wide SV bands (up to 2,177) also fit on L4/H100!
    int32_t max_band_w = 1;
    for (uint32_t k = 0; k < n_tasks; ++k) {
        int32_t m = static_cast<int32_t>(h_tasks[k].q_len);
        int32_t n = static_cast<int32_t>(h_tasks[k].t_len);
        int32_t delta = std::abs(n - m);
        int32_t pad = std::min(std::max(m, n) / 20 + 16, params.max_pad);
        int32_t bw = delta + 2 * pad + 1;
        if (bw > max_band_w && bw <= MAX_SHMEM_BAND) max_band_w = bw;
    }
    const int32_t shmem_w_half = (((max_band_w + 1) >> 1) + 7) & ~7; // 32-byte aligned half-band

    GotohGpuPool& pool = global_gpu_pool();
    std::lock_guard<std::mutex> lock(pool.mu);

    cudaError_t err = cudaSuccess;
    if (!pool.stream) {
        if ((err = cudaStreamCreateWithFlags(&pool.stream, cudaStreamNonBlocking)) != cudaSuccess) {
            return static_cast<int>(err);
        }
    }

    if ((err = GotohGpuPool::ensure(&pool.d_q, &pool.cap_q, q_bytes)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure(&pool.d_t, &pool.cap_t, t_bytes)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure(&pool.d_tasks, &pool.cap_tasks, n_tasks)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure(&pool.d_bt, &pool.cap_bt, max_bt_stride * n_tasks)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure(&pool.d_res, &pool.cap_res, n_tasks)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure(&pool.d_cig, &pool.cap_cig, cigar_total_u32)) != cudaSuccess) return static_cast<int>(err);

    if ((err = GotohGpuPool::ensure_pinned(&pool.p_q, &pool.pcap_q, q_bytes)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure_pinned(&pool.p_t, &pool.pcap_t, t_bytes)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure_pinned(&pool.p_tasks, &pool.pcap_tasks, n_tasks)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure_pinned(&pool.p_res, &pool.pcap_res, n_tasks)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure_pinned(&pool.p_cig, &pool.pcap_cig, cigar_total_u32)) != cudaSuccess) return static_cast<int>(err);

    if (q_bytes) {
        std::memcpy(pool.p_q, h_q_buf, q_bytes);
        if ((err = cudaMemcpyAsync(pool.d_q, pool.p_q, q_bytes, cudaMemcpyHostToDevice, pool.stream)) != cudaSuccess)
            return static_cast<int>(err);
    }
    if (t_bytes) {
        std::memcpy(pool.p_t, h_t_buf, t_bytes);
        if ((err = cudaMemcpyAsync(pool.d_t, pool.p_t, t_bytes, cudaMemcpyHostToDevice, pool.stream)) != cudaSuccess)
            return static_cast<int>(err);
    }
    std::memcpy(pool.p_tasks, h_tasks, sizeof(GotohTask) * n_tasks);
    if ((err = cudaMemcpyAsync(pool.d_tasks, pool.p_tasks, sizeof(GotohTask) * n_tasks, cudaMemcpyHostToDevice, pool.stream)) != cudaSuccess)
        return static_cast<int>(err);

    {
        const size_t bytes_per_warp = static_cast<size_t>(11) * static_cast<size_t>(shmem_w_half) * sizeof(int32_t);
        const uint32_t warps_per_block = (bytes_per_warp * 4 <= 49152) ? 4u : ((bytes_per_warp * 2 <= 49152) ? 2u : 1u);
        const uint32_t threads = warps_per_block * 32;
        const uint32_t blocks = (n_tasks + warps_per_block - 1) / warps_per_block;
        const size_t shmem_bytes = static_cast<size_t>(warps_per_block) * bytes_per_warp;
        if (shmem_bytes > pool.configured_shmem) {
            err = cudaFuncSetAttribute(
                gotoh2_banded_antidiag_kernel,
                cudaFuncAttributeMaxDynamicSharedMemorySize,
                static_cast<int>(shmem_bytes)
            );
            if (err != cudaSuccess) return static_cast<int>(err);
            pool.configured_shmem = shmem_bytes;
        }

        gotoh2_banded_antidiag_kernel<<<blocks, threads, shmem_bytes, pool.stream>>>(
            pool.d_q, pool.d_t, pool.d_tasks, n_tasks, params, shmem_w_half,
            pool.d_bt, max_bt_stride, pool.d_res, pool.d_cig
        );
        err = cudaGetLastError();
        if (err != cudaSuccess) return static_cast<int>(err);
    }

    if ((err = cudaMemcpyAsync(pool.p_res, pool.d_res, sizeof(GotohResult) * n_tasks, cudaMemcpyDeviceToHost, pool.stream)) != cudaSuccess)
        return static_cast<int>(err);
    if (cigar_total_u32 && (err = cudaMemcpyAsync(pool.p_cig, pool.d_cig, sizeof(uint32_t) * cigar_total_u32, cudaMemcpyDeviceToHost, pool.stream)) != cudaSuccess)
        return static_cast<int>(err);

    if ((err = cudaStreamSynchronize(pool.stream)) != cudaSuccess) {
        return static_cast<int>(err);
    }

    std::memcpy(h_results, pool.p_res, sizeof(GotohResult) * n_tasks);
    if (cigar_total_u32) {
        std::memcpy(h_cigar_buf, pool.p_cig, sizeof(uint32_t) * cigar_total_u32);
    }
    return 0;
}

extern "C" int tagalign_gpu_tail_batch(
    const uint8_t* h_q_buf,
    uint64_t q_bytes,
    const uint8_t* h_t_buf,
    uint64_t t_bytes,
    const TailTask* h_tasks,
    uint32_t n_tasks,
    uint64_t max_bt_stride,
    TailResult* h_results,
    uint32_t* h_cigar_buf,
    uint64_t cigar_total_u32
) {
    if (n_tasks == 0) return 0;

    int32_t max_pad = 1;
    for (uint32_t k = 0; k < n_tasks; ++k) {
        int32_t m = static_cast<int32_t>(h_tasks[k].q_len);
        int32_t p = h_tasks[k].pad;
        if (m > 0 && static_cast<uint64_t>(m + 1) * static_cast<uint64_t>(2 * p + 1) > MAX_DP_CELLS_LIMIT) {
            int32_t max_bw = static_cast<int32_t>(MAX_DP_CELLS_LIMIT / static_cast<uint64_t>(m + 1));
            p = (max_bw >= 33) ? ((max_bw - 1) / 2) : 1;
        }
        if (p > max_pad && (2 * p + 1) <= TAIL_MAX_SHMEM_BAND) max_pad = p;
    }
    const int32_t max_band_w = 2 * max_pad + 1;
    const int32_t shmem_w_half = (((max_band_w + 1) >> 1) + 7) & ~7;
    int32_t row_ring_size = 32;
    while (row_ring_size < max_pad + 4) row_ring_size <<= 1;

    GotohGpuPool& pool = global_gpu_pool();
    std::lock_guard<std::mutex> lock(pool.mu);

    cudaError_t err = cudaSuccess;
    if (!pool.stream) {
        if ((err = cudaStreamCreateWithFlags(&pool.stream, cudaStreamNonBlocking)) != cudaSuccess) {
            return static_cast<int>(err);
        }
    }

    if ((err = GotohGpuPool::ensure(&pool.d_q, &pool.cap_q, q_bytes)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure(&pool.d_t, &pool.cap_t, t_bytes)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure(&pool.d_ttasks, &pool.cap_ttasks, n_tasks)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure(&pool.d_bt, &pool.cap_bt, max_bt_stride * n_tasks)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure(&pool.d_tres, &pool.cap_tres, n_tasks)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure(&pool.d_cig, &pool.cap_cig, cigar_total_u32)) != cudaSuccess) return static_cast<int>(err);

    if ((err = GotohGpuPool::ensure_pinned(&pool.p_q, &pool.pcap_q, q_bytes)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure_pinned(&pool.p_t, &pool.pcap_t, t_bytes)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure_pinned(&pool.p_ttasks, &pool.pcap_ttasks, n_tasks)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure_pinned(&pool.p_tres, &pool.pcap_tres, n_tasks)) != cudaSuccess) return static_cast<int>(err);
    if ((err = GotohGpuPool::ensure_pinned(&pool.p_cig, &pool.pcap_cig, cigar_total_u32)) != cudaSuccess) return static_cast<int>(err);

    if (q_bytes) {
        std::memcpy(pool.p_q, h_q_buf, q_bytes);
        if ((err = cudaMemcpyAsync(pool.d_q, pool.p_q, q_bytes, cudaMemcpyHostToDevice, pool.stream)) != cudaSuccess)
            return static_cast<int>(err);
    }
    if (t_bytes) {
        std::memcpy(pool.p_t, h_t_buf, t_bytes);
        if ((err = cudaMemcpyAsync(pool.d_t, pool.p_t, t_bytes, cudaMemcpyHostToDevice, pool.stream)) != cudaSuccess)
            return static_cast<int>(err);
    }
    std::memcpy(pool.p_ttasks, h_tasks, sizeof(TailTask) * n_tasks);
    if ((err = cudaMemcpyAsync(pool.d_ttasks, pool.p_ttasks, sizeof(TailTask) * n_tasks, cudaMemcpyHostToDevice, pool.stream)) != cudaSuccess)
        return static_cast<int>(err);

    {
        const size_t bytes_per_warp = static_cast<size_t>(7 * shmem_w_half + 2 * row_ring_size + 4) * sizeof(int32_t);
        const uint32_t warps_per_block = (bytes_per_warp * 4 <= 49152) ? 4u : ((bytes_per_warp * 2 <= 49152) ? 2u : 1u);
        const uint32_t threads = warps_per_block * 32;
        const uint32_t blocks = (n_tasks + warps_per_block - 1) / warps_per_block;
        const size_t shmem_bytes = static_cast<size_t>(warps_per_block) * bytes_per_warp;
        if (shmem_bytes > pool.configured_tail_shmem) {
            err = cudaFuncSetAttribute(
                tail_banded_antidiag_kernel,
                cudaFuncAttributeMaxDynamicSharedMemorySize,
                static_cast<int>(shmem_bytes)
            );
            if (err != cudaSuccess) return static_cast<int>(err);
            pool.configured_tail_shmem = shmem_bytes;
        }

        tail_banded_antidiag_kernel<<<blocks, threads, shmem_bytes, pool.stream>>>(
            pool.d_q, pool.d_t, pool.d_ttasks, n_tasks, shmem_w_half, row_ring_size,
            pool.d_bt, max_bt_stride, pool.d_tres, pool.d_cig
        );
        err = cudaGetLastError();
        if (err != cudaSuccess) return static_cast<int>(err);
    }

    if ((err = cudaMemcpyAsync(pool.p_tres, pool.d_tres, sizeof(TailResult) * n_tasks, cudaMemcpyDeviceToHost, pool.stream)) != cudaSuccess)
        return static_cast<int>(err);
    if (cigar_total_u32 && (err = cudaMemcpyAsync(pool.p_cig, pool.d_cig, sizeof(uint32_t) * cigar_total_u32, cudaMemcpyDeviceToHost, pool.stream)) != cudaSuccess)
        return static_cast<int>(err);

    if ((err = cudaStreamSynchronize(pool.stream)) != cudaSuccess) {
        return static_cast<int>(err);
    }

    std::memcpy(h_results, pool.p_tres, sizeof(TailResult) * n_tasks);
    if (cigar_total_u32) {
        std::memcpy(h_cigar_buf, pool.p_cig, sizeof(uint32_t) * cigar_total_u32);
    }
    return 0;
}

#endif // !TAGALIGN_CPU_ONLY

// =============================================================================
// CPU Anti-Diagonal Verifier (exact mirror of parity-compressed GPU kernel)
// =============================================================================
#if defined(TAGALIGN_CPU_ONLY) && !defined(TAGALIGN_CUDA_LIB)
static void cpu_antidiag_verify(
    const uint8_t* q, uint32_t m, const uint8_t* t, uint32_t n,
    const GotohParams& p, GotohResult* res, uint32_t* out_cigar, uint32_t cap
) {
    if (m == 0 && n == 0) {
        *res = {0, 0, 0, 0};
        return;
    }
    int32_t delta = static_cast<int32_t>(n) - static_cast<int32_t>(m);
    int32_t pad = std::min(static_cast<int32_t>(std::max(m, n) / 20 + 16), p.max_pad);
    int32_t shift_lo = std::min(delta, 0) - pad;
    int32_t shift_hi = std::max(delta, 0) + pad;
    int32_t band_w = shift_hi - shift_lo + 1;
    int32_t k_cap = (band_w + 1) >> 1;

    std::vector<int32_t> H[3], E1[2], E2[2], F1[2], F2[2];
    for (int k = 0; k < 3; ++k) H[k].assign(k_cap, DP_INF);
    for (int k = 0; k < 2; ++k) {
        E1[k].assign(k_cap, DP_INF); E2[k].assign(k_cap, DP_INF);
        F1[k].assign(k_cap, DP_INF); F2[k].assign(k_cap, DP_INF);
    }
    std::vector<uint8_t> bt(static_cast<size_t>(m + 1) * band_w, 0);
    H[0][(-shift_lo) >> 1] = 0;

    int32_t max_d = static_cast<int32_t>(m + n);
    for (int32_t d = 1; d <= max_d; ++d) {
        auto& curH = H[d % 3]; const auto& p1H = H[(d + 2) % 3]; const auto& p2H = H[(d + 1) % 3];
        auto& curE1 = E1[d & 1]; const auto& p1E1 = E1[(d - 1) & 1];
        auto& curE2 = E2[d & 1]; const auto& p1E2 = E2[(d - 1) & 1];
        auto& curF1 = F1[d & 1]; const auto& p1F1 = F1[(d - 1) & 1];
        auto& curF2 = F2[d & 1]; const auto& p1F2 = F2[(d - 1) & 1];
        int32_t parity = (d + shift_lo) & 1;
        int32_t n_k = (band_w - parity + 1) >> 1;

        for (int32_t k = 0; k < n_k; ++k) {
            int32_t b = (k << 1) + parity;
            int32_t j = (d + b + shift_lo) >> 1;
            int32_t i = d - j;
            if (i < 0 || i > static_cast<int32_t>(m) || j < 0 || j > static_cast<int32_t>(n)) {
                curH[k] = curE1[k] = curE2[k] = curF1[k] = curF2[k] = DP_INF;
                continue;
            }
            if (i == 0) {
                int32_t e1 = p.goe1 + (j - 1) * p.ge1;
                int32_t e2 = p.goe2 + (j - 1) * p.ge2;
                curH[k] = (e1 <= e2) ? e1 : e2;
                curE1[k] = e1; curE2[k] = e2; curF1[k] = curF2[k] = DP_INF;
                bt[b] = ((e1 <= e2) ? 1 : 3) | ((j > 1) ? (8 | 32) : 0);
                continue;
            }
            int32_t f1 = DP_INF, f2 = DP_INF; uint8_t btf1 = 0, btf2 = 0;
            if (b + 1 < band_w) {
                int32_t k_up = k + parity;
                int32_t o1 = p1H[k_up] + p.goe1, x1 = p1F1[k_up] + p.ge1;
                if (x1 <= o1) { f1 = x1; btf1 = 16; } else { f1 = o1; }
                int32_t o2 = p1H[k_up] + p.goe2, x2 = p1F2[k_up] + p.ge2;
                if (x2 <= o2) { f2 = x2; btf2 = 64; } else { f2 = o2; }
            }
            int32_t e1 = DP_INF, e2 = DP_INF; uint8_t bte1 = 0, bte2 = 0;
            if (j > 0 && b > 0) {
                int32_t k_left = k - (1 - parity);
                int32_t o1 = p1H[k_left] + p.goe1, x1 = p1E1[k_left] + p.ge1;
                if (x1 <= o1) { e1 = x1; bte1 = 8; } else { e1 = o1; }
                int32_t o2 = p1H[k_left] + p.goe2, x2 = p1E2[k_left] + p.ge2;
                if (x2 <= o2) { e2 = x2; bte2 = 32; } else { e2 = o2; }
            }
            int32_t sub = (j > 0) ? (p2H[k] + ((q[i - 1] == t[j - 1]) ? 0 : p.x_cost)) : DP_INF;
            int32_t h = sub; uint8_t bh = 0;
            if (e1 < h) { h = e1; bh = 1; }
            if (f1 < h) { h = f1; bh = 2; }
            if (e2 < h) { h = e2; bh = 3; }
            if (f2 < h) { h = f2; bh = 4; }
            curH[k] = h; curE1[k] = e1; curE2[k] = e2; curF1[k] = f1; curF2[k] = f2;
            bt[static_cast<size_t>(i) * band_w + b] = bh | bte1 | btf1 | bte2 | btf2;
        }
    }

    int32_t i = static_cast<int32_t>(m), j = static_cast<int32_t>(n);
    uint8_t state = 0; uint32_t edits = 0, matches = 0, n_ops = 0;
    while (i > 0 || j > 0) {
        uint8_t code = bt[static_cast<size_t>(i) * band_w + (j - i - shift_lo)];
        if (state == 0) state = code & 7;
        uint32_t op = 7;
        if (state == 0) { bool eq = (q[i-1] == t[j-1]); op = eq ? 7 : 8; if (eq) ++matches; else ++edits; --i; --j; }
        else if (state == 1) { op = 2; ++edits; --j; if ((code & 8) == 0) state = 0; }
        else if (state == 2) { op = 1; ++edits; --i; if ((code & 16) == 0) state = 0; }
        else if (state == 3) { op = 2; ++edits; --j; if ((code & 32) == 0) state = 0; }
        else { op = 1; ++edits; --i; if ((code & 64) == 0) state = 0; }
        if (n_ops > 0 && n_ops <= cap && (out_cigar[n_ops - 1] & 0xFu) == op) out_cigar[n_ops - 1] += (1u << 4);
        else { if (n_ops < cap) out_cigar[n_ops] = pack_cigar(op, 1); ++n_ops; }
    }
    if (n_ops <= cap) std::reverse(out_cigar, out_cigar + n_ops);
    *res = {H[max_d % 3][(delta - shift_lo) >> 1], n_ops, edits, matches};
}
#endif // TAGALIGN_CPU_ONLY && !TAGALIGN_CUDA_LIB

#ifndef TAGALIGN_CUDA_LIB

// =============================================================================
// Built-in Parity & Throughput Test Harness (1,024 diverse HiFi + ONT + SV tasks)
// =============================================================================
int main(int argc, char** argv) {
    const uint32_t n_tasks = (argc > 1) ? static_cast<uint32_t>(std::atoi(argv[1])) : 1024;
    const GotohParams hifi = {10, 17, 5, 55, 3, 64}; // Exact TagAlign HiFi preset
    const char bases[4] = {'A', 'C', 'G', 'T'};

    std::vector<uint8_t> q_buf, t_buf;
    std::vector<GotohTask> tasks(n_tasks);
    uint32_t cigar_cursor = 0;
    uint64_t rng = 0x9E3779B97F4A7C15ULL;
    auto next_rng = [&]() -> uint64_t {
        rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
        return rng * 2685821657736338717ULL;
    };

    uint64_t total_cells = 0;
    uint64_t max_bt_stride = 0;
    for (uint32_t k = 0; k < n_tasks; ++k) {
        uint32_t t_len = 250 + static_cast<uint32_t>(next_rng() % 500);
        std::vector<uint8_t> tv(t_len);
        for (uint32_t i = 0; i < t_len; ++i) tv[i] = bases[next_rng() & 3];

        // Mutate tv -> qv with SNPs, micro-indels, and occasional 40-120 bp SV bubbles!
        std::vector<uint8_t> qv;
        qv.reserve(t_len + 128);
        bool inject_sv = (k % 8 == 0);
        uint32_t sv_pos = t_len / 2;
        for (uint32_t i = 0; i < t_len; ++i) {
            if (inject_sv && i == sv_pos) {
                if ((k & 8) == 0) {
                    // 60 bp insertion
                    for (int s = 0; s < 60; ++s) qv.push_back(bases[next_rng() & 3]);
                } else {
                    // 55 bp deletion
                    i += 55;
                    if (i >= t_len) break;
                }
            }
            uint64_t r = next_rng() % 200;
            if (r < 3) qv.push_back(bases[(next_rng()) & 3]); // SNP
            else if (r == 3) { qv.push_back(tv[i]); qv.push_back(bases[next_rng() & 3]); } // 1bp ins
            else if (r == 4) continue; // 1bp del
            else qv.push_back(tv[i]);
        }

        tasks[k] = {
            static_cast<uint32_t>(q_buf.size()),
            static_cast<uint32_t>(t_buf.size()),
            static_cast<uint32_t>(qv.size()),
            static_cast<uint32_t>(tv.size()),
            cigar_cursor,
            1024u
        };
        cigar_cursor += 1024u;
        q_buf.insert(q_buf.end(), qv.begin(), qv.end());
        t_buf.insert(t_buf.end(), tv.begin(), tv.end());

        int32_t delta = std::abs(static_cast<int32_t>(tv.size()) - static_cast<int32_t>(qv.size()));
        int32_t pad = std::min(static_cast<int32_t>(std::max(qv.size(), tv.size()) / 20 + 16), hifi.max_pad);
        uint64_t bw = static_cast<uint64_t>(delta + 2 * pad + 1);
        uint64_t stride = (qv.size() + 1) * bw;
        max_bt_stride = std::max(max_bt_stride, stride);
        total_cells += stride;
    }

    // 1. CPU reference pass
    std::vector<GotohResult> ref_res(n_tasks);
    std::vector<uint32_t> ref_cig(cigar_cursor, 0);
    auto t0 = std::chrono::steady_clock::now();
    for (uint32_t k = 0; k < n_tasks; ++k) {
        cpu_gotoh2_reference(
            q_buf.data() + tasks[k].q_off, tasks[k].q_len,
            t_buf.data() + tasks[k].t_off, tasks[k].t_len,
            hifi, &ref_res[k], ref_cig.data() + tasks[k].cigar_off, tasks[k].cigar_cap
        );
    }
    double cpu_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

    // 2. Anti-diagonal GPU (or CPU anti-diagonal verifier) pass
    std::vector<GotohResult> test_res(n_tasks);
    std::vector<uint32_t> test_cig(cigar_cursor, 0);
#ifndef TAGALIGN_CPU_ONLY
    // Warm up CUDA context so steady-state batch latency excludes ~150ms driver init
    (void)tagalign_gpu_gotoh2_batch(
        q_buf.data(), q_buf.size(), t_buf.data(), t_buf.size(),
        tasks.data(), std::min<uint32_t>(n_tasks, 64), hifi, max_bt_stride,
        test_res.data(), test_cig.data(), cigar_cursor
    );
#endif
    auto t1 = std::chrono::steady_clock::now();
#ifdef TAGALIGN_CPU_ONLY
    const char* mode = "CPU-AntiDiag-Verifier";
    for (uint32_t k = 0; k < n_tasks; ++k) {
        cpu_antidiag_verify(
            q_buf.data() + tasks[k].q_off, tasks[k].q_len,
            t_buf.data() + tasks[k].t_off, tasks[k].t_len,
            hifi, &test_res[k], test_cig.data() + tasks[k].cigar_off, tasks[k].cigar_cap
        );
    }
#else
    const char* mode = "CUDA-Warp-AntiDiag";
    int rc = tagalign_gpu_gotoh2_batch(
        q_buf.data(), q_buf.size(), t_buf.data(), t_buf.size(),
        tasks.data(), n_tasks, hifi, max_bt_stride,
        test_res.data(), test_cig.data(), cigar_cursor
    );
    if (rc != 0) {
        std::fprintf(stderr, "FATAL: CUDA kernel returned error %d\n", rc);
        return 1;
    }
#endif
    double test_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t1).count();

    // 3. Bit-exact parity verification (score, edits, matches, and every CIGAR op!)
    uint32_t mismatches = 0;
    for (uint32_t k = 0; k < n_tasks; ++k) {
        bool ok = (ref_res[k].final_cost == test_res[k].final_cost) &&
                  (ref_res[k].edits == test_res[k].edits) &&
                  (ref_res[k].matches == test_res[k].matches) &&
                  (ref_res[k].cigar_len == test_res[k].cigar_len);
        if (ok) {
            for (uint32_t c = 0; c < ref_res[k].cigar_len; ++c) {
                if (ref_cig[tasks[k].cigar_off + c] != test_cig[tasks[k].cigar_off + c]) {
                    ok = false;
                    break;
                }
            }
        }
        if (!ok) {
            if (mismatches < 5) {
                std::fprintf(stderr, "MISMATCH task %u: ref(cost=%d ed=%u cig=%u) vs test(cost=%d ed=%u cig=%u)\n",
                             k, ref_res[k].final_cost, ref_res[k].edits, ref_res[k].cigar_len,
                             test_res[k].final_cost, test_res[k].edits, test_res[k].cigar_len);
            }
            ++mismatches;
        }
    }

    double gcups = (static_cast<double>(total_cells) / 1e9) / (test_ms / 1e3);
    std::printf(
        "[Wave 4 %s] %u tasks | %llu DP cells | parity=%u/%u (mismatches=%u) | cpu=%.1fms | test=%.1fms | %.2f GCUPS\n",
        mode, n_tasks, static_cast<unsigned long long>(total_cells),
        n_tasks - mismatches, n_tasks, mismatches, cpu_ms, test_ms, gcups
    );
    if (mismatches != 0) return 1;

    // 4. Bit-exact Z-Drop Tail Extension Parity Suite (pad=24/48/160/256, Z-drop noise, wall hits!)
    auto cpu_tail_ref = [](const uint8_t* q, int32_t m, const uint8_t* t, int32_t n,
                           int32_t z_drop, int32_t pad_req, TailResult* res, uint32_t* out, uint32_t cap) {
        if (m <= 0 || n <= 0) { *res = {0, 0, 0, 0, 0, 0}; return; }
        int32_t pad = pad_req;
        int32_t band_w = 2 * pad + 1;
        if (static_cast<uint64_t>(m + 1) * static_cast<uint64_t>(band_w) > MAX_DP_CELLS_LIMIT) {
            int32_t max_bw = static_cast<int32_t>(MAX_DP_CELLS_LIMIT / static_cast<uint64_t>(m + 1));
            if (max_bw < 33) { *res = {0, 0, 0, 0, 0, 0}; return; }
            pad = (max_bw - 1) / 2;
            band_w = 2 * pad + 1;
        }
        int32_t shift_lo = -pad, shift_hi = pad;
        std::vector<int32_t> prev_h(n + 1, DP_INF), prev_f(n + 1, DP_INF), cur_h(n + 1, DP_INF), cur_f(n + 1, DP_INF);
        std::vector<uint8_t> bt(static_cast<size_t>(m + 1) * band_w, 0);
        int32_t hi0 = std::min(shift_hi, n);
        prev_h[0] = 0; prev_f[0] = DP_INF; bt[static_cast<size_t>(-shift_lo)] = 0;
        for (int32_t j = 1; j <= hi0; ++j) {
            prev_h[j] = TAIL_GOE + (j - 1) * TAIL_GAP_EXT;
            prev_f[j] = DP_INF;
            bt[static_cast<size_t>(j - shift_lo)] = static_cast<uint8_t>(1u | ((j > 1) ? 4u : 0u));
        }
        if (hi0 + 1 <= n) { prev_h[hi0 + 1] = DP_INF; prev_f[hi0 + 1] = DP_INF; }
        int32_t best_s = 0, best_i = 0, best_j = 0, best_end_s = INT32_MIN, best_end_j = 0;
        for (int32_t i = 1; i <= m; ++i) {
            int32_t col_base = i + shift_lo;
            if (col_base > n) break;
            int32_t lo_i = std::max(0, col_base);
            int32_t hi_i = std::min(n, i + shift_hi);
            int32_t e_val = DP_INF, row_max_s = INT32_MIN;
            for (int32_t j = lo_i; j <= hi_i; ++j) {
                int32_t open_f = prev_h[j] + TAIL_GOE, ext_f = prev_f[j] + TAIL_GAP_EXT;
                int32_t f_val = (ext_f <= open_f) ? ext_f : open_f;
                uint8_t bt_f = (ext_f <= open_f) ? 8u : 0u;
                uint8_t bt_e = 0u;
                if (j > lo_i) {
                    int32_t open_e = cur_h[j - 1] + TAIL_GOE, ext_e = e_val + TAIL_GAP_EXT;
                    if (ext_e <= open_e) { e_val = ext_e; bt_e = 4u; } else { e_val = open_e; }
                } else { e_val = DP_INF; }
                int32_t sub = (j > 0) ? (prev_h[j - 1] + ((q[i - 1] == t[j - 1]) ? 0 : TAIL_X_COST)) : DP_INF;
                int32_t h_val; uint8_t bh;
                if (sub <= e_val && sub <= f_val) { h_val = sub; bh = 0u; }
                else if (e_val <= f_val)          { h_val = e_val; bh = 1u; }
                else                              { h_val = f_val; bh = 2u; }
                cur_h[j] = h_val; cur_f[j] = f_val;
                bt[static_cast<size_t>(i) * band_w + static_cast<size_t>(j - col_base)] = bh | bt_e | bt_f;
                if (h_val < DP_INF / 2) {
                    int32_t s = i + j - h_val;
                    if (s > row_max_s) row_max_s = s;
                    if (s > best_s) { best_s = s; best_i = i; best_j = j; }
                    if (i == m && s > best_end_s) { best_end_s = s; best_end_j = j; }
                }
            }
            if (hi_i + 1 <= n) { cur_h[hi_i + 1] = DP_INF; cur_f[hi_i + 1] = DP_INF; }
            std::swap(prev_h, cur_h); std::swap(prev_f, cur_f);
            if (i > 16 && static_cast<int64_t>(row_max_s) + z_drop < best_s) break;
        }
        int32_t end_i = 0, end_j = 0;
        if (best_end_s > 0 && static_cast<int64_t>(best_end_s) + 24 >= best_s) { end_i = m; end_j = best_end_j; }
        else if (best_s >= 16 && best_i > 0 && best_j > 0) { end_i = best_i; end_j = best_j; }
        else { *res = {0, 0, 0, 0, 0, 0}; return; }
        uint32_t hit_wall = ((std::abs(end_j - end_i) + 4) >= pad) ? 1u : 0u;
        int32_t i = end_i, j = end_j; uint8_t st = 0; uint32_t ed = 0, ma = 0, n_ops = 0;
        while (i > 0 || j > 0) {
            uint8_t code = bt[static_cast<size_t>(i) * band_w + static_cast<size_t>(j - i - shift_lo)];
            if (st == 0) st = code & 3u;
            uint32_t op = 7u;
            if (st == 0) { bool eq = (q[i-1] == t[j-1]); op = eq ? 7u : 8u; if (eq) ++ma; else ++ed; --i; --j; }
            else if (st == 1) { op = 2u; ++ed; --j; if ((code & 4u) == 0) st = 0; }
            else { op = 1u; ++ed; --i; if ((code & 8u) == 0) st = 0; }
            if (n_ops > 0 && n_ops <= cap && (out[n_ops - 1] & 0xFu) == op) out[n_ops - 1] += (1u << 4);
            else { if (n_ops < cap) out[n_ops] = pack_cigar(op, 1); ++n_ops; }
        }
        uint32_t flags = hit_wall;
        if (n_ops <= cap) std::reverse(out, out + n_ops); else flags |= 2u;
        *res = {static_cast<uint32_t>(end_i), static_cast<uint32_t>(end_j), n_ops, ed, ma, flags};
    };

#ifdef TAGALIGN_CPU_ONLY
    auto cpu_tail_antidiag = [](const uint8_t* q, int32_t m, const uint8_t* t, int32_t n,
                                int32_t z_drop, int32_t pad_req, TailResult* res, uint32_t* out, uint32_t cap) {
        if (m <= 0 || n <= 0) { *res = {0, 0, 0, 0, 0, 0}; return; }
        int32_t pad = pad_req;
        int32_t band_w = 2 * pad + 1;
        if (static_cast<uint64_t>(m + 1) * static_cast<uint64_t>(band_w) > MAX_DP_CELLS_LIMIT) {
            int32_t max_bw = static_cast<int32_t>(MAX_DP_CELLS_LIMIT / static_cast<uint64_t>(m + 1));
            if (max_bw < 33) { *res = {0, 0, 0, 0, 0, 0}; return; }
            pad = (max_bw - 1) / 2;
            band_w = 2 * pad + 1;
        }
        int32_t shift_lo = -pad, k_cap = (band_w + 1) >> 1;
        int32_t R = 32; while (R < pad + 4) R <<= 1;
        int32_t row_mask = R - 1;
        std::vector<int32_t> H[3], E[2], F[2];
        for (int k = 0; k < 3; ++k) H[k].assign(k_cap, DP_INF);
        for (int k = 0; k < 2; ++k) { E[k].assign(k_cap, DP_INF); F[k].assign(k_cap, DP_INF); }
        std::vector<int32_t> row_max_s(R, INT32_MIN), row_best_j(R, 0);
        std::vector<uint8_t> bt(static_cast<size_t>(m + 1) * band_w, 0);
        H[0][(-shift_lo) >> 1] = 0;
        int32_t best_s = 0, best_i = 0, best_j = 0, best_end_s = INT32_MIN, best_end_j = 0;
        int32_t next_row = 1, max_row = std::min(m, n + pad);
        int32_t max_d = max_row + std::min(n, max_row + pad);
        bool stop = false;
        for (int32_t d = 1; d <= max_d && !stop; ++d) {
            auto& curH = H[d % 3]; const auto& p1H = H[(d + 2) % 3]; const auto& p2H = H[(d + 1) % 3];
            auto& curE = E[d & 1]; const auto& p1E = E[(d - 1) & 1];
            auto& curF = F[d & 1]; const auto& p1F = F[(d - 1) & 1];
            int32_t parity = (d + shift_lo) & 1, n_k = (band_w - parity + 1) >> 1;
            for (int32_t k = 0; k < n_k; ++k) {
                int32_t b = (k << 1) + parity, j = (d + b + shift_lo) >> 1, i = d - j;
                if (i < 0 || i > m || j < 0 || j > n) { curH[k] = curE[k] = curF[k] = DP_INF; continue; }
                if (i == 0) {
                    curH[k] = TAIL_GOE + (j - 1) * TAIL_GAP_EXT; curE[k] = curF[k] = DP_INF;
                    bt[b] = static_cast<uint8_t>(1u | ((j > 1) ? 4u : 0u));
                    continue;
                }
                int32_t f_val = DP_INF; uint8_t bt_f = 0;
                if (b + 1 < band_w) {
                    int32_t ku = k + parity;
                    int32_t of = p1H[ku] + TAIL_GOE, xf = p1F[ku] + TAIL_GAP_EXT;
                    if (xf <= of) { f_val = xf; bt_f = 8u; } else { f_val = of; }
                }
                int32_t lo_i = std::max(0, i - pad);
                int32_t e_val = DP_INF; uint8_t bt_e = 0;
                if (j > lo_i && b > 0) {
                    int32_t kl = k - (1 - parity);
                    int32_t oe = p1H[kl] + TAIL_GOE, xe = p1E[kl] + TAIL_GAP_EXT;
                    if (xe <= oe) { e_val = xe; bt_e = 4u; } else { e_val = oe; }
                }
                int32_t sub = (j > 0) ? (p2H[k] + ((q[i - 1] == t[j - 1]) ? 0 : TAIL_X_COST)) : DP_INF;
                int32_t h_val; uint8_t bh;
                if (sub <= e_val && sub <= f_val) { h_val = sub; bh = 0u; }
                else if (e_val <= f_val)          { h_val = e_val; bh = 1u; }
                else                              { h_val = f_val; bh = 2u; }
                curH[k] = h_val; curE[k] = e_val; curF[k] = f_val;
                bt[static_cast<size_t>(i) * band_w + static_cast<size_t>(b)] = bh | bt_e | bt_f;
                int32_t slot = i & row_mask;
                if (j == lo_i) { row_max_s[slot] = INT32_MIN; row_best_j[slot] = 0; }
                if (h_val < DP_INF / 2) {
                    int32_t s = i + j - h_val;
                    if (s > row_max_s[slot]) { row_max_s[slot] = s; row_best_j[slot] = j; }
                }
            }
            while (next_row <= max_row) {
                int32_t hi_r = std::min(n, next_row + pad);
                if (next_row + hi_r > d) break;
                int32_t slot = next_row & row_mask;
                int32_t rms = row_max_s[slot], rbj = row_best_j[slot];
                if (rms > best_s) { best_s = rms; best_i = next_row; best_j = rbj; }
                if (next_row == m && rms > best_end_s) { best_end_s = rms; best_end_j = rbj; }
                if (next_row > 16 && static_cast<int64_t>(rms) + z_drop < best_s) { stop = true; break; }
                ++next_row;
            }
        }
        int32_t end_i = 0, end_j = 0;
        if (best_end_s > 0 && static_cast<int64_t>(best_end_s) + 24 >= best_s) { end_i = m; end_j = best_end_j; }
        else if (best_s >= 16 && best_i > 0 && best_j > 0) { end_i = best_i; end_j = best_j; }
        else { *res = {0, 0, 0, 0, 0, 0}; return; }
        uint32_t hit_wall = ((std::abs(end_j - end_i) + 4) >= pad) ? 1u : 0u;
        int32_t i = end_i, j = end_j; uint8_t st = 0; uint32_t ed = 0, ma = 0, n_ops = 0;
        while (i > 0 || j > 0) {
            uint8_t code = bt[static_cast<size_t>(i) * band_w + static_cast<size_t>(j - i - shift_lo)];
            if (st == 0) st = code & 3u;
            uint32_t op = 7u;
            if (st == 0) { bool eq = (q[i-1] == t[j-1]); op = eq ? 7u : 8u; if (eq) ++ma; else ++ed; --i; --j; }
            else if (st == 1) { op = 2u; ++ed; --j; if ((code & 4u) == 0) st = 0; }
            else { op = 1u; ++ed; --i; if ((code & 8u) == 0) st = 0; }
            if (n_ops > 0 && n_ops <= cap && (out[n_ops - 1] & 0xFu) == op) out[n_ops - 1] += (1u << 4);
            else { if (n_ops < cap) out[n_ops] = pack_cigar(op, 1); ++n_ops; }
        }
        uint32_t flags = hit_wall;
        if (n_ops <= cap) std::reverse(out, out + n_ops); else flags |= 2u;
        *res = {static_cast<uint32_t>(end_i), static_cast<uint32_t>(end_j), n_ops, ed, ma, flags};
    };
#endif

    const uint32_t n_tails = std::min<uint32_t>(n_tasks, 1024u);
    std::vector<uint8_t> tq_buf, tt_buf;
    std::vector<TailTask> ttasks(n_tails);
    uint32_t tcig_cur = 0;
    uint64_t tmax_bt = 0;
    const int32_t test_pads[4] = {24, 48, 160, 256};
    for (uint32_t k = 0; k < n_tails; ++k) {
        uint32_t qlen = 20 + static_cast<uint32_t>(next_rng() % 900);
        uint32_t tlen = qlen + static_cast<uint32_t>(next_rng() % 180);
        if (k % 11 == 0) tlen = std::max<uint32_t>(10, qlen / 2); // shorter target edge case
        std::vector<uint8_t> tv(tlen), qv;
        for (uint32_t i = 0; i < tlen; ++i) tv[i] = bases[next_rng() & 3];
        uint32_t diverge_at = (k % 5 == 0) ? (qlen / 3) : (k % 9 == 0 ? 0u : qlen);
        qv.reserve(qlen + 64);
        for (uint32_t i = 0; i < qlen; ++i) {
            if (i >= diverge_at) {
                qv.push_back(bases[next_rng() & 3]); // force Z-drop or total rejection
            } else {
                if (k % 7 == 0 && i == qlen / 4) {
                    for (int s = 0; s < 35; ++s) qv.push_back(bases[next_rng() & 3]); // wall-hit indel
                }
                uint32_t ti = std::min(i, tlen - 1);
                uint64_t r = next_rng() % 60;
                if (r < 2) qv.push_back(bases[next_rng() & 3]);
                else if (r == 2) { qv.push_back(tv[ti]); qv.push_back(bases[next_rng() & 3]); }
                else if (r == 3) continue;
                else qv.push_back(tv[ti]);
            }
        }
        int32_t pad = test_pads[k & 3];
        int32_t zdrop = (k & 4) ? 200 : 300;
        ttasks[k] = {
            static_cast<uint32_t>(tq_buf.size()), static_cast<uint32_t>(tt_buf.size()),
            static_cast<uint32_t>(qv.size()), static_cast<uint32_t>(tv.size()),
            tcig_cur, 1024u, zdrop, pad
        };
        tcig_cur += 1024u;
        tq_buf.insert(tq_buf.end(), qv.begin(), qv.end());
        tt_buf.insert(tt_buf.end(), tv.begin(), tv.end());
        uint64_t bw = static_cast<uint64_t>(2 * pad + 1);
        tmax_bt = std::max(tmax_bt, (qv.size() + 1) * bw);
    }
    std::vector<TailResult> tref(n_tails), ttest(n_tails);
    std::vector<uint32_t> tref_cig(tcig_cur, 0), ttest_cig(tcig_cur, 0);
    for (uint32_t k = 0; k < n_tails; ++k) {
        cpu_tail_ref(tq_buf.data() + ttasks[k].q_off, ttasks[k].q_len,
                     tt_buf.data() + ttasks[k].t_off, ttasks[k].t_len,
                     ttasks[k].z_drop, ttasks[k].pad, &tref[k],
                     tref_cig.data() + ttasks[k].cigar_off, ttasks[k].cigar_cap);
    }
#ifdef TAGALIGN_CPU_ONLY
    for (uint32_t k = 0; k < n_tails; ++k) {
        cpu_tail_antidiag(tq_buf.data() + ttasks[k].q_off, ttasks[k].q_len,
                          tt_buf.data() + ttasks[k].t_off, ttasks[k].t_len,
                          ttasks[k].z_drop, ttasks[k].pad, &ttest[k],
                          ttest_cig.data() + ttasks[k].cigar_off, ttasks[k].cigar_cap);
    }
#else
    int trc = tagalign_gpu_tail_batch(
        tq_buf.data(), tq_buf.size(), tt_buf.data(), tt_buf.size(),
        ttasks.data(), n_tails, tmax_bt, ttest.data(), ttest_cig.data(), tcig_cur
    );
    if (trc != 0) {
        std::fprintf(stderr, "FATAL: CUDA tail kernel returned error %d\n", trc);
        return 1;
    }
#endif
    uint32_t tmism = 0;
    for (uint32_t k = 0; k < n_tails; ++k) {
        bool ok = (tref[k].q_used == ttest[k].q_used) && (tref[k].t_used == ttest[k].t_used) &&
                  (tref[k].edits == ttest[k].edits) && (tref[k].matches == ttest[k].matches) &&
                  (tref[k].cigar_len == ttest[k].cigar_len) && (tref[k].flags == ttest[k].flags);
        if (ok && (tref[k].flags & 2u) == 0) {
            for (uint32_t c = 0; c < tref[k].cigar_len; ++c) {
                if (tref_cig[ttasks[k].cigar_off + c] != ttest_cig[ttasks[k].cigar_off + c]) { ok = false; break; }
            }
        }
        if (!ok) {
            if (tmism < 5) {
                std::fprintf(stderr, "TAIL MISMATCH %u (pad=%d z=%d m=%u n=%u): ref(q=%u t=%u ed=%u ma=%u cig=%u fl=%u) vs test(q=%u t=%u ed=%u ma=%u cig=%u fl=%u)\n",
                             k, ttasks[k].pad, ttasks[k].z_drop, ttasks[k].q_len, ttasks[k].t_len,
                             tref[k].q_used, tref[k].t_used, tref[k].edits, tref[k].matches, tref[k].cigar_len, tref[k].flags,
                             ttest[k].q_used, ttest[k].t_used, ttest[k].edits, ttest[k].matches, ttest[k].cigar_len, ttest[k].flags);
            }
            ++tmism;
        }
    }
    std::printf("[Wave 4 Tail %s] %u tasks | parity=%u/%u (mismatches=%u)\n", mode, n_tails, n_tails - tmism, n_tails, tmism);
    return (tmism == 0) ? 0 : 1;
}
#endif // !TAGALIGN_CUDA_LIB
