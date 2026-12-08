// Native Zero-Python CANN ACL / aclnn NPU Barcode Matching Kernel.
//
// Architecture:
//  1. INT8 Cube MatMul (aclnnQuantMatmulV4 + aclnnTransQuantParam UINT64 scale)
//     with automatic FP16 aclnnMm fallback + single-pass aclnnMaxDim reduction.
//  2. Lock-free 4-thread SpinPool with SIMD LUT unpacking and host post-processing.
//  3. Pre-compiled repeatable executors (aclSetAclOpExecutorRepeatable) to avoid
//     per-batch tensor/workspace allocation on the hot path.
//  4. Adaptive 2-stream asynchronous double-buffering with pinned DMA.
//  5. O(1) precomputed close-neighbor tie-check (Hamming dist <= 2*r) for exactness.

#include <acl/acl.h>
#include <aclnn/acl_meta.h>
#include <aclnnop/aclnn_max_dim.h>
#include <aclnnop/aclnn_mm.h>
#include <aclnnop/aclnn_quant_matmul_v4.h>
#include <aclnnop/aclnn_trans_quant_param.h>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <thread>
#include <unordered_map>
#include <vector>

#if defined(__ARM_NEON) || defined(__aarch64__)
#include <arm_neon.h>
#endif

namespace {

constexpr size_t kMaxPipeBatch = 32768;

inline size_t pad16(size_t v) { return (v + 15) & ~size_t(15); }

// Ultra-low-latency lock-free spin-pool (eliminates libgomp futex sleep jitter!)
class SpinPool {
public:
    explicit SpinPool(int n_threads = 4) : n_threads_(std::max(1, n_threads)) {
        for (int t = 1; t < n_threads_; ++t) {
            workers_.emplace_back([this, t]() { worker_loop(t); });
        }
    }
    ~SpinPool() {
        stop_.store(true, std::memory_order_release);
        gen_.fetch_add(1, std::memory_order_acq_rel);
        for (auto& w : workers_) if (w.joinable()) w.join();
    }
    template <typename Fn>
    void parallel_for(size_t total, Fn&& fn) {
        if (n_threads_ <= 1 || total < 2048) {
            fn(0, total);
            return;
        }
        task_fn_ = [&](int tid) {
            size_t chunk = (total + n_threads_ - 1) / n_threads_;
            size_t s = static_cast<size_t>(tid) * chunk;
            if (s < total) fn(s, std::min(total, s + chunk));
        };
        done_.store(0, std::memory_order_relaxed);
        gen_.fetch_add(1, std::memory_order_release);
        task_fn_(0);
        while (done_.load(std::memory_order_acquire) < n_threads_ - 1) {
#if defined(__aarch64__)
            asm volatile("yield" ::: "memory");
#endif
        }
    }
private:
    void worker_loop(int tid) {
        uint64_t my_gen = 0;
        while (true) {
            uint64_t g;
            int spin = 0;
            while ((g = gen_.load(std::memory_order_acquire)) == my_gen) {
                if (++spin < 200000) {
#if defined(__aarch64__)
                    asm volatile("yield" ::: "memory");
#endif
                } else {
                    std::this_thread::sleep_for(std::chrono::microseconds(50));
                }
            }
            if (stop_.load(std::memory_order_acquire)) return;
            my_gen = g;
            task_fn_(tid);
            done_.fetch_add(1, std::memory_order_release);
        }
    }
    int n_threads_;
    std::vector<std::thread> workers_;
    std::function<void(int)> task_fn_;
    std::atomic<uint64_t> gen_{0};
    std::atomic<int> done_{0};
    std::atomic<bool> stop_{false};
};

static SpinPool& get_pool() {
    static SpinPool pool(4);
    return pool;
}

struct alignas(16) LutRowI8 { int8_t i8[16]; };
struct alignas(16) LutRowF16 { uint16_t f16[16]; };

static LutRowI8 g_lut_i8[256];
static LutRowF16 g_lut_f16[256];
static bool g_lut_init = false;

void init_lut() {
    if (g_lut_init) return;
    constexpr uint16_t kOneFp16 = 0x3C00;
    for (int bv = 0; bv < 256; ++bv) {
        std::memset(g_lut_i8[bv].i8, 0, sizeof(g_lut_i8[bv].i8));
        std::memset(g_lut_f16[bv].f16, 0, sizeof(g_lut_f16[bv].f16));
        for (int b = 0; b < 4; ++b) {
            int base = (bv >> (2 * b)) & 3;
            g_lut_i8[bv].i8[4 * b + base] = 1;
            g_lut_f16[bv].f16[4 * b + base] = kOneFp16;
        }
    }
    g_lut_init = true;
}

inline void unpack_range_i8(const uint64_t* __restrict__ keys, size_t s, size_t e, size_t width, size_t k_pad, int8_t* __restrict__ dst) {
    const size_t full_bytes = width / 4;
    const size_t rem_bases = width % 4;
    if (full_bytes == 4 && rem_bases == 0 && k_pad == 64) {
        // Ultra-hot W=16 fast path: 4x 128-bit NEON stores per read!
        for (size_t i = s; i < e; ++i) {
            uint64_t key = keys[i];
            int8_t* row = dst + i * 64;
#if defined(__ARM_NEON) || defined(__aarch64__)
            vst1q_s8(row + 0,  vld1q_s8(g_lut_i8[(key)       & 0xFFu].i8));
            vst1q_s8(row + 16, vld1q_s8(g_lut_i8[(key >> 8)  & 0xFFu].i8));
            vst1q_s8(row + 32, vld1q_s8(g_lut_i8[(key >> 16) & 0xFFu].i8));
            vst1q_s8(row + 48, vld1q_s8(g_lut_i8[(key >> 24) & 0xFFu].i8));
#else
            std::memcpy(row + 0,  g_lut_i8[(key)       & 0xFFu].i8, 16);
            std::memcpy(row + 16, g_lut_i8[(key >> 8)  & 0xFFu].i8, 16);
            std::memcpy(row + 32, g_lut_i8[(key >> 16) & 0xFFu].i8, 16);
            std::memcpy(row + 48, g_lut_i8[(key >> 24) & 0xFFu].i8, 16);
#endif
        }
        return;
    }
    for (size_t i = s; i < e; ++i) {
        uint64_t key = keys[i];
        int8_t* row = dst + i * k_pad;
        size_t col = 0;
        for (size_t bi = 0; bi < full_bytes; ++bi) {
            uint8_t bv = static_cast<uint8_t>((key >> (8 * bi)) & 0xFFu);
            std::memcpy(row + col, g_lut_i8[bv].i8, 16);
            col += 16;
        }
        if (rem_bases > 0) {
            uint64_t tail = key >> (8 * full_bytes);
            std::memset(row + col, 0, rem_bases * 4);
            for (size_t b = 0; b < rem_bases; ++b)
                row[col + 4 * b + static_cast<size_t>((tail >> (2 * b)) & 3u)] = 1;
            col += rem_bases * 4;
        }
        if (col < k_pad) std::memset(row + col, 0, k_pad - col);
    }
}

inline void unpack_keys_i8_par(const uint64_t* keys, size_t n, size_t width, size_t k_pad, int8_t* dst) {
    get_pool().parallel_for(n, [&](size_t s, size_t e) {
        unpack_range_i8(keys, s, e, width, k_pad, dst);
    });
}

inline void unpack_keys_f16(const uint64_t* __restrict__ keys, size_t n, size_t width, size_t k_pad, uint16_t* __restrict__ dst) {
    const size_t full_bytes = width / 4;
    const size_t rem_bases = width % 4;
    constexpr uint16_t kOneFp16 = 0x3C00;
    get_pool().parallel_for(n, [&](size_t s, size_t e) {
        for (size_t i = s; i < e; ++i) {
            uint64_t key = keys[i];
            uint16_t* row = dst + i * k_pad;
            size_t col = 0;
            for (size_t bi = 0; bi < full_bytes; ++bi) {
                uint8_t bv = static_cast<uint8_t>((key >> (8 * bi)) & 0xFFu);
                std::memcpy(row + col, g_lut_f16[bv].f16, 16 * sizeof(uint16_t));
                col += 16;
            }
            if (rem_bases > 0) {
                uint64_t tail = key >> (8 * full_bytes);
                std::memset(row + col, 0, rem_bases * 4 * sizeof(uint16_t));
                for (size_t b = 0; b < rem_bases; ++b)
                    row[col + 4 * b + static_cast<size_t>((tail >> (2 * b)) & 3u)] = kOneFp16;
                col += rem_bases * 4;
            }
            if (col < k_pad) std::memset(row + col, 0, (k_pad - col) * sizeof(uint16_t));
        }
    });
}

inline uint32_t hamming_2bit(uint64_t a, uint64_t b) {
    uint64_t x = a ^ b;
    uint64_t diff = (x | (x >> 1)) & 0x5555555555555555ULL;
    return static_cast<uint32_t>(__builtin_popcountll(diff));
}

inline int fp16_to_int(uint16_t h) {
    int exp = ((h >> 10) & 0x1F) - 15;
    if (exp < 0) return 0;
    int mant = (1 << 10) | (h & 0x3FF);
    return (exp >= 10) ? (mant << (exp - 10)) : (mant >> (10 - exp));
}

struct NeighborTable {
    std::vector<uint8_t> has_nb;
    std::unordered_map<uint32_t, std::vector<uint32_t>> nbs;
};

struct TileExec {
    aclTensor* t_q = nullptr;
    aclTensor* t_mv = nullptr;
    aclTensor* t_mi = nullptr;
    aclOpExecutor* exec_mm = nullptr;
    aclOpExecutor* exec_mx = nullptr;
    uint64_t ws_mm_size = 0;
    uint64_t ws_max_size = 0;
    bool ready = false;
};

struct StreamPipe {
    aclrtStream stream = nullptr;
    void* host_q = nullptr;
    void* dev_q = nullptr;
    uint16_t* dev_scores = nullptr;
    aclTensor* t_scores = nullptr;
    uint16_t* dev_max_val = nullptr;
    int32_t* dev_max_idx = nullptr;
    uint16_t* host_max_val = nullptr;
    int32_t* host_max_idx = nullptr;
    void* ws_mm = nullptr;
    uint64_t ws_mm_cap = 0;
    void* ws_max = nullptr;
    uint64_t ws_max_cap = 0;
    std::vector<TileExec> tiles;
};

struct AscendHandle {
    int32_t device_id = 0;
    size_t count = 0;
    size_t width = 0;
    size_t k_pad = 0;
    size_t m_pad = 0;
    size_t pipe_batch = 16384;
    size_t tile_n = 16384;
    size_t tiles_per_pipe = 1;
    bool use_int8 = false;
    std::vector<uint64_t> codes;
    std::vector<uint32_t> labels;
    std::unordered_map<uint32_t, NeighborTable> nb_cache;

    void* dev_refs = nullptr;
    uint64_t* dev_scale = nullptr;
    aclTensor* t_refs = nullptr;
    aclTensor* t_scale = nullptr;
    StreamPipe pipes[2];
};

static const NeighborTable& get_neighbors(AscendHandle* h, uint32_t radius) {
    auto it = h->nb_cache.find(radius);
    if (it != h->nb_cache.end()) return it->second;
    NeighborTable tbl;
    tbl.has_nb.assign(h->count, 0);
    const uint32_t max_d = 2 * radius;
    if (radius > 0 && h->count <= 65536) {
        for (size_t i = 0; i < h->count; ++i) {
            uint64_t ci = h->codes[i];
            uint32_t li = h->labels[i];
            for (size_t j = i + 1; j < h->count; ++j) {
                if (h->labels[j] == li) continue;
                if (hamming_2bit(ci, h->codes[j]) <= max_d) {
                    tbl.has_nb[i] = 1;
                    tbl.has_nb[j] = 1;
                    tbl.nbs[static_cast<uint32_t>(i)].push_back(static_cast<uint32_t>(j));
                    tbl.nbs[static_cast<uint32_t>(j)].push_back(static_cast<uint32_t>(i));
                }
            }
        }
    }
    auto [ins, _] = h->nb_cache.emplace(radius, std::move(tbl));
    return ins->second;
}

static void free_pipe(StreamPipe& p) {
    for (auto& te : p.tiles) {
        if (te.exec_mx) aclDestroyAclOpExecutor(te.exec_mx);
        if (te.exec_mm) aclDestroyAclOpExecutor(te.exec_mm);
        if (te.t_mi) aclDestroyTensor(te.t_mi);
        if (te.t_mv) aclDestroyTensor(te.t_mv);
        if (te.t_q) aclDestroyTensor(te.t_q);
    }
    if (p.t_scores) aclDestroyTensor(p.t_scores);
    if (p.ws_max) aclrtFree(p.ws_max);
    if (p.ws_mm) aclrtFree(p.ws_mm);
    if (p.host_max_idx) aclrtFreeHost(p.host_max_idx);
    if (p.host_max_val) aclrtFreeHost(p.host_max_val);
    if (p.dev_max_idx) aclrtFree(p.dev_max_idx);
    if (p.dev_max_val) aclrtFree(p.dev_max_val);
    if (p.dev_scores) aclrtFree(p.dev_scores);
    if (p.dev_q) aclrtFree(p.dev_q);
    if (p.host_q) aclrtFreeHost(p.host_q);
    if (p.stream) aclrtDestroyStream(p.stream);
}

static bool alloc_pipe(StreamPipe& p, AscendHandle* h) {
    const size_t q_elem = h->use_int8 ? sizeof(int8_t) : sizeof(uint16_t);
    const size_t q_bytes = h->pipe_batch * h->k_pad * q_elem;
    const size_t sc_bytes = h->tile_n * h->m_pad * sizeof(uint16_t);
    const size_t mv_bytes = h->pipe_batch * sizeof(uint16_t);
    const size_t mi_bytes = h->pipe_batch * sizeof(int32_t);

    if (aclrtCreateStream(&p.stream) != ACL_SUCCESS ||
        aclrtMallocHost(&p.host_q, q_bytes) != ACL_SUCCESS ||
        aclrtMalloc(&p.dev_q, q_bytes, ACL_MEM_MALLOC_HUGE_FIRST) != ACL_SUCCESS ||
        aclrtMalloc(reinterpret_cast<void**>(&p.dev_scores), sc_bytes, ACL_MEM_MALLOC_HUGE_FIRST) != ACL_SUCCESS ||
        aclrtMalloc(reinterpret_cast<void**>(&p.dev_max_val), mv_bytes, ACL_MEM_MALLOC_HUGE_FIRST) != ACL_SUCCESS ||
        aclrtMalloc(reinterpret_cast<void**>(&p.dev_max_idx), mi_bytes, ACL_MEM_MALLOC_HUGE_FIRST) != ACL_SUCCESS ||
        aclrtMallocHost(reinterpret_cast<void**>(&p.host_max_val), mv_bytes) != ACL_SUCCESS ||
        aclrtMallocHost(reinterpret_cast<void**>(&p.host_max_idx), mi_bytes) != ACL_SUCCESS) {
        return false;
    }

    const int64_t sc_shape[2] = {static_cast<int64_t>(h->tile_n), static_cast<int64_t>(h->m_pad)};
    const int64_t sc_stride[2] = {static_cast<int64_t>(h->m_pad), 1};
    p.t_scores = aclCreateTensor(sc_shape, 2, ACL_FLOAT16, sc_stride, 0, ACL_FORMAT_ND, sc_shape, 2, p.dev_scores);

    p.tiles.resize(h->tiles_per_pipe);
    const int64_t q_shape[2] = {static_cast<int64_t>(h->tile_n), static_cast<int64_t>(h->k_pad)};
    const int64_t q_stride[2] = {static_cast<int64_t>(h->k_pad), 1};
    const int64_t m_shape[1] = {static_cast<int64_t>(h->tile_n)};
    const int64_t m_stride[1] = {1};

    for (size_t t = 0; t < h->tiles_per_pipe; ++t) {
        TileExec& te = p.tiles[t];
        uint8_t* q_ptr = static_cast<uint8_t*>(p.dev_q) + (t * h->tile_n * h->k_pad * q_elem);
        uint16_t* mv_ptr = p.dev_max_val + (t * h->tile_n);
        int32_t* mi_ptr = p.dev_max_idx + (t * h->tile_n);
        te.t_q = aclCreateTensor(q_shape, 2, h->use_int8 ? ACL_INT8 : ACL_FLOAT16, q_stride, 0, ACL_FORMAT_ND, q_shape, 2, q_ptr);
        te.t_mv = aclCreateTensor(m_shape, 1, ACL_FLOAT16, m_stride, 0, ACL_FORMAT_ND, m_shape, 1, mv_ptr);
        te.t_mi = aclCreateTensor(m_shape, 1, ACL_INT32, m_stride, 0, ACL_FORMAT_ND, m_shape, 1, mi_ptr);

        aclnnStatus st_mm = h->use_int8
            ? aclnnQuantMatmulV4GetWorkspaceSize(te.t_q, h->t_refs, h->t_scale, nullptr, nullptr, nullptr, false, false, p.t_scores, &te.ws_mm_size, &te.exec_mm)
            : aclnnMmGetWorkspaceSize(te.t_q, h->t_refs, p.t_scores, 1, &te.ws_mm_size, &te.exec_mm);
        bool ok_mm = (st_mm == ACL_SUCCESS && te.exec_mm && aclSetAclOpExecutorRepeatable(te.exec_mm) == ACL_SUCCESS);

        aclnnStatus st_mx = aclnnMaxDimGetWorkspaceSize(p.t_scores, 1, false, te.t_mv, te.t_mi, &te.ws_max_size, &te.exec_mx);
        bool ok_mx = (st_mx == ACL_SUCCESS && te.exec_mx && aclSetAclOpExecutorRepeatable(te.exec_mx) == ACL_SUCCESS);

        if (ok_mm && ok_mx) {
            te.ready = true;
            p.ws_mm_cap = std::max(p.ws_mm_cap, te.ws_mm_size);
            p.ws_max_cap = std::max(p.ws_max_cap, te.ws_max_size);
        } else {
            if (ok_mm && te.exec_mm) aclDestroyAclOpExecutor(te.exec_mm);
            if (ok_mx && te.exec_mx) aclDestroyAclOpExecutor(te.exec_mx);
            te.exec_mm = nullptr;
            te.exec_mx = nullptr;
        }
    }
    if (p.ws_mm_cap > 0) aclrtMalloc(&p.ws_mm, p.ws_mm_cap, ACL_MEM_MALLOC_HUGE_FIRST);
    if (p.ws_max_cap > 0) aclrtMalloc(&p.ws_max, p.ws_max_cap, ACL_MEM_MALLOC_HUGE_FIRST);
    return true;
}

static void destroy_handle(AscendHandle* h) {
    if (!h) return;
    aclrtSetDevice(h->device_id);
    for (int s = 0; s < 2; ++s) free_pipe(h->pipes[s]);
    if (h->t_scale) aclDestroyTensor(h->t_scale);
    if (h->t_refs) aclDestroyTensor(h->t_refs);
    if (h->dev_scale) aclrtFree(h->dev_scale);
    if (h->dev_refs) aclrtFree(h->dev_refs);
    delete h;
}

} // namespace

extern "C" {

void* segpe_ascend_create(const uint64_t* codes, const uint32_t* labels, uint32_t count, uint32_t width, int32_t device_id) {
    if (!codes || !labels || count == 0 || width == 0 || width > 32) return nullptr;
    init_lut();
    (void)get_pool(); // warm up 4-thread spin pool once
    static bool acl_inited = false;
    if (!acl_inited) {
        if (aclInit(nullptr) != ACL_SUCCESS) return nullptr;
        acl_inited = true;
    }
    if (aclrtSetDevice(device_id) != ACL_SUCCESS) return nullptr;

    auto* h = new AscendHandle();
    h->device_id = device_id;
    h->count = count;
    h->width = width;
    h->k_pad = pad16(static_cast<size_t>(width) * 4);
    h->m_pad = pad16(std::max<size_t>(count, 2));
    h->codes.assign(codes, codes + count);
    h->labels.assign(labels, labels + count);

    // Adaptive 2-stream macro-pipeline:
    // - M <= 512:  pipe_batch=16384, tile_n=16384 for minimal startup latency.
    // - M >= 1024: pipe_batch=32768 (2 stream syncs per 65,536-read batch), tile_n=8192/16384.
    if (h->m_pad <= 512) {
        h->pipe_batch = 16384;
        h->tile_n = 16384;
    } else {
        h->pipe_batch = 32768;
        h->tile_n = (h->m_pad >= 4096) ? 8192 : 16384;
    }
    if (const char* ch = std::getenv("SEGPE_NPU_CHUNK")) {
        size_t v = static_cast<size_t>(std::strtoull(ch, nullptr, 10));
        if (v >= 1024 && v <= kMaxPipeBatch && (h->pipe_batch % v) == 0) {
            h->tile_n = v;
        }
    }
    h->tiles_per_pipe = h->pipe_batch / h->tile_n;

    const char* prec_env = std::getenv("SEGPE_NPU_PRECISION");
    bool want_int8 = !(prec_env && std::strcmp(prec_env, "fp16") == 0);

    h->use_int8 = false;
    if (want_int8) {
        std::vector<int8_t> refs_row(count * h->k_pad, 0);
        unpack_keys_i8_par(codes, count, width, h->k_pad, refs_row.data());
        std::vector<int8_t> refs_t(h->k_pad * h->m_pad, 0);
        for (size_t m = 0; m < count; ++m)
            for (size_t k = 0; k < h->k_pad; ++k)
                refs_t[k * h->m_pad + m] = refs_row[m * h->k_pad + k];

        std::vector<float> ones_f32(h->m_pad, 1.0f);
        uint64_t* quant_param = nullptr;
        uint64_t qp_size = 0;
        aclnnStatus qp_st = aclnnTransQuantParam(ones_f32.data(), h->m_pad, nullptr, 0, &quant_param, &qp_size);
        const size_t ref_bytes = refs_t.size() * sizeof(int8_t);
        if (qp_st == ACL_SUCCESS && quant_param && qp_size == h->m_pad &&
            aclrtMalloc(&h->dev_refs, ref_bytes, ACL_MEM_MALLOC_HUGE_FIRST) == ACL_SUCCESS &&
            aclrtMemcpy(h->dev_refs, ref_bytes, refs_t.data(), ref_bytes, ACL_MEMCPY_HOST_TO_DEVICE) == ACL_SUCCESS &&
            aclrtMalloc(reinterpret_cast<void**>(&h->dev_scale), qp_size * sizeof(uint64_t), ACL_MEM_MALLOC_HUGE_FIRST) == ACL_SUCCESS &&
            aclrtMemcpy(h->dev_scale, qp_size * sizeof(uint64_t), quant_param, qp_size * sizeof(uint64_t), ACL_MEMCPY_HOST_TO_DEVICE) == ACL_SUCCESS) {
            h->use_int8 = true;
        }
        if (quant_param) std::free(quant_param);
        if (!h->use_int8) {
            if (h->dev_scale) { aclrtFree(h->dev_scale); h->dev_scale = nullptr; }
            if (h->dev_refs) { aclrtFree(h->dev_refs); h->dev_refs = nullptr; }
        }
    }

    if (!h->use_int8) {
        std::vector<uint16_t> refs_row(count * h->k_pad, 0);
        unpack_keys_f16(codes, count, width, h->k_pad, refs_row.data());
        std::vector<uint16_t> refs_t(h->k_pad * h->m_pad, 0);
        for (size_t m = 0; m < count; ++m)
            for (size_t k = 0; k < h->k_pad; ++k)
                refs_t[k * h->m_pad + m] = refs_row[m * h->k_pad + k];
        const size_t ref_bytes = refs_t.size() * sizeof(uint16_t);
        if (aclrtMalloc(&h->dev_refs, ref_bytes, ACL_MEM_MALLOC_HUGE_FIRST) != ACL_SUCCESS ||
            aclrtMemcpy(h->dev_refs, ref_bytes, refs_t.data(), ref_bytes, ACL_MEMCPY_HOST_TO_DEVICE) != ACL_SUCCESS) {
            destroy_handle(h);
            return nullptr;
        }
    }

    const int64_t ref_shape[2] = {static_cast<int64_t>(h->k_pad), static_cast<int64_t>(h->m_pad)};
    const int64_t ref_stride[2] = {static_cast<int64_t>(h->m_pad), 1};
    h->t_refs = aclCreateTensor(ref_shape, 2, h->use_int8 ? ACL_INT8 : ACL_FLOAT16,
                                ref_stride, 0, ACL_FORMAT_ND, ref_shape, 2, h->dev_refs);
    if (h->use_int8) {
        int64_t s1[1] = {static_cast<int64_t>(h->m_pad)}, s1st[1] = {1};
        h->t_scale = aclCreateTensor(s1, 1, ACL_UINT64, s1st, 0, ACL_FORMAT_ND, s1, 1, h->dev_scale);
    }

    for (int s = 0; s < 2; ++s) {
        if (!alloc_pipe(h->pipes[s], h)) {
            destroy_handle(h);
            return nullptr;
        }
    }

    std::fprintf(stderr, "[segpe-acl] ready: mode=%s, pipe=%zu, M=%zu\n",
                 h->use_int8 ? "INT8-QuantMatmulV4" : "FP16-Mm", h->pipe_batch, h->count);
    return h;
}

int32_t segpe_ascend_resolve(void* handle, const uint64_t* keys, uint32_t n, uint32_t radius, uint32_t unknown, uint32_t* out) {
    if (!handle || (!keys && n > 0) || (!out && n > 0)) return -1;
    if (n == 0) return 0;
    auto* h = static_cast<AscendHandle*>(handle);
    if (aclrtSetDevice(h->device_id) != ACL_SUCCESS) return -2;

    const NeighborTable& nb_tbl = get_neighbors(h, radius);
    const size_t q_elem = h->use_int8 ? sizeof(int8_t) : sizeof(uint16_t);
    struct Pending { size_t start = 0; size_t len = 0; bool active = false; } pending[2];

    auto drain = [&](int s_idx) -> bool {
        if (!pending[s_idx].active) return true;
        StreamPipe& p = h->pipes[s_idx];
        if (aclrtSynchronizeStream(p.stream) != ACL_SUCCESS) return false;
        const size_t start = pending[s_idx].start;
        const size_t len = pending[s_idx].len;
        const uint16_t* mv = p.host_max_val;
        const int32_t* mi = p.host_max_idx;
        get_pool().parallel_for(len, [&](size_t s, size_t e) {
            for (size_t i = s; i < e; ++i) {
                int s1 = fp16_to_int(mv[i]);
                int32_t idx1 = mi[i];
                if (static_cast<uint32_t>(h->width - s1) > radius || idx1 < 0 || static_cast<size_t>(idx1) >= h->count) {
                    out[start + i] = unknown;
                    continue;
                }
                uint32_t lab1 = h->labels[static_cast<size_t>(idx1)];
                uint32_t res = lab1;
                if (radius > 0 && static_cast<size_t>(s1) < h->width && nb_tbl.has_nb[static_cast<size_t>(idx1)]) {
                    const uint32_t best_d = static_cast<uint32_t>(h->width - s1);
                    const uint64_t key = keys[start + i];
                    uint32_t min_lab = lab1;
                    bool tied = false;
                    auto it = nb_tbl.nbs.find(static_cast<uint32_t>(idx1));
                    if (it != nb_tbl.nbs.end()) {
                        for (uint32_t j : it->second) {
                            if (hamming_2bit(key, h->codes[j]) == best_d) {
                                tied = true;
                                if (h->labels[j] < min_lab) min_lab = h->labels[j];
                            }
                        }
                    }
                    if (tied) res = min_lab | (1u << 16);
                }
                out[start + i] = res;
            }
        });
        pending[s_idx].active = false;
        return true;
    };

    int s_idx = 0;
    for (size_t start = 0; start < n; start += h->pipe_batch) {
        if (!drain(s_idx)) return -3;
        const size_t len = std::min<size_t>(h->pipe_batch, n - start);
        const size_t active_tiles = (len + h->tile_n - 1) / h->tile_n;
        const size_t n_pad = active_tiles * h->tile_n;
        StreamPipe& p = h->pipes[s_idx];

        if (h->use_int8) {
            auto* hq = static_cast<int8_t*>(p.host_q);
            unpack_keys_i8_par(keys + start, len, h->width, h->k_pad, hq);
            if (n_pad > len) std::memset(hq + len * h->k_pad, 0, (n_pad - len) * h->k_pad);
        } else {
            auto* hq = static_cast<uint16_t*>(p.host_q);
            unpack_keys_f16(keys + start, len, h->width, h->k_pad, hq);
            if (n_pad > len) std::memset(hq + len * h->k_pad, 0, (n_pad - len) * h->k_pad * sizeof(uint16_t));
        }

        const size_t q_bytes = n_pad * h->k_pad * q_elem;
        if (aclrtMemcpyAsync(p.dev_q, q_bytes, p.host_q, q_bytes, ACL_MEMCPY_HOST_TO_DEVICE, p.stream) != ACL_SUCCESS) return -4;

        for (size_t t = 0; t < active_tiles; ++t) {
            TileExec& te = p.tiles[t];
            if (h->use_int8) {
                aclnnQuantMatmulV4(p.ws_mm, te.ws_mm_size, te.exec_mm, p.stream);
            } else {
                aclnnMm(p.ws_mm, te.ws_mm_size, te.exec_mm, p.stream);
            }
            aclnnMaxDim(p.ws_max, te.ws_max_size, te.exec_mx, p.stream);
        }

        aclrtMemcpyAsync(p.host_max_val, len * sizeof(uint16_t), p.dev_max_val, len * sizeof(uint16_t), ACL_MEMCPY_DEVICE_TO_HOST, p.stream);
        aclrtMemcpyAsync(p.host_max_idx, len * sizeof(int32_t), p.dev_max_idx, len * sizeof(int32_t), ACL_MEMCPY_DEVICE_TO_HOST, p.stream);

        pending[s_idx] = {start, len, true};
        s_idx ^= 1;
    }

    return (drain(0) && drain(1)) ? 0 : -5;
}

void segpe_ascend_destroy(void* handle) {
    destroy_handle(static_cast<AscendHandle*>(handle));
}

} // extern "C"
