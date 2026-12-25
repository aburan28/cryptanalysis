/*
 * pdp2ht_kernel.cu - Blackwell (sm_120) CUDA implementation of PDP2ht
 * (Linearized Half-Trace Binary 2-Decomposition) for Koblitz binary curves
 * E: y^2 + x y = x^3 + a2 x^2 + b over GF(2^n), odd n <= 63.
 *
 * Implements two GPU execution modes:
 *   1. Batch-of-targets mode (`pdp2ht_batch_kernel`):
 *      1 warp (32 threads) per target S. Performs the F_2 projection and
 *      reduced-echelon solve for both eps in {0, 1} in shared memory, then
 *      sweeps each residual subspace (2^d states) in Gray-code order across
 *      the 32 lanes with 8-element register-blocked + 32-lane warp-batched
 *      Montgomery inversion (effective batch size B = 256 per gf_inv).
 *
 *   2. Single-target large-residual mode (`pdp2ht_single_enum_kernel`):
 *      Partitions a single large 2^d residual subspace (e.g. d = 12..24)
 *      across the entire GPU grid (2^P threads, each sweeping a 2^(d-P)
 *      Gray-code sub-cube with the same B = 8 register-blocked + 32-lane
 *      warp-batched Montgomery inversion).
 *
 * Uses native PTX 9.3+ `clmad.lo.u64` / `clmad.hi.u64` on sm_80+ / CUDA 13.3+
 * (including Blackwell sm_120), with a software fallback for older targets.
 * Shared-memory byte LUTs hold HT(z) and V-syndrome(X) for zero-L2 lookups.
 */

#include <stdint.h>
#include <type_traits>
#include <cuda_runtime.h>

#ifndef PDP2HT_MAX_D
#    define PDP2HT_MAX_D 40
#endif

#ifndef PDP2HT_WARPS_PER_BLOCK
#    define PDP2HT_WARPS_PER_BLOCK 4
#endif

struct Pdp2htHit {
    uint32_t target_idx;
    uint32_t eps;
    uint64_t u;
    uint64_t x1;
    uint64_t x2;
};

namespace pdp2ht
{

/* --------------------------------------------------------------------------
 * Carry-less 64-bit multiplication (native clmad on sm_80+ / CUDA 13.3+)
 * -------------------------------------------------------------------------- */
__device__ __forceinline__ uint64_t clmul64_lo(uint64_t a, uint64_t b)
{
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 800 &&                                              \
    (__CUDACC_VER_MAJOR__ > 13 || (__CUDACC_VER_MAJOR__ == 13 && __CUDACC_VER_MINOR__ >= 3))
    uint64_t lo;
    asm("clmad.lo.u64 %0, %1, %2, 0;" : "=l"(lo) : "l"(a), "l"(b));
    return lo;
#else
    uint64_t r = 0;
    while (b) {
        if (b & 1ULL) r ^= a;
        a <<= 1;
        b >>= 1;
    }
    return r;
#endif
}

__device__ __forceinline__ void clmul64_full(uint64_t a, uint64_t b, uint64_t &lo, uint64_t &hi)
{
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 800 &&                                              \
    (__CUDACC_VER_MAJOR__ > 13 || (__CUDACC_VER_MAJOR__ == 13 && __CUDACC_VER_MINOR__ >= 3))
    asm("clmad.lo.u64 %0, %1, %2, 0;" : "=l"(lo) : "l"(a), "l"(b));
    asm("clmad.hi.u64 %0, %1, %2, 0;" : "=l"(hi) : "l"(a), "l"(b));
#else
    lo = 0;
    hi = 0;
    for (int i = 0; i < 64; i++) {
        if ((b >> i) & 1ULL) {
            lo ^= (a << i);
            if (i) hi ^= (a >> (64 - i));
        }
    }
#endif
}

/* --------------------------------------------------------------------------
 * Exact GF(2^n) arithmetic for n <= 63 (mod = irreducible poly without x^n)
 * -------------------------------------------------------------------------- */

/* K13: two-fold reduction for four-term sparse moduli (mod excludes x^n),
 * entirely on the ALU pipe. Gates are checked by the caller:
 * n < 32, n + deg_mod <= 33, deg_mod <= n/2, popcount(mod) == 4.
 * deg(h) <= n-2, so fold 1 stays <= (n-2)+d <= 31 and fold 2's input
 * r1 >> n has degree <= d-2, keeping everything exact in uint32.
 * Inlined only into the SPARSE4 instantiation; the SPARSE4 = false
 * instantiations never see this body (dead-code eliminated). */
__device__ __forceinline__ uint64_t gf_mul_sparse4(uint64_t x, int n, uint64_t mod,
                                                   uint64_t mask)
{
    uint32_t lw = (uint32_t)mod;
    int e1 = __ffs(lw) - 1; lw &= (uint32_t)(lw - 1);
    int e2 = __ffs(lw) - 1; lw &= (uint32_t)(lw - 1);
    int e3 = __ffs(lw) - 1; lw &= (uint32_t)(lw - 1);
    int e4 = __ffs(lw) - 1;
    uint32_t xl = (uint32_t)x;
    uint32_t xh = (uint32_t)(x >> 32);
    uint32_t m32 = (uint32_t)mask;
    uint32_t h = __funnelshift_l(xl, xh, 32 - n);
    uint32_t r1 = (xl & m32)
        ^ ((h << e1) ^ (h << e2) ^ (h << e3) ^ (h << e4));
    uint32_t h2 = r1 >> n;
    return (uint64_t)((r1 & m32)
        ^ ((h2 << e1) ^ (h2 << e2) ^ (h2 << e3) ^ (h2 << e4)));
}

template <bool SMALL_N, bool SPARSE4 = false, bool K12 = false>
__device__ __forceinline__ uint64_t gf_mul(uint64_t a, uint64_t b, int n, uint64_t mod,
                                           uint64_t mask)
{
    if constexpr (SMALL_N) {
        /* n <= 32: product fits in 64 bits, single clmad.lo.u64 per step */
        uint64_t x = clmul64_lo(a, b);
        if constexpr (K12 && !SPARSE4) {
            /* K29: the launcher is the sole gatekeeper. <true,false,true>
             * is only ever instantiated when mod passes the binomial gate
             * (mod != 0, popcount == 2, odd, 2*deg_mod <= n, n < 32,
             * n + deg_mod <= 33), so the runtime gate chain (deg_mod
             * computation, popcount, 2*deg_mod <= n, n < 32, n + k <= 33)
             * is unreachable here and every gf_mul goes straight to the
             * two uint32 fold rounds. Same contract as SPARSE4: a
             * host/kernel gate divergence would be a correctness bug, so
             * the gate-boundary harness and the bit-exact E2E oracles are
             * the regression net. */
            int k = 63 - __clzll((long long)mod);
            uint32_t xl = (uint32_t)x;
            uint32_t xh = (uint32_t)(x >> 32);
            uint32_t m32 = (uint32_t)mask;
            /* K42: funnel-fused half-shift extraction — one SHF.L.W.U32.HI
             * instead of SHF.L.U32 + SHF.R.U32.HI + IADD/OR (-2 insts per
             * gf_mul on the largest stall bucket). __funnelshift_l(A, B, s)
             * = (B << s) | (A >> (32 - s)); with A = xl, B = xh, s = 32 - n
             * this is bit-identical to (xl >> n) | (xh << (32 - n)): xl >> n
             * < 2^(32-n) leaves no overlap, and n < 32 keeps s in [1, 31]. */
            uint32_t t1 = __funnelshift_l(xl, xh, 32 - n);
            uint32_t r1 = (xl & m32) ^ (t1 << k) ^ t1;
            /* K15b shift identity: (xl & m32) < 2^n and t1 < 2^n, so
             * r1 >> n == (t1 << k) >> n == t1 >> (n - k). */
            uint32_t t2 = t1 >> (n - k);
            return (uint64_t)((r1 & m32) ^ (t2 << k) ^ t2);
        }
        if constexpr (SPARSE4) {
            /* K14: the launcher is the sole gatekeeper. <true,true> is only
             * ever instantiated when mod_low passes the full four-term gate
             * (mod != 0, popcount == 4, deg_mod <= n/2, n < 32,
             * n + deg_mod <= 33) and receives mod_low as its mod argument,
             * so the runtime gate chain below is unreachable in this
             * instantiation and every gf_mul goes straight to the shift-XOR
             * network. Dropping the per-call re-check removes the deg_mod
             * computation, the binomial gate, the degree gates and their
             * branches from every gf_mul site (executed-inst profile of the
             * n=19 cold launch: BRA 12.3% + ISETP 7.2% + BSSY/BSYNC 3.4%,
             * CLMAD only 1.7%). A host/kernel gate divergence would be a
             * correctness bug now, so the gate-boundary diff harness
             * (28 cases incl. n+d=33/34, n=32, popcount-3/5 fall-through)
             * and the bit-exact E2E oracles are the regression net. */
            return gf_mul_sparse4(x, n, mod, mask);
        }
        /* Branchless specialization chosen by a warp-uniform predicate on
         * (n, mod), mirroring the CPU-side Gf2n specializations in
         * pdp2ht_koblitz_e2e.rs. For the Koblitz benchmark moduli exactly
         * two folds are provably exact (deg(a*b) <= 2n-2):
         *   binomial mod = x^k + 1 with 2k <= n: each fold (t << k) ^ t is
         *     a shift-XOR; fold 1 leaves deg <= n+k-2, fold 2 leaves
         *     deg <= max(n-1, 2k-2) = n-1.
         *   deg(mod) = d <= n/2: two CLMUL folds; fold 1 leaves
         *     deg <= n-1+d, fold 2 leaves deg <= max(n-1, 2d-1) = n-1.
         * Everything else keeps the generic loop. n and mod are uniform
         * across the warp, so the dispatch adds no divergence. */
        int deg_mod = mod ? 63 - __clzll((long long)mod) : 0;
        if (__popcll(mod) == 2 && (mod & 1) != 0 && 2 * deg_mod <= n) {
            int k = deg_mod;
            /* When n < 32 and n + k <= 33 the first fold r1 has degree
             * <= max(n-1, n-2+k) <= 31, so the whole fold fits in uint32
             * (the n < 32 guard also keeps the second shift r1 >> n legal).
             * On sm_120 the 64-bit datapath (reported by ncu as the FP64
             * pipe) is the saturated pipe while the 32-bit ALU has headroom,
             * so everything except the product CLMAD runs at 32-bit: the
             * x >> n extraction is the K42 single-instruction funnel
             * __funnelshift_l(xl, xh, 32-n) == (xl >> n) | (xh << (32-n)),
             * exact because xl >> n <
             * 2^(32-n) leaves no overlap), and the fold shifts and XOR/AND
             * are uint32. That leaves one CLMAD per gf_mul on the 64-bit
             * pipe instead of CLMAD + a 64-bit shift. n, k and mask are
             * warp-uniform, so the gate adds no divergence. Binomials
             * outside this gate (n = 32, or n + k > 33) fall through to the
             * sparse path below, which is exact for them because
             * 2*deg(mod) <= n implies deg(mod) <= n/2. */
            if (n < 32 && n + k <= 33) {
                uint32_t xl = (uint32_t)x;
                uint32_t xh = (uint32_t)(x >> 32);
                uint32_t m32 = (uint32_t)mask;
                uint32_t t1 = __funnelshift_l(xl, xh, 32 - n);
                uint32_t r1 = (xl & m32) ^ (t1 << k) ^ t1;
                /* K15b: (xl & m32) < 2^n and t1 < 2^n, so r1 >> n ==
                 * (t1 << k) >> n == t1 >> (n - k): the second-round
                 * quotient comes straight from t1, one dependency level
                 * earlier than r1. deg(t1) <= n-2 and k <= 33-n keep
                 * t1 << k inside uint32, so the shift identity is exact. */
                uint32_t t2 = t1 >> (n - k);
                return (uint64_t)((r1 & m32) ^ (t2 << k) ^ t2);
            }
        }
        if (mod && deg_mod <= n / 2) {
            /* K13: shift-XOR folds for four-term sparse moduli. A forced-PTX
             * microbenchmark on sm_120 shows the FP64 pipe carries only
             * CLMAD (SHF.*, IADD.64 and LOP3 all land on the ALU pipe), and
             * the n=19 cold launch is ~77% FP64 / ~12% ALU because the
             * CLMUL fold path runs three CLMADs per gf_mul (product + two
             * folds). mod here excludes the x^n bit, so popcount(mod) == 4
             * means exactly four lower terms x^e1..x^e4 with e1 < .. < e4 =
             * deg_mod, and h*mod = (h<<e1)^(h<<e2)^(h<<e3)^(h<<e4): both
             * folds become ALU-pipe shift networks, leaving only the product
             * CLMAD on the 64-bit pipe.
             *
             * Gates: n < 32 keeps the halves in uint32; n + deg_mod <= 33
             * bounds fold-1 degree deg(h) + d <= (n-2) + d <= 31, and with
             * d <= n/2 (outer gate) fold 2 stays <= max(n-1, 2d-2) <= n-1,
             * so the whole reduction is exact in uint32 (x >> n via the K12
             * funnel form). The path is selected by the compile-time
             * SPARSE4 template parameter (host launcher sets it from the
             * same gate) rather than a runtime branch: inlining the network
             * at every gf_mul site for all moduli grew the kernel +23% in
             * instructions and regressed the latency-bound small-grid
             * online launches (n=23 0.79x, n=29 0.90x) even though those
             * moduli never take the path, while the fp64-bound n=19 cold
             * launch won 2.06x. With SPARSE4 = false the compiler removes
             * the network entirely, so non-sparse launches keep the exact
             * K12 codegen; only the sparse4 instantiation carries it.
             * Out-of-gate sparse moduli fall through to the CLMUL folds. */
            if (SPARSE4 && n < 32 && n + deg_mod <= 33 && __popcll(mod) == 4) {
                return gf_mul_sparse4(x, n, mod, mask);
            }
            uint64_t r1 = (x & mask) ^ clmul64_lo(x >> n, mod);
            return (r1 & mask) ^ clmul64_lo(r1 >> n, mod);
        }
        uint64_t t = x >> n;
        while (t) {
            x = (x & mask) ^ clmul64_lo(t, mod);
            t = x >> n;
        }
        return x;
    } else {
        /* 33 <= n <= 63: full 128-bit product and exact folding */
        uint64_t lo, hi;
        clmul64_full(a, b, lo, hi);
        uint64_t t = (hi << (64 - n)) | (lo >> n);
        lo &= mask;
        /* Fast path when deg(t) + deg(mod) < 64 (true for all low-degree trinomials/pentanomials)
         */
        if (mod && (n - 2 + (63 - __clzll((long long)mod)) < 64)) {
            while (t) {
                uint64_t rlo = clmul64_lo(t, mod);
                lo ^= (rlo & mask);
                t = rlo >> n;
            }
        } else {
            while (t) {
                uint64_t rlo, rhi;
                clmul64_full(t, mod, rlo, rhi);
                lo ^= (rlo & mask);
                t = (rhi << (64 - n)) | (rlo >> n);
            }
        }
        return lo;
    }
}

/* K29: dedicated squaring for the K12 binomial gate (mod = x^k + 1,
 * 2k <= n, n < 32, n + k <= 33; launcher is the sole gatekeeper, same
 * contract as SPARSE4). Squaring over GF(2) is bit-doubling -- bit i of
 * a lands on bit 2i of the square -- so no CLMAD is needed; the profiled
 * n=29 cold launch spent 103 of 143 CLMADs per target on squarings that
 * gf_sqr = gf_mul(a, a) routed through the saturated 64-bit pipe (plus
 * the per-call gate chain). The two folds below implement t^n == t^k + 1
 * and are exact under 2k <= n: fold 1 leaves degree <= max(n-1, n-2+k),
 * fold 2 leaves degree <= max(n-1, 2k-2) = n-1. */
__device__ __forceinline__ uint64_t gf_sqr_binom(uint64_t a, int n, uint64_t mod, uint64_t mask)
{
    int k = 63 - __clzll((long long)mod);
    /* bit-spread 16 -> 32 (each bit to even positions), low and high halves */
    uint64_t lo = a & 0xFFFFULL;
    uint64_t hi = a >> 16;
    lo = (lo | (lo << 8)) & 0x00FF00FFULL;
    lo = (lo | (lo << 4)) & 0x0F0F0F0FULL;
    lo = (lo | (lo << 2)) & 0x33333333ULL;
    lo = (lo | (lo << 1)) & 0x55555555ULL;
    hi = (hi | (hi << 8)) & 0x00FF00FFULL;
    hi = (hi | (hi << 4)) & 0x0F0F0F0FULL;
    hi = (hi | (hi << 2)) & 0x33333333ULL;
    hi = (hi | (hi << 1)) & 0x55555555ULL;
    uint64_t sq = lo | (hi << 32);
    /* fold 1: t^n == t^k + 1 (h = bits >= n, deg <= n-2) */
    uint64_t h = sq >> n;
    uint64_t r1 = (sq & mask) ^ (h << k) ^ h;
    /* fold 2: deg(r1) <= n-2+k may carry one bit at n (deg t2 <= k-2,
     * so (t2 << k) ^ t2 stays <= n-1 under 2k <= n) */
    uint64_t t2 = r1 >> n;
    return (r1 & mask) ^ (t2 << k) ^ t2;
}

template <bool SMALL_N, bool SPARSE4 = false, bool K12 = false>
__device__ __forceinline__ uint64_t gf_sqr(uint64_t a, int n, uint64_t mod, uint64_t mask)
{
    /* K29 v1 lesson: routing every squaring through gf_sqr_binom (bit-spread,
     * ~44 insts vs ~15 for the gateless CLMAD path) added +29% instructions
     * and flipped the bottleneck from the 64-bit pipe to ALU-heavy (ncu:
     * 2.16B vs 1.68B insts, 4.63 vs 4.04ms). Squarings stay CLMAD-based
     * under K12; the no-CLMAD squaring is reserved for gf_sqrt's rare
     * u == 0 path (K29 L3), where it removes 56 of 143 CLMADs/S. */
    return gf_mul<SMALL_N, SPARSE4, K12>(a, a, n, mod, mask);
}

/* Itoh-Tsujii inversion: a^(2^n - 2) in (n-1) squarings + <= 2*log2(n-1) muls */
template <bool SMALL_N, bool SPARSE4 = false, bool K12 = false>
__device__ __forceinline__ uint64_t gf_inv(uint64_t a, int n, uint64_t mod, uint64_t mask)
{
    if (!a) return 0ULL;
    int e = n - 1;
    int top = 31 - __clz(e);
    uint64_t r = a;
    int k = 1;
    for (int bit = top - 1; bit >= 0; bit--) {
        uint64_t t = r;
        for (int i = 0; i < k; i++) { t = gf_sqr<SMALL_N, SPARSE4, K12>(t, n, mod, mask); }
        r = gf_mul<SMALL_N, SPARSE4, K12>(t, r, n, mod, mask);
        k <<= 1;
        if ((e >> bit) & 1) {
            r = gf_mul<SMALL_N, SPARSE4, K12>(gf_sqr<SMALL_N, SPARSE4, K12>(r, n, mod, mask), a, n,
                                              mod, mask);
            k += 1;
        }
    }
    return gf_sqr<SMALL_N, SPARSE4, K12>(r, n, mod, mask);
}

/* sqrt(p) = p^(2^(n-1)) in GF(2^n), used only for the rare u == 0 doubling case */
template <bool SMALL_N, bool SPARSE4 = false, bool K12 = false>
__device__ __forceinline__ uint64_t gf_sqrt(uint64_t p, int n, uint64_t mod, uint64_t mask)
{
    uint64_t x = p;
    for (int q = 1; q < n; q++) { x = gf_sqr<SMALL_N, SPARSE4, K12>(x, n, mod, mask); }
    return x;
}

/* Divergence-free byte-table linear map (HT or V-syndrome) from shared memory */
__device__ __forceinline__ uint64_t apply_tab(const uint64_t *__restrict__ tab, uint64_t z, int nb)
{
    uint64_t r = 0ULL;
#pragma unroll 8
    for (int j = 0; j < 8; j++) {
        if (j < nb) { r ^= tab[j * 256 + ((z >> (8 * j)) & 255ULL)]; }
    }
    return r;
}

/* K31: LUT element type. For n <= 32 every field element fits in 32 bits, so
 * the HT/syndrome tables are stored as uint32 in global and shared memory:
 * half the smem footprint (lets the batch kernel reach 6 blocks/SM at
 * __launch_bounds__(128, 6)) and half the LUT read bandwidth. Wider fields
 * keep uint64. Every table entry is a reduced field element, hence < 2^n. */
template <bool SMALL_N> using tab_t = std::conditional_t<SMALL_N, uint32_t, uint64_t>;

__device__ __forceinline__ uint64_t apply_tab(const uint32_t *__restrict__ tab, uint64_t z, int nb)
{
    uint64_t r = 0ULL;
#pragma unroll 8
    for (int j = 0; j < 8; j++) {
        if (j < nb) { r ^= tab[j * 256 + ((z >> (8 * j)) & 255ULL)]; }
    }
    return r;
}

/* K43: compile-time-NB byte-table application. The runtime-nb loop above
 * unrolls to 8 predicated iterations; for nb = 4 (n29) iterations 4-7 and for
 * nb = 3 (n19/n23) iterations 3-7 issue with the predicate off and are pure
 * waste on an issue-bound kernel (the table region is the largest stall and
 * instruction bucket at the K42 HEAD). Templating NB makes the loop exact
 * straight-line code: NB byte-extractions + NB LDS + NB XORs, no per-iteration
 * predicate. Callers dispatch on the warp-uniform nb once per call. */
template <int NB>
__device__ __forceinline__ uint64_t apply_tab_static(const uint32_t *__restrict__ tab, uint64_t z)
{
    uint64_t r = 0ULL;
#pragma unroll
    for (int j = 0; j < NB; j++) {
        r ^= tab[j * 256 + ((z >> (8 * j)) & 255ULL)];
    }
    return r;
}

/* SMALL_N-templated dispatch: the SMALL_N path uses the uint32 tables and can
 * take the straight-line static versions (nb = ceil(n/8) <= 4 for n <= 32);
 * wider fields keep the conventional uint64 dynamic loop. nb is warp-uniform
 * so the switch adds no divergence. */
template <bool SMALL_N>
__device__ __forceinline__ uint64_t apply_tab_f(const tab_t<SMALL_N> *__restrict__ tab,
                                                uint64_t z, int nb)
{
    if constexpr (SMALL_N) {
        switch (nb) {
            case 1: return apply_tab_static<1>(tab, z);
            case 2: return apply_tab_static<2>(tab, z);
            case 3: return apply_tab_static<3>(tab, z);
            case 4: return apply_tab_static<4>(tab, z);
            default: return apply_tab(tab, z, nb);
        }
    } else {
        return apply_tab(tab, z, nb);
    }
}

/* --------------------------------------------------------------------------
 * K40: Frobenius-run tables for table-driven Itoh-Tsujii inversion.
 *
 * Every value in the inversion chain is a GF(2)-power of the running
 * accumulator, and each squaring run r -> r^(2^k) is the fixed GF(2)-linear
 * Frobenius map, so one byte-table application replaces k serial squarings.
 * The exponent e = n - 1 is data-independent, hence the run lengths are the
 * same for every inversion. The chain visits run lengths 1, k_1, k_2, ...
 * with k_{i+1} = 2*k_i + bit_i, strictly ascending, so the i-th loop
 * iteration always needs the i-th smallest table: the host builder
 * (pdp2ht_fr_tabs) packs one table per distinct run length in ascending
 * order and the kernel indexes it by loop iteration - no lookup map, no
 * dynamic indexing, nothing extra in registers. For n = 29 the runs are
 * {1, 3, 7, 14}: the chain becomes 6 table applications + 6 muls instead of
 * 28 serial squarings + 6 muls. Tables live in global memory and are read
 * through L1 (16 KB resident for n = 29), so shared memory and the 6
 * blocks/SM occupancy of K31 are untouched. SMALL_N only: wider fields keep
 * the conventional chain.
 * -------------------------------------------------------------------------- */

/* Divergence-free byte-table linear map from the (L1-cached) global Frobenius
 * tables. Same layout as the HT/syndrome tables: entry [j * 256 + byte] of
 * table k holds the XOR of the contributions of the bits b set in byte j of
 * the input, i.e. the map z -> z^(2^k). */
__device__ __forceinline__ uint64_t apply_fr_tab(const uint32_t *__restrict__ tab, uint64_t z,
                                                 int nb)
{
    uint64_t r = 0ULL;
#pragma unroll 8
    for (int j = 0; j < 8; j++) {
        if (j < nb) { r ^= (uint64_t)__ldg(tab + j * 256 + ((z >> (8 * j)) & 255ULL)); }
    }
    return r;
}

/* K43: compile-time-NB Frobenius-run table application (same lever as
 * apply_tab_static above; the inversion chain calls this 6x per n29
 * inversion). nb is warp-uniform. */
template <int NB>
__device__ __forceinline__ uint64_t apply_fr_tab_static(const uint32_t *__restrict__ tab,
                                                        uint64_t z)
{
    uint64_t r = 0ULL;
#pragma unroll
    for (int j = 0; j < NB; j++) {
        r ^= (uint64_t)__ldg(tab + j * 256 + ((z >> (8 * j)) & 255ULL));
    }
    return r;
}

__device__ __forceinline__ uint64_t apply_fr_tab_f(const uint32_t *__restrict__ tab, uint64_t z,
                                                   int nb)
{
    switch (nb) {
        case 1: return apply_fr_tab_static<1>(tab, z);
        case 2: return apply_fr_tab_static<2>(tab, z);
        case 3: return apply_fr_tab_static<3>(tab, z);
        case 4: return apply_fr_tab_static<4>(tab, z);
        default: return apply_fr_tab(tab, z, nb);
    }
}

/* Table-driven Itoh-Tsujii inversion; same exponentiation graph (and hence
 * bit-identical result) as gf_inv, with each squaring run replaced by one
 * apply_fr_tab. fr_tab points at the compact table buffer built by
 * pdp2ht_fr_tabs: table i implements z -> z^(2^(runs[i])) with runs[] the
 * distinct run lengths in ascending order. Run length 1 (the conditional and
 * final squarings) is always table 0; the run visited in loop iteration i
 * is always runs[i]. */
template <bool SMALL_N, bool SPARSE4 = false, bool K12 = false>
__device__ __forceinline__ uint64_t gf_inv_frob(uint64_t a, int n, uint64_t mod, uint64_t mask,
                                                int nb, const uint32_t *__restrict__ fr_tab)
{
    if (!a) return 0ULL;
    int e = n - 1;
    int top = 31 - __clz(e);
    const uint32_t *t1 = fr_tab; /* run length 1 -> table 0 */
    uint64_t r = a;
    for (int bit = top - 1; bit >= 0; bit--) {
        uint64_t t = apply_fr_tab_f(fr_tab + (top - 1 - bit) * (nb * 256), r, nb);
        r = gf_mul<SMALL_N, SPARSE4, K12>(t, r, n, mod, mask);
        if ((e >> bit) & 1) {
            /* conditional squaring: run length 1 -> the T_1 table */
            r = gf_mul<SMALL_N, SPARSE4, K12>(apply_fr_tab_f(t1, r, nb), a, n, mod, mask);
        }
    }
    return apply_fr_tab_f(t1, r, nb);
}

/* --------------------------------------------------------------------------
 * 32-lane warp-batched Montgomery inversion (zero shared/local memory)
 * Every lane supplies a non-zero `val` (callers replace 0 with 1).
 * -------------------------------------------------------------------------- */
template <bool SMALL_N, bool SPARSE4 = false, bool K12 = false>
__device__ __forceinline__ uint64_t warp_batch_inv(uint64_t val, int lane, int n, uint64_t mod,
                                                   uint64_t mask)
{
    uint64_t pre = val;
#pragma unroll
    for (int offset = 1; offset < 32; offset <<= 1) {
        uint64_t up = __shfl_up_sync(0xffffffffu, pre, offset);
        if (lane >= offset) { pre = gf_mul<SMALL_N, SPARSE4, K12>(pre, up, n, mod, mask); }
    }
    uint64_t pre_excl = __shfl_up_sync(0xffffffffu, pre, 1);
    if (lane == 0) pre_excl = 1ULL;

    uint64_t suf = val;
#pragma unroll
    for (int offset = 1; offset < 32; offset <<= 1) {
        uint64_t dn = __shfl_down_sync(0xffffffffu, suf, offset);
        if (lane + offset < 32) { suf = gf_mul<SMALL_N, SPARSE4, K12>(suf, dn, n, mod, mask); }
    }
    uint64_t suf_excl = __shfl_down_sync(0xffffffffu, suf, 1);
    if (lane == 31) suf_excl = 1ULL;

    uint64_t inv_all = 0ULL;
    if (lane == 31) { inv_all = gf_inv<SMALL_N, SPARSE4, K12>(pre, n, mod, mask); }
    inv_all = __shfl_sync(0xffffffffu, inv_all, 31);

    uint64_t prod_other = gf_mul<SMALL_N, SPARSE4, K12>(pre_excl, suf_excl, n, mod, mask);
    return gf_mul<SMALL_N, SPARSE4, K12>(inv_all, prod_other, n, mod, mask);
}

/* Record a hit if output buffer is provided */
__device__ __forceinline__ void record_hit(uint32_t target_idx, uint32_t eps, uint64_t u,
                                           uint64_t x1, uint64_t x2, uint32_t *d_nhits,
                                           Pdp2htHit *d_hits, uint32_t max_hits)
{
    if (d_nhits) {
        uint32_t slot = atomicAdd(d_nhits, 1u);
        if (d_hits && slot < max_hits) {
            d_hits[slot].target_idx = target_idx;
            d_hits[slot].eps = eps;
            d_hits[slot].u = u;
            d_hits[slot].x1 = x1;
            d_hits[slot].x2 = x2;
        }
    }
}

/* Check one non-zero candidate (u, p, inv_u2); returns 1 on hit, 0 otherwise */
template <bool SMALL_N, bool SPARSE4 = false, bool K12 = false>
__device__ __forceinline__ uint32_t test_nonzero_candidate(
    uint64_t u, uint64_t p, uint64_t inv_u2, int n, uint64_t mod, uint64_t mask, int nb,
    const tab_t<SMALL_N> *__restrict__ s_ht, const tab_t<SMALL_N> *__restrict__ s_syn,
    uint64_t trmask, uint32_t target_idx, uint32_t eps, uint32_t *d_nhits, Pdp2htHit *d_hits,
    uint32_t max_hits)
{
    uint64_t z = gf_mul<SMALL_N, SPARSE4, K12>(p, inv_u2, n, mod, mask);
    if (__popcll(z & trmask) & 1) return 0u;
    uint64_t X = gf_mul<SMALL_N, SPARSE4, K12>(u, apply_tab_f<SMALL_N>(s_ht, z, nb), n, mod, mask);
    if (apply_tab_f<SMALL_N>(s_syn, X, nb)) return 0u;
    uint64_t Y = X ^ u;
    uint64_t x1 = (X <= Y) ? X : Y;
    uint64_t x2 = (X <= Y) ? Y : X;
    record_hit(target_idx, eps, u, x1, x2, d_nhits, d_hits, max_hits);
    return 1u;
}

/* Check doubling case u == 0; returns 1 on hit, 0 otherwise */
template <bool SMALL_N, bool SPARSE4 = false, bool K12 = false>
__device__ __forceinline__ uint32_t test_zero_candidate(uint64_t p, int n, uint64_t mod,
                                                        uint64_t mask, int nb,
                                                        const tab_t<SMALL_N> *__restrict__ s_syn,
                                                        uint32_t target_idx, uint32_t eps,
                                                        uint32_t *d_nhits, Pdp2htHit *d_hits,
                                                        uint32_t max_hits)
{
    uint64_t X = gf_sqrt<SMALL_N, SPARSE4, K12>(p, n, mod, mask);
    if (X && !apply_tab_f<SMALL_N>(s_syn, X, nb)) {
        record_hit(target_idx, eps, 0ULL, X, X, d_nhits, d_hits, max_hits);
        return 1u;
    }
    return 0u;
}

/* --------------------------------------------------------------------------
 * Core per-lane Gray-code sweep of 2^sub_d states with warp-batched inversion.
 * Every lane in the warp MUST enter this function with the same `sub_d`.
 * If `sub_d >= 3`: 8-element register-blocked Gray-code sweep + warp_batch_inv
 * (effective B = 256 per gf_inv, zero local memory).
 * Returns the number of hits found by THIS lane.
 * -------------------------------------------------------------------------- */
template <bool SMALL_N, bool SPARSE4 = false, bool K12 = false>
__device__ __forceinline__ uint32_t sweep_subcube_warp(
    int sub_d, bool active, uint64_t u, uint64_t p, uint64_t s, const uint64_t *__restrict__ s_f,
    const uint64_t *__restrict__ s_pk, const uint64_t *__restrict__ s_sk,
    const tab_t<SMALL_N> *__restrict__ s_ht, const tab_t<SMALL_N> *__restrict__ s_syn, int n,
    uint64_t mod, uint64_t mask, int nb, uint64_t trmask, int lane, uint32_t target_idx,
    uint32_t eps, uint32_t *d_nhits, Pdp2htHit *d_hits, uint32_t max_hits)
{
    uint32_t local_hits = 0u;

    if (sub_d < 3) {
        int steps = 1 << sub_d;
        for (int i = 0; i < steps; i++) {
            if (active && i > 0) {
                int k = __ffs(i) - 1;
                u ^= s_f[k];
                p ^= s_pk[k];
                s ^= s_sk[k];
            }
            bool do_inv = active && (u != 0ULL);
            if (active && u == 0ULL) {
                local_hits += test_zero_candidate<SMALL_N, SPARSE4, K12>(
                    p, n, mod, mask, nb, s_syn, target_idx, eps, d_nhits, d_hits, max_hits);
            }
            /* K29: per-lane inversion. For steps <= 4 the batch trick
             * amortizes one serial gf_inv (34 field ops at 1/32 lane
             * utilization) over only 32*steps states while costing 12 extra
             * parallel muls + 12 shfls; a direct per-lane gf_inv is the
             * same 34 field ops at full lane utilization (34 vs ~48
             * op-groups per 32 inverses). inv(1) == 1 for inactive lanes,
             * matching warp_batch_inv's val=1 contract bit-for-bit (s == 0
             * only when u == 0 since s = u^2 under the Gray-code flips).
             * The sub_d >= 3 blocked path keeps warp_batch_inv: there one
             * batch call serves 8 states per lane (B_eff = 256). */
            uint64_t inv_s = gf_inv<SMALL_N, SPARSE4, K12>(do_inv ? s : 1ULL, n, mod, mask);
            if (do_inv) {
                local_hits += test_nonzero_candidate<SMALL_N, SPARSE4, K12>(
                    u, p, inv_s, n, mod, mask, nb, s_ht, s_syn, trmask, target_idx, eps, d_nhits,
                    d_hits, max_hits);
            }
        }
        return local_hits;
    }

    /* sub_d >= 3: cache lowest 3 basis vectors in registers */
    const uint64_t f0 = s_f[0], f1 = s_f[1], f2 = s_f[2];
    const uint64_t pk0 = s_pk[0], pk1 = s_pk[1], pk2 = s_pk[2];
    const uint64_t sk0 = s_sk[0], sk1 = s_sk[1], sk2 = s_sk[2];

    const uint64_t n_per_lane = 1ULL << sub_d;

    for (uint64_t base = 0; base < n_per_lane; base += 8ULL) {
        /* Forward pass: j = 0..7 in Gray-code order (flips: -, 0, 1, 0, 2, 0, 1, 0) */
        uint64_t pre0, pre1, pre2, pre3, pre4, pre5, pre6, pre7;

        /* j = 0 */
        if (active && u == 0ULL) {
            local_hits += test_zero_candidate<SMALL_N, SPARSE4, K12>(
                p, n, mod, mask, nb, s_syn, target_idx, eps, d_nhits, d_hits, max_hits);
        }
        pre0 = (active && u) ? s : 1ULL;

        /* j = 1: flip 0 */
        u ^= f0;
        p ^= pk0;
        s ^= sk0;
        if (active && u == 0ULL) {
            local_hits += test_zero_candidate<SMALL_N, SPARSE4, K12>(
                p, n, mod, mask, nb, s_syn, target_idx, eps, d_nhits, d_hits, max_hits);
        }
        pre1 = (active && u) ? gf_mul<SMALL_N, SPARSE4, K12>(pre0, s, n, mod, mask) : pre0;

        /* j = 2: flip 1 */
        u ^= f1;
        p ^= pk1;
        s ^= sk1;
        if (active && u == 0ULL) {
            local_hits += test_zero_candidate<SMALL_N, SPARSE4, K12>(
                p, n, mod, mask, nb, s_syn, target_idx, eps, d_nhits, d_hits, max_hits);
        }
        pre2 = (active && u) ? gf_mul<SMALL_N, SPARSE4, K12>(pre1, s, n, mod, mask) : pre1;

        /* j = 3: flip 0 */
        u ^= f0;
        p ^= pk0;
        s ^= sk0;
        if (active && u == 0ULL) {
            local_hits += test_zero_candidate<SMALL_N, SPARSE4, K12>(
                p, n, mod, mask, nb, s_syn, target_idx, eps, d_nhits, d_hits, max_hits);
        }
        pre3 = (active && u) ? gf_mul<SMALL_N, SPARSE4, K12>(pre2, s, n, mod, mask) : pre2;

        /* j = 4: flip 2 */
        u ^= f2;
        p ^= pk2;
        s ^= sk2;
        if (active && u == 0ULL) {
            local_hits += test_zero_candidate<SMALL_N, SPARSE4, K12>(
                p, n, mod, mask, nb, s_syn, target_idx, eps, d_nhits, d_hits, max_hits);
        }
        pre4 = (active && u) ? gf_mul<SMALL_N, SPARSE4, K12>(pre3, s, n, mod, mask) : pre3;

        /* j = 5: flip 0 */
        u ^= f0;
        p ^= pk0;
        s ^= sk0;
        if (active && u == 0ULL) {
            local_hits += test_zero_candidate<SMALL_N, SPARSE4, K12>(
                p, n, mod, mask, nb, s_syn, target_idx, eps, d_nhits, d_hits, max_hits);
        }
        pre5 = (active && u) ? gf_mul<SMALL_N, SPARSE4, K12>(pre4, s, n, mod, mask) : pre4;

        /* j = 6: flip 1 */
        u ^= f1;
        p ^= pk1;
        s ^= sk1;
        if (active && u == 0ULL) {
            local_hits += test_zero_candidate<SMALL_N, SPARSE4, K12>(
                p, n, mod, mask, nb, s_syn, target_idx, eps, d_nhits, d_hits, max_hits);
        }
        pre6 = (active && u) ? gf_mul<SMALL_N, SPARSE4, K12>(pre5, s, n, mod, mask) : pre5;

        /* j = 7: flip 0 */
        u ^= f0;
        p ^= pk0;
        s ^= sk0;
        if (active && u == 0ULL) {
            local_hits += test_zero_candidate<SMALL_N, SPARSE4, K12>(
                p, n, mod, mask, nb, s_syn, target_idx, eps, d_nhits, d_hits, max_hits);
        }
        pre7 = (active && u) ? gf_mul<SMALL_N, SPARSE4, K12>(pre6, s, n, mod, mask) : pre6;

        /* Warp-batched inversion of pre7 across all 32 lanes (B_eff = 256) */
        uint64_t inv = warp_batch_inv<SMALL_N, SPARSE4, K12>(pre7, lane, n, mod, mask);

        /* Backward pass: j = 7..0, unwinding inv and stepping Gray code backward */
        /* j = 7 */
        if (active && u) {
            uint64_t invj = gf_mul<SMALL_N, SPARSE4, K12>(inv, pre6, n, mod, mask);
            inv = gf_mul<SMALL_N, SPARSE4, K12>(inv, s, n, mod, mask);
            local_hits += test_nonzero_candidate<SMALL_N, SPARSE4, K12>(
                u, p, invj, n, mod, mask, nb, s_ht, s_syn, trmask, target_idx, eps, d_nhits, d_hits,
                max_hits);
        }

        /* j = 6: undo flip 0 */
        u ^= f0;
        p ^= pk0;
        s ^= sk0;
        if (active && u) {
            uint64_t invj = gf_mul<SMALL_N, SPARSE4, K12>(inv, pre5, n, mod, mask);
            inv = gf_mul<SMALL_N, SPARSE4, K12>(inv, s, n, mod, mask);
            local_hits += test_nonzero_candidate<SMALL_N, SPARSE4, K12>(
                u, p, invj, n, mod, mask, nb, s_ht, s_syn, trmask, target_idx, eps, d_nhits, d_hits,
                max_hits);
        }

        /* j = 5: undo flip 1 */
        u ^= f1;
        p ^= pk1;
        s ^= sk1;
        if (active && u) {
            uint64_t invj = gf_mul<SMALL_N, SPARSE4, K12>(inv, pre4, n, mod, mask);
            inv = gf_mul<SMALL_N, SPARSE4, K12>(inv, s, n, mod, mask);
            local_hits += test_nonzero_candidate<SMALL_N, SPARSE4, K12>(
                u, p, invj, n, mod, mask, nb, s_ht, s_syn, trmask, target_idx, eps, d_nhits, d_hits,
                max_hits);
        }

        /* j = 4: undo flip 0 */
        u ^= f0;
        p ^= pk0;
        s ^= sk0;
        if (active && u) {
            uint64_t invj = gf_mul<SMALL_N, SPARSE4, K12>(inv, pre3, n, mod, mask);
            inv = gf_mul<SMALL_N, SPARSE4, K12>(inv, s, n, mod, mask);
            local_hits += test_nonzero_candidate<SMALL_N, SPARSE4, K12>(
                u, p, invj, n, mod, mask, nb, s_ht, s_syn, trmask, target_idx, eps, d_nhits, d_hits,
                max_hits);
        }

        /* j = 3: undo flip 2 */
        u ^= f2;
        p ^= pk2;
        s ^= sk2;
        if (active && u) {
            uint64_t invj = gf_mul<SMALL_N, SPARSE4, K12>(inv, pre2, n, mod, mask);
            inv = gf_mul<SMALL_N, SPARSE4, K12>(inv, s, n, mod, mask);
            local_hits += test_nonzero_candidate<SMALL_N, SPARSE4, K12>(
                u, p, invj, n, mod, mask, nb, s_ht, s_syn, trmask, target_idx, eps, d_nhits, d_hits,
                max_hits);
        }

        /* j = 2: undo flip 0 */
        u ^= f0;
        p ^= pk0;
        s ^= sk0;
        if (active && u) {
            uint64_t invj = gf_mul<SMALL_N, SPARSE4, K12>(inv, pre1, n, mod, mask);
            inv = gf_mul<SMALL_N, SPARSE4, K12>(inv, s, n, mod, mask);
            local_hits += test_nonzero_candidate<SMALL_N, SPARSE4, K12>(
                u, p, invj, n, mod, mask, nb, s_ht, s_syn, trmask, target_idx, eps, d_nhits, d_hits,
                max_hits);
        }

        /* j = 1: undo flip 1 */
        u ^= f1;
        p ^= pk1;
        s ^= sk1;
        if (active && u) {
            uint64_t invj = gf_mul<SMALL_N, SPARSE4, K12>(inv, pre0, n, mod, mask);
            inv = gf_mul<SMALL_N, SPARSE4, K12>(inv, s, n, mod, mask);
            local_hits += test_nonzero_candidate<SMALL_N, SPARSE4, K12>(
                u, p, invj, n, mod, mask, nb, s_ht, s_syn, trmask, target_idx, eps, d_nhits, d_hits,
                max_hits);
        }

        /* j = 0: undo flip 0 -> back at gray(base) */
        u ^= f0;
        p ^= pk0;
        s ^= sk0;
        if (active && u) {
            local_hits += test_nonzero_candidate<SMALL_N, SPARSE4, K12>(
                u, p, inv, n, mod, mask, nb, s_ht, s_syn, trmask, target_idx, eps, d_nhits, d_hits,
                max_hits);
        }

        /* Advance from gray(base) to gray(base + 8): flip bit 2 and bit ctz(base + 8) */
        uint64_t next_base = base + 8ULL;
        if (next_base < n_per_lane) {
            int k_next = __ffsll((long long)next_base) - 1;
            u ^= f2 ^ s_f[k_next];
            p ^= pk2 ^ s_pk[k_next];
            s ^= sk2 ^ s_sk[k_next];
        }
    }

    return local_hits;
}

/* --------------------------------------------------------------------------
 * K30: paired-eps sweep of 2^sub_d states (sub_d < 3) with batched
 * inversion. The Gray-code basis (s_f, s_pk, s_sk) is eps-independent, so
 * with both eps solved up front each lane holds one state per eps and the
 * two per-lane gf_inv chains (2 x 34 field ops) collapse to one Montgomery
 * pair: inv(sA*sB) + 2 muls = 36 field ops. Bit-exact because s^(2^n) = s
 * gives (sA*sB)^(2^n-2) * sB = sA^(2^n-2) exactly for sB != 0; when either
 * u == 0 (t == 0 collapses the trick, ~2^-n per state) the lane falls back
 * to a per-eps gf_inv. Inactive lanes return 0, matching the sub_d < 3
 * contract of sweep_subcube_warp (inv(1) == 1 was never observed).
 * Returns the number of hits found by THIS lane, eps 0 then eps 1.
 * -------------------------------------------------------------------------- */
template <bool SMALL_N, bool SPARSE4 = false, bool K12 = false>
__device__ __forceinline__ uint32_t sweep_subcube_warp_pair(
    int sub_d, bool active, uint64_t uA, uint64_t pA, uint64_t sA, uint64_t uB, uint64_t pB,
    uint64_t sB, const uint64_t *__restrict__ s_f, const uint64_t *__restrict__ s_pk,
    const uint64_t *__restrict__ s_sk, const tab_t<SMALL_N> *__restrict__ s_ht,
    const tab_t<SMALL_N> *__restrict__ s_syn, int n, uint64_t mod, uint64_t mask, int nb,
    uint64_t trmask, uint32_t target_idx, uint32_t *d_nhits, Pdp2htHit *d_hits, uint32_t max_hits,
    const uint32_t *__restrict__ d_fr)
{
    if (!active) return 0u;
    uint32_t local_hits = 0u;
    int steps = 1 << sub_d;
    for (int i = 0; i < steps; i++) {
        if (i > 0) {
            int k = __ffs(i) - 1;
            uA ^= s_f[k];
            pA ^= s_pk[k];
            sA ^= s_sk[k];
            uB ^= s_f[k];
            pB ^= s_pk[k];
            sB ^= s_sk[k];
        }
        bool nzA = (uA != 0ULL);
        bool nzB = (uB != 0ULL);
        uint64_t inv_sA, inv_sB;
        if (nzA && nzB) {
            uint64_t t = gf_mul<SMALL_N, SPARSE4, K12>(sA, sB, n, mod, mask);
            /* K40: table-driven inversion on the SMALL_N hot path */
            if constexpr (SMALL_N) {
                uint64_t inv_t = gf_inv_frob<SMALL_N, SPARSE4, K12>(t, n, mod, mask, nb, d_fr);
                inv_sA = gf_mul<SMALL_N, SPARSE4, K12>(inv_t, sB, n, mod, mask);
                inv_sB = gf_mul<SMALL_N, SPARSE4, K12>(inv_t, sA, n, mod, mask);
            } else {
                uint64_t inv_t = gf_inv<SMALL_N, SPARSE4, K12>(t, n, mod, mask);
                inv_sA = gf_mul<SMALL_N, SPARSE4, K12>(inv_t, sB, n, mod, mask);
                inv_sB = gf_mul<SMALL_N, SPARSE4, K12>(inv_t, sA, n, mod, mask);
            }
        } else if constexpr (SMALL_N) {
            inv_sA = nzA ? gf_inv_frob<SMALL_N, SPARSE4, K12>(sA, n, mod, mask, nb, d_fr) : 1ULL;
            inv_sB = nzB ? gf_inv_frob<SMALL_N, SPARSE4, K12>(sB, n, mod, mask, nb, d_fr) : 1ULL;
        } else {
            inv_sA = nzA ? gf_inv<SMALL_N, SPARSE4, K12>(sA, n, mod, mask) : 1ULL;
            inv_sB = nzB ? gf_inv<SMALL_N, SPARSE4, K12>(sB, n, mod, mask) : 1ULL;
        }
        if (nzA) {
            local_hits += test_nonzero_candidate<SMALL_N, SPARSE4, K12>(
                uA, pA, inv_sA, n, mod, mask, nb, s_ht, s_syn, trmask, target_idx, 0u, d_nhits,
                d_hits, max_hits);
        } else {
            local_hits += test_zero_candidate<SMALL_N, SPARSE4, K12>(
                pA, n, mod, mask, nb, s_syn, target_idx, 0u, d_nhits, d_hits, max_hits);
        }
        if (nzB) {
            local_hits += test_nonzero_candidate<SMALL_N, SPARSE4, K12>(
                uB, pB, inv_sB, n, mod, mask, nb, s_ht, s_syn, trmask, target_idx, 1u, d_nhits,
                d_hits, max_hits);
        } else {
            local_hits += test_zero_candidate<SMALL_N, SPARSE4, K12>(
                pB, n, mod, mask, nb, s_syn, target_idx, 1u, d_nhits, d_hits, max_hits);
        }
    }
    return local_hits;
}

/* K32: parallel pre-pass for the batch kernel's step-1 inversion. The batch
 * kernel inverts each target's S with Itoh-Tsujii on lane 0 only, leaving the
 * other 31 lanes idle for the whole ~7k-cycle chain (19.9% of the n=29
 * per-target budget, measured at K31 HEAD). This kernel spreads one inversion
 * per thread across the whole machine, so the batch kernel just reads the
 * result from d_inv_S. Same template dispatch (and therefore the same
 * gf_inv) as the batch kernel, so inv_S - and every downstream value - is
 * bit-identical to the in-kernel computation. */
template <bool SMALL_N, bool SPARSE4 = false, bool K12 = false>
__global__ void pdp2ht_inv_precompute_kernel(uint64_t *__restrict__ d_inv,
                                             const uint64_t *__restrict__ d_S, int count, int n,
                                             uint64_t mod, uint64_t mask)
{
    int it = blockIdx.x * blockDim.x + threadIdx.x;
    const int stride = gridDim.x * blockDim.x;
    for (; it < count; it += stride) {
        d_inv[it] = gf_inv<SMALL_N, SPARSE4, K12>(d_S[it], n, mod, mask);
    }
}

/* ==========================================================================
 * Mode A: Batch-of-targets kernel (1 warp per target S)
 * Dynamic shared memory: 2 * nb * 256 entries of the HT & syn LUTs — uint32
 * for n <= 32 (K31), uint64 otherwise — plus a per-warp workspace tail
 * (rowm, cols/pm, sub f/pk/sk) and the factor-base metadata (basis, ht_sq, checks), all sized by l
 * and nchk instead of 64 / PDP2HT_MAX_D. The batch kernel therefore carries zero static shared
 * memory, and the tail shrinks with l: at l=12, nchk=6 it is (18*12 + 5*6) * 8 = 1,968 B. Occupancy
 * tuning: pdp2ht_launch_batch caps the grid at a persistent size (sm_count *
 * cudaOccupancyMaxActiveBlocksPerMultiprocessor). K31 halves the LUT footprint: at n=29 the block
 * is now 8,192 + 1,968 + 1,024 = 11,184 B, and __launch_bounds__(128, 6) with the 80-register gated
 * (K12/SPARSE4) codegen reaches 6 blocks/SM (24 warps, 6 warps/scheduler) vs 5 before: 65,536 /
 * (128 * 80) = 6.4 and 6 * 11,184 = 67,104 <= 102,400 B/SM. The ungated generic instantiation
 * spills ~40 B under the tighter register bound; it is off the suite's hot path (n19/23/29 all take
 * gated paths) and stays bit-exact. History: the 5-block layout was 16,384 + 1,968 + 1,024 = 19,376
 * B/block (1.08x over 4 blocks/SM; isolated ncu on n=29 l=12: 182.66 -> 165.12 us, grid 328 ->
 * 410).
 * ========================================================================== */
template <bool SMALL_N, bool SPARSE4 = false, bool K12 = false>
__global__ void __launch_bounds__(PDP2HT_WARPS_PER_BLOCK * 32, 6)
    pdp2ht_batch_kernel_impl(int n, uint64_t mod, int l, const uint64_t *__restrict__ d_basis,
                             const uint64_t *__restrict__ d_ht_sq,
                             const uint64_t *__restrict__ d_checks, int nchk, uint64_t trrow,
                             uint64_t sqrt_b, const tab_t<SMALL_N> *__restrict__ d_ht_tab,
                             const tab_t<SMALL_N> *__restrict__ d_syn_tab, uint64_t trmask,
                             const uint64_t *__restrict__ d_Ss, int count,
                             const uint64_t *__restrict__ d_inv_S,
                             uint32_t *__restrict__ d_hits_count,
                             uint64_t *__restrict__ d_cand_count, uint32_t *__restrict__ d_nhits,
                             Pdp2htHit *__restrict__ d_hits, uint32_t max_hits,
                             const uint32_t *__restrict__ d_fr)
{
    const int nb = (n + 7) >> 3;
    const uint64_t mask = (n == 64) ? ~0ULL : ((1ULL << n) - 1ULL);
    const int tid = threadIdx.x;
    const int warp_in_block = tid >> 5;
    const int lane = tid & 31;
    const int tab_entries = nb * 256;

    extern __shared__ uint64_t s_dyn[];
    /* K31: the LUTs are tab_t<SMALL_N> (uint32 for n <= 32). The tail starts
     * immediately after the two LUTs: 2*nb*256 uint32 = nb*1024 bytes, so the
     * uint64 tail keeps its 8-byte alignment for every nb. */
    tab_t<SMALL_N> *s_ht = reinterpret_cast<tab_t<SMALL_N> *>(s_dyn);
    tab_t<SMALL_N> *s_syn = s_ht + tab_entries;

    /* Per-warp workspace tail + metadata, sized by l/nchk. Every offset
     * within the tail is a whole uint64_t element, so 8-byte alignment holds
     * throughout. cols and pm share one l-entry region per warp exactly as
     * the old union did: cols[j] is live only in Step 3, pm only in Step 4's
     * RREF, and sub is written after pm is dead. */
    uint64_t *s_rowm = reinterpret_cast<uint64_t *>(s_syn + tab_entries); /* [WARPS * nchk] */
    uint64_t *s_cols = s_rowm + PDP2HT_WARPS_PER_BLOCK * nchk; /* [WARPS * l] */
    uint64_t *s_subf = s_cols + PDP2HT_WARPS_PER_BLOCK * l;
    uint64_t *s_subpk = s_subf + PDP2HT_WARPS_PER_BLOCK * l;
    uint64_t *s_subsk = s_subpk + PDP2HT_WARPS_PER_BLOCK * l;
    uint64_t *s_basis = s_subsk + PDP2HT_WARPS_PER_BLOCK * l; /* [l] */
    uint64_t *s_ht_sq = s_basis + l;                          /* [l] */
    uint64_t *s_checks = s_ht_sq + l;                         /* [nchk] */

    /* Cooperatively load LUTs and factor-base metadata into shared memory */
    for (int i = tid; i < tab_entries; i += blockDim.x) {
        s_ht[i] = d_ht_tab[i];
        s_syn[i] = d_syn_tab[i];
    }
    if (tid < l) {
        s_basis[tid] = d_basis[tid];
        s_ht_sq[tid] = d_ht_sq[tid];
    }
    if (tid < nchk) { s_checks[tid] = d_checks[tid]; }
    __syncthreads();

    uint64_t *rowm = s_rowm + warp_in_block * nchk;
    uint64_t *cols = s_cols + warp_in_block * l; /* doubles as pm in Step 4 */
    uint64_t *sub_f = s_subf + warp_in_block * l;
    uint64_t *sub_pk = s_subpk + warp_in_block * l;
    uint64_t *sub_sk = s_subsk + warp_in_block * l;
    const int global_warp = blockIdx.x * PDP2HT_WARPS_PER_BLOCK + warp_in_block;
    const int total_warps = gridDim.x * PDP2HT_WARPS_PER_BLOCK;

    for (int it = global_warp; it < count; it += total_warps) {
        uint64_t S = d_Ss[it];

        /* Step 1: c0 = sqrt_b / S, cst = S * HT(c0^2), tr_rhs = Tr(c0) */
        uint64_t c0 = 0ULL, cst = 0ULL;
        int tr_rhs = 0;
        if (lane == 0) {
            /* K32: inv_S comes from the parallel pre-pass (d_inv_S) when the
             * launcher provided one; otherwise fall back to the in-kernel
             * Itoh-Tsujii chain. Both paths are the same gf_inv, so the
             * result is bit-identical. */
            uint64_t inv_S = d_inv_S ? d_inv_S[it] : gf_inv<SMALL_N, SPARSE4, K12>(S, n, mod, mask);
            c0 = gf_mul<SMALL_N, SPARSE4, K12>(sqrt_b, inv_S, n, mod, mask);
            uint64_t c0_sq = gf_sqr<SMALL_N, SPARSE4, K12>(c0, n, mod, mask);
            cst = gf_mul<SMALL_N, SPARSE4, K12>(S, apply_tab_f<SMALL_N>(s_ht, c0_sq, nb), n, mod, mask);
            tr_rhs = __popcll(c0 & trmask) & 1;
        }
        c0 = __shfl_sync(0xffffffffu, c0, 0);
        cst = __shfl_sync(0xffffffffu, cst, 0);
        tr_rhs = __shfl_sync(0xffffffffu, tr_rhs, 0);

        /* Step 2: cols[j] = S * ht_sq[j] in parallel across warp */
        for (int j = lane; j < l; j += 32) {
            cols[j] = gf_mul<SMALL_N, SPARSE4, K12>(S, s_ht_sq[j], n, mod, mask);
        }
        __syncwarp();

        /* Step 3: build parity-check rows rowm[c], rhs0_mask, rhsS_mask in parallel */
        uint64_t my_rhs0 = 0ULL, my_rhsS = 0ULL;
        for (int c = lane; c < nchk; c += 32) {
            uint64_t chk = s_checks[c];
            uint64_t m = 0ULL;
            /* K48: under SMALL_N (n <= 32) cols[j], cst and S are field
             * elements (< 2^n <= 2^32) and chk's high bits never survive the
             * AND, so every parity here reduces to a 32-bit popcount:
             * __popcll(x) & 1 == __popc((uint32_t)x) & 1 for all x < 2^32.
             * The compiler expands 64-bit parity into a multi-instruction
             * LOP3/SHF fold tree per column; native 32-bit POPC is one
             * instruction. The l <= 32 test is warp-uniform (l is a kernel
             * argument) and SMALL_N is a template constant, so the branch
             * folds away for the n = 64 instantiation; the serial l > 32
             * path keeps the verbatim 64-bit code below. */
            if (SMALL_N && l <= 32) {
                uint32_t chk32 = (uint32_t)chk;
                uint32_t m32 = 0u;
                for (int j = 0; j < l; j++) {
                    m32 |= (__popc(chk32 & (uint32_t)cols[j]) & 1u) << j;
                }
                rowm[c] = m32;
                if ((__popc(chk32 & (uint32_t)cst) & 1u) != 0) my_rhs0 |= (1ULL << c);
                if ((__popc(chk32 & (uint32_t)S) & 1u) != 0) my_rhsS |= (1ULL << c);
            } else {
                for (int j = 0; j < l; j++) { m |= (uint64_t)(__popcll(chk & cols[j]) & 1) << j; }
                rowm[c] = m;
                if (__popcll(chk & cst) & 1) my_rhs0 |= (1ULL << c);
                if (__popcll(chk & S) & 1) my_rhsS |= (1ULL << c);
            }
        }
/* Reduce rhs0 and rhsS bitmasks across warp */
#pragma unroll
        for (int offset = 16; offset > 0; offset >>= 1) {
            my_rhs0 |= __shfl_xor_sync(0xffffffffu, my_rhs0, offset);
            my_rhsS |= __shfl_xor_sync(0xffffffffu, my_rhsS, offset);
        }
        __syncwarp();

        uint32_t target_hits = 0u;
        uint64_t target_cands = 0ULL;

        /* Step 4: one reduced echelon form serves both eps values. The pivot
         * structure (m, cols, has_mask) is eps-independent -- rowm[], trrow and
         * the pivot choices never see eps -- so a single lane-0 pass carries
         * both RHS reductions r0/r1 in lockstep and yields pr_mask0/pr_mask1
         * and the inconsistency flags bad0/bad1. This halves the serial
         * setup work; the two residual spaces are then solved and swept
         * separately below. */
        int bad0 = 0, bad1 = 0;
        int d = 0;
        uint64_t has_mask = 0ULL;
        uint64_t pr_mask0 = 0ULL, pr_mask1 = 0ULL;
        /* K38: warp-cooperative RREF. The pivot structure is IDENTICAL to
         * the serial lane-0 algorithm below (same row order, same
         * highest-bit pivot, same reduction semantics, bit-exact), but the
         * two inner reduction loops run across all 32 lanes instead of lane
         * 0 alone -- the serial setup was 31.6% of the batch kernel's wall
         * time (K38 ablation) at 1-11 active threads/warp. Lane j owns
         * column j: the XOR-fold over the active pivots becomes two
         * independent redux.sync.xor.b32 instructions (one per 32-bit half
         * of the 64-bit fold), the r0/r1 rhs-bit folds are packed into one
         * redux, and the pivot-bit clear over the active rows becomes a
         * single ballot. Requires l <= 32 (one lane per column); wider
         * subcubes fall back to the serial path. All loop-carried state
         * (m, has_mask, pr_mask0/1, bad0/1) is warp-uniform by
         * construction, so no shfl broadcasts are needed inside the loop;
         * the post-loop broadcasts below remain as no-ops on this path.
         * The SMALL_N gate is required: with n > 32 the fold rows are full
         * 64-bit field elements, a pivot bit h >= 32 is possible, and a
         * 32-lane fold cannot cover columns 32..63 -- those instantiations
         * keep the serial path below. */
        if (SMALL_N && l <= 32) {
            /* K49: 32-bit data path. SMALL_N guarantees every field element
             * and derived row is < 2^n <= 2^32, and this gate keeps l <= 32,
             * so the whole loop-carried state fits in uint32: the pivot rows
             * m/ov/pmc, the masks has_mask/pr_mask0/pr_mask1 (built only from
             * bits h < l <= 32 and the 32-bit ballot), and hbit = 1<<h.
             * cols[]/rowm[] stay uint64 in shared memory -- their high halves
             * are provably zero (gf_mul SMALL_N masks to n bits; K48 stores
             * rowm zero-extended) -- so a 32-bit load reads the low word and
             * the zero-extending store is bit-identical. trrow is the pivot
             * row for c == nchk; the pre-existing cols[h] write requires
             * h < l, so trrow < 2^l <= 2^32 as well. The uint64 form made
             * the compiler emit 64-bit LOP3/SHF/SEL pairs (SEL.64,
             * SHF.L.U64.HI, LDCU.64, MOV.64) -- double ALU issue on this
             * issue-bound kernel; the 32-bit form halves those. h =
             * 63 - __clzll(m) == 31 - __clz(m) for 0 < m < 2^32. Bit-exact:
             * identical pivot structure and writes; the uint64 broadcast
             * variables are written once after the loop, high half zero.
             * K44: the two RHS bits are packed into the hi redux fold (chi);
             * cols[lane]'s zero high half is what made the old 64-bit form
             * safe, and is subsumed by the 32-bit form here. */
            uint32_t has32 = 0u, pm0 = 0u, pm1 = 0u;
            for (int c = 0; c <= nchk; c++) {
                uint32_t m = (c < nchk) ? (uint32_t)rowm[c] : (uint32_t)trrow;
                int r0 = (c < nchk) ? (int)((my_rhs0 >> c) & 1ULL) : tr_rhs;
                int r1 =
                    (c < nchk) ? (int)(((my_rhs0 >> c) & 1ULL) ^ ((my_rhsS >> c) & 1ULL)) : tr_rhs;
                uint32_t ov = m & has32;
                uint32_t ovj = (ov >> lane) & 1u;
                uint32_t clo = ovj ? (uint32_t)cols[lane] : 0u;
                uint32_t chi = ovj ? (((pm0 >> lane) & 1u) | (((pm1 >> lane) & 1u) << 1))
                                   : 0u;
                uint32_t flo, fhi;
                asm volatile("redux.sync.xor.b32 %0, %1, 0xffffffff;"
                             : "=r"(flo)
                             : "r"(clo));
                asm volatile("redux.sync.xor.b32 %0, %1, 0xffffffff;"
                             : "=r"(fhi)
                             : "r"(chi));
                m ^= flo;
                r0 ^= (int)(fhi & 1u);
                r1 ^= (int)((fhi >> 1) & 1u);
                if (!m) {
                    if (r0) bad0 = 1;
                    if (r1) bad1 = 1;
                    if (bad0 && bad1) break;
                    continue;
                }
                int h = 31 - __clz(m);
                uint32_t actj = (has32 >> lane) & 1u;
                uint32_t pmc = actj ? (uint32_t)cols[lane] : 0u;
                uint32_t flip = (actj && ((pmc >> h) & 1u)) ? 1u : 0u;
                uint32_t bmask = __ballot_sync(0xffffffffu, flip);
                if (bmask) {
                    if (flip) cols[lane] = pmc ^ m;
                    if (r0) pm0 ^= bmask;
                    if (r1) pm1 ^= bmask;
                }
                if (lane == h) cols[h] = m;
                /* K45: branchless pivot RHS update (32-bit form). r0/r1 are
                 * warp-uniform (my_rhs0 is shuffle-reduced before this loop),
                 * so compute hbit once and set bit h of each RHS mask to its
                 * bit with a select. Bit-exact: the base sets bit h of
                 * pr_mask0 to r0 (clears it when r0 == 0), the same for
                 * pr_mask1/r1, and sets has_mask bit h; this is the identical
                 * write, branch-free. */
                uint32_t hbit = 1u << h;
                pm0 = (pm0 & ~hbit) | (r0 ? hbit : 0u);
                pm1 = (pm1 & ~hbit) | (r1 ? hbit : 0u);
                has32 |= hbit;
            }
            has_mask = has32;
            pr_mask0 = pm0;
            pr_mask1 = pm1;
        } else {
            /* Serial fallback for l > 32 (lane j cannot own column j). */
            if (lane == 0) {
                for (int c = 0; c <= nchk; c++) {
                    uint64_t m = (c < nchk) ? rowm[c] : trrow;
                    int r0 = (c < nchk) ? (int)((my_rhs0 >> c) & 1ULL) : tr_rhs;
                    int r1 =
                        (c < nchk) ? (int)(((my_rhs0 >> c) & 1ULL) ^ ((my_rhsS >> c) & 1ULL)) : tr_rhs;
                    uint64_t ov = m & has_mask;
                    while (ov) {
                        int col = __ffsll((long long)ov) - 1;
                        ov &= ov - 1ULL;
                        m ^= cols[col];
                        r0 ^= (int)((pr_mask0 >> col) & 1ULL);
                        r1 ^= (int)((pr_mask1 >> col) & 1ULL);
                    }
                    if (!m) {
                        if (r0) bad0 = 1;
                        if (r1) bad1 = 1;
                        if (bad0 && bad1) break;
                        continue;
                    }
                    int h = 63 - __clzll((long long)m);
                    uint64_t act = has_mask;
                    while (act) {
                        int col = __ffsll((long long)act) - 1;
                        act &= act - 1ULL;
                        uint64_t pmc = cols[col];
                        if ((pmc >> h) & 1ULL) {
                            cols[col] = pmc ^ m;
                            if (r0) pr_mask0 ^= (1ULL << col);
                            if (r1) pr_mask1 ^= (1ULL << col);
                        }
                    }
                    cols[h] = m;
                    if (r0)
                        pr_mask0 |= (1ULL << h);
                    else
                        pr_mask0 &= ~(1ULL << h);
                    if (r1)
                        pr_mask1 |= (1ULL << h);
                    else
                        pr_mask1 &= ~(1ULL << h);
                    has_mask |= (1ULL << h);
                }
            }
        }
        bad0 = __shfl_sync(0xffffffffu, bad0, 0);
        bad1 = __shfl_sync(0xffffffffu, bad1, 0);
        if (bad0 && bad1) continue;

        has_mask = __shfl_sync(0xffffffffu, has_mask, 0);
        pr_mask0 = __shfl_sync(0xffffffffu, pr_mask0, 0);
        pr_mask1 = __shfl_sync(0xffffffffu, pr_mask1, 0);

        /* Extract u0 and free-variable basis vectors fe[0..d-1] */
        uint64_t l_mask = (l == 64) ? ~0ULL : ((1ULL << l) - 1ULL);
        uint64_t free_mask = l_mask & ~has_mask;
        d = __popcll(free_mask);

        /* Lane 0 computes u0, p0, s0; wait: compute f[k] before overwriting cols! */
        /* Each lane k < d extracts its free variable vector while cols is still intact */
        uint64_t my_fe0 = 0ULL, my_fe1 = 0ULL;
        if (lane < d) {
            /* K47: when l <= 32 every mask here (free_mask, has_mask, and the
             * fm/vec derived from them) has bits only below 32 -- pivot
             * columns h are < l and fv/col/j index bits < l -- so 32-bit
             * __ffs replaces the ~9-inst 64-bit __ffsll half-check sequence
             * (MOV/IADD.64/LOP3/ISETP/@!P0-LOP3/FLO/IADD/select) with a
             * single FLO.U32, bit-for-bit: __ffs and __ffsll agree on every
             * x < 2^32, including x == 0 (both return 0) and bit 31 (both
             * return 32). The branch is warp-uniform (l is kernel-uniform);
             * the l > 32 serial-RREF path, whose pivot columns can reach 63,
             * keeps the 64-bit code below. Copy 2 (lane+32 < d) is dead when
             * l <= 32 because d <= l <= 32, so it needs no fast path. */
            if (l <= 32) {
                uint32_t fm = (uint32_t)free_mask;
                for (int skip = 0; skip < lane; skip++) fm &= fm - 1u;
                int fv = __ffs((int)fm) - 1;
                uint32_t vec = 1u << fv;
                uint32_t act = (uint32_t)has_mask;
                while (act) {
                    int col = __ffs((int)act) - 1;
                    act &= act - 1u;
                    if ((cols[col] >> fv) & 1ULL) vec |= (1u << col);
                }
                while (vec) {
                    int j = __ffs((int)vec) - 1;
                    vec &= vec - 1u;
                    my_fe0 ^= s_basis[j];
                }
            } else {
                /* Find lane-th set bit of free_mask */
                uint64_t fm = free_mask;
                for (int skip = 0; skip < lane; skip++) fm &= fm - 1ULL;
                int fv = __ffsll((long long)fm) - 1;
                uint64_t vec = 1ULL << fv;
                uint64_t act = has_mask;
                while (act) {
                    int col = __ffsll((long long)act) - 1;
                    act &= act - 1ULL;
                    if ((cols[col] >> fv) & 1ULL) vec |= (1ULL << col);
                }
                while (vec) {
                    int j = __ffsll((long long)vec) - 1;
                    vec &= vec - 1ULL;
                    my_fe0 ^= s_basis[j];
                }
            }
        }
        if (lane + 32 < d) {
            uint64_t fm = free_mask;
            for (int skip = 0; skip < lane + 32; skip++) fm &= fm - 1ULL;
            int fv = __ffsll((long long)fm) - 1;
            uint64_t vec = 1ULL << fv;
            uint64_t act = has_mask;
            while (act) {
                int col = __ffsll((long long)act) - 1;
                act &= act - 1ULL;
                if ((cols[col] >> fv) & 1ULL) vec |= (1ULL << col);
            }
            while (vec) {
                int j = __ffsll((long long)vec) - 1;
                vec &= vec - 1ULL;
                my_fe1 ^= s_basis[j];
            }
        }
        __syncwarp();

        /* Now cols is dead; populate sub.{f, sk, pk} in parallel. The
         * per-warp sub arrays are l entries wide and d <= l, so no
         * PDP2HT_MAX_D cap is needed (the cap was an artifact of the
         * old static 40-entry arrays). */
        if (lane < d) {
            uint64_t skv = gf_sqr<SMALL_N, SPARSE4, K12>(my_fe0, n, mod, mask);
            uint64_t pkv = gf_mul<SMALL_N, SPARSE4, K12>(S, apply_tab_f<SMALL_N>(s_ht, skv, nb), n, mod, mask);
            sub_f[lane] = my_fe0;
            sub_sk[lane] = skv;
            sub_pk[lane] = pkv;
        }
        if (lane + 32 < d) {
            uint64_t skv = gf_sqr<SMALL_N, SPARSE4, K12>(my_fe1, n, mod, mask);
            uint64_t pkv = gf_mul<SMALL_N, SPARSE4, K12>(S, apply_tab_f<SMALL_N>(s_ht, skv, nb), n, mod, mask);
            sub_f[lane + 32] = my_fe1;
            sub_sk[lane + 32] = skv;
            sub_pk[lane + 32] = pkv;
        }
        /* Solve each residual space (RREF and extraction already done) */
        int sub_d = (d >= 5) ? (d - 5) : 0;
        bool active = (d >= 5) ? true : (lane < (1 << d));
        if (!bad0 && !bad1 && sub_d < 3) {
            /* K30: both eps solved up front. The Gray-code basis is
             * eps-independent, so each lane holds one state per eps and the
             * two per-lane gf_inv chains collapse to one batched inversion
             * (36 vs 68 field ops, bit-exact; see sweep_subcube_warp_pair). */
            /* K39: parallel u0 init. The two pivot-bit XOR-folds (u0A from
             * pr_mask0 & has_mask, u0B from pr_mask1 & has_mask) were serial
             * lane-0 loops of popcount(mask) iterations, each iteration an
             * __ffsll + LDS s_basis[j] on the critical path (~140 cycles per
             * fold at l=12). Each fold is now one warp butterfly: lane i
             * contributes ((mask >> i) & 1) ? s_basis[i] : 0 and five
             * xor-butterfly steps fold the whole warp (~45 cycles); bit-exact
             * because XOR is associative and commutative and the reduction
             * order does not change the result. Requires l <= 32 so every set
             * bit of the masks is covered by one lane; wider subcubes keep the
             * serial lane-0 form below. */
            uint64_t u0A = 0ULL, p0A = 0ULL, s0A = 0ULL, u0B = 0ULL, p0B = 0ULL, s0B = 0ULL;
            if (l <= 32) {
                uint64_t x0 = pr_mask0 & has_mask;
                uint64_t x1 = pr_mask1 & has_mask;
                uint64_t contribA = 0ULL, contribB = 0ULL;
                if ((x0 >> lane) & 1ULL) contribA = s_basis[lane];
                if ((x1 >> lane) & 1ULL) contribB = s_basis[lane];
#pragma unroll
                for (int offset = 16; offset > 0; offset >>= 1) {
                    contribA ^= __shfl_xor_sync(0xffffffffu, contribA, offset);
                    contribB ^= __shfl_xor_sync(0xffffffffu, contribB, offset);
                }
                u0A = contribA;
                u0B = contribB;
            } else {
                if (lane == 0) {
                    uint64_t x = pr_mask0 & has_mask;
                    while (x) {
                        int j = __ffsll((long long)x) - 1;
                        x &= x - 1ULL;
                        u0A ^= s_basis[j];
                    }
                    x = pr_mask1 & has_mask;
                    while (x) {
                        int j = __ffsll((long long)x) - 1;
                        x &= x - 1ULL;
                        u0B ^= s_basis[j];
                    }
                }
                u0A = __shfl_sync(0xffffffffu, u0A, 0);
                u0B = __shfl_sync(0xffffffffu, u0B, 0);
            }
            /* K39: data-parallel eps residual solve. gf_mul/gf_sqr/apply_tab
             * are pure per-lane integer ops (no warp primitives) and c0, S,
             * s_ht, nb are warp-uniform, so both eps solves run as ONE uniform
             * instruction stream: lane 0 carries u0A, lane 1 carries u0B, and
             * the only A/B difference is a per-lane constant xor (0 for A, 1
             * for B). The warp executes the field-op chain once with both
             * solves in flight, instead of two masked serial passes (SIMT
             * serializes an if(lane==0)/if(lane==1) split, so that split buys
             * nothing); lanes >= 2 compute harmless garbage that nobody reads. */
            uint64_t eps_u = (lane == 0) ? u0A : (lane == 1) ? u0B : 0ULL;
            uint64_t eps_x = (lane == 1) ? 1ULL : 0ULL;
            uint64_t eps_w = eps_u ^ c0;
            uint64_t eps_w2 = gf_sqr<SMALL_N, SPARSE4, K12>(eps_w, n, mod, mask);
            uint64_t eps_p =
                gf_mul<SMALL_N, SPARSE4, K12>(S, apply_tab_f<SMALL_N>(s_ht, eps_w2, nb) ^ eps_x, n, mod, mask);
            uint64_t eps_s = gf_sqr<SMALL_N, SPARSE4, K12>(eps_u, n, mod, mask);
            if (lane == 0) { p0A = eps_p; s0A = eps_s; }
            else if (lane == 1) { p0B = eps_p; s0B = eps_s; }
            p0A = __shfl_sync(0xffffffffu, p0A, 0);
            s0A = __shfl_sync(0xffffffffu, s0A, 0);
            p0B = __shfl_sync(0xffffffffu, p0B, 1);
            s0B = __shfl_sync(0xffffffffu, s0B, 1);
            __syncwarp();

            /* Partition 2^d states across the 32 lanes of this warp; the
             * flip pattern is eps-independent, so both eps share it */
            uint64_t uA = u0A, pA = p0A, sA = s0A, uB = u0B, pB = p0B, sB = s0B;
            if (active) {
                int top_bits = (d >= 5) ? 5 : d;
                for (int b = 0; b < top_bits; b++) {
                    if ((lane >> b) & 1) {
                        uA ^= sub_f[sub_d + b];
                        pA ^= sub_pk[sub_d + b];
                        sA ^= sub_sk[sub_d + b];
                        uB ^= sub_f[sub_d + b];
                        pB ^= sub_pk[sub_d + b];
                        sB ^= sub_sk[sub_d + b];
                    }
                }
            }

            uint32_t lane_hits = sweep_subcube_warp_pair<SMALL_N, SPARSE4, K12>(
                sub_d, active, uA, pA, sA, uB, pB, sB, sub_f, sub_pk, sub_sk, s_ht, s_syn, n, mod,
                mask, nb, trmask, (uint32_t)it, d_nhits, d_hits, max_hits, d_fr);

/* Warp-reduce lane_hits */
#pragma unroll
            for (int offset = 16; offset > 0; offset >>= 1) {
                lane_hits += __shfl_xor_sync(0xffffffffu, lane_hits, offset);
            }
            if (lane == 0) {
                target_hits += lane_hits;
                target_cands += 2ULL * (1ULL << d);
            }
            __syncwarp();
        } else {
            for (int eps = 0; eps < 2; eps++) {
                if (eps ? bad1 : bad0) continue;
                uint64_t u0 = 0ULL, p0 = 0ULL, s0 = 0ULL;
                if (lane == 0) {
                    uint64_t x = (eps ? pr_mask1 : pr_mask0) & has_mask;
                    while (x) {
                        int j = __ffsll((long long)x) - 1;
                        x &= x - 1ULL;
                        u0 ^= s_basis[j];
                    }
                    uint64_t w = u0 ^ c0;
                    uint64_t w2 = gf_sqr<SMALL_N, SPARSE4, K12>(w, n, mod, mask);
                    p0 = gf_mul<SMALL_N, SPARSE4, K12>(S, apply_tab_f<SMALL_N>(s_ht, w2, nb) ^ (uint64_t)eps,
                                                       n, mod, mask);
                    s0 = gf_sqr<SMALL_N, SPARSE4, K12>(u0, n, mod, mask);
                }
                u0 = __shfl_sync(0xffffffffu, u0, 0);
                p0 = __shfl_sync(0xffffffffu, p0, 0);
                s0 = __shfl_sync(0xffffffffu, s0, 0);
                __syncwarp();

                uint64_t u = u0, p = p0, s = s0;
                if (active) {
                    int top_bits = (d >= 5) ? 5 : d;
                    for (int b = 0; b < top_bits; b++) {
                        if ((lane >> b) & 1) {
                            u ^= sub_f[sub_d + b];
                            p ^= sub_pk[sub_d + b];
                            s ^= sub_sk[sub_d + b];
                        }
                    }
                }

                uint32_t lane_hits = sweep_subcube_warp<SMALL_N, SPARSE4, K12>(
                    sub_d, active, u, p, s, sub_f, sub_pk, sub_sk, s_ht, s_syn, n, mod, mask, nb,
                    trmask, lane, (uint32_t)it, (uint32_t)eps, d_nhits, d_hits, max_hits);

/* Warp-reduce lane_hits */
#pragma unroll
                for (int offset = 16; offset > 0; offset >>= 1) {
                    lane_hits += __shfl_xor_sync(0xffffffffu, lane_hits, offset);
                }
                if (lane == 0) {
                    target_hits += lane_hits;
                    target_cands += (1ULL << d);
                }
                __syncwarp();
            }
        }

        if (lane == 0) {
            if (d_hits_count) d_hits_count[it] = target_hits;
            if (d_cand_count) d_cand_count[it] = target_cands;
        }
    }
}

/* ==========================================================================
 * Mode B: Single-target large-residual enumeration kernel
 * Launches 2^P threads (P <= d, P >= 5 when d >= 5); each thread sweeps a
 * 2^(d-P) Gray-code sub-cube using B=8 register-blocked + warp_batch_inv.
 * Dynamic shared memory: 2 * nb * 256 * sizeof(uint64_t) bytes for HT & syn.
 * ========================================================================== */
template <bool SMALL_N>
__global__ void __launch_bounds__(256, 2) pdp2ht_single_enum_kernel_impl(
    int n, uint64_t mod, int d, int P, uint64_t u0, uint64_t p0, uint64_t s0,
    const uint64_t *__restrict__ d_f, const uint64_t *__restrict__ d_pk,
    const uint64_t *__restrict__ d_sk, const tab_t<SMALL_N> *__restrict__ d_ht_tab,
    const tab_t<SMALL_N> *__restrict__ d_syn_tab, uint64_t trmask, uint32_t target_idx,
    uint32_t eps, uint32_t *__restrict__ d_nhits, Pdp2htHit *__restrict__ d_hits, uint32_t max_hits)
{
    const int nb = (n + 7) >> 3;
    const uint64_t mask = (n == 64) ? ~0ULL : ((1ULL << n) - 1ULL);
    const int tid = threadIdx.x;
    const int lane = tid & 31;
    const int tab_entries = nb * 256;

    extern __shared__ uint64_t s_dyn[];
    tab_t<SMALL_N> *s_ht = reinterpret_cast<tab_t<SMALL_N> *>(s_dyn);
    tab_t<SMALL_N> *s_syn = s_ht + tab_entries;

    __shared__ uint64_t s_f[PDP2HT_MAX_D];
    __shared__ uint64_t s_pk[PDP2HT_MAX_D];
    __shared__ uint64_t s_sk[PDP2HT_MAX_D];

    for (int i = tid; i < tab_entries; i += blockDim.x) {
        s_ht[i] = d_ht_tab[i];
        s_syn[i] = d_syn_tab[i];
    }
    if (tid < d && tid < PDP2HT_MAX_D) {
        s_f[tid] = d_f[tid];
        s_pk[tid] = d_pk[tid];
        s_sk[tid] = d_sk[tid];
    }
    __syncthreads();

    const uint64_t gid = (uint64_t)blockIdx.x * (uint64_t)blockDim.x + (uint64_t)tid;
    const uint64_t n_active = 1ULL << P;
    const int sub_d = d - P;
    const bool active = (gid < n_active);

    uint64_t u = u0, p = p0, s = s0;
    if (active) {
        for (int b = 0; b < P; b++) {
            if ((gid >> b) & 1ULL) {
                u ^= s_f[sub_d + b];
                p ^= s_pk[sub_d + b];
                s ^= s_sk[sub_d + b];
            }
        }
    }

    sweep_subcube_warp<SMALL_N>(sub_d, active, u, p, s, s_f, s_pk, s_sk, s_ht, s_syn, n, mod, mask,
                                nb, trmask, lane, target_idx, eps, d_nhits, d_hits, max_hits);
}

/* --------------------------------------------------------------------------
 * K40: host builder for the Frobenius-run tables (SMALL_N only).
 *
 * The Itoh-Tsujii exponent graph for e = n - 1 is data-independent, so the
 * squaring run lengths are the same for every inversion. Each run r ->
 * r^(2^k) is the fixed GF(2)-linear Frobenius map and gets one byte table
 * (same layout as the HT/syndrome tables): entry [j * 256 + byte] holds the
 * XOR of the contributions x^((8j+b) * 2^k) of the bits b set in byte j of
 * the input. The tables are uploaded once per (n, mod) and read from the
 * batch kernel through L1; nothing lands in shared memory, so K31's
 * 6-blocks/SM occupancy is preserved. Single-entry cache: the e2e suite
 * walks n19 -> n23 -> n29, and a rebuild costs ~50 host muls + a 16 KB
 * upload.
 * -------------------------------------------------------------------------- */

/* Schoolbook GF(2^n) multiply for the host builder. mod is the low half of
 * x^n + mod (x^n implicit), the same convention the device folds use;
 * build-time only, no CLMAD. a, b < 2^n with n <= 32 keep every shift and
 * product inside 64 bits. */
static uint64_t pdp2ht_host_gf_mul(uint64_t a, uint64_t b, int n, uint64_t mod)
{
    uint64_t p = 0;
    int i = 0;
    while (b) {
        if (b & 1ULL) { p ^= (a << i); }
        b >>= 1;
        i++;
    }
    while (p >> n) {
        int d = 63 - __builtin_clzll((long long)p);
        p ^= (1ULL << d) | (mod << (d - n)); /* x^d + mod * x^(d-n) */
    }
    return p;
}

/* Simulate the Itoh-Tsujii exponent graph for n and collect the distinct
 * squaring-run lengths in ascending order. For n <= 32 the loop runs at
 * most top <= 4 iterations plus the single-run case, so <= 6 runs. */
static int pdp2ht_fr_run_lengths(int n, int *runs)
{
    int e = n - 1;
    int top = 31 - __builtin_clz(e);
    int k = 1;
    int cnt = 0;
    runs[cnt++] = 1; /* the conditional and the final squaring are single runs */
    for (int bit = top - 1; bit >= 0; bit--) {
        runs[cnt++] = k;
        k <<= 1;
        if ((e >> bit) & 1) { k += 1; }
    }
    for (int i = 1; i < cnt; i++) { /* insertion sort */
        int v = runs[i];
        int j = i - 1;
        while (j >= 0 && runs[j] > v) { runs[j + 1] = runs[j]; j--; }
        runs[j + 1] = v;
    }
    int w = 1;
    for (int i = 1; i < cnt; i++) { if (runs[i] != runs[w - 1]) { runs[w++] = runs[i]; } }
    return w;
}

struct Pdp2htFrTabs {
    uint32_t *dev; /* num * nb * 256 uint32; table i = z -> z^(2^runs[i]), runs ascending */
};

static Pdp2htFrTabs pdp2ht_fr_tabs(int n, uint64_t mod_low)
{
    static Pdp2htFrTabs cache;
    static int cache_n = -1;
    static uint64_t cache_mod = 0;
    if (cache.dev != nullptr && cache_n == n && cache_mod == mod_low) { return cache; }
    if (cache.dev != nullptr) { cudaFree(cache.dev); cache.dev = nullptr; }

    int nb = (n + 7) >> 3;
    int runs[8];
    int num = pdp2ht_fr_run_lengths(n, runs);

    size_t bytes = (size_t)num * nb * 256 * sizeof(uint32_t);
    uint32_t *host_buf = (uint32_t *)malloc(bytes);
    if (host_buf == nullptr) {
        Pdp2htFrTabs empty;
        empty.dev = nullptr;
        return empty;
    }
    /* For table k the bit-p contribution to z^(2^k) is (x^p)^(2^k) =
     * x^(p * 2^k). Build it incrementally per table: G = x^(2^k) via k
     * squarings of x, then C[p] = x^(p * 2^k) via C[p+1] = C[p] * G. */
    uint64_t C[32]; /* C[p] = x^(p * 2^k) for the current k; 8*nb <= 32 */
    for (int i = 0; i < num; i++) {
        int k = runs[i];
        uint64_t g = 2ULL;
        for (int s = 0; s < k; s++) { g = pdp2ht_host_gf_mul(g, g, n, mod_low); }
        C[0] = 1ULL;
        for (int p = 0; p < 8 * nb - 1; p++) { C[p + 1] = pdp2ht_host_gf_mul(C[p], g, n, mod_low); }
        uint32_t *tab = host_buf + (size_t)i * nb * 256;
        for (int j = 0; j < nb; j++) {
            uint32_t *T = tab + j * 256;
            T[0] = 0U;
            for (int B = 1; B < 256; B++) {
                int b = __builtin_ctz(B);
                T[B] = T[B & (B - 1)] ^ (uint32_t)C[8 * j + b];
            }
        }
    }

    cudaMalloc((void **)&cache.dev, bytes);
    cudaMemcpy(cache.dev, host_buf, bytes, cudaMemcpyHostToDevice);
    free(host_buf);

    cache_n = n;
    cache_mod = mod_low;
    return cache;
}

} // namespace pdp2ht

/* --------------------------------------------------------------------------
 * C-linkage host launchers
 * -------------------------------------------------------------------------- */
extern "C" cudaError_t
pdp2ht_launch_batch(int n, uint64_t mod, int l, const uint64_t *d_basis, const uint64_t *d_ht_sq,
                    const uint64_t *d_checks, int nchk, uint64_t trrow, uint64_t sqrt_b,
                    const void *d_ht_tab, const void *d_syn_tab, uint64_t trmask,
                    const uint64_t *d_Ss, int count, uint64_t *d_inv_S, uint32_t *d_hits_count,
                    uint64_t *d_cand_count, uint32_t *d_nhits, Pdp2htHit *d_hits, uint32_t max_hits,
                    int grid_blocks, cudaStream_t stream)
{
    int nb = (n + 7) >> 3;
    /* LUTs + per-warp workspace tail: 4 * nchk rowm + 4 * l cols/pm +
     * 12 * l sub {f, pk, sk} + 2 * l basis/ht_sq + nchk checks elements.
     * K31: the LUTs are uint32 for n <= 32 (every field element fits in 32
     * bits), so their footprint is halved; the uint64 tail is unchanged. */
    size_t smem = (n <= 32) ? ((size_t)(2 * nb * 256) * sizeof(uint32_t) +
                               (size_t)(18 * l + 5 * nchk) * sizeof(uint64_t))
                            : ((size_t)(2 * nb * 256 + 18 * l + 5 * nchk) * sizeof(uint64_t));
    int threads = PDP2HT_WARPS_PER_BLOCK * 32;

    uint64_t mask = (n == 64) ? ~0ULL : ((1ULL << n) - 1ULL);
    uint64_t mod_low = mod & mask;

    /* K13: compile-time selection of the four-term sparse shift-XOR fold
     * path. The host gate mirrors the in-kernel gate on mod_low exactly
     * (mod != 0, deg_mod <= n/2, n < 32, n + deg_mod <= 33, popcount == 4);
     * the kernel re-checks at runtime as a safety net, so a mismatch can
     * only cost speed, never correctness. With SPARSE4 = false the network
     * compiles away entirely, so every other modulus keeps the K12
     * codegen byte-for-byte (inlining it unconditionally grew the kernel
     * +23% in instructions and regressed the small-grid online launches). */
    bool sparse4 = false;
    if (mod_low != 0 && n < 32) {
        int deg_mod = 63 - __builtin_clzll((long long)mod_low);
        sparse4 = deg_mod <= n / 2 && n + deg_mod <= 33
            && __builtin_popcountll((long long)mod_low) == 4;
    }
    /* K29: compile-time selection of the gateless binomial fold path plus
     * the dedicated no-CLMAD squaring (gf_sqr_binom). The host gate mirrors
     * the in-kernel K12 gate exactly (mod != 0, popcount == 2, odd,
     * 2*deg_mod <= n, n < 32, n + deg_mod <= 33); the launcher is the sole
     * gatekeeper, same contract as SPARSE4. Disjoint from sparse4 (the two
     * popcount gates cannot both pass). K14's lesson applies: the path is
     * selected by template parameter, not an in-body runtime branch, so
     * every other modulus keeps its exact prior codegen. */
    bool k12 = false;
    if (!sparse4 && mod_low != 0 && n < 32) {
        int deg_mod = 63 - __builtin_clzll((long long)mod_low);
        k12 = __builtin_popcountll((long long)mod_low) == 2 && (mod_low & 1) != 0 &&
              2 * deg_mod <= n && n + deg_mod <= 33;
    }

    /* K40: Frobenius-run tables for the pair sweep's batched inversion.
     * SMALL_N only; wider fields keep the conventional Itoh-Tsujii chain.
     * Built once per (n, mod) and cached host-side; the kernel reads the
     * tables through L1, so shared memory and occupancy are untouched. */
    const uint32_t *d_fr = NULL;
    if (n <= 32) { d_fr = pdp2ht::pdp2ht_fr_tabs(n, mod_low).dev; }

    if (grid_blocks <= 0) {
        /* Persistent grid: fill the machine exactly once (no partial wave).
         * The kernel is grid-stride over targets, so extra targets per warp
         * are handled by the outer loop. */
        static int sm_count = 0;
        if (sm_count == 0) {
            cudaDeviceProp prop;
            cudaGetDeviceProperties(&prop, 0);
            sm_count = prop.multiProcessorCount;
        }
        int occ = 0;
        /* Query occupancy of the instantiation that will actually launch. */
        void *kfn = sparse4 ? (void *)pdp2ht::pdp2ht_batch_kernel_impl<true, true>
                            : (k12 ? (void *)pdp2ht::pdp2ht_batch_kernel_impl<true, false, true>
                                   : (n <= 32 ? (void *)pdp2ht::pdp2ht_batch_kernel_impl<true>
                                              : (void *)pdp2ht::pdp2ht_batch_kernel_impl<false>));
        cudaOccupancyMaxActiveBlocksPerMultiprocessor(&occ, kfn, threads, smem);
        if (occ < 1) occ = 1;
        int persist = sm_count * occ;
        int full = (count + PDP2HT_WARPS_PER_BLOCK - 1) / PDP2HT_WARPS_PER_BLOCK;
        grid_blocks = full < persist ? full : persist;
    }
    int blocks = grid_blocks;
    if (blocks < 1) blocks = 1;

    /* K32: parallel inv_S pre-pass. For large batches the step-1 Itoh-Tsujii
     * inversion runs on lane 0 only (31/32 lanes idle for the ~7k-cycle
     * chain, 19.9% of the n=29 per-target budget at K31 HEAD). Spread one
     * inversion per thread over the machine instead and let the batch kernel
     * read the result. Small batches (online descent) keep the in-kernel
     * chain, where a second launch would cost more than it saves; the
     * threshold sits below the cold batch sizes and above the online ones. */
    const int k32_prepass_min = 1024;
    uint64_t *inv_buf = NULL;
    if (count >= k32_prepass_min && d_inv_S != NULL) {
        int p_threads = 128;
        int p_blocks = (count + p_threads - 1) / p_threads;
        static int p_sm = 0;
        if (p_sm == 0) {
            cudaDeviceProp prop;
            cudaGetDeviceProperties(&prop, 0);
            p_sm = prop.multiProcessorCount;
        }
        int p_cap = p_sm * 24;
        if (p_blocks > p_cap) p_blocks = p_cap;
        if (p_blocks < 1) p_blocks = 1;
        if (sparse4) {
            pdp2ht::pdp2ht_inv_precompute_kernel<true, true>
                <<<p_blocks, p_threads, 0, stream>>>(d_inv_S, d_Ss, count, n, mod_low, mask);
        } else if (k12) {
            pdp2ht::pdp2ht_inv_precompute_kernel<true, false, true>
                <<<p_blocks, p_threads, 0, stream>>>(d_inv_S, d_Ss, count, n, mod_low, mask);
        } else if (n <= 32) {
            pdp2ht::pdp2ht_inv_precompute_kernel<true>
                <<<p_blocks, p_threads, 0, stream>>>(d_inv_S, d_Ss, count, n, mod_low, mask);
        } else {
            pdp2ht::pdp2ht_inv_precompute_kernel<false>
                <<<p_blocks, p_threads, 0, stream>>>(d_inv_S, d_Ss, count, n, mod_low, mask);
        }
        inv_buf = d_inv_S;
    }

    if (sparse4) {
        pdp2ht::pdp2ht_batch_kernel_impl<true, true><<<blocks, threads, smem, stream>>>(
            n, mod_low, l, d_basis, d_ht_sq, d_checks, nchk, trrow, sqrt_b,
            (const uint32_t *)d_ht_tab, (const uint32_t *)d_syn_tab, trmask, d_Ss, count, inv_buf,
            d_hits_count, d_cand_count, d_nhits, d_hits, max_hits, d_fr);
    } else if (k12) {
        pdp2ht::pdp2ht_batch_kernel_impl<true, false, true><<<blocks, threads, smem, stream>>>(
            n, mod_low, l, d_basis, d_ht_sq, d_checks, nchk, trrow, sqrt_b,
            (const uint32_t *)d_ht_tab, (const uint32_t *)d_syn_tab, trmask, d_Ss, count, inv_buf,
            d_hits_count, d_cand_count, d_nhits, d_hits, max_hits, d_fr);
    } else if (n <= 32) {
        pdp2ht::pdp2ht_batch_kernel_impl<true><<<blocks, threads, smem, stream>>>(
            n, mod_low, l, d_basis, d_ht_sq, d_checks, nchk, trrow, sqrt_b,
            (const uint32_t *)d_ht_tab, (const uint32_t *)d_syn_tab, trmask, d_Ss, count, inv_buf,
            d_hits_count, d_cand_count, d_nhits, d_hits, max_hits, d_fr);
    } else {
        pdp2ht::pdp2ht_batch_kernel_impl<false><<<blocks, threads, smem, stream>>>(
            n, mod_low, l, d_basis, d_ht_sq, d_checks, nchk, trrow, sqrt_b,
            (const uint64_t *)d_ht_tab, (const uint64_t *)d_syn_tab, trmask, d_Ss, count, inv_buf,
            d_hits_count, d_cand_count, d_nhits, d_hits, max_hits, d_fr);
    }
    return cudaGetLastError();
}

extern "C" cudaError_t pdp2ht_launch_single_enum(int n, uint64_t mod, int d, uint64_t u0,
                                                 uint64_t p0, uint64_t s0, const uint64_t *d_f,
                                                 const uint64_t *d_pk, const uint64_t *d_sk,
                                                 const void *d_ht_tab, const void *d_syn_tab,
                                                 uint64_t trmask, uint32_t target_idx, uint32_t eps,
                                                 uint32_t *d_nhits, Pdp2htHit *d_hits,
                                                 uint32_t max_hits, int max_P, cudaStream_t stream)
{
    int nb = (n + 7) >> 3;
    /* K31: uint32 LUTs for n <= 32 (same contract as the batch launcher). */
    size_t smem = (n <= 32) ? ((size_t)(2 * nb * 256) * sizeof(uint32_t))
                            : ((size_t)(2 * nb * 256) * sizeof(uint64_t));
    int P = d;
    if (max_P <= 0) max_P = 16; /* default up to 65536 threads (256 blocks x 256 threads) */
    if (P > max_P) P = max_P;
    /* Keep sub_d >= 3 whenever d >= 8 so the B=8 register-blocked path runs */
    if (d >= 8 && (d - P) < 3) { P = d - 3; }

    int threads = (P >= 8) ? 256 : ((P >= 5) ? (1 << P) : 32);
    int blocks = (P >= 8) ? (1 << (P - 8)) : 1;

    uint64_t mask = (n == 64) ? ~0ULL : ((1ULL << n) - 1ULL);
    uint64_t mod_low = mod & mask;

    if (n <= 32) {
        pdp2ht::pdp2ht_single_enum_kernel_impl<true><<<blocks, threads, smem, stream>>>(
            n, mod_low, d, P, u0, p0, s0, d_f, d_pk, d_sk, (const uint32_t *)d_ht_tab,
            (const uint32_t *)d_syn_tab, trmask, target_idx, eps, d_nhits, d_hits, max_hits);
    } else {
        pdp2ht::pdp2ht_single_enum_kernel_impl<false><<<blocks, threads, smem, stream>>>(
            n, mod_low, d, P, u0, p0, s0, d_f, d_pk, d_sk, (const uint64_t *)d_ht_tab,
            (const uint64_t *)d_syn_tab, trmask, target_idx, eps, d_nhits, d_hits, max_hits);
    }
    return cudaGetLastError();
}
