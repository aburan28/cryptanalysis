/*
 * ca_device.cuh - device-side arithmetic and the Pollard rho walk kernel
 * body, shared between the CUDA build (nvcc or clang -x cuda) and the host
 * emulator (src/gpu_emulate.c).
 *
 * The file is valid C11 and valid CUDA C++.  Under CUDA every function is
 * __device__ __forceinline__; on the host it is static inline and the
 * 64x64->128 multiply uses unsigned __int128.  Keeping one body for both
 * targets means the emulator tests exercise exactly the code the GPU runs,
 * which is how this component is verified on machines without a GPU.
 *
 * Data layout (all field elements in Montgomery form, R = 2^64):
 *   multipliers  mult[4*i + {0,1,2,3}] = x_i, y_i, alpha_i, beta_i
 *   walk state   state[4*w + {0,1,2,3}] = x, y, a, b
 *   walk aux     aux[CA_GPU_AUX*w + ...]   see CA_AUX_* below
 *   DP output    dp_out[4*k + {0,1,2,3}]  = hash, a, b, walk id
 * Z_p^* uses only x (y = 0).  The point at infinity is encoded as x == p.
 */
#ifndef CA_DEVICE_CUH
#define CA_DEVICE_CUH

#include <stdint.h>

#if defined(__CUDACC__) || defined(__CUDA__)
#    define CA_DEV      __device__ __forceinline__
#    define CA_DEV_CUDA 1
#else
#    define CA_DEV      static inline
#    define CA_DEV_CUDA 0
#endif

#ifndef CA_GPU_W
#    define CA_GPU_W 8 /* walks per thread (compile-time) */
#endif
#define CA_GPU_AUX      8 /* aux words per walk */
#define CA_AUX_CTL      0 /* bit 63: retry pending, low 32 bits: pending idx */
#define CA_AUX_WIN      1 /* cycle-detection window countdown */
#define CA_AUX_SAVEX    2
#define CA_AUX_SAVEY    3
#define CA_AUX_SINCEDP  4
#define CA_AUX_RESTARTS 5 /* restart counter (RNG stream selector) */
#define CA_GPU_WINDOW   64
#define CA_GPU_KIND_ZP  1
#define CA_GPU_KIND_EC  2

typedef struct ca_gpu_rho_args {
    uint64_t p, pinv, one, a_mont, n;
    uint64_t dp_mask;
    uint64_t seed;
    uint64_t base_x, base_y, target_x, target_y;
    uint32_t kind, negmap, r, steps, nthreads, dp_cap;
    uint32_t abandon_shift; /* abandon a walk after 24 << abandon_shift steps w/o DP */
    uint32_t pad;
    const uint64_t *mult;
    uint64_t *state;
    uint64_t *aux;
    uint64_t *dp_out;
    uint32_t *dp_count;
    uint8_t *restart; /* per walk: 1 => re-seed at the start of the next launch */
} ca_gpu_rho_args;

/* ---- 64-bit Montgomery arithmetic ------------------------------------- */

CA_DEV uint64_t ca_dev_mulhi(uint64_t a, uint64_t b)
{
#if CA_DEV_CUDA
    return __umul64hi(a, b);
#else
    return (uint64_t)(((unsigned __int128)a * b) >> 64);
#endif
}

CA_DEV uint64_t ca_dev_addmod(uint64_t a, uint64_t b, uint64_t p)
{
    uint64_t s = a + b;
    if (s < a || s >= p) s -= p;
    return s;
}

CA_DEV uint64_t ca_dev_submod(uint64_t a, uint64_t b, uint64_t p)
{
    return a >= b ? a - b : a + (p - b);
}

/* Montgomery product a*b*R^-1 mod p for any odd p < 2^64.
 *
 * The result is the canonical residue in [0, p) whenever a*b < p*R (one
 * operand <= p), so every correct implementation returns the same word.
 * CA_GPU_PTX_MONT (CMake option, default OFF; device code only) selects a
 * product on 32-bit limbs with PTX carry chains (mad.lo.cc / madc.hi.cc), two
 * word-by-word reduction rounds and a branch-free final subtraction.  It is
 * not compiled for the host, so the emulator always runs the portable body
 * below; the limb sequence is checked instruction by instruction against it
 * by a C model (docs/perf/20261112-build-flags-and-cuda.md).  Untested on a
 * GPU. */
#if defined(__CUDA_ARCH__) && defined(CA_GPU_PTX_MONT)
CA_DEV uint64_t ca_dev_mont_mul(uint64_t a, uint64_t b, uint64_t p, uint64_t pinv)
{
    const uint32_t a0 = (uint32_t)a, a1 = (uint32_t)(a >> 32);
    const uint32_t b0 = (uint32_t)b, b1 = (uint32_t)(b >> 32);
    const uint32_t p0 = (uint32_t)p, p1 = (uint32_t)(p >> 32);
    const uint32_t q = (uint32_t)pinv; /* -p^-1 mod 2^32 */
    uint32_t r0, r1, r2, r3, r4, s0, s1, bw;
    asm("{\n\t"
        ".reg .u32 m;\n\t"
        "mov.u32        %4, 0;\n\t"
        /* r3:r2:r1:r0 = a * b */
        "mul.lo.u32     %0, %5, %7;\n\t"
        "mul.hi.u32     %1, %5, %7;\n\t"
        "mad.lo.cc.u32  %1, %6, %7, %1;\n\t"
        "madc.hi.u32    %2, %6, %7, 0;\n\t"
        "mad.lo.cc.u32  %1, %5, %8, %1;\n\t"
        "madc.hi.cc.u32 %2, %5, %8, %2;\n\t"
        "madc.hi.u32    %3, %6, %8, 0;\n\t"
        "mad.lo.cc.u32  %2, %6, %8, %2;\n\t"
        "addc.u32       %3, %3, 0;\n\t"
        /* round 1: add m*p, m = r0 * q, so that r0 becomes 0 */
        "mul.lo.u32     m, %0, %11;\n\t"
        "mad.lo.cc.u32  %0, m, %9, %0;\n\t"
        "madc.lo.cc.u32 %1, m, %10, %1;\n\t"
        "addc.cc.u32    %2, %2, 0;\n\t"
        "addc.cc.u32    %3, %3, 0;\n\t"
        "addc.u32       %4, %4, 0;\n\t"
        "mad.hi.cc.u32  %1, m, %9, %1;\n\t"
        "madc.hi.cc.u32 %2, m, %10, %2;\n\t"
        "addc.cc.u32    %3, %3, 0;\n\t"
        "addc.u32       %4, %4, 0;\n\t"
        /* round 2: m = r1 * q, one word up */
        "mul.lo.u32     m, %1, %11;\n\t"
        "mad.lo.cc.u32  %1, m, %9, %1;\n\t"
        "madc.lo.cc.u32 %2, m, %10, %2;\n\t"
        "addc.cc.u32    %3, %3, 0;\n\t"
        "addc.u32       %4, %4, 0;\n\t"
        "mad.hi.cc.u32  %2, m, %9, %2;\n\t"
        "madc.hi.cc.u32 %3, m, %10, %3;\n\t"
        "addc.u32       %4, %4, 0;\n\t"
        "}"
        : "=&r"(r0), "=&r"(r1), "=&r"(r2), "=&r"(r3), "=&r"(r4)
        : "r"(a0), "r"(a1), "r"(b0), "r"(b1), "r"(p0), "r"(p1), "r"(q));
    (void)r0;
    (void)r1;
    /* t = r4:r3:r2 < 2p; subtract p and keep t if that borrows */
    /* Each output may be written before later input operands are consumed. */
    asm("sub.cc.u32     %0, %3, %5;\n\t"
        "subc.cc.u32    %1, %4, %6;\n\t"
        "subc.u32       %2, %7, 0;"
        : "=&r"(s0), "=&r"(s1), "=&r"(bw)
        : "r"(r2), "r"(r3), "r"(p0), "r"(p1), "r"(r4));
    const uint64_t t = ((uint64_t)r3 << 32) | r2, d = ((uint64_t)s1 << 32) | s0;
    return bw ? t : d;
}
#else
CA_DEV uint64_t ca_dev_mont_mul(uint64_t a, uint64_t b, uint64_t p, uint64_t pinv)
{
    uint64_t lo = a * b, hi = ca_dev_mulhi(a, b);
    uint64_t u = lo * pinv;
    uint64_t uhi = ca_dev_mulhi(u, p);
    /* lo + u*p has zero low word; the carry out is 1 iff lo != 0 */
    uint64_t c1 = lo != 0;
    uint64_t r = hi + uhi;
    uint64_t c2 = r < hi;
    r += c1;
    c2 += r < c1;
    if (c2 || r >= p) r -= p;
    return r;
}
#endif

CA_DEV uint64_t ca_dev_mont_pow(uint64_t a, uint64_t e, uint64_t p, uint64_t pinv, uint64_t one)
{
    uint64_t r = one;
    while (e) {
        if (e & 1) r = ca_dev_mont_mul(r, a, p, pinv);
        a = ca_dev_mont_mul(a, a, p, pinv);
        e >>= 1;
    }
    return r;
}

/* Inverse in Montgomery form via Fermat (p prime). */
CA_DEV uint64_t ca_dev_mont_inv(uint64_t a, uint64_t p, uint64_t pinv, uint64_t one)
{
    return ca_dev_mont_pow(a, p - 2, p, pinv, one);
}

CA_DEV uint64_t ca_dev_mix64(uint64_t x)
{
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return x;
}

CA_DEV uint64_t ca_dev_splitmix(uint64_t *s)
{
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

/* Same canonical hashes as the host groups (group_zp.c / group_ec.c). */
CA_DEV uint64_t ca_dev_hash(uint32_t kind, uint64_t x, uint64_t y, uint64_t p)
{
    if (kind == CA_GPU_KIND_ZP) return ca_dev_mix64(x ^ 0x5bd1e995ULL);
    if (x == p) return 0x9e3779b97f4a7c15ULL;
    return ca_dev_mix64(x * 0x9E3779B97F4A7C15ULL ^ ca_dev_mix64(y));
}

/* ---- group operations -------------------------------------------------- */

/* Single (unbatched) group operation: (x,y) <- (x,y) op (bx,by). */
CA_DEV void ca_dev_op(const ca_gpu_rho_args *g, uint64_t *x, uint64_t *y, uint64_t bx, uint64_t by)
{
    uint64_t p = g->p, pinv = g->pinv;
    if (g->kind == CA_GPU_KIND_ZP) {
        *x = ca_dev_mont_mul(*x, bx, p, pinv);
        return;
    }
    if (*x == p) {
        *x = bx;
        *y = by;
        return;
    }
    if (bx == p) return;
    uint64_t lam;
    if (*x == bx) {
        if (*y != by || *y == 0) {
            *x = p;
            *y = 0;
            return;
        }
        uint64_t x2 = ca_dev_mont_mul(*x, *x, p, pinv);
        uint64_t num = ca_dev_addmod(ca_dev_addmod(ca_dev_addmod(x2, x2, p), x2, p), g->a_mont, p);
        uint64_t den = ca_dev_addmod(*y, *y, p);
        lam = ca_dev_mont_mul(num, ca_dev_mont_inv(den, p, pinv, g->one), p, pinv);
    } else {
        lam = ca_dev_mont_mul(ca_dev_submod(by, *y, p),
                              ca_dev_mont_inv(ca_dev_submod(bx, *x, p), p, pinv, g->one), p, pinv);
    }
    uint64_t x3 = ca_dev_submod(ca_dev_submod(ca_dev_mont_mul(lam, lam, p, pinv), *x, p), bx, p);
    uint64_t y3 = ca_dev_submod(ca_dev_mont_mul(lam, ca_dev_submod(*x, x3, p), p, pinv), *y, p);
    *x = x3;
    *y = y3;
}

CA_DEV void ca_dev_dbl(const ca_gpu_rho_args *g, uint64_t *x, uint64_t *y)
{
    uint64_t bx = *x, by = *y;
    ca_dev_op(g, x, y, bx, by);
}

/* Scalar multiplication k*(bx,by) by double-and-add (used for restarts). */
CA_DEV void ca_dev_mul(const ca_gpu_rho_args *g, uint64_t *rx, uint64_t *ry, uint64_t bx,
                       uint64_t by, uint64_t k)
{
    uint64_t ax, ay;
    if (g->kind == CA_GPU_KIND_ZP) {
        ax = g->one;
        ay = 0;
    } else {
        ax = g->p;
        ay = 0;
    }
    uint64_t px = bx, py = by;
    while (k) {
        if (k & 1) ca_dev_op(g, &ax, &ay, px, py);
        k >>= 1;
        if (k) ca_dev_dbl(g, &px, &py);
    }
    *rx = ax;
    *ry = ay;
}

/* Canonical member of {P, -P}; returns 1 if negated.  Z_p^* never negates. */
CA_DEV int ca_dev_canon(const ca_gpu_rho_args *g, uint64_t x, uint64_t *y)
{
    if (!g->negmap || g->kind != CA_GPU_KIND_EC || x == g->p || *y == 0) return 0;
    uint64_t ny = g->p - *y;
    if (ny < *y) {
        *y = ny;
        return 1;
    }
    return 0;
}

/* Multiplier index of a hash: (h >> 32) mod r.  h >> 32 fits in 32 bits, so
 * the remainder is taken in 32-bit arithmetic (a 64-bit % is a long software
 * routine on the GPU), and a power-of-two r - which is what gpu_rho.c's
 * automatic table size always is (8, doubled up to the cap) - is a mask.  An
 * explicit r from ca_gpu_rho_params may be any value >= 4, so the general
 * remainder stays.  r is the same for every thread of a launch, so the
 * test does not diverge.  The value is (h >> 32) % r in every case. */
CA_DEV uint32_t ca_dev_index(const ca_gpu_rho_args *g, uint64_t h)
{
    const uint32_t hi = (uint32_t)(h >> 32), r = g->r;
    return (r & (r - 1)) == 0 ? (hi & (r - 1)) : hi % r;
}

/* (i + 1) % r for an index i < r, without a division. */
CA_DEV uint32_t ca_dev_next_index(const ca_gpu_rho_args *g, uint32_t i)
{
    return i + 1 == g->r ? 0 : i + 1;
}

/* Word j of multiplier i (x, y, alpha, beta for j = 0..3).  On the device the
 * table is read-only for the whole launch, so it goes through the read-only
 * data cache (__ldg); with CA_GPU_SMEM_TABLE the kernel may point mult at
 * shared memory, where __ldg must not be used. */
CA_DEV uint64_t ca_dev_mult(const ca_gpu_rho_args *g, uint32_t i, uint32_t j)
{
#if defined(__CUDA_ARCH__) && !defined(CA_GPU_SMEM_TABLE)
    return __ldg((const unsigned long long *)g->mult + 4 * (size_t)i + j);
#else
    return g->mult[4 * (size_t)i + j];
#endif
}

/* ---- walk state helpers ------------------------------------------------ */

typedef struct ca_dev_walk {
    uint64_t x, y, a, b;
    uint64_t savex, savey;
    uint64_t since_dp;
    uint32_t win, pend;
    uint32_t retry;
} ca_dev_walk;

CA_DEV void ca_dev_walk_negate_exps(const ca_gpu_rho_args *g, ca_dev_walk *w)
{
    w->a = w->a ? g->n - w->a : 0;
    w->b = w->b ? g->n - w->b : 0;
}

/* Fresh random start Y = a*G + b*H for walk `wid` (restart counter `ctr`). */
CA_DEV void ca_dev_walk_restart(const ca_gpu_rho_args *g, ca_dev_walk *w, uint32_t wid,
                                uint64_t ctr)
{
    uint64_t s =
        g->seed ^ (0x9E3779B97F4A7C15ULL * (uint64_t)(wid + 1)) ^ (ctr * 0xD1B54A32D192ED03ULL);
    ca_dev_splitmix(&s);
    w->a = ca_dev_splitmix(&s) % g->n;
    w->b = ca_dev_splitmix(&s) % g->n;
    uint64_t x1, y1, x2, y2;
    ca_dev_mul(g, &x1, &y1, g->base_x, g->base_y, w->a);
    ca_dev_mul(g, &x2, &y2, g->target_x, g->target_y, w->b);
    ca_dev_op(g, &x1, &y1, x2, y2);
    w->x = x1;
    w->y = y1;
    if (ca_dev_canon(g, w->x, &w->y)) ca_dev_walk_negate_exps(g, w);
    w->retry = 0;
    w->pend = 0;
    w->win = 0;
    w->since_dp = 0;
}

/* One unbatched walk step (used only for cycle escapes). */
CA_DEV void ca_dev_walk_step_single(const ca_gpu_rho_args *g, ca_dev_walk *w)
{
    uint32_t i = w->retry ? w->pend : ca_dev_index(g, ca_dev_hash(g->kind, w->x, w->y, g->p));
    for (;;) {
        uint64_t nx = w->x, ny = w->y;
        ca_dev_op(g, &nx, &ny, ca_dev_mult(g, i, 0), ca_dev_mult(g, i, 1));
        int neg = ca_dev_canon(g, nx, &ny);
        if (g->negmap && ca_dev_index(g, ca_dev_hash(g->kind, nx, ny, g->p)) == i) {
            i = ca_dev_next_index(g, i);
            continue;
        }
        w->x = nx;
        w->y = ny;
        w->a = ca_dev_addmod(w->a, ca_dev_mult(g, i, 2), g->n);
        w->b = ca_dev_addmod(w->b, ca_dev_mult(g, i, 3), g->n);
        if (neg) ca_dev_walk_negate_exps(g, w);
        w->retry = 0;
        return;
    }
}

/* Escape a fruitless cycle through its minimum element (deterministic). */
CA_DEV void ca_dev_walk_escape(const ca_gpu_rho_args *g, ca_dev_walk *w)
{
    ca_dev_walk cur = *w;
    cur.retry = 0;
    ca_dev_walk best = cur;
    uint64_t besth = ca_dev_hash(g->kind, cur.x, cur.y, g->p);
    for (uint32_t k = 0; k < 4 * CA_GPU_WINDOW; k++) {
        ca_dev_walk_step_single(g, &cur);
        if (cur.x == w->x && cur.y == w->y) break;
        uint64_t h = ca_dev_hash(g->kind, cur.x, cur.y, g->p);
        if (h < besth) {
            besth = h;
            best = cur;
        }
    }
    w->x = best.x;
    w->y = best.y;
    ca_dev_dbl(g, &w->x, &w->y);
    w->a = ca_dev_addmod(best.a, best.a, g->n);
    w->b = ca_dev_addmod(best.b, best.b, g->n);
    if (ca_dev_canon(g, w->x, &w->y)) ca_dev_walk_negate_exps(g, w);
    w->retry = 0;
    w->win = 0;
}

CA_DEV void ca_dev_walk_load(const ca_gpu_rho_args *g, ca_dev_walk *w, uint32_t wid)
{
    const uint64_t *s = g->state + 4 * (size_t)wid;
    const uint64_t *a = g->aux + CA_GPU_AUX * (size_t)wid;
    w->x = s[0];
    w->y = s[1];
    w->a = s[2];
    w->b = s[3];
    w->pend = (uint32_t)a[CA_AUX_CTL];
    w->retry = (uint32_t)(a[CA_AUX_CTL] >> 63);
    w->win = (uint32_t)a[CA_AUX_WIN];
    w->savex = a[CA_AUX_SAVEX];
    w->savey = a[CA_AUX_SAVEY];
    w->since_dp = a[CA_AUX_SINCEDP];
}

CA_DEV void ca_dev_walk_store(const ca_gpu_rho_args *g, const ca_dev_walk *w, uint32_t wid)
{
    uint64_t *s = g->state + 4 * (size_t)wid;
    uint64_t *a = g->aux + CA_GPU_AUX * (size_t)wid;
    s[0] = w->x;
    s[1] = w->y;
    s[2] = w->a;
    s[3] = w->b;
    a[CA_AUX_CTL] = ((uint64_t)w->retry << 63) | w->pend;
    a[CA_AUX_WIN] = w->win;
    a[CA_AUX_SAVEX] = w->savex;
    a[CA_AUX_SAVEY] = w->savey;
    a[CA_AUX_SINCEDP] = w->since_dp;
}

/* Atomic slot reservation for distinguished-point output. */
CA_DEV uint32_t ca_dev_dp_reserve(uint32_t *counter)
{
#if CA_DEV_CUDA
    return atomicAdd(counter, 1u);
#else
    return (*counter)++;
#endif
}

/*
 * The kernel body for one thread: CA_GPU_W walks, `steps` iterations,
 * batched inversion across the thread's walks.  Identical on device and
 * in the emulator.
 */
CA_DEV void ca_dev_rho_thread(const ca_gpu_rho_args *g, uint32_t tid)
{
    if (tid >= g->nthreads) return;
    const uint64_t p = g->p, pinv = g->pinv, one = g->one;
    ca_dev_walk w[CA_GPU_W];
    uint32_t idx[CA_GPU_W];
    uint64_t den[CA_GPU_W], pre[CA_GPU_W];
    const uint32_t wid0 = tid * CA_GPU_W;
    const uint64_t abandon = (uint64_t)24 << g->abandon_shift;

    for (int k = 0; k < CA_GPU_W; k++) {
        uint32_t wid = wid0 + k;
        ca_dev_walk_load(g, &w[k], wid);
        if (g->restart[wid]) {
            g->restart[wid] = 0;
            uint64_t *ax = g->aux + CA_GPU_AUX * (size_t)wid;
            ax[CA_AUX_RESTARTS]++;
            ca_dev_walk_restart(g, &w[k], wid, ax[CA_AUX_RESTARTS]);
        }
    }

    for (uint32_t step = 0; step < g->steps; step++) {
        /* choose multipliers */
        for (int k = 0; k < CA_GPU_W; k++) {
            idx[k] =
                w[k].retry ? w[k].pend : ca_dev_index(g, ca_dev_hash(g->kind, w[k].x, w[k].y, p));
        }
        if (g->kind == CA_GPU_KIND_ZP) {
            for (int k = 0; k < CA_GPU_W; k++) {
                uint32_t i = idx[k];
                uint64_t nx = ca_dev_mont_mul(w[k].x, ca_dev_mult(g, i, 0), p, pinv);
                w[k].x = nx;
                w[k].a = ca_dev_addmod(w[k].a, ca_dev_mult(g, i, 2), g->n);
                w[k].b = ca_dev_addmod(w[k].b, ca_dev_mult(g, i, 3), g->n);
                w[k].since_dp++;
                uint64_t h = ca_dev_hash(g->kind, nx, 0, p);
                if ((h & g->dp_mask) == 0) {
                    uint32_t slot = ca_dev_dp_reserve(g->dp_count);
                    if (slot < g->dp_cap) {
                        g->dp_out[4 * (size_t)slot] = h;
                        g->dp_out[4 * (size_t)slot + 1] = w[k].a;
                        g->dp_out[4 * (size_t)slot + 2] = w[k].b;
                        g->dp_out[4 * (size_t)slot + 3] = wid0 + k;
                    }
                    w[k].since_dp = 0;
                } else if (w[k].since_dp > abandon) {
                    uint64_t *ax = g->aux + CA_GPU_AUX * (size_t)(wid0 + k);
                    ax[CA_AUX_RESTARTS]++;
                    ca_dev_walk_restart(g, &w[k], wid0 + k, ax[CA_AUX_RESTARTS]);
                }
            }
            continue;
        }
        /* elliptic curve: batched affine addition */
        for (int k = 0; k < CA_GPU_W; k++) {
            uint32_t i = idx[k];
            uint64_t bx = ca_dev_mult(g, i, 0), by = ca_dev_mult(g, i, 1);
            uint64_t d;
            if (w[k].x == p || bx == p)
                d = one;
            else if (w[k].x == bx)
                d = (w[k].y == by && w[k].y != 0) ? ca_dev_addmod(w[k].y, w[k].y, p) : one;
            else
                d = ca_dev_submod(bx, w[k].x, p);
            den[k] = d;
            pre[k] = k ? ca_dev_mont_mul(pre[k - 1], d, p, pinv) : d;
        }
        uint64_t inv = ca_dev_mont_inv(pre[CA_GPU_W - 1], p, pinv, one);
        for (int k = CA_GPU_W - 1; k >= 0; k--) {
            uint64_t di = k ? ca_dev_mont_mul(inv, pre[k - 1], p, pinv) : inv;
            inv = ca_dev_mont_mul(inv, den[k], p, pinv);
            uint32_t i = idx[k];
            uint64_t bx = ca_dev_mult(g, i, 0), by = ca_dev_mult(g, i, 1);
            uint64_t nx, ny;
            if (w[k].x == p) {
                nx = bx;
                ny = by;
            } else if (bx == p) {
                nx = w[k].x;
                ny = w[k].y;
            } else if (w[k].x == bx) {
                if (w[k].y == by && w[k].y != 0) {
                    uint64_t x2 = ca_dev_mont_mul(w[k].x, w[k].x, p, pinv);
                    uint64_t num =
                        ca_dev_addmod(ca_dev_addmod(ca_dev_addmod(x2, x2, p), x2, p), g->a_mont, p);
                    uint64_t lam = ca_dev_mont_mul(num, di, p, pinv);
                    nx = ca_dev_submod(ca_dev_submod(ca_dev_mont_mul(lam, lam, p, pinv), w[k].x, p),
                                       bx, p);
                    ny = ca_dev_submod(ca_dev_mont_mul(lam, ca_dev_submod(w[k].x, nx, p), p, pinv),
                                       w[k].y, p);
                } else {
                    nx = p;
                    ny = 0;
                }
            } else {
                uint64_t lam = ca_dev_mont_mul(ca_dev_submod(by, w[k].y, p), di, p, pinv);
                nx = ca_dev_submod(ca_dev_submod(ca_dev_mont_mul(lam, lam, p, pinv), w[k].x, p), bx,
                                   p);
                ny = ca_dev_submod(ca_dev_mont_mul(lam, ca_dev_submod(w[k].x, nx, p), p, pinv),
                                   w[k].y, p);
            }
            int neg = ca_dev_canon(g, nx, &ny);
            uint64_t h = ca_dev_hash(g->kind, nx, ny, p);
            if (g->negmap && ca_dev_index(g, h) == i) {
                w[k].pend = ca_dev_next_index(g, i);
                w[k].retry = 1;
                continue;
            }
            w[k].retry = 0;
            w[k].x = nx;
            w[k].y = ny;
            w[k].a = ca_dev_addmod(w[k].a, ca_dev_mult(g, i, 2), g->n);
            w[k].b = ca_dev_addmod(w[k].b, ca_dev_mult(g, i, 3), g->n);
            if (neg) ca_dev_walk_negate_exps(g, &w[k]);
            w[k].since_dp++;
            if (g->negmap) {
                if (w[k].win == 0) {
                    w[k].savex = w[k].x;
                    w[k].savey = w[k].y;
                    w[k].win = CA_GPU_WINDOW;
                } else {
                    w[k].win--;
                    if (w[k].x == w[k].savex && w[k].y == w[k].savey) {
                        ca_dev_walk_escape(g, &w[k]);
                        h = ca_dev_hash(g->kind, w[k].x, w[k].y, p);
                    }
                }
            }
            if ((h & g->dp_mask) == 0) {
                uint32_t slot = ca_dev_dp_reserve(g->dp_count);
                if (slot < g->dp_cap) {
                    g->dp_out[4 * (size_t)slot] = h;
                    g->dp_out[4 * (size_t)slot + 1] = w[k].a;
                    g->dp_out[4 * (size_t)slot + 2] = w[k].b;
                    g->dp_out[4 * (size_t)slot + 3] = wid0 + k;
                }
                w[k].since_dp = 0;
            } else if (w[k].since_dp > abandon) {
                uint64_t *ax = g->aux + CA_GPU_AUX * (size_t)(wid0 + k);
                ax[CA_AUX_RESTARTS]++;
                ca_dev_walk_restart(g, &w[k], wid0 + k, ax[CA_AUX_RESTARTS]);
            }
        }
    }
    for (int k = 0; k < CA_GPU_W; k++) ca_dev_walk_store(g, &w[k], wid0 + k);
}

/* ===========================================================================
 * Wide (two-limb) rho for fields and scalar orders below 2^128
 *
 * Same walk, DP protocol and restart logic as the one-word kernel above,
 * with Montgomery arithmetic modulo an odd p < 2^128 (R = 2^128) and walk
 * scalars modulo a prime q < 2^128.  EC groups only.  The body is shared
 * with the host emulator exactly like the narrow kernel, so the emulator
 * tests exercise the code the GPU runs.
 *
 * Word layouts (all field elements in Montgomery form):
 *   multipliers  mult[8*i + {0,1}] = x_i, {2,3} = y_i, {4,5} = alpha_i,
 *                {6,7} = beta_i
 *   walk state   state[8*w + {0,1}] = x, {2,3} = y, {4,5} = a, {6,7} = b
 *   walk aux     aux[CA_WGPU_AUX*w + ...]  (SAVEX/SAVEY take two words)
 *   DP output    dp_out[6*k + 0] = hash, {1,2} = a, {3,4} = b, 5 = walk id
 * The point at infinity is encoded as x == p (both limbs).
 * =========================================================================== */

#define CA_WGPU_AUX 8
#define CA_WGPU_AUX_CTL 0
#define CA_WGPU_AUX_WIN 1
#define CA_WGPU_AUX_SAVEX 2
#define CA_WGPU_AUX_SAVEX1 3
#define CA_WGPU_AUX_SAVEY 4
#define CA_WGPU_AUX_SAVEY1 5
#define CA_WGPU_AUX_SINCEDP 6
#define CA_WGPU_AUX_RESTARTS 7

typedef struct ca_gpu_rho_wide_args {
    uint64_t p[2];      /* odd modulus < 2^128 */
    uint64_t pinv;      /* -p^-1 mod 2^64 */
    uint64_t one[2];    /* R mod p: Montgomery form of 1 */
    uint64_t a_mont[2]; /* curve a in Montgomery form */
    uint64_t q[2];      /* prime subgroup order < 2^128 */
    uint64_t dp_mask;
    uint64_t seed;
    uint64_t base_x[2], base_y[2], target_x[2], target_y[2]; /* Montgomery limbs */
    uint32_t negmap, r, steps, nthreads, dp_cap;
    uint32_t abandon_shift;
    uint32_t pad;
    const uint64_t *mult;
    uint64_t *state;
    uint64_t *aux;
    uint64_t *dp_out;
    uint32_t *dp_count;
    uint8_t *restart;
} ca_gpu_rho_wide_args;

/* ---- two-limb Montgomery arithmetic (p < 2^128, R = 2^128) --------------- */

/* t = a*b, four limbs.  Column carries are tracked explicitly so every
 * intermediate fits 64 bits: column 1 receives lo(a0b1) + lo(a1b0) +
 * hi(a0b0) (carry 0..2), column 2 receives hi(a0b1) + hi(a1b0) + that carry
 * (carry 0..2), column 3 receives hi(a1b1) + that carry. */
CA_DEV void ca_dev_mulw(uint64_t t[4], uint64_t a0, uint64_t a1, uint64_t b0, uint64_t b1)
{
    uint64_t h00 = ca_dev_mulhi(a0, b0);
    uint64_t h01 = ca_dev_mulhi(a0, b1);
    uint64_t h10 = ca_dev_mulhi(a1, b0);
    uint64_t l3 = a1 * b1;
    uint64_t h11 = ca_dev_mulhi(a1, b1);
    t[0] = a0 * b0;
    /* column 1: lo(a0b1) + lo(a1b0) + hi(a0b0), carry 0..2 */
    uint64_t l01 = a0 * b1, l10 = a1 * b0;
    uint64_t s1 = l01 + l10;
    uint64_t ov1 = (s1 < l01) ? 1 : 0;
    uint64_t s1b = s1 + h00;
    uint64_t ov2 = (s1b < s1) ? 1 : 0;
    t[1] = s1b;
    uint64_t carry1 = ov1 + ov2;
    /* column 2: lo(a1b1) + hi(a0b1) + hi(a1b0) + carry1, carry 0..2 */
    uint64_t s2 = l3 + h01;
    uint64_t ov3 = (s2 < l3) ? 1 : 0;
    uint64_t s2b = s2 + h10;
    uint64_t ov4 = (s2b < s2) ? 1 : 0;
    uint64_t s2c = s2b + carry1;
    uint64_t ov5 = (s2c < s2b) ? 1 : 0;
    t[2] = s2c;
    /* column 3: hi(a1b1) + carry2 (h11 <= 2^64-2, carry2 <= 2, and the two
     * maxima cannot coincide, so this cannot overflow) */
    t[3] = h11 + ov3 + ov4 + ov5;
}

CA_DEV int ca_dev_cmp2(const uint64_t *a, const uint64_t *b)
{
    if (a[1] != b[1]) return a[1] < b[1] ? -1 : 1;
    if (a[0] != b[0]) return a[0] < b[0] ? -1 : 1;
    return 0;
}

CA_DEV int ca_dev_eq2(const uint64_t *a, const uint64_t *b)
{
    return ((a[0] ^ b[0]) | (a[1] ^ b[1])) == 0;
}

CA_DEV int ca_dev_is_zero2(const uint64_t *a) { return (a[0] | a[1]) == 0; }

CA_DEV int ca_dev_is_inf2(const uint64_t *x, const uint64_t *p) { return ca_dev_eq2(x, p); }

CA_DEV void ca_dev_addmod2(uint64_t r[2], const uint64_t *a, const uint64_t *b,
                           const uint64_t *p)
{
    uint64_t s0 = a[0] + b[0];
    uint64_t c = (s0 < a[0]) ? 1 : 0;
    uint64_t t = a[1] + b[1];
    uint64_t c1 = (t < a[1]) ? 1 : 0;
    uint64_t s1 = t + c;
    c1 += (s1 < t) ? 1 : 0;
    r[0] = s0;
    r[1] = s1;
    if (c1 || ca_dev_cmp2(r, p) >= 0) {
        uint64_t d0 = r[0] - p[0];
        uint64_t bw = (r[0] < p[0]) ? 1 : 0;
        r[0] = d0;
        r[1] = r[1] - p[1] - bw;
    }
}

CA_DEV void ca_dev_submod2(uint64_t r[2], const uint64_t *a, const uint64_t *b,
                           const uint64_t *p)
{
    uint64_t d0 = a[0] - b[0];
    uint64_t bw = (a[0] < b[0]) ? 1 : 0;
    uint64_t b1p = b[1] + bw;
    uint64_t bw1 = (b1p < b[1]) ? 1 : 0; /* b[1] + bw wrapped only if b[1] == ~0 */
    uint64_t d1 = a[1] - b1p;
    bw1 += (a[1] < b1p) ? 1 : 0;
    r[0] = d0;
    r[1] = d1;
    if (bw1) {
        uint64_t s0 = r[0] + p[0];
        uint64_t c = (s0 < r[0]) ? 1 : 0;
        r[0] = s0;
        r[1] = r[1] + p[1] + c;
    }
}

/* r = a*b*R^-1 mod p for a, b < p < 2^128 (CIOS, two reduction rounds).
 * Each round adds m*p (m = limb * n0) so that the limb becomes zero, then
 * shifts one limb down; m*p = lo0 + (hi0 + lo1) 2^64 + hi1 2^128, so the
 * hi0 and lo1 halves land in the same column.  After both rounds the value
 * is below 2p < 2^129, i.e. a 129-bit (res_top, res_hi, res_lo) triple, and
 * one wrapping subtraction finishes the reduction.  The result is the
 * canonical residue in [0, p). */
CA_DEV void ca_dev_mont_mul2(uint64_t r[2], const uint64_t *a, const uint64_t *b,
                             const uint64_t *p, uint64_t n0)
{
    uint64_t t[4];
    ca_dev_mulw(t, a[0], a[1], b[0], b[1]);
    /* round 0: m = t[0]*n0; t[0] + m*p[0] == 0 or 2^64 */
    uint64_t m = t[0] * n0;
    uint64_t hi0 = ca_dev_mulhi(m, p[0]); /* m*p[0]'s low word vanishes by construction */
    uint64_t lo1 = m * p[1], hi1 = ca_dev_mulhi(m, p[1]);
    uint64_t c0 = (t[0] != 0) ? 1 : 0;
    /* column 1: t1 + hi0 + lo1 + c0, carry 0..2 */
    uint64_t s1 = t[1] + hi0;
    uint64_t v1 = (s1 < t[1]) ? 1 : 0;
    uint64_t s1b = s1 + lo1;
    uint64_t v2 = (s1b < s1) ? 1 : 0;
    uint64_t T1_0 = s1b + c0;
    uint64_t v3 = (T1_0 < s1b) ? 1 : 0;
    uint64_t cv1 = v1 + v2 + v3;
    /* column 2: t2 + hi1 + cv1, carry 0..1 */
    uint64_t s2 = t[2] + hi1;
    uint64_t v4 = (s2 < t[2]) ? 1 : 0;
    uint64_t T1_1 = s2 + cv1;
    uint64_t v5 = (T1_1 < s2) ? 1 : 0;
    uint64_t cv2 = v4 + v5;
    /* column 3: t3 + cv2; its carry is the bit-128 term of the intermediate */
    uint64_t T1_2 = t[3] + cv2;
    uint64_t top = (T1_2 < t[3]) ? 1 : 0;
    /* round 1: m1 = T1_0*n0; T1_0 + m1*p[0] == 0 or 2^64 */
    uint64_t m1 = T1_0 * n0;
    uint64_t h10 = ca_dev_mulhi(m1, p[0]); /* m1*p[0]'s low word vanishes by construction */
    uint64_t l11 = m1 * p[1], h11 = ca_dev_mulhi(m1, p[1]);
    uint64_t c1 = (T1_0 != 0) ? 1 : 0;
    /* column 1 of the second sum: T1_1 + h10 + l11 + c1, carry 0..2 */
    uint64_t u1 = T1_1 + h10;
    uint64_t w1 = (u1 < T1_1) ? 1 : 0;
    uint64_t u1b = u1 + l11;
    uint64_t w2 = (u1b < u1) ? 1 : 0;
    uint64_t res_lo = u1b + c1;
    uint64_t w3 = (res_lo < u1b) ? 1 : 0;
    uint64_t cu1 = w1 + w2 + w3;
    /* column 2: T1_2 + h11 + cu1, carry 0..1 */
    uint64_t u2 = T1_2 + h11;
    uint64_t w4 = (u2 < T1_2) ? 1 : 0;
    uint64_t res_hi = u2 + cu1;
    uint64_t w5 = (res_hi < u2) ? 1 : 0;
    uint64_t cu2 = w4 + w5;
    /* result = (top + cu2)*2^128 + res_hi*2^64 + res_lo < 2p */
    uint64_t res_top = top + cu2;
    uint64_t lo = res_lo, hi = res_hi;
    if (res_top) {
        uint64_t d0 = lo - p[0];
        uint64_t bw = (lo < p[0]) ? 1 : 0;
        lo = d0;
        hi = hi - p[1] - bw;
    }
    uint64_t pair[2] = {lo, hi};
    if (ca_dev_cmp2(pair, p) >= 0) {
        uint64_t d0 = pair[0] - p[0];
        uint64_t bw = (pair[0] < p[0]) ? 1 : 0;
        r[0] = d0;
        r[1] = pair[1] - p[1] - bw;
    } else {
        r[0] = pair[0];
        r[1] = pair[1];
    }
}

/* r = a^(p-2) (Fermat inverse, Montgomery form): right-to-left binary
 * exponentiation, the same shape as the narrow kernel's ca_dev_mont_pow. */
CA_DEV void ca_dev_mont_inv2(uint64_t r[2], const uint64_t *a, const uint64_t *p, uint64_t n0,
                             const uint64_t *one)
{
    uint64_t e[2];
    uint64_t d0 = p[0] - 2;
    uint64_t bw = (p[0] < 2) ? 1 : 0;
    e[0] = d0;
    e[1] = p[1] - bw;
    uint64_t acc[2] = {one[0], one[1]};
    uint64_t base[2] = {a[0], a[1]};
    while (!ca_dev_is_zero2(e)) {
        if (e[0] & 1) ca_dev_mont_mul2(acc, acc, base, p, n0);
        ca_dev_mont_mul2(base, base, base, p, n0);
        e[0] = (e[0] >> 1) | (e[1] << 63);
        e[1] >>= 1;
    }
    r[0] = acc[0];
    r[1] = acc[1];
}

/* r = p - a (the canon path never passes a == 0). */
CA_DEV void ca_dev_neg2(uint64_t r[2], const uint64_t *a, const uint64_t *p)
{
    uint64_t d0 = p[0] - a[0];
    uint64_t bw = (p[0] < a[0]) ? 1 : 0;
    r[0] = d0;
    r[1] = p[1] - a[1] - bw;
}

/* r = v mod q for v < 2^128 and q < 2^128, by bit-serial long division.
 * Walk starts are the only users; restarts are rare compared to steps, so
 * the simplicity is worth more than the speed. */
CA_DEV void ca_dev_wide_reduct_q(uint64_t r[2], const uint64_t v[2], const uint64_t q[2])
{
    uint64_t acc[2] = {0, 0};
    for (int bit = 127; bit >= 0; bit--) {
        uint64_t vb = (bit >= 64) ? ((v[1] >> (uint32_t)(bit - 64)) & 1)
                                  : ((v[0] >> bit) & 1);
        uint64_t top = acc[1] >> 63; /* the bit shifted out of the remainder */
        acc[1] = (acc[1] << 1) | (acc[0] >> 63);
        acc[0] = (acc[0] << 1) | vb;
        /* cur = top*2^128 + acc; top == 1 makes cur >= 2^128 > q, so one
         * wrapping subtraction always suffices (cur < 2q before it). */
        if (top || ca_dev_cmp2(acc, q) >= 0) {
            uint64_t d0 = acc[0] - q[0];
            uint64_t bw = (acc[0] < q[0]) ? 1 : 0;
            acc[0] = d0;
            acc[1] = acc[1] - q[1] - bw;
        }
    }
    r[0] = acc[0];
    r[1] = acc[1];
}

/* ax += (bx, by), affine, with one inversion.  (ax, ay) is updated in place;
 * the identity, the inverse point and doubling are all handled. */
CA_DEV void ca_dev_wide_add(const ca_gpu_rho_wide_args *g, uint64_t ax[2], uint64_t ay[2],
                            const uint64_t bx[2], const uint64_t by[2])
{
    if (ca_dev_is_inf2(ax, g->p)) {
        ax[0] = bx[0];
        ax[1] = bx[1];
        ay[0] = by[0];
        ay[1] = by[1];
        return;
    }
    if (ca_dev_is_inf2(bx, g->p)) return;
    uint64_t lam[2], l2[2], nx[2], ny[2];
    if (ca_dev_eq2(ax, bx)) {
        if (!ca_dev_eq2(ay, by) || ca_dev_is_zero2(ay)) { /* inverse point */
            ax[0] = g->p[0];
            ax[1] = g->p[1];
            ay[0] = ay[1] = 0;
            return;
        }
        uint64_t xx[2], num[2], den[2], dinv[2];
        ca_dev_mont_mul2(xx, ax, ax, g->p, g->pinv);
        ca_dev_addmod2(num, xx, xx, g->p);
        ca_dev_addmod2(num, num, xx, g->p);
        ca_dev_addmod2(num, num, g->a_mont, g->p);
        ca_dev_addmod2(den, ay, ay, g->p);
        ca_dev_mont_inv2(dinv, den, g->p, g->pinv, g->one);
        ca_dev_mont_mul2(lam, num, dinv, g->p, g->pinv);
    } else {
        uint64_t dx[2], dy[2], dinv[2];
        ca_dev_submod2(dx, bx, ax, g->p);
        ca_dev_submod2(dy, by, ay, g->p);
        ca_dev_mont_inv2(dinv, dx, g->p, g->pinv, g->one);
        ca_dev_mont_mul2(lam, dy, dinv, g->p, g->pinv);
    }
    ca_dev_mont_mul2(l2, lam, lam, g->p, g->pinv);
    ca_dev_submod2(nx, l2, ax, g->p);
    ca_dev_submod2(nx, nx, bx, g->p);
    ca_dev_submod2(ny, ax, nx, g->p);
    ca_dev_mont_mul2(ny, lam, ny, g->p, g->pinv);
    ca_dev_submod2(ny, ny, ay, g->p);
    ax[0] = nx[0];
    ax[1] = nx[1];
    ay[0] = ny[0];
    ay[1] = ny[1];
}

/* (x, y) <- (x, y) + (x, y), affine, with one inversion.  Callers on the
 * prime-order subgroup never pass a 2-torsion point (y != 0 always). */
CA_DEV void ca_dev_wide_dbl(const ca_gpu_rho_wide_args *g, uint64_t x[2], uint64_t y[2])
{
    uint64_t xx[2], num[2], den[2], dinv[2], lam[2], l2[2], nx[2], ny[2];
    ca_dev_mont_mul2(xx, x, x, g->p, g->pinv);
    ca_dev_addmod2(num, xx, xx, g->p);
    ca_dev_addmod2(num, num, xx, g->p);
    ca_dev_addmod2(num, num, g->a_mont, g->p);
    ca_dev_addmod2(den, y, y, g->p);
    ca_dev_mont_inv2(dinv, den, g->p, g->pinv, g->one);
    ca_dev_mont_mul2(lam, num, dinv, g->p, g->pinv);
    ca_dev_mont_mul2(l2, lam, lam, g->p, g->pinv);
    ca_dev_submod2(nx, l2, x, g->p);
    ca_dev_submod2(nx, nx, x, g->p);
    ca_dev_submod2(ny, x, nx, g->p);
    ca_dev_mont_mul2(ny, lam, ny, g->p, g->pinv);
    ca_dev_submod2(ny, ny, y, g->p);
    x[0] = nx[0];
    x[1] = nx[1];
    y[0] = ny[0];
    y[1] = ny[1];
}

/* ---- wide walk state ------------------------------------------------------ */

typedef struct ca_dev_wide_walk {
    uint64_t x[2], y[2];
    uint64_t a[2], b[2];
    uint64_t savex[2], savey[2];
    uint64_t since_dp;
    uint32_t win, pend;
    uint32_t retry;
} ca_dev_wide_walk;

CA_DEV uint64_t ca_dev_wide_hash(const uint64_t x[2], const uint64_t y[2], const uint64_t p[2])
{
    if (ca_dev_is_inf2(x, p)) return 0x9e3779b97f4a7c15ULL;
    uint64_t h = ca_dev_mix64(x[0] ^ 0x5bd1e9955bd1e995ULL);
    h ^= ca_dev_mix64(x[1] ^ 0xa55aa55a5a5aa55aULL);
    h = ca_dev_mix64(h ^ (ca_dev_mix64(y[0]) * 0x9E3779B97F4A7C15ULL));
    h ^= ca_dev_mix64(y[1] ^ 0x243f6a8885a308d3ULL);
    return h;
}

CA_DEV void ca_dev_wide_addmod_q(uint64_t r[2], const uint64_t *alpha, const uint64_t q[2])
{
    uint64_t s0 = r[0] + alpha[0];
    uint64_t c = (s0 < r[0]) ? 1 : 0;
    uint64_t t = r[1] + alpha[1];
    uint64_t c1 = (t < r[1]) ? 1 : 0;
    uint64_t s1 = t + c;
    c1 += (s1 < t) ? 1 : 0;
    r[0] = s0;
    r[1] = s1;
    if (c1 || ca_dev_cmp2(r, q) >= 0) {
        uint64_t d0 = r[0] - q[0];
        uint64_t bw = (r[0] < q[0]) ? 1 : 0;
        r[0] = d0;
        r[1] = r[1] - q[1] - bw;
    }
}

CA_DEV void ca_dev_wide_negate_exps(const uint64_t q[2], ca_dev_wide_walk *w)
{
    if (!ca_dev_is_zero2(w->a)) {
        uint64_t d0 = q[0] - w->a[0];
        uint64_t bw = (q[0] < w->a[0]) ? 1 : 0;
        w->a[0] = d0;
        w->a[1] = q[1] - w->a[1] - bw;
    } else {
        w->a[0] = w->a[1] = 0;
    }
    if (!ca_dev_is_zero2(w->b)) {
        uint64_t d0 = q[0] - w->b[0];
        uint64_t bw = (q[0] < w->b[0]) ? 1 : 0;
        w->b[0] = d0;
        w->b[1] = q[1] - w->b[1] - bw;
    } else {
        w->b[0] = w->b[1] = 0;
    }
}

/* Canonical member of {P, -P} under the negation map; returns 1 if negated. */
CA_DEV int ca_dev_wide_canon(const ca_gpu_rho_wide_args *g, uint64_t x[2], uint64_t y[2])
{
    if (!g->negmap || ca_dev_is_inf2(x, g->p) || ca_dev_is_zero2(y)) return 0;
    uint64_t ny[2];
    ca_dev_neg2(ny, y, g->p);
    if (ca_dev_cmp2(ny, y) < 0) {
        y[0] = ny[0];
        y[1] = ny[1];
        return 1;
    }
    return 0;
}

/* Two limbs of multiplier i at WORD OFFSET j (j is a word offset into the
 * 8-word slot, not a pair index): x at 0, y at 2, alpha at 4, beta at 6.
 * On the device the table is read-only for the whole launch, so it goes
 * through the read-only data cache (__ldg). */
CA_DEV void ca_dev_wide_mult2(const ca_gpu_rho_wide_args *g, uint32_t i, uint32_t j,
                              uint64_t out[2])
{
#if defined(__CUDA_ARCH__)
    const unsigned long long *m = (const unsigned long long *)g->mult + 8 * (size_t)i + j;
    out[0] = __ldg(m);
    out[1] = __ldg(m + 1);
#else
    out[0] = g->mult[8 * (size_t)i + j];
    out[1] = g->mult[8 * (size_t)i + j + 1];
#endif
}

/* r = k*(bx,by) by double-and-add (restart seeding); k < q < 2^128.  Every
 * intermediate lies in the prime-order subgroup, so no doubling ever meets a
 * 2-torsion point. */
CA_DEV void ca_dev_wide_mul(const ca_gpu_rho_wide_args *g, uint64_t rx[2], uint64_t ry[2],
                            const uint64_t bx[2], const uint64_t by[2], const uint64_t k[2])
{
    uint64_t ax[2] = {g->p[0], g->p[1]}, ay[2] = {0, 0}; /* identity */
    uint64_t px[2] = {bx[0], bx[1]}, py[2] = {by[0], by[1]};
    uint64_t kk[2] = {k[0], k[1]};
    /* LSB-first double-and-add, the same shape as the narrow kernel's
     * ca_dev_mul: px runs through 2^i * (bx, by) while kk is consumed. */
    while (!ca_dev_is_zero2(kk)) {
        if (kk[0] & 1) ca_dev_wide_add(g, ax, ay, px, py);
        kk[0] = (kk[0] >> 1) | (kk[1] << 63);
        kk[1] >>= 1;
        if (!ca_dev_is_zero2(kk)) ca_dev_wide_dbl(g, px, py);
    }
    rx[0] = ax[0];
    rx[1] = ax[1];
    ry[0] = ay[0];
    ry[1] = ay[1];
}

/* Fresh random start Y = a*G + b*H for walk `wid` (restart counter `ctr`).
 * The 128-bit draws are reduced exactly by ca_dev_wide_reduct_q; b is forced
 * nonzero so that Y = a*G + b*H never starts at the identity with b == 0. */
CA_DEV void ca_dev_wide_walk_restart(const ca_gpu_rho_wide_args *g, ca_dev_wide_walk *w,
                                     uint32_t wid, uint64_t ctr)
{
    uint64_t s =
        g->seed ^ (0x9E3779B97F4A7C15ULL * (uint64_t)(wid + 1)) ^ (ctr * 0xD1B54A32D192ED03ULL);
    uint64_t v0 = ca_dev_splitmix(&s);
    uint64_t v1 = ca_dev_splitmix(&s);
    uint64_t v2 = ca_dev_splitmix(&s);
    uint64_t v3 = ca_dev_splitmix(&s);
    uint64_t a[2] = {v0, v1}, b[2] = {v2, v3};
    ca_dev_wide_reduct_q(w->a, a, g->q);
    ca_dev_wide_reduct_q(w->b, b, g->q);
    if (ca_dev_is_zero2(w->b)) w->b[0] = 1;
    uint64_t x1[2], y1[2], x2[2], y2[2];
    ca_dev_wide_mul(g, x1, y1, g->base_x, g->base_y, w->a);
    ca_dev_wide_mul(g, x2, y2, g->target_x, g->target_y, w->b);
    ca_dev_wide_add(g, x1, y1, x2, y2);
    w->x[0] = x1[0];
    w->x[1] = x1[1];
    w->y[0] = y1[0];
    w->y[1] = y1[1];
    if (ca_dev_wide_canon(g, w->x, w->y)) ca_dev_wide_negate_exps(g->q, w);
    w->retry = 0;
    w->pend = 0;
    w->win = 0;
    w->since_dp = 0;
}

/* One unbatched wide walk step (cycle escapes only).  The inverse-point and
 * identity cases land on the point at infinity exactly like the narrow
 * kernel's batched path, which the escape walk then re-hashes. */
CA_DEV void ca_dev_wide_walk_step_single(const ca_gpu_rho_wide_args *g, ca_dev_wide_walk *w)
{
    uint32_t i = w->retry ? w->pend
                          : (uint32_t)((ca_dev_wide_hash(w->x, w->y, g->p) >> 32) % g->r);
    for (;;) {
        uint64_t bx[2], by[2], nx[2], ny[2];
        ca_dev_wide_mult2(g, i, 0, bx);
        ca_dev_wide_mult2(g, i, 2, by);
        if (ca_dev_is_inf2(w->x, g->p)) {
            nx[0] = bx[0];
            nx[1] = bx[1];
            ny[0] = by[0];
            ny[1] = by[1];
        } else if (ca_dev_is_inf2(bx, g->p)) {
            nx[0] = w->x[0];
            nx[1] = w->x[1];
            ny[0] = w->y[0];
            ny[1] = w->y[1];
        } else if (ca_dev_eq2(w->x, bx) && (!ca_dev_eq2(w->y, by) || ca_dev_is_zero2(w->y))) {
            nx[0] = g->p[0];
            nx[1] = g->p[1];
            ny[0] = 0;
            ny[1] = 0;
        } else {
            uint64_t lam[2], l2[2];
            if (ca_dev_eq2(w->x, bx)) { /* doubling */
                uint64_t xx[2], num[2], den[2], dinv[2];
                ca_dev_mont_mul2(xx, w->x, w->x, g->p, g->pinv);
                ca_dev_addmod2(num, xx, xx, g->p);
                ca_dev_addmod2(num, num, xx, g->p);
                ca_dev_addmod2(num, num, g->a_mont, g->p);
                ca_dev_addmod2(den, w->y, w->y, g->p);
                ca_dev_mont_inv2(dinv, den, g->p, g->pinv, g->one);
                ca_dev_mont_mul2(lam, num, dinv, g->p, g->pinv);
            } else {
                uint64_t dx[2], dy[2], dinv[2];
                ca_dev_submod2(dx, bx, w->x, g->p);
                ca_dev_submod2(dy, by, w->y, g->p);
                ca_dev_mont_inv2(dinv, dx, g->p, g->pinv, g->one);
                ca_dev_mont_mul2(lam, dy, dinv, g->p, g->pinv);
            }
            ca_dev_mont_mul2(l2, lam, lam, g->p, g->pinv);
            ca_dev_submod2(nx, l2, w->x, g->p);
            ca_dev_submod2(nx, nx, bx, g->p);
            ca_dev_submod2(ny, w->x, nx, g->p);
            ca_dev_mont_mul2(ny, lam, ny, g->p, g->pinv);
            ca_dev_submod2(ny, ny, w->y, g->p);
        }
        int neg = ca_dev_wide_canon(g, nx, ny);
        uint64_t h = ca_dev_wide_hash(nx, ny, g->p);
        if (g->negmap && ((h >> 32) % g->r) == i) {
            i = (i + 1 == g->r) ? 0 : i + 1;
            continue;
        }
        w->x[0] = nx[0];
        w->x[1] = nx[1];
        w->y[0] = ny[0];
        w->y[1] = ny[1];
        uint64_t al[2], be[2];
        ca_dev_wide_mult2(g, i, 4, al);
        ca_dev_wide_mult2(g, i, 6, be);
        ca_dev_wide_addmod_q(w->a, al, g->q);
        ca_dev_wide_addmod_q(w->b, be, g->q);
        if (neg) ca_dev_wide_negate_exps(g->q, w);
        w->retry = 0;
        return;
    }
}

/* Escape a fruitless wide cycle through its minimum element (deterministic,
 * same shape as the narrow kernel's escape). */
CA_DEV void ca_dev_wide_walk_escape(const ca_gpu_rho_wide_args *g, ca_dev_wide_walk *w)
{
    ca_dev_wide_walk cur = *w;
    cur.retry = 0;
    ca_dev_wide_walk best = cur;
    uint64_t besth = ca_dev_wide_hash(cur.x, cur.y, g->p);
    for (uint32_t k = 0; k < 4 * CA_GPU_WINDOW; k++) {
        ca_dev_wide_walk_step_single(g, &cur);
        if (ca_dev_eq2(cur.x, w->x) && ca_dev_eq2(cur.y, w->y)) break;
        uint64_t h = ca_dev_wide_hash(cur.x, cur.y, g->p);
        if (h < besth) {
            besth = h;
            best = cur;
        }
    }
    w->x[0] = best.x[0];
    w->x[1] = best.x[1];
    w->y[0] = best.y[0];
    w->y[1] = best.y[1];
    if (!ca_dev_is_inf2(w->x, g->p) && !ca_dev_is_zero2(w->y))
        ca_dev_wide_dbl(g, w->x, w->y);
    /* the exponents double along with the point: 2*best.a, 2*best.b */
    w->a[0] = best.a[0];
    w->a[1] = best.a[1];
    w->b[0] = best.b[0];
    w->b[1] = best.b[1];
    ca_dev_wide_addmod_q(w->a, w->a, g->q);
    ca_dev_wide_addmod_q(w->b, w->b, g->q);
    if (ca_dev_wide_canon(g, w->x, w->y)) ca_dev_wide_negate_exps(g->q, w);
    w->retry = 0;
    w->win = 0;
}

CA_DEV void ca_dev_wide_walk_load(const ca_gpu_rho_wide_args *g, ca_dev_wide_walk *w,
                                  uint32_t wid)
{
    const uint64_t *s = g->state + 8 * (size_t)wid;
    const uint64_t *a = g->aux + CA_WGPU_AUX * (size_t)wid;
    w->x[0] = s[0];
    w->x[1] = s[1];
    w->y[0] = s[2];
    w->y[1] = s[3];
    w->a[0] = s[4];
    w->a[1] = s[5];
    w->b[0] = s[6];
    w->b[1] = s[7];
    w->pend = (uint32_t)a[CA_WGPU_AUX_CTL];
    w->retry = (uint32_t)(a[CA_WGPU_AUX_CTL] >> 63);
    w->win = (uint32_t)a[CA_WGPU_AUX_WIN];
    w->savex[0] = a[CA_WGPU_AUX_SAVEX];
    w->savex[1] = a[CA_WGPU_AUX_SAVEX1];
    w->savey[0] = a[CA_WGPU_AUX_SAVEY];
    w->savey[1] = a[CA_WGPU_AUX_SAVEY1];
    w->since_dp = a[CA_WGPU_AUX_SINCEDP];
}

CA_DEV void ca_dev_wide_walk_store(const ca_gpu_rho_wide_args *g, const ca_dev_wide_walk *w,
                                   uint32_t wid)
{
    uint64_t *s = g->state + 8 * (size_t)wid;
    uint64_t *a = g->aux + CA_WGPU_AUX * (size_t)wid;
    s[0] = w->x[0];
    s[1] = w->x[1];
    s[2] = w->y[0];
    s[3] = w->y[1];
    s[4] = w->a[0];
    s[5] = w->a[1];
    s[6] = w->b[0];
    s[7] = w->b[1];
    a[CA_WGPU_AUX_CTL] = ((uint64_t)w->retry << 63) | w->pend;
    a[CA_WGPU_AUX_WIN] = w->win;
    a[CA_WGPU_AUX_SAVEX] = w->savex[0];
    a[CA_WGPU_AUX_SAVEX1] = w->savex[1];
    a[CA_WGPU_AUX_SAVEY] = w->savey[0];
    a[CA_WGPU_AUX_SAVEY1] = w->savey[1];
    a[CA_WGPU_AUX_SINCEDP] = w->since_dp;
}

/*
 * The wide kernel body for one thread: CA_GPU_W walks, `steps` iterations,
 * batched inversion across the thread's walks.  Identical on device and in
 * the emulator.
 */
CA_DEV void ca_dev_rho_wide_thread(const ca_gpu_rho_wide_args *g, uint32_t tid)
{
    if (tid >= g->nthreads) return;
    const uint64_t *p = g->p, *q = g->q;
    ca_dev_wide_walk w[CA_GPU_W];
    uint32_t idx[CA_GPU_W];
    uint64_t den[CA_GPU_W][2], pre[CA_GPU_W][2];
    const uint32_t wid0 = tid * CA_GPU_W;
    const uint64_t abandon = (uint64_t)24 << g->abandon_shift;

    for (int k = 0; k < CA_GPU_W; k++) {
        uint32_t wid = wid0 + k;
        ca_dev_wide_walk_load(g, &w[k], wid);
        if (g->restart[wid]) {
            g->restart[wid] = 0;
            uint64_t *ax = g->aux + CA_WGPU_AUX * (size_t)wid;
            ax[CA_WGPU_AUX_RESTARTS]++;
            ca_dev_wide_walk_restart(g, &w[k], wid, ax[CA_WGPU_AUX_RESTARTS]);
        }
    }

    for (uint32_t step = 0; step < g->steps; step++) {
        for (int k = 0; k < CA_GPU_W; k++) {
            uint64_t h = ca_dev_wide_hash(w[k].x, w[k].y, p);
            idx[k] = w[k].retry ? w[k].pend : (uint32_t)((h >> 32) % g->r);
        }
        /* batched affine addition: denominators, prefix products, one
         * inversion per thread per step, then the unwinding additions. */
        for (int k = 0; k < CA_GPU_W; k++) {
            uint32_t i = idx[k];
            uint64_t bx[2], by[2], d[2];
            ca_dev_wide_mult2(g, i, 0, bx);
            ca_dev_wide_mult2(g, i, 2, by);
            if (ca_dev_is_inf2(w[k].x, p) || ca_dev_is_inf2(bx, p)) {
                d[0] = g->one[0];
                d[1] = g->one[1];
            } else if (ca_dev_eq2(w[k].x, bx)) {
                if (ca_dev_eq2(w[k].y, by) && !ca_dev_is_zero2(w[k].y))
                    ca_dev_addmod2(d, w[k].y, w[k].y, p);
                else {
                    d[0] = g->one[0];
                    d[1] = g->one[1];
                }
            } else {
                ca_dev_submod2(d, bx, w[k].x, p);
            }
            den[k][0] = d[0];
            den[k][1] = d[1];
            if (k)
                ca_dev_mont_mul2(pre[k], pre[k - 1], d, p, g->pinv);
            else {
                pre[k][0] = d[0];
                pre[k][1] = d[1];
            }
        }
        uint64_t inv[2];
        ca_dev_mont_inv2(inv, pre[CA_GPU_W - 1], p, g->pinv, g->one);
        for (int k = CA_GPU_W - 1; k >= 0; k--) {
            uint64_t di[2];
            if (k)
                ca_dev_mont_mul2(di, inv, pre[k - 1], p, g->pinv);
            else {
                di[0] = inv[0];
                di[1] = inv[1];
            }
            ca_dev_mont_mul2(inv, inv, den[k], p, g->pinv);
            uint32_t i = idx[k];
            uint64_t bx[2], by[2], nx[2], ny[2];
            ca_dev_wide_mult2(g, i, 0, bx);
            ca_dev_wide_mult2(g, i, 2, by);
            if (ca_dev_is_inf2(w[k].x, p)) {
                nx[0] = bx[0];
                nx[1] = bx[1];
                ny[0] = by[0];
                ny[1] = by[1];
            } else if (ca_dev_is_inf2(bx, p)) {
                nx[0] = w[k].x[0];
                nx[1] = w[k].x[1];
                ny[0] = w[k].y[0];
                ny[1] = w[k].y[1];
            } else if (ca_dev_eq2(w[k].x, bx)) {
                if (ca_dev_eq2(w[k].y, by) && !ca_dev_is_zero2(w[k].y)) {
                    uint64_t xx[2], num[2], lam[2], l2[2];
                    ca_dev_mont_mul2(xx, w[k].x, w[k].x, p, g->pinv);
                    ca_dev_addmod2(num, xx, xx, p);
                    ca_dev_addmod2(num, num, xx, p);
                    ca_dev_addmod2(num, num, g->a_mont, p);
                    ca_dev_mont_mul2(lam, num, di, p, g->pinv);
                    ca_dev_mont_mul2(l2, lam, lam, p, g->pinv);
                    ca_dev_submod2(nx, l2, w[k].x, p);
                    ca_dev_submod2(nx, nx, bx, p);
                    ca_dev_submod2(ny, w[k].x, nx, p);
                    ca_dev_mont_mul2(ny, lam, ny, p, g->pinv);
                    ca_dev_submod2(ny, ny, w[k].y, p);
                } else {
                    nx[0] = p[0];
                    nx[1] = p[1];
                    ny[0] = 0;
                    ny[1] = 0;
                }
            } else {
                uint64_t dy[2], lam[2], l2[2];
                ca_dev_submod2(dy, by, w[k].y, p);
                ca_dev_mont_mul2(lam, dy, di, p, g->pinv);
                ca_dev_mont_mul2(l2, lam, lam, p, g->pinv);
                ca_dev_submod2(nx, l2, w[k].x, p);
                ca_dev_submod2(nx, nx, bx, p);
                ca_dev_submod2(ny, w[k].x, nx, p);
                ca_dev_mont_mul2(ny, lam, ny, p, g->pinv);
                ca_dev_submod2(ny, ny, w[k].y, p);
            }
            int neg = ca_dev_wide_canon(g, nx, ny);
            uint64_t h = ca_dev_wide_hash(nx, ny, p);
            if (g->negmap && ((h >> 32) % g->r) == i) {
                w[k].pend = (i + 1 == g->r) ? 0 : i + 1;
                w[k].retry = 1;
                continue;
            }
            w[k].retry = 0;
            w[k].x[0] = nx[0];
            w[k].x[1] = nx[1];
            w[k].y[0] = ny[0];
            w[k].y[1] = ny[1];
            uint64_t al[2], be[2];
            ca_dev_wide_mult2(g, i, 4, al);
            ca_dev_wide_mult2(g, i, 6, be);
            ca_dev_wide_addmod_q(w[k].a, al, q);
            ca_dev_wide_addmod_q(w[k].b, be, q);
            if (neg) ca_dev_wide_negate_exps(q, &w[k]);
            w[k].since_dp++;
            if (g->negmap) {
                if (w[k].win == 0) {
                    w[k].savex[0] = w[k].x[0];
                    w[k].savex[1] = w[k].x[1];
                    w[k].savey[0] = w[k].y[0];
                    w[k].savey[1] = w[k].y[1];
                    w[k].win = CA_GPU_WINDOW;
                } else {
                    w[k].win--;
                    if (ca_dev_eq2(w[k].x, w[k].savex) && ca_dev_eq2(w[k].y, w[k].savey)) {
                        ca_dev_wide_walk_escape(g, &w[k]);
                        h = ca_dev_wide_hash(w[k].x, w[k].y, p);
                    }
                }
            }
            if ((h & g->dp_mask) == 0) {
                uint32_t slot = ca_dev_dp_reserve(g->dp_count);
                if (slot < g->dp_cap) {
                    uint64_t *rec = g->dp_out + 6 * (size_t)slot;
                    rec[0] = h;
                    rec[1] = w[k].a[0];
                    rec[2] = w[k].a[1];
                    rec[3] = w[k].b[0];
                    rec[4] = w[k].b[1];
                    rec[5] = wid0 + k;
                }
                w[k].since_dp = 0;
            } else if (w[k].since_dp > abandon) {
                uint64_t *ax = g->aux + CA_WGPU_AUX * (size_t)(wid0 + k);
                ax[CA_WGPU_AUX_RESTARTS]++;
                ca_dev_wide_walk_restart(g, &w[k], wid0 + k, ax[CA_WGPU_AUX_RESTARTS]);
            }
        }
    }
    for (int k = 0; k < CA_GPU_W; k++) ca_dev_wide_walk_store(g, &w[k], wid0 + k);
}

#endif /* CA_DEVICE_CUH */
