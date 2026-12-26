/*
 * wide_solve.c - discrete-log solvers on the 256-bit groups of ca_wide.h.
 *
 *   ca_wbsgs_solve      baby-step giant-step on [lo, lo + width]
 *   ca_wkangaroo_solve  van Oorschot-Wiener kangaroos on [lo, lo + width]
 *   ca_wrho_solve       r-adding Pollard rho in a prime-order subgroup
 *   ca_wpohlig_hellman  Pohlig-Hellman over an order up to 2^256, exact CRT
 *
 * The interval offset lo, the group order and the answer are 256 bits wide;
 * the searched quantity (interval width, prime factor) is below 2^64.  The
 * curve walks share one field inversion across a batch of points
 * (ca_wide_batch_add, ca_wide_jac_batch_affine).  Every result is checked
 * by a scalar multiplication before it is returned.
 */
#include <stdlib.h>
#include <string.h>

#include "ca_internal.h"
#include "wide_internal.h"

#define WBLOCK 512

/* Hash of the x coordinate only: P and -P collide, which BSGS uses to test
 * two candidates per hit. */
static uint64_t hx(const ca_wgroup *g, const ca_welem *a)
{
    if (g->kind == CA_GROUP_EC && a->inf) return UINT64_C(0x5bd1e9955bd1e995);
    return cw_hash_limbs(&a->x, 7);
}

static void add_stats(ca_stats *st, uint64_t ops, uint64_t entries, double t0)
{
    if (!st) return;
    st->group_ops += ops;
    st->table_entries += entries;
    st->seconds += ca_now() - t0;
    st->threads = 1;
}

/* x * base == target? */
static int verify(const ca_wgroup *g, const ca_welem *base, const ca_welem *target,
                  const ca_u256 *x)
{
    ca_welem t;
    ca_wgroup_mul(g, &t, base, x);
    return ca_wgroup_equal(g, &t, target);
}

static void u256_from_u128(ca_u256 *r, ca_u128 v)
{
    r->w[0] = (uint64_t)v;
    r->w[1] = (uint64_t)(v >> 64);
    r->w[2] = r->w[3] = 0;
}

static void mul_u128(const ca_wgroup *g, ca_welem *r, const ca_welem *a, ca_u128 k)
{
    ca_u256 kk;
    u256_from_u128(&kk, k);
    ca_wgroup_mul(g, r, a, &kk);
}

/* r = a - k * base */
static void sub_multiple(const ca_wgroup *g, ca_welem *r, const ca_welem *a, const ca_welem *base,
                         const ca_u256 *k)
{
    ca_welem t;
    ca_wgroup_mul(g, &t, base, k);
    ca_wgroup_inv(g, &t, &t);
    ca_wgroup_op(g, r, a, &t);
}

static int check_inputs(const ca_wgroup *g, const ca_welem *base, const ca_welem *target)
{
    if (!g || !base || !target) return 0;
    if (!ca_wgroup_is_valid(g, base) || !ca_wgroup_is_valid(g, target)) {
        ca_set_error("base or target is not a valid group element");
        return 0;
    }
    return 1;
}

/* ---- baby-step giant-step ------------------------------------------------ */

/* Points P, P + S, P + 2S, ... (n of them, affine) and the next point. */
static void chain_block(const ca_wgroup *g, ca_welem *out, ca_welem *next, const ca_welem *start,
                        const ca_welem *step, size_t n, cw_jac *jac, ca_u256 *scratch)
{
    if (g->kind == CA_GROUP_ZP) {
        ca_welem cur = *start;
        for (size_t k = 0; k < n; k++) {
            out[k] = cur;
            ca_wgroup_op(g, &cur, &cur, step);
        }
        *next = cur;
        return;
    }
    cw_jac J;
    ca_wide_jac_from_affine(g, &J, start);
    for (size_t k = 0; k <= n; k++) {
        jac[k] = J;
        ca_wide_jac_madd(g, &J, &J, step);
    }
    ca_wide_jac_batch_affine(g, out, jac, n + 1, scratch);
    *next = out[n];
}

ca_status ca_wbsgs_solve(const ca_wgroup *g, const ca_welem *base, const ca_welem *target,
                         const ca_u256 *lo, uint64_t width, const ca_bsgs_params *params,
                         ca_u256 *x, ca_stats *st)
{
    if (!check_inputs(g, base, target) || !lo || !x) return CA_ERR_INVALID;
    ca_u256 top;
    ca_u256 wv;
    ca_u256_from_u64(&wv, width);
    if (ca_u256_add(&top, lo, &wv)) {
        ca_set_error("lo + width exceeds 2^256");
        return CA_ERR_INVALID;
    }
    ca_bsgs_params def;
    if (!params) {
        ca_bsgs_params_default(&def);
        params = &def;
    }
    double t0 = ca_now();
    uint64_t m = params->table_size ? params->table_size : ca_isqrt(width) + 1;
    if (m > (UINT64_C(1) << 30)) {
        ca_set_error("BSGS table of %llu entries is too large; use kangaroo",
                     (unsigned long long)m);
        return CA_ERR_LIMIT;
    }
    uint64_t giants = width / m + 1;
    ca_welem Hp; /* target - lo * base: the answer is lo + (i m + j) */
    sub_multiple(g, &Hp, target, base, lo);
    uint64_t ops = 2 * ca_u256_bits(lo) + 2;

    ca_htab1 tab;
    if (ca_htab1_init(&tab, (size_t)m) != CA_OK) return CA_ERR_NOMEM;
    ca_welem *aff = malloc((WBLOCK + 1) * sizeof(ca_welem));
    cw_jac *jac = malloc((WBLOCK + 1) * sizeof(cw_jac));
    ca_u256 *scratch = malloc((WBLOCK + 1) * sizeof(ca_u256));
    ca_status rc = CA_ERR_NOT_FOUND;
    if (!aff || !jac || !scratch) {
        rc = CA_ERR_NOMEM;
        goto done;
    }
    ca_welem cur;
    ca_wgroup_identity(g, &cur);
    for (uint64_t j0 = 0; j0 < m; j0 += WBLOCK) {
        size_t n = (size_t)ca_min_u64(WBLOCK, m - j0);
        chain_block(g, aff, &cur, &cur, base, n, jac, scratch);
        for (size_t k = 0; k < n; k++) {
            if (ca_htab1_insert(&tab, hx(g, &aff[k]), j0 + k, NULL) < 0) {
                rc = CA_ERR_NOMEM;
                goto done;
            }
        }
        ops += n;
    }
    ca_welem step; /* -(m * base) */
    ca_wgroup_mul_u64(g, &step, base, m);
    ca_wgroup_inv(g, &step, &step);
    cur = Hp;
    for (uint64_t i0 = 0; i0 < giants; i0 += WBLOCK) {
        size_t n = (size_t)ca_min_u64(WBLOCK, giants - i0);
        chain_block(g, aff, &cur, &cur, &step, n, jac, scratch);
        ops += n;
        for (size_t k = 0; k < n; k++) {
            uint64_t j;
            if (!ca_htab1_find(&tab, hx(g, &aff[k]), &j)) continue;
            ca_u128 im = (ca_u128)(i0 + k) * m;
            ca_u128 cands[2] = {im + j, im >= j ? im - j : (ca_u128)-1};
            for (int c = 0; c < (g->kind == CA_GROUP_EC ? 2 : 1); c++) {
                if (cands[c] > width) continue;
                ca_u256 off, X;
                u256_from_u128(&off, cands[c]);
                ca_u256_add(&X, lo, &off);
                ops += 2 * (uint64_t)ca_u256_bits(&X);
                if (verify(g, base, target, &X)) {
                    *x = X;
                    rc = CA_OK;
                    goto done;
                }
            }
        }
        if (params->max_ops && ops >= params->max_ops) {
            rc = CA_ERR_LIMIT;
            goto done;
        }
    }
done:
    add_stats(st, ops, tab.count, t0);
    if (st) st->bytes_peak = ca_max_u64(st->bytes_peak, ca_htab1_bytes(&tab));
    ca_htab1_free(&tab);
    free(aff);
    free(jac);
    free(scratch);
    return rc;
}

/* ---- kangaroo ------------------------------------------------------------ */

typedef struct wroo {
    ca_u128 dist; /* tame: exponent; wild: offset from the answer x' */
    uint64_t since_dp;
    int wild;
} wroo;

static void roo_start(const ca_wgroup *g, wroo *r, ca_welem *P, const ca_welem *base,
                      const ca_welem *Hp, ca_u128 mid, uint64_t spread, ca_rng *rng, int wild)
{
    uint64_t off = ca_rng_below(rng, spread + 1);
    r->wild = wild;
    r->since_dp = 0;
    if (wild) {
        r->dist = off;
        ca_welem t;
        ca_wgroup_mul_u64(g, &t, base, off);
        ca_wgroup_op(g, P, Hp, &t);
    } else {
        r->dist = mid + off;
        mul_u128(g, P, base, r->dist);
    }
}

ca_status ca_wkangaroo_solve(const ca_wgroup *g, const ca_welem *base, const ca_welem *target,
                             const ca_u256 *lo, uint64_t width, const ca_kangaroo_params *params,
                             ca_u256 *x, ca_stats *st)
{
    if (!check_inputs(g, base, target) || !lo || !x) return CA_ERR_INVALID;
    ca_u256 top, wv;
    ca_u256_from_u64(&wv, width);
    if (ca_u256_add(&top, lo, &wv)) {
        ca_set_error("lo + width exceeds 2^256");
        return CA_ERR_INVALID;
    }
    ca_kangaroo_params def;
    if (!params) {
        ca_kangaroo_params_default(&def);
        params = &def;
    }
    double t0 = ca_now();
    ca_welem Hp;
    sub_multiple(g, &Hp, target, base, lo);
    uint64_t ops = 2 * ca_u256_bits(lo) + 2;
    /* Tiny intervals: walk them directly. */
    if (width < 64) {
        ca_welem cur;
        ca_wgroup_identity(g, &cur);
        for (uint64_t i = 0; i <= width; i++, ops++) {
            if (ca_wgroup_equal(g, &cur, &Hp)) {
                ca_u256 off;
                ca_u256_from_u64(&off, i);
                ca_u256_add(x, lo, &off);
                add_stats(st, ops, 0, t0);
                return CA_OK;
            }
            ca_wgroup_op(g, &cur, &cur, base);
        }
        add_stats(st, ops, 0, t0);
        return CA_ERR_NOT_FOUND;
    }

    uint64_t sqrt_w = ca_isqrt(width) + 1;
    uint32_t herd = params->herd_size;
    if (herd == 0) {
        herd = g->kind == CA_GROUP_EC ? 32 : 8;
        uint64_t cap = sqrt_w / 1536u;
        if (cap < 1) cap = 1;
        if (herd > cap) herd = (uint32_t)cap;
    }
    if (herd > 4096) herd = 4096;
    uint32_t total = 2 * herd;
    double mean_target = (double)total * (double)sqrt_w / 4.0;
    if (mean_target < 2) mean_target = 2;
    uint32_t nj = params->jumps;
    if (nj == 0) {
        nj = 1;
        while (nj < 63 && ((double)((UINT64_C(1) << nj) - 1) / (double)nj) < mean_target) nj++;
    }
    if (nj > 63) nj = 63;
    int dp = params->dp_bits;
    if (dp > 40) dp = 40;
    if (dp < 0) {
        double per_roo = 2.0 * (double)sqrt_w / (32.0 * total);
        dp = 0;
        while (per_roo >= 2.0 && dp < 40) {
            per_roo /= 2;
            dp++;
        }
    }
    if (!cw_is_zero(&g->order)) { /* 2^dp <= sqrt(order) / 4, as in kangaroo.c */
        int dp_cap = (int)ca_u256_bits(&g->order) / 2 - 2;
        if (dp_cap < 0) dp_cap = 0;
        if (dp > dp_cap) dp = dp_cap;
    }
    const uint64_t dp_mask = dp ? (UINT64_C(1) << dp) - 1 : 0;
    double guard_d = 256.0 * (double)sqrt_w + 64.0 * total * (double)(UINT64_C(1) << dp) +
                     (params->jumps ? 4.0 * (double)width : 0.0) + 1048576.0;
    const uint64_t guard = guard_d < 0x1p63 ? (uint64_t)guard_d : UINT64_MAX;

    ca_welem *J = malloc(nj * sizeof(ca_welem));
    ca_welem *P = malloc(total * sizeof(ca_welem));
    const ca_welem **madd = malloc(total * sizeof(*madd));
    wroo *roos = malloc(total * sizeof(wroo));
    uint64_t *hs = malloc(total * sizeof(uint64_t));
    uint32_t *jidx = malloc(total * sizeof(uint32_t));
    ca_u256 *scratch = malloc(2 * (size_t)total * sizeof(ca_u256));
    ca_htab tab;
    ca_status rc = CA_ERR_NOT_FOUND;
    if (!J || !P || !madd || !roos || !hs || !jidx || !scratch ||
        ca_htab_init(&tab, 4096) != CA_OK) {
        free(J);
        free(P);
        free(madd);
        free(roos);
        free(hs);
        free(jidx);
        free(scratch);
        return CA_ERR_NOMEM;
    }
    for (uint32_t j = 0; j < nj; j++) {
        ca_wgroup_mul_u64(g, &J[j], base, UINT64_C(1) << j);
        ops += 2u * (uint64_t)j;
    }
    ca_rng rng;
    ca_rng_seed(&rng, ca_seed_or_random(params->seed));
    const ca_u128 mid = width / 2;
    uint64_t spread = (uint64_t)(mean_target / (double)herd) * herd + 1;
    for (uint32_t i = 0; i < total; i++) {
        roo_start(g, &roos[i], &P[i], base, &Hp, mid, spread, &rng, i >= herd);
        hs[i] = ca_wgroup_hash(g, &P[i]);
        ops += 128;
    }
    const uint64_t max_ops = params->max_ops;
    uint64_t dps = 0, restarts = 0;
    for (;;) {
        for (uint32_t i = 0; i < total; i++) {
            jidx[i] = (uint32_t)((hs[i] >> 32) % nj);
            madd[i] = &J[jidx[i]];
        }
        ca_wide_batch_add(g, P, madd, total, scratch);
        ops += total;
        for (uint32_t i = 0; i < total; i++) {
            wroo *r = &roos[i];
            r->dist += (ca_u128)1 << jidx[i];
            r->since_dp++;
            uint64_t h = ca_wgroup_hash(g, &P[i]);
            hs[i] = h;
            if ((h & dp_mask) == 0) {
                dps++;
                r->since_dp = 0;
                uint64_t v0 = (uint64_t)r->dist;
                uint64_t v1 = ((uint64_t)(r->dist >> 64) << 1) | (uint64_t)r->wild;
                uint64_t o0, o1;
                int found = ca_htab_insert(&tab, h, v0, v1, &o0, &o1);
                if (found < 0) {
                    rc = CA_ERR_NOMEM;
                    goto done;
                }
                if (found == 1) {
                    int other_wild = (int)(o1 & 1);
                    ca_u128 other = ((ca_u128)(o1 >> 1) << 64) | o0;
                    if (other_wild != r->wild) {
                        ca_u128 tame = r->wild ? other : r->dist;
                        ca_u128 wildd = r->wild ? r->dist : other;
                        if (tame >= wildd && tame - wildd <= width) {
                            ca_u256 off, X;
                            u256_from_u128(&off, tame - wildd);
                            ca_u256_add(&X, lo, &off);
                            ops += 2 * (uint64_t)ca_u256_bits(&X);
                            if (verify(g, base, target, &X)) {
                                *x = X;
                                rc = CA_OK;
                                goto done;
                            }
                        }
                    }
                    /* Same herd (or an unusable pair): restart this one. */
                    roo_start(g, r, &P[i], base, &Hp, mid, spread, &rng, r->wild);
                    hs[i] = ca_wgroup_hash(g, &P[i]);
                    restarts++;
                    ops += 128;
                }
            } else if (r->since_dp > (UINT64_C(20) << dp) + 1000) {
                roo_start(g, r, &P[i], base, &Hp, mid, spread, &rng, r->wild);
                hs[i] = ca_wgroup_hash(g, &P[i]);
                restarts++;
                ops += 128;
            }
        }
        if (max_ops && ops >= max_ops) {
            rc = CA_ERR_LIMIT;
            break;
        }
        if (!max_ops && ops >= guard) {
            ca_set_error("kangaroo: no logarithm in [lo, lo + width] after %llu operations",
                         (unsigned long long)ops);
            rc = CA_ERR_NOT_FOUND;
            break;
        }
    }
done:
    if (st) {
        st->iterations += dps;
        st->collisions += restarts;
        st->bytes_peak = ca_max_u64(st->bytes_peak, ca_htab_bytes(&tab));
    }
    add_stats(st, ops, tab.count, t0);
    ca_htab_free(&tab);
    free(J);
    free(P);
    free(madd);
    free(roos);
    free(hs);
    free(jidx);
    free(scratch);
    return rc;
}

/* ---- Pollard rho in a prime-order subgroup ------------------------------- */

static uint64_t addmod64(uint64_t a, uint64_t b, uint64_t q)
{
    return (uint64_t)(((ca_u128)a + b) % q);
}

static uint64_t submod64(uint64_t a, uint64_t b, uint64_t q)
{
    return a >= b ? a - b : (uint64_t)((ca_u128)a + q - b);
}

static void rho_start(const ca_wgroup *g, ca_welem *P, uint64_t *a, uint64_t *b,
                      const ca_welem *base, const ca_welem *target, uint64_t q, ca_rng *rng)
{
    *a = ca_rng_below(rng, q);
    *b = 1 + ca_rng_below(rng, q - 1);
    ca_welem t1, t2;
    ca_wgroup_mul_u64(g, &t1, base, *a);
    ca_wgroup_mul_u64(g, &t2, target, *b);
    ca_wgroup_op(g, P, &t1, &t2);
}

ca_status ca_wrho_solve(const ca_wgroup *g, const ca_welem *base, const ca_welem *target,
                        uint64_t q, const ca_rho_params *params, uint64_t *x, ca_stats *st)
{
    if (!check_inputs(g, base, target) || !x || q < 2) return CA_ERR_INVALID;
    ca_rho_params def;
    if (!params) {
        ca_rho_params_default(&def);
        params = &def;
    }
    double t0 = ca_now();
    uint64_t ops = 0;
    if (ca_wgroup_is_identity(g, target)) {
        *x = 0;
        add_stats(st, 0, 0, t0);
        return CA_OK;
    }
    if (q < 4096) { /* small: enumerate */
        ca_welem cur;
        ca_wgroup_identity(g, &cur);
        for (uint64_t i = 0; i < q; i++, ops++) {
            if (ca_wgroup_equal(g, &cur, target)) {
                *x = i;
                add_stats(st, ops, 0, t0);
                return CA_OK;
            }
            ca_wgroup_op(g, &cur, &cur, base);
        }
        add_stats(st, ops, 0, t0);
        return CA_ERR_NOT_FOUND;
    }
    uint32_t r = params->r ? params->r : 32;
    uint32_t W =
        params->walks_per_thread ? params->walks_per_thread : (g->kind == CA_GROUP_EC ? 128u : 16u);
    if (W > 65536) W = 65536;
    double expected = 1.2533 * (double)(ca_isqrt(q) + 1);
    int dp = params->dp_bits;
    if (dp < 0) {
        double per = expected / (32.0 * W);
        dp = 0;
        while (per >= 2.0 && dp < 40) {
            per /= 2;
            dp++;
        }
    }
    {
        int lgq = 0;
        while ((q >> lgq) > 1) lgq++;
        int dp_cap = lgq / 2 - 2;
        if (dp_cap < 0) dp_cap = 0;
        if (dp > dp_cap) dp = dp_cap;
    }
    const uint64_t dp_mask = dp ? (UINT64_C(1) << dp) - 1 : 0;
    double guard_d = 64.0 * expected + 64.0 * W * (double)(UINT64_C(1) << dp) + 1048576.0;
    const uint64_t guard = guard_d < 0x1p63 ? (uint64_t)guard_d : UINT64_MAX;

    ca_welem *M = malloc(r * sizeof(ca_welem));
    uint64_t *mc = malloc(r * sizeof(uint64_t)), *md = malloc(r * sizeof(uint64_t));
    ca_welem *P = malloc(W * sizeof(ca_welem));
    const ca_welem **madd = malloc(W * sizeof(*madd));
    uint64_t *wa = malloc(W * sizeof(uint64_t)), *wb = malloc(W * sizeof(uint64_t));
    uint64_t *hs = malloc(W * sizeof(uint64_t)), *since = calloc(W, sizeof(uint64_t));
    ca_u256 *scratch = malloc(2 * (size_t)W * sizeof(ca_u256));
    ca_htab tab;
    ca_status rc = CA_ERR_NOT_FOUND;
    if (!M || !mc || !md || !P || !madd || !wa || !wb || !hs || !since || !scratch ||
        ca_htab_init(&tab, 4096) != CA_OK) {
        free(M);
        free(mc);
        free(md);
        free(P);
        free(madd);
        free(wa);
        free(wb);
        free(hs);
        free(since);
        free(scratch);
        return CA_ERR_NOMEM;
    }
    ca_rng rng;
    ca_rng_seed(&rng, ca_seed_or_random(params->seed));
    for (uint32_t j = 0; j < r; j++) {
        rho_start(g, &M[j], &mc[j], &md[j], base, target, q, &rng);
        ops += 192;
    }
    for (uint32_t w = 0; w < W; w++) {
        rho_start(g, &P[w], &wa[w], &wb[w], base, target, q, &rng);
        hs[w] = ca_wgroup_hash(g, &P[w]);
        ops += 192;
    }
    const uint64_t max_ops = params->max_ops;
    uint64_t dps = 0, restarts = 0;
    for (;;) {
        for (uint32_t w = 0; w < W; w++) {
            uint32_t j = (uint32_t)((hs[w] >> 32) % r);
            madd[w] = &M[j];
            wa[w] = addmod64(wa[w], mc[j], q);
            wb[w] = addmod64(wb[w], md[j], q);
        }
        ca_wide_batch_add(g, P, madd, W, scratch);
        ops += W;
        for (uint32_t w = 0; w < W; w++) {
            uint64_t h = ca_wgroup_hash(g, &P[w]);
            hs[w] = h;
            since[w]++;
            int restart = 0;
            if ((h & dp_mask) == 0) {
                dps++;
                uint64_t oa, ob;
                int found = ca_htab_insert(&tab, h, wa[w], wb[w], &oa, &ob);
                if (found < 0) {
                    rc = CA_ERR_NOMEM;
                    goto done;
                }
                if (found == 1 && ob != wb[w]) {
                    /* oa + ob x = wa + wb x  =>  x = (oa - wa) / (wb - ob) */
                    uint64_t num = submod64(oa, wa[w], q), den = submod64(wb[w], ob, q);
                    uint64_t inv = ca_invmod(den, q);
                    if (inv) {
                        uint64_t cand = (uint64_t)(((ca_u128)num * inv) % q);
                        ca_u256 X;
                        ca_u256_from_u64(&X, cand);
                        ops += 128;
                        if (verify(g, base, target, &X)) {
                            *x = cand;
                            rc = CA_OK;
                            goto done;
                        }
                    }
                }
                restart = 1; /* a fresh walk after every distinguished point */
            } else if (since[w] > (UINT64_C(20) << dp) + 1000) {
                restart = 1;
                restarts++;
            }
            if (restart) {
                rho_start(g, &P[w], &wa[w], &wb[w], base, target, q, &rng);
                hs[w] = ca_wgroup_hash(g, &P[w]);
                since[w] = 0;
                ops += 192;
            }
        }
        if (max_ops && ops >= max_ops) {
            rc = CA_ERR_LIMIT;
            break;
        }
        if (!max_ops && ops >= guard) {
            ca_set_error("rho: no collision after %llu operations (is the target in <base>?)",
                         (unsigned long long)ops);
            rc = CA_ERR_NOT_FOUND;
            break;
        }
    }
done:
    if (st) {
        st->iterations += dps;
        st->collisions += restarts;
        st->bytes_peak = ca_max_u64(st->bytes_peak, ca_htab_bytes(&tab));
    }
    add_stats(st, ops, tab.count, t0);
    ca_htab_free(&tab);
    free(M);
    free(mc);
    free(md);
    free(P);
    free(madd);
    free(wa);
    free(wb);
    free(hs);
    free(since);
    free(scratch);
    return rc;
}

/* ---- Pohlig-Hellman -------------------------------------------------------- */

void ca_wdlog_params_default(ca_wdlog_params *p)
{
    memset(p, 0, sizeof(*p));
    ca_bsgs_params_default(&p->bsgs);
    ca_rho_params_default(&p->rho);
}

/* log of h to base gamma (prime order q < 2^64). */
static ca_status solve_prime(const ca_wgroup *g, const ca_welem *gamma, const ca_welem *h,
                             uint64_t q, const ca_wdlog_params *params, uint64_t *d, ca_stats *st)
{
    if (ca_wgroup_is_identity(g, h)) {
        *d = 0;
        return CA_OK;
    }
    uint64_t bmax = params->bsgs_max_prime ? params->bsgs_max_prime : UINT64_C(1) << 36;
    if (q <= bmax) {
        ca_u256 zero, X;
        cw_zero(&zero);
        ca_status rc = ca_wbsgs_solve(g, gamma, h, &zero, q - 1, &params->bsgs, &X, st);
        if (rc == CA_OK) *d = X.w[0];
        return rc;
    }
    return ca_wrho_solve(g, gamma, h, q, &params->rho, d, st);
}

ca_status ca_wpohlig_hellman(const ca_wgroup *g, const ca_welem *base, const ca_welem *target,
                             const ca_u256 *order, const ca_wfactorization *fact,
                             const ca_wdlog_params *params, ca_u256 *x, ca_stats *st)
{
    if (!check_inputs(g, base, target) || !x) return CA_ERR_INVALID;
    ca_u256 N = order ? *order : g->order;
    if (cw_is_zero(&N)) {
        ca_set_error("Pohlig-Hellman needs the order of the base");
        return CA_ERR_INVALID;
    }
    ca_wdlog_params def;
    if (!params) {
        ca_wdlog_params_default(&def);
        params = &def;
    }
    ca_wfactorization own;
    if (!fact) {
        ca_status rc = ca_u256_factorize(&N, &own);
        if (rc != CA_OK && rc != CA_ERR_LIMIT) return rc;
        fact = &own;
    }
    if (!fact->complete) {
        ca_set_error("the order could not be fully factored; pass its factorisation");
        return CA_ERR_LIMIT;
    }
    for (unsigned i = 0; i < fact->count; i++) {
        if (!cw_fits_u64(&fact->f[i].p)) {
            ca_set_error("prime factor of %u bits: beyond any square-root solver",
                         ca_u256_bits(&fact->f[i].p));
            return CA_ERR_UNSUPPORTED;
        }
    }
    ca_u256 X, M, one;
    cw_zero(&X);
    ca_u256_from_u64(&one, 1);
    M = one;
    for (unsigned i = 0; i < fact->count; i++) {
        uint64_t q = fact->f[i].p.w[0];
        unsigned e = fact->f[i].e;
        /* qpow[k] = q^k for k <= e (all divide N, so none overflows) */
        ca_u256 qpow[257];
        if (e == 0 || e > 256) return CA_ERR_INVALID;
        qpow[0] = one;
        for (unsigned k = 1; k <= e; k++) cw_mul_u64(&qpow[k], &qpow[k - 1], q);
        ca_u256 cof, rem;
        ca_u256_divmod(&N, &qpow[e], &cof, &rem);
        if (!cw_is_zero(&rem)) return CA_ERR_INVALID; /* factorisation does not match */
        ca_welem gi, hi, gamma;
        ca_wgroup_mul(g, &gi, base, &cof);
        ca_wgroup_mul(g, &hi, target, &cof);
        ca_wgroup_mul(g, &gamma, &gi, &qpow[e - 1]);
        if (ca_wgroup_is_identity(g, &gamma)) {
            ca_set_error("base does not have the stated order");
            return CA_ERR_INVALID;
        }
        ca_u256 xi;
        cw_zero(&xi);
        for (unsigned k = 0; k < e; k++) {
            ca_welem t, hk;
            sub_multiple(g, &t, &hi, &gi, &xi);
            ca_wgroup_mul(g, &hk, &t, &qpow[e - 1 - k]);
            uint64_t d;
            ca_status rc = solve_prime(g, &gamma, &hk, q, params, &d, st);
            if (rc != CA_OK) return rc;
            ca_u256 add;
            cw_mul_u64(&add, &qpow[k], d);
            ca_u256_add(&xi, &xi, &add);
        }
        /* CRT: X = X + M * ((xi - X) * M^-1 mod q^e), M *= q^e */
        ca_u256 Xr, diff, Mr, Minv, t;
        ca_u256_divmod(&X, &qpow[e], NULL, &Xr);
        if (ca_u256_sub(&diff, &xi, &Xr)) ca_u256_add(&diff, &diff, &qpow[e]);
        ca_u256_divmod(&M, &qpow[e], NULL, &Mr);
        if (ca_u256_invmod(&Minv, &Mr, &qpow[e]) != CA_OK) return CA_ERR_INTERNAL;
        ca_u256_mulmod(&t, &diff, &Minv, &qpow[e]);
        ca_u256_mul(&t, &M, &t);
        ca_u256_add(&X, &X, &t);
        ca_u256_mul(&M, &M, &qpow[e]);
    }
    if (!verify(g, base, target, &X)) {
        ca_set_error("Pohlig-Hellman result does not verify (is the target in <base>?)");
        return CA_ERR_NOT_FOUND;
    }
    *x = X;
    return CA_OK;
}

ca_status ca_wdlog(const ca_wgroup *g, const ca_welem *base, const ca_welem *target, ca_u256 *x,
                   ca_stats *st)
{
    return ca_wpohlig_hellman(g, base, target, NULL, NULL, NULL, x, st);
}
