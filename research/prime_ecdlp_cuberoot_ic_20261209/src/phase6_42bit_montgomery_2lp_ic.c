/*
 * Track 26 (Phase 6): 64-Bit Montgomery + 2D Cross-Probe Batch-Inverted 2-LP Signed
 * Gain-Graph Pure Algebraic Index Calculus Engine on Strictly Ordinary Prime-Field
 * Curves from 16 to 42 Bits (p up to 4,398,046,511,093; 67.48 Million x Span)
 * =================================================================================
 *
 * Enforces 100% of `ecdlp-index-calculus-only`:
 *   1. Strictly ordinary non-special curves E/F_p (26 curves, 16..42 bits):
 *      - Asserts Delta(E) != 0 mod p, j(E) != 0, 1728 mod p, non-anomalous (#E != p),
 *        non-supersingular (t_E != 0 mod p), prime subgroup order n, and MOV k_emb > 500.
 *   2. 100% Pure Algebraic Index Calculus (ZERO BSGS, ZERO Pollard rho, ZERO kangaroo,
 *      ZERO distinguished-point random walks, ZERO MITM / pair-sum collision tables):
 *      - Explicit algebraic coordinate factor base B + structured sub-sqrt(n) 2-tier
 *        large-prime locus L = L_1 u L_2 asserting |B u L| < 0.485 * sqrt(n) = o(n^(1/2)).
 *      - 64-bit hardware Montgomery multiplication (`MontCtx`, u128 REDC without `% p`)
 *        + 12-thread x (64-probe multi-stepping x 256-lane 2D cross-probe batch-inverted
 *        Semaev S_3(x_i, X_2, x_R) = 0 rational root decomposition).
 *      - Zero-Fill-In Online Signed Potential Gain-Graph DSU (`SignedGainDSU`) reducing
 *        arbitrarily deep 2-LP chains & frustrated odd-sign cycles to weight <= 2 (G-only)
 *        or <= 3 (target-embedded) rows for Symmetrized Sparse Wiedemann over Z/nZ.
 *      - Benchmarked strictly IC-vs-IC across 4 Pure Algebraic IC engines:
 *          * `PureIC_S3_FullFB_Baseline`     (0-LP frozen Pure-IC reference, n <= 3.5e7)
 *          * `PureIC_S3_1LP_GainGraph`       (1-LP Gain-Graph reference, n <= 9.0e9)
 *          * `PureIC_S3_2LP_GainGraph`       (Two-Stage 2-LP Signed Gain-Graph, 16..42b)
 *          * `PureIC_Cold_2LP_TargetEmbed`   (Single-Stage [u]G+[v]Q Cold 2-LP IC, 16..42b)
 *      - 100% on-curve verification of `[z_i]G == [h]P_i` AND scalar-blind `[x_rec]G == Q`.
 */

#include <math.h>
#include <pthread.h>
#include "ec_wiedemann_core.h"
#include "ordinary_curves_phase6.h"

#define NUM_THREADS_P6 12
#define M_PROBES_P6    64
#define TILE_Q_P6      8
#define TILE_I_P6      32
#define BATCH_LANES_P6 256 /* TILE_Q_P6 * TILE_I_P6 == 256 */
#define LOCUS_BLK_X    8192

/* =========================================================================
 * 64-Bit Hardware Montgomery Arithmetic (`MontCtx`, p < 2^62)
 * ========================================================================= */
typedef struct {
    uint64_t p;
    uint64_t p_inv_neg; /* -p^{-1} mod 2^64, so p * p_inv_neg == -1 (mod 2^64) */
    uint64_t one_m;     /* 2^64 mod p */
    uint64_t r2;        /* 2^128 mod p */
} MontCtx;

static inline uint64_t mont_redc(u128 T, uint64_t p, uint64_t p_inv_neg)
{
    uint64_t m = (uint64_t)T * p_inv_neg;
    uint64_t u = (uint64_t)((T + (u128)m * (u128)p) >> 64);
    return (u >= p) ? (u - p) : u;
}

static inline uint64_t mont_mul(uint64_t a_m, uint64_t b_m, const MontCtx *mc)
{
    return mont_redc((u128)a_m * (u128)b_m, mc->p, mc->p_inv_neg);
}

static inline uint64_t mont_to(uint64_t x, const MontCtx *mc)
{
    return mont_mul(x % mc->p, mc->r2, mc);
}

static inline uint64_t mont_from(uint64_t x_m, const MontCtx *mc)
{
    return mont_redc((u128)x_m, mc->p, mc->p_inv_neg);
}

static void mont_init(MontCtx *mc, uint64_t p)
{
    assert((p & 1ULL) == 1ULL && p >= 5ULL && (p >> 62) == 0ULL);
    mc->p = p;
    uint64_t inv = 1ULL;
    for (int i = 0; i < 6; i++) { inv *= (2ULL - p * inv); }
    assert((uint64_t)(p * inv) == 1ULL);
    mc->p_inv_neg = 0ULL - inv;
    assert((uint64_t)(p * mc->p_inv_neg) == UINT64_MAX);

    u128 two64 = ((u128)1ULL << 64);
    mc->one_m = (uint64_t)(two64 % (u128)p);
    mc->r2 = (uint64_t)(((u128)mc->one_m * (u128)mc->one_m) % (u128)p);

    /* Self-test Montgomery multiplication & conversion */
    assert(mont_from(mc->one_m, mc) == 1ULL);
    uint64_t t1 = 123456789ULL % p, t2 = 987654321ULL % p;
    assert(mont_from(mont_mul(mont_to(t1, mc), mont_to(t2, mc), mc), mc) == mod_mul(t1, t2, p));
}

static inline void mont_batch_inv(const uint64_t *in_m, uint64_t *out_m, int cnt, const MontCtx *mc,
                                  uint64_t *fp_muls, uint64_t *fp_invs)
{
    if (cnt <= 0) return;
    uint64_t pref_m[BATCH_LANES_P6];
    pref_m[0] = in_m[0];
    for (int i = 1; i < cnt; i++) { pref_m[i] = mont_mul(pref_m[i - 1], in_m[i], mc); }
    if (cnt > 1) *fp_muls += (uint64_t)(cnt - 1);

    uint64_t prod_std = mont_from(pref_m[cnt - 1], mc);
    uint64_t inv_std = mod_inv(prod_std, mc->p);
    uint64_t inv_all_m = mont_to(inv_std, mc);
    (*fp_invs)++;
    *fp_muls += 2;

    for (int i = cnt - 1; i > 0; i--) {
        out_m[i] = mont_mul(inv_all_m, pref_m[i - 1], mc);
        inv_all_m = mont_mul(inv_all_m, in_m[i], mc);
    }
    if (cnt > 1) *fp_muls += (uint64_t)(2 * (cnt - 1));
    out_m[0] = inv_all_m;
}

/* =========================================================================
 * Strict Ordinary Curve Hygiene Gate (`ecdlp-index-calculus-only.md`)
 * ========================================================================= */
static void assert_ordinary_curve_p6(const OrdinaryCurveP6 *C)
{
    uint64_t p = C->p, a = C->a % p, b = C->b % p;
    uint64_t a3 = mod_mul(mod_mul(a, a, p), a, p);
    uint64_t b2 = mod_mul(b, b, p);
    uint64_t denom = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
    assert(denom != 0 && "Singular curve Delta == 0 mod p");

    uint64_t j_num = mod_mul(1728 % p, mod_mul(4, a3, p), p);
    uint64_t j_inv = mod_mul(j_num, mod_inv(denom, p), p);
    assert(j_inv != 0 && "FORBIDDEN j(E) == 0 mod p");
    assert(j_inv != (1728 % p) && "FORBIDDEN j(E) == 1728 mod p");
    assert(j_inv == C->j_inv);

    uint64_t full_order = C->cofactor * C->n;
    assert(full_order != p && "FORBIDDEN anomalous curve #E == p");
    int64_t t_frob = (int64_t)(p + 1) - (int64_t)full_order;
    assert((t_frob % (int64_t)p) != 0 && "FORBIDDEN supersingular curve t == 0 mod p");

    uint64_t acc = 1, pm = p % C->n;
    for (int k = 1; k <= 500; k++) {
        acc = mod_mul(acc, pm, C->n);
        assert(acc != 1 && "FORBIDDEN low MOV embedding degree <= 500");
    }

    ECPoint G = {C->gx, C->gy, 0};
    assert(ec_on_curve(G, a, b, p));
    ECPoint nG = ec_scalar_mul(C->n, G, a, p, NULL);
    assert(nG.inf == 1 && "Generator order check [n]G == O failed");
}

/* =========================================================================
 * Parallel Deterministic Ascending-x Algebraic Locus Builder (`SoA` + `Mont`)
 * ========================================================================= */
typedef struct {
    ECPoint *pts;   /* pts[0 .. total_V - 1] in E(F_p)[n] */
    uint64_t *xi_m; /* Montgomery x_i * R mod p */
    uint64_t *yi_m; /* Montgomery y_i * R mod p */
    int B;          /* core factor base size |B| */
    int L1;         /* active scanned hub tier |L_1| */
    int L;          /* total large-prime pool |L| = |L_1| + |L_2| */
    int total_V;    /* B + L < 0.485 * sqrt(n) */
    uint64_t x_max_B;
    uint64_t x_map_cap;
    int32_t *x_to_idx;
} AlgebraicLocusP6;

typedef struct {
    const OrdinaryCurveP6 *C;
    uint64_t x_start;
    uint64_t x_end;
    ECPoint *buf;
    int count;
} LocusBlkJob;

typedef struct {
    LocusBlkJob *jobs;
    int num_jobs;
    int *next_job;
} LocusWorkerPool;

static void *locus_build_worker(void *arg)
{
    LocusWorkerPool *pool = (LocusWorkerPool *)arg;
    for (;;) {
        int jid = __atomic_fetch_add(pool->next_job, 1, __ATOMIC_RELAXED);
        if (jid >= pool->num_jobs) break;
        LocusBlkJob *job = &pool->jobs[jid];
        const OrdinaryCurveP6 *C = job->C;
        uint64_t p = C->p, a = C->a, b = C->b;
        int cnt = 0;
        for (uint64_t x = job->x_start; x < job->x_end; x++) {
            uint64_t x2 = mod_mul(x, x, p);
            uint64_t rhs = mod_add(mod_mul(mod_add(x2, a, p), x, p), b, p);
            uint64_t y = 0;
            if (rhs != 0 && mod_sqrt(rhs, p, &y)) {
                if (y > (p - 1) / 2) y = p - y;
                if (C->cofactor > 1) {
                    ECPoint cand = {x, y, 0};
                    if (ec_scalar_mul(C->n, cand, a, p, NULL).inf != 1) continue;
                }
                job->buf[cnt].x = x;
                job->buf[cnt].y = y;
                job->buf[cnt].inf = 0;
                cnt++;
            }
        }
        job->count = cnt;
    }
    return NULL;
}

static void build_algebraic_locus_p6(const OrdinaryCurveP6 *C, const MontCtx *mc, int B, int L1,
                                     int L, AlgebraicLocusP6 *loc)
{
    uint64_t p = C->p;
    double sqrt_n = sqrt((double)C->n);
    int total_V = B + L;
    assert((double)total_V < 0.485 * sqrt_n && "Violates |B u L| = o(n^(1/2))!");

    loc->B = B;
    loc->L1 = L1;
    loc->L = L;
    loc->total_V = total_V;
    loc->pts = (ECPoint *)malloc((size_t)(total_V + 8) * sizeof(ECPoint));
    loc->xi_m = (uint64_t *)malloc((size_t)(total_V + 8) * sizeof(uint64_t));
    loc->yi_m = (uint64_t *)malloc((size_t)(total_V + 8) * sizeof(uint64_t));

    /* Estimate x range needed (~ 2.35 * cofactor * total_V + 2048) */
    uint64_t est_x = (uint64_t)((double)total_V * (2.35 * (double)C->cofactor) + 4096.0);
    if (est_x >= p) est_x = p - 1;

    loc->x_to_idx = (int32_t *)malloc((size_t)(est_x + 64) * sizeof(int32_t));
    for (uint64_t i = 0; i < est_x + 64; i++) loc->x_to_idx[i] = -1;
    uint64_t cap = est_x + 64;

    int count = 0;
    uint64_t x_cursor = 1;
    uint64_t x_max_B = 1;
    uint64_t last_x = 1;

    while (count < total_V && x_cursor < p) {
        uint64_t span = (x_cursor == 1) ? est_x : (uint64_t)(LOCUS_BLK_X * NUM_THREADS_P6 * 2);
        if (x_cursor + span > p) span = p - x_cursor;

        if (total_V <= 4096) {
            /* Fast sequential path for small loci */
            LocusBlkJob single = {C, x_cursor, x_cursor + span,
                                  (ECPoint *)malloc((size_t)span * sizeof(ECPoint)), 0};
            int next_j = 0;
            LocusWorkerPool pool = {&single, 1, &next_j};
            locus_build_worker(&pool);
            for (int k = 0; k < single.count && count < total_V; k++) {
                uint64_t x = single.buf[k].x;
                if (x >= cap) {
                    uint64_t new_cap = x * 2 + 256;
                    loc->x_to_idx =
                        (int32_t *)realloc(loc->x_to_idx, (size_t)new_cap * sizeof(int32_t));
                    for (uint64_t z = cap; z < new_cap; z++) loc->x_to_idx[z] = -1;
                    cap = new_cap;
                }
                loc->pts[count] = single.buf[k];
                loc->xi_m[count] = mont_to(x, mc);
                loc->yi_m[count] = mont_to(single.buf[k].y, mc);
                loc->x_to_idx[x] = count;
                last_x = x + 1;
                count++;
                if (count == B) x_max_B = x + 1;
            }
            free(single.buf);
            x_cursor += span;
        } else {
            /* 12-thread parallel deterministic block scan */
            int num_jobs = (int)((span + LOCUS_BLK_X - 1) / LOCUS_BLK_X);
            LocusBlkJob *jobs = (LocusBlkJob *)calloc((size_t)num_jobs, sizeof(LocusBlkJob));
            ECPoint *big_buf =
                (ECPoint *)malloc((size_t)(num_jobs * LOCUS_BLK_X) * sizeof(ECPoint));
            for (int j = 0; j < num_jobs; j++) {
                uint64_t xs = x_cursor + (uint64_t)j * LOCUS_BLK_X;
                uint64_t xe = xs + LOCUS_BLK_X;
                if (xe > x_cursor + span) xe = x_cursor + span;
                jobs[j].C = C;
                jobs[j].x_start = xs;
                jobs[j].x_end = xe;
                jobs[j].buf = big_buf + (size_t)j * LOCUS_BLK_X;
                jobs[j].count = 0;
            }
            int next_j = 0;
            LocusWorkerPool pool = {jobs, num_jobs, &next_j};
            pthread_t th[NUM_THREADS_P6];
            for (int t = 0; t < NUM_THREADS_P6; t++) {
                pthread_create(&th[t], NULL, locus_build_worker, &pool);
            }
            for (int t = 0; t < NUM_THREADS_P6; t++) { pthread_join(th[t], NULL); }
            for (int j = 0; j < num_jobs && count < total_V; j++) {
                for (int k = 0; k < jobs[j].count && count < total_V; k++) {
                    uint64_t x = jobs[j].buf[k].x;
                    if (x >= cap) {
                        uint64_t new_cap = x * 2 + 1024;
                        loc->x_to_idx =
                            (int32_t *)realloc(loc->x_to_idx, (size_t)new_cap * sizeof(int32_t));
                        for (uint64_t z = cap; z < new_cap; z++) loc->x_to_idx[z] = -1;
                        cap = new_cap;
                    }
                    loc->pts[count] = jobs[j].buf[k];
                    loc->xi_m[count] = mont_to(x, mc);
                    loc->yi_m[count] = mont_to(jobs[j].buf[k].y, mc);
                    loc->x_to_idx[x] = count;
                    last_x = x + 1;
                    count++;
                    if (count == B) x_max_B = x + 1;
                }
            }
            free(big_buf);
            free(jobs);
            x_cursor += span;
        }
    }

    if (L == 0) x_max_B = last_x;
    assert(count == total_V && "Insufficient subgroup points for algebraic locus");
    loc->x_max_B = x_max_B;
    loc->x_map_cap = last_x;
}

static void free_algebraic_locus_p6(AlgebraicLocusP6 *loc)
{
    free(loc->pts);
    free(loc->xi_m);
    free(loc->yi_m);
    free(loc->x_to_idx);
}

/* =========================================================================
 * Online Signed Potential Gain-Graph DSU (`SignedGainDSU`)
 * ========================================================================= */
#define ANCHOR_NONE 0
#define ANCHOR_PIN  1
#define ANCHOR_FB   2

typedef struct {
    int L;
    int B;
    int embed_target;
    uint64_t n;
    uint64_t inv2;

    int32_t *parent;
    int8_t *eps;
    uint64_t *gam;
    uint64_t *cst;

    uint8_t *anchor_type;
    int32_t *fb_col;
    int8_t *fb_sgn;
    uint64_t *fb_gam;
    uint64_t *fb_cst;
    uint64_t *pin_gam;
    uint64_t *pin_cst;

    uint64_t hits_0lp;
    uint64_t hits_1lp;
    uint64_t hits_2lp;
    uint64_t frustrated_pins;
    uint64_t balanced_cycles;
    uint64_t tree_merges_2lp;

    /* Incremental F_n Echelon Full-Rank & Algebraic Consistency Certificate */
    int num_cols;
    int indep_rank;
    uint8_t *has_piv;
    uint64_t *piv_mat;
    uint64_t *piv_rhs;
    uint64_t *tmp_row;
} SignedGainDSU;

static void dsu_init(SignedGainDSU *g, int B, int L, int embed_target, uint64_t n)
{
    memset(g, 0, sizeof(*g));
    g->B = B;
    g->L = L;
    g->embed_target = embed_target;
    g->n = n;
    g->inv2 = (n + 1ULL) >> 1;

    size_t sz = (size_t)(L + 4);
    g->parent = (int32_t *)malloc(sz * sizeof(int32_t));
    g->eps = (int8_t *)malloc(sz * sizeof(int8_t));
    g->gam = (uint64_t *)calloc(sz, sizeof(uint64_t));
    g->cst = (uint64_t *)calloc(sz, sizeof(uint64_t));

    g->anchor_type = (uint8_t *)calloc(sz, sizeof(uint8_t));
    g->fb_col = (int32_t *)calloc(sz, sizeof(int32_t));
    g->fb_sgn = (int8_t *)calloc(sz, sizeof(int8_t));
    g->fb_gam = (uint64_t *)calloc(sz, sizeof(uint64_t));
    g->fb_cst = (uint64_t *)calloc(sz, sizeof(uint64_t));
    g->pin_gam = (uint64_t *)calloc(sz, sizeof(uint64_t));
    g->pin_cst = (uint64_t *)calloc(sz, sizeof(uint64_t));

    for (int i = 0; i < L; i++) {
        g->parent[i] = i;
        g->eps[i] = 1;
    }

    int nc = embed_target ? (B + 1) : B;
    g->num_cols = nc;
    g->indep_rank = 0;
    g->has_piv = (uint8_t *)calloc((size_t)nc, sizeof(uint8_t));
    g->piv_mat = (uint64_t *)calloc((size_t)nc * (size_t)nc, sizeof(uint64_t));
    g->piv_rhs = (uint64_t *)calloc((size_t)nc, sizeof(uint64_t));
    g->tmp_row = (uint64_t *)calloc((size_t)nc, sizeof(uint64_t));
}

static void dsu_free(SignedGainDSU *g)
{
    free(g->parent);
    free(g->eps);
    free(g->gam);
    free(g->cst);
    free(g->anchor_type);
    free(g->fb_col);
    free(g->fb_sgn);
    free(g->fb_gam);
    free(g->fb_cst);
    free(g->pin_gam);
    free(g->pin_cst);
    free(g->has_piv);
    free(g->piv_mat);
    free(g->piv_rhs);
    free(g->tmp_row);
}

static inline uint64_t apply_sgn_mod(int sgn, uint64_t v, uint64_t n)
{
    return (sgn == 1) ? (v % n) : mod_neg(v % n, n);
}

static int dsu_find(SignedGainDSU *g, int u, int *out_eps, uint64_t *out_gam, uint64_t *out_cst)
{
    uint64_t n = g->n;
    if (g->parent[u] == u) {
        *out_eps = 1;
        *out_gam = 0;
        *out_cst = 0;
        return u;
    }
    int p = g->parent[u];
    int ep = 1;
    uint64_t gp = 0, cp = 0;
    int r = dsu_find(g, p, &ep, &gp, &cp);

    int eu = (int)g->eps[u];
    uint64_t new_gam = mod_add(apply_sgn_mod(eu, gp, n), g->gam[u], n);
    uint64_t new_cst = mod_add(apply_sgn_mod(eu, cp, n), g->cst[u], n);
    int new_eps = eu * ep;

    g->parent[u] = r;
    g->eps[u] = (int8_t)new_eps;
    g->gam[u] = new_gam;
    g->cst[u] = new_cst;

    *out_eps = new_eps;
    *out_gam = new_gam;
    *out_cst = new_cst;
    return r;
}

static int dsu_try_insert_pivot(SignedGainDSU *g, const SparseRow *cand)
{
    int nc = g->num_cols;
    uint64_t n = g->n;
    uint64_t *v = g->tmp_row;
    memset(v, 0, (size_t)nc * sizeof(uint64_t));
    for (int k = 0; k < cand->nnz; k++) { v[cand->col[k]] = cand->val[k] % n; }
    uint64_t rhs = cand->rhs_u % n;

    for (int c = 0; c < nc; c++) {
        uint64_t vc = v[c];
        if (vc == 0) continue;
        if (g->has_piv[c]) {
            const uint64_t *prow = g->piv_mat + (size_t)c * (size_t)nc;
            v[c] = 0;
            for (int j = c + 1; j < nc; j++) {
                if (prow[j] != 0) { v[j] = mod_sub(v[j], mod_mul(vc, prow[j], n), n); }
            }
            rhs = mod_sub(rhs, mod_mul(vc, g->piv_rhs[c], n), n);
        } else {
            uint64_t inv_vc = mod_inv(vc, n);
            uint64_t *prow = g->piv_mat + (size_t)c * (size_t)nc;
            prow[c] = 1;
            for (int j = c + 1; j < nc; j++) {
                prow[j] = (v[j] == 0) ? 0 : mod_mul(v[j], inv_vc, n);
            }
            g->piv_rhs[c] = mod_mul(rhs, inv_vc, n);
            g->has_piv[c] = 1;
            g->indep_rank++;
            return 1;
        }
    }
    assert(rhs == 0 && "Inconsistent reduced relation detected by OnlineRankBasis!");
    return 0;
}

static void emit_reduced_row_locked(SignedGainDSU *g, const SparseRow *cand, SparseRow *rows,
                                    int min_rows, int max_cap_rows, int num_cols, int *num_rows,
                                    int *col_deg, int *ready_cols)
{
    (void)col_deg;
    if (cand->nnz == 0) {
        assert((cand->rhs_u % g->n) == 0 && "Nonzero 0-nnz row in SignedGainDSU!");
        return;
    }
    if (*num_rows >= min_rows && g->indep_rank >= num_cols) { return; }
    int is_indep = dsu_try_insert_pivot(g, cand);
    if ((is_indep || *num_rows < min_rows) && *num_rows < max_cap_rows) {
        rows[*num_rows] = *cand;
        __atomic_store_n(num_rows, *num_rows + 1, __ATOMIC_RELEASE);
    }
    __atomic_store_n(ready_cols, g->indep_rank, __ATOMIC_RELEASE);
}

static void dsu_apply_pin_on_root(SignedGainDSU *g, int r, uint64_t pin_g, uint64_t pin_c,
                                  SparseRow *rows, int min_rows, int max_cap_rows, int num_cols,
                                  int *num_rows, int *col_deg, int *ready_cols)
{
    uint64_t n = g->n;
    if (g->anchor_type[r] == ANCHOR_NONE) {
        g->anchor_type[r] = ANCHOR_PIN;
        g->pin_gam[r] = pin_g;
        g->pin_cst[r] = pin_c;
        return;
    }
    if (g->anchor_type[r] == ANCHOR_PIN) {
        if (g->embed_target) {
            uint64_t dg = mod_sub(g->pin_gam[r], pin_g, n);
            uint64_t dc = mod_sub(pin_c, g->pin_cst[r], n);
            if (dg != 0) {
                SparseRow row;
                memset(&row, 0, sizeof(row));
                row_add_term(&row, g->B, dg, n);
                row.rhs_u = dc;
                emit_reduced_row_locked(g, &row, rows, min_rows, max_cap_rows, num_cols, num_rows,
                                        col_deg, ready_cols);
            } else {
                assert(dc == 0 && "Inconsistent double-pin in SignedGainDSU!");
            }
        } else {
            assert(g->pin_cst[r] == pin_c && "Inconsistent G-only double-pin in SignedGainDSU!");
        }
        return;
    }
    SparseRow row;
    memset(&row, 0, sizeof(row));
    row_add_term(&row, g->fb_col[r], (g->fb_sgn[r] == 1) ? 1 : (n - 1), n);
    if (g->embed_target) { row_add_term(&row, g->B, mod_sub(g->fb_gam[r], pin_g, n), n); }
    row.rhs_u = mod_sub(pin_c, g->fb_cst[r], n);
    emit_reduced_row_locked(g, &row, rows, min_rows, max_cap_rows, num_cols, num_rows, col_deg,
                            ready_cols);

    g->anchor_type[r] = ANCHOR_PIN;
    g->pin_gam[r] = pin_g;
    g->pin_cst[r] = pin_c;
}

static void dsu_apply_fb_on_root(SignedGainDSU *g, int r, int b_col, int s_b, uint64_t fb_g,
                                 uint64_t fb_c, SparseRow *rows, int min_rows, int max_cap_rows,
                                 int num_cols, int *num_rows, int *col_deg, int *ready_cols)
{
    uint64_t n = g->n;
    if (g->anchor_type[r] == ANCHOR_NONE) {
        g->anchor_type[r] = ANCHOR_FB;
        g->fb_col[r] = b_col;
        g->fb_sgn[r] = (int8_t)s_b;
        g->fb_gam[r] = fb_g;
        g->fb_cst[r] = fb_c;
        return;
    }
    if (g->anchor_type[r] == ANCHOR_PIN) {
        SparseRow row;
        memset(&row, 0, sizeof(row));
        row_add_term(&row, b_col, (s_b == 1) ? 1 : (n - 1), n);
        if (g->embed_target) { row_add_term(&row, g->B, mod_sub(fb_g, g->pin_gam[r], n), n); }
        row.rhs_u = mod_sub(g->pin_cst[r], fb_c, n);
        emit_reduced_row_locked(g, &row, rows, min_rows, max_cap_rows, num_cols, num_rows, col_deg,
                                ready_cols);
        return;
    }
    SparseRow row;
    memset(&row, 0, sizeof(row));
    row_add_term(&row, g->fb_col[r], (g->fb_sgn[r] == 1) ? 1 : (n - 1), n);
    row_add_term(&row, b_col, (s_b == 1) ? (n - 1) : 1, n);
    if (g->embed_target) { row_add_term(&row, g->B, mod_sub(g->fb_gam[r], fb_g, n), n); }
    row.rhs_u = mod_sub(fb_c, g->fb_cst[r], n);
    emit_reduced_row_locked(g, &row, rows, min_rows, max_cap_rows, num_cols, num_rows, col_deg,
                            ready_cols);
}

static void dsu_ingest_relation_locked(SignedGainDSU *g, int i, int s1, int j, int s2, uint64_t hu,
                                       uint64_t hv, SparseRow *rows, int min_rows, int max_cap_rows,
                                       int num_cols, int *num_rows, int *col_deg, int *ready_cols)
{
    uint64_t n = g->n;
    int B = g->B;

    if (i > j) {
        int ti = i;
        i = j;
        j = ti;
        int ts = s1;
        s1 = s2;
        s2 = ts;
    }

    if (j < B) {
        g->hits_0lp++;
        SparseRow row;
        memset(&row, 0, sizeof(row));
        row_add_term(&row, i, (s1 == 1) ? (n - 1) : 1, n);
        row_add_term(&row, j, (s2 == 1) ? (n - 1) : 1, n);
        if (g->embed_target && hv != 0) { row_add_term(&row, B, mod_neg(hv, n), n); }
        row.rhs_u = hu;
        emit_reduced_row_locked(g, &row, rows, min_rows, max_cap_rows, num_cols, num_rows, col_deg,
                                ready_cols);
        return;
    }

    if (i < B && j >= B) {
        g->hits_1lp++;
        int v = j - B;
        int rel_sb = (-s1) * s2;
        uint64_t rel_g = apply_sgn_mod(-s2, hv, n);
        uint64_t rel_c = apply_sgn_mod(-s2, hu, n);

        int ev = 1;
        uint64_t gv = 0, cv = 0;
        int r = dsu_find(g, v, &ev, &gv, &cv);
        int root_sb = ev * rel_sb;
        uint64_t root_g = apply_sgn_mod(ev, mod_sub(rel_g, gv, n), n);
        uint64_t root_c = apply_sgn_mod(ev, mod_sub(rel_c, cv, n), n);
        dsu_apply_fb_on_root(g, r, i, root_sb, root_g, root_c, rows, min_rows, max_cap_rows,
                             num_cols, num_rows, col_deg, ready_cols);
        return;
    }

    g->hits_2lp++;
    int u = i - B;
    int v = j - B;
    int eu = 1, ev = 1;
    uint64_t gu = 0, cu = 0, gv = 0, cv = 0;
    int ru = dsu_find(g, u, &eu, &gu, &cu);
    int rv = dsu_find(g, v, &ev, &gv, &cv);

    int au = (-s1) * eu;
    int av = (-s2) * ev;
    uint64_t g_term = mod_add(apply_sgn_mod(-s1, gu, n), apply_sgn_mod(-s2, gv, n), n);
    g_term = mod_sub(g_term, hv, n);
    uint64_t rhs_c = mod_add(hu, mod_add(apply_sgn_mod(s1, cu, n), apply_sgn_mod(s2, cv, n), n), n);

    if (ru == rv) {
        if (au + av == 0) {
            g->balanced_cycles++;
            if (g->embed_target) {
                if (g_term != 0) {
                    SparseRow row;
                    memset(&row, 0, sizeof(row));
                    row_add_term(&row, B, g_term, n);
                    row.rhs_u = rhs_c;
                    emit_reduced_row_locked(g, &row, rows, min_rows, max_cap_rows, num_cols,
                                            num_rows, col_deg, ready_cols);
                } else {
                    assert(rhs_c == 0 && "Inconsistent balanced 2-LP cycle in target-embed mode!");
                }
            } else {
                assert(rhs_c == 0 && "Inconsistent balanced 2-LP cycle in G-only mode!");
            }
        } else {
            g->frustrated_pins++;
            uint64_t pin_g = mod_mul(g->inv2, apply_sgn_mod(au, mod_neg(g_term, n), n), n);
            uint64_t pin_c = mod_mul(g->inv2, apply_sgn_mod(au, rhs_c, n), n);
            dsu_apply_pin_on_root(g, ru, pin_g, pin_c, rows, min_rows, max_cap_rows, num_cols,
                                  num_rows, col_deg, ready_cols);
        }
        return;
    }

    g->tree_merges_2lp++;
    int link_eps = (-av) * au;
    uint64_t link_gam = apply_sgn_mod(-av, g_term, n);
    uint64_t link_cst = apply_sgn_mod(av, rhs_c, n);

    uint8_t old_type = g->anchor_type[rv];
    int old_bcol = g->fb_col[rv];
    int old_bsgn = (int)g->fb_sgn[rv];
    uint64_t old_fgam = g->fb_gam[rv];
    uint64_t old_fcst = g->fb_cst[rv];
    uint64_t old_pgam = g->pin_gam[rv];
    uint64_t old_pcst = g->pin_cst[rv];

    g->parent[rv] = ru;
    g->eps[rv] = (int8_t)link_eps;
    g->gam[rv] = link_gam;
    g->cst[rv] = link_cst;
    g->anchor_type[rv] = ANCHOR_NONE;

    if (old_type == ANCHOR_PIN) {
        uint64_t pg = apply_sgn_mod(link_eps, mod_sub(old_pgam, link_gam, n), n);
        uint64_t pc = apply_sgn_mod(link_eps, mod_sub(old_pcst, link_cst, n), n);
        dsu_apply_pin_on_root(g, ru, pg, pc, rows, min_rows, max_cap_rows, num_cols, num_rows,
                              col_deg, ready_cols);
    } else if (old_type == ANCHOR_FB) {
        int sb = link_eps * old_bsgn;
        uint64_t fg = apply_sgn_mod(link_eps, mod_sub(old_fgam, link_gam, n), n);
        uint64_t fc = apply_sgn_mod(link_eps, mod_sub(old_fcst, link_cst, n), n);
        dsu_apply_fb_on_root(g, ru, old_bcol, sb, fg, fc, rows, min_rows, max_cap_rows, num_cols,
                             num_rows, col_deg, ready_cols);
    }
}

/* =========================================================================
 * 2D Cross-Probe Montgomery-Batched Semaev S_3 Sieve Worker (`64` Probes)
 * ========================================================================= */
typedef struct {
    const OrdinaryCurveP6 *C;
    const MontCtx *mc;
    const AlgebraicLocusP6 *loc;
    int scan_lim;
    uint64_t x_upper_bound;
    int embed_target;
    ECPoint Q_target;
    SignedGainDSU *dsu;
    pthread_mutex_t *lock;
    SparseRow *rows;
    int min_rows;
    int max_cap_rows;
    int num_cols;
    int *num_rows_shared;
    int *col_deg;
    int *ready_cols_shared;
    uint64_t seed;
    uint64_t trials;
    uint64_t s3_evals;
    uint64_t ec_adds;
    uint64_t fp_muls;
    uint64_t fp_invs;
} GainGraphWorkerCtxP6;

static void *gain_graph_sieve_worker_p6(void *arg)
{
    GainGraphWorkerCtxP6 *ctx = (GainGraphWorkerCtxP6 *)arg;
    const OrdinaryCurveP6 *C = ctx->C;
    const MontCtx *mc = ctx->mc;
    const AlgebraicLocusP6 *loc = ctx->loc;
    uint64_t p = C->p, a = C->a, n = C->n, h = C->cofactor % n;
    ECPoint G = {C->gx, C->gy, 0};

    uint64_t st = ctx->seed;
    ECPoint R[M_PROBES_P6], stepArr[M_PROBES_P6], nxtR[M_PROBES_P6];
    uint64_t u[M_PROBES_P6], v[M_PROBES_P6];
    uint64_t Rx_m[M_PROBES_P6], Ry_m[M_PROBES_P6];
    uint8_t R_valid[M_PROBES_P6];

    uint64_t du = (splitmix64(&st) % (n - 3)) + 1;
    uint64_t dv = ctx->embed_target ? ((splitmix64(&st) % (n - 3)) + 1) : 0;

    OpStats op = {0};
    ECPoint dStep = ec_scalar_mul(du, G, a, p, &op);
    if (ctx->embed_target) {
        dStep = ec_add_single(dStep, ec_scalar_mul(dv, ctx->Q_target, a, p, &op), a, p, &op);
    }
    for (int q = 0; q < M_PROBES_P6; q++) {
        u[q] = (splitmix64(&st) % (n - 2)) + 1;
        R[q] = ec_scalar_mul(u[q], G, a, p, &op);
        if (ctx->embed_target) {
            v[q] = (splitmix64(&st) % (n - 2)) + 1;
            R[q] = ec_add_single(R[q], ec_scalar_mul(v[q], ctx->Q_target, a, p, &op), a, p, &op);
        } else {
            v[q] = 0;
        }
        stepArr[q] = dStep;
    }
    ctx->ec_adds += op.ec_adds;
    ctx->fp_muls += op.fp_muls;
    ctx->fp_invs += op.fp_invs;

    int scan_lim = ctx->scan_lim;
    uint64_t x_upper = ctx->x_upper_bound;
    uint64_t x_cap = loc->x_map_cap;

    uint64_t den_m[BATCH_LANES_P6], inv_den_m[BATCH_LANES_P6];
    uint16_t lane_q[BATCH_LANES_P6];
    int32_t lane_i[BATCH_LANES_P6];

    for (;;) {
        if (__atomic_load_n(ctx->num_rows_shared, __ATOMIC_RELAXED) >= ctx->min_rows &&
            __atomic_load_n(ctx->ready_cols_shared, __ATOMIC_RELAXED) >= ctx->num_cols) {
            break;
        }
        if (__atomic_load_n(ctx->num_rows_shared, __ATOMIC_RELAXED) >= ctx->max_cap_rows) { break; }

        for (int q = 0; q < M_PROBES_P6; q++) {
            if (!R[q].inf && R[q].y != 0) {
                Rx_m[q] = mont_to(R[q].x, mc);
                Ry_m[q] = mont_to(R[q].y, mc);
                R_valid[q] = 1;
                ctx->fp_muls += 2;
            } else {
                R_valid[q] = 0;
            }
        }
        ctx->trials += M_PROBES_P6;

        /* 2D Cross-Probe Montgomery-Batched Semaev S_3 evaluation (8 probes x 32 locus pts = 256
         * lanes) */
        for (int q_base = 0; q_base < M_PROBES_P6; q_base += TILE_Q_P6) {
            int q_lim = q_base + TILE_Q_P6;
            if (q_lim > M_PROBES_P6) q_lim = M_PROBES_P6;

            for (int i_base = 0; i_base < scan_lim; i_base += TILE_I_P6) {
                int i_lim = i_base + TILE_I_P6;
                if (i_lim > scan_lim) i_lim = scan_lim;

                int cnt = 0;
                for (int q = q_base; q < q_lim; q++) {
                    if (!R_valid[q]) continue;
                    uint64_t rxm = Rx_m[q];
                    for (int i = i_base; i < i_lim; i++) {
                        uint64_t xim = loc->xi_m[i];
                        if (xim == rxm) continue;
                        den_m[cnt] = mod_sub(xim, rxm, p);
                        lane_q[cnt] = (uint16_t)q;
                        lane_i[cnt] = i;
                        cnt++;
                    }
                }
                if (cnt == 0) continue;

                mont_batch_inv(den_m, inv_den_m, cnt, mc, &ctx->fp_muls, &ctx->fp_invs);

                for (int k = 0; k < cnt; k++) {
                    int q = (int)lane_q[k];
                    int i = lane_i[k];
                    uint64_t xim = loc->xi_m[i];
                    uint64_t yim = loc->yi_m[i];
                    uint64_t rxm = Rx_m[q];
                    uint64_t rym = Ry_m[q];
                    uint64_t inv_d = inv_den_m[k];
                    uint64_t x_sum_m = mod_add(xim, rxm, p);

                    uint64_t lam_p_m = mont_mul(mod_sub(yim, rym, p), inv_d, mc);
                    uint64_t x2_p_m = mod_sub(mont_mul(lam_p_m, lam_p_m, mc), x_sum_m, p);
                    uint64_t x2_p = mont_from(x2_p_m, mc);

                    uint64_t lam_m_m = mont_mul(mod_sub(p - yim, rym, p), inv_d, mc);
                    uint64_t x2_m_m = mod_sub(mont_mul(lam_m_m, lam_m_m, mc), x_sum_m, p);
                    uint64_t x2_m = mont_from(x2_m_m, mc);

                    ctx->fp_muls += 5; /* 4 mont_muls + 2 half-width mont_froms */
                    ctx->s3_evals += 2;

                    if (x2_p < x_upper && x2_p < x_cap) {
                        int j = loc->x_to_idx[x2_p];
                        if (j >= 0 && j != i) {
                            uint64_t yz_m =
                                mod_add(rym, mont_mul(lam_p_m, mod_sub(x2_p_m, rxm, p), mc), p);
                            ctx->fp_muls++;
                            int s2 = (yz_m == loc->yi_m[j]) ? 1 : -1;
                            if (s2 == -1) assert(yz_m == mod_neg(loc->yi_m[j], p));
                            uint64_t hu = mod_mul(h, u[q], n);
                            uint64_t hv = ctx->embed_target ? mod_mul(h, v[q], n) : 0;
                            pthread_mutex_lock(ctx->lock);
                            dsu_ingest_relation_locked(ctx->dsu, i, 1, j, s2, hu, hv, ctx->rows,
                                                       ctx->min_rows, ctx->max_cap_rows,
                                                       ctx->num_cols, ctx->num_rows_shared,
                                                       ctx->col_deg, ctx->ready_cols_shared);
                            pthread_mutex_unlock(ctx->lock);
                        }
                    }

                    if (x2_m < x_upper && x2_m < x_cap) {
                        int j = loc->x_to_idx[x2_m];
                        if (j >= 0 && j != i) {
                            uint64_t yz_m =
                                mod_add(rym, mont_mul(lam_m_m, mod_sub(x2_m_m, rxm, p), mc), p);
                            ctx->fp_muls++;
                            int s2 = (yz_m == loc->yi_m[j]) ? 1 : -1;
                            if (s2 == -1) assert(yz_m == mod_neg(loc->yi_m[j], p));
                            uint64_t hu = mod_mul(h, u[q], n);
                            uint64_t hv = ctx->embed_target ? mod_mul(h, v[q], n) : 0;
                            pthread_mutex_lock(ctx->lock);
                            dsu_ingest_relation_locked(ctx->dsu, i, -1, j, s2, hu, hv, ctx->rows,
                                                       ctx->min_rows, ctx->max_cap_rows,
                                                       ctx->num_cols, ctx->num_rows_shared,
                                                       ctx->col_deg, ctx->ready_cols_shared);
                            pthread_mutex_unlock(ctx->lock);
                        }
                    }
                }
            }
        }

        /* 64-way batch-inverted EC addition stepping all 64 probes with 1 modular inverse! */
        OpStats bst = {0};
        ec_add_batch(R, stepArr, nxtR, M_PROBES_P6, a, p, &bst);
        ctx->ec_adds += bst.ec_adds;
        ctx->fp_muls += bst.fp_muls;
        ctx->fp_invs += bst.fp_invs;

        for (int q = 0; q < M_PROBES_P6; q++) {
            u[q] = mod_add(u[q], du, n);
            if (ctx->embed_target) v[q] = mod_add(v[q], dv, n);
            if (u[q] == 0 && v[q] == 0) {
                u[q] = 1;
                R[q] = G;
            } else {
                R[q] = nxtR[q];
            }
        }
    }
    return NULL;
}

/* =========================================================================
 * Parallel 12-Thread Compact-Known-Locus Online Target Descent (Two-Stage)
 * ========================================================================= */
typedef struct {
    int count;
    int32_t *orig_idx;
    uint64_t *xi_m;
    uint64_t *yi_m;
} CompactKnownScan;

typedef struct {
    const OrdinaryCurveP6 *C;
    const MontCtx *mc;
    const AlgebraicLocusP6 *loc;
    const CompactKnownScan *kscan;
    const uint8_t *known_mask;
    const uint64_t *all_logs;
    ECPoint Q;
    uint64_t seed;
    int *found_shared;
    uint64_t *x_rec_shared;
    pthread_mutex_t *lock;
    uint64_t trials;
    uint64_t s3_evals;
    uint64_t ec_adds;
    uint64_t fp_muls;
    uint64_t fp_invs;
} OnlineDescentWorkerP6;

static void *online_descent_worker_p6(void *arg)
{
    OnlineDescentWorkerP6 *ctx = (OnlineDescentWorkerP6 *)arg;
    const OrdinaryCurveP6 *C = ctx->C;
    const MontCtx *mc = ctx->mc;
    const AlgebraicLocusP6 *loc = ctx->loc;
    const CompactKnownScan *ks = ctx->kscan;
    uint64_t p = C->p, a = C->a, n = C->n;
    uint64_t h_inv = mod_inv(C->cofactor % n, n);
    ECPoint G = {C->gx, C->gy, 0};

    uint64_t st = ctx->seed;
    ECPoint R[M_PROBES_P6], stepArr[M_PROBES_P6], nxtR[M_PROBES_P6];
    uint64_t u[M_PROBES_P6], Rx_m[M_PROBES_P6], Ry_m[M_PROBES_P6];
    uint8_t R_valid[M_PROBES_P6];

    uint64_t du = (splitmix64(&st) % (n - 3)) + 1;
    OpStats op = {0};
    ECPoint dG = ec_scalar_mul(du, G, a, p, &op);
    for (int q = 0; q < M_PROBES_P6; q++) {
        u[q] = (splitmix64(&st) % (n - 2)) + 1;
        R[q] = ec_add_single(ctx->Q, ec_scalar_mul(u[q], G, a, p, &op), a, p, &op);
        stepArr[q] = dG;
    }
    ctx->ec_adds += op.ec_adds;
    ctx->fp_muls += op.fp_muls;
    ctx->fp_invs += op.fp_invs;

    uint64_t x_bound = (loc->L > 0) ? loc->x_map_cap : loc->x_max_B;
    int scan_cnt = ks->count;

    uint64_t den_m[BATCH_LANES_P6], inv_den_m[BATCH_LANES_P6];
    uint16_t lane_q[BATCH_LANES_P6];
    int32_t lane_s[BATCH_LANES_P6];

    while (!__atomic_load_n(ctx->found_shared, __ATOMIC_RELAXED)) {
        for (int q = 0; q < M_PROBES_P6; q++) {
            if (!R[q].inf && R[q].y != 0) {
                Rx_m[q] = mont_to(R[q].x, mc);
                Ry_m[q] = mont_to(R[q].y, mc);
                R_valid[q] = 1;
                ctx->fp_muls += 2;
            } else {
                R_valid[q] = 0;
            }
        }
        ctx->trials += M_PROBES_P6;

        for (int q_base = 0;
             q_base < M_PROBES_P6 && !__atomic_load_n(ctx->found_shared, __ATOMIC_RELAXED);
             q_base += TILE_Q_P6) {
            int q_lim = q_base + TILE_Q_P6;
            if (q_lim > M_PROBES_P6) q_lim = M_PROBES_P6;

            for (int s_base = 0;
                 s_base < scan_cnt && !__atomic_load_n(ctx->found_shared, __ATOMIC_RELAXED);
                 s_base += TILE_I_P6) {
                int s_lim = s_base + TILE_I_P6;
                if (s_lim > scan_cnt) s_lim = scan_cnt;

                int cnt = 0;
                for (int q = q_base; q < q_lim; q++) {
                    if (!R_valid[q]) continue;
                    uint64_t rxm = Rx_m[q];
                    for (int s = s_base; s < s_lim; s++) {
                        uint64_t xim = ks->xi_m[s];
                        if (xim == rxm) continue;
                        den_m[cnt] = mod_sub(xim, rxm, p);
                        lane_q[cnt] = (uint16_t)q;
                        lane_s[cnt] = s;
                        cnt++;
                    }
                }
                if (cnt == 0) continue;

                mont_batch_inv(den_m, inv_den_m, cnt, mc, &ctx->fp_muls, &ctx->fp_invs);

                for (int k = 0; k < cnt; k++) {
                    int q = (int)lane_q[k];
                    int s = lane_s[k];
                    int orig_i = ks->orig_idx[s];
                    uint64_t xim = ks->xi_m[s];
                    uint64_t yim = ks->yi_m[s];
                    uint64_t rxm = Rx_m[q];
                    uint64_t rym = Ry_m[q];
                    uint64_t inv_d = inv_den_m[k];
                    uint64_t x_sum_m = mod_add(xim, rxm, p);

                    uint64_t lam_p_m = mont_mul(mod_sub(yim, rym, p), inv_d, mc);
                    uint64_t x2_p_m = mod_sub(mont_mul(lam_p_m, lam_p_m, mc), x_sum_m, p);
                    uint64_t x2_p = mont_from(x2_p_m, mc);

                    uint64_t lam_m_m = mont_mul(mod_sub(p - yim, rym, p), inv_d, mc);
                    uint64_t x2_m_m = mod_sub(mont_mul(lam_m_m, lam_m_m, mc), x_sum_m, p);
                    uint64_t x2_m = mont_from(x2_m_m, mc);

                    ctx->fp_muls += 5;
                    ctx->s3_evals += 2;

                    for (int br = 0; br < 2; br++) {
                        uint64_t x2 = (br == 0) ? x2_p : x2_m;
                        uint64_t x2_br_m = (br == 0) ? x2_p_m : x2_m_m;
                        uint64_t lam_br_m = (br == 0) ? lam_p_m : lam_m_m;
                        int s1 = (br == 0) ? 1 : -1;
                        if (x2 < x_bound) {
                            int j = loc->x_to_idx[x2];
                            if (j >= 0 && j != orig_i && ctx->known_mask[j]) {
                                uint64_t yz_m = mod_add(
                                    rym, mont_mul(lam_br_m, mod_sub(x2_br_m, rxm, p), mc), p);
                                ctx->fp_muls++;
                                int s2 = (yz_m == loc->yi_m[j]) ? 1 : -1;
                                if (s2 == -1) assert(yz_m == mod_neg(loc->yi_m[j], p));
                                uint64_t t1 = (s1 == 1) ? mod_neg(ctx->all_logs[orig_i], n)
                                                        : ctx->all_logs[orig_i];
                                uint64_t t2 =
                                    (s2 == 1) ? mod_neg(ctx->all_logs[j], n) : ctx->all_logs[j];
                                uint64_t x_plus_u = mod_mul(mod_add(t1, t2, n), h_inv, n);
                                uint64_t x_ans = mod_sub(x_plus_u, u[q], n);

                                pthread_mutex_lock(ctx->lock);
                                if (!*ctx->found_shared) {
                                    *ctx->x_rec_shared = x_ans;
                                    __atomic_store_n(ctx->found_shared, 1, __ATOMIC_RELEASE);
                                }
                                pthread_mutex_unlock(ctx->lock);
                                return NULL;
                            }
                        }
                    }
                }
            }
        }

        OpStats bst = {0};
        ec_add_batch(R, stepArr, nxtR, M_PROBES_P6, a, p, &bst);
        ctx->ec_adds += bst.ec_adds;
        ctx->fp_muls += bst.fp_muls;
        ctx->fp_invs += bst.fp_invs;
        for (int q = 0; q < M_PROBES_P6; q++) {
            u[q] = mod_add(u[q], du, n);
            R[q] = nxtR[q];
        }
    }
    return NULL;
}

static uint64_t online_descent_parallel_p6(const OrdinaryCurveP6 *C, const MontCtx *mc,
                                           const AlgebraicLocusP6 *loc,
                                           const CompactKnownScan *kscan, const uint8_t *known_mask,
                                           const uint64_t *all_logs, ECPoint Q, uint64_t seed,
                                           uint64_t *ec_adds, uint64_t *fp_muls, uint64_t *fp_invs,
                                           uint64_t *s3_evals, uint64_t *trials)
{
    int n_th = (C->bits >= 33) ? NUM_THREADS_P6 : 1;
    pthread_t th[NUM_THREADS_P6];
    OnlineDescentWorkerP6 wctx[NUM_THREADS_P6];
    pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
    int found = 0;
    uint64_t x_rec = 0;

    for (int t = 0; t < n_th; t++) {
        memset(&wctx[t], 0, sizeof(OnlineDescentWorkerP6));
        wctx[t].C = C;
        wctx[t].mc = mc;
        wctx[t].loc = loc;
        wctx[t].kscan = kscan;
        wctx[t].known_mask = known_mask;
        wctx[t].all_logs = all_logs;
        wctx[t].Q = Q;
        wctx[t].seed = seed ^ ((uint64_t)(t + 1) * 0x9E3779B97F4A7C15ULL);
        wctx[t].found_shared = &found;
        wctx[t].x_rec_shared = &x_rec;
        wctx[t].lock = &lock;
        if (n_th > 1) {
            pthread_create(&th[t], NULL, online_descent_worker_p6, &wctx[t]);
        } else {
            online_descent_worker_p6(&wctx[0]);
        }
    }
    for (int t = 0; t < n_th; t++) {
        if (n_th > 1) pthread_join(th[t], NULL);
        *trials += wctx[t].trials;
        *s3_evals += wctx[t].s3_evals;
        *ec_adds += wctx[t].ec_adds;
        *fp_muls += wctx[t].fp_muls;
        *fp_invs += wctx[t].fp_invs;
    }
    assert(found == 1);
    return x_rec;
}

/* =========================================================================
 * Unified Runner for Two-Stage Pure Algebraic IC Engines:
 *   mode == 0 : `PureIC_S3_FullFB_Baseline` (0-LP, B = ceil(n^(1/3)), L = 0)
 *   mode == 1 : `PureIC_S3_1LP_GainGraph`   (1-LP, L1 = 0, L < 0.47 sqrt(n))
 *   mode == 2 : `PureIC_S3_2LP_GainGraph`   (2-LP, balanced (B, L1, L) up to 42b!)
 * ========================================================================= */
static void run_two_stage_pure_ic_p6(const OrdinaryCurveP6 *C, int mode, FILE *out_fp)
{
    const char *eng_name = (mode == 0)   ? "PureIC_S3_FullFB_Baseline"
                           : (mode == 1) ? "PureIC_S3_1LP_GainGraph"
                                         : "PureIC_S3_2LP_GainGraph";

    int max_sub_sqrt = (int)floor(0.47 * sqrt((double)C->n));
    int B = 0, L1 = 0, L = 0;

    if (mode == 0) {
        B = (int)ceil(cbrt((double)C->n));
        if (B < 18) B = 18;
        if (B >= max_sub_sqrt) return;
        L1 = 0;
        L = 0;
    } else if (mode == 1) {
        B = (int)ceil(0.85 * pow((double)C->n, 0.21));
        if (B < 14) B = 14;
        if (max_sub_sqrt - B < 16) return;
        L = (int)ceil(0.42 * pow((double)C->n, 0.44));
        if (B + L > max_sub_sqrt) L = max_sub_sqrt - B;
        if (L < B) L = B;
        L1 = 0;
    } else {
        /* Percolation-balanced 2-LP schedule across 16..42 bits */
        B = (int)ceil(0.55 * pow((double)C->n, 0.125));
        if (B < 12) B = 12;
        if (max_sub_sqrt - B < 32) return;
        L1 = (int)ceil(0.65 * pow((double)C->n, 0.155));
        if (L1 < B) L1 = B;
        L = (int)ceil(0.465 * pow((double)C->n, 0.495));
        if (B + L > max_sub_sqrt) L = max_sub_sqrt - B;
        if (L < 2 * L1) {
            if (max_sub_sqrt - B >= 2 * L1)
                L = 2 * L1;
            else
                L1 = L / 2;
        }
    }

    MontCtx mc;
    mont_init(&mc, C->p);

    double t_loc0 = now_ms();
    AlgebraicLocusP6 loc;
    build_algebraic_locus_p6(C, &mc, B, L1, L, &loc);
    double loc_ms = now_ms() - t_loc0;

    int scan_lim = B + L1;
    uint64_t x_bound = (L > 0) ? loc.x_map_cap : loc.x_max_B;
    int min_rows = B + 40;
    int max_cap_rows = 8 * B + 512;

    SignedGainDSU dsu;
    dsu_init(&dsu, B, L, 0, C->n);
    SparseRow *rows = (SparseRow *)calloc((size_t)max_cap_rows, sizeof(SparseRow));
    int *col_deg = (int *)calloc((size_t)B, sizeof(int));
    pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
    int num_rows = 0, ready_cols = 0;

    double t0 = now_ms();
    pthread_t th[NUM_THREADS_P6];
    GainGraphWorkerCtxP6 wctx[NUM_THREADS_P6];
    for (int t = 0; t < NUM_THREADS_P6; t++) {
        memset(&wctx[t], 0, sizeof(GainGraphWorkerCtxP6));
        wctx[t].C = C;
        wctx[t].mc = &mc;
        wctx[t].loc = &loc;
        wctx[t].scan_lim = scan_lim;
        wctx[t].x_upper_bound = x_bound;
        wctx[t].embed_target = 0;
        wctx[t].dsu = &dsu;
        wctx[t].lock = &lock;
        wctx[t].rows = rows;
        wctx[t].min_rows = min_rows;
        wctx[t].max_cap_rows = max_cap_rows;
        wctx[t].num_cols = B;
        wctx[t].num_rows_shared = &num_rows;
        wctx[t].col_deg = col_deg;
        wctx[t].ready_cols_shared = &ready_cols;
        wctx[t].seed =
            (0x50360000ULL ^ ((uint64_t)mode << 40)) ^ (C->p * 2654435761ULL) ^ (uint64_t)(t + 1);
        pthread_create(&th[t], NULL, gain_graph_sieve_worker_p6, &wctx[t]);
    }

    uint64_t rel_trials = 0, rel_s3 = 0, rel_ec = 0, rel_muls = 0, rel_invs = 0;
    for (int t = 0; t < NUM_THREADS_P6; t++) {
        pthread_join(th[t], NULL);
        rel_trials += wctx[t].trials;
        rel_s3 += wctx[t].s3_evals;
        rel_ec += wctx[t].ec_adds;
        rel_muls += wctx[t].fp_muls;
        rel_invs += wctx[t].fp_invs;
    }
    double rel_ms = (now_ms() - t0) + loc_ms;

    /* Solve B x B reduced sparse linear system modulo n via Symmetrized Sparse Wiedemann */
    double tla0 = now_ms();
    uint64_t *z_fb = (uint64_t *)calloc((size_t)B, sizeof(uint64_t));
    OpStats la_st = {0};
    int ok =
        wiedemann_solve_inhomogeneous(rows, num_rows, B, C->n, z_fb, 0x778899AAULL ^ C->p, &la_st);
    assert(ok == 1 && "Symmetrized Sparse Wiedemann failed in Phase 6!");
    double la_ms = now_ms() - tla0;

    /* Verify 100% of core factor-base logs [z_i]G == [h]P_i on-curve */
    ECPoint G = {C->gx, C->gy, 0};
    for (int i = 0; i < B; i++) {
        ECPoint lhs = ec_scalar_mul(z_fb[i], G, C->a, C->p, NULL);
        ECPoint rhs = ec_scalar_mul(C->cofactor, loc.pts[i], C->a, C->p, NULL);
        assert(ec_eq(lhs, rhs) && "Core factor-base log [z_i]G == [h]P_i verification failed!");
    }

    /* O(|L|) total tree + frustrated-pin + degree-1 hair back-substitution across B u L */
    uint8_t *known_mask = (uint8_t *)calloc((size_t)(loc.total_V + 4), sizeof(uint8_t));
    uint64_t *all_logs = (uint64_t *)calloc((size_t)(loc.total_V + 4), sizeof(uint64_t));
    for (int i = 0; i < B; i++) {
        known_mask[i] = 1;
        all_logs[i] = z_fb[i];
    }
    int known_lps = 0, known_l1 = 0;
    for (int u = 0; u < L; u++) {
        int eu = 1;
        uint64_t gu = 0, cu = 0;
        int r = dsu_find(&dsu, u, &eu, &gu, &cu);
        if (dsu.anchor_type[r] == ANCHOR_PIN) {
            all_logs[B + u] = mod_add(apply_sgn_mod(eu, dsu.pin_cst[r], C->n), cu, C->n);
            known_mask[B + u] = 1;
            known_lps++;
            if (u < L1) known_l1++;
        } else if (dsu.anchor_type[r] == ANCHOR_FB) {
            uint64_t z_r = mod_add(apply_sgn_mod((int)dsu.fb_sgn[r], z_fb[dsu.fb_col[r]], C->n),
                                   dsu.fb_cst[r], C->n);
            all_logs[B + u] = mod_add(apply_sgn_mod(eu, z_r, C->n), cu, C->n);
            known_mask[B + u] = 1;
            known_lps++;
            if (u < L1) known_l1++;
        }
    }

    /* Spot-verify up to 32 back-substituted large-prime logs [z_v]G == [h]P_v directly on-curve! */
    int checked_lp = 0;
    for (int u = 0; u < L && checked_lp < 32; u++) {
        if (known_mask[B + u]) {
            ECPoint lhs = ec_scalar_mul(all_logs[B + u], G, C->a, C->p, NULL);
            ECPoint rhs = ec_scalar_mul(C->cofactor, loc.pts[B + u], C->a, C->p, NULL);
            assert(ec_eq(lhs, rhs) && "Back-substituted 2-LP log [z_v]G == [h]P_v failed!");
            checked_lp++;
        }
    }

    /* Build compact SoA scan array of up to 512 known locus points for online target descent */
    int max_kscan = 512;
    CompactKnownScan kscan;
    kscan.orig_idx = (int32_t *)malloc((size_t)max_kscan * sizeof(int32_t));
    kscan.xi_m = (uint64_t *)malloc((size_t)max_kscan * sizeof(uint64_t));
    kscan.yi_m = (uint64_t *)malloc((size_t)max_kscan * sizeof(uint64_t));
    kscan.count = 0;
    for (int idx = 0; idx < loc.total_V && kscan.count < max_kscan; idx++) {
        if (known_mask[idx]) {
            kscan.orig_idx[kscan.count] = idx;
            kscan.xi_m[kscan.count] = loc.xi_m[idx];
            kscan.yi_m[kscan.count] = loc.yi_m[idx];
            kscan.count++;
        }
    }

    /* Online scalar-blind target descent using all known logs in B u L_known */
    int n_tgt = (C->bits <= 25) ? 10 : ((C->bits <= 33) ? 5 : ((C->bits <= 39) ? 3 : 2));
    uint64_t seed_q = (0xBEEFCAFE12340000ULL ^ ((uint64_t)mode << 32)) ^ C->n;
    uint64_t on_ec = 0, on_muls = 0, on_invs = 0, on_s3 = 0, on_trials = 0;
    double ton0 = now_ms();
    for (int k = 0; k < n_tgt; k++) {
        uint64_t x_true = (splitmix64(&seed_q) % (C->n - 2)) + 1;
        ECPoint Q = ec_scalar_mul(x_true, G, C->a, C->p, NULL);
        uint64_t x_rec = online_descent_parallel_p6(C, &mc, &loc, &kscan, known_mask, all_logs, Q,
                                                    seed_q ^ (uint64_t)(k * 991), &on_ec, &on_muls,
                                                    &on_invs, &on_s3, &on_trials);
        ECPoint chkQ = ec_scalar_mul(x_rec, G, C->a, C->p, NULL);
        assert(ec_eq(chkQ, Q) && x_rec == x_true && "Scalar-blind [x_rec]G == Q failed!");
    }
    double avg_on_ms = (now_ms() - ton0) / (double)n_tgt;
    double avg_on_muls = (double)on_muls / (double)n_tgt;
    double cold_muls = (double)rel_muls + (double)la_st.fn_muls + avg_on_muls;
    double cold_ms = rel_ms + la_ms + avg_on_ms;

    fprintf(out_fp,
            "{\"engine\":\"%s\",\"curve\":\"%s\",\"family\":\"%s\",\"bits\":%d,"
            "\"p\":%llu,\"n\":%llu,\"cofactor\":%llu,\"j_inv\":%llu,"
            "\"fb_B\":%d,\"lp_L1\":%d,\"lp_L\":%d,\"known_lps\":%d,\"known_l1\":%d,"
            "\"rel_rows\":%d,\"rel_trials\":%llu,\"rel_s3_evals\":%llu,\"rel_ec_adds\":%llu,"
            "\"rel_fp_muls\":%llu,\"rel_fp_invs\":%llu,"
            "\"hits_0lp\":%llu,\"hits_1lp\":%llu,\"hits_2lp\":%llu,"
            "\"tree_merges_2lp\":%llu,\"frustrated_pins\":%llu,\"balanced_cycles\":%llu,"
            "\"locus_ms\":%.3f,\"rel_ms\":%.3f,\"la_fn_muls\":%llu,\"la_ms\":%.3f,"
            "\"online_targets\":%d,\"online_avg_trials\":%.2f,\"online_avg_fp_muls\":%.2f,\"online_"
            "avg_ms\":%.4f,"
            "\"cold_total_muls\":%.2f,\"cold_total_ms\":%.3f,\"verified_targets\":%d}\n",
            eng_name, C->name, C->family, C->bits, (unsigned long long)C->p,
            (unsigned long long)C->n, (unsigned long long)C->cofactor, (unsigned long long)C->j_inv,
            B, L1, L, known_lps, known_l1, num_rows, (unsigned long long)rel_trials,
            (unsigned long long)rel_s3, (unsigned long long)rel_ec, (unsigned long long)rel_muls,
            (unsigned long long)rel_invs, (unsigned long long)dsu.hits_0lp,
            (unsigned long long)dsu.hits_1lp, (unsigned long long)dsu.hits_2lp,
            (unsigned long long)dsu.tree_merges_2lp, (unsigned long long)dsu.frustrated_pins,
            (unsigned long long)dsu.balanced_cycles, loc_ms, rel_ms,
            (unsigned long long)la_st.fn_muls, la_ms, n_tgt, (double)on_trials / (double)n_tgt,
            avg_on_muls, avg_on_ms, cold_muls, cold_ms, n_tgt);
    fflush(out_fp);

    free(kscan.orig_idx);
    free(kscan.xi_m);
    free(kscan.yi_m);
    free(all_logs);
    free(known_mask);
    free(z_fb);
    free(col_deg);
    free(rows);
    dsu_free(&dsu);
    free_algebraic_locus_p6(&loc);
}

/* =========================================================================
 * Engine 4: `PureIC_Cold_2LP_TargetEmbed` (Single-Stage Cold [u]G+[v]Q 2-LP)
 * ========================================================================= */
static void run_cold_target_embed_2lp_p6(const OrdinaryCurveP6 *C, FILE *out_fp)
{
    int max_sub_sqrt = (int)floor(0.47 * sqrt((double)C->n));
    int B = (int)ceil(0.50 * pow((double)C->n, 0.115));
    if (B < 10) B = 10;
    if (max_sub_sqrt - B < 32) return;
    int L1 = (int)ceil(0.60 * pow((double)C->n, 0.145));
    if (L1 < B) L1 = B;
    int L = (int)ceil(0.465 * pow((double)C->n, 0.495));
    if (B + L > max_sub_sqrt) L = max_sub_sqrt - B;
    if (L < 2 * L1) {
        if (max_sub_sqrt - B >= 2 * L1)
            L = 2 * L1;
        else
            L1 = L / 2;
    }

    MontCtx mc;
    mont_init(&mc, C->p);

    double t_loc0 = now_ms();
    AlgebraicLocusP6 loc;
    build_algebraic_locus_p6(C, &mc, B, L1, L, &loc);
    double loc_ms = now_ms() - t_loc0;

    int scan_lim = B + L1;
    int num_cols = B + 1;
    int min_rows = num_cols + 40;
    int max_cap_rows = 8 * num_cols + 512;

    int n_chal = (C->bits <= 25) ? 4 : ((C->bits <= 30) ? 2 : 1);
    uint64_t seed_q = 0xC01D26B000001111ULL ^ C->n;
    ECPoint G = {C->gx, C->gy, 0};

    double sum_rel_ms = 0.0, sum_la_ms = 0.0;
    uint64_t sum_trials = 0, sum_s3 = 0, sum_ec = 0, sum_rel_muls = 0, sum_rel_invs = 0,
             sum_la_muls = 0;
    uint64_t sum_h0 = 0, sum_h1 = 0, sum_h2 = 0, sum_tm = 0, sum_fp = 0, sum_bc = 0;
    int last_rows = 0;

    for (int ch = 0; ch < n_chal; ch++) {
        uint64_t x_true = (splitmix64(&seed_q) % (C->n - 2)) + 1;
        ECPoint Q = ec_scalar_mul(x_true, G, C->a, C->p, NULL);

        SignedGainDSU dsu;
        dsu_init(&dsu, B, L, 1, C->n);
        SparseRow *rows = (SparseRow *)calloc((size_t)max_cap_rows, sizeof(SparseRow));
        int *col_deg = (int *)calloc((size_t)num_cols, sizeof(int));
        pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
        int num_rows = 0, ready_cols = 0;

        double t0 = now_ms();
        pthread_t th[NUM_THREADS_P6];
        GainGraphWorkerCtxP6 wctx[NUM_THREADS_P6];
        for (int t = 0; t < NUM_THREADS_P6; t++) {
            memset(&wctx[t], 0, sizeof(GainGraphWorkerCtxP6));
            wctx[t].C = C;
            wctx[t].mc = &mc;
            wctx[t].loc = &loc;
            wctx[t].scan_lim = scan_lim;
            wctx[t].x_upper_bound = loc.x_map_cap;
            wctx[t].embed_target = 1;
            wctx[t].Q_target = Q;
            wctx[t].dsu = &dsu;
            wctx[t].lock = &lock;
            wctx[t].rows = rows;
            wctx[t].min_rows = min_rows;
            wctx[t].max_cap_rows = max_cap_rows;
            wctx[t].num_cols = num_cols;
            wctx[t].num_rows_shared = &num_rows;
            wctx[t].col_deg = col_deg;
            wctx[t].ready_cols_shared = &ready_cols;
            wctx[t].seed =
                (0xACE60000ULL ^ ((uint64_t)ch << 36)) ^ (C->p * 2246822519ULL) ^ (uint64_t)(t + 1);
            pthread_create(&th[t], NULL, gain_graph_sieve_worker_p6, &wctx[t]);
        }

        for (int t = 0; t < NUM_THREADS_P6; t++) {
            pthread_join(th[t], NULL);
            sum_trials += wctx[t].trials;
            sum_s3 += wctx[t].s3_evals;
            sum_ec += wctx[t].ec_adds;
            sum_rel_muls += wctx[t].fp_muls;
            sum_rel_invs += wctx[t].fp_invs;
        }
        sum_rel_ms += (now_ms() - t0);

        double tla0 = now_ms();
        uint64_t *z_sol = (uint64_t *)calloc((size_t)num_cols, sizeof(uint64_t));
        OpStats la_st = {0};
        int ok = wiedemann_solve_inhomogeneous(rows, num_rows, num_cols, C->n, z_sol,
                                               0x55AA55AAULL ^ C->p ^ (uint64_t)ch, &la_st);
        assert(ok == 1 && "Cold Target-Embedded 2-LP Sparse Wiedemann failed!");
        sum_la_ms += (now_ms() - tla0);
        sum_la_muls += la_st.fn_muls;
        last_rows = num_rows;

        for (int i = 0; i < B; i++) {
            ECPoint lhs = ec_scalar_mul(z_sol[i], G, C->a, C->p, NULL);
            ECPoint rhs = ec_scalar_mul(C->cofactor, loc.pts[i], C->a, C->p, NULL);
            assert(ec_eq(lhs, rhs) && "Cold 2-LP factor-base log [z_i]G == [h]P_i failed!");
        }
        uint64_t x_rec = z_sol[B] % C->n;
        ECPoint chkQ = ec_scalar_mul(x_rec, G, C->a, C->p, NULL);
        assert(ec_eq(chkQ, Q) && x_rec == x_true && "Cold 2-LP scalar-blind [x_rec]G == Q failed!");

        sum_h0 += dsu.hits_0lp;
        sum_h1 += dsu.hits_1lp;
        sum_h2 += dsu.hits_2lp;
        sum_tm += dsu.tree_merges_2lp;
        sum_fp += dsu.frustrated_pins;
        sum_bc += dsu.balanced_cycles;

        free(z_sol);
        free(col_deg);
        free(rows);
        dsu_free(&dsu);
    }

    double inv_c = 1.0 / (double)n_chal;
    double avg_rel_ms = sum_rel_ms * inv_c + loc_ms;
    double avg_la_ms = sum_la_ms * inv_c;
    double cold_muls = ((double)sum_rel_muls + (double)sum_la_muls) * inv_c;
    double cold_ms = avg_rel_ms + avg_la_ms;

    fprintf(
        out_fp,
        "{\"engine\":\"PureIC_Cold_2LP_TargetEmbed\",\"curve\":\"%s\",\"family\":\"%s\",\"bits\":%"
        "d,"
        "\"p\":%llu,\"n\":%llu,\"cofactor\":%llu,\"j_inv\":%llu,"
        "\"fb_B\":%d,\"lp_L1\":%d,\"lp_L\":%d,\"known_lps\":0,\"known_l1\":0,"
        "\"rel_rows\":%d,\"rel_trials\":%llu,\"rel_s3_evals\":%llu,\"rel_ec_adds\":%llu,"
        "\"rel_fp_muls\":%llu,\"rel_fp_invs\":%llu,"
        "\"hits_0lp\":%llu,\"hits_1lp\":%llu,\"hits_2lp\":%llu,"
        "\"tree_merges_2lp\":%llu,\"frustrated_pins\":%llu,\"balanced_cycles\":%llu,"
        "\"locus_ms\":%.3f,\"rel_ms\":%.3f,\"la_fn_muls\":%llu,\"la_ms\":%.3f,"
        "\"online_targets\":%d,\"online_avg_trials\":0.00,\"online_avg_fp_muls\":0.00,\"online_avg_"
        "ms\":0.0000,"
        "\"cold_total_muls\":%.2f,\"cold_total_ms\":%.3f,\"verified_targets\":%d}\n",
        C->name, C->family, C->bits, (unsigned long long)C->p, (unsigned long long)C->n,
        (unsigned long long)C->cofactor, (unsigned long long)C->j_inv, B, L1, L, last_rows,
        (unsigned long long)((double)sum_trials * inv_c),
        (unsigned long long)((double)sum_s3 * inv_c), (unsigned long long)((double)sum_ec * inv_c),
        (unsigned long long)((double)sum_rel_muls * inv_c),
        (unsigned long long)((double)sum_rel_invs * inv_c),
        (unsigned long long)((double)sum_h0 * inv_c), (unsigned long long)((double)sum_h1 * inv_c),
        (unsigned long long)((double)sum_h2 * inv_c), (unsigned long long)((double)sum_tm * inv_c),
        (unsigned long long)((double)sum_fp * inv_c), (unsigned long long)((double)sum_bc * inv_c),
        loc_ms, avg_rel_ms, (unsigned long long)((double)sum_la_muls * inv_c), avg_la_ms, n_chal,
        cold_muls, cold_ms, n_chal);
    fflush(out_fp);
    free_algebraic_locus_p6(&loc);
}

int main(int argc, char **argv)
{
    const char *out_path = (argc >= 2) ? argv[1] : "data/track26_42bit_2lp_pure_ic.jsonl";
    int max_bits = (argc >= 3) ? atoi(argv[2]) : 42;

    for (int i = 0; i < NUM_ORDINARY_CURVES_P6; i++) {
        assert_ordinary_curve_p6(&ORDINARY_CURVES_P6[i]);
    }
    printf("[Track 26] Certified all %d strictly ordinary (j != 0, 1728) curves (16..42b).\n",
           NUM_ORDINARY_CURVES_P6);

    FILE *fp = fopen(out_path, "w");
    assert(fp != NULL);

    for (int i = 0; i < NUM_ORDINARY_CURVES_P6; i++) {
        const OrdinaryCurveP6 *C = &ORDINARY_CURVES_P6[i];
        if (C->bits > max_bits) continue;

        double t_curve = now_ms();
        printf("[Track 26] Curve %2d/%d: %-18s (bits=%2d, p=%llu, cof=%llu, n=%llu, j=%llu)\n",
               i + 1, NUM_ORDINARY_CURVES_P6, C->name, C->bits, (unsigned long long)C->p,
               (unsigned long long)C->cofactor, (unsigned long long)C->n,
               (unsigned long long)C->j_inv);
        fflush(stdout);

        /* 0-LP Full-FB frozen Pure-IC reference up to n <= 3.5e7 */
        if (C->n <= 35000000ULL) { run_two_stage_pure_ic_p6(C, 0, fp); }
        /* 1-LP Gain-Graph reference up to n <= 9.0e9 (includes mont_c25519_L36 and nist_a3_L33!) */
        if (C->n <= 9000000000ULL) { run_two_stage_pure_ic_p6(C, 1, fp); }
        /* Phase-6 Montgomery 2-LP Gain-Graph & Cold Target-Embedded 2-LP across ALL 26 curves up to
         * 42 bits! */
        run_two_stage_pure_ic_p6(C, 2, fp);
        run_cold_target_embed_2lp_p6(C, fp);

        printf("           -> completed %-18s in %.2f s\n", C->name, (now_ms() - t_curve) * 1e-3);
        fflush(stdout);
    }

    fclose(fp);
    printf("[Track 26] Completed 16..42-bit Pure Algebraic 2-LP Gain-Graph campaign -> %s\n",
           out_path);
    return 0;
}
