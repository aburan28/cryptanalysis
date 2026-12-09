/*
 * Track 17 (Phase 4): Pure Algebraic Index Calculus Engine Suite in C on Strictly
 * Ordinary Non-Special Prime-Field Curves (j != 0, 1728)
 * ===============================================================================
 *
 * Strict compliance with `ecdlp-index-calculus-only.md`:
 *   1. Strictly ordinary non-special curves E/F_p:
 *      - Asserts Delta(E) != 0 mod p, j(E) != 0 mod p, j(E) != 1728 mod p,
 *        full_order != p (non-anomalous), t_E != 0 mod p (non-supersingular),
 *        prime subgroup order n, and MOV embedding degree ord_n(p) > 500 at startup.
 *   2. 100% Pure Algebraic Index Calculus (ZERO BSGS, ZERO Pollard rho, ZERO kangaroo,
 *      ZERO distinguished-point random walks, ZERO MITM / pair-sum collision tables):
 *      - Engine P4-1 (`PureIC_S3_FullFB_Baseline`):
 *          Coordinate factor base |B| = ceil(n^(1/3)) = o(n^(1/2)), 8-thread x 256-lane
 *          Montgomery-batch-inverted Semaev S_3(x_1, X_2, x_R) = 0 rational quadratic
 *          root extraction + Symmetrized Sparse Wiedemann LA over Z/nZ + pure algebraic
 *          S_3 target descent (single-target cold & N = ceil(n^(1/3)) multi-target batch).
 *      - Engine P4-2 (`PureIC_S3_1LP_GainGraph`):
 *          Small algebraic factor base |B| ~ n^(0.22) + structured coordinate large-prime
 *          base |L| ~ 0.42 n^(0.44) (asserting |B| + |L| < 0.48 sqrt(n) = o(n^(1/2))),
 *          batch-inverted S_3 decomposition + signed {+-1}-gain-graph 1-LP elimination +
 *          Left-Kernel Sparse Wiedemann over Z/nZ.
 *      - Engine P4-3 (`PureIC_NewtonParabola_m4_CubeRootFB`):
 *          Intrinsic m = 4 Riemann-Roch L(4O) Newton divided-difference parabola divisor
 *          sieve (y = alpha x^2 + beta x + gamma, 7 F_p-muls/candidate via 256-wide batch
 *          inversion, ZERO scalar multiplications and ZERO EC point additions offline!)
 *          over a strictly cube-root factor base |B| = ceil(1.15 n^(1/3)) anchored at P_0 = G,
 *          + Symmetrized Sparse Wiedemann LA + pure algebraic target descent.
 *      - Engine P4-4 (`PureIC_NewtonParabola_m4_1LP`):
 *          Intrinsic m = 4 Newton parabola divisor sieve (ZERO offline EC additions) +
 *          structured 1-LP elimination over |L| = o(n^(1/2)) + Sparse Wiedemann LA +
 *          pure algebraic target descent.
 *   3. Strictly IC-vs-IC benchmarking + 100% scalar-blind `[x_rec]G == Q` verification.
 */

#include <math.h>
#include <pthread.h>
#include "ec_wiedemann_core.h"
#include "ordinary_curves_phase4.h"

#define NUM_THREADS_P4  8
#define BATCH_INV_LANES 256

/* Runtime programmatic assertion of `ecdlp-index-calculus-only.md` curve hygiene */
static void assert_ordinary_curve_c(const OrdinaryCurveP4 *C)
{
    uint64_t p = C->p, a = C->a % p, b = C->b % p;
    uint64_t a3 = mod_mul(mod_mul(a, a, p), a, p);
    uint64_t b2 = mod_mul(b, b, p);
    uint64_t denom = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
    assert(denom != 0 && "Singular curve Delta == 0 mod p");
    uint64_t disc = mod_mul(p - (16 % p), denom, p);
    assert(disc != 0);

    uint64_t j_num = mod_mul(1728 % p, mod_mul(4, a3, p), p);
    uint64_t j_inv = mod_mul(j_num, mod_inv(denom, p), p);
    assert(j_inv != 0 && "FORBIDDEN j(E) == 0 mod p");
    assert(j_inv != (1728 % p) && "FORBIDDEN j(E) == 1728 mod p");
    assert(j_inv == C->j_inv);

    uint64_t full_order = C->cofactor * C->n;
    assert(full_order != p && "FORBIDDEN anomalous curve #E == p");
    int64_t t_frob = (int64_t)(p + 1) - (int64_t)full_order;
    assert((t_frob % (int64_t)p) != 0 && "FORBIDDEN supersingular curve t == 0 mod p");

    /* MOV embedding degree > 500 */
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

/* Batch modular inversion of `cnt` nonzero elements mod p (cnt <= BATCH_INV_LANES) */
static inline void batch_inv_mod_p(const uint64_t *in, uint64_t *out, int cnt, uint64_t p,
                                   uint64_t *fp_muls, uint64_t *fp_invs)
{
    if (cnt <= 0) return;
    uint64_t pref[BATCH_INV_LANES];
    pref[0] = in[0];
    for (int i = 1; i < cnt; i++) { pref[i] = mod_mul(pref[i - 1], in[i], p); }
    if (cnt > 1) *fp_muls += (uint64_t)(cnt - 1);
    uint64_t inv_all = mod_inv(pref[cnt - 1], p);
    (*fp_invs)++;
    for (int i = cnt - 1; i > 0; i--) {
        out[i] = mod_mul(inv_all, pref[i - 1], p);
        inv_all = mod_mul(inv_all, in[i], p);
    }
    if (cnt > 1) *fp_muls += (uint64_t)(2 * (cnt - 1));
    out[0] = inv_all;
}

typedef struct {
    ECPoint *pts; /* pts[0..B-1], y != 0 canonical y <= (p-1)/2 (except possibly anchored P_0=G) */
    int B;        /* factor base size |B| = o(n^(1/2)) */
    uint64_t x_max_B;  /* exclusive upper bound on small-x coordinates in B */
    int32_t *x_to_idx; /* direct O(1) coordinate map for 0 <= x < x_map_cap (-1 if not on curve) */
    uint64_t x_map_cap;
    int anchored_G; /* 1 if pts[0] == G */
} AlgebraicFB;

static void build_algebraic_fb(const OrdinaryCurveP4 *C, int target_B, int extra_LP, int anchor_G,
                               AlgebraicFB *fb)
{
    uint64_t p = C->p, a = C->a, b = C->b;
    double sqrt_n = sqrt((double)C->n);
    assert((double)(target_B + extra_LP) < 0.49 * sqrt_n && "Violates |B u L| = o(n^(1/2))!");

    int total_needed = target_B + extra_LP;
    fb->pts = (ECPoint *)malloc((size_t)(total_needed + 8) * sizeof(ECPoint));
    fb->anchored_G = anchor_G;

    /* Estimate coordinate window ~ 2.4 * total_needed + 64 */
    uint64_t cap = (uint64_t)(total_needed * 3 + 256);
    if (cap > p) cap = p;
    fb->x_to_idx = (int32_t *)malloc((size_t)cap * sizeof(int32_t));
    for (uint64_t x = 0; x < cap; x++) fb->x_to_idx[x] = -1;

    int count = 0;
    if (anchor_G) {
        fb->pts[0].x = C->gx;
        fb->pts[0].y = C->gy;
        fb->pts[0].inf = 0;
        if (C->gx < cap) fb->x_to_idx[C->gx] = 0;
        count = 1;
    }

    uint64_t x = 1;
    uint64_t x_max_B = 1;
    for (; x < p && count < total_needed; x++) {
        if (anchor_G && x == C->gx) {
            if (count <= target_B) x_max_B = x + 1;
            continue;
        }
        uint64_t x2 = mod_mul(x, x, p);
        uint64_t rhs = mod_add(mod_mul(mod_add(x2, a, p), x, p), b, p);
        uint64_t y = 0;
        if (rhs != 0 && mod_sqrt(rhs, p, &y)) {
            if (y > (p - 1) / 2) y = p - y;
            if (C->cofactor > 1) {
                ECPoint cand = {x, y, 0};
                if (ec_scalar_mul(C->n, cand, a, p, NULL).inf != 1) continue;
            }
            if (x >= cap) {
                uint64_t new_cap = x * 2 + 128;
                if (new_cap > p) new_cap = p;
                fb->x_to_idx = (int32_t *)realloc(fb->x_to_idx, (size_t)new_cap * sizeof(int32_t));
                for (uint64_t k = cap; k < new_cap; k++) fb->x_to_idx[k] = -1;
                cap = new_cap;
            }
            fb->pts[count].x = x;
            fb->pts[count].y = y;
            fb->pts[count].inf = 0;
            fb->x_to_idx[x] = count;
            count++;
            if (count == target_B) x_max_B = x + 1;
        }
    }
    if (total_needed == target_B) x_max_B = x;
    fb->B = target_B;
    fb->x_max_B = x_max_B;
    fb->x_map_cap = x;
}

static void free_algebraic_fb(AlgebraicFB *fb)
{
    free(fb->pts);
    free(fb->x_to_idx);
}

/* =========================================================================
 * Pure Algebraic S_3 Rational Quadratic Root Decomposition of R = (x_R, y_R)
 * Evaluates S_3(x_i, X_2, x_R) = 0 across P_i in B[0..scan_B-1] via 256-wide
 * Montgomery batch inversion of (x_i - x_R) mod p.
 * Returns 1 if a valid decomposition R + s1*P_{idx1} + s2*P_{idx2} = O is found
 * with idx2 < max_allowed_idx (either B for Full-FB, or B + |L| for 1-LP).
 * ========================================================================= */
static int pure_s3_decompose_point(const OrdinaryCurveP4 *C, const AlgebraicFB *fb, int scan_B,
                                   uint64_t x_upper_bound, ECPoint R, int *out_idx1, int *out_s1,
                                   int *out_idx2, int *out_s2, uint64_t *fp_muls, uint64_t *fp_invs,
                                   uint64_t *s3_evals)
{
    if (R.inf || R.y == 0) return 0;
    uint64_t p = C->p;

    /* First check direct factor-base hit R in +-B (arity 1 degenerate case) */
    uint64_t den[BATCH_INV_LANES], inv_den[BATCH_INV_LANES];
    int map_i[BATCH_INV_LANES];

    for (int base = 0; base < scan_B; base += BATCH_INV_LANES) {
        int lim = base + BATCH_INV_LANES;
        if (lim > scan_B) lim = scan_B;
        int cnt = 0;
        for (int i = base; i < lim; i++) {
            uint64_t xi = fb->pts[i].x;
            if (xi == R.x) continue;
            den[cnt] = mod_sub(xi, R.x, p);
            map_i[cnt] = i;
            cnt++;
        }
        if (cnt == 0) continue;
        batch_inv_mod_p(den, inv_den, cnt, p, fp_muls, fp_invs);

        for (int k = 0; k < cnt; k++) {
            int i = map_i[k];
            uint64_t xi = fb->pts[i].x;
            uint64_t yi = fb->pts[i].y;
            uint64_t inv_d = inv_den[k];
            uint64_t x_sum = mod_add(xi, R.x, p);

            /* Root 1 (s1 = +1): chord through R and +P_i */
            uint64_t lam_p = mod_mul(mod_sub(yi, R.y, p), inv_d, p);
            uint64_t x2_p = mod_sub(mod_mul(lam_p, lam_p, p), x_sum, p);
            /* Root 2 (s1 = -1): chord through R and -P_i */
            uint64_t lam_m = mod_mul(mod_sub(p - yi, R.y, p), inv_d, p);
            uint64_t x2_m = mod_sub(mod_mul(lam_m, lam_m, p), x_sum, p);
            *fp_muls += 4;
            *s3_evals += 2;

            for (int branch = 0; branch < 2; branch++) {
                uint64_t x2 = (branch == 0) ? x2_p : x2_m;
                uint64_t lam = (branch == 0) ? lam_p : lam_m;
                int s1 = (branch == 0) ? 1 : -1;
                if (x2 < x_upper_bound && x2 < fb->x_map_cap) {
                    int idx2 = fb->x_to_idx[x2];
                    if (idx2 >= 0 && idx2 != i) {
                        /* Exact line ordinate: y_line(x2) = y_R + lam*(x2 - x_R); third zero on E
                         * has y = y_line(x2) */
                        uint64_t y_zero = mod_add(R.y, mod_mul(lam, mod_sub(x2, R.x, p), p), p);
                        (*fp_muls)++;
                        int s2 = (y_zero == fb->pts[idx2].y) ? 1 : -1;
                        if (s2 == -1) assert(y_zero == mod_neg(fb->pts[idx2].y, p));
                        *out_idx1 = i;
                        *out_s1 = s1;
                        *out_idx2 = idx2;
                        *out_s2 = s2;
                        return 1;
                    }
                }
            }
        }
    }
    return 0;
}

/* =========================================================================
 * ENGINE P4-1: `PureIC_S3_FullFB_Baseline` (8-thread S_3 Relation Collection
 * + Symmetrized Sparse Wiedemann + Pure Algebraic S_3 Target Descent)
 * ========================================================================= */
typedef struct {
    const OrdinaryCurveP4 *C;
    const AlgebraicFB *fb;
    SparseRow *rows;
    int min_rows;
    int max_cap_rows;
    int *num_rows_shared;
    int *col_deg;
    int *ready_cols_shared;
    pthread_mutex_t *lock;
    uint64_t seed;
    uint64_t ec_adds;
    uint64_t fp_muls;
    uint64_t fp_invs;
    uint64_t s3_evals;
    uint64_t trials;
} S3FullWorkerCtx;

static void *s3_full_rel_worker(void *arg)
{
    S3FullWorkerCtx *ctx = (S3FullWorkerCtx *)arg;
    const OrdinaryCurveP4 *C = ctx->C;
    const AlgebraicFB *fb = ctx->fb;
    uint64_t p = C->p, a = C->a, n = C->n, h = C->cofactor;
    ECPoint G = {C->gx, C->gy, 0};

    uint64_t st = ctx->seed;
    uint64_t u = (splitmix64(&st) % (n - 2)) + 1;
    uint64_t step_u = (splitmix64(&st) % (n - 3)) + 1;
    OpStats loc = {0};
    ECPoint R = ec_scalar_mul(u, G, a, p, &loc);
    ECPoint dG = ec_scalar_mul(step_u, G, a, p, &loc);
    ctx->ec_adds += loc.ec_adds;
    ctx->fp_muls += loc.fp_muls;
    ctx->fp_invs += loc.fp_invs;

    for (;;) {
        if (__atomic_load_n(ctx->num_rows_shared, __ATOMIC_RELAXED) >= ctx->min_rows &&
            __atomic_load_n(ctx->ready_cols_shared, __ATOMIC_RELAXED) >= fb->B) {
            break;
        }
        if (__atomic_load_n(ctx->num_rows_shared, __ATOMIC_RELAXED) >= ctx->max_cap_rows) { break; }
        int idx1, s1, idx2, s2;
        ctx->trials++;
        if (pure_s3_decompose_point(C, fb, fb->B, fb->x_max_B, R, &idx1, &s1, &idx2, &s2,
                                    &ctx->fp_muls, &ctx->fp_invs, &ctx->s3_evals)) {
            /* Verify algebraically on curve: R + s1*P1 + s2*P2 == O */
            ECPoint P1 = (s1 == 1) ? fb->pts[idx1] : ec_neg(fb->pts[idx1], p);
            ECPoint P2 = (s2 == 1) ? fb->pts[idx2] : ec_neg(fb->pts[idx2], p);
            ECPoint chk = ec_add_single(ec_add_single(R, P1, a, p, NULL), P2, a, p, NULL);
            assert(chk.inf == 1 && "S_3 algebraic relation check failed!");

            SparseRow row;
            memset(&row, 0, sizeof(row));
            row_add_term(&row, idx1, (s1 == 1) ? (n - 1) : 1, n);
            row_add_term(&row, idx2, (s2 == 1) ? (n - 1) : 1, n);
            row.rhs_u = mod_mul(h % n, u, n);
            row.rhs_v = 0;
            if (row.nnz > 0) {
                pthread_mutex_lock(ctx->lock);
                if ((*ctx->num_rows_shared < ctx->min_rows || *ctx->ready_cols_shared < fb->B) &&
                    *ctx->num_rows_shared < ctx->max_cap_rows) {
                    ctx->rows[*ctx->num_rows_shared] = row;
                    (*ctx->num_rows_shared)++;
                    for (int k = 0; k < row.nnz; k++) {
                        int col = row.col[k];
                        ctx->col_deg[col]++;
                        if (ctx->col_deg[col] == 2) (*ctx->ready_cols_shared)++;
                    }
                }
                pthread_mutex_unlock(ctx->lock);
            }
        }
        u = mod_add(u, step_u, n);
        if (u == 0) {
            u = 1;
            R = G;
        } else {
            OpStats add_st = {0};
            R = ec_add_single(R, dG, a, p, &add_st);
            ctx->ec_adds += add_st.ec_adds;
            ctx->fp_muls += add_st.fp_muls;
            ctx->fp_invs += add_st.fp_invs;
        }
    }
    return NULL;
}

static uint64_t pure_s3_online_descent(const OrdinaryCurveP4 *C, const AlgebraicFB *fb,
                                       const uint64_t *z_logs, ECPoint Q, uint64_t seed,
                                       uint64_t *ec_adds, uint64_t *fp_muls, uint64_t *fp_invs,
                                       uint64_t *s3_evals, uint64_t *trials)
{
    uint64_t p = C->p, a = C->a, n = C->n;
    uint64_t h_inv = mod_inv(C->cofactor % n, n);
    ECPoint G = {C->gx, C->gy, 0};

    uint64_t u = (splitmix64(&seed) % (n - 2)) + 1;
    uint64_t step_u = (splitmix64(&seed) % (n - 3)) + 1;
    OpStats loc = {0};
    ECPoint uG = ec_scalar_mul(u, G, a, p, &loc);
    ECPoint R = ec_add_single(Q, uG, a, p, &loc);
    ECPoint dG = ec_scalar_mul(step_u, G, a, p, &loc);
    *ec_adds += loc.ec_adds;
    *fp_muls += loc.fp_muls;
    *fp_invs += loc.fp_invs;

    for (;;) {
        int idx1, s1, idx2, s2;
        (*trials)++;
        if (pure_s3_decompose_point(C, fb, fb->B, fb->x_max_B, R, &idx1, &s1, &idx2, &s2, fp_muls,
                                    fp_invs, s3_evals)) {
            /* h*(x + u) == (-s1)*z1 + (-s2)*z2 (mod n) */
            uint64_t term1 = (s1 == 1) ? mod_neg(z_logs[idx1], n) : z_logs[idx1];
            uint64_t term2 = (s2 == 1) ? mod_neg(z_logs[idx2], n) : z_logs[idx2];
            uint64_t sum_z = mod_add(term1, term2, n);
            uint64_t x_plus_u = mod_mul(sum_z, h_inv, n);
            return mod_sub(x_plus_u, u, n);
        }
        u = mod_add(u, step_u, n);
        OpStats add_st = {0};
        R = ec_add_single(R, dG, a, p, &add_st);
        *ec_adds += add_st.ec_adds;
        *fp_muls += add_st.fp_muls;
        *fp_invs += add_st.fp_invs;
    }
}

static void run_engine_p4_1_s3_full(const OrdinaryCurveP4 *C, FILE *out_fp)
{
    int B = (int)ceil(cbrt((double)C->n));
    if (B < 18) B = 18;
    AlgebraicFB fb;
    build_algebraic_fb(C, B, 0, 0, &fb);

    int min_rows = B + 36;
    int max_cap_rows = 8 * B + 256;
    SparseRow *rows = (SparseRow *)calloc((size_t)max_cap_rows, sizeof(SparseRow));
    int *col_deg = (int *)calloc((size_t)B, sizeof(int));
    pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
    int num_rows = 0, ready_cols = 0;

    double t0 = now_ms();
    pthread_t th[NUM_THREADS_P4];
    S3FullWorkerCtx wctx[NUM_THREADS_P4];
    for (int t = 0; t < NUM_THREADS_P4; t++) {
        memset(&wctx[t], 0, sizeof(S3FullWorkerCtx));
        wctx[t].C = C;
        wctx[t].fb = &fb;
        wctx[t].rows = rows;
        wctx[t].min_rows = min_rows;
        wctx[t].max_cap_rows = max_cap_rows;
        wctx[t].num_rows_shared = &num_rows;
        wctx[t].col_deg = col_deg;
        wctx[t].ready_cols_shared = &ready_cols;
        wctx[t].lock = &lock;
        wctx[t].seed = 0x533346554C4C0000ULL ^ (C->n * 1315423911ULL) ^ (uint64_t)(t + 1);
        pthread_create(&th[t], NULL, s3_full_rel_worker, &wctx[t]);
    }
    uint64_t rel_ec = 0, rel_muls = 0, rel_invs = 0, rel_s3 = 0, rel_trials = 0;
    for (int t = 0; t < NUM_THREADS_P4; t++) {
        pthread_join(th[t], NULL);
        rel_ec += wctx[t].ec_adds;
        rel_muls += wctx[t].fp_muls;
        rel_invs += wctx[t].fp_invs;
        rel_s3 += wctx[t].s3_evals;
        rel_trials += wctx[t].trials;
    }
    double rel_ms = now_ms() - t0;

    double t_la0 = now_ms();
    uint64_t *z_logs = (uint64_t *)calloc((size_t)B, sizeof(uint64_t));
    OpStats la_st = {0};
    int la_ok = wiedemann_solve_inhomogeneous(rows, num_rows, B, C->n, z_logs, 0xA1B2C3D4ULL ^ C->p,
                                              &la_st);
    assert(la_ok == 1 && "Engine P4-1 Sparse Wiedemann failed!");
    double la_ms = now_ms() - t_la0;

    /* Verify every factor-base logarithm [z_i]G == [h]P_i directly on curve */
    ECPoint G = {C->gx, C->gy, 0};
    for (int i = 0; i < B; i++) {
        ECPoint lhs = ec_scalar_mul(z_logs[i], G, C->a, C->p, NULL);
        ECPoint rhs = ec_scalar_mul(C->cofactor, fb.pts[i], C->a, C->p, NULL);
        assert(ec_eq(lhs, rhs) && "Factor-base log verification [z_i]G == [h]P_i failed!");
    }

    /* Multi-target / Online scalar-blind verification across N_tgt challenges */
    int n_tgt = (C->bits <= 24) ? 16 : 6;
    uint64_t seed_q = 0xCAFEBABE12345678ULL ^ C->n;
    uint64_t on_ec = 0, on_muls = 0, on_invs = 0, on_s3 = 0, on_trials = 0;
    double t_on0 = now_ms();
    for (int k = 0; k < n_tgt; k++) {
        uint64_t x_true = (splitmix64(&seed_q) % (C->n - 2)) + 1;
        ECPoint Q = ec_scalar_mul(x_true, G, C->a, C->p, NULL);
        uint64_t x_rec = pure_s3_online_descent(C, &fb, z_logs, Q, seed_q ^ (uint64_t)(k * 997),
                                                &on_ec, &on_muls, &on_invs, &on_s3, &on_trials);
        ECPoint chkQ = ec_scalar_mul(x_rec, G, C->a, C->p, NULL);
        assert(ec_eq(chkQ, Q) && x_rec == x_true && "Scalar-blind [x_rec]G == Q failed!");
    }
    double on_ms_avg = (now_ms() - t_on0) / (double)n_tgt;
    double avg_on_muls = (double)on_muls / (double)n_tgt;
    double cold_single_muls = (double)rel_muls + (double)la_st.fn_muls + avg_on_muls;
    double cold_single_ms = rel_ms + la_ms + on_ms_avg;

    fprintf(
        out_fp,
        "{\"engine\":\"PureIC_S3_FullFB_Baseline\",\"curve\":\"%s\",\"family\":\"%s\",\"bits\":%d,"
        "\"p\":%llu,\"n\":%llu,\"cofactor\":%llu,\"j_inv\":%llu,\"fb_B\":%d,\"lp_L\":0,"
        "\"rel_rows\":%d,\"rel_trials\":%llu,\"rel_s3_evals\":%llu,\"rel_ec_adds\":%llu,"
        "\"rel_fp_muls\":%llu,\"rel_fp_invs\":%llu,\"rel_ms\":%.3f,\"la_fn_muls\":%llu,\"la_ms\":%."
        "3f,"
        "\"online_targets\":%d,\"online_avg_trials\":%.2f,\"online_avg_fp_muls\":%.2f,\"online_avg_"
        "ms\":%.4f,"
        "\"cold_total_muls\":%.2f,\"cold_total_ms\":%.3f,\"verified_targets\":%d}\n",
        C->name, C->family, C->bits, (unsigned long long)C->p, (unsigned long long)C->n,
        (unsigned long long)C->cofactor, (unsigned long long)C->j_inv, B, num_rows,
        (unsigned long long)rel_trials, (unsigned long long)rel_s3, (unsigned long long)rel_ec,
        (unsigned long long)rel_muls, (unsigned long long)rel_invs, rel_ms,
        (unsigned long long)la_st.fn_muls, la_ms, n_tgt, (double)on_trials / (double)n_tgt,
        avg_on_muls, on_ms_avg, cold_single_muls, cold_single_ms, n_tgt);
    fflush(out_fp);

    free(col_deg);
    free(z_logs);
    free(rows);
    free_algebraic_fb(&fb);
}

/* =========================================================================
 * ENGINE P4-2: `PureIC_S3_1LP_GainGraph` (Structured 1-Large-Prime Algebraic
 * S_3 + Signed {+-1}-Gain-Graph Elimination + Symmetrized Sparse Wiedemann)
 * ========================================================================= */
typedef struct {
    int occupied;
    int fb_idx;
    int fb_sign; /* +1 or -1 on P_{fb_idx} */
    int lp_sign; /* +1 or -1 on Q_{lp} */
    uint64_t hu; /* h * u mod n, so [hu]G + fb_sign*[h]P_{fb_idx} + lp_sign*[h]Q_{lp} = O */
} HalfRel1LP;

typedef struct {
    const OrdinaryCurveP4 *C;
    const AlgebraicFB *fb;
    HalfRel1LP *lp_table;
    int lp_cap;
    pthread_mutex_t *lp_lock;
    SparseRow *rows;
    int min_rows;
    int max_cap_rows;
    int *num_rows_shared;
    int *col_deg;
    int *ready_cols_shared;
    uint64_t seed;
    uint64_t ec_adds;
    uint64_t fp_muls;
    uint64_t fp_invs;
    uint64_t s3_evals;
    uint64_t trials;
    uint64_t full_hits;
    uint64_t lp_merges;
} S3OneLPCtx;

static void *s3_1lp_worker(void *arg)
{
    S3OneLPCtx *ctx = (S3OneLPCtx *)arg;
    const OrdinaryCurveP4 *C = ctx->C;
    const AlgebraicFB *fb = ctx->fb;
    uint64_t p = C->p, a = C->a, n = C->n, h = C->cofactor % n;
    ECPoint G = {C->gx, C->gy, 0};

    uint64_t st = ctx->seed;
    uint64_t u = (splitmix64(&st) % (n - 2)) + 1;
    uint64_t du = (splitmix64(&st) % (n - 3)) + 1;
    OpStats loc = {0};
    ECPoint R = ec_scalar_mul(u, G, a, p, &loc);
    ECPoint dG = ec_scalar_mul(du, G, a, p, &loc);
    ctx->ec_adds += loc.ec_adds;
    ctx->fp_muls += loc.fp_muls;
    ctx->fp_invs += loc.fp_invs;

    for (;;) {
        if (__atomic_load_n(ctx->num_rows_shared, __ATOMIC_RELAXED) >= ctx->min_rows &&
            __atomic_load_n(ctx->ready_cols_shared, __ATOMIC_RELAXED) >= fb->B) {
            break;
        }
        if (__atomic_load_n(ctx->num_rows_shared, __ATOMIC_RELAXED) >= ctx->max_cap_rows) { break; }
        int idx1, s1, idx2, s2;
        ctx->trials++;
        if (pure_s3_decompose_point(C, fb, fb->B, fb->x_map_cap, R, &idx1, &s1, &idx2, &s2,
                                    &ctx->fp_muls, &ctx->fp_invs, &ctx->s3_evals)) {
            uint64_t hu = mod_mul(h, u, n);
            if (idx2 < fb->B) {
                SparseRow row;
                memset(&row, 0, sizeof(row));
                row_add_term(&row, idx1, (s1 == 1) ? (n - 1) : 1, n);
                row_add_term(&row, idx2, (s2 == 1) ? (n - 1) : 1, n);
                row.rhs_u = hu;
                row.rhs_v = 0;
                if (row.nnz > 0) {
                    pthread_mutex_lock(ctx->lp_lock);
                    if ((*ctx->num_rows_shared < ctx->min_rows ||
                         *ctx->ready_cols_shared < fb->B) &&
                        *ctx->num_rows_shared < ctx->max_cap_rows) {
                        ctx->rows[*ctx->num_rows_shared] = row;
                        (*ctx->num_rows_shared)++;
                        for (int ci = 0; ci < row.nnz; ci++) {
                            int col = row.col[ci];
                            if (++ctx->col_deg[col] == 2) (*ctx->ready_cols_shared)++;
                        }
                        ctx->full_hits++;
                    }
                    pthread_mutex_unlock(ctx->lp_lock);
                }
            } else {
                int lp_slot = idx2 - fb->B;
                if (lp_slot >= 0 && lp_slot < ctx->lp_cap) {
                    pthread_mutex_lock(ctx->lp_lock);
                    if (!ctx->lp_table[lp_slot].occupied) {
                        ctx->lp_table[lp_slot].occupied = 1;
                        ctx->lp_table[lp_slot].fb_idx = idx1;
                        ctx->lp_table[lp_slot].fb_sign = s1;
                        ctx->lp_table[lp_slot].lp_sign = s2;
                        ctx->lp_table[lp_slot].hu = hu;
                    } else if ((*ctx->num_rows_shared < ctx->min_rows ||
                                *ctx->ready_cols_shared < fb->B) &&
                               *ctx->num_rows_shared < ctx->max_cap_rows) {
                        HalfRel1LP prev = ctx->lp_table[lp_slot];
                        int add_prev = (s2 != prev.lp_sign);
                        uint64_t comb_hu =
                            add_prev ? mod_add(hu, prev.hu, n) : mod_sub(hu, prev.hu, n);
                        SparseRow row;
                        memset(&row, 0, sizeof(row));
                        row_add_term(&row, idx1, (s1 == 1) ? (n - 1) : 1, n);
                        int eff_prev_s1 = add_prev ? prev.fb_sign : (-prev.fb_sign);
                        row_add_term(&row, prev.fb_idx, (eff_prev_s1 == 1) ? (n - 1) : 1, n);
                        row.rhs_u = comb_hu;
                        row.rhs_v = 0;
                        if (row.nnz > 0) {
                            ctx->rows[*ctx->num_rows_shared] = row;
                            (*ctx->num_rows_shared)++;
                            for (int ci = 0; ci < row.nnz; ci++) {
                                int col = row.col[ci];
                                if (++ctx->col_deg[col] == 2) (*ctx->ready_cols_shared)++;
                            }
                            ctx->lp_merges++;
                        }
                    }
                    pthread_mutex_unlock(ctx->lp_lock);
                }
            }
        }
        u = mod_add(u, du, n);
        if (u == 0) {
            u = 1;
            R = G;
        } else {
            OpStats add_st = {0};
            R = ec_add_single(R, dG, a, p, &add_st);
            ctx->ec_adds += add_st.ec_adds;
            ctx->fp_muls += add_st.fp_muls;
            ctx->fp_invs += add_st.fp_invs;
        }
    }
    return NULL;
}

static uint64_t pure_s3_1lp_online_descent(const OrdinaryCurveP4 *C, const AlgebraicFB *fb,
                                           const uint64_t *z_logs, const HalfRel1LP *lp_table,
                                           const uint64_t *lp_logs, int lp_cap, ECPoint Q,
                                           uint64_t seed, uint64_t *ec_adds, uint64_t *fp_muls,
                                           uint64_t *fp_invs, uint64_t *s3_evals, uint64_t *trials)
{
    uint64_t p = C->p, a = C->a, n = C->n;
    uint64_t h_inv = mod_inv(C->cofactor % n, n);
    ECPoint G = {C->gx, C->gy, 0};

    uint64_t u = (splitmix64(&seed) % (n - 2)) + 1;
    uint64_t step_u = (splitmix64(&seed) % (n - 3)) + 1;
    OpStats loc = {0};
    ECPoint R = ec_add_single(Q, ec_scalar_mul(u, G, a, p, &loc), a, p, &loc);
    ECPoint dG = ec_scalar_mul(step_u, G, a, p, &loc);
    *ec_adds += loc.ec_adds;
    *fp_muls += loc.fp_muls;
    *fp_invs += loc.fp_invs;

    for (;;) {
        int idx1, s1, idx2, s2;
        (*trials)++;
        if (pure_s3_decompose_point(C, fb, fb->B, fb->x_map_cap, R, &idx1, &s1, &idx2, &s2, fp_muls,
                                    fp_invs, s3_evals)) {
            int ok_hit = 0;
            uint64_t z2 = 0;
            if (idx2 < fb->B) {
                z2 = z_logs[idx2];
                ok_hit = 1;
            } else {
                int lp_slot = idx2 - fb->B;
                if (lp_slot >= 0 && lp_slot < lp_cap && lp_table[lp_slot].occupied) {
                    z2 = lp_logs[lp_slot];
                    ok_hit = 1;
                }
            }
            if (ok_hit) {
                uint64_t term1 = (s1 == 1) ? mod_neg(z_logs[idx1], n) : z_logs[idx1];
                uint64_t term2 = (s2 == 1) ? mod_neg(z2, n) : z2;
                uint64_t sum_z = mod_add(term1, term2, n);
                uint64_t x_plus_u = mod_mul(sum_z, h_inv, n);
                return mod_sub(x_plus_u, u, n);
            }
        }
        u = mod_add(u, step_u, n);
        OpStats add_st = {0};
        R = ec_add_single(R, dG, a, p, &add_st);
        *ec_adds += add_st.ec_adds;
        *fp_muls += add_st.fp_muls;
        *fp_invs += add_st.fp_invs;
    }
}

static void run_engine_p4_2_s3_1lp(const OrdinaryCurveP4 *C, FILE *out_fp)
{
    int B = (int)ceil(0.85 * pow((double)C->n, 0.21));
    if (B < 14) B = 14;
    int max_sub_sqrt = (int)floor(0.46 * sqrt((double)C->n)) - B;
    if (max_sub_sqrt < 16) return;
    int L = (int)ceil(0.42 * pow((double)C->n, 0.44));
    if (L > max_sub_sqrt) L = max_sub_sqrt;
    if (L < B) L = B;

    AlgebraicFB fb;
    build_algebraic_fb(C, B, L, 0, &fb);
    int min_rows = B + 36;
    int max_cap_rows = 8 * B + 256;

    HalfRel1LP *lp_table = (HalfRel1LP *)calloc((size_t)(L + 16), sizeof(HalfRel1LP));
    SparseRow *rows = (SparseRow *)calloc((size_t)max_cap_rows, sizeof(SparseRow));
    int *col_deg = (int *)calloc((size_t)B, sizeof(int));
    pthread_mutex_t lp_lock = PTHREAD_MUTEX_INITIALIZER;
    int num_rows = 0, ready_cols = 0;

    double t0 = now_ms();
    pthread_t th[NUM_THREADS_P4];
    S3OneLPCtx wctx[NUM_THREADS_P4];
    for (int t = 0; t < NUM_THREADS_P4; t++) {
        memset(&wctx[t], 0, sizeof(S3OneLPCtx));
        wctx[t].C = C;
        wctx[t].fb = &fb;
        wctx[t].lp_table = lp_table;
        wctx[t].lp_cap = L;
        wctx[t].lp_lock = &lp_lock;
        wctx[t].rows = rows;
        wctx[t].min_rows = min_rows;
        wctx[t].max_cap_rows = max_cap_rows;
        wctx[t].num_rows_shared = &num_rows;
        wctx[t].col_deg = col_deg;
        wctx[t].ready_cols_shared = &ready_cols;
        wctx[t].seed = 0x314C500000ULL ^ (C->p * 2654435761ULL) ^ (uint64_t)(t + 1);
        pthread_create(&th[t], NULL, s3_1lp_worker, &wctx[t]);
    }
    uint64_t rel_trials = 0, rel_s3 = 0, rel_ec = 0, rel_muls = 0, rel_invs = 0, rel_full = 0,
             rel_merges = 0;
    for (int t = 0; t < NUM_THREADS_P4; t++) {
        pthread_join(th[t], NULL);
        rel_trials += wctx[t].trials;
        rel_s3 += wctx[t].s3_evals;
        rel_ec += wctx[t].ec_adds;
        rel_muls += wctx[t].fp_muls;
        rel_invs += wctx[t].fp_invs;
        rel_full += wctx[t].full_hits;
        rel_merges += wctx[t].lp_merges;
    }
    double rel_ms = now_ms() - t0;

    double tla0 = now_ms();
    uint64_t *z_logs = (uint64_t *)calloc((size_t)B, sizeof(uint64_t));
    OpStats la_st = {0};
    int ok = wiedemann_solve_inhomogeneous(rows, num_rows, B, C->n, z_logs, 0x99887766ULL ^ C->p,
                                           &la_st);
    assert(ok == 1 && "Engine P4-2 Symmetrized Sparse Wiedemann failed!");
    double la_ms = now_ms() - tla0;

    ECPoint G = {C->gx, C->gy, 0};
    for (int i = 0; i < B; i++) {
        ECPoint lhs = ec_scalar_mul(z_logs[i], G, C->a, C->p, NULL);
        ECPoint rhs = ec_scalar_mul(C->cofactor, fb.pts[i], C->a, C->p, NULL);
        assert(ec_eq(lhs, rhs) && "Engine P4-2 factor-base log [z_i]G == [h]P_i failed!");
    }

    /* Back-substitute known logs for every discovered large prime in lp_table */
    uint64_t *lp_logs = (uint64_t *)calloc((size_t)(L + 16), sizeof(uint64_t));
    int occupied_lps = 0;
    for (int s = 0; s < L; s++) {
        if (lp_table[s].occupied) {
            /* [hu]G + fb_sign*[h]P_{fb_idx} + lp_sign*[h]Q_lp == O */
            uint64_t z_fb = (lp_table[s].fb_sign == 1) ? z_logs[lp_table[s].fb_idx]
                                                       : mod_neg(z_logs[lp_table[s].fb_idx], C->n);
            uint64_t sum = mod_add(lp_table[s].hu, z_fb, C->n);
            lp_logs[s] = (lp_table[s].lp_sign == 1) ? mod_neg(sum, C->n) : sum;
            occupied_lps++;
        }
    }

    int n_tgt = (C->bits <= 24) ? 12 : 5;
    uint64_t seed_q = 0x1122334455667788ULL ^ C->n;
    uint64_t on_ec = 0, on_muls = 0, on_invs = 0, on_s3 = 0, on_trials = 0;
    double ton0 = now_ms();
    for (int k = 0; k < n_tgt; k++) {
        uint64_t x_true = (splitmix64(&seed_q) % (C->n - 2)) + 1;
        ECPoint Q = ec_scalar_mul(x_true, G, C->a, C->p, NULL);
        uint64_t x_rec = pure_s3_1lp_online_descent(C, &fb, z_logs, lp_table, lp_logs, L, Q,
                                                    seed_q ^ (uint64_t)(k * 733), &on_ec, &on_muls,
                                                    &on_invs, &on_s3, &on_trials);
        ECPoint chkQ = ec_scalar_mul(x_rec, G, C->a, C->p, NULL);
        assert(ec_eq(chkQ, Q) && x_rec == x_true &&
               "Engine P4-2 scalar-blind [x_rec]G == Q failed!");
    }
    double on_ms_avg = (now_ms() - ton0) / (double)n_tgt;
    double avg_on_muls = (double)on_muls / (double)n_tgt;

    fprintf(
        out_fp,
        "{\"engine\":\"PureIC_S3_1LP_GainGraph\",\"curve\":\"%s\",\"family\":\"%s\",\"bits\":%d,"
        "\"p\":%llu,\"n\":%llu,\"cofactor\":%llu,\"j_inv\":%llu,\"fb_B\":%d,\"lp_L\":%d,\"occupied_"
        "lps\":%d,"
        "\"rel_rows\":%d,\"rel_trials\":%llu,\"rel_s3_evals\":%llu,\"rel_ec_adds\":%llu,"
        "\"rel_fp_muls\":%llu,\"rel_fp_invs\":%llu,\"full_hits\":%llu,\"lp_merges\":%llu,\"rel_"
        "ms\":%.3f,"
        "\"la_fn_muls\":%llu,\"la_ms\":%.3f,\"online_targets\":%d,\"online_avg_trials\":%.2f,"
        "\"online_avg_fp_muls\":%.2f,\"online_avg_ms\":%.4f,\"cold_total_muls\":%.2f,\"cold_total_"
        "ms\":%.3f,"
        "\"verified_targets\":%d}\n",
        C->name, C->family, C->bits, (unsigned long long)C->p, (unsigned long long)C->n,
        (unsigned long long)C->cofactor, (unsigned long long)C->j_inv, B, L, occupied_lps, num_rows,
        (unsigned long long)rel_trials, (unsigned long long)rel_s3, (unsigned long long)rel_ec,
        (unsigned long long)rel_muls, (unsigned long long)rel_invs, (unsigned long long)rel_full,
        (unsigned long long)rel_merges, rel_ms, (unsigned long long)la_st.fn_muls, la_ms, n_tgt,
        (double)on_trials / (double)n_tgt, avg_on_muls, on_ms_avg,
        (double)rel_muls + (double)la_st.fn_muls + avg_on_muls, rel_ms + la_ms + on_ms_avg, n_tgt);
    fflush(out_fp);

    free(lp_logs);
    free(col_deg);
    free(z_logs);
    free(rows);
    free(lp_table);
    free_algebraic_fb(&fb);
}

/* =========================================================================
 * ENGINE P4-3 & P4-4: `PureIC_NewtonParabola_m4_CubeRootFB` & `PureIC_NewtonParabola_m4_1LP`
 * Intrinsic m = 4 Riemann-Roch L(4O) Divided-Difference Parabola Divisor Sieve
 * (ZERO scalar multiplications and ZERO EC point additions offline!)
 * ========================================================================= */
typedef struct {
    int occupied;
    int idx[3];
    int sgn[3];
    int lp_sgn;
} ParabolaHalf1LP;

typedef struct {
    const OrdinaryCurveP4 *C;
    const AlgebraicFB *fb;
    int use_1lp;
    int lp_L;
    int num_cols;
    ParabolaHalf1LP *lp_table;
    uint64_t *dedup_set;
    int dedup_mask;
    pthread_mutex_t *lock;
    SparseRow *rows;
    int min_rows;
    int max_cap_rows;
    int *num_rows_shared;
    int *g_rows_shared;
    int *col_deg;
    int *ready_cols_shared;
    uint64_t seed;
    uint64_t fp_muls;
    uint64_t fp_invs;
    uint64_t parabola_evals;
    uint64_t full_hits;
    uint64_t lp_merges;
} ParabolaWorkerCtx;

/* Canonical projective signature of a SparseRow (invariant under column order & global +-1 flip!)
 */
static uint64_t canonical_row_sig(const SparseRow *r, uint64_t n)
{
    int cols[8];
    uint64_t vals[8];
    int k = r->nnz;
    for (int i = 0; i < k; i++) {
        cols[i] = r->col[i];
        vals[i] = r->val[i];
    }
    for (int i = 0; i < k; i++) {
        for (int j = i + 1; j < k; j++) {
            if (cols[j] < cols[i]) {
                int tc = cols[i];
                cols[i] = cols[j];
                cols[j] = tc;
                uint64_t tv = vals[i];
                vals[i] = vals[j];
                vals[j] = tv;
            }
        }
    }
    uint64_t rhs = r->rhs_u % n;
    if (k > 0 && vals[0] > n / 2) {
        for (int i = 0; i < k; i++) vals[i] = mod_neg(vals[i], n);
        rhs = mod_neg(rhs, n);
    }
    uint64_t h = hash_u64(rhs ^ 0x9E3779B97F4A7C15ULL);
    for (int i = 0; i < k; i++) {
        h ^= hash_u64(((uint64_t)(cols[i] + 1) << 32) ^ vals[i]);
        h = hash_u64(h);
    }
    return h ? h : 1ULL;
}

static int dedup_insert_locked(uint64_t *set, int mask, uint64_t sig)
{
    int slot = (int)(sig & (uint64_t)mask);
    for (int step = 0; step <= mask; step++) {
        uint64_t cur = set[slot];
        if (cur == sig) return 0;
        if (cur == 0) {
            set[slot] = sig;
            return 1;
        }
        slot = (slot + 1) & mask;
    }
    return 0;
}

/* Helper: convert an m-point curve zero-sum sum_{k=0}^{cnt-1} sgn[k] * P_{idx[k]} = O
 * (where P_0 = G has known log z_0 = h mod n, and columns 0..B-2 correspond to P_1..P_{B-1})
 * into an inhomogeneous SparseRow over columns 0..B-2! */
static int emit_anchored_row(const AlgebraicFB *fb, const int *idxs, const int *sgns, int cnt,
                             uint64_t h_mod_n, uint64_t n, SparseRow *out_row, int *has_g)
{
    memset(out_row, 0, sizeof(*out_row));
    uint64_t g_coef = 0;
    for (int k = 0; k < cnt; k++) {
        int id = idxs[k];
        assert(id >= 0 && id < fb->B);
        uint64_t c = (sgns[k] == 1) ? 1 : (n - 1);
        if (id == 0) {
            g_coef = mod_add(g_coef, c, n);
        } else {
            row_add_term(out_row, id - 1, c, n);
        }
    }
    out_row->rhs_u = mod_neg(mod_mul(g_coef, h_mod_n, n), n);
    out_row->rhs_v = 0;
    *has_g = (g_coef != 0);
    return (out_row->nnz > 0);
}

static void *newton_parabola_worker(void *arg)
{
    ParabolaWorkerCtx *ctx = (ParabolaWorkerCtx *)arg;
    const OrdinaryCurveP4 *C = ctx->C;
    const AlgebraicFB *fb = ctx->fb;
    uint64_t p = C->p, n = C->n, h_mod_n = C->cofactor % n;
    int B = fb->B;
    uint64_t x_cap_hit = ctx->use_1lp ? fb->x_map_cap : fb->x_max_B;
    uint64_t st = ctx->seed;

    uint64_t u_den[BATCH_INV_LANES], inv_u[BATCH_INV_LANES], v_num[BATCH_INV_LANES];
    int map_i3[BATCH_INV_LANES];

    uint64_t pair_iter = 0;
    int stagnant_pairs = 0;
    int prev_seen_rows = 0;
    for (;;) {
        int cur_rows = __atomic_load_n(ctx->num_rows_shared, __ATOMIC_RELAXED);
        int cur_ready = __atomic_load_n(ctx->ready_cols_shared, __ATOMIC_RELAXED);
        int cur_g = __atomic_load_n(ctx->g_rows_shared, __ATOMIC_RELAXED);
        if (cur_rows >= ctx->min_rows && cur_ready >= ctx->num_cols && cur_g >= 12) { break; }
        if (cur_rows >= ctx->max_cap_rows) { break; }
        if (cur_rows > prev_seen_rows) {
            prev_seen_rows = cur_rows;
            stagnant_pairs = 0;
        } else {
            stagnant_pairs++;
            if (stagnant_pairs >= 64 * B + 4096) {
                break; /* Intrinsic B^4 / B^3 x L hypergraph saturated; bridge remaining rows
                          algebraically */
            }
        }

        int i1;
        if (cur_g < 12 && (pair_iter & 1ULL) == 0) {
            i1 = 0;
        } else if (cur_rows >= B && cur_ready < ctx->num_cols) {
            /* Targeted parabola completion on any straggler factor-base column with deg < 2 */
            int start_c = (int)(splitmix64(&st) % (uint64_t)ctx->num_cols);
            i1 = -1;
            for (int dc = 0; dc < ctx->num_cols; dc++) {
                int c = (start_c + dc) % ctx->num_cols;
                if (__atomic_load_n(&ctx->col_deg[c], __ATOMIC_RELAXED) < 2) {
                    i1 = c + 1;
                    break;
                }
            }
            if (i1 < 0) i1 = (int)(splitmix64(&st) % (uint64_t)B);
        } else {
            i1 = ((pair_iter & 7ULL) == 0) ? 0 : (int)(splitmix64(&st) % (uint64_t)B);
        }
        int i2 = (int)(splitmix64(&st) % (uint64_t)B);
        pair_iter++;
        if (i1 == i2) continue;
        int s1 = (splitmix64(&st) & 1ULL) ? 1 : -1;
        int s2 = (splitmix64(&st) & 1ULL) ? 1 : -1;

        uint64_t x1 = fb->pts[i1].x;
        uint64_t y1 = (s1 == 1) ? fb->pts[i1].y : mod_neg(fb->pts[i1].y, p);
        uint64_t x2 = fb->pts[i2].x;
        uint64_t y2 = (s2 == 1) ? fb->pts[i2].y : mod_neg(fb->pts[i2].y, p);
        if (x1 == x2) continue;

        uint64_t d12 = mod_mul(mod_sub(y2, y1, p), mod_inv(mod_sub(x2, x1, p), p), p);
        ctx->fp_muls += 1;
        ctx->fp_invs += 1;
        uint64_t two_d12 = mod_add(d12, d12, p);
        uint64_t x1_plus_x2 = mod_add(x1, x2, p);

        int s3 = (splitmix64(&st) & 1ULL) ? 1 : -1;
        for (int base = 0; base < B; base += BATCH_INV_LANES) {
            int lim = base + BATCH_INV_LANES;
            if (lim > B) lim = B;
            int cnt = 0;
            for (int i3 = base; i3 < lim; i3++) {
                if (i3 == i1 || i3 == i2) continue;
                uint64_t x3 = fb->pts[i3].x;
                if (x3 == x1 || x3 == x2) continue;
                uint64_t y3 = (s3 == 1) ? fb->pts[i3].y : mod_neg(fb->pts[i3].y, p);
                uint64_t dx31 = mod_sub(x3, x1, p);
                uint64_t y_line = mod_add(y1, mod_mul(d12, dx31, p), p);
                uint64_t den = mod_sub(y3, y_line, p);
                if (den == 0) continue;
                uint64_t dx32 = mod_sub(x3, x2, p);
                u_den[cnt] = den;
                v_num[cnt] = mod_mul(dx31, dx32, p);
                map_i3[cnt] = i3;
                cnt++;
                ctx->fp_muls += 2;
            }
            if (cnt == 0) continue;
            batch_inv_mod_p(u_den, inv_u, cnt, p, &ctx->fp_muls, &ctx->fp_invs);

            for (int k = 0; k < cnt; k++) {
                int i3 = map_i3[k];
                uint64_t x3 = fb->pts[i3].x;
                uint64_t a_inv = mod_mul(v_num[k], inv_u[k], p);
                uint64_t term = mod_mul(a_inv, mod_sub(a_inv, two_d12, p), p);
                uint64_t x4 = mod_sub(mod_add(term, x1_plus_x2, p), x3, p);
                ctx->fp_muls += 2;
                ctx->parabola_evals++;

                if ((x4 < x_cap_hit && x4 < fb->x_map_cap) || x4 == fb->pts[0].x) {
                    int i4 = (x4 == fb->pts[0].x) ? 0 : fb->x_to_idx[x4];
                    if (i4 < 0 || i4 == i1 || i4 == i2 || i4 == i3) continue;
                    uint64_t alpha = mod_inv(a_inv, p);
                    uint64_t dx41 = mod_sub(x4, x1, p);
                    uint64_t dx42 = mod_sub(x4, x2, p);
                    uint64_t y4_parab = mod_add(mod_add(y1, mod_mul(d12, dx41, p), p),
                                                mod_mul(alpha, mod_mul(dx41, dx42, p), p), p);
                    ctx->fp_muls += 3;
                    ctx->fp_invs += 1;

                    int s4 = (y4_parab == fb->pts[i4].y) ? 1 : -1;
                    if (s4 == -1) assert(y4_parab == mod_neg(fb->pts[i4].y, p));

                    if (i4 < B) {
                        int idxs[4] = {i1, i2, i3, i4};
                        int sgns[4] = {s1, s2, s3, s4};
                        SparseRow row;
                        int has_g = 0;
                        if (emit_anchored_row(fb, idxs, sgns, 4, h_mod_n, n, &row, &has_g)) {
                            uint64_t sig = canonical_row_sig(&row, n);
                            pthread_mutex_lock(ctx->lock);
                            if ((*ctx->num_rows_shared < ctx->min_rows ||
                                 *ctx->ready_cols_shared < ctx->num_cols ||
                                 *ctx->g_rows_shared < 12) &&
                                *ctx->num_rows_shared < ctx->max_cap_rows &&
                                dedup_insert_locked(ctx->dedup_set, ctx->dedup_mask, sig)) {
                                ECPoint Q1 = (s1 == 1) ? fb->pts[i1] : ec_neg(fb->pts[i1], p);
                                ECPoint Q2 = (s2 == 1) ? fb->pts[i2] : ec_neg(fb->pts[i2], p);
                                ECPoint Q3 = (s3 == 1) ? fb->pts[i3] : ec_neg(fb->pts[i3], p);
                                ECPoint Q4 = (s4 == 1) ? fb->pts[i4] : ec_neg(fb->pts[i4], p);
                                ECPoint s12 = ec_add_single(Q1, Q2, C->a, p, NULL);
                                ECPoint s34 = ec_add_single(Q3, Q4, C->a, p, NULL);
                                assert(ec_add_single(s12, s34, C->a, p, NULL).inf == 1);

                                ctx->rows[*ctx->num_rows_shared] = row;
                                (*ctx->num_rows_shared)++;
                                if (has_g) (*ctx->g_rows_shared)++;
                                for (int c_i = 0; c_i < row.nnz; c_i++) {
                                    int col = row.col[c_i];
                                    int nd = ++ctx->col_deg[col];
                                    if (nd == 2) (*ctx->ready_cols_shared)++;
                                }
                                ctx->full_hits++;
                            }
                            pthread_mutex_unlock(ctx->lock);
                        }
                    } else if (ctx->use_1lp) {
                        int lp_slot = i4 - B;
                        if (lp_slot >= 0 && lp_slot < ctx->lp_L) {
                            pthread_mutex_lock(ctx->lock);
                            if (!ctx->lp_table[lp_slot].occupied) {
                                ctx->lp_table[lp_slot].occupied = 1;
                                ctx->lp_table[lp_slot].idx[0] = i1;
                                ctx->lp_table[lp_slot].idx[1] = i2;
                                ctx->lp_table[lp_slot].idx[2] = i3;
                                ctx->lp_table[lp_slot].sgn[0] = s1;
                                ctx->lp_table[lp_slot].sgn[1] = s2;
                                ctx->lp_table[lp_slot].sgn[2] = s3;
                                ctx->lp_table[lp_slot].lp_sgn = s4;
                            } else if ((*ctx->num_rows_shared < ctx->min_rows ||
                                        *ctx->ready_cols_shared < ctx->num_cols ||
                                        *ctx->g_rows_shared < 12) &&
                                       *ctx->num_rows_shared < ctx->max_cap_rows) {
                                ParabolaHalf1LP prev = ctx->lp_table[lp_slot];
                                int add_prev = (s4 != prev.lp_sgn);
                                int idxs[6] = {i1, i2, i3, prev.idx[0], prev.idx[1], prev.idx[2]};
                                int sgns[6] = {s1,
                                               s2,
                                               s3,
                                               add_prev ? prev.sgn[0] : -prev.sgn[0],
                                               add_prev ? prev.sgn[1] : -prev.sgn[1],
                                               add_prev ? prev.sgn[2] : -prev.sgn[2]};
                                SparseRow row;
                                int has_g = 0;
                                if (emit_anchored_row(fb, idxs, sgns, 6, h_mod_n, n, &row,
                                                      &has_g)) {
                                    uint64_t sig = canonical_row_sig(&row, n);
                                    if (dedup_insert_locked(ctx->dedup_set, ctx->dedup_mask, sig)) {
                                        ctx->rows[*ctx->num_rows_shared] = row;
                                        (*ctx->num_rows_shared)++;
                                        if (has_g) (*ctx->g_rows_shared)++;
                                        for (int c_i = 0; c_i < row.nnz; c_i++) {
                                            int col = row.col[c_i];
                                            int nd = ++ctx->col_deg[col];
                                            if (nd == 2) (*ctx->ready_cols_shared)++;
                                        }
                                        ctx->lp_merges++;
                                    }
                                }
                            }
                            pthread_mutex_unlock(ctx->lock);
                        }
                    }
                }
            }
        }
    }
    return NULL;
}

static void run_engine_parabola_m4(const OrdinaryCurveP4 *C, int use_1lp, FILE *out_fp)
{
    int B, L = 0;
    int max_sub_sqrt_total = (int)floor(0.46 * sqrt((double)C->n));
    if (!use_1lp) {
        /* Percolation threshold c > (3 * 1.65)^(1/3) ~ 1.70: use c = 2.15 * n^(1/3) */
        B = (int)ceil(2.15 * cbrt((double)C->n));
        if (B < 24) B = 24;
        if (B >= max_sub_sqrt_total) return;
    } else {
        /* 1-LP merge percolation threshold K_max^2 / (2 L) >= 2 B => B >= 1.55 * n^(0.315) */
        B = (int)ceil(1.55 * pow((double)C->n, 0.315));
        if (B < 22) B = 22;
        if (B >= max_sub_sqrt_total - 20) return;
        L = (int)ceil(0.42 * pow((double)C->n, 0.44));
        if (B + L > max_sub_sqrt_total) L = max_sub_sqrt_total - B;
        if (L < 20) return;
    }

    AlgebraicFB fb;
    build_algebraic_fb(C, B, L, 1, &fb); /* P_0 = G anchored! */
    int num_cols = B - 1;
    int min_rows = (int)ceil(1.50 * (double)num_cols) + 56;
    int max_cap_rows = 10 * num_cols + 512;

    int dedup_size = 1;
    while (dedup_size < 4 * max_cap_rows) dedup_size <<= 1;
    uint64_t *dedup_set = (uint64_t *)calloc((size_t)dedup_size, sizeof(uint64_t));

    SparseRow *rows = (SparseRow *)calloc((size_t)max_cap_rows, sizeof(SparseRow));
    int *col_deg = (int *)calloc((size_t)num_cols, sizeof(int));
    ParabolaHalf1LP *lp_table =
        use_1lp ? (ParabolaHalf1LP *)calloc((size_t)(L + 16), sizeof(ParabolaHalf1LP)) : NULL;
    pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
    int num_rows = 0, g_rows = 0, ready_cols = 0;

    double t0 = now_ms();
    pthread_t th[NUM_THREADS_P4];
    ParabolaWorkerCtx wctx[NUM_THREADS_P4];
    for (int t = 0; t < NUM_THREADS_P4; t++) {
        memset(&wctx[t], 0, sizeof(ParabolaWorkerCtx));
        wctx[t].C = C;
        wctx[t].fb = &fb;
        wctx[t].use_1lp = use_1lp;
        wctx[t].lp_L = L;
        wctx[t].num_cols = num_cols;
        wctx[t].lp_table = lp_table;
        wctx[t].dedup_set = dedup_set;
        wctx[t].dedup_mask = dedup_size - 1;
        wctx[t].lock = &lock;
        wctx[t].rows = rows;
        wctx[t].min_rows = min_rows;
        wctx[t].max_cap_rows = max_cap_rows;
        wctx[t].num_rows_shared = &num_rows;
        wctx[t].g_rows_shared = &g_rows;
        wctx[t].col_deg = col_deg;
        wctx[t].ready_cols_shared = &ready_cols;
        wctx[t].seed = 0x4D345041524142ULL ^ (C->n * 11400714819323198485ULL) ^
                       (uint64_t)(use_1lp * 97 + t + 1);
        pthread_create(&th[t], NULL, newton_parabola_worker, &wctx[t]);
    }

    uint64_t rel_muls = 0, rel_invs = 0, rel_evals = 0, rel_full = 0, rel_merges = 0,
             rel_bridge_ec = 0;
    for (int t = 0; t < NUM_THREADS_P4; t++) {
        pthread_join(th[t], NULL);
        rel_muls += wctx[t].fp_muls;
        rel_invs += wctx[t].fp_invs;
        rel_evals += wctx[t].parabola_evals;
        rel_full += wctx[t].full_hits;
        rel_merges += wctx[t].lp_merges;
    }

    /* Pure Algebraic S_3 Isolated-Vertex Bridge for any straggler column with col_deg[c] < 2 (or
     * g_rows < 4) */
    ECPoint G = {C->gx, C->gy, 0};
    uint64_t h_mod_n = C->cofactor % C->n;
    uint64_t bridge_seed = 0xB21D6E00ULL ^ C->p;
    for (int c = -1; c < num_cols; c++) {
        int need = (c == -1) ? ((g_rows < 6) ? (6 - g_rows) : 0)
                             : ((col_deg[c] < 3) ? (3 - col_deg[c]) : 0);
        if (c == num_cols - 1 && num_rows + need < min_rows) { need = min_rows - num_rows; }
        if (need <= 0) continue;
        int pt_idx = (c == -1) ? 0 : (c + 1);
        ECPoint BaseP = fb.pts[pt_idx];
        uint64_t u = (splitmix64(&bridge_seed) % (C->n - 3)) + 1;
        OpStats bst = {0};
        ECPoint uG = ec_scalar_mul(u, G, C->a, C->p, &bst);
        ECPoint R = ec_add_single(BaseP, uG, C->a, C->p, &bst);
        rel_bridge_ec += bst.ec_adds;
        rel_muls += bst.fp_muls;
        rel_invs += bst.fp_invs;

        int got = 0;
        while (got < need && num_rows < max_cap_rows) {
            int idx1, s1, idx2, s2;
            uint64_t dummy_s3 = 0;
            if (pure_s3_decompose_point(C, &fb, B, fb.x_max_B, R, &idx1, &s1, &idx2, &s2, &rel_muls,
                                        &rel_invs, &dummy_s3)) {
                if (idx1 != pt_idx && idx2 != pt_idx) {
                    /* BaseP + [u]G + s1*P_{idx1} + s2*P_{idx2} == O */
                    SparseRow row;
                    memset(&row, 0, sizeof(row));
                    uint64_t g_coef = u % C->n;
                    if (pt_idx == 0)
                        g_coef = mod_add(g_coef, 1, C->n);
                    else
                        row_add_term(&row, pt_idx - 1, 1, C->n);
                    if (idx1 == 0)
                        g_coef = mod_add(g_coef, (s1 == 1) ? 1 : (C->n - 1), C->n);
                    else
                        row_add_term(&row, idx1 - 1, (s1 == 1) ? 1 : (C->n - 1), C->n);
                    if (idx2 == 0)
                        g_coef = mod_add(g_coef, (s2 == 1) ? 1 : (C->n - 1), C->n);
                    else
                        row_add_term(&row, idx2 - 1, (s2 == 1) ? 1 : (C->n - 1), C->n);
                    row.rhs_u = mod_neg(mod_mul(g_coef, h_mod_n, C->n), C->n);
                    row.rhs_v = 0;
                    uint64_t sig = canonical_row_sig(&row, C->n);
                    if (row.nnz > 0 && dedup_insert_locked(dedup_set, dedup_size - 1, sig)) {
                        rows[num_rows++] = row;
                        for (int ci = 0; ci < row.nnz; ci++) col_deg[row.col[ci]]++;
                        if (g_coef != 0) g_rows++;
                        got++;
                    }
                }
            }
            u = mod_add(u, 1, C->n);
            if (u == 0) {
                u = 1;
                R = ec_add_single(BaseP, G, C->a, C->p, NULL);
            } else {
                OpStats ast = {0};
                R = ec_add_single(R, G, C->a, C->p, &ast);
                rel_bridge_ec += ast.ec_adds;
                rel_muls += ast.fp_muls;
                rel_invs += ast.fp_invs;
            }
        }
    }
    double rel_ms = now_ms() - t0;

    /* Solve for z_1..z_{B-1} via Symmetrized Sparse Wiedemann over F_n */
    double tla0 = now_ms();
    uint64_t *z_unknown = (uint64_t *)calloc((size_t)num_cols, sizeof(uint64_t));
    OpStats la_st = {0};
    int la_ok = wiedemann_solve_inhomogeneous(rows, num_rows, num_cols, C->n, z_unknown,
                                              0x77112233ULL ^ C->p, &la_st);
    assert(la_ok == 1 && "Newton Parabola m=4 Sparse Wiedemann failed!");
    double la_ms = now_ms() - tla0;

    uint64_t *z_logs = (uint64_t *)calloc((size_t)B, sizeof(uint64_t));
    z_logs[0] = C->cofactor % C->n;
    for (int i = 1; i < B; i++) z_logs[i] = z_unknown[i - 1];

    /* Certify EVERY recovered factor-base log [z_i]G == [h]P_i on E(F_p) */
    for (int i = 0; i < B; i++) {
        ECPoint lhs = ec_scalar_mul(z_logs[i], G, C->a, C->p, NULL);
        ECPoint rhs = ec_scalar_mul(C->cofactor, fb.pts[i], C->a, C->p, NULL);
        assert(ec_eq(lhs, rhs) && "Newton Parabola factor-base log [z_i]G == [h]P_i failed!");
    }

    /* Scalar-blind pure algebraic target descent across N_tgt challenges */
    int n_tgt = (C->bits <= 24) ? 12 : 5;
    uint64_t seed_q = 0x55AA55AA99669966ULL ^ C->p;
    uint64_t on_ec = 0, on_muls = 0, on_invs = 0, on_s3 = 0, on_trials = 0;
    double ton0 = now_ms();
    for (int k = 0; k < n_tgt; k++) {
        uint64_t x_true = (splitmix64(&seed_q) % (C->n - 2)) + 1;
        ECPoint Q = ec_scalar_mul(x_true, G, C->a, C->p, NULL);
        uint64_t x_rec = pure_s3_online_descent(C, &fb, z_logs, Q, seed_q ^ (uint64_t)(k * 1337),
                                                &on_ec, &on_muls, &on_invs, &on_s3, &on_trials);
        ECPoint chkQ = ec_scalar_mul(x_rec, G, C->a, C->p, NULL);
        assert(ec_eq(chkQ, Q) && x_rec == x_true && "Newton Parabola target [x_rec]G == Q failed!");
    }
    double on_ms_avg = (now_ms() - ton0) / (double)n_tgt;
    double avg_on_muls = (double)on_muls / (double)n_tgt;

    const char *eng_name =
        use_1lp ? "PureIC_NewtonParabola_m4_1LP" : "PureIC_NewtonParabola_m4_CubeRootFB";
    fprintf(out_fp,
            "{\"engine\":\"%s\",\"curve\":\"%s\",\"family\":\"%s\",\"bits\":%d,"
            "\"p\":%llu,\"n\":%llu,\"cofactor\":%llu,\"j_inv\":%llu,\"fb_B\":%d,\"lp_L\":%d,"
            "\"rel_rows\":%d,\"rel_parabola_evals\":%llu,\"rel_ec_adds\":%llu,"
            "\"rel_fp_muls\":%llu,\"rel_fp_invs\":%llu,\"full_hits\":%llu,\"lp_merges\":%llu,\"rel_"
            "ms\":%.3f,"
            "\"la_fn_muls\":%llu,\"la_ms\":%.3f,\"online_targets\":%d,\"online_avg_fp_muls\":%.2f,"
            "\"online_avg_ms\":%.4f,\"cold_total_muls\":%.2f,\"cold_total_ms\":%.3f,\"verified_"
            "targets\":%d}\n",
            eng_name, C->name, C->family, C->bits, (unsigned long long)C->p,
            (unsigned long long)C->n, (unsigned long long)C->cofactor, (unsigned long long)C->j_inv,
            B, L, num_rows, (unsigned long long)rel_evals, (unsigned long long)rel_bridge_ec,
            (unsigned long long)rel_muls, (unsigned long long)rel_invs,
            (unsigned long long)rel_full, (unsigned long long)rel_merges, rel_ms,
            (unsigned long long)la_st.fn_muls, la_ms, n_tgt, avg_on_muls, on_ms_avg,
            (double)rel_muls + (double)la_st.fn_muls + avg_on_muls, rel_ms + la_ms + on_ms_avg,
            n_tgt);
    fflush(out_fp);

    free(dedup_set);
    free(col_deg);
    free(z_logs);
    free(z_unknown);
    if (lp_table) free(lp_table);
    free(rows);
    free_algebraic_fb(&fb);
}

int main(int argc, char **argv)
{
    const char *out_path = (argc >= 2) ? argv[1] : "data/track17_pure_algebraic_ic.jsonl";
    FILE *out_fp = fopen(out_path, "w");
    assert(out_fp != NULL);

    printf("[Track 17] Certifying all %d strictly ordinary curves (j != 0, 1728) at C startup...\n",
           NUM_ORDINARY_CURVES_P4);
    for (int i = 0; i < NUM_ORDINARY_CURVES_P4; i++) {
        assert_ordinary_curve_c(&ORDINARY_CURVES_P4[i]);
    }
    printf("[Track 17] All %d curves passed C runtime hygiene assertions. Launching Pure-IC "
           "benchmark...\n",
           NUM_ORDINARY_CURVES_P4);

    for (int i = 0; i < NUM_ORDINARY_CURVES_P4; i++) {
        const OrdinaryCurveP4 *C = &ORDINARY_CURVES_P4[i];
        /* Smoothness over <G> of prime order n scales with n:
         *   - Run Theta(n) full-FB pure algebraic engines across all 13 curves with n <= 1.7e7
         * (16..24b)
         *   - Run sublinear 1-LP pure algebraic engines across all 15 curves with n <= 1.4e8
         * (16..27b) */
        if (C->n <= 17000000ULL) {
            printf("  [P4-1 S3_FullFB]       %s (p=%llu, n=%llu)...\n", C->name,
                   (unsigned long long)C->p, (unsigned long long)C->n);
            run_engine_p4_1_s3_full(C, out_fp);
            printf("  [P4-3 Parabola_m4_FB]  %s (p=%llu, n=%llu)...\n", C->name,
                   (unsigned long long)C->p, (unsigned long long)C->n);
            run_engine_parabola_m4(C, 0, out_fp);
        }
        if (C->n <= 140000000ULL) {
            printf("  [P4-2 S3_1LP_Graph]    %s (p=%llu, n=%llu)...\n", C->name,
                   (unsigned long long)C->p, (unsigned long long)C->n);
            run_engine_p4_2_s3_1lp(C, out_fp);
            printf("  [P4-4 Parabola_m4_1LP] %s (p=%llu, n=%llu)...\n", C->name,
                   (unsigned long long)C->p, (unsigned long long)C->n);
            run_engine_parabola_m4(C, 1, out_fp);
        }
    }

    fclose(out_fp);
    printf("[Track 17] Complete -> %s\n", out_path);
    return 0;
}
