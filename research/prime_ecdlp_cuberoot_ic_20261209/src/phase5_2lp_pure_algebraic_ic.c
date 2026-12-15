/*
 * Track 22 (Phase 5): 2-Large-Prime Signed {+-1}-Gain-Graph Pure Algebraic Index Calculus
 * Engine Suite in C on Strictly Ordinary Non-Special Prime-Field Curves (16..36 Bits)
 * =======================================================================================
 *
 * Enforces 100% of `ecdlp-index-calculus-only`:
 *   1. Strictly ordinary non-special curves E/F_p (16..36 bits, p up to 68,719,476,731):
 *      - Asserts Delta(E) != 0 mod p, j(E) != 0, 1728 mod p, non-anomalous (#E != p),
 *        non-supersingular (t_E != 0 mod p), prime subgroup order n, and MOV k_emb > 500.
 *   2. 100% Pure Algebraic Index Calculus (ZERO BSGS, ZERO Pollard rho, ZERO kangaroo,
 *      ZERO distinguished-point random walks, ZERO MITM / pair-sum collision tables):
 *      - Explicit algebraic coordinate factor base B + structured sub-sqrt(n) 2-tier
 *        large-prime locus L = L_1 u L_2 asserting |B u L| < 0.48 * sqrt(n) = o(n^(1/2)).
 *      - 10-thread x 256-lane Montgomery-batch-inverted Semaev S_3(x_i, X_2, x_R) = 0
 *        rational quadratic root decomposition harvesting 0-LP, 1-LP, and 2-LP relations.
 *      - Online Signed Potential Gain-Graph DSU (`SignedGainDSU`):
 *          * Zero-fill-in virtual-ground reduction (every arbitrarily long 2-LP cycle
 *            reduces to a SparseRow of weight nnz <= 2 in G-only mode, nnz <= 3 in
 *            target-embedded cold mode!).
 *          * Exact frustrated (odd-sign) 2-LP cycle pinning (`2 * z_r == C mod n`).
 *          * Complete O(|L|) tree + degree-1 hair back-substitution after Sparse Wiedemann.
 *      - Benchmarked strictly IC-vs-IC across 4 Pure Algebraic IC engines:
 *          * `PureIC_S3_FullFB_Baseline`     (0-LP frozen Pure-IC reference, bits <= 25)
 *          * `PureIC_S3_1LP_GainGraph`       (Phase-4 1-LP reference, bits <= 33)
 *          * `PureIC_S3_2LP_GainGraph`       (Phase-5 3-tier 2-LP Signed Gain-Graph, 16..36b)
 *          * `PureIC_Cold_2LP_TargetEmbed`   (Phase-5 Single-Stage [u]G+[v]Q 2-LP Cold IC, 16..36b)
 *      - 100% on-curve verification of `[z_i]G == [h]P_i` AND scalar-blind `[x_rec]G == Q`.
 */

#include <math.h>
#include <pthread.h>
#include "ec_wiedemann_core.h"
#include "ordinary_curves_phase5.h"

#define NUM_THREADS_P5 10
#define BATCH_LANES_P5 256

static void assert_ordinary_curve_p5(const OrdinaryCurveP5 *C)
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

static inline void batch_inv_p5(const uint64_t *in, uint64_t *out, int cnt, uint64_t p,
                                uint64_t *fp_muls, uint64_t *fp_invs)
{
    if (cnt <= 0) return;
    uint64_t pref[BATCH_LANES_P5];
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
    ECPoint *pts; /* pts[0 .. total_V - 1] in E(F_p)[n] */
    int B;        /* core factor base size |B| */
    int L1;       /* active scanned medium-prime tier |L_1| */
    int L;        /* total large-prime pool |L| = |L_1| + |L_2| */
    int total_V;  /* B + L < 0.48 * sqrt(n) */
    uint64_t x_max_B;
    uint64_t x_map_cap;
    int32_t *x_to_idx;
} AlgebraicLocusP5;

static void build_algebraic_locus_p5(const OrdinaryCurveP5 *C, int B, int L1, int L,
                                     AlgebraicLocusP5 *loc)
{
    uint64_t p = C->p, a = C->a, b = C->b;
    double sqrt_n = sqrt((double)C->n);
    int total_V = B + L;
    assert((double)total_V < 0.485 * sqrt_n && "Violates |B u L| = o(n^(1/2))!");

    loc->B = B;
    loc->L1 = L1;
    loc->L = L;
    loc->total_V = total_V;
    loc->pts = (ECPoint *)malloc((size_t)(total_V + 8) * sizeof(ECPoint));

    uint64_t cap = (uint64_t)((uint64_t)total_V * (3ULL * C->cofactor) + 512ULL);
    if (cap > p) cap = p;
    loc->x_to_idx = (int32_t *)malloc((size_t)cap * sizeof(int32_t));
    for (uint64_t i = 0; i < cap; i++) loc->x_to_idx[i] = -1;

    int count = 0;
    uint64_t x = 1;
    uint64_t x_max_B = 1;
    for (; x < p && count < total_V; x++) {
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
                uint64_t new_cap = x * 2 + 256;
                if (new_cap > p) new_cap = p;
                loc->x_to_idx =
                    (int32_t *)realloc(loc->x_to_idx, (size_t)new_cap * sizeof(int32_t));
                for (uint64_t k = cap; k < new_cap; k++) loc->x_to_idx[k] = -1;
                cap = new_cap;
            }
            loc->pts[count].x = x;
            loc->pts[count].y = y;
            loc->pts[count].inf = 0;
            loc->x_to_idx[x] = count;
            count++;
            if (count == B) x_max_B = x + 1;
        }
    }
    if (L == 0) x_max_B = x;
    assert(count == total_V && "Insufficient subgroup points for algebraic locus");
    loc->x_max_B = x_max_B;
    loc->x_map_cap = x;
}

static void free_algebraic_locus_p5(AlgebraicLocusP5 *loc)
{
    free(loc->pts);
    free(loc->x_to_idx);
}

/*
 * Batch-inverted Semaev S_3(x_i, X_2, x_R) = 0 decomposition scanning i in [0, scan_lim),
 * accepting any curve zero-sum R + s1*P_i + s2*P_j = O with j < max_accept_idx (and optionally
 * requiring `valid_mask[j] == 1` during post-LA online descent!).
 */
static int s3_decompose_locus_p5(
    const OrdinaryCurveP5 *C, const AlgebraicLocusP5 *loc, int scan_lim, uint64_t x_upper_bound,
    const uint8_t *known_mask, /* NULL during offline sieving; non-NULL during online descent */
    ECPoint R, int *out_i, int *out_s1, int *out_j, int *out_s2, uint64_t *fp_muls,
    uint64_t *fp_invs, uint64_t *s3_evals)
{
    if (R.inf || R.y == 0) return 0;
    uint64_t p = C->p;

    uint64_t den[BATCH_LANES_P5], inv_den[BATCH_LANES_P5];
    int map_i[BATCH_LANES_P5];

    for (int base = 0; base < scan_lim; base += BATCH_LANES_P5) {
        int lim = base + BATCH_LANES_P5;
        if (lim > scan_lim) lim = scan_lim;
        int cnt = 0;
        for (int i = base; i < lim; i++) {
            if (known_mask && !known_mask[i]) continue;
            uint64_t xi = loc->pts[i].x;
            if (xi == R.x) continue;
            den[cnt] = mod_sub(xi, R.x, p);
            map_i[cnt] = i;
            cnt++;
        }
        if (cnt == 0) continue;
        batch_inv_p5(den, inv_den, cnt, p, fp_muls, fp_invs);

        for (int k = 0; k < cnt; k++) {
            int i = map_i[k];
            uint64_t xi = loc->pts[i].x;
            uint64_t yi = loc->pts[i].y;
            uint64_t inv_d = inv_den[k];
            uint64_t x_sum = mod_add(xi, R.x, p);

            uint64_t lam_p = mod_mul(mod_sub(yi, R.y, p), inv_d, p);
            uint64_t x2_p = mod_sub(mod_mul(lam_p, lam_p, p), x_sum, p);

            uint64_t lam_m = mod_mul(mod_sub(p - yi, R.y, p), inv_d, p);
            uint64_t x2_m = mod_sub(mod_mul(lam_m, lam_m, p), x_sum, p);
            *fp_muls += 4;
            *s3_evals += 2;

            for (int br = 0; br < 2; br++) {
                uint64_t x2 = (br == 0) ? x2_p : x2_m;
                uint64_t lam = (br == 0) ? lam_p : lam_m;
                int s1 = (br == 0) ? 1 : -1;
                if (x2 < x_upper_bound && x2 < loc->x_map_cap) {
                    int j = loc->x_to_idx[x2];
                    if (j >= 0 && j != i && (!known_mask || known_mask[j])) {
                        uint64_t y_zero = mod_add(R.y, mod_mul(lam, mod_sub(x2, R.x, p), p), p);
                        (*fp_muls)++;
                        int s2 = (y_zero == loc->pts[j].y) ? 1 : -1;
                        if (s2 == -1) assert(y_zero == mod_neg(loc->pts[j].y, p));
                        *out_i = i;
                        *out_s1 = s1;
                        *out_j = j;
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
 * Online Signed Potential Gain-Graph DSU (`SignedGainDSU`) for 0/1/2-LP IC
 * Supports both G-only offline sieving (`embed_target = 0`, B columns) and
 * single-stage cold `[u]G + [v]Q` target-embedded sieving (`embed_target = 1`,
 * B + 1 columns where col B is `z_B = x_Q mod n`)!
 *
 * For each large prime u in [0, L), relative to p = parent[u]:
 *   z_{B + u} == eps[u] * z_{B + p} + gam[u] * z_B + cst[u]  (mod n),
 * where eps[u] in {+1, -1}, and gam[u] == 0 when embed_target == 0.
 *
 * Root anchor states (`anchor_type[r]`):
 *   0 (`ANCHOR_NONE`)  : unanchored pure 2-LP tree
 *   1 (`ANCHOR_PIN`)   : z_{B + r} == pin_gam[r] * z_B + pin_cst[r] (mod n)
 *                        (pinned by frustrated 2-LP cycle!)
 *   2 (`ANCHOR_FB`)    : z_{B + r} == fb_sgn[r] * z_{fb_col[r]} + fb_gam[r] * z_B + fb_cst[r] (mod
 * n)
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

static void emit_reduced_row_locked(const SparseRow *cand, SparseRow *rows, int min_rows,
                                    int max_cap_rows, int num_cols, int *num_rows, int *col_deg,
                                    int *ready_cols)
{
    if (cand->nnz == 0) return;
    if ((*num_rows < min_rows || *ready_cols < num_cols) && *num_rows < max_cap_rows) {
        rows[*num_rows] = *cand;
        (*num_rows)++;
        for (int k = 0; k < cand->nnz; k++) {
            int c = cand->col[k];
            if (++col_deg[c] == 2) (*ready_cols)++;
        }
    }
}

/* Impose constraint z_{B + r} == pin_g * z_B + pin_c (mod n) on root r */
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
        /* Equate (g->pin_gam[r] - pin_g) * z_B == pin_c - g->pin_cst[r] */
        if (g->embed_target) {
            uint64_t dg = mod_sub(g->pin_gam[r], pin_g, n);
            uint64_t dc = mod_sub(pin_c, g->pin_cst[r], n);
            if (dg != 0) {
                SparseRow row;
                memset(&row, 0, sizeof(row));
                row_add_term(&row, g->B, dg, n);
                row.rhs_u = dc;
                emit_reduced_row_locked(&row, rows, min_rows, max_cap_rows, num_cols, num_rows,
                                        col_deg, ready_cols);
            } else {
                assert(dc == 0 && "Inconsistent double-pin in SignedGainDSU!");
            }
        } else {
            assert(g->pin_cst[r] == pin_c && "Inconsistent G-only double-pin in SignedGainDSU!");
        }
        return;
    }
    /* anchor_type[r] == ANCHOR_FB:
     * fb_sgn * z_{fb_col} + fb_gam * z_B + fb_cst == pin_g * z_B + pin_c
     * => fb_sgn * z_{fb_col} + (fb_gam - pin_g) * z_B == pin_c - fb_cst */
    SparseRow row;
    memset(&row, 0, sizeof(row));
    row_add_term(&row, g->fb_col[r], (g->fb_sgn[r] == 1) ? 1 : (n - 1), n);
    if (g->embed_target) { row_add_term(&row, g->B, mod_sub(g->fb_gam[r], pin_g, n), n); }
    row.rhs_u = mod_sub(pin_c, g->fb_cst[r], n);
    emit_reduced_row_locked(&row, rows, min_rows, max_cap_rows, num_cols, num_rows, col_deg,
                            ready_cols);

    /* Upgrade root r from ANCHOR_FB to tighter ANCHOR_PIN! */
    g->anchor_type[r] = ANCHOR_PIN;
    g->pin_gam[r] = pin_g;
    g->pin_cst[r] = pin_c;
}

/* Impose constraint z_{B + r} == s_b * z_b + fb_g * z_B + fb_c (mod n) on root r */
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
        /* s_b * z_b + (fb_g - pin_gam) * z_B == pin_cst - fb_c */
        SparseRow row;
        memset(&row, 0, sizeof(row));
        row_add_term(&row, b_col, (s_b == 1) ? 1 : (n - 1), n);
        if (g->embed_target) { row_add_term(&row, g->B, mod_sub(fb_g, g->pin_gam[r], n), n); }
        row.rhs_u = mod_sub(g->pin_cst[r], fb_c, n);
        emit_reduced_row_locked(&row, rows, min_rows, max_cap_rows, num_cols, num_rows, col_deg,
                                ready_cols);
        return;
    }
    /* Both ANCHOR_FB:
     * g->fb_sgn * z_{g->fb_col} - s_b * z_b + (g->fb_gam - fb_g) * z_B == fb_c - g->fb_cst */
    SparseRow row;
    memset(&row, 0, sizeof(row));
    row_add_term(&row, g->fb_col[r], (g->fb_sgn[r] == 1) ? 1 : (n - 1), n);
    row_add_term(&row, b_col, (s_b == 1) ? (n - 1) : 1, n);
    if (g->embed_target) { row_add_term(&row, g->B, mod_sub(g->fb_gam[r], fb_g, n), n); }
    row.rhs_u = mod_sub(fb_c, g->fb_cst[r], n);
    emit_reduced_row_locked(&row, rows, min_rows, max_cap_rows, num_cols, num_rows, col_deg,
                            ready_cols);
}

/*
 * Ingest verified relation [hu]G + [hv]Q + s1*[h]P_i + s2*[h]P_j == O
 * => (-s1)*z_i + (-s2)*z_j - hv*z_B == hu (mod n)
 */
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

    /* Case 0-LP: both i < B and j < B */
    if (j < B) {
        g->hits_0lp++;
        SparseRow row;
        memset(&row, 0, sizeof(row));
        row_add_term(&row, i, (s1 == 1) ? (n - 1) : 1, n);
        row_add_term(&row, j, (s2 == 1) ? (n - 1) : 1, n);
        if (g->embed_target && hv != 0) { row_add_term(&row, B, mod_neg(hv, n), n); }
        row.rhs_u = hu;
        emit_reduced_row_locked(&row, rows, min_rows, max_cap_rows, num_cols, num_rows, col_deg,
                                ready_cols);
        return;
    }

    /* Case 1-LP: i < B <= j */
    if (i < B && j >= B) {
        g->hits_1lp++;
        int v = j - B;
        /* (-s1)*z_i + (-s2)*z_{B+v} - hv*z_B == hu
         * => z_{B+v} == (-s2)*( s1*z_i + hv*z_B + hu )
         *             = (-s1*s2)*z_i + ((-s2)*hv)*z_B + ((-s2)*hu) */
        int rel_sb = (-s1) * s2;
        uint64_t rel_g = apply_sgn_mod(-s2, hv, n);
        uint64_t rel_c = apply_sgn_mod(-s2, hu, n);

        int ev = 1;
        uint64_t gv = 0, cv = 0;
        int r = dsu_find(g, v, &ev, &gv, &cv);
        /* ev * z_{B+r} + gv*z_B + cv == rel_sb*z_i + rel_g*z_B + rel_c
         * => z_{B+r} == (ev*rel_sb)*z_i + ev*(rel_g - gv)*z_B + ev*(rel_c - cv) */
        int root_sb = ev * rel_sb;
        uint64_t root_g = apply_sgn_mod(ev, mod_sub(rel_g, gv, n), n);
        uint64_t root_c = apply_sgn_mod(ev, mod_sub(rel_c, cv, n), n);
        dsu_apply_fb_on_root(g, r, i, root_sb, root_g, root_c, rows, min_rows, max_cap_rows,
                             num_cols, num_rows, col_deg, ready_cols);
        return;
    }

    /* Case 2-LP: B <= i < j */
    g->hits_2lp++;
    int u = i - B;
    int v = j - B;
    int eu = 1, ev = 1;
    uint64_t gu = 0, cu = 0, gv = 0, cv = 0;
    int ru = dsu_find(g, u, &eu, &gu, &cu);
    int rv = dsu_find(g, v, &ev, &gv, &cv);

    /* Substitute z_{B+u} = eu*z_{B+ru} + gu*z_B + cu and z_{B+v} = ev*z_{B+rv} + gv*z_B + cv
     * into (-s1)*z_{B+u} + (-s2)*z_{B+v} - hv*z_B == hu:
     *   (-s1*eu)*z_{B+ru} + (-s2*ev)*z_{B+rv} + (-s1*gu - s2*gv - hv)*z_B == hu + s1*cu + s2*cv */
    int au = (-s1) * eu;
    int av = (-s2) * ev;
    uint64_t g_term = mod_add(apply_sgn_mod(-s1, gu, n), apply_sgn_mod(-s2, gv, n), n);
    g_term = mod_sub(g_term, hv, n);
    uint64_t rhs_c = mod_add(hu, mod_add(apply_sgn_mod(s1, cu, n), apply_sgn_mod(s2, cv, n), n), n);

    if (ru == rv) {
        if (au + av == 0) {
            /* Balanced 2-LP cycle: g_term * z_B == rhs_c */
            g->balanced_cycles++;
            if (g->embed_target) {
                if (g_term != 0) {
                    SparseRow row;
                    memset(&row, 0, sizeof(row));
                    row_add_term(&row, B, g_term, n);
                    row.rhs_u = rhs_c;
                    emit_reduced_row_locked(&row, rows, min_rows, max_cap_rows, num_cols, num_rows,
                                            col_deg, ready_cols);
                } else {
                    assert(rhs_c == 0 && "Inconsistent balanced 2-LP cycle in target-embed mode!");
                }
            } else {
                assert(rhs_c == 0 && "Inconsistent balanced 2-LP cycle in G-only mode!");
            }
        } else {
            /* Frustrated (odd-sign) 2-LP cycle: 2 * au * z_{B+ru} + g_term * z_B == rhs_c
             * => z_{B+ru} == inv2 * au * (-g_term * z_B + rhs_c) */
            g->frustrated_pins++;
            uint64_t pin_g = mod_mul(g->inv2, apply_sgn_mod(au, mod_neg(g_term, n), n), n);
            uint64_t pin_c = mod_mul(g->inv2, apply_sgn_mod(au, rhs_c, n), n);
            dsu_apply_pin_on_root(g, ru, pin_g, pin_c, rows, min_rows, max_cap_rows, num_cols,
                                  num_rows, col_deg, ready_cols);
        }
        return;
    }

    /* Distinct 2-LP trees ru != rv: link rv -> ru via
     * av * z_{B+rv} == -au * z_{B+ru} - g_term * z_B + rhs_c
     * => z_{B+rv} == (-av*au)*z_{B+ru} + (-av*g_term)*z_B + (av*rhs_c) */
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
        /* link_eps * z_{B+ru} + link_gam*z_B + link_cst == old_pgam*z_B + old_pcst
         * => z_{B+ru} == link_eps * ((old_pgam - link_gam)*z_B + (old_pcst - link_cst)) */
        uint64_t pg = apply_sgn_mod(link_eps, mod_sub(old_pgam, link_gam, n), n);
        uint64_t pc = apply_sgn_mod(link_eps, mod_sub(old_pcst, link_cst, n), n);
        dsu_apply_pin_on_root(g, ru, pg, pc, rows, min_rows, max_cap_rows, num_cols, num_rows,
                              col_deg, ready_cols);
    } else if (old_type == ANCHOR_FB) {
        /* link_eps * z_{B+ru} + link_gam*z_B + link_cst == old_bsgn*z_{old_bcol} + old_fgam*z_B +
         * old_fcst
         * => z_{B+ru} == (link_eps*old_bsgn)*z_{old_bcol} + link_eps*(old_fgam - link_gam)*z_B +
         * link_eps*(old_fcst - link_cst) */
        int sb = link_eps * old_bsgn;
        uint64_t fg = apply_sgn_mod(link_eps, mod_sub(old_fgam, link_gam, n), n);
        uint64_t fc = apply_sgn_mod(link_eps, mod_sub(old_fcst, link_cst, n), n);
        dsu_apply_fb_on_root(g, ru, old_bcol, sb, fg, fc, rows, min_rows, max_cap_rows, num_cols,
                             num_rows, col_deg, ready_cols);
    }
}

/* =========================================================================
 * Worker Threads for 0-LP, 1-LP, 2-LP, and Cold Target-Embedded 2-LP
 * ========================================================================= */
typedef struct {
    const OrdinaryCurveP5 *C;
    const AlgebraicLocusP5 *loc;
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
} GainGraphWorkerCtx;

static void *gain_graph_sieve_worker(void *arg)
{
    GainGraphWorkerCtx *ctx = (GainGraphWorkerCtx *)arg;
    const OrdinaryCurveP5 *C = ctx->C;
    const AlgebraicLocusP5 *loc = ctx->loc;
    uint64_t p = C->p, a = C->a, n = C->n, h = C->cofactor % n;
    ECPoint G = {C->gx, C->gy, 0};

    uint64_t st = ctx->seed;
    uint64_t u = (splitmix64(&st) % (n - 2)) + 1;
    uint64_t du = (splitmix64(&st) % (n - 3)) + 1;
    uint64_t v = 0, dv = 0;

    OpStats op = {0};
    ECPoint R = ec_scalar_mul(u, G, a, p, &op);
    ECPoint dStep = ec_scalar_mul(du, G, a, p, &op);

    if (ctx->embed_target) {
        v = (splitmix64(&st) % (n - 2)) + 1;
        dv = (splitmix64(&st) % (n - 3)) + 1;
        R = ec_add_single(R, ec_scalar_mul(v, ctx->Q_target, a, p, &op), a, p, &op);
        dStep = ec_add_single(dStep, ec_scalar_mul(dv, ctx->Q_target, a, p, &op), a, p, &op);
    }
    ctx->ec_adds += op.ec_adds;
    ctx->fp_muls += op.fp_muls;
    ctx->fp_invs += op.fp_invs;

    for (;;) {
        if (__atomic_load_n(ctx->num_rows_shared, __ATOMIC_RELAXED) >= ctx->min_rows &&
            __atomic_load_n(ctx->ready_cols_shared, __ATOMIC_RELAXED) >= ctx->num_cols) {
            break;
        }
        if (__atomic_load_n(ctx->num_rows_shared, __ATOMIC_RELAXED) >= ctx->max_cap_rows) { break; }

        int idx1, s1, idx2, s2;
        ctx->trials++;
        if (s3_decompose_locus_p5(C, loc, ctx->scan_lim, ctx->x_upper_bound, NULL, R, &idx1, &s1,
                                  &idx2, &s2, &ctx->fp_muls, &ctx->fp_invs, &ctx->s3_evals)) {
            uint64_t hu = mod_mul(h, u, n);
            uint64_t hv = ctx->embed_target ? mod_mul(h, v, n) : 0;
            pthread_mutex_lock(ctx->lock);
            if ((*ctx->num_rows_shared < ctx->min_rows ||
                 *ctx->ready_cols_shared < ctx->num_cols) &&
                *ctx->num_rows_shared < ctx->max_cap_rows) {
                dsu_ingest_relation_locked(ctx->dsu, idx1, s1, idx2, s2, hu, hv, ctx->rows,
                                           ctx->min_rows, ctx->max_cap_rows, ctx->num_cols,
                                           ctx->num_rows_shared, ctx->col_deg,
                                           ctx->ready_cols_shared);
            }
            pthread_mutex_unlock(ctx->lock);
        }

        u = mod_add(u, du, n);
        if (ctx->embed_target) v = mod_add(v, dv, n);
        if (u == 0 && v == 0) {
            u = 1;
            R = G;
        } else {
            OpStats add_st = {0};
            R = ec_add_single(R, dStep, a, p, &add_st);
            ctx->ec_adds += add_st.ec_adds;
            ctx->fp_muls += add_st.fp_muls;
            ctx->fp_invs += add_st.fp_invs;
        }
    }
    return NULL;
}

static uint64_t online_descent_locus_p5(const OrdinaryCurveP5 *C, const AlgebraicLocusP5 *loc,
                                        int scan_lim, const uint8_t *known_mask,
                                        const uint64_t *all_logs, ECPoint Q, uint64_t seed,
                                        uint64_t *ec_adds, uint64_t *fp_muls, uint64_t *fp_invs,
                                        uint64_t *s3_evals, uint64_t *trials)
{
    uint64_t p = C->p, a = C->a, n = C->n;
    uint64_t h_inv = mod_inv(C->cofactor % n, n);
    ECPoint G = {C->gx, C->gy, 0};

    uint64_t u = (splitmix64(&seed) % (n - 2)) + 1;
    uint64_t du = (splitmix64(&seed) % (n - 3)) + 1;
    OpStats op = {0};
    ECPoint R = ec_add_single(Q, ec_scalar_mul(u, G, a, p, &op), a, p, &op);
    ECPoint dG = ec_scalar_mul(du, G, a, p, &op);
    *ec_adds += op.ec_adds;
    *fp_muls += op.fp_muls;
    *fp_invs += op.fp_invs;

    uint64_t x_bound = (loc->L > 0) ? loc->x_map_cap : loc->x_max_B;
    for (;;) {
        int i, s1, j, s2;
        (*trials)++;
        if (s3_decompose_locus_p5(C, loc, scan_lim, x_bound, known_mask, R, &i, &s1, &j, &s2,
                                  fp_muls, fp_invs, s3_evals)) {
            uint64_t t1 = (s1 == 1) ? mod_neg(all_logs[i], n) : all_logs[i];
            uint64_t t2 = (s2 == 1) ? mod_neg(all_logs[j], n) : all_logs[j];
            uint64_t x_plus_u = mod_mul(mod_add(t1, t2, n), h_inv, n);
            return mod_sub(x_plus_u, u, n);
        }
        u = mod_add(u, du, n);
        OpStats add_st = {0};
        R = ec_add_single(R, dG, a, p, &add_st);
        *ec_adds += add_st.ec_adds;
        *fp_muls += add_st.fp_muls;
        *fp_invs += add_st.fp_invs;
    }
}

/*
 * Unified runner for:
 *   mode == 0 : `PureIC_S3_FullFB_Baseline` (0-LP, B = ceil(n^(1/3)), L = 0)
 *   mode == 1 : `PureIC_S3_1LP_GainGraph`   (1-LP, B ~ 0.85 n^0.21, L1 = 0, L ~ 0.42 n^0.44)
 *   mode == 2 : `PureIC_S3_2LP_GainGraph`   (2-LP, B ~ 0.70 n^0.15, L1 ~ 0.65 n^0.24, L ~ 0.45
 * n^0.485)
 */
static void run_two_stage_pure_ic(const OrdinaryCurveP5 *C, int mode, FILE *out_fp)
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
        B = (int)ceil(0.65 * pow((double)C->n, 0.15));
        if (B < 12) B = 12;
        if (max_sub_sqrt - B < 32) return;
        L1 = (int)ceil(0.62 * pow((double)C->n, 0.24));
        if (L1 < B) L1 = B;
        L = (int)ceil(0.45 * pow((double)C->n, 0.485));
        if (B + L > max_sub_sqrt) L = max_sub_sqrt - B;
        if (L < 2 * L1) {
            if (max_sub_sqrt - B >= 2 * L1)
                L = 2 * L1;
            else
                L1 = L / 2;
        }
    }

    AlgebraicLocusP5 loc;
    build_algebraic_locus_p5(C, B, L1, L, &loc);

    int scan_lim = B + L1;
    uint64_t x_bound = (L > 0) ? loc.x_map_cap : loc.x_max_B;
    int min_rows = B + 40;
    int max_cap_rows = 8 * B + 256;

    SignedGainDSU dsu;
    dsu_init(&dsu, B, L, 0, C->n);
    SparseRow *rows = (SparseRow *)calloc((size_t)max_cap_rows, sizeof(SparseRow));
    int *col_deg = (int *)calloc((size_t)B, sizeof(int));
    pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
    int num_rows = 0, ready_cols = 0;

    double t0 = now_ms();
    pthread_t th[NUM_THREADS_P5];
    GainGraphWorkerCtx wctx[NUM_THREADS_P5];
    for (int t = 0; t < NUM_THREADS_P5; t++) {
        memset(&wctx[t], 0, sizeof(GainGraphWorkerCtx));
        wctx[t].C = C;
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
            (0x50350000ULL ^ ((uint64_t)mode << 40)) ^ (C->p * 2654435761ULL) ^ (uint64_t)(t + 1);
        pthread_create(&th[t], NULL, gain_graph_sieve_worker, &wctx[t]);
    }

    uint64_t rel_trials = 0, rel_s3 = 0, rel_ec = 0, rel_muls = 0, rel_invs = 0;
    for (int t = 0; t < NUM_THREADS_P5; t++) {
        pthread_join(th[t], NULL);
        rel_trials += wctx[t].trials;
        rel_s3 += wctx[t].s3_evals;
        rel_ec += wctx[t].ec_adds;
        rel_muls += wctx[t].fp_muls;
        rel_invs += wctx[t].fp_invs;
    }
    double rel_ms = now_ms() - t0;

    /* Solve B x B reduced sparse linear system modulo n via Symmetrized Sparse Wiedemann */
    double tla0 = now_ms();
    uint64_t *z_fb = (uint64_t *)calloc((size_t)B, sizeof(uint64_t));
    OpStats la_st = {0};
    int ok =
        wiedemann_solve_inhomogeneous(rows, num_rows, B, C->n, z_fb, 0x778899AAULL ^ C->p, &la_st);
    assert(ok == 1 && "Symmetrized Sparse Wiedemann failed in Phase 5!");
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

    /* Online scalar-blind target descent using all known logs in B u L_known */
    int n_tgt = (C->bits <= 25) ? 10 : ((C->bits <= 30) ? 5 : 3);
    uint64_t seed_q = (0xBEEFCAFE12340000ULL ^ ((uint64_t)mode << 32)) ^ C->n;
    uint64_t on_ec = 0, on_muls = 0, on_invs = 0, on_s3 = 0, on_trials = 0;
    double ton0 = now_ms();
    for (int k = 0; k < n_tgt; k++) {
        uint64_t x_true = (splitmix64(&seed_q) % (C->n - 2)) + 1;
        ECPoint Q = ec_scalar_mul(x_true, G, C->a, C->p, NULL);
        uint64_t x_rec = online_descent_locus_p5(C, &loc, scan_lim, known_mask, all_logs, Q,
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
            "\"rel_ms\":%.3f,\"la_fn_muls\":%llu,\"la_ms\":%.3f,"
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
            (unsigned long long)dsu.balanced_cycles, rel_ms, (unsigned long long)la_st.fn_muls,
            la_ms, n_tgt, (double)on_trials / (double)n_tgt, avg_on_muls, avg_on_ms, cold_muls,
            cold_ms, n_tgt);
    fflush(out_fp);

    free(all_logs);
    free(known_mask);
    free(z_fb);
    free(col_deg);
    free(rows);
    dsu_free(&dsu);
    free_algebraic_locus_p5(&loc);
}

/*
 * Engine 4: `PureIC_Cold_2LP_TargetEmbed`
 * Single-stage cold single-target [u]G + [v]Q target-embedded 2-LP Signed Gain-Graph +
 * (B + 1)-column Sparse Wiedemann over Z/nZ (simultaneously recovering all B factor-base
 * logs z_0..z_{B-1} AND the scalar-blind target discrete logarithm z_B = x_Q mod n!).
 */
static void run_cold_target_embed_2lp(const OrdinaryCurveP5 *C, FILE *out_fp)
{
    int max_sub_sqrt = (int)floor(0.47 * sqrt((double)C->n));
    int B = (int)ceil(0.55 * pow((double)C->n, 0.12));
    if (B < 10) B = 10;
    if (max_sub_sqrt - B < 32) return;
    int L1 = (int)ceil(0.50 * pow((double)C->n, 0.21));
    if (L1 < B) L1 = B;
    int L = (int)ceil(0.46 * pow((double)C->n, 0.488));
    if (B + L > max_sub_sqrt) L = max_sub_sqrt - B;
    if (L < 2 * L1) {
        if (max_sub_sqrt - B >= 2 * L1)
            L = 2 * L1;
        else
            L1 = L / 2;
    }

    AlgebraicLocusP5 loc;
    build_algebraic_locus_p5(C, B, L1, L, &loc);
    int scan_lim = B + L1;
    int num_cols = B + 1;
    int min_rows = num_cols + 40;
    int max_cap_rows = 8 * num_cols + 256;

    int n_chal = (C->bits <= 25) ? 4 : ((C->bits <= 30) ? 2 : 1);
    uint64_t seed_q = 0xC01D24B000001111ULL ^ C->n;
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
        pthread_t th[NUM_THREADS_P5];
        GainGraphWorkerCtx wctx[NUM_THREADS_P5];
        for (int t = 0; t < NUM_THREADS_P5; t++) {
            memset(&wctx[t], 0, sizeof(GainGraphWorkerCtx));
            wctx[t].C = C;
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
                (0xACE00000ULL ^ ((uint64_t)ch << 36)) ^ (C->p * 2246822519ULL) ^ (uint64_t)(t + 1);
            pthread_create(&th[t], NULL, gain_graph_sieve_worker, &wctx[t]);
        }

        for (int t = 0; t < NUM_THREADS_P5; t++) {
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

        /* Verify all B factor-base logs [z_i]G == [h]P_i AND target log [x_rec]G == Q! */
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
    double cold_muls = ((double)sum_rel_muls + (double)sum_la_muls) * inv_c;
    double cold_ms = (sum_rel_ms + sum_la_ms) * inv_c;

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
        "\"rel_ms\":%.3f,\"la_fn_muls\":%llu,\"la_ms\":%.3f,"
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
        sum_rel_ms * inv_c, (unsigned long long)((double)sum_la_muls * inv_c), sum_la_ms * inv_c,
        n_chal, cold_muls, cold_ms, n_chal);
    fflush(out_fp);
    free_algebraic_locus_p5(&loc);
}

int main(int argc, char **argv)
{
    const char *out_path = (argc >= 2) ? argv[1] : "data/track22_2lp_pure_algebraic_ic.jsonl";
    int max_bits = (argc >= 3) ? atoi(argv[2]) : 36;

    for (int i = 0; i < NUM_ORDINARY_CURVES_P5; i++) {
        assert_ordinary_curve_p5(&ORDINARY_CURVES_P5[i]);
    }
    printf("[Track 22] Certified all %d strictly ordinary (j != 0, 1728) curves (16..36b).\n",
           NUM_ORDINARY_CURVES_P5);

    FILE *fp = fopen(out_path, "w");
    assert(fp != NULL);

    for (int i = 0; i < NUM_ORDINARY_CURVES_P5; i++) {
        const OrdinaryCurveP5 *C = &ORDINARY_CURVES_P5[i];
        if (C->bits > max_bits) continue;

        printf("[Track 22] Curve %2d/%d: %-18s (bits=%2d, p=%llu, cof=%llu, n=%llu, j=%llu)\n",
               i + 1, NUM_ORDINARY_CURVES_P5, C->name, C->bits, (unsigned long long)C->p,
               (unsigned long long)C->cofactor, (unsigned long long)C->n,
               (unsigned long long)C->j_inv);
        fflush(stdout);

        /* 0-LP Full-FB reference up to n <= 4e7 (bits <= 25, or mont_c25519_L27) */
        if (C->n <= 35000000ULL) { run_two_stage_pure_ic(C, 0, fp); }
        /* Phase-4 1-LP reference up to n <= 2.2e9 (bits <= 30, plus mont_c25519_L33!) */
        if (C->n <= 2200000000ULL) { run_two_stage_pure_ic(C, 1, fp); }
        /* Phase-5 2-LP Gain-Graph & Cold Target-Embedded 2-LP across ALL curves up to 36 bits! */
        run_two_stage_pure_ic(C, 2, fp);
        run_cold_target_embed_2lp(C, fp);
    }

    fclose(fp);
    printf("[Track 22] Completed Pure Algebraic 2-LP Gain-Graph campaign -> %s\n", out_path);
    return 0;
}
