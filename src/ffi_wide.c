/*
 * ffi_wide.c - flat C ABI for the 2^256 "wide" layer (ca_wide.h), declared
 * in ca_ffi.h.  256-bit integers are four little-endian limbs; a group
 * element is nine words (x[0..3], y[4..7], inf[8]); contexts are opaque.
 * Built on the public ca_wide.h API only.
 */
#include <stdlib.h>
#include <string.h>

#include "ca_internal.h"
#include "cryptanalysis/cryptanalysis.h"

struct caw_ctx {
    ca_wgroup g;
};

static ca_u256 load4(const uint64_t w[4])
{
    ca_u256 r;
    memcpy(r.w, w, sizeof(r.w));
    return r;
}
static void put(uint64_t out[4], const ca_u256 *a) { memcpy(out, a->w, sizeof(a->w)); }

/* nine-word public element <-> ca_welem via the group's encode/decode */
#define DEC(ctx, e, w)                                                                             \
    do {                                                                                           \
        if (!ca_wgroup_encode(&(ctx)->g, &(e), (w))) {                                             \
            ca_set_error("element is not in the group");                                           \
            return CA_ERR_INVALID;                                                                 \
        }                                                                                          \
    } while (0)

caw_ctx *caw_new_zp(const uint64_t p[4], const uint64_t order[4])
{
    caw_ctx *c = calloc(1, sizeof(*c));
    if (!c) return NULL;
    ca_u256 pp = load4(p), oo;
    if (order) oo = load4(order);
    if (ca_wgroup_zp_init(&c->g, &pp, order ? &oo : NULL) != CA_OK) {
        free(c);
        return NULL;
    }
    return c;
}

caw_ctx *caw_new_ec(const uint64_t p[4], const uint64_t a[4], const uint64_t b[4],
                    const uint64_t order[4])
{
    caw_ctx *c = calloc(1, sizeof(*c));
    if (!c) return NULL;
    ca_u256 pp = load4(p), aa = load4(a), bb = load4(b), oo;
    if (order) oo = load4(order);
    if (ca_wgroup_ec_init(&c->g, &pp, &aa, &bb, order ? &oo : NULL) != CA_OK) {
        free(c);
        return NULL;
    }
    return c;
}

void caw_free(caw_ctx *ctx) { free(ctx); }
int caw_kind(const caw_ctx *ctx) { return (int)ctx->g.kind; }
void caw_p(const caw_ctx *ctx, uint64_t out[4]) { put(out, &ctx->g.p); }
void caw_order(const caw_ctx *ctx, uint64_t out[4]) { put(out, &ctx->g.order); }
void caw_cofactor(const caw_ctx *ctx, uint64_t out[4]) { put(out, &ctx->g.cofactor); }
void caw_curve_a(const caw_ctx *ctx, uint64_t out[4]) { put(out, &ctx->g.a); }
void caw_curve_b(const caw_ctx *ctx, uint64_t out[4]) { put(out, &ctx->g.b); }

void caw_set_order(caw_ctx *ctx, const uint64_t order[4], const uint64_t cofactor[4])
{
    ca_clear_error();
    ctx->g.order = load4(order);
    ctx->g.cofactor = load4(cofactor);
}

int caw_validate(const caw_ctx *ctx, const uint64_t a[9])
{
    ca_clear_error();
    ca_welem e;
    return ca_wgroup_encode(&ctx->g, &e, a) ? 1 : 0;
}

int caw_identity(const caw_ctx *ctx, uint64_t out[9])
{
    ca_clear_error();
    ca_welem e;
    ca_wgroup_identity(&ctx->g, &e);
    ca_wgroup_decode(&ctx->g, out, &e);
    return CA_OK;
}

int caw_is_identity(const caw_ctx *ctx, const uint64_t a[9])
{
    ca_clear_error();
    ca_welem e;
    /* A predicate, not a status: DEC would return CA_ERR_INVALID, which is 1
     * and so indistinguishable from "true", making an off-curve point report
     * itself as the identity.  Answer 0, as ca_ctx_is_identity does. */
    if (!ca_wgroup_encode(&ctx->g, &e, a)) {
        ca_set_error("element is not in the group");
        return 0;
    }
    return ca_wgroup_is_identity(&ctx->g, &e);
}

int caw_op(const caw_ctx *ctx, uint64_t out[9], const uint64_t a[9], const uint64_t b[9])
{
    ca_clear_error();
    ca_welem ea, eb, r;
    DEC(ctx, ea, a);
    DEC(ctx, eb, b);
    ca_wgroup_op(&ctx->g, &r, &ea, &eb);
    ca_wgroup_decode(&ctx->g, out, &r);
    return CA_OK;
}

int caw_inv(const caw_ctx *ctx, uint64_t out[9], const uint64_t a[9])
{
    ca_clear_error();
    ca_welem ea, r;
    DEC(ctx, ea, a);
    ca_wgroup_inv(&ctx->g, &r, &ea);
    ca_wgroup_decode(&ctx->g, out, &r);
    return CA_OK;
}

int caw_mul(const caw_ctx *ctx, uint64_t out[9], const uint64_t a[9], const uint64_t k[4])
{
    ca_clear_error();
    ca_welem ea, r;
    DEC(ctx, ea, a);
    ca_u256 kk = load4(k);
    ca_wgroup_mul(&ctx->g, &r, &ea, &kk);
    ca_wgroup_decode(&ctx->g, out, &r);
    return CA_OK;
}

int caw_equal(const caw_ctx *ctx, const uint64_t a[9], const uint64_t b[9])
{
    ca_clear_error();
    ca_welem ea, eb;
    /* As caw_is_identity: CA_ERR_INVALID is 1, so an unencodable operand
     * used to compare equal to everything.  Answer 0, as ca_ctx_equal does. */
    if (!ca_wgroup_encode(&ctx->g, &ea, a) || !ca_wgroup_encode(&ctx->g, &eb, b)) {
        ca_set_error("element is not in the group");
        return 0;
    }
    return ca_wgroup_equal(&ctx->g, &ea, &eb);
}

int caw_find_generator(const caw_ctx *ctx, uint64_t out[9], uint64_t seed)
{
    ca_clear_error();
    ca_welem e;
    ca_status rc = ca_wgroup_find_generator(&ctx->g, &e, seed, NULL);
    if (rc != CA_OK) return rc;
    ca_wgroup_decode(&ctx->g, out, &e);
    return CA_OK;
}

int caw_random_element(const caw_ctx *ctx, uint64_t out[9], uint64_t seed)
{
    ca_clear_error();
    ca_welem e;
    ca_wgroup_random_element(&ctx->g, &e, seed);
    ca_wgroup_decode(&ctx->g, out, &e);
    return CA_OK;
}

int caw_lift_x(const caw_ctx *ctx, uint64_t out[9], const uint64_t x[4])
{
    ca_clear_error();
    ca_welem e;
    ca_u256 xx = load4(x);
    if (!ca_wgroup_lift_x(&ctx->g, &e, &xx)) {
        ca_set_error("no point with that x-coordinate");
        return CA_ERR_NOT_FOUND;
    }
    ca_wgroup_decode(&ctx->g, out, &e);
    return CA_OK;
}

/* ---- solvers ------------------------------------------------------------- */

static int wsolve_setup(const caw_ctx *ctx, const uint64_t base[9], const uint64_t target[9],
                        ca_welem *b, ca_welem *t)
{
    if (!ca_wgroup_encode(&ctx->g, b, base) || !ca_wgroup_encode(&ctx->g, t, target)) {
        ca_set_error("base or target is not a valid group element");
        return CA_ERR_INVALID;
    }
    return CA_OK;
}

int caw_bsgs(const caw_ctx *ctx, const uint64_t base[9], const uint64_t target[9],
             const uint64_t lo[4], uint64_t width, const ca_ffi_options *o, uint64_t x[4],
             ca_stats *st)
{
    ca_clear_error();
    ca_welem b, t;
    int rc = wsolve_setup(ctx, base, target, &b, &t);
    if (rc != CA_OK) return rc;
    ca_bsgs_params p;
    ca_bsgs_params_default(&p);
    if (o) {
        p.table_size = o->bsgs_table_size;
        p.max_ops = o->max_ops;
    }
    ca_u256 llo = load4(lo), xx;
    rc = ca_wbsgs_solve(&ctx->g, &b, &t, &llo, width, &p, &xx, st);
    if (rc == CA_OK) put(x, &xx);
    return rc;
}

int caw_kangaroo(const caw_ctx *ctx, const uint64_t base[9], const uint64_t target[9],
                 const uint64_t lo[4], uint64_t width, const ca_ffi_options *o, uint64_t x[4],
                 ca_stats *st)
{
    ca_clear_error();
    ca_welem b, t;
    int rc = wsolve_setup(ctx, base, target, &b, &t);
    if (rc != CA_OK) return rc;
    ca_kangaroo_params p;
    ca_kangaroo_params_default(&p);
    if (o) {
        p.herd_size = o->kangaroo_herd_size;
        p.dp_bits = o->kangaroo_dp_bits;
        p.jumps = o->kangaroo_jumps;
        p.seed = o->seed;
        p.max_ops = o->max_ops;
    }
    ca_u256 llo = load4(lo), xx;
    rc = ca_wkangaroo_solve(&ctx->g, &b, &t, &llo, width, &p, &xx, st);
    if (rc == CA_OK) put(x, &xx);
    return rc;
}

int caw_rho(const caw_ctx *ctx, const uint64_t base[9], const uint64_t target[9], uint64_t q,
            const ca_ffi_options *o, uint64_t x[4], ca_stats *st)
{
    ca_clear_error();
    ca_welem b, t;
    int rc = wsolve_setup(ctx, base, target, &b, &t);
    if (rc != CA_OK) return rc;
    ca_rho_params p;
    ca_rho_params_default(&p);
    if (o) {
        p.r = o->rho_r;
        p.dp_bits = o->rho_dp_bits;
        p.walks_per_thread = o->rho_walks_per_thread;
        p.seed = o->seed;
        p.max_ops = o->max_ops;
    }
    uint64_t d = 0;
    rc = ca_wrho_solve(&ctx->g, &b, &t, q, &p, &d, st);
    if (rc == CA_OK) {
        ca_u256 dd;
        ca_u256_from_u64(&dd, d);
        put(x, &dd);
    }
    return rc;
}

int caw_rho_u256(const caw_ctx *ctx, const uint64_t base[9], const uint64_t target[9],
                 const uint64_t q[4], const ca_ffi_options *o, uint64_t x[4], ca_stats *st)
{
    ca_clear_error();
    ca_welem b, t;
    int rc = wsolve_setup(ctx, base, target, &b, &t);
    if (rc != CA_OK) return rc;
    ca_u256 qq = load4(q);
    ca_rho_params p;
    ca_rho_params_default(&p);
    if (o) {
        p.r = o->rho_r;
        p.dp_bits = o->rho_dp_bits;
        p.walks_per_thread = o->rho_walks_per_thread;
        p.seed = o->seed;
        p.max_ops = o->max_ops;
    }
    ca_u256 xx;
    rc = ca_wrho_solve_u256(&ctx->g, &b, &t, &qq, &p, &xx, st);
    if (rc == CA_OK) put(x, &xx);
    return rc;
}

int caw_dlog(const caw_ctx *ctx, const uint64_t base[9], const uint64_t target[9],
             const ca_ffi_options *o, uint64_t x[4], ca_stats *st)
{
    ca_clear_error();
    ca_welem b, t;
    int rc = wsolve_setup(ctx, base, target, &b, &t);
    if (rc != CA_OK) return rc;
    ca_wdlog_params p;
    ca_wdlog_params_default(&p);
    if (o) {
        p.bsgs_max_prime = o->bsgs_max_prime;
        p.bsgs.table_size = o->bsgs_table_size;
        p.rho.r = o->rho_r;
        p.rho.dp_bits = o->rho_dp_bits;
        p.rho.walks_per_thread = o->rho_walks_per_thread;
        p.rho.seed = o->seed;
    }
    ca_u256 xx;
    rc = ca_wpohlig_hellman(&ctx->g, &b, &t, NULL, NULL, &p, &xx, st);
    if (rc == CA_OK) put(x, &xx);
    return rc;
}

/* ---- integer helpers ----------------------------------------------------- */

int caw_u256_is_prime(const uint64_t n[4])
{
    ca_clear_error();
    ca_u256 nn = load4(n);
    return ca_u256_is_prime(&nn);
}

int caw_u256_parse(const char *s, uint64_t out[4])
{
    ca_clear_error();
    ca_u256 r;
    ca_status rc = ca_u256_parse(&r, s);
    if (rc == CA_OK) put(out, &r);
    return rc;
}

void caw_u256_format(const uint64_t n[4], char *buf, size_t len)
{
    ca_u256 nn = load4(n);
    ca_u256_format(&nn, buf, len);
}
