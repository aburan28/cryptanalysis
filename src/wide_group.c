/*
 * wide_group.c - (Z/pZ)^* and E(F_p) for primes p < 2^256 (see ca_wide.h).
 *
 * Coordinates are held in Montgomery form.  Single additions on the curve
 * are affine (one inversion each); scalar multiplication runs in Jacobian
 * coordinates with mixed additions and normalises once at the end; the
 * solvers' walks use ca_wide_batch_add, which shares one inversion across
 * a whole batch (Montgomery's trick).
 */
#include <stdio.h>
#include <string.h>

#include "ca_internal.h"
#include "wide_internal.h"

/* ---- field helpers ------------------------------------------------------- */

static void fmul(const ca_wgroup *g, ca_u256 *r, const ca_u256 *a, const ca_u256 *b)
{
    ca_wmont_mul(&g->mont, r, a, b);
}
static void fsqr(const ca_wgroup *g, ca_u256 *r, const ca_u256 *a)
{
    ca_wmont_mul(&g->mont, r, a, a);
}
static void fadd(const ca_wgroup *g, ca_u256 *r, const ca_u256 *a, const ca_u256 *b)
{
    ca_wmont_add(&g->mont, r, a, b);
}
static void fsub(const ca_wgroup *g, ca_u256 *r, const ca_u256 *a, const ca_u256 *b)
{
    ca_wmont_sub(&g->mont, r, a, b);
}
static void fneg(const ca_wgroup *g, ca_u256 *r, const ca_u256 *a)
{
    if (cw_is_zero(a)) {
        *r = *a;
    } else {
        ca_u256_sub(r, &g->mont.m, a);
    }
}
static void finv(const ca_wgroup *g, ca_u256 *r, const ca_u256 *a) { ca_wmont_inv(&g->mont, r, a); }

/* y^2 = x^3 + a x + b, all Montgomery. */
static void ec_rhs(const ca_wgroup *g, ca_u256 *r, const ca_u256 *x)
{
    ca_u256 t;
    fsqr(g, &t, x);
    fadd(g, &t, &t, &g->a_mont);
    fmul(g, &t, &t, x);
    fadd(g, r, &t, &g->b_mont);
}

/* Square root modulo p (Tonelli-Shanks), Montgomery in and out. */
static int fsqrt(const ca_wgroup *g, ca_u256 *r, const ca_u256 *a)
{
    if (cw_is_zero(a)) {
        cw_zero(r);
        return 1;
    }
    const ca_wmont *m = &g->mont;
    ca_u256 one, pm1, e, t, minus_one;
    ca_u256_from_u64(&one, 1);
    ca_u256_sub(&pm1, &g->p, &one);
    ca_u256_sub(&minus_one, &g->p, &m->one);
    ca_wide_divmod_u64(&e, &pm1, 2);
    ca_wmont_pow(m, &t, a, &e);
    if (!cw_eq(&t, &m->one)) return 0;
    if ((g->p.w[0] & 3) == 3) { /* r = a^((p+1)/4) */
        ca_u256 pp1;
        ca_u256_add(&pp1, &g->p, &one);
        ca_wide_divmod_u64(&e, &pp1, 4);
        ca_wmont_pow(m, r, a, &e);
        return 1;
    }
    ca_u256 Q = pm1;
    unsigned S = 0;
    while (!(Q.w[0] & 1)) {
        ca_wide_divmod_u64(&Q, &Q, 2);
        S++;
    }
    ca_u256 z;
    for (uint64_t zc = 2;; zc++) { /* a non-residue */
        ca_u256 zz;
        ca_u256_from_u64(&zz, zc);
        ca_wmont_to(m, &z, &zz);
        ca_wmont_pow(m, &t, &z, &e);
        if (cw_eq(&t, &minus_one)) break;
    }
    ca_u256 c, R, q1;
    ca_wmont_pow(m, &c, &z, &Q);
    ca_wmont_pow(m, &t, a, &Q);
    ca_u256_add(&q1, &Q, &one);
    ca_wide_divmod_u64(&q1, &q1, 2);
    ca_wmont_pow(m, &R, a, &q1);
    unsigned M = S;
    while (!cw_eq(&t, &m->one)) {
        unsigned i = 0;
        ca_u256 tt = t;
        while (!cw_eq(&tt, &m->one)) {
            fsqr(g, &tt, &tt);
            if (++i == M) return 0; /* not a residue (cannot happen here) */
        }
        ca_u256 b = c;
        for (unsigned k = 0; k + 1 < M - i; k++) fsqr(g, &b, &b);
        M = i;
        fsqr(g, &c, &b);
        fmul(g, &t, &t, &c);
        fmul(g, &R, &R, &b);
    }
    *r = R;
    return 1;
}

/* ---- construction -------------------------------------------------------- */

static ca_status base_init(ca_wgroup *g, const ca_u256 *p)
{
    memset(g, 0, sizeof(*g));
    if (ca_u256_bits(p) < 2 || !(p->w[0] & 1) || !ca_u256_is_prime(p)) {
        ca_set_error("modulus is not an odd prime");
        return CA_ERR_INVALID;
    }
    g->p = *p;
    return ca_wmont_init(&g->mont, p);
}

ca_status ca_wgroup_zp_init(ca_wgroup *g, const ca_u256 *p, const ca_u256 *order)
{
    ca_status rc = base_init(g, p);
    if (rc != CA_OK) return rc;
    g->kind = CA_GROUP_ZP;
    ca_u256 one, pm1;
    ca_u256_from_u64(&one, 1);
    ca_u256_sub(&pm1, p, &one);
    if (!order || cw_is_zero(order)) {
        g->order = pm1;
        g->cofactor = one;
        return CA_OK;
    }
    ca_u256 q, rem;
    ca_u256_divmod(&pm1, order, &q, &rem);
    if (!cw_is_zero(&rem)) {
        ca_set_error("order does not divide p - 1");
        return CA_ERR_INVALID;
    }
    g->order = *order;
    g->cofactor = q;
    return CA_OK;
}

ca_status ca_wgroup_ec_init(ca_wgroup *g, const ca_u256 *p, const ca_u256 *a, const ca_u256 *b,
                            const ca_u256 *order)
{
    ca_status rc = base_init(g, p);
    if (rc != CA_OK) return rc;
    ca_u256 three;
    ca_u256_from_u64(&three, 3);
    if (ca_u256_cmp(p, &three) <= 0) {
        ca_set_error("p must be greater than 3");
        return CA_ERR_INVALID;
    }
    g->kind = CA_GROUP_EC;
    ca_u256_divmod(a, p, NULL, &g->a);
    ca_u256_divmod(b, p, NULL, &g->b);
    ca_wmont_to(&g->mont, &g->a_mont, &g->a);
    ca_wmont_to(&g->mont, &g->b_mont, &g->b);
    /* 4 a^3 + 27 b^2 != 0 */
    ca_u256 t, u, c;
    fsqr(g, &t, &g->a_mont);
    fmul(g, &t, &t, &g->a_mont);
    ca_u256_from_u64(&c, 4);
    ca_wmont_to(&g->mont, &c, &c);
    fmul(g, &t, &t, &c);
    fsqr(g, &u, &g->b_mont);
    ca_u256_from_u64(&c, 27);
    ca_wmont_to(&g->mont, &c, &c);
    fmul(g, &u, &u, &c);
    fadd(g, &t, &t, &u);
    if (cw_is_zero(&t)) {
        ca_set_error("singular curve (4a^3 + 27b^2 = 0 mod p)");
        return CA_ERR_INVALID;
    }
    if (order) g->order = *order;
    return CA_OK;
}

/* ---- element operations -------------------------------------------------- */

void ca_wgroup_identity(const ca_wgroup *g, ca_welem *r)
{
    memset(r, 0, sizeof(*r));
    if (g->kind == CA_GROUP_ZP) {
        r->x = g->mont.one;
    } else {
        r->inf = 1;
    }
}

int ca_wgroup_is_identity(const ca_wgroup *g, const ca_welem *a)
{
    return g->kind == CA_GROUP_ZP ? cw_eq(&a->x, &g->mont.one) : a->inf != 0;
}

int ca_wgroup_equal(const ca_wgroup *g, const ca_welem *a, const ca_welem *b)
{
    if (g->kind == CA_GROUP_ZP) return cw_eq(&a->x, &b->x);
    if (a->inf || b->inf) return (a->inf != 0) == (b->inf != 0);
    return cw_eq(&a->x, &b->x) && cw_eq(&a->y, &b->y);
}

static void ec_dbl_affine(const ca_wgroup *g, ca_welem *r, const ca_welem *a)
{
    if (a->inf || cw_is_zero(&a->y)) {
        ca_wgroup_identity(g, r);
        return;
    }
    ca_u256 num, den, lam, x3, y3, t;
    fsqr(g, &num, &a->x);
    fadd(g, &t, &num, &num);
    fadd(g, &num, &t, &num);
    fadd(g, &num, &num, &g->a_mont); /* 3x^2 + a */
    fadd(g, &den, &a->y, &a->y);     /* 2y */
    finv(g, &den, &den);
    fmul(g, &lam, &num, &den);
    fsqr(g, &x3, &lam);
    fsub(g, &x3, &x3, &a->x);
    fsub(g, &x3, &x3, &a->x);
    fsub(g, &t, &a->x, &x3);
    fmul(g, &y3, &lam, &t);
    fsub(g, &y3, &y3, &a->y);
    r->x = x3;
    r->y = y3;
    r->inf = 0;
}

void ca_wgroup_op(const ca_wgroup *g, ca_welem *r, const ca_welem *a, const ca_welem *b)
{
    if (g->kind == CA_GROUP_ZP) {
        ca_u256 x;
        fmul(g, &x, &a->x, &b->x);
        memset(r, 0, sizeof(*r));
        r->x = x;
        return;
    }
    if (a->inf) {
        *r = *b;
        return;
    }
    if (b->inf) {
        *r = *a;
        return;
    }
    if (cw_eq(&a->x, &b->x)) {
        if (cw_eq(&a->y, &b->y)) {
            ec_dbl_affine(g, r, a);
        } else {
            ca_wgroup_identity(g, r);
        }
        return;
    }
    ca_u256 num, den, lam, x3, y3, t;
    fsub(g, &num, &b->y, &a->y);
    fsub(g, &den, &b->x, &a->x);
    finv(g, &den, &den);
    fmul(g, &lam, &num, &den);
    fsqr(g, &x3, &lam);
    fsub(g, &x3, &x3, &a->x);
    fsub(g, &x3, &x3, &b->x);
    fsub(g, &t, &a->x, &x3);
    fmul(g, &y3, &lam, &t);
    fsub(g, &y3, &y3, &a->y);
    r->x = x3;
    r->y = y3;
    r->inf = 0;
}

void ca_wgroup_dbl(const ca_wgroup *g, ca_welem *r, const ca_welem *a)
{
    if (g->kind == CA_GROUP_ZP) {
        ca_wgroup_op(g, r, a, a);
    } else {
        ec_dbl_affine(g, r, a);
    }
}

void ca_wgroup_inv(const ca_wgroup *g, ca_welem *r, const ca_welem *a)
{
    if (g->kind == CA_GROUP_ZP) {
        ca_u256 x;
        finv(g, &x, &a->x);
        memset(r, 0, sizeof(*r));
        r->x = x;
        return;
    }
    *r = *a;
    if (!a->inf) fneg(g, &r->y, &a->y);
}

/* ---- Jacobian coordinates (E(F_p)) --------------------------------------- */

void ca_wide_jac_from_affine(const ca_wgroup *g, cw_jac *r, const ca_welem *a)
{
    if (a->inf) {
        r->X = g->mont.one;
        r->Y = g->mont.one;
        cw_zero(&r->Z);
        return;
    }
    r->X = a->x;
    r->Y = a->y;
    r->Z = g->mont.one;
}

void ca_wide_jac_dbl(const ca_wgroup *g, cw_jac *r, const cw_jac *a)
{
    if (cw_is_zero(&a->Z) || cw_is_zero(&a->Y)) { /* dbl-2007-bl */
        *r = *a;
        cw_zero(&r->Z);
        return;
    }
    ca_u256 XX, YY, YYYY, ZZ, S, M, T, t, u;
    fsqr(g, &XX, &a->X);
    fsqr(g, &YY, &a->Y);
    fsqr(g, &YYYY, &YY);
    fsqr(g, &ZZ, &a->Z);
    fadd(g, &t, &a->X, &YY);
    fsqr(g, &t, &t);
    fsub(g, &t, &t, &XX);
    fsub(g, &t, &t, &YYYY);
    fadd(g, &S, &t, &t); /* S = 2((X+YY)^2 - XX - YYYY) */
    fadd(g, &M, &XX, &XX);
    fadd(g, &M, &M, &XX);
    fsqr(g, &t, &ZZ);
    fmul(g, &t, &t, &g->a_mont);
    fadd(g, &M, &M, &t); /* M = 3XX + a ZZ^2 */
    fsqr(g, &T, &M);
    fsub(g, &T, &T, &S);
    fsub(g, &T, &T, &S); /* T = M^2 - 2S */
    cw_jac out;
    out.X = T;
    fsub(g, &t, &S, &T);
    fmul(g, &t, &M, &t);
    fadd(g, &u, &YYYY, &YYYY);
    fadd(g, &u, &u, &u);
    fadd(g, &u, &u, &u); /* 8 YYYY */
    fsub(g, &out.Y, &t, &u);
    fadd(g, &t, &a->Y, &a->Z);
    fsqr(g, &t, &t);
    fsub(g, &t, &t, &YY);
    fsub(g, &out.Z, &t, &ZZ); /* (Y+Z)^2 - YY - ZZ = 2YZ */
    *r = out;
}

void ca_wide_jac_madd(const ca_wgroup *g, cw_jac *r, const cw_jac *a, const ca_welem *b)
{
    if (b->inf) {
        *r = *a;
        return;
    }
    if (cw_is_zero(&a->Z)) {
        ca_wide_jac_from_affine(g, r, b);
        return;
    }
    ca_u256 Z1Z1, U2, S2, H, HH, I, J, rr, V, t; /* madd-2007-bl */
    fsqr(g, &Z1Z1, &a->Z);
    fmul(g, &U2, &b->x, &Z1Z1);
    fmul(g, &S2, &b->y, &a->Z);
    fmul(g, &S2, &S2, &Z1Z1);
    fsub(g, &H, &U2, &a->X);
    fsub(g, &rr, &S2, &a->Y);
    if (cw_is_zero(&H)) {
        if (cw_is_zero(&rr)) {
            cw_jac bj;
            ca_wide_jac_from_affine(g, &bj, b);
            ca_wide_jac_dbl(g, r, &bj);
        } else {
            *r = *a;
            cw_zero(&r->Z);
        }
        return;
    }
    fadd(g, &rr, &rr, &rr);
    fsqr(g, &HH, &H);
    fadd(g, &I, &HH, &HH);
    fadd(g, &I, &I, &I);
    fmul(g, &J, &H, &I);
    fmul(g, &V, &a->X, &I);
    cw_jac out;
    fsqr(g, &out.X, &rr);
    fsub(g, &out.X, &out.X, &J);
    fsub(g, &out.X, &out.X, &V);
    fsub(g, &out.X, &out.X, &V);
    fsub(g, &t, &V, &out.X);
    fmul(g, &t, &rr, &t);
    ca_u256 yj;
    fmul(g, &yj, &a->Y, &J);
    fadd(g, &yj, &yj, &yj);
    fsub(g, &out.Y, &t, &yj);
    fadd(g, &t, &a->Z, &H);
    fsqr(g, &t, &t);
    fsub(g, &t, &t, &Z1Z1);
    fsub(g, &out.Z, &t, &HH);
    *r = out;
}

void ca_wide_jac_to_affine(const ca_wgroup *g, ca_welem *r, const cw_jac *a)
{
    if (cw_is_zero(&a->Z)) {
        ca_wgroup_identity(g, r);
        return;
    }
    ca_u256 zi, zi2;
    finv(g, &zi, &a->Z);
    fsqr(g, &zi2, &zi);
    fmul(g, &r->x, &a->X, &zi2);
    fmul(g, &zi2, &zi2, &zi);
    fmul(g, &r->y, &a->Y, &zi2);
    r->inf = 0;
}

void ca_wide_jac_batch_affine(const ca_wgroup *g, ca_welem *r, const cw_jac *a, size_t n,
                              ca_u256 *scratch)
{
    /* scratch[i] = product of the nonzero Z_0 .. Z_i */
    ca_u256 acc = g->mont.one;
    for (size_t i = 0; i < n; i++) {
        if (!cw_is_zero(&a[i].Z)) fmul(g, &acc, &acc, &a[i].Z);
        scratch[i] = acc;
    }
    ca_u256 inv;
    finv(g, &inv, &acc);
    for (size_t i = n; i-- > 0;) {
        if (cw_is_zero(&a[i].Z)) {
            ca_wgroup_identity(g, &r[i]);
            continue;
        }
        ca_u256 zi, zi2;
        if (i > 0) {
            fmul(g, &zi, &inv, &scratch[i - 1]);
        } else {
            zi = inv;
        }
        fmul(g, &inv, &inv, &a[i].Z);
        fsqr(g, &zi2, &zi);
        fmul(g, &r[i].x, &a[i].X, &zi2);
        fmul(g, &zi2, &zi2, &zi);
        fmul(g, &r[i].y, &a[i].Y, &zi2);
        r[i].inf = 0;
    }
}

void ca_wide_batch_add(const ca_wgroup *g, ca_welem *r, const ca_welem *const *m, size_t n,
                       ca_u256 *scratch)
{
    if (g->kind == CA_GROUP_ZP) {
        for (size_t i = 0; i < n; i++) fmul(g, &r[i].x, &r[i].x, &m[i]->x);
        return;
    }
    ca_u256 *prefix = scratch, *den = scratch + n;
    ca_u256 acc = g->mont.one;
    for (size_t i = 0; i < n; i++) {
        int special = r[i].inf || m[i]->inf || cw_eq(&r[i].x, &m[i]->x);
        if (special) {
            cw_zero(&den[i]);
        } else {
            fsub(g, &den[i], &m[i]->x, &r[i].x);
            fmul(g, &acc, &acc, &den[i]);
        }
        prefix[i] = acc;
    }
    ca_u256 inv;
    finv(g, &inv, &acc);
    for (size_t i = n; i-- > 0;) {
        if (cw_is_zero(&den[i])) {
            ca_wgroup_op(g, &r[i], &r[i], m[i]);
            continue;
        }
        ca_u256 di;
        if (i > 0) {
            fmul(g, &di, &inv, &prefix[i - 1]);
        } else {
            di = inv;
        }
        fmul(g, &inv, &inv, &den[i]);
        ca_u256 lam, x3, t;
        fsub(g, &lam, &m[i]->y, &r[i].y);
        fmul(g, &lam, &lam, &di);
        fsqr(g, &x3, &lam);
        fsub(g, &x3, &x3, &r[i].x);
        fsub(g, &x3, &x3, &m[i]->x);
        fsub(g, &t, &r[i].x, &x3);
        fmul(g, &t, &lam, &t);
        fsub(g, &r[i].y, &t, &r[i].y);
        r[i].x = x3;
    }
}

/* ---- scalar multiplication ----------------------------------------------- */

void ca_wgroup_mul(const ca_wgroup *g, ca_welem *r, const ca_welem *a, const ca_u256 *k)
{
    if (g->kind == CA_GROUP_ZP) {
        ca_u256 x;
        ca_wmont_pow(&g->mont, &x, &a->x, k);
        memset(r, 0, sizeof(*r));
        r->x = x;
        return;
    }
    if (a->inf || cw_is_zero(k)) {
        ca_wgroup_identity(g, r);
        return;
    }
    cw_jac acc;
    ca_wide_jac_from_affine(g, &acc, a);
    for (int bit = (int)ca_u256_bits(k) - 2; bit >= 0; bit--) {
        ca_wide_jac_dbl(g, &acc, &acc);
        if ((k->w[bit / 64] >> (bit % 64)) & 1) ca_wide_jac_madd(g, &acc, &acc, a);
    }
    ca_wide_jac_to_affine(g, r, &acc);
}

void ca_wgroup_mul_u64(const ca_wgroup *g, ca_welem *r, const ca_welem *a, uint64_t k)
{
    ca_u256 kk;
    ca_u256_from_u64(&kk, k);
    ca_wgroup_mul(g, r, a, &kk);
}

/* ---- hashing, validity, encoding ------------------------------------------ */

uint64_t ca_wgroup_hash(const ca_wgroup *g, const ca_welem *a)
{
    if (g->kind == CA_GROUP_ZP) return cw_hash_limbs(&a->x, 0);
    if (a->inf) return UINT64_C(0x5bd1e9955bd1e995);
    return cw_hash_limbs(&a->x, 0) ^ ca_mix64(cw_hash_limbs(&a->y, 1));
}

int ca_wgroup_is_valid(const ca_wgroup *g, const ca_welem *a)
{
    if (ca_u256_cmp(&a->x, &g->p) >= 0) return 0;
    if (g->kind == CA_GROUP_ZP) return !cw_is_zero(&a->x);
    if (a->inf) return 1;
    if (ca_u256_cmp(&a->y, &g->p) >= 0) return 0;
    ca_u256 lhs, rhs;
    fsqr(g, &lhs, &a->y);
    ec_rhs(g, &rhs, &a->x);
    return cw_eq(&lhs, &rhs);
}

int ca_wgroup_encode(const ca_wgroup *g, ca_welem *r, const uint64_t words[CA_WELEM_WORDS])
{
    ca_welem e;
    memset(&e, 0, sizeof(e));
    ca_u256 x = {{words[0], words[1], words[2], words[3]}};
    ca_u256 y = {{words[4], words[5], words[6], words[7]}};
    if (g->kind == CA_GROUP_EC && words[8]) {
        ca_wgroup_identity(g, r);
        return 1;
    }
    if (ca_u256_cmp(&x, &g->p) >= 0) return 0;
    ca_wmont_to(&g->mont, &e.x, &x);
    if (g->kind == CA_GROUP_EC) {
        if (ca_u256_cmp(&y, &g->p) >= 0) return 0;
        ca_wmont_to(&g->mont, &e.y, &y);
    }
    if (!ca_wgroup_is_valid(g, &e)) return 0;
    *r = e;
    return 1;
}

void ca_wgroup_decode(const ca_wgroup *g, uint64_t words[CA_WELEM_WORDS], const ca_welem *a)
{
    memset(words, 0, CA_WELEM_WORDS * sizeof(uint64_t));
    if (g->kind == CA_GROUP_EC && a->inf) {
        words[8] = 1;
        return;
    }
    ca_u256 x, y;
    ca_wmont_from(&g->mont, &x, &a->x);
    memcpy(words, x.w, sizeof(x.w));
    if (g->kind == CA_GROUP_EC) {
        ca_wmont_from(&g->mont, &y, &a->y);
        memcpy(words + 4, y.w, sizeof(y.w));
    }
}

int ca_wgroup_lift_x(const ca_wgroup *g, ca_welem *r, const ca_u256 *x)
{
    if (g->kind != CA_GROUP_EC || ca_u256_cmp(x, &g->p) >= 0) return 0;
    ca_welem e;
    memset(&e, 0, sizeof(e));
    ca_wmont_to(&g->mont, &e.x, x);
    ca_u256 rhs;
    ec_rhs(g, &rhs, &e.x);
    if (!fsqrt(g, &e.y, &rhs)) return 0;
    /* Canonical choice: the smaller of y and p - y. */
    ca_u256 y, ny;
    ca_wmont_from(&g->mont, &y, &e.y);
    ca_u256_sub(&ny, &g->p, &y);
    if (!cw_is_zero(&y) && ca_u256_cmp(&ny, &y) < 0) fneg(g, &e.y, &e.y);
    *r = e;
    return 1;
}

static void random_residue(const ca_wgroup *g, ca_u256 *r, ca_rng *rng)
{
    ca_u256 v;
    for (int i = 0; i < 4; i++) v.w[i] = ca_rng_next(rng);
    ca_u256_divmod(&v, &g->p, NULL, r);
}

void ca_wgroup_random_element(const ca_wgroup *g, ca_welem *r, uint64_t seed)
{
    ca_rng rng;
    ca_rng_seed(&rng, seed);
    if (g->kind == CA_GROUP_ZP) {
        ca_u256 v;
        do {
            random_residue(g, &v, &rng);
        } while (cw_is_zero(&v));
        memset(r, 0, sizeof(*r));
        ca_wmont_to(&g->mont, &r->x, &v);
        return;
    }
    for (;;) {
        ca_u256 x;
        random_residue(g, &x, &rng);
        if (ca_wgroup_lift_x(g, r, &x)) {
            if (ca_rng_next(&rng) & 1) ca_wgroup_inv(g, r, r);
            return;
        }
    }
}

ca_status ca_wgroup_find_generator(const ca_wgroup *g, ca_welem *gen, uint64_t seed,
                                   const ca_wfactorization *fact)
{
    if (cw_is_zero(&g->order)) {
        ca_set_error("the subgroup order is unknown");
        return CA_ERR_INVALID;
    }
    ca_wfactorization own;
    if (!fact) {
        ca_status rc = ca_u256_factorize(&g->order, &own);
        if (rc != CA_OK) return rc;
        fact = &own;
    }
    if (!fact->complete) return CA_ERR_LIMIT;
    ca_rng rng;
    ca_rng_seed(&rng, ca_seed_or_random(seed));
    for (int tries = 0; tries < 1000; tries++) {
        ca_welem cand, t;
        ca_wgroup_random_element(g, &cand, ca_rng_next(&rng));
        if (!cw_is_zero(&g->cofactor)) ca_wgroup_mul(g, &cand, &cand, &g->cofactor);
        if (ca_wgroup_is_identity(g, &cand)) continue;
        ca_wgroup_mul(g, &t, &cand, &g->order);
        if (!ca_wgroup_is_identity(g, &t)) continue;
        int ok = 1;
        for (unsigned i = 0; i < fact->count && ok; i++) {
            ca_u256 sub;
            ca_u256_divmod(&g->order, &fact->f[i].p, &sub, NULL);
            ca_wgroup_mul(g, &t, &cand, &sub);
            if (ca_wgroup_is_identity(g, &t)) ok = 0;
        }
        if (ok) {
            *gen = cand;
            return CA_OK;
        }
    }
    ca_set_error("no element of order n found (is the order or cofactor right?)");
    return CA_ERR_NOT_FOUND;
}

void ca_wgroup_format(const ca_wgroup *g, const ca_welem *a, char *buf, size_t len)
{
    uint64_t w[CA_WELEM_WORDS];
    ca_wgroup_decode(g, w, a);
    char xs[CA_U256_DEC_LEN];
    ca_u256 x = {{w[0], w[1], w[2], w[3]}}, y = {{w[4], w[5], w[6], w[7]}};
    ca_u256_format(&x, xs, sizeof(xs));
    if (g->kind == CA_GROUP_ZP) {
        snprintf(buf, len, "%s", xs);
    } else if (w[8]) {
        snprintf(buf, len, "O");
    } else {
        char ys[CA_U256_DEC_LEN];
        ca_u256_format(&y, ys, sizeof(ys));
        snprintf(buf, len, "(%s, %s)", xs, ys);
    }
}
