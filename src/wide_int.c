/*
 * wide_int.c - 256-bit unsigned integers, Montgomery arithmetic modulo an
 * odd m < 2^256, primality and factorisation (see ca_wide.h).
 *
 * Exact arithmetic throughout: products are formed in 512 bits and reduced
 * by long division, so mulmod / powmod / invmod work for any modulus, odd or
 * even.  The Montgomery routines (CIOS, four limbs) are the fast path for
 * odd moduli and carry the extra word that p >= 2^255 needs.
 */
#include <stdlib.h>
#include <string.h>

#include "ca_internal.h"
#include "wide_internal.h"

/* ---- basic operations --------------------------------------------------- */

void ca_u256_from_u64(ca_u256 *r, uint64_t v)
{
    cw_zero(r);
    r->w[0] = v;
}

int ca_u256_to_u64(const ca_u256 *a, uint64_t *v)
{
    if (!cw_fits_u64(a)) return 0;
    if (v) *v = a->w[0];
    return 1;
}

int ca_u256_is_zero(const ca_u256 *a) { return cw_is_zero(a); }

int ca_u256_cmp(const ca_u256 *a, const ca_u256 *b)
{
    for (int i = 3; i >= 0; i--) {
        if (a->w[i] != b->w[i]) return a->w[i] < b->w[i] ? -1 : 1;
    }
    return 0;
}

unsigned ca_u256_bits(const ca_u256 *a)
{
    for (int i = 3; i >= 0; i--) {
        if (a->w[i]) return (unsigned)(64 * i + 64 - __builtin_clzll(a->w[i]));
    }
    return 0;
}

uint64_t ca_u256_add(ca_u256 *r, const ca_u256 *a, const ca_u256 *b)
{
    uint64_t carry = 0;
    for (int i = 0; i < 4; i++) {
        ca_u128 s = (ca_u128)a->w[i] + b->w[i] + carry;
        r->w[i] = (uint64_t)s;
        carry = (uint64_t)(s >> 64);
    }
    return carry;
}

uint64_t ca_u256_sub(ca_u256 *r, const ca_u256 *a, const ca_u256 *b)
{
    uint64_t borrow = 0;
    for (int i = 0; i < 4; i++) {
        uint64_t ai = a->w[i], bi = b->w[i];
        uint64_t d = ai - bi - borrow;
        borrow = (ai < bi) || (ai == bi && borrow) ? 1 : 0;
        r->w[i] = d;
    }
    return borrow;
}

/* 512-bit product, little-endian limbs. */
static void cw_mul_full(uint64_t out[8], const ca_u256 *a, const ca_u256 *b)
{
    memset(out, 0, 8 * sizeof(uint64_t));
    for (int i = 0; i < 4; i++) {
        uint64_t carry = 0;
        for (int j = 0; j < 4; j++) {
            ca_u128 t = (ca_u128)a->w[i] * b->w[j] + out[i + j] + carry;
            out[i + j] = (uint64_t)t;
            carry = (uint64_t)(t >> 64);
        }
        out[i + 4] = carry;
    }
}

int ca_u256_mul(ca_u256 *r, const ca_u256 *a, const ca_u256 *b)
{
    uint64_t t[8];
    cw_mul_full(t, a, b);
    memcpy(r->w, t, sizeof(r->w));
    return (t[4] | t[5] | t[6] | t[7]) != 0;
}

uint64_t ca_wide_divmod_u64(ca_u256 *q, const ca_u256 *a, uint64_t d)
{
    if (d == 0) { /* precondition d > 0; keep the output defined regardless */
        if (q) cw_zero(q);
        return 0;
    }
    ca_u128 rem = 0;
    ca_u256 out;
    for (int i = 3; i >= 0; i--) {
        ca_u128 cur = (rem << 64) | a->w[i];
        out.w[i] = (uint64_t)(cur / d);
        rem = cur % d;
    }
    if (q) *q = out;
    return (uint64_t)rem;
}

/* rem = value mod m for a little-endian value of `limbs` limbs, by binary
 * long division (the remainder may need a 257th bit while it is formed). */
static void cw_mod_limbs(ca_u256 *rem, const uint64_t *value, int limbs, const ca_u256 *m)
{
    ca_u256 r;
    cw_zero(&r);
    for (int i = limbs - 1; i >= 0; i--) {
        for (int bit = 63; bit >= 0; bit--) {
            uint64_t top = r.w[3] >> 63;
            r.w[3] = (r.w[3] << 1) | (r.w[2] >> 63);
            r.w[2] = (r.w[2] << 1) | (r.w[1] >> 63);
            r.w[1] = (r.w[1] << 1) | (r.w[0] >> 63);
            r.w[0] = (r.w[0] << 1) | ((value[i] >> bit) & 1);
            if (top || ca_u256_cmp(&r, m) >= 0) ca_u256_sub(&r, &r, m);
        }
    }
    *rem = r;
}

ca_status ca_u256_mulmod(ca_u256 *r, const ca_u256 *a, const ca_u256 *b, const ca_u256 *m)
{
    if (cw_is_zero(m)) return CA_ERR_INVALID;
    uint64_t t[8];
    cw_mul_full(t, a, b);
    cw_mod_limbs(r, t, 8, m);
    return CA_OK;
}

ca_status ca_u256_powmod(ca_u256 *r, const ca_u256 *a, const ca_u256 *e, const ca_u256 *m)
{
    if (cw_is_zero(m)) return CA_ERR_INVALID;
    if (m->w[0] & 1) {
        ca_wmont ctx;
        if (ca_wmont_init(&ctx, m) == CA_OK) {
            ca_u256 am, base;
            cw_mod_limbs(&base, a->w, 4, m);
            ca_wmont_to(&ctx, &am, &base);
            ca_wmont_pow(&ctx, &am, &am, e);
            ca_wmont_from(&ctx, r, &am);
            return CA_OK;
        }
    }
    ca_u256 acc, base;
    ca_u256_from_u64(&acc, 1);
    cw_mod_limbs(&acc, acc.w, 4, m); /* 1 mod m (0 when m == 1) */
    cw_mod_limbs(&base, a->w, 4, m);
    for (int bit = (int)ca_u256_bits(e) - 1; bit >= 0; bit--) {
        ca_u256_mulmod(&acc, &acc, &acc, m);
        if ((e->w[bit / 64] >> (bit % 64)) & 1) ca_u256_mulmod(&acc, &acc, &base, m);
    }
    *r = acc;
    return CA_OK;
}

static unsigned cw_ctz(const ca_u256 *a)
{
    for (int i = 0; i < 4; i++) {
        if (a->w[i]) return (unsigned)(64 * i + __builtin_ctzll(a->w[i]));
    }
    return 256;
}

static void cw_shr(ca_u256 *a, unsigned k)
{
    while (k >= 64) {
        a->w[0] = a->w[1];
        a->w[1] = a->w[2];
        a->w[2] = a->w[3];
        a->w[3] = 0;
        k -= 64;
    }
    if (k) {
        a->w[0] = (a->w[0] >> k) | (a->w[1] << (64 - k));
        a->w[1] = (a->w[1] >> k) | (a->w[2] << (64 - k));
        a->w[2] = (a->w[2] >> k) | (a->w[3] << (64 - k));
        a->w[3] >>= k;
    }
}

static void cw_shl(ca_u256 *a, unsigned k)
{
    while (k >= 64) {
        a->w[3] = a->w[2];
        a->w[2] = a->w[1];
        a->w[1] = a->w[0];
        a->w[0] = 0;
        k -= 64;
    }
    if (k) {
        a->w[3] = (a->w[3] << k) | (a->w[2] >> (64 - k));
        a->w[2] = (a->w[2] << k) | (a->w[1] >> (64 - k));
        a->w[1] = (a->w[1] << k) | (a->w[0] >> (64 - k));
        a->w[0] <<= k;
    }
}

ca_status ca_u256_divmod(const ca_u256 *a, const ca_u256 *b, ca_u256 *q, ca_u256 *rem)
{
    if (cw_is_zero(b)) return CA_ERR_INVALID;
    if (cw_fits_u64(b)) {
        uint64_t r64 = ca_wide_divmod_u64(q, a, b->w[0]);
        if (rem) ca_u256_from_u64(rem, r64);
        return CA_OK;
    }
    ca_u256 quo = {{0}}, r = *a;
    int bit = (int)ca_u256_bits(a) - (int)ca_u256_bits(b);
    if (bit >= 0) {
        /* Only the possible quotient bits need a compare and subtract.
         * The initial shift aligns the leading bits and cannot overflow. */
        ca_u256 divisor = *b;
        cw_shl(&divisor, (unsigned)bit);
        for (; bit >= 0; bit--) {
            if (ca_u256_cmp(&r, &divisor) >= 0) {
                ca_u256_sub(&r, &r, &divisor);
                quo.w[bit / 64] |= UINT64_C(1) << (bit % 64);
            }
            cw_shr(&divisor, 1);
        }
    }
    if (q) *q = quo;
    if (rem) *rem = r;
    return CA_OK;
}

void ca_u256_gcd(ca_u256 *r, const ca_u256 *a, const ca_u256 *b)
{
    /* Binary (Stein) gcd: shifts and subtractions only. */
    ca_u256 x = *a, y = *b;
    if (cw_is_zero(&x)) {
        *r = y;
        return;
    }
    if (cw_is_zero(&y)) {
        *r = x;
        return;
    }
    unsigned zx = cw_ctz(&x), zy = cw_ctz(&y), shift = zx < zy ? zx : zy;
    cw_shr(&x, zx);
    cw_shr(&y, zy);
    for (;;) { /* x and y odd */
        int c = ca_u256_cmp(&x, &y);
        if (c == 0) break;
        if (c > 0) {
            ca_u256_sub(&x, &x, &y);
            cw_shr(&x, cw_ctz(&x));
        } else {
            ca_u256_sub(&y, &y, &x);
            cw_shr(&y, cw_ctz(&y));
        }
    }
    cw_shl(&x, shift);
    *r = x;
}

ca_status ca_u256_invmod(ca_u256 *r, const ca_u256 *a, const ca_u256 *m)
{
    if (cw_is_zero(m)) return CA_ERR_INVALID;
    /* Extended Euclid with the Bezout coefficient of a kept in [0, m). */
    ca_u256 r0 = *m, r1, s0, s1;
    ca_u256_divmod(a, m, NULL, &r1);
    cw_zero(&s0);
    ca_u256_from_u64(&s1, 1);
    cw_mod_limbs(&s1, s1.w, 4, m);
    while (!cw_is_zero(&r1)) {
        ca_u256 q, rem, qs, s2;
        ca_u256_divmod(&r0, &r1, &q, &rem);
        ca_u256_mulmod(&qs, &q, &s1, m);
        if (ca_u256_sub(&s2, &s0, &qs)) ca_u256_add(&s2, &s2, m); /* s0 - q s1 mod m */
        r0 = r1;
        r1 = rem;
        s0 = s1;
        s1 = s2;
    }
    ca_u256 one;
    ca_u256_from_u64(&one, 1);
    if (ca_u256_cmp(&r0, &one) != 0) return CA_ERR_NOT_FOUND;
    *r = s0;
    return CA_OK;
}

/* ---- parsing and formatting --------------------------------------------- */

ca_status ca_u256_parse(ca_u256 *r, const char *s)
{
    if (!s || !*s) return CA_ERR_INVALID;
    ca_u256 v;
    cw_zero(&v);
    int hex = s[0] == '0' && (s[1] == 'x' || s[1] == 'X');
    const char *p = hex ? s + 2 : s;
    if (!*p) return CA_ERR_INVALID;
    for (; *p; p++) {
        unsigned d;
        char c = *p;
        if (c >= '0' && c <= '9') {
            d = (unsigned)(c - '0');
        } else if (hex && c >= 'a' && c <= 'f') {
            d = (unsigned)(c - 'a' + 10);
        } else if (hex && c >= 'A' && c <= 'F') {
            d = (unsigned)(c - 'A' + 10);
        } else {
            return CA_ERR_INVALID;
        }
        if (cw_mul_u64(&v, &v, hex ? 16 : 10)) return CA_ERR_INVALID;
        if (cw_add_u64(&v, &v, d)) return CA_ERR_INVALID;
    }
    *r = v;
    return CA_OK;
}

void ca_u256_format(const ca_u256 *a, char *buf, size_t len)
{
    if (!buf || len == 0) return;
    char tmp[CA_U256_DEC_LEN];
    size_t n = 0;
    ca_u256 v = *a;
    do {
        uint64_t chunk = ca_wide_divmod_u64(&v, &v, UINT64_C(10000000000000000000));
        int more = !cw_is_zero(&v);
        for (int i = 0; i < 19 && (more || chunk); i++) {
            tmp[n++] = (char)('0' + chunk % 10);
            chunk /= 10;
        }
    } while (!cw_is_zero(&v));
    if (n == 0) tmp[n++] = '0';
    size_t out = n < len - 1 ? n : len - 1;
    for (size_t i = 0; i < out; i++) buf[i] = tmp[n - 1 - i];
    buf[out] = '\0';
}

void ca_u256_format_hex(const ca_u256 *a, char *buf, size_t len)
{
    if (!buf || len == 0) return;
    static const char digits[] = "0123456789abcdef";
    char tmp[CA_U256_HEX_LEN];
    size_t n = 0;
    tmp[n++] = '0';
    tmp[n++] = 'x';
    int started = 0;
    for (int i = 255; i >= 0; i -= 4) {
        unsigned d = (unsigned)((a->w[i / 64] >> (i % 64 - 3)) & 0xf);
        if (d || started || i == 3) {
            tmp[n++] = digits[d];
            started = 1;
        }
    }
    tmp[n] = '\0';
    size_t out = n < len - 1 ? n : len - 1;
    memcpy(buf, tmp, out);
    buf[out] = '\0';
}

/* ---- Montgomery arithmetic ---------------------------------------------- */

ca_status ca_wmont_init(ca_wmont *ctx, const ca_u256 *m)
{
    if (!(m->w[0] & 1) || ca_u256_bits(m) < 2) return CA_ERR_INVALID;
    ctx->m = *m;
    uint64_t inv = 1; /* Newton: inv = m^-1 mod 2^64 */
    for (int i = 0; i < 6; i++) inv *= 2 - m->w[0] * inv;
    ctx->n0 = (uint64_t)0 - inv;
    ca_u256 zero, rmod;
    cw_zero(&zero);
    ca_u256_sub(&rmod, &zero, m); /* 2^256 - m */
    ca_u256_divmod(&rmod, m, NULL, &ctx->one);
    ca_u256_mulmod(&ctx->r2, &ctx->one, &ctx->one, m);
    return CA_OK;
}

static void cw_cond_sub(const ca_wmont *ctx, ca_u256 *r, uint64_t carry)
{
    if (carry || ca_u256_cmp(r, &ctx->m) >= 0) ca_u256_sub(r, r, &ctx->m);
}

void ca_wmont_mul(const ca_wmont *ctx, ca_u256 *r, const ca_u256 *a, const ca_u256 *b)
{
    const uint64_t *m = ctx->m.w;
    uint64_t t[6] = {0, 0, 0, 0, 0, 0};
    for (int i = 0; i < 4; i++) {
        uint64_t carry = 0;
        for (int j = 0; j < 4; j++) {
            ca_u128 s = (ca_u128)a->w[j] * b->w[i] + t[j] + carry;
            t[j] = (uint64_t)s;
            carry = (uint64_t)(s >> 64);
        }
        ca_u128 s = (ca_u128)t[4] + carry;
        t[4] = (uint64_t)s;
        t[5] = (uint64_t)(s >> 64);
        uint64_t q = t[0] * ctx->n0;
        s = (ca_u128)q * m[0] + t[0];
        carry = (uint64_t)(s >> 64);
        for (int j = 1; j < 4; j++) {
            s = (ca_u128)q * m[j] + t[j] + carry;
            t[j - 1] = (uint64_t)s;
            carry = (uint64_t)(s >> 64);
        }
        s = (ca_u128)t[4] + carry;
        t[3] = (uint64_t)s;
        t[4] = t[5] + (uint64_t)(s >> 64);
    }
    ca_u256 out = {{t[0], t[1], t[2], t[3]}};
    cw_cond_sub(ctx, &out, t[4]);
    *r = out;
}

void ca_wmont_to(const ca_wmont *ctx, ca_u256 *r, const ca_u256 *a)
{
    ca_wmont_mul(ctx, r, a, &ctx->r2);
}

void ca_wmont_from(const ca_wmont *ctx, ca_u256 *r, const ca_u256 *a)
{
    ca_u256 one;
    ca_u256_from_u64(&one, 1);
    ca_wmont_mul(ctx, r, a, &one);
}

void ca_wmont_add(const ca_wmont *ctx, ca_u256 *r, const ca_u256 *a, const ca_u256 *b)
{
    uint64_t c = ca_u256_add(r, a, b);
    cw_cond_sub(ctx, r, c);
}

void ca_wmont_sub(const ca_wmont *ctx, ca_u256 *r, const ca_u256 *a, const ca_u256 *b)
{
    if (ca_u256_sub(r, a, b)) ca_u256_add(r, r, &ctx->m);
}

void ca_wmont_pow(const ca_wmont *ctx, ca_u256 *r, const ca_u256 *a, const ca_u256 *e)
{
    ca_u256 acc = ctx->one, base = *a;
    for (int bit = (int)ca_u256_bits(e) - 1; bit >= 0; bit--) {
        ca_wmont_mul(ctx, &acc, &acc, &acc);
        if ((e->w[bit / 64] >> (bit % 64)) & 1) ca_wmont_mul(ctx, &acc, &acc, &base);
    }
    *r = acc;
}

void ca_wmont_inv(const ca_wmont *ctx, ca_u256 *r, const ca_u256 *a)
{
    ca_u256 e, two;
    ca_u256_from_u64(&two, 2);
    ca_u256_sub(&e, &ctx->m, &two);
    ca_wmont_pow(ctx, r, a, &e);
}

/* ---- primality ---------------------------------------------------------- */

static const uint64_t cw_mr_bases[25] = {2,  3,  5,  7,  11, 13, 17, 19, 23, 29, 31, 37, 41,
                                         43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97};

int ca_u256_is_prime(const ca_u256 *n)
{
    uint64_t small;
    if (ca_u256_to_u64(n, &small)) return ca_is_prime(small);
    if (!(n->w[0] & 1)) return 0;
    for (size_t i = 0; i < 25; i++) {
        if (ca_wide_divmod_u64(NULL, n, cw_mr_bases[i]) == 0) return 0;
    }
    ca_wmont ctx;
    if (ca_wmont_init(&ctx, n) != CA_OK) return 0;
    ca_u256 one, nm1, d;
    ca_u256_from_u64(&one, 1);
    ca_u256_sub(&nm1, n, &one);
    d = nm1;
    unsigned s = 0;
    while (!(d.w[0] & 1)) {
        d.w[0] = (d.w[0] >> 1) | (d.w[1] << 63);
        d.w[1] = (d.w[1] >> 1) | (d.w[2] << 63);
        d.w[2] = (d.w[2] >> 1) | (d.w[3] << 63);
        d.w[3] >>= 1;
        s++;
    }
    ca_u256 minus_one; /* Montgomery form of n - 1 */
    ca_u256_sub(&minus_one, n, &ctx.one);
    /* psi_13 = 3317044064679887385961981 < 2^82: the 13 bases suffice below it. */
    static const ca_u256 psi13 = {{UINT64_C(0x51adc5b22410a5fd), UINT64_C(0x2be69), 0, 0}};
    size_t nbases = ca_u256_cmp(n, &psi13) < 0 ? 13 : 25;
    for (size_t i = 0; i < nbases; i++) {
        ca_u256 a, x;
        ca_u256_from_u64(&a, cw_mr_bases[i]);
        ca_wmont_to(&ctx, &x, &a);
        ca_wmont_pow(&ctx, &x, &x, &d);
        if (cw_eq(&x, &ctx.one) || cw_eq(&x, &minus_one)) continue;
        int witness = 1;
        for (unsigned r = 1; r < s; r++) {
            ca_wmont_mul(&ctx, &x, &x, &x);
            if (cw_eq(&x, &minus_one)) {
                witness = 0;
                break;
            }
        }
        if (witness) return 0;
    }
    return 1;
}

/* ---- factorisation ------------------------------------------------------ */

static int cw_fact_add(ca_wfactorization *out, const ca_u256 *p, unsigned e)
{
    for (unsigned i = 0; i < out->count; i++) {
        if (cw_eq(&out->f[i].p, p)) {
            out->f[i].e += e;
            return 1;
        }
    }
    if (out->count >= CA_WMAX_FACTORS) return 0;
    out->f[out->count].p = *p;
    out->f[out->count].e = e;
    out->count++;
    return 1;
}

/* One nontrivial factor of the odd composite n (> 2^64), or 0. */
static int cw_pollard_brent(const ca_u256 *n, ca_u256 *factor, uint64_t budget)
{
    ca_wmont ctx;
    if (ca_wmont_init(&ctx, n) != CA_OK) return 0;
    ca_u256 one;
    ca_u256_from_u64(&one, 1);
    uint64_t spent = 0;
    for (uint64_t c0 = 1; c0 <= 4 && spent < budget; c0++) {
        ca_u256 c, y, x, q, ys, gcd;
        ca_u256_from_u64(&c, c0);
        ca_wmont_to(&ctx, &c, &c);
        ca_u256_from_u64(&y, 2 + c0);
        ca_wmont_to(&ctx, &y, &y);
        q = ctx.one;
        uint64_t r = 1, steps = 0;
        const uint64_t batch = 256;
        int done = 0;
        while (!done && spent + steps < budget) {
            x = y;
            for (uint64_t i = 0; i < r; i++) {
                ca_wmont_mul(&ctx, &y, &y, &y);
                ca_wmont_add(&ctx, &y, &y, &c);
            }
            for (uint64_t k = 0; k < r && !done; k += batch) {
                ys = y;
                uint64_t lim = r - k < batch ? r - k : batch;
                for (uint64_t i = 0; i < lim; i++) {
                    ca_wmont_mul(&ctx, &y, &y, &y);
                    ca_wmont_add(&ctx, &y, &y, &c);
                    ca_u256 diff;
                    ca_wmont_sub(&ctx, &diff, &x, &y);
                    ca_wmont_mul(&ctx, &q, &q, &diff);
                }
                steps += lim;
                ca_u256_gcd(&gcd, &q, n);
                if (ca_u256_cmp(&gcd, &one) != 0) done = 1;
            }
            r *= 2;
        }
        spent += steps;
        if (!done) continue;
        if (cw_eq(&gcd, n)) { /* backtrack one step at a time */
            do {
                ca_wmont_mul(&ctx, &ys, &ys, &ys);
                ca_wmont_add(&ctx, &ys, &ys, &c);
                ca_u256 diff;
                ca_wmont_sub(&ctx, &diff, &x, &ys);
                ca_u256_gcd(&gcd, &diff, n);
            } while (ca_u256_cmp(&gcd, &one) == 0);
        }
        if (!cw_eq(&gcd, n) && ca_u256_cmp(&gcd, &one) != 0) {
            *factor = gcd;
            return 1;
        }
    }
    return 0;
}

static ca_status cw_factor_rec(const ca_u256 *n, ca_wfactorization *out, uint64_t budget, int depth)
{
    uint64_t small;
    ca_u256 one;
    ca_u256_from_u64(&one, 1);
    if (ca_u256_cmp(n, &one) <= 0) return CA_OK;
    if (ca_u256_to_u64(n, &small)) {
        ca_factorization f;
        ca_status rc = ca_factorize(small, &f);
        if (rc != CA_OK) return rc;
        for (unsigned i = 0; i < f.count; i++) {
            ca_u256 p;
            ca_u256_from_u64(&p, f.f[i].p);
            if (!cw_fact_add(out, &p, f.f[i].e)) return CA_ERR_LIMIT;
        }
        return CA_OK;
    }
    if (ca_u256_is_prime(n)) return cw_fact_add(out, n, 1) ? CA_OK : CA_ERR_LIMIT;
    ca_u256 d;
    cw_zero(&d);
    /* cw_pollard_brent writes a proper factor 1 < d < n on success; the
     * explicit nonzero check keeps the divide below defined for any input. */
    if (depth > 64 || !cw_pollard_brent(n, &d, budget) || cw_is_zero(&d)) {
        cw_fact_add(out, n, 1);
        out->complete = 0;
        return CA_ERR_LIMIT;
    }
    ca_u256 rest;
    cw_zero(&rest);
    if (ca_u256_divmod(n, &d, &rest, NULL) != CA_OK) return CA_ERR_INTERNAL; /* d > 1 here */
    ca_status rc = cw_factor_rec(&d, out, budget, depth + 1);
    ca_status rc2 = cw_factor_rec(&rest, out, budget, depth + 1);
    return rc != CA_OK ? rc : rc2;
}

ca_status ca_u256_factorize(const ca_u256 *n, ca_wfactorization *out)
{
    memset(out, 0, sizeof(*out));
    out->complete = 1;
    if (cw_is_zero(n)) {
        out->complete = 0;
        return CA_ERR_INVALID;
    }
    ca_u256 m = *n;
    /* Trial division by every prime below 2^20. */
    enum { TRIAL_BOUND = 1 << 20, TRIAL_CAP = 82100 };
    uint32_t *primes = malloc(TRIAL_CAP * sizeof(uint32_t));
    if (!primes) return CA_ERR_NOMEM;
    size_t np = ca_sieve_primes(TRIAL_BOUND, primes, TRIAL_CAP);
    for (size_t i = 0; i < np && !cw_fits_u64(&m); i++) {
        unsigned e = 0;
        ca_u256 q;
        while (ca_wide_divmod_u64(&q, &m, primes[i]) == 0) {
            m = q;
            e++;
        }
        if (e) {
            ca_u256 p;
            ca_u256_from_u64(&p, primes[i]);
            if (!cw_fact_add(out, &p, e)) {
                free(primes);
                out->complete = 0;
                return CA_ERR_LIMIT;
            }
        }
    }
    free(primes);
    ca_status rc = cw_factor_rec(&m, out, UINT64_C(1) << 22, 0);
    /* Sort by prime, ascending (insertion sort: at most 64 entries). */
    for (unsigned i = 1; i < out->count; i++) {
        ca_wfactor key = out->f[i];
        unsigned j = i;
        while (j > 0 && ca_u256_cmp(&out->f[j - 1].p, &key.p) > 0) {
            out->f[j] = out->f[j - 1];
            j--;
        }
        out->f[j] = key;
    }
    if (rc != CA_OK) out->complete = 0;
    return rc;
}
