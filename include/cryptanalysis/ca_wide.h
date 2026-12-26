/*
 * ca_wide.h - multi-precision groups and solvers up to 2^256.
 *
 * The core of the library (ca_group, ca_elem and the solvers in ca_rho.h,
 * ca_bsgs.h, ...) works on 64-bit primes and orders.  This header adds a
 * parallel "wide" layer for primes, group orders and scalars up to 2^256:
 *
 *   - ca_u256: a 256-bit unsigned integer (four little-endian 64-bit limbs)
 *     with exact arithmetic, parsing/formatting, primality and factoring.
 *   - ca_wmont: Montgomery arithmetic modulo an odd modulus below 2^256.
 *   - ca_wgroup / ca_welem: subgroups of (Z/pZ)^* and of E(F_p) for short
 *     Weierstrass curves over primes p < 2^256.
 *   - Solvers: BSGS and kangaroo on an interval [lo, lo + width] anywhere
 *     below 2^256 (width < 2^64), Pollard rho in a prime-order subgroup of
 *     order q < 2^64, and Pohlig-Hellman over a group order up to 2^256
 *     (every prime factor below 2^64), with exact CRT.
 *
 * Every discrete-log search is still bounded by the square root of what it
 * searches, so the searched quantity (interval width, prime factor) stays
 * below 2^64.  What may be 256 bits wide is everything around it: the
 * field, the points, the group order, the offset of the interval and the
 * answer.  Every solver verifies its answer before returning it.
 *
 * The 64-bit layer is unchanged and remains the fast path for p < 2^64;
 * nothing here touches its types, ABI or checkpoint formats.
 */
#ifndef CA_WIDE_H
#define CA_WIDE_H

#include "ca_types.h"
#include "ca_group.h"
#include "ca_bsgs.h"
#include "ca_kangaroo.h"
#include "ca_rho.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---- 256-bit unsigned integers ----------------------------------------- */

typedef struct ca_u256 {
    uint64_t w[4]; /* little-endian limbs: value = w[0] + w[1] 2^64 + ... */
} ca_u256;

/* Large enough for the decimal form of 2^256 - 1 (78 digits) and a NUL. */
#define CA_U256_DEC_LEN 80
/* "0x" + 64 hex digits + NUL. */
#define CA_U256_HEX_LEN 68

CA_API void ca_u256_from_u64(ca_u256 *r, uint64_t v);
/* 1 if a fits in 64 bits (and stores it), else 0. */
CA_API int ca_u256_to_u64(const ca_u256 *a, uint64_t *v);
CA_API int ca_u256_is_zero(const ca_u256 *a);
CA_API int ca_u256_cmp(const ca_u256 *a, const ca_u256 *b); /* -1, 0, 1 */
CA_API unsigned ca_u256_bits(const ca_u256 *a);             /* 0 for zero */
/* r = a + b; returns the carry out (0 or 1). */
CA_API uint64_t ca_u256_add(ca_u256 *r, const ca_u256 *a, const ca_u256 *b);
/* r = a - b; returns the borrow out (0 or 1). */
CA_API uint64_t ca_u256_sub(ca_u256 *r, const ca_u256 *a, const ca_u256 *b);
/* r = a * b; returns 1 on overflow past 2^256 (r is then the low 256 bits). */
CA_API int ca_u256_mul(ca_u256 *r, const ca_u256 *a, const ca_u256 *b);
/* q = a / b, rem = a % b (either may be NULL).  b must be nonzero. */
CA_API ca_status ca_u256_divmod(const ca_u256 *a, const ca_u256 *b, ca_u256 *q, ca_u256 *rem);
/* r = a * b mod m and r = a^e mod m for any m > 0 (exact, any parity). */
CA_API ca_status ca_u256_mulmod(ca_u256 *r, const ca_u256 *a, const ca_u256 *b, const ca_u256 *m);
CA_API ca_status ca_u256_powmod(ca_u256 *r, const ca_u256 *a, const ca_u256 *e, const ca_u256 *m);
/* r = a^-1 mod m; CA_ERR_NOT_FOUND when gcd(a, m) != 1. */
CA_API ca_status ca_u256_invmod(ca_u256 *r, const ca_u256 *a, const ca_u256 *m);
CA_API void ca_u256_gcd(ca_u256 *r, const ca_u256 *a, const ca_u256 *b);

/* Parse decimal or 0x-prefixed hexadecimal; CA_ERR_INVALID on a malformed
 * string or a value of 2^256 or more. */
CA_API ca_status ca_u256_parse(ca_u256 *r, const char *s);
CA_API void ca_u256_format(const ca_u256 *a, char *buf, size_t len);     /* decimal */
CA_API void ca_u256_format_hex(const ca_u256 *a, char *buf, size_t len); /* 0x... */

/* Miller-Rabin with the first 13 prime bases: exact below
 * 3317044064679887385961981 (psi_13).  Above that the 13 bases and 12 more
 * fixed prime bases give a probabilistic answer; a composite that passes
 * all 25 has not been found and would be reported prime. */
CA_API int ca_u256_is_prime(const ca_u256 *n);

/* ---- factorisation ------------------------------------------------------ */

#define CA_WMAX_FACTORS 64

typedef struct ca_wfactor {
    ca_u256 p;
    unsigned e;
} ca_wfactor;

typedef struct ca_wfactorization {
    ca_wfactor f[CA_WMAX_FACTORS];
    unsigned count;
    /* 1 when every f[i].p is prime (probable prime above psi_13) and the
     * product of the f[i].p^e is n; 0 when the last entry is a composite
     * cofactor that trial division and Pollard-Brent rho could not split
     * within their budget. */
    int complete;
} ca_wfactorization;

/* Trial division up to 2^20, then Pollard-Brent rho (a budget of about 2^22
 * steps per cofactor, so prime factors to roughly 2^40 are found within a
 * few seconds).  An
 * incomplete result is CA_ERR_LIMIT with the partial factorisation filled
 * in; callers that know the factorisation pass it to the solvers instead. */
CA_API ca_status ca_u256_factorize(const ca_u256 *n, ca_wfactorization *out);

/* ---- Montgomery arithmetic modulo an odd m < 2^256 ---------------------- */

typedef struct ca_wmont {
    ca_u256 m;   /* odd modulus */
    ca_u256 r2;  /* R^2 mod m, R = 2^256 */
    ca_u256 one; /* R mod m (Montgomery form of 1) */
    uint64_t n0; /* -m^-1 mod 2^64 */
} ca_wmont;

CA_API ca_status ca_wmont_init(ca_wmont *ctx, const ca_u256 *m);
CA_API void ca_wmont_to(const ca_wmont *ctx, ca_u256 *r, const ca_u256 *a); /* a < m */
CA_API void ca_wmont_from(const ca_wmont *ctx, ca_u256 *r, const ca_u256 *a);
CA_API void ca_wmont_mul(const ca_wmont *ctx, ca_u256 *r, const ca_u256 *a, const ca_u256 *b);
CA_API void ca_wmont_add(const ca_wmont *ctx, ca_u256 *r, const ca_u256 *a, const ca_u256 *b);
CA_API void ca_wmont_sub(const ca_wmont *ctx, ca_u256 *r, const ca_u256 *a, const ca_u256 *b);
/* r = a^e (both in Montgomery form, e an ordinary integer). */
CA_API void ca_wmont_pow(const ca_wmont *ctx, ca_u256 *r, const ca_u256 *a, const ca_u256 *e);
/* r = a^-1 for prime m (Fermat); a must be nonzero mod m. */
CA_API void ca_wmont_inv(const ca_wmont *ctx, ca_u256 *r, const ca_u256 *a);

/* ---- groups ------------------------------------------------------------- */

/* An element.  Coordinates are kept in Montgomery form; use
 * ca_wgroup_encode / ca_wgroup_decode for canonical values.  For (Z/pZ)^*
 * only x is used. */
typedef struct ca_welem {
    ca_u256 x, y;
    uint64_t inf; /* E(F_p): 1 for the point at infinity */
} ca_welem;

/* Canonical public form of an element: x[4], y[4], inf (9 words). */
#define CA_WELEM_WORDS 9

typedef struct ca_wgroup {
    ca_group_kind kind; /* CA_GROUP_ZP or CA_GROUP_EC */
    ca_u256 p;          /* field characteristic / modulus */
    ca_u256 a, b;       /* curve coefficients (EC), canonical */
    ca_u256 order;      /* order of the subgroup of interest; 0 = unknown */
    ca_u256 cofactor;   /* (#E or p-1) / order when known, else 0 */
    ca_wmont mont;
    ca_u256 a_mont, b_mont;
} ca_wgroup;

/* Subgroup of order `order` of (Z/pZ)^* (NULL or 0 => p - 1).  p must be an
 * odd prime below 2^256 and order must divide p - 1. */
CA_API ca_status ca_wgroup_zp_init(ca_wgroup *g, const ca_u256 *p, const ca_u256 *order);

/* Subgroup of order `order` (NULL or 0 => unknown) of E(F_p):
 * y^2 = x^3 + a x + b, p an odd prime > 3 below 2^256, nonsingular.  There
 * is no point counting at this size: pass the order (and cofactor) of the
 * subgroup you work in. */
CA_API ca_status ca_wgroup_ec_init(ca_wgroup *g, const ca_u256 *p, const ca_u256 *a,
                                   const ca_u256 *b, const ca_u256 *order);

CA_API void ca_wgroup_identity(const ca_wgroup *g, ca_welem *r);
CA_API int ca_wgroup_is_identity(const ca_wgroup *g, const ca_welem *a);
CA_API int ca_wgroup_equal(const ca_wgroup *g, const ca_welem *a, const ca_welem *b);
CA_API void ca_wgroup_op(const ca_wgroup *g, ca_welem *r, const ca_welem *a, const ca_welem *b);
CA_API void ca_wgroup_dbl(const ca_wgroup *g, ca_welem *r, const ca_welem *a);
CA_API void ca_wgroup_inv(const ca_wgroup *g, ca_welem *r, const ca_welem *a);
/* r = k * a (additive notation; a^k in (Z/pZ)^*), any k < 2^256. */
CA_API void ca_wgroup_mul(const ca_wgroup *g, ca_welem *r, const ca_welem *a, const ca_u256 *k);
CA_API void ca_wgroup_mul_u64(const ca_wgroup *g, ca_welem *r, const ca_welem *a, uint64_t k);
/* Hash of the element (equal elements hash equal). */
CA_API uint64_t ca_wgroup_hash(const ca_wgroup *g, const ca_welem *a);
/* Membership in the curve / nonzero residue class (not the subgroup). */
CA_API int ca_wgroup_is_valid(const ca_wgroup *g, const ca_welem *a);
/* words: x[4], y[4], inf.  encode returns 1 on success (valid element). */
CA_API int ca_wgroup_encode(const ca_wgroup *g, ca_welem *r, const uint64_t words[CA_WELEM_WORDS]);
CA_API void ca_wgroup_decode(const ca_wgroup *g, uint64_t words[CA_WELEM_WORDS], const ca_welem *a);
/* Point with this x (y chosen as the smaller root), 1 on success. */
CA_API int ca_wgroup_lift_x(const ca_wgroup *g, ca_welem *r, const ca_u256 *x);
/* Deterministic pseudo-random point / residue. */
CA_API void ca_wgroup_random_element(const ca_wgroup *g, ca_welem *r, uint64_t seed);
/* An element of exact order g->order (multiplied by g->cofactor when it is
 * known).  fact is the factorisation of g->order, or NULL to compute it. */
CA_API ca_status ca_wgroup_find_generator(const ca_wgroup *g, ca_welem *gen, uint64_t seed,
                                          const ca_wfactorization *fact);
/* "x" or "(x, y)" or "O", decimal. */
CA_API void ca_wgroup_format(const ca_wgroup *g, const ca_welem *a, char *buf, size_t len);

/* ---- solvers ------------------------------------------------------------ */

/* x in [lo, lo + width] with x * base == target, by baby-step giant-step.
 * params may be NULL (table of ceil(sqrt(width + 1)) baby steps). */
CA_API ca_status ca_wbsgs_solve(const ca_wgroup *g, const ca_welem *base, const ca_welem *target,
                                const ca_u256 *lo, uint64_t width, const ca_bsgs_params *params,
                                ca_u256 *x, ca_stats *st);

/* The same interval by van Oorschot-Wiener kangaroos (~2 sqrt(width) ops,
 * small memory).  params may be NULL. */
CA_API ca_status ca_wkangaroo_solve(const ca_wgroup *g, const ca_welem *base,
                                    const ca_welem *target, const ca_u256 *lo, uint64_t width,
                                    const ca_kangaroo_params *params, ca_u256 *x, ca_stats *st);

/* x mod q with x * base == target, where base has prime order q < 2^64, by
 * an r-adding Pollard rho walk with distinguished points (~1.25 sqrt(q)
 * ops).  params may be NULL; threads and negation_map are ignored. */
CA_API ca_status ca_wrho_solve(const ca_wgroup *g, const ca_welem *base, const ca_welem *target,
                               uint64_t q, const ca_rho_params *params, uint64_t *x, ca_stats *st);

/* The same search when the prime subgroup order q is wider than 2^64
 * (q < 2^256): the walk scalars and the answer are ca_u256.  q must be at
 * least 2 and the target must lie in <base>; the answer is verified by a
 * scalar multiplication before it is returned.  The per-step cost is the
 * same as ca_wrho_solve's, so a run is practical only while 1.25 sqrt(q)
 * field operations fit the budget: this is the reference solver for
 * 100-160-bit stepping-stone curves (for example the ecdlp.live curve125
 * challenge, q ~ 2^123) and the cross-check for the GPU wide rho. */
CA_API ca_status ca_wrho_solve_u256(const ca_wgroup *g, const ca_welem *base,
                                    const ca_welem *target, const ca_u256 *q,
                                    const ca_rho_params *params, ca_u256 *x, ca_stats *st);

typedef struct ca_wdlog_params {
    /* prime factors up to this use BSGS, larger ones rho (0 => 2^36) */
    uint64_t bsgs_max_prime;
    ca_bsgs_params bsgs;
    ca_rho_params rho;
} ca_wdlog_params;

CA_API void ca_wdlog_params_default(ca_wdlog_params *p);

/* x mod order with x * base == target by Pohlig-Hellman: base must have
 * order `order` (NULL => g->order), every prime factor of which must be
 * below 2^64.  fact is its factorisation, or NULL to factor it here.
 * CA_ERR_UNSUPPORTED if a prime factor is 2^64 or more. */
CA_API ca_status ca_wpohlig_hellman(const ca_wgroup *g, const ca_welem *base,
                                    const ca_welem *target, const ca_u256 *order,
                                    const ca_wfactorization *fact, const ca_wdlog_params *params,
                                    ca_u256 *x, ca_stats *st);

/* Convenience: Pohlig-Hellman over g->order with default parameters. */
CA_API ca_status ca_wdlog(const ca_wgroup *g, const ca_welem *base, const ca_welem *target,
                          ca_u256 *x, ca_stats *st);

#ifdef __cplusplus
}
#endif

#endif /* CA_WIDE_H */
