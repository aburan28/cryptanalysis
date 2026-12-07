/* wide_internal.h - helpers shared by the 256-bit layer (not public API). */
#ifndef CA_WIDE_INTERNAL_H
#define CA_WIDE_INTERNAL_H

#include "cryptanalysis/ca_wide.h"
#include "cryptanalysis/ca_modarith.h"

static inline void cw_zero(ca_u256 *r) { r->w[0] = r->w[1] = r->w[2] = r->w[3] = 0; }

static inline int cw_eq(const ca_u256 *a, const ca_u256 *b)
{
    return ((a->w[0] ^ b->w[0]) | (a->w[1] ^ b->w[1]) | (a->w[2] ^ b->w[2]) |
            (a->w[3] ^ b->w[3])) == 0;
}

static inline int cw_is_zero(const ca_u256 *a)
{
    return (a->w[0] | a->w[1] | a->w[2] | a->w[3]) == 0;
}

static inline int cw_fits_u64(const ca_u256 *a) { return (a->w[1] | a->w[2] | a->w[3]) == 0; }

/* Exact u256 by u64 division; returns the remainder.  d > 0. */
uint64_t ca_wide_divmod_u64(ca_u256 *q, const ca_u256 *a, uint64_t d);

/* a + b where b is a u64; returns carry. */
static inline uint64_t cw_add_u64(ca_u256 *r, const ca_u256 *a, uint64_t b)
{
    ca_u128 s = (ca_u128)a->w[0] + b;
    r->w[0] = (uint64_t)s;
    for (int i = 1; i < 4; i++) {
        s = (ca_u128)a->w[i] + (uint64_t)(s >> 64);
        r->w[i] = (uint64_t)s;
    }
    return (uint64_t)(s >> 64);
}

/* r = a * b (u64); returns the high word that overflowed. */
static inline uint64_t cw_mul_u64(ca_u256 *r, const ca_u256 *a, uint64_t b)
{
    uint64_t carry = 0;
    for (int i = 0; i < 4; i++) {
        ca_u128 t = (ca_u128)a->w[i] * b + carry;
        r->w[i] = (uint64_t)t;
        carry = (uint64_t)(t >> 64);
    }
    return carry;
}

/* Mix the four limbs of a residue into one well-spread 64-bit hash. */
static inline uint64_t cw_hash_limbs(const ca_u256 *a, uint64_t salt)
{
    uint64_t h = salt ^ UINT64_C(0x9e3779b97f4a7c15);
    for (int i = 0; i < 4; i++) {
        h ^= a->w[i];
        h *= UINT64_C(0xbf58476d1ce4e5b9);
        h ^= h >> 29;
    }
    h *= UINT64_C(0x94d049bb133111eb);
    return h ^ (h >> 32);
}

/* ---- E(F_p) internals --------------------------------------------------- */

/* Jacobian point (X / Z^2, Y / Z^3); Z = 0 is the point at infinity. */
typedef struct cw_jac {
    ca_u256 X, Y, Z;
} cw_jac;

void ca_wide_jac_from_affine(const ca_wgroup *g, cw_jac *r, const ca_welem *a);
void ca_wide_jac_dbl(const ca_wgroup *g, cw_jac *r, const cw_jac *a);
/* r = a + b with b affine (mixed addition). */
void ca_wide_jac_madd(const ca_wgroup *g, cw_jac *r, const cw_jac *a, const ca_welem *b);
void ca_wide_jac_to_affine(const ca_wgroup *g, ca_welem *r, const cw_jac *a);
/* Normalise n Jacobian points with one field inversion.  scratch holds
 * n field elements. */
void ca_wide_jac_batch_affine(const ca_wgroup *g, ca_welem *r, const cw_jac *a, size_t n,
                              ca_u256 *scratch);

/* r[i] = r[i] + m[i] for i < n with one field inversion (affine).  Entries
 * whose x coordinates coincide or that involve the identity fall back to
 * ca_wgroup_op.  scratch holds 2 n field elements. */
void ca_wide_batch_add(const ca_wgroup *g, ca_welem *r, const ca_welem *const *m, size_t n,
                       ca_u256 *scratch);

#endif
