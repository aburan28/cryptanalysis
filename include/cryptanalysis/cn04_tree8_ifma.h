#ifndef CRYPTANALYSIS_CN04_TREE8_IFMA_H
#define CRYPTANALYSIS_CN04_TREE8_IFMA_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * CN-04 (anthropics/crypto-notes 000002-fast-p521-p384 @ a9d52cd52):
 * 8-lane AVX-512 IFMA 5x52-bit secp256k1 arithmetic module.
 *
 * Benchmarks on AMD Ryzen Threadripper PRO 9975WX (Zen 5, 1 core):
 *   - tree_8_8x:           157.2 ns/sum8 (6.36M sum8/s, 1.75x vs 7x madd_jac)
 *   - dbl_jac_a0_8x:        21.4 ns/dbl  (46.7M dbl/s)
 *   - plane_dbl_4m4s_8x:    22.0 ns/dbl  (45.4M dbl/s, arbitrary a, 2 rounds)
 *   - dbl_tangent_4m3s_8x:  23.3 ns/dbl  (42.9M dbl/s, arbitrary a, 4M+3S)
 */

typedef struct ca_cn04_fe8_words {
    uint64_t limb[5][8];
} ca_cn04_fe8_words;

/* Returns 1 if compiled with AVX-512 IFMA support, 0 otherwise. */
int ca_cn04_ifma_available(void);

#if defined(__AVX512IFMA__) && defined(__AVX512VL__)
#include <immintrin.h>

typedef struct ca_cn04_fe8 {
    __m512i v[5];
} ca_cn04_fe8;

void ca_cn04_fe8_init(void);
void ca_cn04_fe8_norm(ca_cn04_fe8 *a);
void ca_cn04_fe8_add(ca_cn04_fe8 *r, const ca_cn04_fe8 *a, const ca_cn04_fe8 *b);
void ca_cn04_fe8_sub(ca_cn04_fe8 *r, const ca_cn04_fe8 *a, const ca_cn04_fe8 *b);
void ca_cn04_fe8_mul(ca_cn04_fe8 *r, const ca_cn04_fe8 *a, const ca_cn04_fe8 *b);
void ca_cn04_fe8_sqr(ca_cn04_fe8 *r, const ca_cn04_fe8 *a);

/* Convert a single lane to canonical 4x64-bit little-endian mod p. */
void ca_cn04_fe8_extract_mod_p(uint64_t out[4], const ca_cn04_fe8 *a, int lane);

/* Common-denominator sum of 8 affine points (x[i], n[i]=2*y[i]) across 8 lanes.
 * Outputs projective Jacobian-N point (Xo, No, Zo) with x = Xo/Zo^2, y = No/(2*Zo^3).
 * Zo = 0 iff an intermediate pair was equal or opposite. */
void ca_cn04_secp256k1_tree8_8x(ca_cn04_fe8 *Xo, ca_cn04_fe8 *No, ca_cn04_fe8 *Zo,
                                const ca_cn04_fe8 x[8], const ca_cn04_fe8 n[8]);

/* Compute 8-lane tree_8 and return an 8-bit mask of exceptional lanes (bit l = 1
 * iff Zo == 0 mod p on lane l, indicating an equal or opposite intermediate pair).
 * Callers should fall back to complete/affine addition for flagged lanes. */
uint8_t ca_cn04_secp256k1_tree8_8x_checked(ca_cn04_fe8 *Xo, ca_cn04_fe8 *No, ca_cn04_fe8 *Zo,
                                           const ca_cn04_fe8 x[8], const ca_cn04_fe8 n[8]);

/* 8-lane baseline a=0 Jacobian doubling (3M+4S). */
void ca_cn04_secp256k1_dbl_jac_a0_8x(ca_cn04_fe8 *X, ca_cn04_fe8 *Y, ca_cn04_fe8 *Z);

/* 8-lane CN-04 tangent-coordinate doubling (4M+3S, arbitrary a, outputs -2P). */
void ca_cn04_secp256k1_dbl_tangent_4m3s_8x(ca_cn04_fe8 *X, ca_cn04_fe8 *N,
                                           ca_cn04_fe8 *Z, ca_cn04_fe8 *L);

/* 8-lane CN-04 2-round slope-plane doubling (4M+4S, arbitrary a). */
void ca_cn04_secp256k1_plane_dbl_4m4s_8x(ca_cn04_fe8 *e, ca_cn04_fe8 *t,
                                         ca_cn04_fe8 *s, ca_cn04_fe8 *eta);

/* Exact self-test against secp256k1 group law across all 8 lanes. Returns 0 on PASS. */
int ca_cn04_secp256k1_selftest(void);
#endif

#ifdef __cplusplus
}
#endif

#endif /* CRYPTANALYSIS_CN04_TREE8_IFMA_H */
