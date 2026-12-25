#include "cryptanalysis/cn04_tree8_ifma.h"

#include <stdio.h>
#include <string.h>

#if defined(__AVX512IFMA__) && defined(__AVX512VL__)
static const uint64_t MASK52 = (1ULL << 52) - 1;

static void load_fe8_all(ca_cn04_fe8 *r, const uint64_t w64[4]) {
    uint64_t l[5] = {
        w64[0] & MASK52,
        ((w64[0] >> 52) | (w64[1] << 12)) & MASK52,
        ((w64[1] >> 40) | (w64[2] << 24)) & MASK52,
        ((w64[2] >> 28) | (w64[3] << 36)) & MASK52,
        w64[3] >> 16
    };
    for (int i = 0; i < 5; i++) r->v[i] = _mm512_set1_epi64((long long)l[i]);
}

static int test_tree8(void) {
    const uint64_t pts_x[8][4] = {
        {0x59F2815B16F81798ULL, 0x029BFCDB2DCE28D9ULL, 0x55A06295CE870B07ULL, 0x79BE667EF9DCBBACULL},
        {0xABAC09B95C709EE5ULL, 0x5C778E4B8CEF3CA7ULL, 0x3045406E95C07CD8ULL, 0xC6047F9441ED7D6DULL},
        {0x8601F113BCE036F9ULL, 0xB531C845836F99B0ULL, 0x49344F85F89D5229ULL, 0xF9308A019258C310ULL},
        {0x74FA94ABE8C4CD13ULL, 0xCC6C13900EE07584ULL, 0x581E4904930B1404ULL, 0xE493DBF1C10D80F3ULL},
        {0xCBA8D569B240EFE4ULL, 0xE88B84BDDC619AB7ULL, 0x55B4A7250A5C5128ULL, 0x2F8BDE4D1A072093ULL},
        {0x2F057A1460297556ULL, 0x82F6472F8568A18BULL, 0x20453A14355235D3ULL, 0xFFF97BD5755EEEA4ULL},
        {0xE92BDDEDCAC4F9BCULL, 0x3D419B7E0330E39CULL, 0xA398F365F2EA7A0EULL, 0x5CBDF0646E5DB4EAULL},
        {0x67784EF3E10A2A01ULL, 0x0A1BDD05E5AF888AULL, 0xAFF3843FB70F3C2FULL, 0x2F01E5E15CCA351DULL},
    };
    const uint64_t pts_y[8][4] = {
        {0x9C47D08FFB10D4B8ULL, 0xFD17B448A6855419ULL, 0x5DA4FBFC0E1108A8ULL, 0x483ADA7726A3C465ULL},
        {0x236431A950CFE52AULL, 0xF7F632653266D0E1ULL, 0xA3C58419466CEAEEULL, 0x1AE168FEA63DC339ULL},
        {0x6CB9FD7584B8E672ULL, 0x6500A99934C2231BULL, 0x0FE337E62A37F356ULL, 0x388F7B0F632DE814ULL},
        {0xCFE97BDC47739922ULL, 0xD967AE33BFBDFE40ULL, 0x5642E2098EA51448ULL, 0x51ED993EA0D455B7ULL},
        {0xDCA87D3AA6AC62D6ULL, 0xF788271BAB0D6840ULL, 0xD4DBA9DDA6C9C426ULL, 0xD8AC222636E5E3D6ULL},
        {0x3C870C36B075F297ULL, 0xDE80F0F6518FE4A0ULL, 0xF3BE96017F45C560ULL, 0xAE12777AACFBB620ULL},
        {0xA5082628087264DAULL, 0xA813D0B813FDE7B5ULL, 0xA3178D6D861A54DBULL, 0x6AEBCA40BA255960ULL},
        {0xB5DA2CB76CBDE904ULL, 0xC2E213D6BA5B7617ULL, 0x293D082A132D13B4ULL, 0x5C4DA8A741539949ULL},
    };
    const uint64_t exp_36x[4] = {0x0C899DA20F0198F9ULL, 0x5D5FEFE3388F85D9ULL, 0x0B56C563E3E5E67AULL, 0xE0392CFA338AAF2FULL};
    const uint64_t exp_36y[4] = {0xDFD6E3F50E7DA3ACULL, 0xBB5B10F4BD8AA51EULL, 0xEE7A347A5E4681F9ULL, 0x76D458642A2C93ADULL};
    ca_cn04_fe8 x[8], n[8], Xo, No, Zo;
    for (int i = 0; i < 8; i++) {
        load_fe8_all(&x[i], pts_x[i]);
        ca_cn04_fe8 y;
        load_fe8_all(&y, pts_y[i]);
        ca_cn04_fe8_add(&n[i], &y, &y);
    }
    uint8_t bad = ca_cn04_secp256k1_tree8_8x_checked(&Xo, &No, &Zo, x, n);
    if (bad != 0) {
        fprintf(stderr, "tree8_8x_checked unexpectedly flagged mask=0x%02x\n", bad);
        return -4;
    }
    /* Verify projective equality with 36*G across ALL 8 lanes */
    ca_cn04_fe8 ex, ey, en, Z2, Z3, rx, rn;
    load_fe8_all(&ex, exp_36x);
    load_fe8_all(&ey, exp_36y);
    ca_cn04_fe8_add(&en, &ey, &ey);
    ca_cn04_fe8_sqr(&Z2, &Zo);
    ca_cn04_fe8_mul(&Z3, &Z2, &Zo);
    ca_cn04_fe8_mul(&rx, &ex, &Z2);
    ca_cn04_fe8_mul(&rn, &en, &Z3);
    for (int lane = 0; lane < 8; lane++) {
        uint64_t z0[4], xo[4], no[4], rxo[4], rno[4];
        ca_cn04_fe8_extract_mod_p(z0, &Zo, lane);
        if ((z0[0] | z0[1] | z0[2] | z0[3]) == 0) {
            fprintf(stderr, "tree8 produced Z=0 on lane %d\n", lane);
            return -1;
        }
        ca_cn04_fe8_extract_mod_p(xo, &Xo, lane);
        ca_cn04_fe8_extract_mod_p(rxo, &rx, lane);
        if (memcmp(xo, rxo, sizeof(xo)) != 0) {
            fprintf(stderr, "tree8 X mismatch on lane %d\n", lane);
            return -2;
        }
        ca_cn04_fe8_extract_mod_p(no, &No, lane);
        ca_cn04_fe8_extract_mod_p(rno, &rn, lane);
        if (memcmp(no, rno, sizeof(no)) != 0) {
            fprintf(stderr, "tree8 N mismatch on lane %d\n", lane);
            return -3;
        }
    }
    /* Inject P1 = P0 (equal x-coordinate) on lane 3 only and verify mask == 0x08 */
    __mmask8 m3 = (__mmask8)(1u << 3);
    for (int i = 0; i < 5; i++) {
        x[1].v[i] = _mm512_mask_blend_epi64(m3, x[1].v[i], x[0].v[i]);
    }
    bad = ca_cn04_secp256k1_tree8_8x_checked(&Xo, &No, &Zo, x, n);
    if (bad != (1u << 3)) {
        fprintf(stderr, "tree8_8x_checked expected mask=0x08 for injected P0.x=P1.x on lane 3, got 0x%02x\n", bad);
        return -5;
    }
    return 0;
}
#endif

int main(void) {
    if (!ca_cn04_ifma_available()) {
        printf("SKIP: AVX-512 IFMA not enabled\n");
        return 0;
    }
#if defined(__AVX512IFMA__) && defined(__AVX512VL__)
    int rc = ca_cn04_secp256k1_selftest();
    if (rc != 0) {
        fprintf(stderr, "FAIL: ca_cn04_secp256k1_selftest rc=%d\n", rc);
        return 1;
    }
    if (test_tree8() != 0) return 1;
    printf("PASS: ca_cn04_secp256k1_selftest + tree8_8x + tree8_8x_checked (mask=0x08)\n");
#endif
    return 0;
}
