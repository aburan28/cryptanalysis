/* Flat wide-FFI (caw_*) smoke/parity test.
 *
 * Exercises the uint64_t[4] / uint64_t[9] ABI the Python, Go and Rust
 * bindings call: it builds secp256k1 and a smooth 128-bit prime field
 * through caw_*, checks a known scalar multiple against the parsed
 * reference, solves an interval with BSGS and kangaroo, a prime subgroup
 * with rho, and a full smooth group with Pohlig-Hellman, and confirms the
 * 256-bit prime-order refusal. */
#include "test_fixtures.h"
#include "cryptanalysis/ca_wide.h"

static void parse(const char *s, uint64_t out[4]) { CHECK(caw_u256_parse(s, out) == CA_OK); }

static int eq4(const uint64_t a[4], const uint64_t b[4])
{
    return a[0] == b[0] && a[1] == b[1] && a[2] == b[2] && a[3] == b[3];
}

static void point(const char *xs, const char *ys, uint64_t out[9])
{
    parse(xs, out);
    parse(ys, out + 4);
    out[8] = 0;
}

int main(void)
{
    /* ---- secp256k1 through the flat ABI ---- */
    uint64_t p[4], n[4], a[4], b[4];
    parse("0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffefffffc2f", p);
    parse("0xfffffffffffffffffffffffffffffffebaaedce6af48a03bbfd25e8cd0364141", n);
    parse("0", a);
    parse("7", b);
    caw_ctx *k1 = caw_new_ec(p, a, b, n);
    CHECK(k1 != NULL);
    if (!k1) return 1;
    CHECK(caw_kind(k1) == 2);
    uint64_t got[4];
    caw_p(k1, got);
    CHECK(eq4(got, p));

    uint64_t G[9];
    point("0x79be667ef9dcbbac55a06295ce870b07029bfcdb2dce28d959f2815b16f81798",
          "0x483ada7726a3c4655da4fbfc0e1108a8fd17b448a68554199c47d08ffb10d4b8", G);
    CHECK(caw_validate(k1, G) == 1);

    /* [n] G = O */
    uint64_t Q[9], ident[9];
    CHECK(caw_mul(k1, Q, G, n) == CA_OK);
    CHECK(caw_identity(k1, ident) == CA_OK);
    CHECK(caw_is_identity(k1, Q) == 1);

    /* a known multiple matches the Python-computed point */
    uint64_t k[4], want[9];
    parse("0x8000000000000000000000000000000000000000000000000000000000003039", k);
    CHECK(caw_mul(k1, Q, G, k) == CA_OK);
    point("0xcdd1c738e14ebf6ca7b7aa795f5852110cf730f6553d425bfe53f14132052f1e",
          "0xc6803f23a50c13736a3c2ee340813e02590d8614930fa18e6985b70994469c63", want);
    CHECK(caw_equal(k1, Q, want) == 1);

    /* ---- interval solvers on a 2^20 window high in secp256k1 ---- */
    uint64_t lo[4], width = (UINT64_C(1) << 20), secret[4], x[4];
    parse("0x8000000000000000000000000000000000000000000000000000000000000000", lo); /* 2^255 */
    memcpy(secret, lo, sizeof(secret));
    secret[0] += 12345; /* 2^255 + 12345, no carry */
    uint64_t h[9];
    CHECK(caw_mul(k1, h, G, secret) == CA_OK);

    ca_ffi_options o;
    ca_ffi_options_default(&o);
    o.seed = 7;
    CHECK(caw_bsgs(k1, G, h, lo, width, &o, x, NULL) == CA_OK);
    CHECK(eq4(x, secret));
    CHECK(caw_kangaroo(k1, G, h, lo, width, &o, x, NULL) == CA_OK);
    CHECK(eq4(x, secret));

    /* a target outside [lo, lo+width] is not found */
    uint64_t below[4] = {lo[0] - 1, lo[1], lo[2], lo[3]};
    uint64_t hb[9];
    CHECK(caw_mul(k1, hb, G, below) == CA_OK);
    CHECK(caw_bsgs(k1, G, hb, lo, width, &o, x, NULL) == CA_ERR_NOT_FOUND);

    /* 256-bit prime order => Pohlig-Hellman unsupported */
    uint64_t sx[4] = {98765, 0, 0, 0}, hx[9];
    CHECK(caw_mul(k1, hx, G, sx) == CA_OK);
    CHECK(caw_dlog(k1, G, hx, &o, x, NULL) == CA_ERR_UNSUPPORTED);

    /* An operand that is not on the curve.  caw_is_identity and caw_equal are
     * predicates, so they must answer 0; they used to return CA_ERR_INVALID
     * through the DEC macro, which is 1 and so reads as "true" -- an off-curve
     * point reported itself as the identity and compared equal to everything. */
    {
        uint64_t off[9];
        memcpy(off, Q, sizeof(off));
        off[0] ^= 1; /* perturb one limb of x: almost surely off the curve */
        if (!caw_validate(k1, off)) {
            CHECK(caw_is_identity(k1, off) == 0);
            CHECK(caw_equal(k1, off, Q) == 0);
            CHECK(caw_equal(k1, Q, off) == 0);
            CHECK(caw_equal(k1, off, off) == 0);
        }
    }
    caw_free(k1);

    /* ---- rho in a 36-bit subgroup of a 256-bit curve ---- */
    /* supersingular y^2 = x^3 + x, p = 3 mod 4, so #E = p + 1 = q * cofactor */
    uint64_t rp[4];
    parse("0x94aaf57aa186dc269e3764ed6f34f6d5d78d5b841e30eecb3b73be612171f2db", rp);
    parse("1", a);
    parse("0", b);
    uint64_t q[4] = {61434260213ULL, 0, 0, 0};
    caw_ctx *rc = caw_new_ec(rp, a, b, q);
    CHECK(rc != NULL);
    if (!rc) return 1;
    /* cofactor = (p+1)/q, computed by the string parser for exactness */
    uint64_t cof[4];
    parse("1094574258600504798852734865166739594921539577173962445317405955564",
          cof); /* (p+1)/q, from Python */
    caw_set_order(rc, q, cof);
    uint64_t rG[9];
    CHECK(caw_find_generator(rc, rG, 9) == CA_OK);
    uint64_t rs[4] = {123456789ULL, 0, 0, 0}, rh[9], rx[4];
    CHECK(caw_mul(rc, rh, rG, rs) == CA_OK);
    ca_ffi_options ro;
    ca_ffi_options_default(&ro);
    ro.seed = 5;
    CHECK(caw_rho(rc, rG, rh, q[0], &ro, rx, NULL) == CA_OK);
    CHECK(eq4(rx, rs));
    caw_free(rc);

    /* ---- Pohlig-Hellman on a full smooth 128-bit prime field ---- */
    uint64_t zp[4];
    parse("0xd302d8d87fd531574118980354fb92bb", zp);
    caw_ctx *z = caw_new_zp(zp, NULL);
    CHECK(z != NULL);
    if (!z) return 1;
    uint64_t zg[9], zx[4];
    CHECK(caw_find_generator(z, zg, 5) == CA_OK);
    uint64_t zs[4];
    parse("123456789012345678901234567890", zs);
    uint64_t zh[9];
    CHECK(caw_mul(z, zh, zg, zs) == CA_OK);
    CHECK(caw_dlog(z, zg, zh, &o, zx, NULL) == CA_OK);
    CHECK(eq4(zx, zs));
    caw_free(z);

    /* ---- integer helpers ---- */
    uint64_t pr[4];
    parse("0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffefffffc2f", pr);
    CHECK(caw_u256_is_prime(pr) == 1);
    uint64_t comp[4];
    parse("0xffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff", comp);
    CHECK(caw_u256_is_prime(comp) == 0);
    char buf[80];
    caw_u256_format(zs, buf, sizeof(buf));
    CHECK(strcmp(buf, "123456789012345678901234567890") == 0);

    printf("wide FFI: secp256k1 mul/intervals, rho subgroup, PH on 128-bit Zp, helpers ok\n");
    TEST_MAIN_END();
}
