/* Known-answer tests for the 256-bit layer (ca_wide.h).
 *
 *  - ca_u256 edge cases (the bulk differential test against Python lives
 *    outside the suite; these pin the boundaries).
 *  - Curve arithmetic checked against points computed independently in
 *    Python (secp256k1 and P-256 multiples), and against the 64-bit layer on
 *    a 61-bit curve.
 *  - Pohlig-Hellman over full 128-, 192- and 256-bit groups: (Z/pZ)^* with
 *    p - 1 smooth, and supersingular curves y^2 = x^3 + x over p = 3 mod 4,
 *    whose order is exactly p + 1 (smooth by construction).
 *  - BSGS and kangaroo on 2^32-wide intervals placed high in secp256k1 and
 *    P-256, and rho in a 36-bit prime subgroup of a 256-bit curve.
 *  - Refusals: a 256-bit prime order (unsupported), a target outside the
 *    interval, malformed input.
 * Every planted secret must come back exactly. */
#include "test_fixtures.h"
#include "cryptanalysis/ca_wide.h"

static ca_u256 U(const char *s)
{
    ca_u256 v;
    int rc = ca_u256_parse(&v, s);
    if (rc != CA_OK) {
        fprintf(stderr, "bad constant %s\n", s);
        ca_test_failures++;
        memset(&v, 0, sizeof(v));
    }
    return v;
}

static int ueq(const ca_u256 *a, const ca_u256 *b) { return ca_u256_cmp(a, b) == 0; }

static void check_point(const ca_wgroup *g, const ca_welem *P, const char *x, const char *y)
{
    uint64_t w[CA_WELEM_WORDS];
    ca_wgroup_decode(g, w, P);
    ca_u256 px = {{w[0], w[1], w[2], w[3]}}, py = {{w[4], w[5], w[6], w[7]}};
    ca_u256 ex = U(x), ey = U(y);
    CHECK(w[8] == 0);
    CHECK(ueq(&px, &ex));
    CHECK(ueq(&py, &ey));
}

static void make_point(const ca_wgroup *g, ca_welem *P, const char *x, const char *y)
{
    ca_u256 px = U(x), py = U(y);
    uint64_t w[CA_WELEM_WORDS] = {px.w[0], px.w[1], px.w[2], px.w[3], py.w[0],
                                  py.w[1], py.w[2], py.w[3], 0};
    CHECK(ca_wgroup_encode(g, P, w));
}

/* ---- integers -------------------------------------------------------------- */

static void test_u256(void)
{
    ca_u256 max = U("0xffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff");
    char buf[CA_U256_DEC_LEN];
    ca_u256_format(&max, buf, sizeof(buf));
    CHECK(
        strcmp(buf,
               "115792089237316195423570985008687907853269984665640564039457584007913129639935") ==
        0);
    ca_u256 v;
    CHECK(ca_u256_parse(&v, buf) == CA_OK && ueq(&v, &max));
    CHECK(
        ca_u256_parse(
            &v, "115792089237316195423570985008687907853269984665640564039457584007913129639936") ==
        CA_ERR_INVALID); /* 2^256 */
    CHECK(ca_u256_parse(&v, "") == CA_ERR_INVALID);
    CHECK(ca_u256_parse(&v, "12a") == CA_ERR_INVALID);
    CHECK(ca_u256_parse(&v, "-5") == CA_ERR_INVALID);
    CHECK(ca_u256_bits(&max) == 256);
    ca_u256 one, r;
    ca_u256_from_u64(&one, 1);
    CHECK(ca_u256_add(&r, &max, &one) == 1 && ca_u256_is_zero(&r));
    CHECK(ca_u256_mul(&r, &max, &max) == 1);
    /* Division across quotient limbs and with outputs aliasing the inputs. */
    ca_u256 dividend = max, divisor = U("0x10000000000000001");
    ca_u256 expected_q = U("0xffffffffffffffff0000000000000000ffffffffffffffff");
    CHECK(ca_u256_divmod(&dividend, &divisor, &dividend, &divisor) == CA_OK);
    CHECK(ueq(&dividend, &expected_q) && ca_u256_is_zero(&divisor));
    dividend = max;
    divisor = U("0x10000000000000000");
    expected_q = U("0xffffffffffffffffffffffffffffffffffffffffffffffff");
    ca_u256 expected_r = U("0xffffffffffffffff");
    CHECK(ca_u256_divmod(&dividend, &divisor, &dividend, &divisor) == CA_OK);
    CHECK(ueq(&dividend, &expected_q) && ueq(&divisor, &expected_r));
    CHECK(ca_u256_divmod(&one, &max, NULL, &r) == CA_OK && ueq(&r, &one));
    CHECK(ca_u256_divmod(&max, &max, &r, NULL) == CA_OK && ueq(&r, &one));
    /* Primality at the deterministic boundary and above. */
    ca_u256 psi12 = U("318665857834031151167461"), psi13 = U("3317044064679887385961981");
    CHECK(!ca_u256_is_prime(&psi12));
    CHECK(!ca_u256_is_prime(&psi13));
    ca_u256 p25519 = U("0x7fffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffed");
    ca_u256 k1p = U("0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffefffffc2f");
    CHECK(ca_u256_is_prime(&p25519));
    CHECK(ca_u256_is_prime(&k1p));
    CHECK(!ca_u256_is_prime(&max));
    /* Inverse and CRT-style arithmetic modulo an even 256-bit modulus. */
    ca_u256 m = U("0x8000000000000000000000000000000000000000000000000000000000000000"), a, ai, t;
    a = U("0x123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef1");
    CHECK(ca_u256_invmod(&ai, &a, &m) == CA_OK);
    CHECK(ca_u256_mulmod(&t, &a, &ai, &m) == CA_OK && ueq(&t, &one));
    CHECK(ca_u256_invmod(&ai, &m, &a) == CA_OK);
    CHECK(ca_u256_mulmod(&t, &m, &ai, &a) == CA_OK && ueq(&t, &one));
    ca_u256 two;
    ca_u256_from_u64(&two, 2);
    CHECK(ca_u256_invmod(&ai, &two, &m) == CA_ERR_NOT_FOUND);
    /* Factorisation: a 256-bit smooth number comes back complete. */
    ca_u256 pm1 = U("0x8893d745fce5f9558344d51d5c0e82bd969eb23f5ca9544f2593e598111eee6a");
    ca_wfactorization f;
    CHECK(ca_u256_factorize(&pm1, &f) == CA_OK && f.complete);
    ca_u256 prod = one;
    for (unsigned i = 0; i < f.count; i++) {
        CHECK(ca_u256_is_prime(&f.f[i].p));
        for (unsigned e = 0; e < f.f[i].e; e++) ca_u256_mul(&prod, &prod, &f.f[i].p);
    }
    CHECK(ueq(&prod, &pm1));
    printf("u256: boundaries, primality, inverse mod 2^255, factorisation ok\n");
}

/* ---- curve arithmetic against independent values ------------------------- */

static const char *K1_P = "0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffefffffc2f";
static const char *K1_N = "0xfffffffffffffffffffffffffffffffebaaedce6af48a03bbfd25e8cd0364141";
static const char *K1_GX = "0x79be667ef9dcbbac55a06295ce870b07029bfcdb2dce28d959f2815b16f81798";
static const char *K1_GY = "0x483ada7726a3c4655da4fbfc0e1108a8fd17b448a68554199c47d08ffb10d4b8";
static const char *P256_P = "0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff";
static const char *P256_A = "0xffffffff00000001000000000000000000000000fffffffffffffffffffffffc";
static const char *P256_B = "0x5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b";
static const char *P256_N = "0xffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551";
static const char *P256_GX = "0x6b17d1f2e12c4247f8bce6e563a440f277037d812deb33a0f4a13945d898c296";
static const char *P256_GY = "0x4fe342e2fe1a7f9b8ee7eb4a7c0f9e162bce33576b315ececbb6406837bf51f5";

static void k1_group(ca_wgroup *g, ca_welem *G)
{
    ca_u256 p = U(K1_P), a, b = U("7"), n = U(K1_N);
    ca_u256_from_u64(&a, 0);
    CHECK(ca_wgroup_ec_init(g, &p, &a, &b, &n) == CA_OK);
    ca_u256_from_u64(&g->cofactor, 1);
    make_point(g, G, K1_GX, K1_GY);
}

static void p256_group(ca_wgroup *g, ca_welem *G)
{
    ca_u256 p = U(P256_P), a = U(P256_A), b = U(P256_B), n = U(P256_N);
    CHECK(ca_wgroup_ec_init(g, &p, &a, &b, &n) == CA_OK);
    ca_u256_from_u64(&g->cofactor, 1);
    make_point(g, G, P256_GX, P256_GY);
}

static void test_curve_arithmetic(void)
{
    ca_wgroup g;
    ca_welem G, Q, R;
    k1_group(&g, &G);
    CHECK(ca_wgroup_is_valid(&g, &G));
    ca_wgroup_mul(&g, &Q, &G, &g.order);
    CHECK(ca_wgroup_is_identity(&g, &Q));
    ca_u256 k = U("0x8000000000000000000000000000000000000000000000000000000000003039");
    ca_wgroup_mul(&g, &Q, &G, &k);
    check_point(&g, &Q, "0xcdd1c738e14ebf6ca7b7aa795f5852110cf730f6553d425bfe53f14132052f1e",
                "0xc6803f23a50c13736a3c2ee340813e02590d8614930fa18e6985b70994469c63");
    k = U("0x123456789abcdef0123456789abcdef");
    ca_wgroup_mul(&g, &Q, &G, &k);
    check_point(&g, &Q, "0x58e7e5314d5ac609228be043bd0af8fa463fd38b2398a71867c0d9f2e186a339",
                "0x24c0b58d14919a9fdb2698c6ae9d24868e7646dd06c30997eb3ceb4c0ea37bdd");
    /* (n - 1) G = -G, and the affine and Jacobian paths agree. */
    ca_u256 one, nm1;
    ca_u256_from_u64(&one, 1);
    ca_u256_sub(&nm1, &g.order, &one);
    ca_wgroup_mul(&g, &Q, &G, &nm1);
    ca_wgroup_inv(&g, &R, &G);
    CHECK(ca_wgroup_equal(&g, &Q, &R));
    ca_wgroup_op(&g, &R, &Q, &G);
    CHECK(ca_wgroup_is_identity(&g, &R));
    ca_welem acc;
    ca_wgroup_identity(&g, &acc);
    for (int i = 0; i < 37; i++) ca_wgroup_op(&g, &acc, &acc, &G);
    ca_wgroup_mul_u64(&g, &R, &G, 37);
    CHECK(ca_wgroup_equal(&g, &acc, &R));
    /* lift_x recovers G up to sign; an off-curve point is rejected. */
    ca_u256 gx = U(K1_GX);
    CHECK(ca_wgroup_lift_x(&g, &R, &gx));
    ca_wgroup_inv(&g, &Q, &R);
    CHECK(ca_wgroup_equal(&g, &R, &G) || ca_wgroup_equal(&g, &Q, &G));
    uint64_t w[CA_WELEM_WORDS];
    ca_wgroup_decode(&g, w, &G);
    w[4] ^= 1;
    CHECK(!ca_wgroup_encode(&g, &R, w));

    p256_group(&g, &G);
    CHECK(ca_wgroup_is_valid(&g, &G));
    ca_wgroup_mul(&g, &Q, &G, &g.order);
    CHECK(ca_wgroup_is_identity(&g, &Q));
    k = U("0x100000000000000000000000000000000000000000000000007");
    ca_wgroup_mul(&g, &Q, &G, &k);
    check_point(&g, &Q, "0x1f5fdf215a2e0024c854a1e5f9674efed40e5395b529d09c1719f44dae3aad05",
                "0xdaea4b301d9a15b0af06fc59ebff00d25e0d8c0fc53b318afd114e7342d5dcf6");
    printf("curve arithmetic: secp256k1 and P-256 multiples match Python\n");
}

/* The wide and 64-bit layers agree on a curve both can hold. */
static void test_agrees_with_narrow(void)
{
    const uint64_t p = UINT64_C(2305843009213693951), b = 7;
    const uint64_t order = UINT64_C(53624256071278747);
    ca_group ng;
    CHECK(ca_group_ec_init(&ng, p, 0, b, order) == CA_OK);
    ng.cofactor = 43;
    ca_elem nG, nQ;
    CHECK(ca_group_find_generator(&ng, &nG, 1) == CA_OK);
    ca_wgroup wg;
    ca_u256 wp, wa, wb, wo;
    ca_u256_from_u64(&wp, p);
    ca_u256_from_u64(&wa, 0);
    ca_u256_from_u64(&wb, b);
    ca_u256_from_u64(&wo, order);
    CHECK(ca_wgroup_ec_init(&wg, &wp, &wa, &wb, &wo) == CA_OK);
    uint64_t words[4];
    ca_group_decode(&ng, words, &nG);
    uint64_t ww[CA_WELEM_WORDS] = {words[0], 0, 0, 0, words[1], 0, 0, 0, 0};
    ca_welem wG, wQ;
    CHECK(ca_wgroup_encode(&wg, &wG, ww));
    ca_rng rng;
    ca_rng_seed(&rng, 61);
    for (int i = 0; i < 32; i++) {
        uint64_t k = ca_rng_next(&rng) % order;
        ca_group_mul(&ng, &nQ, &nG, k, NULL);
        ca_wgroup_mul_u64(&wg, &wQ, &wG, k);
        ca_group_decode(&ng, words, &nQ);
        ca_wgroup_decode(&wg, ww, &wQ);
        CHECK(ww[0] == words[0] && ww[4] == words[1] && ww[8] == words[2]);
        CHECK(ww[1] == 0 && ww[2] == 0 && ww[3] == 0);
    }
    printf("wide and 64-bit layers agree on a 61-bit curve\n");
}

/* ---- Pohlig-Hellman over full 128-256-bit groups ------------------------- */

static void ph_secrets(const ca_wgroup *g, const ca_welem *gen, const ca_wfactorization *f,
                       uint64_t seed, const char *label)
{
    ca_rng rng;
    ca_rng_seed(&rng, seed);
    ca_u256 one, nm1;
    ca_u256_from_u64(&one, 1);
    ca_u256_sub(&nm1, &g->order, &one);
    ca_u256 secrets[3];
    secrets[0] = nm1;
    for (int k = 1; k < 3; k++) {
        ca_u256 v;
        for (int i = 0; i < 4; i++) v.w[i] = ca_rng_next(&rng);
        ca_u256_divmod(&v, &g->order, NULL, &secrets[k]);
    }
    for (int k = 0; k < 3; k++) {
        ca_welem h;
        ca_wgroup_mul(g, &h, gen, &secrets[k]);
        ca_u256 x;
        ca_stats st = {0};
        CHECK(ca_wpohlig_hellman(g, gen, &h, NULL, f, NULL, &x, &st) == CA_OK);
        CHECK(ueq(&x, &secrets[k]));
    }
    printf("%-44s order %3u bits: Pohlig-Hellman ok\n", label, ca_u256_bits(&g->order));
}

static void test_zp_full(void)
{
    const char *ps[3] = {"0xd302d8d87fd531574118980354fb92bb",
                         "0xa441a78e8136981b467fc38949713ca83eb1d3b3de5e0dcf",
                         "0x8893d745fce5f9558344d51d5c0e82bd969eb23f5ca9544f2593e598111eee6b"};
    for (int i = 0; i < 3; i++) {
        ca_u256 p = U(ps[i]);
        CHECK(ca_u256_is_prime(&p));
        ca_wgroup g;
        CHECK(ca_wgroup_zp_init(&g, &p, NULL) == CA_OK);
        ca_wfactorization f;
        CHECK(ca_u256_factorize(&g.order, &f) == CA_OK && f.complete);
        ca_welem gen;
        CHECK(ca_wgroup_find_generator(&g, &gen, 5, &f) == CA_OK);
        char label[64];
        snprintf(label, sizeof(label), "(Z/pZ)^* full group, p of %u bits", ca_u256_bits(&p));
        ph_secrets(&g, &gen, &f, 100 + (uint64_t)i, label);
        /* ca_wdlog factors the order itself. */
        ca_welem h;
        ca_u256 s = U("123456789012345678901234567890"), x;
        ca_wgroup_mul(&g, &h, &gen, &s);
        CHECK(ca_wdlog(&g, &gen, &h, &x, NULL) == CA_OK && ueq(&x, &s));
    }
}

static void test_supersingular_full(void)
{
    const char *ps[3] = {"0x93c0af789c0d3f367be2e2177879e20b",
                         "0x8fa6479c447afc39e1cc0097871437abe6cae25edc4b83a3",
                         "0x9a0b4ba232211106450eadbd105b7712c95a218f28c7f46250449b6b0e8dc1eb"};
    for (int i = 0; i < 3; i++) {
        ca_u256 p = U(ps[i]), one, a, b, n;
        CHECK(ca_u256_is_prime(&p) && (p.w[0] & 3) == 3);
        ca_u256_from_u64(&one, 1);
        ca_u256_from_u64(&a, 1);
        ca_u256_from_u64(&b, 0);
        ca_u256_add(&n, &p, &one); /* #E = p + 1 for y^2 = x^3 + x, p = 3 mod 4 */
        ca_wgroup g;
        CHECK(ca_wgroup_ec_init(&g, &p, &a, &b, &n) == CA_OK);
        ca_wfactorization f;
        CHECK(ca_u256_factorize(&n, &f) == CA_OK && f.complete);
        /* E(F_p) = Z/(p+1) or Z/2 x Z/((p+1)/2): take an element of maximal
         * order and solve in <P>. */
        ca_welem P;
        ca_wgroup_random_element(&g, &P, 7);
        ca_welem t;
        ca_wgroup_mul(&g, &t, &P, &n);
        CHECK(ca_wgroup_is_identity(&g, &t)); /* the order is right */
        ca_u256 half;
        ca_u256_divmod(&n, &(ca_u256){{2, 0, 0, 0}}, &half, NULL);
        ca_wgroup_mul(&g, &t, &P, &half);
        ca_u256 ord = ca_wgroup_is_identity(&g, &t) ? half : n;
        ca_wfactorization fo;
        CHECK(ca_u256_factorize(&ord, &fo) == CA_OK && fo.complete);
        int full = 1;
        for (unsigned j = 0; j < fo.count; j++) {
            ca_u256 sub;
            ca_u256_divmod(&ord, &fo.f[j].p, &sub, NULL);
            ca_wgroup_mul(&g, &t, &P, &sub);
            if (ca_wgroup_is_identity(&g, &t)) full = 0;
        }
        if (!full) { /* try another point until one has order `ord` */
            for (uint64_t s = 8; s < 64 && !full; s++) {
                ca_wgroup_random_element(&g, &P, s);
                full = 1;
                for (unsigned j = 0; j < fo.count; j++) {
                    ca_u256 sub;
                    ca_u256_divmod(&ord, &fo.f[j].p, &sub, NULL);
                    ca_wgroup_mul(&g, &t, &P, &sub);
                    if (ca_wgroup_is_identity(&g, &t)) full = 0;
                }
            }
        }
        CHECK(full);
        g.order = ord;
        char label[64];
        snprintf(label, sizeof(label), "E: y^2 = x^3 + x, p of %u bits", ca_u256_bits(&p));
        ph_secrets(&g, &P, &fo, 200 + (uint64_t)i, label);
    }
}

/* ---- intervals high in secp256k1 and P-256 -------------------------------- */

static void interval_case(const ca_wgroup *g, const ca_welem *G, const ca_u256 *x0, uint64_t width,
                          const char *label)
{
    /* the secret sits at lo + offset for a few offsets across the interval */
    const uint64_t offs[3] = {0, width / 3 + 17, width};
    for (int k = 0; k < 3; k++) {
        ca_u256 lo = *x0, off, x, s;
        ca_u256_from_u64(&off, offs[k]);
        ca_u256_add(&s, &lo, &off);
        ca_welem h;
        ca_wgroup_mul(g, &h, G, &s);
        ca_kangaroo_params kp;
        ca_kangaroo_params_default(&kp);
        kp.seed = 31 + (uint64_t)k;
        CHECK(ca_wkangaroo_solve(g, G, &h, &lo, width, &kp, &x, NULL) == CA_OK);
        CHECK(ueq(&x, &s));
        CHECK(ca_wbsgs_solve(g, G, &h, &lo, width, NULL, &x, NULL) == CA_OK);
        CHECK(ueq(&x, &s));
    }
    /* just outside the interval: never reported as found */
    ca_u256 one, below, x;
    ca_u256_from_u64(&one, 1);
    ca_u256_sub(&below, x0, &one);
    ca_welem h;
    ca_wgroup_mul(g, &h, G, &below);
    CHECK(ca_wbsgs_solve(g, G, &h, x0, width, NULL, &x, NULL) == CA_ERR_NOT_FOUND);
    printf("%-44s 2^%u-wide intervals: kangaroo bsgs ok\n", label,
           64 - (unsigned)__builtin_clzll(width));
}

static void test_intervals(void)
{
    ca_wgroup g;
    ca_welem G;
    k1_group(&g, &G);
    ca_u256 one, lo;
    ca_u256_from_u64(&one, 1);
    const uint64_t width = UINT64_C(1) << 32;
    /* top of the range: lo = n - 1 - width */
    ca_u256 wv;
    ca_u256_from_u64(&wv, width);
    ca_u256_sub(&lo, &g.order, &one);
    ca_u256_sub(&lo, &lo, &wv);
    interval_case(&g, &G, &lo, width, "secp256k1, lo = n - 1 - 2^32");
    lo = U("0x8000000000000000000000000000000000000000000000000000000000000000");
    interval_case(&g, &G, &lo, width, "secp256k1, lo = 2^255");
    p256_group(&g, &G);
    lo = U("0x123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef");
    interval_case(&g, &G, &lo, width, "P-256, lo ~ 2^252");
}

/* ---- rho in a prime subgroup of a 256-bit curve -------------------------- */

static void test_rho_subgroup(void)
{
    ca_u256 p = U("0x94aaf57aa186dc269e3764ed6f34f6d5d78d5b841e30eecb3b73be612171f2db");
    ca_u256 one, a, b, n;
    ca_u256_from_u64(&one, 1);
    ca_u256_from_u64(&a, 1);
    ca_u256_from_u64(&b, 0);
    ca_u256_add(&n, &p, &one);
    const uint64_t q = UINT64_C(61434260213);
    ca_u256 qq, cof, rem;
    ca_u256_from_u64(&qq, q);
    CHECK(ca_u256_is_prime(&qq));
    CHECK(ca_u256_divmod(&n, &qq, &cof, &rem) == CA_OK && ca_u256_is_zero(&rem));
    ca_wgroup g;
    CHECK(ca_wgroup_ec_init(&g, &p, &a, &b, &qq) == CA_OK);
    g.cofactor = cof;
    ca_welem G;
    CHECK(ca_wgroup_find_generator(&g, &G, 9, NULL) == CA_OK);
    ca_rng rng;
    ca_rng_seed(&rng, 36);
    for (int k = 0; k < 2; k++) {
        uint64_t s = 1 + ca_rng_below(&rng, q - 1), x = 0;
        ca_welem h;
        ca_wgroup_mul_u64(&g, &h, &G, s);
        ca_rho_params rp;
        ca_rho_params_default(&rp);
        rp.seed = 5 + (uint64_t)k;
        ca_stats st = {0};
        CHECK(ca_wrho_solve(&g, &G, &h, q, &rp, &x, &st) == CA_OK);
        CHECK_EQ_U64(x, s);
        printf("rho in a 36-bit subgroup of a 256-bit curve: %.2f sqrt(q) ops\n",
               (double)st.group_ops / sqrt((double)q));
    }
}

/* ---- rho with 256-bit scalar arithmetic (stepping-stone scale) ------------ */

/* fp-j0-b80 from the challenge corpus (challenges/ecc/curves/fp-j0-b80.json):
 * y^2 = x^3 + 1 over the 80-bit prime 0x80000000000000e7e4ef, 32-bit prime
 * subgroup 0xd45d87bf, published generator and target, known log 0x13da.
 * p >= 2^64 forces the two-limb wide field arithmetic while the small order
 * keeps the walk short. */
static void test_rho_u256(void)
{
    ca_u256 p = U("0x80000000000000e7e4ef");
    ca_u256 a, b, q, cof;
    ca_u256_from_u64(&a, 0);
    ca_u256_from_u64(&b, 1);
    q = U("0xd45d87bf");
    ca_u256_from_u64(&cof, UINT64_C(0x9a4cd4da9d44));
    ca_wgroup g;
    CHECK(ca_wgroup_ec_init(&g, &p, &a, &b, &q) == CA_OK);
    g.cofactor = cof;
    const uint64_t gw[CA_WELEM_WORDS] = {0xe96ced26c67e4fc4ULL, 0x2d63ULL, 0, 0,
                                         0x92280f3b60fba508ULL, 0xd36ULL, 0, 0, 0};
    const uint64_t tw[CA_WELEM_WORDS] = {0xc808c27f1f1075a9ULL, 0x7e28ULL, 0, 0,
                                         0xff317da8f25e2c15ULL, 0x7303ULL, 0, 0, 0};
    ca_welem G, T;
    CHECK(ca_wgroup_encode(&g, &G, gw) == 1);
    CHECK(ca_wgroup_encode(&g, &T, tw) == 1);
    /* the published subgroup order really annihilates the published generator */
    ca_welem inf;
    ca_wgroup_identity(&g, &inf);
    ca_welem nG;
    ca_wgroup_mul(&g, &nG, &G, &q);
    CHECK(ca_wgroup_equal(&g, &nG, &inf));
    ca_rho_params rp;
    ca_rho_params_default(&rp);
    rp.seed = 0x1234;
    ca_u256 x;
    ca_stats st = {0};
    double t0 = ca_now();
    CHECK(ca_wrho_solve_u256(&g, &G, &T, &q, &rp, &x, &st) == CA_OK);
    CHECK_EQ_U64(x.w[0], 0x13da);
    CHECK_EQ_U64(x.w[1], 0);
    printf("u256 rho on fp-j0-b80 (q ~ 2^31.9): %.2f sqrt(q) ops in %.2fs\n",
           (double)st.group_ops / sqrt((double)0xd45d87bf), ca_now() - t0);
}

/* ecdlp.live curve125 (public challenge curve: the CFRG NUMS Montgomery
 * v^2 = u^3 + 163634 u^2 + u over p = 2^125 - 9 in short Weierstrass form,
 * cofactor 4, 123-bit prime subgroup).  A full solve costs about
 * 1.25 sqrt(q) ~ 2^61.6 steps and belongs to the GPU driver, so this caps
 * the walk: it checks the u256 machinery runs at the challenge scale (u256
 * scalar arithmetic, walk starts, batched additions, DP table) and stops at
 * the requested operation limit. */
static void test_rho_u256_curve125_capped(void)
{
    ca_u256 p = U("0x1ffffffffffffffffffffffffffffff7");
    ca_u256 a = U("0x15555555555555555555555341571e0f");
    ca_u256 b = U("0x0f684bda12f684bda1308f79f3c0fd9b");
    ca_u256 q = U("0x07fffffffffffffff86372349fbba0eb");
    ca_wgroup g;
    CHECK(ca_wgroup_ec_init(&g, &p, &a, &b, &q) == CA_OK);
    ca_u256_from_u64(&g.cofactor, 4);
    const uint64_t gw[CA_WELEM_WORDS] = {0x5555555555562a79ULL, 0x1555555555555555ULL, 0, 0,
                                         0x4c6bca2f90249a7eULL, 0xb976324a6df18efULL, 0, 0, 0};
    ca_welem G;
    CHECK(ca_wgroup_encode(&g, &G, gw) == 1);
    /* a known-scalar target keeps the test independent of the day's beacon */
    ca_u256 k = U("0x0123456789abcdef0123456789abcdef");
    ca_welem T;
    ca_wgroup_mul(&g, &T, &G, &k);
    ca_rho_params rp;
    ca_rho_params_default(&rp);
    rp.seed = 7;
    rp.max_ops = UINT64_C(1) << 22;
    ca_u256 x;
    ca_stats st = {0};
    CHECK(ca_wrho_solve_u256(&g, &G, &T, &q, &rp, &x, &st) == CA_ERR_LIMIT);
    CHECK(st.group_ops >= (UINT64_C(1) << 22));
    printf("u256 rho at curve125 scale: %llu ops before the cap\n",
           (unsigned long long)st.group_ops);
}

/* ---- refusals ------------------------------------------------------------------ */

static void test_refusals(void)
{
    ca_wgroup g;
    ca_welem G, h;
    k1_group(&g, &G);
    ca_u256 s = U("12345"), x;
    ca_wgroup_mul(&g, &h, &G, &s);
    CHECK(ca_wdlog(&g, &G, &h, &x, NULL) == CA_ERR_UNSUPPORTED); /* n is a 256-bit prime */
    ca_u256 two, p;
    ca_u256_from_u64(&two, 2);
    CHECK(ca_wgroup_zp_init(&g, &two, NULL) == CA_ERR_INVALID);
    p = U("0xffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff");
    CHECK(ca_wgroup_zp_init(&g, &p, NULL) == CA_ERR_INVALID); /* not prime */
    ca_u256 a, b;
    p = U(K1_P);
    ca_u256_from_u64(&a, 0);
    ca_u256_from_u64(&b, 0);
    CHECK(ca_wgroup_ec_init(&g, &p, &a, &b, NULL) == CA_ERR_INVALID); /* singular */
    k1_group(&g, &G);
    ca_u256 lo = U("0xffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff00");
    CHECK(ca_wbsgs_solve(&g, &G, &h, &lo, 1000, NULL, &x, NULL) == CA_ERR_INVALID);
    printf("refusals: 256-bit prime order, bad modulus, singular curve, lo + width >= 2^256\n");
}

int main(void)
{
    test_u256();
    test_curve_arithmetic();
    test_agrees_with_narrow();
    test_zp_full();
    test_supersingular_full();
    test_intervals();
    test_rho_subgroup();
    test_rho_u256();
    test_rho_u256_curve125_capped();
    test_refusals();
    TEST_MAIN_END();
}
