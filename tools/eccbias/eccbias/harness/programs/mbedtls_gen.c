/* eccbias key generator for Mbed TLS (2.28 and 3.x): one JSON record per key, eccbias program
 * format. Keys: mbedtls_ecp_gen_key (Weierstrass: rejection sampling of random bits; Curve25519:
 * clamped scalar). Signatures: mbedtls_ecdsa_sign with the CTR_DRBG (random k), DER-encoded here.
 * 2.28: keypair fields read directly; 3.x: mbedtls_ecp_export and MBEDTLS_PRIVATE() accessors.
 *   mbedtls_gen <curve> <count> [message hex ...]      mbedtls_gen version
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <mbedtls/version.h>
#include <mbedtls/ecp.h>
#include <mbedtls/ecdsa.h>
#include <mbedtls/pk.h>
#include <mbedtls/sha256.h>
#include <mbedtls/entropy.h>
#include <mbedtls/ctr_drbg.h>
#include <mbedtls/bignum.h>

#if MBEDTLS_VERSION_MAJOR >= 3
#    define MBEDTLS_PRIVATE_X_FIELD MBEDTLS_PRIVATE(X)
#    define MBEDTLS_PRIVATE_Y_FIELD MBEDTLS_PRIVATE(Y)
#else
#    define MBEDTLS_PRIVATE_X_FIELD X
#    define MBEDTLS_PRIVATE_Y_FIELD Y
#endif

static mbedtls_entropy_context entropy;
static mbedtls_ctr_drbg_context drbg;

static void die(const char *what, int rc)
{
    fprintf(stderr, "%s failed: -0x%04x\n", what, (unsigned)-rc);
    exit(1);
}

static void print_mpi(const char *name, const mbedtls_mpi *v, int little_endian, size_t len,
                      int comma)
{
    unsigned char buf[80];
    if (len == 0) len = mbedtls_mpi_size(v);
    if (len == 0) len = 1;
    int rc = little_endian ? mbedtls_mpi_write_binary_le(v, buf, len)
                           : mbedtls_mpi_write_binary(v, buf, len);
    if (rc) die("mpi_write_binary", rc);
    printf("\"%s\":\"", name);
    for (size_t i = 0; i < len; i++) printf("%02x", buf[i]);
    printf("\"%s", comma ? "," : "");
}

static size_t der_int(unsigned char *out, const mbedtls_mpi *v)
{
    unsigned char b[80];
    size_t n = mbedtls_mpi_size(v);
    if (n == 0) n = 1;
    mbedtls_mpi_write_binary(v, b, n);
    size_t pad = (b[0] & 0x80) ? 1 : 0;
    out[0] = 0x02;
    out[1] = (unsigned char)(n + pad);
    if (pad) out[2] = 0;
    memcpy(out + 2 + pad, b, n);
    return 2 + pad + n;
}

static int hexval(char c) { return c <= '9' ? c - '0' : (c | 0x20) - 'a' + 10; }

int main(int argc, char **argv)
{
    if (argc >= 2 && strcmp(argv[1], "version") == 0) {
        printf("%s\n", MBEDTLS_VERSION_STRING);
        return 0;
    }
    if (argc < 3) return 2;
    const char *curve = argv[1];
    long count = atol(argv[2]);
    mbedtls_ecp_group_id id;
    int montgomery = 0;
    if (!strcmp(curve, "P-256"))
        id = MBEDTLS_ECP_DP_SECP256R1;
    else if (!strcmp(curve, "P-384"))
        id = MBEDTLS_ECP_DP_SECP384R1;
    else if (!strcmp(curve, "secp256k1"))
        id = MBEDTLS_ECP_DP_SECP256K1;
    else if (!strcmp(curve, "X25519")) {
        id = MBEDTLS_ECP_DP_CURVE25519;
        montgomery = 1;
    } else {
        fprintf(stderr, "unsupported curve %s\n", curve);
        return 2;
    }

    mbedtls_entropy_init(&entropy);
    mbedtls_ctr_drbg_init(&drbg);
    int rc = mbedtls_ctr_drbg_seed(&drbg, mbedtls_entropy_func, &entropy,
                                   (const unsigned char *)"eccbias", 7);
    if (rc) die("ctr_drbg_seed", rc);

    /* message digests */
    int nmsg = argc - 3;
    unsigned char hash[16][32];
    for (int m = 0; m < nmsg && m < 16; m++) {
        size_t hl = strlen(argv[3 + m]) / 2;
        unsigned char *msg = malloc(hl ? hl : 1);
        if (!msg) die("malloc", -1);
        for (size_t i = 0; i < hl; i++)
            msg[i] =
                (unsigned char)(hexval(argv[3 + m][2 * i]) * 16 + hexval(argv[3 + m][2 * i + 1]));
#if MBEDTLS_VERSION_MAJOR >= 3
        mbedtls_sha256(msg, hl, hash[m], 0);
#else
        mbedtls_sha256_ret(msg, hl, hash[m], 0);
#endif
        free(msg);
    }

    for (long k = 0; k < count; k++) {
        mbedtls_pk_context pk;
        mbedtls_pk_init(&pk);
        rc = mbedtls_pk_setup(&pk, mbedtls_pk_info_from_type(MBEDTLS_PK_ECKEY));
        if (rc) die("pk_setup", rc);
        mbedtls_ecp_keypair *kp = mbedtls_pk_ec(pk);
        rc = mbedtls_ecp_gen_key(id, kp, mbedtls_ctr_drbg_random, &drbg);
        if (rc) die("ecp_gen_key", rc);
        mbedtls_ecp_group grp;
        mbedtls_mpi d;
        mbedtls_ecp_point Q;
        mbedtls_ecp_group_init(&grp);
        mbedtls_mpi_init(&d);
        mbedtls_ecp_point_init(&Q);
#if MBEDTLS_VERSION_MAJOR >= 3
        rc = mbedtls_ecp_export(kp, &grp, &d, &Q);
        if (rc) die("ecp_export", rc);
#else /* 2.x: no mbedtls_ecp_export; the keypair fields are public */
        rc = mbedtls_ecp_group_copy(&grp, &kp->grp);
        if (rc) die("ecp_group_copy", rc);
        rc = mbedtls_mpi_copy(&d, &kp->d);
        if (rc) die("mpi_copy", rc);
        rc = mbedtls_ecp_copy(&Q, &kp->Q);
        if (rc) die("ecp_copy", rc);
#endif
        printf("{");
        if (montgomery) {
            /* Curve25519: d is the scalar as an integer; the stored form is its 32 little-endian
             * bytes */
            print_mpi("d", &d, 1, 32, 1);
            print_mpi("pub", &Q.MBEDTLS_PRIVATE_X_FIELD, 1, 32, 0);
        } else {
            print_mpi("d", &d, 0, 0, 1);
            print_mpi("x", &Q.MBEDTLS_PRIVATE_X_FIELD, 0, 0, 1);
            print_mpi("y", &Q.MBEDTLS_PRIVATE_Y_FIELD, 0, 0, 1);
            unsigned char der[512];
            int len = mbedtls_pk_write_key_der(
                &pk, der, sizeof der); /* SEC1 ECPrivateKey, at the end of der */
            if (len < 0) die("pk_write_key_der", len);
            printf("\"sec1\":\"");
            for (int i = 0; i < len; i++) printf("%02x", der[sizeof der - len + i]);
            printf("\",\"sigs\":[");
            for (int m = 0; m < nmsg; m++) {
                mbedtls_mpi r, s;
                mbedtls_mpi_init(&r);
                mbedtls_mpi_init(&s);
                rc = mbedtls_ecdsa_sign(&grp, &r, &s, &d, hash[m], 32, mbedtls_ctr_drbg_random,
                                        &drbg);
                if (rc) die("ecdsa_sign", rc);
                unsigned char body[200], sig[210];
                size_t n = der_int(body, &r);
                n += der_int(body + n, &s);
                sig[0] = 0x30;
                sig[1] = (unsigned char)n;
                memcpy(sig + 2, body, n);
                printf("%s\"", m ? "," : "");
                for (size_t i = 0; i < n + 2; i++) printf("%02x", sig[i]);
                printf("\"");
                mbedtls_mpi_free(&r);
                mbedtls_mpi_free(&s);
            }
            printf("]");
        }
        printf("}\n");
        mbedtls_ecp_group_free(&grp);
        mbedtls_mpi_free(&d);
        mbedtls_ecp_point_free(&Q);
        mbedtls_pk_free(&pk);
    }
    return 0;
}
