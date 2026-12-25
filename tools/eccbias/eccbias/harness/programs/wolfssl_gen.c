/* eccbias key generator for wolfSSL / wolfCrypt: one JSON record per key, eccbias program format.
 * Keys: wc_ecc_make_key_ex (secp256r1, secp384r1, secp256k1 when the build has HAVE_ECC_KOBLITZ),
 * wc_curve25519_make_key; signatures: wc_ecc_sign_hash (random k, DER output); SEC1 via
 * wc_EccKeyToDer. wolfssl_gen <curve> <count> [message hex ...]      wolfssl_gen version
 */
#include <wolfssl/options.h>
#include <wolfssl/version.h>
#include <wolfssl/wolfcrypt/settings.h>
#include <wolfssl/wolfcrypt/ecc.h>
#include <wolfssl/wolfcrypt/curve25519.h>
#include <wolfssl/wolfcrypt/random.h>
#include <wolfssl/wolfcrypt/sha256.h>
#include <wolfssl/wolfcrypt/asn_public.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void die(const char *what, int rc)
{
    fprintf(stderr, "%s failed: %d\n", what, rc);
    exit(1);
}
static void hexout(const char *name, const unsigned char *b, size_t n, int comma)
{
    printf("\"%s\":\"", name);
    for (size_t i = 0; i < n; i++) printf("%02x", b[i]);
    printf("\"%s", comma ? "," : "");
}
static int hexval(char c) { return c <= '9' ? c - '0' : (c | 0x20) - 'a' + 10; }

int main(int argc, char **argv)
{
    if (argc >= 2 && strcmp(argv[1], "version") == 0) {
        printf("%s\n", LIBWOLFSSL_VERSION_STRING);
        return 0;
    }
    if (argc < 3) return 2;
    const char *curve = argv[1];
    long count = atol(argv[2]);
    int id = -1, size = 0, x25519 = 0;
    if (!strcmp(curve, "P-256")) {
        id = ECC_SECP256R1;
        size = 32;
    } else if (!strcmp(curve, "P-384")) {
        id = ECC_SECP384R1;
        size = 48;
    }
#ifdef HAVE_ECC_KOBLITZ
    else if (!strcmp(curve, "secp256k1")) {
        id = ECC_SECP256K1;
        size = 32;
    }
#endif
#ifdef HAVE_CURVE25519
    else if (!strcmp(curve, "X25519")) {
        x25519 = 1;
    }
#endif
    else {
        fprintf(stderr, "unsupported curve %s in this wolfSSL build\n", curve);
        return 2;
    }

    WC_RNG rng;
    int rc = wc_InitRng(&rng);
    if (rc) die("wc_InitRng", rc);
    int nmsg = argc - 3;
    unsigned char hash[16][WC_SHA256_DIGEST_SIZE];
    for (int m = 0; m < nmsg && m < 16; m++) {
        size_t hl = strlen(argv[3 + m]) / 2;
        unsigned char *msg = malloc(hl ? hl : 1);
        if (!msg) die("malloc", -1);
        for (size_t i = 0; i < hl; i++)
            msg[i] =
                (unsigned char)(hexval(argv[3 + m][2 * i]) * 16 + hexval(argv[3 + m][2 * i + 1]));
        wc_Sha256Hash(msg, (word32)hl, hash[m]);
        free(msg);
    }
    for (long k = 0; k < count; k++) {
        printf("{");
        if (x25519) {
#ifdef HAVE_CURVE25519
            curve25519_key key;
            wc_curve25519_init(&key);
            rc = wc_curve25519_make_key(&rng, CURVE25519_KEYSIZE, &key);
            if (rc) die("curve25519_make_key", rc);
            unsigned char d[32], pub[32];
            word32 dl = 32, pl = 32;
            rc = wc_curve25519_export_private_raw_ex(&key, d, &dl, EC25519_LITTLE_ENDIAN);
            if (rc) die("export_private", rc);
            rc = wc_curve25519_export_public_ex(&key, pub, &pl, EC25519_LITTLE_ENDIAN);
            if (rc) die("export_public", rc);
            hexout("d", d, dl, 1);
            hexout("pub", pub, pl, 0);
            wc_curve25519_free(&key);
#endif
        } else {
            ecc_key key;
            wc_ecc_init(&key);
            rc = wc_ecc_make_key_ex(&rng, size, &key, id);
            if (rc) die("ecc_make_key", rc);
            unsigned char d[66], x[66], y[66];
            word32 dl = sizeof d, xl = sizeof x, yl = sizeof y;
            rc = wc_ecc_export_private_only(&key, d, &dl);
            if (rc) die("export_private", rc);
            rc = wc_ecc_export_public_raw(&key, x, &xl, y, &yl);
            if (rc) die("export_public", rc);
            hexout("d", d, dl, 1);
            hexout("x", x, xl, 1);
            hexout("y", y, yl, 1);
            unsigned char der[512];
            int len = wc_EccKeyToDer(&key, der, sizeof der);
            if (len < 0) die("EccKeyToDer", len);
            hexout("sec1", der, (size_t)len, 1);
            printf("\"sigs\":[");
            for (int m = 0; m < nmsg; m++) {
                unsigned char sig[160];
                word32 sl = sizeof sig;
                rc = wc_ecc_sign_hash(hash[m], WC_SHA256_DIGEST_SIZE, sig, &sl, &rng, &key);
                if (rc) die("ecc_sign_hash", rc);
                printf("%s\"", m ? "," : "");
                for (word32 i = 0; i < sl; i++) printf("%02x", sig[i]);
                printf("\"");
            }
            printf("]");
            wc_ecc_free(&key);
        }
        printf("}\n");
    }
    wc_FreeRng(&rng);
    return 0;
}
