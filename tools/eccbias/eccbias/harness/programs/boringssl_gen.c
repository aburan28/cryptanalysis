/* eccbias key generator for BoringSSL: one JSON record per key, eccbias program format.
 * Keys: EC_KEY_generate_key (P-224/256/384/521), X25519_keypair, ED25519_keypair (the 32-byte seed
 * is the stored private key). Encodings are BoringSSL's own: EC_KEY_marshal_private_key (SEC1) and
 * EVP_marshal_private_key (PKCS#8, also for X25519/Ed25519 from their raw private bytes).
 * Signatures: ECDSA_sign over SHA-256 of each message (BoringSSL's nonce: RFC 6979-style hedged
 * generation mixing the key, the digest and fresh randomness).
 *   boringssl_gen <curve> <count> [message hex ...]      boringssl_gen version
 * Build: cc -O2 -DBSSL_TAG='"<tag>"' -I<prefix>/include boringssl_gen.c <prefix>/lib/libcrypto.a
 * -lstdc++ -lpthread
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <openssl/base.h>
#include <openssl/bn.h>
#include <openssl/bytestring.h>
#include <openssl/curve25519.h>
#include <openssl/ec.h>
#include <openssl/ec_key.h>
#include <openssl/ecdsa.h>
#include <openssl/evp.h>
#include <openssl/mem.h>
#include <openssl/nid.h>
#include <openssl/sha.h>

#ifndef BSSL_TAG
#    define BSSL_TAG "unknown"
#endif

static void die(const char *what)
{
    fprintf(stderr, "%s failed\n", what);
    exit(1);
}

static void print_hex(const char *name, const uint8_t *b, size_t n, int comma)
{
    printf("\"%s\":\"", name);
    for (size_t i = 0; i < n; i++) printf("%02x", b[i]);
    printf("\"%s", comma ? "," : "");
}

static void print_bn(const char *name, const BIGNUM *v, int comma)
{
    uint8_t buf[80];
    size_t n = BN_num_bytes(v);
    if (n == 0) n = 1;
    if (!BN_bn2bin_padded(buf, n, v)) die("BN_bn2bin_padded");
    print_hex(name, buf, n, comma);
}

static void print_pkcs8(EVP_PKEY *pkey, int comma)
{
    CBB cbb;
    uint8_t *der = NULL;
    size_t len = 0;
    if (!CBB_init(&cbb, 0) || !EVP_marshal_private_key(&cbb, pkey) || !CBB_finish(&cbb, &der, &len))
        die("EVP_marshal_private_key");
    print_hex("pkcs8", der, len, comma);
    OPENSSL_free(der);
}

static int unhex(const char *h, uint8_t *out, size_t cap)
{
    size_t n = strlen(h) / 2;
    if (n > cap) return -1;
    for (size_t i = 0; i < n; i++) {
        unsigned v;
        if (sscanf(h + 2 * i, "%2x", &v) != 1) return -1;
        out[i] = (uint8_t)v;
    }
    return (int)n;
}

static int curve_nid(const char *c)
{
    if (!strcmp(c, "P-224")) return NID_secp224r1;
    if (!strcmp(c, "P-256")) return NID_X9_62_prime256v1;
    if (!strcmp(c, "P-384")) return NID_secp384r1;
    if (!strcmp(c, "P-521")) return NID_secp521r1;
    return NID_undef;
}

static void weierstrass(int nid, int nmsg, char **msgs)
{
    EC_KEY *key = EC_KEY_new_by_curve_name(nid);
    if (!key || !EC_KEY_generate_key(key)) die("EC_KEY_generate_key");
    const EC_GROUP *g = EC_KEY_get0_group(key);
    BIGNUM *x = BN_new(), *y = BN_new();
    if (!EC_POINT_get_affine_coordinates_GFp(g, EC_KEY_get0_public_key(key), x, y, NULL))
        die("get_affine_coordinates");
    printf("{");
    print_bn("d", EC_KEY_get0_private_key(key), 1);
    print_bn("x", x, 1);
    print_bn("y", y, 1);

    CBB cbb;
    uint8_t *der = NULL;
    size_t len = 0;
    if (!CBB_init(&cbb, 0) || !EC_KEY_marshal_private_key(&cbb, key, 0) ||
        !CBB_finish(&cbb, &der, &len))
        die("EC_KEY_marshal_private_key");
    print_hex("sec1", der, len, 1);
    OPENSSL_free(der);

    EVP_PKEY *pkey = EVP_PKEY_new();
    if (!pkey || !EVP_PKEY_set1_EC_KEY(pkey, key)) die("EVP_PKEY_set1_EC_KEY");
    print_pkcs8(pkey, 1);
    EVP_PKEY_free(pkey);

    printf("\"sigs\":[");
    for (int m = 0; m < nmsg; m++) {
        uint8_t msg[256], digest[SHA256_DIGEST_LENGTH], sig[160];
        unsigned siglen = 0;
        int n = unhex(msgs[m], msg, sizeof msg);
        if (n < 0) die("message hex");
        SHA256(msg, (size_t)n, digest);
        if (ECDSA_size(key) > sizeof sig ||
            !ECDSA_sign(0, digest, sizeof digest, sig, &siglen, key))
            die("ECDSA_sign");
        printf("%s", m ? "," : "");
        printf("\"");
        for (unsigned i = 0; i < siglen; i++) printf("%02x", sig[i]);
        printf("\"");
    }
    printf("]}\n");
    BN_free(x);
    BN_free(y);
    EC_KEY_free(key);
}

static void raw25519(int ed)
{
    uint8_t pub[32], priv[64];
    if (ed)
        ED25519_keypair(pub, priv); /* priv = seed || public; the seed is what is stored */
    else
        X25519_keypair(pub, priv);
    EVP_PKEY *pkey =
        EVP_PKEY_new_raw_private_key(ed ? EVP_PKEY_ED25519 : EVP_PKEY_X25519, NULL, priv, 32);
    if (!pkey) die("EVP_PKEY_new_raw_private_key");
    printf("{");
    print_hex("d", priv, 32, 1);
    print_hex("pub", pub, 32, 1);
    print_pkcs8(pkey, 0);
    printf("}\n");
    EVP_PKEY_free(pkey);
}

int main(int argc, char **argv)
{
    if (argc >= 2 && !strcmp(argv[1], "version")) {
        printf("%s (API %d)\n", BSSL_TAG, BORINGSSL_API_VERSION);
        return 0;
    }
    if (argc < 3) {
        fprintf(stderr, "usage: boringssl_gen <curve> <count> [message hex ...] | version\n");
        return 2;
    }
    const char *curve = argv[1];
    long count = strtol(argv[2], NULL, 10);
    int nid = curve_nid(curve);
    int x = !strcmp(curve, "X25519"), ed = !strcmp(curve, "Ed25519");
    if (nid == NID_undef && !x && !ed) die("unknown curve");
    for (long i = 0; i < count; i++) {
        if (nid != NID_undef)
            weierstrass(nid, argc - 3, argv + 3);
        else
            raw25519(ed);
    }
    return 0;
}
