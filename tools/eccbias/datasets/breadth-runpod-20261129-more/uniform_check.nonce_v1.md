# G test against the uniform model: nonce_v1

| source | keys | k_msb5 | k_deficit | k_lsb3 | low_s | r_len | s_len |
|---|---:|---|---|---|---|---|---|
| Library Mbed TLS 2.28.3 run1 mbedtls P-256 | 300000 | G=14.9 p=0.46 | G=5.0 p=0.17 | G=6.7 p=0.46 | - | - | - |
| Library Mbed TLS 2.28.3 run1 mbedtls P-384 | 300000 | G=25.5 p=0.044 | G=2.2 p=0.53 | G=12.8 p=0.077 | - | - | - |
| Library Mbed TLS 2.28.3 run1 mbedtls secp256k1 | 300000 | G=7.2 p=0.95 | G=1.1 p=0.77 | G=6.4 p=0.49 | - | - | - |
| Library Mbed TLS 2.28.3 run2 mbedtls P-256 | 300000 | G=13.2 p=0.58 | G=5.5 p=0.14 | G=4.8 p=0.68 | - | - | - |
| Library Mbed TLS 2.28.3 run2 mbedtls P-384 | 300000 | G=19.3 p=0.2 | G=2.4 p=0.49 | G=9.7 p=0.21 | - | - | - |
| Library Mbed TLS 2.28.3 run2 mbedtls secp256k1 | 300000 | G=14.5 p=0.49 | G=1.9 p=0.59 | G=1.7 p=0.98 | - | - | - |
| Library wolfSSL 5.5.4 run1 wolfssl P-256 | 300000 | G=15.9 p=0.39 | G=5.3 p=0.15 | G=5.7 p=0.57 | - | - | - |
| Library wolfSSL 5.5.4 run1 wolfssl P-384 | 300000 | G=11.0 p=0.75 | G=4.6 p=0.21 | G=4.6 p=0.71 | - | - | - |
| Library wolfSSL 5.5.4 run1 wolfssl secp256k1 | 300000 | G=10.9 p=0.76 | G=3.7 p=0.29 | G=9.2 p=0.24 | - | - | - |
| Library wolfSSL 5.5.4 run2 wolfssl P-256 | 300000 | G=8.0 p=0.92 | G=0.8 p=0.84 | G=5.1 p=0.65 | - | - | - |
| Library wolfSSL 5.5.4 run2 wolfssl P-384 | 300000 | G=9.2 p=0.87 | G=2.4 p=0.49 | G=2.6 p=0.92 | - | - | - |
| Library wolfSSL 5.5.4 run2 wolfssl secp256k1 | 300000 | G=7.4 p=0.94 | G=3.0 p=0.4 | G=3.9 p=0.79 | - | - | - |
| Library Mbed TLS 3.6.6 run1 mbedtls P-256 | 300000 | G=16.2 p=0.37 | G=1.3 p=0.72 | G=7.0 p=0.43 | - | - | - |
| Library Mbed TLS 3.6.6 run1 mbedtls P-384 | 300000 | G=10.6 p=0.78 | G=1.1 p=0.77 | G=7.9 p=0.34 | - | - | - |
| Library Mbed TLS 3.6.6 run1 mbedtls secp256k1 | 300000 | G=15.0 p=0.45 | G=0.3 p=0.97 | G=10.6 p=0.16 | - | - | - |
| Library Mbed TLS 3.6.6 run2 mbedtls P-256 | 300000 | G=21.6 p=0.12 | G=3.1 p=0.37 | G=8.1 p=0.32 | - | - | - |
| Library Mbed TLS 3.6.6 run2 mbedtls P-384 | 300000 | G=12.0 p=0.68 | G=0.5 p=0.91 | G=12.0 p=0.1 | - | - | - |
| Library Mbed TLS 3.6.6 run2 mbedtls secp256k1 | 300000 | G=13.6 p=0.56 | G=0.5 p=0.92 | G=6.9 p=0.44 | - | - | - |
| Library wolfSSL 5.7.2 run1 wolfssl P-256 | 300000 | G=9.7 p=0.84 | G=2.5 p=0.48 | G=5.0 p=0.66 | - | - | - |
| Library wolfSSL 5.7.2 run1 wolfssl P-384 | 300000 | G=14.7 p=0.47 | G=1.1 p=0.79 | G=10.2 p=0.18 | - | - | - |
| Library wolfSSL 5.7.2 run1 wolfssl secp256k1 | 300000 | G=14.7 p=0.48 | G=3.3 p=0.34 | G=6.7 p=0.46 | - | - | - |
| Library wolfSSL 5.7.2 run2 wolfssl P-256 | 300000 | G=16.7 p=0.34 | G=1.6 p=0.67 | G=4.4 p=0.73 | - | - | - |
| Library wolfSSL 5.7.2 run2 wolfssl P-384 | 300000 | G=26.6 p=0.032 | G=3.2 p=0.37 | G=4.9 p=0.67 | - | - | - |
| Library wolfSSL 5.7.2 run2 wolfssl secp256k1 | 300000 | G=14.6 p=0.48 | G=0.2 p=0.97 | G=3.1 p=0.88 | - | - | - |
| Library Bouncy Castle 1.8 (Java 11.0.33) run1 java-bc P-256 | 300000 | G=13.7 p=0.55 | G=1.3 p=0.74 | G=8.0 p=0.34 | - | - | - |
| Library Bouncy Castle 1.8 (Java 11.0.33) run1 java-bc secp256k1 | 300000 | G=21.4 p=0.13 | G=1.7 p=0.63 | G=6.5 p=0.49 | - | - | - |
| Library Bouncy Castle 1.8 (Java 11.0.33) run2 java-bc P-256 | 300000 | G=12.9 p=0.61 | G=1.2 p=0.74 | G=4.9 p=0.67 | - | - | - |
| Library Bouncy Castle 1.8 (Java 11.0.33) run2 java-bc secp256k1 | 300000 | G=19.0 p=0.21 | G=3.8 p=0.28 | G=7.6 p=0.37 | - | - | - |
| Library Java SunEC 11.0.33 run1 java-sunec P-256 | 300000 | G=7.3 p=0.95 | G=0.4 p=0.93 | G=4.5 p=0.72 | - | - | - |
| Library Java SunEC 11.0.33 run1 java-sunec P-384 | 300000 | G=7.9 p=0.93 | G=0.3 p=0.97 | G=4.8 p=0.68 | - | - | - |
| Library Java SunEC 11.0.33 run1 java-sunec secp256k1 | 300000 | G=9.6 p=0.85 | G=2.0 p=0.58 | G=2.5 p=0.93 | - | - | - |
| Library Java SunEC 11.0.33 run2 java-sunec P-256 | 300000 | G=12.8 p=0.62 | G=0.4 p=0.95 | G=6.7 p=0.46 | - | - | - |
| Library Java SunEC 11.0.33 run2 java-sunec P-384 | 300000 | G=14.9 p=0.46 | G=0.6 p=0.89 | G=5.1 p=0.64 | - | - | - |
| Library Java SunEC 11.0.33 run2 java-sunec secp256k1 | 300000 | G=12.8 p=0.62 | G=4.6 p=0.2 | G=9.9 p=0.19 | - | - | - |
| Library Bouncy Castle 1.8 (Java 21.0.13.1) run1 java-bc P-256 | 300000 | G=18.0 p=0.26 | G=2.8 p=0.43 | G=4.1 p=0.77 | - | - | - |
| Library Bouncy Castle 1.8 (Java 21.0.13.1) run1 java-bc P-384 | 300000 | G=29.2 p=0.015 | G=2.2 p=0.54 | G=3.7 p=0.82 | - | - | - |
| Library Bouncy Castle 1.8 (Java 21.0.13.1) run1 java-bc secp256k1 | 300000 | G=8.4 p=0.91 | G=1.8 p=0.62 | G=3.9 p=0.79 | - | - | - |
| Library Bouncy Castle 1.8 (Java 21.0.13.1) run2 java-bc P-256 | 300000 | G=12.0 p=0.68 | G=2.3 p=0.52 | G=5.3 p=0.62 | - | - | - |
| Library Bouncy Castle 1.8 (Java 21.0.13.1) run2 java-bc P-384 | 300000 | G=19.7 p=0.18 | G=4.9 p=0.18 | G=4.5 p=0.72 | - | - | - |
| Library Bouncy Castle 1.8 (Java 21.0.13.1) run2 java-bc secp256k1 | 300000 | G=8.4 p=0.9 | G=2.9 p=0.4 | G=7.0 p=0.43 | - | - | - |
| Library Java SunEC 21.0.13.1 run1 java-sunec P-256 | 300000 | G=23.0 p=0.084 | G=7.8 p=0.051 | G=3.4 p=0.85 | - | - | - |
| Library Java SunEC 21.0.13.1 run1 java-sunec P-384 | 300000 | G=11.7 p=0.7 | G=2.0 p=0.57 | G=14.2 p=0.048 | - | - | - |
| Library Java SunEC 21.0.13.1 run2 java-sunec P-256 | 300000 | G=14.6 p=0.48 | G=4.1 p=0.25 | G=5.3 p=0.62 | - | - | - |
| Library Java SunEC 21.0.13.1 run2 java-sunec P-384 | 300000 | G=18.7 p=0.23 | G=2.1 p=0.55 | G=7.3 p=0.4 | - | - | - |
| Synthetic synthetic clamp+k_uniform seed1 synthetic P-256 | 300000 | G=11.7 p=0.7 | G=1.2 p=0.76 | G=7.9 p=0.35 | - | - | - |
| Synthetic synthetic modred64+k_uniform seed1 synthetic P-256 | 300000 | G=8.9 p=0.88 | G=4.0 p=0.26 | G=2.2 p=0.94 | - | - | - |
| Synthetic synthetic short+k_uniform seed1 synthetic P-256 | 300000 | G=15.8 p=0.4 | G=5.8 p=0.12 | G=9.1 p=0.24 | - | - | - |
| Synthetic synthetic topbit+k_uniform seed1 synthetic P-256 | 300000 | G=19.1 p=0.21 | G=1.9 p=0.59 | G=4.6 p=0.71 | - | - | - |
| Synthetic synthetic uniform+k_rfc6979 seed1 synthetic P-256 | 300000 | G=35.5 p=0.0021 | G=4.6 p=0.2 | G=27.5 p=0.00027 | - | - | - |
| Synthetic synthetic uniform+k_top8zero seed1 synthetic P-256 | 300000 | **G=1663553.2 p=0** | **G=1247664.9 p=0** | G=5.5 p=0.6 | - | - | - |
| Synthetic synthetic uniform+k_uniform seed1 synthetic P-256 | 300000 | G=8.1 p=0.92 | G=1.2 p=0.76 | G=4.3 p=0.74 | - | - | - |
| Synthetic synthetic uniform+k_uniform seed2 synthetic P-256 | 300000 | G=5.5 p=0.99 | G=0.5 p=0.91 | G=5.0 p=0.66 | - | - | - |
| Library RustCrypto p256 0.13.2, k256 0.13.4, ed25519-dalek 2.1.1, x25519-dalek 2.0.1 run1 rust-crypto P-256 | 300000 | G=41.9 p=0.00023 | G=18.7 p=0.00031 | G=20.9 p=0.004 | - | - | - |
| Library RustCrypto p256 0.13.2, k256 0.13.4, ed25519-dalek 2.1.1, x25519-dalek 2.0.1 run1 rust-crypto secp256k1 | 300000 | G=17.3 p=0.3 | G=4.4 p=0.22 | G=19.0 p=0.0083 | - | - | - |
| Library RustCrypto p256 0.13.2, k256 0.13.4, ed25519-dalek 2.1.1, x25519-dalek 2.0.1 run2 rust-crypto P-256 | 300000 | G=21.0 p=0.14 | G=5.5 p=0.14 | G=3.9 p=0.79 | - | - | - |
| Library RustCrypto p256 0.13.2, k256 0.13.4, ed25519-dalek 2.1.1, x25519-dalek 2.0.1 run2 rust-crypto secp256k1 | 300000 | G=26.6 p=0.033 | G=10.4 p=0.016 | G=9.0 p=0.25 | - | - | - |
| Synthetic synthetic uniform+k_uniform seed1 synthetic P-384 | 300000 | G=16.1 p=0.38 | G=5.2 p=0.16 | G=11.1 p=0.13 | - | - | - |
| Synthetic synthetic uniform+k_uniform seed1 synthetic secp256k1 | 300000 | G=16.0 p=0.38 | G=0.2 p=0.98 | G=5.0 p=0.66 | - | - | - |
| Synthetic synthetic uniform+k_uniform seed2 synthetic P-384 | 300000 | G=10.8 p=0.76 | G=1.6 p=0.66 | G=1.5 p=0.98 | - | - | - |
| Synthetic synthetic uniform+k_uniform seed2 synthetic secp256k1 | 300000 | G=9.6 p=0.84 | G=0.8 p=0.85 | G=10.0 p=0.19 | - | - | - |
