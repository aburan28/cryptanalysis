# G test against the uniform model: scalar_v1

| source | keys | msb5 | deficit | lsb3 | wrap | clamped |
|---|---:|---|---|---|---|---|
| Library Mbed TLS 2.28.3 run1 mbedtls P-256 | 100000 | G=42.4 p=0.084 | G=2.1 p=0.72 | G=6.6 p=0.47 | G=0.0 p=0.99 | G=0.1 p=0.73 |
| Library Mbed TLS 2.28.3 run1 mbedtls P-384 | 100000 | G=33.5 p=0.35 | G=6.7 p=0.15 | G=17.1 p=0.017 | G=0.0 p=1 | G=5.1 p=0.023 |
| Library Mbed TLS 2.28.3 run1 mbedtls X25519 | 100000 | **G=277263.5 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library Mbed TLS 2.28.3 run1 mbedtls secp256k1 | 100000 | G=22.5 p=0.87 | G=3.4 p=0.49 | G=2.1 p=0.95 | G=0.0 p=1 | G=0.1 p=0.7 |
| Library Mbed TLS 2.28.3 run2 mbedtls P-256 | 100000 | G=23.8 p=0.82 | G=0.6 p=0.96 | G=15.1 p=0.035 | G=0.0 p=0.99 | G=0.0 p=0.86 |
| Library Mbed TLS 2.28.3 run2 mbedtls P-384 | 100000 | G=29.6 p=0.54 | G=2.2 p=0.7 | G=4.6 p=0.71 | G=0.0 p=1 | G=4.2 p=0.041 |
| Library Mbed TLS 2.28.3 run2 mbedtls X25519 | 100000 | **G=277270.8 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library Mbed TLS 2.28.3 run2 mbedtls secp256k1 | 100000 | G=41.9 p=0.092 | G=3.6 p=0.47 | G=4.2 p=0.76 | G=0.0 p=1 | G=1.4 p=0.23 |
| Library wolfSSL 5.5.4 run1 wolfssl P-256 | 100000 | G=54.8 p=0.0053 | G=13.7 p=0.0084 | G=3.3 p=0.85 | G=0.0 p=0.99 | G=1.5 p=0.22 |
| Library wolfSSL 5.5.4 run1 wolfssl P-384 | 100000 | G=28.2 p=0.61 | G=7.6 p=0.11 | G=5.2 p=0.63 | G=0.0 p=1 | G=0.9 p=0.34 |
| Library wolfSSL 5.5.4 run1 wolfssl X25519 | 100000 | **G=277268.0 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library wolfSSL 5.5.4 run1 wolfssl secp256k1 | 100000 | G=27.1 p=0.67 | G=3.7 p=0.45 | G=7.3 p=0.4 | G=0.0 p=1 | G=0.0 p=0.93 |
| Library wolfSSL 5.5.4 run2 wolfssl P-256 | 100000 | G=22.3 p=0.87 | G=2.2 p=0.69 | G=2.4 p=0.93 | G=0.0 p=0.99 | G=0.9 p=0.33 |
| Library wolfSSL 5.5.4 run2 wolfssl P-384 | 100000 | G=21.7 p=0.89 | G=1.3 p=0.87 | G=5.9 p=0.55 | G=0.0 p=1 | G=0.7 p=0.41 |
| Library wolfSSL 5.5.4 run2 wolfssl X25519 | 100000 | **G=277266.0 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library wolfSSL 5.5.4 run2 wolfssl secp256k1 | 100000 | G=25.4 p=0.75 | G=2.6 p=0.62 | G=3.3 p=0.86 | G=0.0 p=1 | G=0.1 p=0.78 |
| Library Mbed TLS 3.6.6 run1 mbedtls P-256 | 100000 | G=27.3 p=0.66 | G=5.7 p=0.22 | G=6.6 p=0.47 | G=0.0 p=0.99 | G=0.0 p=0.86 |
| Library Mbed TLS 3.6.6 run1 mbedtls P-384 | 100000 | G=36.8 p=0.22 | G=9.1 p=0.058 | G=3.0 p=0.88 | G=0.0 p=1 | G=1.3 p=0.26 |
| Library Mbed TLS 3.6.6 run1 mbedtls X25519 | 100000 | **G=277263.9 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library Mbed TLS 3.6.6 run1 mbedtls secp256k1 | 100000 | G=25.8 p=0.73 | G=2.2 p=0.7 | G=5.1 p=0.65 | G=0.0 p=1 | G=4.2 p=0.039 |
| Library Mbed TLS 3.6.6 run2 mbedtls P-256 | 100000 | G=29.2 p=0.56 | G=2.9 p=0.58 | G=14.5 p=0.043 | G=0.0 p=0.99 | G=0.5 p=0.48 |
| Library Mbed TLS 3.6.6 run2 mbedtls P-384 | 100000 | G=31.1 p=0.46 | G=5.8 p=0.22 | G=9.3 p=0.23 | G=0.0 p=1 | G=0.1 p=0.7 |
| Library Mbed TLS 3.6.6 run2 mbedtls X25519 | 100000 | **G=277267.0 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library Mbed TLS 3.6.6 run2 mbedtls secp256k1 | 100000 | G=38.7 p=0.16 | G=11.5 p=0.022 | G=6.0 p=0.54 | G=0.0 p=1 | G=0.7 p=0.41 |
| Library wolfSSL 5.7.2 run1 wolfssl P-256 | 100000 | G=15.3 p=0.99 | G=2.7 p=0.61 | G=7.2 p=0.41 | G=0.0 p=0.99 | G=0.9 p=0.35 |
| Library wolfSSL 5.7.2 run1 wolfssl P-384 | 100000 | G=34.9 p=0.29 | G=1.8 p=0.76 | G=4.2 p=0.76 | G=0.0 p=1 | G=0.2 p=0.66 |
| Library wolfSSL 5.7.2 run1 wolfssl X25519 | 100000 | **G=277276.8 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library wolfSSL 5.7.2 run1 wolfssl secp256k1 | 100000 | G=23.4 p=0.83 | G=2.3 p=0.69 | G=12.4 p=0.087 | G=0.0 p=1 | G=0.4 p=0.52 |
| Library wolfSSL 5.7.2 run2 wolfssl P-256 | 100000 | G=29.5 p=0.54 | G=0.4 p=0.98 | G=6.5 p=0.49 | G=0.0 p=0.99 | G=0.0 p=0.88 |
| Library wolfSSL 5.7.2 run2 wolfssl P-384 | 100000 | G=33.1 p=0.36 | G=1.8 p=0.77 | G=7.1 p=0.42 | G=0.0 p=1 | G=0.0 p=0.83 |
| Library wolfSSL 5.7.2 run2 wolfssl X25519 | 100000 | **G=277260.5 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library wolfSSL 5.7.2 run2 wolfssl secp256k1 | 100000 | G=29.5 p=0.54 | G=5.1 p=0.27 | G=8.9 p=0.26 | G=0.0 p=1 | G=0.6 p=0.45 |
| Library Bouncy Castle 1.8 (Java 11.0.33) run1 java-bc Ed25519 | 100000 | G=26.4 p=0.7 | G=1.3 p=0.87 | G=3.0 p=0.89 | - | G=0.5 p=0.49 |
| Library Bouncy Castle 1.8 (Java 11.0.33) run1 java-bc P-256 | 100000 | G=35.8 p=0.25 | G=2.0 p=0.74 | G=3.3 p=0.85 | G=0.0 p=0.99 | G=0.5 p=0.5 |
| Library Bouncy Castle 1.8 (Java 11.0.33) run1 java-bc X25519 | 100000 | **G=277265.3 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library Bouncy Castle 1.8 (Java 11.0.33) run1 java-bc secp256k1 | 100000 | G=38.5 p=0.17 | G=4.1 p=0.4 | G=12.1 p=0.099 | G=0.0 p=1 | G=0.0 p=0.83 |
| Library Bouncy Castle 1.8 (Java 11.0.33) run2 java-bc Ed25519 | 100000 | G=20.9 p=0.92 | G=0.6 p=0.96 | G=17.6 p=0.014 | - | G=0.1 p=0.76 |
| Library Bouncy Castle 1.8 (Java 11.0.33) run2 java-bc P-256 | 100000 | G=23.8 p=0.82 | G=4.3 p=0.37 | G=6.1 p=0.53 | G=0.0 p=0.99 | G=0.0 p=0.87 |
| Library Bouncy Castle 1.8 (Java 11.0.33) run2 java-bc X25519 | 100000 | **G=277261.7 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library Bouncy Castle 1.8 (Java 11.0.33) run2 java-bc secp256k1 | 100000 | G=29.3 p=0.55 | G=1.6 p=0.81 | G=12.8 p=0.076 | G=0.0 p=1 | G=0.5 p=0.48 |
| Library Java SunEC 11.0.33 run1 java-sunec P-256 | 100000 | G=22.2 p=0.88 | G=1.9 p=0.75 | G=4.1 p=0.76 | G=0.0 p=0.99 | G=0.5 p=0.47 |
| Library Java SunEC 11.0.33 run1 java-sunec P-384 | 100000 | G=25.5 p=0.75 | G=1.3 p=0.86 | G=9.0 p=0.25 | G=0.0 p=1 | G=1.8 p=0.17 |
| Library Java SunEC 11.0.33 run1 java-sunec X25519 | 100000 | G=24.7 p=0.78 | G=2.8 p=0.59 | G=5.4 p=0.61 | - | G=1.9 p=0.17 |
| Library Java SunEC 11.0.33 run1 java-sunec secp256k1 | 100000 | G=37.0 p=0.21 | G=6.9 p=0.14 | G=14.6 p=0.041 | G=0.0 p=1 | G=1.8 p=0.18 |
| Library Java SunEC 11.0.33 run2 java-sunec P-256 | 100000 | G=20.3 p=0.93 | G=0.9 p=0.93 | G=7.7 p=0.36 | G=0.0 p=0.99 | G=0.0 p=0.91 |
| Library Java SunEC 11.0.33 run2 java-sunec P-384 | 100000 | G=40.7 p=0.11 | G=3.4 p=0.5 | G=3.0 p=0.88 | G=0.0 p=1 | G=0.0 p=0.94 |
| Library Java SunEC 11.0.33 run2 java-sunec X25519 | 100000 | G=25.5 p=0.74 | G=2.0 p=0.73 | G=4.8 p=0.69 | - | G=0.3 p=0.56 |
| Library Java SunEC 11.0.33 run2 java-sunec secp256k1 | 100000 | G=34.3 p=0.31 | G=2.8 p=0.58 | G=4.6 p=0.71 | G=0.0 p=1 | G=1.2 p=0.27 |
| Library Bouncy Castle 1.8 (Java 21.0.13.1) run1 java-bc Ed25519 | 100000 | G=37.1 p=0.21 | G=2.5 p=0.65 | G=5.3 p=0.62 | - | G=0.4 p=0.54 |
| Library Bouncy Castle 1.8 (Java 21.0.13.1) run1 java-bc P-256 | 100000 | G=40.3 p=0.12 | G=7.2 p=0.13 | G=5.9 p=0.55 | G=0.0 p=0.99 | G=0.0 p=0.93 |
| Library Bouncy Castle 1.8 (Java 21.0.13.1) run1 java-bc P-384 | 100000 | G=33.6 p=0.34 | G=3.0 p=0.56 | G=7.0 p=0.43 | G=0.0 p=1 | G=4.4 p=0.036 |
| Library Bouncy Castle 1.8 (Java 21.0.13.1) run1 java-bc X25519 | 100000 | **G=277264.8 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library Bouncy Castle 1.8 (Java 21.0.13.1) run1 java-bc secp256k1 | 100000 | G=38.0 p=0.18 | G=5.9 p=0.21 | G=8.3 p=0.31 | G=0.0 p=1 | G=0.2 p=0.68 |
| Library Bouncy Castle 1.8 (Java 21.0.13.1) run2 java-bc Ed25519 | 100000 | G=30.3 p=0.5 | G=9.5 p=0.049 | G=8.3 p=0.31 | - | G=0.0 p=0.93 |
| Library Bouncy Castle 1.8 (Java 21.0.13.1) run2 java-bc P-256 | 100000 | G=25.2 p=0.76 | G=1.2 p=0.87 | G=3.4 p=0.85 | G=0.0 p=0.99 | G=0.4 p=0.54 |
| Library Bouncy Castle 1.8 (Java 21.0.13.1) run2 java-bc P-384 | 100000 | G=41.2 p=0.1 | G=6.3 p=0.17 | G=2.2 p=0.95 | G=0.0 p=1 | G=0.4 p=0.55 |
| Library Bouncy Castle 1.8 (Java 21.0.13.1) run2 java-bc X25519 | 100000 | **G=277262.1 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library Bouncy Castle 1.8 (Java 21.0.13.1) run2 java-bc secp256k1 | 100000 | G=30.8 p=0.48 | G=5.2 p=0.27 | G=5.2 p=0.63 | G=0.0 p=1 | G=1.2 p=0.28 |
| Library Java SunEC 21.0.13.1 run1 java-sunec Ed25519 | 100000 | G=34.9 p=0.29 | G=10.3 p=0.036 | G=8.9 p=0.26 | - | G=1.2 p=0.27 |
| Library Java SunEC 21.0.13.1 run1 java-sunec P-256 | 100000 | G=38.1 p=0.18 | G=9.3 p=0.053 | G=6.2 p=0.52 | G=0.0 p=0.99 | G=0.1 p=0.74 |
| Library Java SunEC 21.0.13.1 run1 java-sunec P-384 | 100000 | G=41.0 p=0.11 | G=4.3 p=0.36 | G=6.9 p=0.44 | G=0.0 p=1 | G=0.1 p=0.73 |
| Library Java SunEC 21.0.13.1 run1 java-sunec X25519 | 100000 | G=24.6 p=0.78 | G=2.1 p=0.72 | G=5.4 p=0.61 | - | G=0.1 p=0.76 |
| Library Java SunEC 21.0.13.1 run2 java-sunec Ed25519 | 100000 | G=36.6 p=0.23 | G=6.0 p=0.2 | G=4.0 p=0.77 | - | G=0.3 p=0.57 |
| Library Java SunEC 21.0.13.1 run2 java-sunec P-256 | 100000 | G=31.9 p=0.42 | G=0.5 p=0.97 | G=9.2 p=0.24 | G=0.0 p=0.99 | G=1.8 p=0.18 |
| Library Java SunEC 21.0.13.1 run2 java-sunec P-384 | 100000 | G=23.1 p=0.84 | G=0.6 p=0.97 | G=6.4 p=0.5 | G=0.0 p=1 | G=0.1 p=0.77 |
| Library Java SunEC 21.0.13.1 run2 java-sunec X25519 | 100000 | G=22.3 p=0.87 | G=1.3 p=0.87 | G=6.4 p=0.49 | - | G=0.0 p=0.96 |
| Synthetic synthetic clamp+k_uniform seed1 synthetic P-256 | 100000 | **G=277266.1 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | G=0.0 p=0.99 | **G=693147.2 p=0** |
| Synthetic synthetic modred64+k_uniform seed1 synthetic P-256 | 100000 | G=32.8 p=0.38 | G=5.3 p=0.26 | G=9.2 p=0.24 | G=0.0 p=0.99 | G=0.6 p=0.44 |
| Synthetic synthetic short+k_uniform seed1 synthetic P-256 | 100000 | **G=693147.2 p=0** | **G=554517.7 p=0** | G=3.9 p=0.79 | G=0.0 p=0.99 | **G=6349.7 p=0** |
| Synthetic synthetic topbit+k_uniform seed1 synthetic P-256 | 100000 | **G=138644.1 p=0** | **G=138629.4 p=0** | G=6.9 p=0.44 | G=0.0 p=0.99 | **G=6349.7 p=0** |
| Synthetic synthetic uniform+k_rfc6979 seed1 synthetic P-256 | 100000 | G=27.4 p=0.65 | G=2.1 p=0.72 | G=7.0 p=0.43 | G=0.0 p=0.99 | G=2.2 p=0.14 |
| Synthetic synthetic uniform+k_top8zero seed1 synthetic P-256 | 100000 | G=25.8 p=0.73 | G=6.3 p=0.18 | G=3.5 p=0.83 | G=0.0 p=0.99 | G=-0.0 p=1 |
| Synthetic synthetic uniform+k_uniform seed1 synthetic P-256 | 100000 | G=37.0 p=0.21 | G=10.2 p=0.038 | G=11.9 p=0.11 | G=0.0 p=0.99 | G=1.4 p=0.23 |
| Synthetic synthetic uniform+k_uniform seed2 synthetic P-256 | 100000 | G=35.4 p=0.27 | G=2.3 p=0.68 | G=7.9 p=0.34 | G=0.0 p=0.99 | G=0.4 p=0.54 |
| Library RustCrypto p256 0.13.2, k256 0.13.4, ed25519-dalek 2.1.1, x25519-dalek 2.0.1 run1 rust-crypto Ed25519 | 100000 | G=37.6 p=0.19 | G=3.8 p=0.44 | G=16.0 p=0.025 | - | G=0.5 p=0.48 |
| Library RustCrypto p256 0.13.2, k256 0.13.4, ed25519-dalek 2.1.1, x25519-dalek 2.0.1 run1 rust-crypto P-256 | 100000 | G=36.9 p=0.21 | G=6.3 p=0.18 | G=5.4 p=0.61 | G=0.0 p=0.99 | G=0.1 p=0.8 |
| Library RustCrypto p256 0.13.2, k256 0.13.4, ed25519-dalek 2.1.1, x25519-dalek 2.0.1 run1 rust-crypto X25519 | 100000 | G=35.5 p=0.27 | G=6.8 p=0.15 | G=2.0 p=0.96 | - | G=0.2 p=0.66 |
| Library RustCrypto p256 0.13.2, k256 0.13.4, ed25519-dalek 2.1.1, x25519-dalek 2.0.1 run1 rust-crypto secp256k1 | 100000 | G=25.8 p=0.73 | G=3.8 p=0.43 | G=6.6 p=0.47 | G=0.0 p=1 | G=0.0 p=0.86 |
| Library RustCrypto p256 0.13.2, k256 0.13.4, ed25519-dalek 2.1.1, x25519-dalek 2.0.1 run2 rust-crypto Ed25519 | 100000 | G=33.1 p=0.36 | G=4.3 p=0.36 | G=8.2 p=0.32 | - | G=0.0 p=0.91 |
| Library RustCrypto p256 0.13.2, k256 0.13.4, ed25519-dalek 2.1.1, x25519-dalek 2.0.1 run2 rust-crypto P-256 | 100000 | G=31.4 p=0.45 | G=2.7 p=0.61 | G=4.4 p=0.73 | G=0.0 p=0.99 | G=2.9 p=0.089 |
| Library RustCrypto p256 0.13.2, k256 0.13.4, ed25519-dalek 2.1.1, x25519-dalek 2.0.1 run2 rust-crypto X25519 | 100000 | G=34.3 p=0.31 | G=4.6 p=0.33 | G=8.2 p=0.32 | - | G=0.8 p=0.36 |
| Library RustCrypto p256 0.13.2, k256 0.13.4, ed25519-dalek 2.1.1, x25519-dalek 2.0.1 run2 rust-crypto secp256k1 | 100000 | G=31.0 p=0.46 | G=5.5 p=0.24 | G=15.2 p=0.033 | G=0.0 p=1 | G=4.2 p=0.039 |
| Synthetic synthetic uniform+k_uniform seed1 synthetic P-384 | 100000 | G=23.2 p=0.84 | G=2.4 p=0.66 | G=5.4 p=0.61 | G=0.0 p=1 | G=0.0 p=0.96 |
| Synthetic synthetic uniform+k_uniform seed1 synthetic secp256k1 | 100000 | G=37.9 p=0.18 | G=9.6 p=0.048 | G=3.7 p=0.81 | G=0.0 p=1 | G=1.2 p=0.27 |
| Synthetic synthetic uniform+k_uniform seed2 synthetic P-384 | 100000 | G=30.4 p=0.5 | G=5.8 p=0.22 | G=18.6 p=0.0095 | G=0.0 p=1 | G=2.5 p=0.11 |
| Synthetic synthetic uniform+k_uniform seed2 synthetic secp256k1 | 100000 | G=28.0 p=0.62 | G=3.5 p=0.48 | G=2.7 p=0.91 | G=0.0 p=1 | G=1.1 p=0.29 |
