# G test against the uniform model: scalar_v1

| source | keys | msb5 | deficit | lsb3 | wrap | clamped |
|---|---:|---|---|---|---|---|
| Library Go 1.24.7 run1 go Ed25519 | 100000 | G=29.8 p=0.53 | G=5.6 p=0.23 | G=7.3 p=0.4 | - | G=0.3 p=0.59 |
| Library Go 1.24.7 run1 go P-256 | 100000 | G=35.5 p=0.27 | G=5.9 p=0.21 | G=12.1 p=0.098 | G=0.0 p=0.99 | G=1.7 p=0.19 |
| Library Go 1.24.7 run1 go P-384 | 100000 | G=29.7 p=0.54 | G=1.2 p=0.88 | G=3.5 p=0.83 | G=0.0 p=1 | G=0.0 p=0.96 |
| Library Go 1.24.7 run1 go X25519 | 100000 | G=35.1 p=0.28 | G=5.0 p=0.28 | G=1.0 p=0.99 | - | G=0.8 p=0.38 |
| Library Go 1.24.7 run2 go Ed25519 | 100000 | G=25.6 p=0.74 | G=2.3 p=0.67 | G=2.8 p=0.9 | - | G=0.8 p=0.37 |
| Library Go 1.24.7 run2 go P-256 | 100000 | G=28.4 p=0.6 | G=5.4 p=0.25 | G=4.6 p=0.71 | G=0.0 p=0.99 | G=1.6 p=0.2 |
| Library Go 1.24.7 run2 go P-384 | 100000 | G=33.5 p=0.35 | G=10.0 p=0.04 | G=3.5 p=0.84 | G=0.0 p=1 | G=3.3 p=0.071 |
| Library Go 1.24.7 run2 go X25519 | 100000 | G=33.1 p=0.36 | G=5.2 p=0.27 | G=5.0 p=0.66 | - | G=5.1 p=0.023 |
| Library OpenSSL 3.0.13 run1 openssl-ecparam P-256 | 100000 | G=40.1 p=0.13 | G=6.7 p=0.15 | G=3.5 p=0.84 | G=0.0 p=0.99 | G=0.4 p=0.52 |
| Library OpenSSL 3.0.13 run1 openssl-genpkey Ed25519 | 100000 | G=37.3 p=0.2 | G=9.2 p=0.057 | G=10.3 p=0.17 | - | G=1.7 p=0.2 |
| Library OpenSSL 3.0.13 run1 openssl-genpkey P-256 | 100000 | G=32.8 p=0.38 | G=4.0 p=0.41 | G=7.8 p=0.35 | G=0.0 p=0.99 | G=0.1 p=0.76 |
| Library OpenSSL 3.0.13 run1 openssl-genpkey P-384 | 100000 | G=20.3 p=0.93 | G=4.0 p=0.4 | G=11.3 p=0.13 | G=0.0 p=1 | G=0.8 p=0.36 |
| Library OpenSSL 3.0.13 run1 openssl-genpkey X25519 | 100000 | **G=277262.1 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library OpenSSL 3.0.13 run1 openssl-genpkey secp256k1 | 100000 | G=30.4 p=0.5 | G=1.8 p=0.77 | G=2.5 p=0.93 | G=0.0 p=1 | G=0.6 p=0.46 |
| Library OpenSSL 3.0.13 run2 openssl-genpkey P-256 | 100000 | G=29.4 p=0.55 | G=3.1 p=0.54 | G=5.8 p=0.56 | G=0.0 p=0.99 | G=0.3 p=0.59 |
| Library OpenSSL 3.0.13 run2 openssl-genpkey P-384 | 100000 | G=37.4 p=0.2 | G=10.0 p=0.041 | G=3.9 p=0.79 | G=0.0 p=1 | G=1.9 p=0.17 |
| Library OpenSSL 3.0.13 run2 openssl-genpkey X25519 | 100000 | **G=277266.1 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library OpenSSL 3.0.13 run2 openssl-genpkey secp256k1 | 100000 | G=26.7 p=0.69 | G=1.0 p=0.91 | G=12.3 p=0.091 | G=0.0 p=1 | G=1.1 p=0.29 |
| Library libsecp256k1 (coincurve) 21.0.0 run1 coincurve secp256k1 | 100000 | G=23.2 p=0.84 | G=3.4 p=0.49 | G=7.4 p=0.39 | G=0.0 p=1 | G=3.8 p=0.051 |
| Library libsecp256k1 (coincurve) 21.0.0 run2 coincurve secp256k1 | 100000 | G=27.7 p=0.63 | G=5.2 p=0.27 | G=2.1 p=0.96 | G=0.0 p=1 | G=1.3 p=0.26 |
| Library libsodium (PyNaCl) 1.6.2 (libsodium ?) run1 pynacl Ed25519 | 100000 | G=22.1 p=0.88 | G=0.8 p=0.94 | G=8.2 p=0.31 | - | G=0.7 p=0.4 |
| Library libsodium (PyNaCl) 1.6.2 (libsodium ?) run1 pynacl X25519 | 100000 | G=22.5 p=0.87 | G=1.3 p=0.86 | G=7.4 p=0.39 | - | G=0.2 p=0.69 |
| Library libsodium (PyNaCl) 1.6.2 (libsodium ?) run2 pynacl Ed25519 | 100000 | G=37.6 p=0.19 | G=4.5 p=0.34 | G=2.0 p=0.96 | - | G=0.2 p=0.64 |
| Library libsodium (PyNaCl) 1.6.2 (libsodium ?) run2 pynacl X25519 | 100000 | G=27.4 p=0.65 | G=0.7 p=0.95 | G=7.8 p=0.35 | - | G=0.4 p=0.54 |
| Library pycryptodome 4.6.0 run1 pycryptodome Ed25519 | 100000 | G=18.3 p=0.97 | G=1.6 p=0.81 | G=3.9 p=0.79 | - | G=0.0 p=0.94 |
| Library pycryptodome 4.6.0 run1 pycryptodome P-256 | 100000 | G=42.3 p=0.085 | G=2.7 p=0.61 | G=1.9 p=0.97 | G=0.0 p=0.99 | G=0.1 p=0.76 |
| Library pycryptodome 4.6.0 run1 pycryptodome-rfc6979 P-256 | 100000 | G=17.9 p=0.97 | G=1.7 p=0.79 | G=4.5 p=0.72 | G=0.0 p=0.99 | G=0.0 p=0.99 |
| Library pycryptodome 4.6.0 run2 pycryptodome Ed25519 | 100000 | G=23.7 p=0.82 | G=1.8 p=0.78 | G=9.4 p=0.22 | - | G=0.0 p=0.94 |
| Library pycryptodome 4.6.0 run2 pycryptodome P-256 | 100000 | G=20.6 p=0.92 | G=2.1 p=0.72 | G=7.3 p=0.39 | G=0.0 p=0.99 | G=0.1 p=0.79 |
| Library pycryptodome 4.6.0 run2 pycryptodome-rfc6979 P-256 | 100000 | G=26.5 p=0.7 | G=4.2 p=0.38 | G=7.5 p=0.38 | G=0.0 p=0.99 | G=3.0 p=0.083 |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run1 python-cryptography Ed25519 | 100000 | G=30.2 p=0.51 | G=2.9 p=0.57 | G=6.9 p=0.44 | - | G=0.8 p=0.38 |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run1 python-cryptography P-256 | 100000 | G=30.6 p=0.49 | G=5.0 p=0.29 | G=6.7 p=0.46 | G=0.0 p=0.99 | G=0.2 p=0.65 |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run1 python-cryptography P-384 | 100000 | G=24.7 p=0.78 | G=2.1 p=0.71 | G=9.4 p=0.23 | G=0.0 p=1 | G=3.9 p=0.049 |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run1 python-cryptography X25519 | 100000 | **G=277268.7 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run1 python-cryptography secp256k1 | 100000 | G=31.8 p=0.42 | G=0.5 p=0.98 | G=7.0 p=0.43 | G=0.0 p=1 | G=0.0 p=1 |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run2 python-cryptography Ed25519 | 100000 | G=34.4 p=0.31 | G=0.9 p=0.92 | G=7.4 p=0.39 | - | G=0.0 p=0.97 |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run2 python-cryptography P-256 | 100000 | G=29.9 p=0.52 | G=2.3 p=0.68 | G=3.7 p=0.82 | G=0.0 p=0.99 | G=0.1 p=0.72 |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run2 python-cryptography P-384 | 100000 | G=24.5 p=0.79 | G=4.0 p=0.41 | G=7.0 p=0.43 | G=0.0 p=1 | G=2.7 p=0.1 |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run2 python-cryptography X25519 | 100000 | **G=277265.1 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run2 python-cryptography secp256k1 | 100000 | G=38.4 p=0.17 | G=2.6 p=0.63 | G=4.5 p=0.72 | G=0.0 p=1 | G=2.8 p=0.093 |
| Library python-ecdsa 0.19.2 run1 python-ecdsa P-256 | 100000 | G=21.9 p=0.89 | G=2.6 p=0.63 | G=12.9 p=0.075 | G=0.0 p=0.99 | G=0.1 p=0.72 |
| Library python-ecdsa 0.19.2 run1 python-ecdsa secp256k1 | 100000 | G=23.0 p=0.85 | G=1.3 p=0.86 | G=3.5 p=0.83 | G=0.0 p=1 | G=0.1 p=0.72 |
| Library python-ecdsa 0.19.2 run1 python-ecdsa-rfc6979 P-256 | 100000 | G=28.6 p=0.59 | G=2.3 p=0.68 | G=6.9 p=0.43 | G=0.0 p=0.99 | G=0.0 p=0.93 |
| Library python-ecdsa 0.19.2 run2 python-ecdsa P-256 | 100000 | G=24.9 p=0.77 | G=1.0 p=0.92 | G=4.9 p=0.67 | G=0.0 p=0.99 | G=0.2 p=0.66 |
| Library python-ecdsa 0.19.2 run2 python-ecdsa secp256k1 | 100000 | G=24.6 p=0.78 | G=1.0 p=0.91 | G=2.1 p=0.95 | G=0.0 p=1 | G=0.9 p=0.35 |
| Library python-ecdsa 0.19.2 run2 python-ecdsa-rfc6979 P-256 | 100000 | G=29.6 p=0.54 | G=11.3 p=0.023 | G=4.4 p=0.73 | G=0.0 p=0.99 | G=1.0 p=0.33 |
| Synthetic synthetic clamp+k_uniform seed1 synthetic P-256 | 100000 | **G=277266.1 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | G=0.0 p=0.99 | **G=693147.2 p=0** |
| Synthetic synthetic modred64+k_uniform seed1 synthetic P-256 | 100000 | G=32.8 p=0.38 | G=5.3 p=0.26 | G=9.2 p=0.24 | G=0.0 p=0.99 | G=0.6 p=0.44 |
| Synthetic synthetic short+k_uniform seed1 synthetic P-256 | 100000 | **G=693147.2 p=0** | **G=554517.7 p=0** | G=3.9 p=0.79 | G=0.0 p=0.99 | **G=6349.7 p=0** |
| Synthetic synthetic topbit+k_uniform seed1 synthetic P-256 | 100000 | **G=138644.1 p=0** | **G=138629.4 p=0** | G=6.9 p=0.44 | G=0.0 p=0.99 | **G=6349.7 p=0** |
| Synthetic synthetic uniform+k_rfc6979 seed1 synthetic P-256 | 100000 | G=27.4 p=0.65 | G=2.1 p=0.72 | G=7.0 p=0.43 | G=0.0 p=0.99 | G=2.2 p=0.14 |
| Synthetic synthetic uniform+k_top8zero seed1 synthetic P-256 | 100000 | G=25.8 p=0.73 | G=6.3 p=0.18 | G=3.5 p=0.83 | G=0.0 p=0.99 | G=-0.0 p=1 |
| Synthetic synthetic uniform+k_uniform seed1 synthetic P-256 | 100000 | G=37.0 p=0.21 | G=10.2 p=0.038 | G=11.9 p=0.11 | G=0.0 p=0.99 | G=1.4 p=0.23 |
| Synthetic synthetic uniform+k_uniform seed2 synthetic P-256 | 100000 | G=35.4 p=0.27 | G=2.3 p=0.68 | G=7.9 p=0.34 | G=0.0 p=0.99 | G=0.4 p=0.54 |
| Library GnuPG (libgcrypt) 2.4.4 libgcrypt-1.10.3 run1 gpg Ed25519 | 10000 | G=40.7 p=0.11 | G=6.1 p=0.19 | G=7.8 p=0.35 | - | G=1.0 p=0.32 |
| Library GnuPG (libgcrypt) 2.4.4 libgcrypt-1.10.3 run1 gpg P-256 | 10000 | G=32.5 p=0.39 | G=6.0 p=0.2 | G=5.6 p=0.59 | G=0.0 p=1 | G=0.1 p=0.71 |
| Library GnuPG (libgcrypt) 2.4.4 libgcrypt-1.10.3 run1 gpg X25519 | 10000 | **G=27730.8 p=0** | **G=27725.9 p=0** | **G=41588.8 p=0** | - | **G=69314.7 p=0** |
| Library GnuPG (libgcrypt) 2.4.4 libgcrypt-1.10.3 run2 gpg Ed25519 | 10000 | G=28.3 p=0.6 | G=3.1 p=0.54 | G=7.7 p=0.36 | - | G=0.8 p=0.37 |
| Library GnuPG (libgcrypt) 2.4.4 libgcrypt-1.10.3 run2 gpg P-256 | 10000 | G=33.6 p=0.34 | G=3.0 p=0.56 | G=10.5 p=0.16 | G=0.0 p=1 | G=0.2 p=0.67 |
| Library GnuPG (libgcrypt) 2.4.4 libgcrypt-1.10.3 run2 gpg X25519 | 10000 | **G=27733.8 p=0** | **G=27725.9 p=0** | **G=41588.8 p=0** | - | **G=69314.7 p=0** |
| Library OpenSSL 3.0.13 run2 openssl-ecparam P-256 | 100000 | G=46.2 p=0.039 | G=6.5 p=0.17 | G=4.7 p=0.7 | G=0.0 p=0.99 | G=0.2 p=0.64 |
| Library OpenSSL 3.0.13 run2 openssl-genpkey Ed25519 | 100000 | G=22.8 p=0.85 | G=1.0 p=0.91 | G=11.1 p=0.13 | - | G=2.5 p=0.12 |
