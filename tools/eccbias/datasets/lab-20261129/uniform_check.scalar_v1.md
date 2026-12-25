# G test against the uniform model: scalar_v1

| source | keys | msb5 | deficit | lsb3 | wrap | clamped |
|---|---:|---|---|---|---|---|
| Library GnuPG (libgcrypt) 2.4.4 libgcrypt-1.10.3 run1 gpg Ed25519 | 60 | G=45.2 p=0.048 | G=7.7 p=0.1 | G=3.1 p=0.88 | - | G=3.8 p=0.051 |
| Library GnuPG (libgcrypt) 2.4.4 libgcrypt-1.10.3 run1 gpg P-256 | 60 | G=29.1 p=0.57 | G=3.1 p=0.54 | G=7.5 p=0.38 | G=0.0 p=1 | G=0.5 p=0.48 |
| Library GnuPG (libgcrypt) 2.4.4 libgcrypt-1.10.3 run1 gpg X25519 | 60 | **G=176.7 p=2.5e-22** | **G=166.4 p=6.3e-35** | **G=249.5 p=3.5e-50** | - | **G=415.9 p=1.9e-92** |
| Library GnuPG (libgcrypt) 2.4.4 libgcrypt-1.10.3 run2 gpg Ed25519 | 60 | G=30.1 p=0.51 | G=0.6 p=0.96 | G=9.5 p=0.22 | - | G=0.5 p=0.48 |
| Library GnuPG (libgcrypt) 2.4.4 libgcrypt-1.10.3 run2 gpg P-256 | 60 | G=31.2 p=0.46 | G=2.8 p=0.6 | G=4.8 p=0.69 | G=0.0 p=1 | G=0.6 p=0.44 |
| Library GnuPG (libgcrypt) 2.4.4 libgcrypt-1.10.3 run2 gpg X25519 | 60 | **G=177.8 p=1.6e-22** | **G=166.4 p=6.3e-35** | **G=249.5 p=3.5e-50** | - | **G=415.9 p=1.9e-92** |
| Library Go 1.24.7 run1 go Ed25519 | 1000 | G=20.8 p=0.92 | G=0.1 p=1 | G=5.4 p=0.61 | - | G=0.2 p=0.68 |
| Library Go 1.24.7 run1 go P-256 | 1000 | G=42.3 p=0.084 | G=3.8 p=0.44 | G=4.6 p=0.71 | G=0.0 p=1 | G=2.9 p=0.09 |
| Library Go 1.24.7 run1 go P-384 | 1000 | G=39.0 p=0.15 | G=3.8 p=0.44 | G=3.6 p=0.83 | G=0.0 p=1 | G=0.0 p=0.89 |
| Library Go 1.24.7 run1 go X25519 | 1000 | G=34.9 p=0.29 | G=6.3 p=0.18 | G=5.6 p=0.59 | - | G=3.9 p=0.048 |
| Library Go 1.24.7 run2 go Ed25519 | 1000 | G=31.3 p=0.45 | G=8.8 p=0.066 | G=2.6 p=0.92 | - | G=1.4 p=0.24 |
| Library Go 1.24.7 run2 go P-256 | 1000 | G=37.2 p=0.21 | G=8.5 p=0.074 | G=7.1 p=0.41 | G=0.0 p=1 | G=0.6 p=0.43 |
| Library Go 1.24.7 run2 go P-384 | 1000 | G=40.6 p=0.12 | G=11.7 p=0.02 | G=5.1 p=0.65 | G=0.0 p=1 | G=1.0 p=0.31 |
| Library Go 1.24.7 run2 go X25519 | 1000 | G=35.4 p=0.27 | G=4.5 p=0.34 | G=10.0 p=0.19 | - | G=0.2 p=0.62 |
| Library OpenSSL 3.0.13 run1 openssl-ecparam P-256 | 1000 | G=35.2 p=0.27 | G=3.7 p=0.44 | G=8.6 p=0.28 | G=0.0 p=1 | G=0.6 p=0.43 |
| Library OpenSSL 3.0.13 run1 openssl-ecparam secp256k1 | 1000 | G=32.1 p=0.41 | G=4.2 p=0.38 | G=7.8 p=0.35 | G=0.0 p=1 | G=0.1 p=0.82 |
| Library OpenSSL 3.0.13 run1 openssl-genpkey Ed25519 | 1000 | G=24.6 p=0.79 | G=1.8 p=0.78 | G=8.6 p=0.28 | - | G=0.4 p=0.5 |
| Library OpenSSL 3.0.13 run1 openssl-genpkey P-256 | 1000 | G=27.2 p=0.66 | G=1.8 p=0.77 | G=7.6 p=0.37 | G=0.0 p=1 | G=0.2 p=0.68 |
| Library OpenSSL 3.0.13 run1 openssl-genpkey P-384 | 1000 | G=32.5 p=0.39 | G=3.6 p=0.46 | G=6.8 p=0.45 | G=0.0 p=1 | G=0.1 p=0.82 |
| Library OpenSSL 3.0.13 run1 openssl-genpkey X25519 | 1000 | **G=2779.3 p=0** | **G=2772.6 p=0** | **G=4158.9 p=0** | - | **G=6931.5 p=0** |
| Library OpenSSL 3.0.13 run1 openssl-genpkey secp256k1 | 1000 | G=30.9 p=0.47 | G=7.0 p=0.14 | G=8.6 p=0.28 | G=0.0 p=1 | G=0.0 p=0.96 |
| Library OpenSSL 3.0.13 run2 openssl-ecparam P-256 | 1000 | G=11.3 p=1 | G=2.3 p=0.67 | G=20.8 p=0.0041 | G=0.0 p=1 | G=1.8 p=0.17 |
| Library OpenSSL 3.0.13 run2 openssl-ecparam secp256k1 | 1000 | G=23.2 p=0.84 | G=1.2 p=0.87 | G=8.4 p=0.3 | G=0.0 p=1 | G=1.4 p=0.24 |
| Library OpenSSL 3.0.13 run2 openssl-genpkey Ed25519 | 1000 | G=47.2 p=0.032 | G=13.4 p=0.0096 | G=5.5 p=0.59 | - | G=0.0 p=0.89 |
| Library OpenSSL 3.0.13 run2 openssl-genpkey P-256 | 1000 | G=43.7 p=0.065 | G=8.4 p=0.077 | G=5.5 p=0.6 | G=0.0 p=1 | G=0.6 p=0.43 |
| Library OpenSSL 3.0.13 run2 openssl-genpkey P-384 | 1000 | G=24.2 p=0.8 | G=3.4 p=0.5 | G=10.7 p=0.15 | G=0.0 p=1 | G=0.1 p=0.82 |
| Library OpenSSL 3.0.13 run2 openssl-genpkey X25519 | 1000 | **G=2773.9 p=0** | **G=2772.6 p=0** | **G=4158.9 p=0** | - | **G=6931.5 p=0** |
| Library OpenSSL 3.0.13 run2 openssl-genpkey secp256k1 | 1000 | G=45.1 p=0.049 | G=6.2 p=0.19 | G=8.0 p=0.33 | G=0.0 p=1 | G=2.9 p=0.09 |
| Library libsecp256k1 (coincurve) 21.0.0 run1 coincurve secp256k1 | 1000 | G=34.5 p=0.3 | G=5.8 p=0.22 | G=7.1 p=0.42 | G=0.0 p=1 | G=1.9 p=0.17 |
| Library libsecp256k1 (coincurve) 21.0.0 run2 coincurve secp256k1 | 1000 | G=21.7 p=0.89 | G=3.6 p=0.46 | G=4.1 p=0.77 | G=0.0 p=1 | G=0.6 p=0.43 |
| Library libsodium (PyNaCl) 1.6.2 (libsodium ?) run1 pynacl Ed25519 | 1000 | G=38.1 p=0.18 | G=4.2 p=0.38 | G=2.2 p=0.95 | - | G=2.3 p=0.13 |
| Library libsodium (PyNaCl) 1.6.2 (libsodium ?) run1 pynacl X25519 | 1000 | G=29.1 p=0.56 | G=3.4 p=0.5 | G=2.4 p=0.94 | - | G=2.3 p=0.13 |
| Library libsodium (PyNaCl) 1.6.2 (libsodium ?) run2 pynacl Ed25519 | 1000 | G=23.2 p=0.84 | G=1.7 p=0.78 | G=8.3 p=0.31 | - | G=0.7 p=0.4 |
| Library libsodium (PyNaCl) 1.6.2 (libsodium ?) run2 pynacl X25519 | 1000 | G=32.6 p=0.39 | G=3.3 p=0.5 | G=9.4 p=0.23 | - | G=0.1 p=0.82 |
| Library pycryptodome 4.6.0 run1 pycryptodome Ed25519 | 1000 | G=24.1 p=0.81 | G=0.5 p=0.97 | G=4.0 p=0.78 | - | G=0.7 p=0.4 |
| Library pycryptodome 4.6.0 run1 pycryptodome P-256 | 1000 | G=31.8 p=0.43 | G=4.3 p=0.37 | G=10.1 p=0.18 | G=0.0 p=1 | G=0.0 p=0.89 |
| Library pycryptodome 4.6.0 run1 pycryptodome-rfc6979 P-256 | 1000 | G=35.0 p=0.28 | G=0.3 p=0.99 | G=7.6 p=0.37 | G=0.0 p=1 | G=0.2 p=0.62 |
| Library pycryptodome 4.6.0 run2 pycryptodome Ed25519 | 1000 | G=39.6 p=0.14 | G=4.2 p=0.38 | G=7.9 p=0.34 | - | G=1.4 p=0.24 |
| Library pycryptodome 4.6.0 run2 pycryptodome P-256 | 1000 | G=22.9 p=0.85 | G=4.2 p=0.37 | G=1.6 p=0.98 | G=0.0 p=1 | G=1.4 p=0.24 |
| Library pycryptodome 4.6.0 run2 pycryptodome-rfc6979 P-256 | 1000 | G=33.9 p=0.33 | G=1.9 p=0.75 | G=5.8 p=0.57 | G=0.0 p=1 | G=0.2 p=0.62 |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run1 python-cryptography Ed25519 | 1000 | G=20.2 p=0.93 | G=4.8 p=0.31 | G=8.5 p=0.29 | - | G=0.6 p=0.43 |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run1 python-cryptography P-256 | 1000 | G=30.7 p=0.48 | G=5.5 p=0.24 | G=13.7 p=0.056 | G=0.0 p=1 | G=1.0 p=0.31 |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run1 python-cryptography P-384 | 1000 | G=42.6 p=0.079 | G=1.8 p=0.76 | G=4.9 p=0.67 | G=0.0 p=1 | G=0.2 p=0.68 |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run1 python-cryptography X25519 | 1000 | **G=2788.1 p=0** | **G=2772.6 p=0** | **G=4158.9 p=0** | - | **G=6931.5 p=0** |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run1 python-cryptography secp256k1 | 1000 | G=25.4 p=0.75 | G=5.6 p=0.23 | G=4.5 p=0.72 | G=0.0 p=1 | G=1.4 p=0.24 |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run2 python-cryptography Ed25519 | 1000 | G=25.8 p=0.73 | G=0.7 p=0.95 | G=7.8 p=0.35 | - | G=0.1 p=0.75 |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run2 python-cryptography P-256 | 1000 | G=30.7 p=0.48 | G=2.8 p=0.59 | G=3.6 p=0.83 | G=0.0 p=1 | G=0.1 p=0.82 |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run2 python-cryptography P-384 | 1000 | G=38.1 p=0.18 | G=8.0 p=0.09 | G=9.5 p=0.22 | G=0.0 p=1 | G=0.2 p=0.68 |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run2 python-cryptography X25519 | 1000 | **G=2774.8 p=0** | **G=2772.6 p=0** | **G=4158.9 p=0** | - | **G=6931.5 p=0** |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run2 python-cryptography secp256k1 | 1000 | G=38.4 p=0.17 | G=3.2 p=0.52 | G=5.7 p=0.58 | G=0.0 p=1 | G=1.4 p=0.24 |
| Library python-ecdsa 0.19.2 run1 python-ecdsa P-256 | 1000 | G=31.4 p=0.45 | G=4.4 p=0.35 | G=5.9 p=0.55 | G=0.0 p=1 | G=0.1 p=0.82 |
| Library python-ecdsa 0.19.2 run1 python-ecdsa secp256k1 | 1000 | G=48.8 p=0.022 | G=6.6 p=0.16 | G=9.4 p=0.22 | G=0.0 p=1 | G=0.2 p=0.68 |
| Library python-ecdsa 0.19.2 run1 python-ecdsa-rfc6979 P-256 | 1000 | G=25.5 p=0.74 | G=5.3 p=0.26 | G=9.0 p=0.25 | G=0.0 p=1 | G=1.0 p=0.33 |
| Library python-ecdsa 0.19.2 run2 python-ecdsa P-256 | 1000 | G=34.9 p=0.29 | G=3.7 p=0.45 | G=7.7 p=0.36 | G=0.0 p=1 | G=0.7 p=0.4 |
| Library python-ecdsa 0.19.2 run2 python-ecdsa secp256k1 | 1000 | G=34.9 p=0.29 | G=2.6 p=0.64 | G=3.9 p=0.79 | G=0.0 p=1 | G=0.4 p=0.55 |
| Library python-ecdsa 0.19.2 run2 python-ecdsa-rfc6979 P-256 | 1000 | G=29.9 p=0.52 | G=7.2 p=0.12 | G=8.5 p=0.29 | G=0.0 p=1 | G=0.2 p=0.68 |
| Synthetic synthetic clamp+k_uniform seed1 synthetic P-256 | 1000 | **G=2778.2 p=0** | **G=2772.6 p=0** | **G=4158.9 p=0** | G=0.0 p=1 | **G=6931.5 p=0** |
| Synthetic synthetic halfrange+k_uniform seed1 synthetic P-256 | 1000 | **G=1410.4 p=3.4e-277** | **G=1393.0 p=2.3e-300** | G=6.7 p=0.46 | G=0.0 p=1 | **G=42.2 p=8.2e-11** |
| Synthetic synthetic lsbzero+k_uniform seed1 synthetic P-256 | 1000 | G=38.2 p=0.17 | G=11.8 p=0.019 | **G=1388.6 p=1.1e-295** | G=0.0 p=1 | G=14.1 p=0.00017 |
| Synthetic synthetic modred+k_uniform seed1 synthetic toy | 1000 | **G=98.4 p=2.5e-12** | **G=46.7 p=1.8e-09** | G=7.0 p=0.43 | **G=91.6 p=1.1e-21** | G=0.2 p=0.66 |
| Synthetic synthetic modred64+k_uniform seed1 synthetic P-256 | 1000 | G=23.9 p=0.81 | G=1.6 p=0.8 | G=8.3 p=0.31 | G=0.0 p=1 | G=1.4 p=0.24 |
| Synthetic synthetic modred64+k_uniform seed1 synthetic toy | 1000 | G=22.3 p=0.33 | G=1.0 p=0.92 | G=10.8 p=0.15 | G=0.2 p=0.7 | G=1.3 p=0.26 |
| Synthetic synthetic short+k_uniform seed1 synthetic P-256 | 1000 | **G=6931.5 p=0** | **G=5545.2 p=0** | G=6.5 p=0.49 | G=0.0 p=1 | **G=63.5 p=1.6e-15** |
| Synthetic synthetic topbit+k_uniform seed1 synthetic P-256 | 1000 | **G=1394.4 p=8.5e-274** | **G=1386.3 p=6.5e-299** | G=7.2 p=0.41 | G=0.0 p=1 | **G=63.5 p=1.6e-15** |
| Synthetic synthetic uniform+k_highs seed1 synthetic P-256 | 1000 | G=30.6 p=0.49 | G=6.2 p=0.19 | G=5.2 p=0.63 | G=0.0 p=1 | G=4.8 p=0.029 |
| Synthetic synthetic uniform+k_lsbzero seed1 synthetic P-256 | 1000 | G=37.2 p=0.2 | G=1.1 p=0.89 | G=9.6 p=0.21 | G=0.0 p=1 | G=0.2 p=0.68 |
| Synthetic synthetic uniform+k_rfc6979 seed1 synthetic P-256 | 1000 | G=33.9 p=0.33 | G=5.3 p=0.26 | G=7.9 p=0.35 | G=0.0 p=1 | G=1.4 p=0.24 |
| Synthetic synthetic uniform+k_top8zero seed1 synthetic P-256 | 1000 | G=18.3 p=0.97 | G=0.3 p=0.99 | G=5.4 p=0.61 | G=0.0 p=1 | G=0.6 p=0.43 |
| Synthetic synthetic uniform+k_uniform seed1 synthetic P-256 | 1000 | G=32.5 p=0.39 | G=8.5 p=0.075 | G=6.8 p=0.45 | G=0.0 p=1 | G=0.2 p=0.62 |
| Synthetic synthetic uniform+k_uniform seed1 synthetic toy | 1000 | G=9.2 p=0.98 | G=2.6 p=0.63 | G=4.9 p=0.67 | G=0.9 p=0.33 | G=0.0 p=0.88 |
| Synthetic synthetic uniform+k_uniform seed2 synthetic P-256 | 1000 | G=32.5 p=0.39 | G=3.0 p=0.55 | G=10.4 p=0.17 | G=0.0 p=1 | G=0.0 p=0.89 |
