# G test against the uniform model: nonce_v1

| source | keys | k_msb5 | k_deficit | k_lsb3 | low_s | r_len | s_len |
|---|---:|---|---|---|---|---|---|
| Library GnuPG (libgcrypt) 2.4.4 libgcrypt-1.10.3 run1 gpg P-256 | 180 | **G=0.0 p=1 +180 unexpected** | **G=0.0 p=1 +180 unexpected** | **G=0.0 p=1 +180 unexpected** | - | - | - |
| Library GnuPG (libgcrypt) 2.4.4 libgcrypt-1.10.3 run2 gpg P-256 | 180 | **G=0.0 p=1 +180 unexpected** | **G=0.0 p=1 +180 unexpected** | **G=0.0 p=1 +180 unexpected** | - | - | - |
| Library Go 1.24.7 run1 go P-256 | 3000 | G=13.4 p=0.57 | G=1.6 p=0.65 | G=10.2 p=0.18 | - | - | - |
| Library Go 1.24.7 run1 go P-384 | 3000 | G=8.3 p=0.91 | G=0.0 p=1 | G=8.5 p=0.29 | - | - | - |
| Library Go 1.24.7 run2 go P-256 | 3000 | G=8.0 p=0.92 | G=0.3 p=0.96 | G=10.4 p=0.17 | - | - | - |
| Library Go 1.24.7 run2 go P-384 | 3000 | G=9.5 p=0.85 | G=2.9 p=0.41 | G=12.6 p=0.084 | - | - | - |
| Library OpenSSL 3.0.13 run1 openssl-ecparam P-256 | 3000 | G=16.1 p=0.38 | G=2.9 p=0.41 | G=2.7 p=0.91 | - | - | - |
| Library OpenSSL 3.0.13 run1 openssl-ecparam secp256k1 | 3000 | G=8.0 p=0.92 | G=0.9 p=0.83 | G=7.1 p=0.42 | - | - | - |
| Library OpenSSL 3.0.13 run1 openssl-genpkey P-256 | 3000 | G=5.2 p=0.99 | G=0.8 p=0.86 | G=14.2 p=0.047 | - | - | - |
| Library OpenSSL 3.0.13 run1 openssl-genpkey P-384 | 3000 | G=12.6 p=0.63 | G=0.8 p=0.86 | G=3.8 p=0.81 | - | - | - |
| Library OpenSSL 3.0.13 run1 openssl-genpkey secp256k1 | 3000 | G=26.1 p=0.037 | G=8.9 p=0.03 | G=8.4 p=0.3 | - | - | - |
| Library OpenSSL 3.0.13 run2 openssl-ecparam P-256 | 3000 | G=16.1 p=0.37 | G=3.8 p=0.29 | G=14.7 p=0.04 | - | - | - |
| Library OpenSSL 3.0.13 run2 openssl-ecparam secp256k1 | 3000 | G=10.4 p=0.79 | G=3.0 p=0.39 | G=7.7 p=0.36 | - | - | - |
| Library OpenSSL 3.0.13 run2 openssl-genpkey P-256 | 3000 | G=13.8 p=0.54 | G=4.9 p=0.18 | G=3.6 p=0.83 | - | - | - |
| Library OpenSSL 3.0.13 run2 openssl-genpkey P-384 | 3000 | G=13.8 p=0.54 | G=2.1 p=0.54 | G=4.3 p=0.74 | - | - | - |
| Library OpenSSL 3.0.13 run2 openssl-genpkey secp256k1 | 3000 | G=21.9 p=0.11 | G=3.0 p=0.39 | G=10.1 p=0.18 | - | - | - |
| Library libsecp256k1 (coincurve) 21.0.0 run1 coincurve secp256k1 | 3000 | G=39.1 p=0.00061 | G=6.4 p=0.094 | G=10.4 p=0.17 | - | - | - |
| Library libsecp256k1 (coincurve) 21.0.0 run2 coincurve secp256k1 | 3000 | G=40.2 p=0.00043 | G=12.8 p=0.0052 | G=15.0 p=0.036 | - | - | - |
| Library pycryptodome 4.6.0 run1 pycryptodome P-256 | 3000 | G=8.2 p=0.92 | G=0.4 p=0.93 | G=6.3 p=0.5 | - | - | - |
| Library pycryptodome 4.6.0 run1 pycryptodome-rfc6979 P-256 | 3000 | G=32.1 p=0.0063 | G=5.7 p=0.13 | G=9.7 p=0.21 | - | - | - |
| Library pycryptodome 4.6.0 run2 pycryptodome P-256 | 3000 | G=7.2 p=0.95 | G=0.7 p=0.88 | G=4.4 p=0.74 | - | - | - |
| Library pycryptodome 4.6.0 run2 pycryptodome-rfc6979 P-256 | 3000 | G=27.7 p=0.023 | G=3.4 p=0.34 | G=12.3 p=0.09 | - | - | - |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run1 python-cryptography P-256 | 3000 | G=17.0 p=0.32 | G=3.1 p=0.38 | G=10.8 p=0.15 | - | - | - |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run1 python-cryptography P-384 | 3000 | G=9.0 p=0.88 | G=3.2 p=0.36 | G=11.2 p=0.13 | - | - | - |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run1 python-cryptography secp256k1 | 3000 | G=13.8 p=0.54 | G=5.9 p=0.12 | G=7.9 p=0.34 | - | - | - |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run2 python-cryptography P-256 | 3000 | G=5.4 p=0.99 | G=1.5 p=0.68 | G=8.3 p=0.31 | - | - | - |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run2 python-cryptography P-384 | 3000 | G=13.5 p=0.57 | G=1.0 p=0.81 | G=14.3 p=0.047 | - | - | - |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run2 python-cryptography secp256k1 | 3000 | G=13.8 p=0.54 | G=2.8 p=0.42 | G=1.5 p=0.98 | - | - | - |
| Library python-ecdsa 0.19.2 run1 python-ecdsa P-256 | 3000 | G=9.0 p=0.88 | G=4.6 p=0.2 | G=13.5 p=0.061 | - | - | - |
| Library python-ecdsa 0.19.2 run1 python-ecdsa secp256k1 | 3000 | G=11.0 p=0.75 | G=0.5 p=0.91 | G=6.0 p=0.54 | - | - | - |
| Library python-ecdsa 0.19.2 run1 python-ecdsa-rfc6979 P-256 | 3000 | G=24.2 p=0.061 | G=0.1 p=1 | G=16.0 p=0.025 | - | - | - |
| Library python-ecdsa 0.19.2 run2 python-ecdsa P-256 | 3000 | G=16.9 p=0.32 | G=6.8 p=0.08 | G=12.6 p=0.083 | - | - | - |
| Library python-ecdsa 0.19.2 run2 python-ecdsa secp256k1 | 3000 | G=19.3 p=0.2 | G=2.1 p=0.55 | G=5.2 p=0.64 | - | - | - |
| Library python-ecdsa 0.19.2 run2 python-ecdsa-rfc6979 P-256 | 3000 | G=37.1 p=0.0012 | G=2.6 p=0.46 | G=6.9 p=0.44 | - | - | - |
| Synthetic synthetic clamp+k_uniform seed1 synthetic P-256 | 3000 | G=12.9 p=0.61 | G=2.9 p=0.4 | G=2.4 p=0.94 | - | - | - |
| Synthetic synthetic halfrange+k_uniform seed1 synthetic P-256 | 3000 | G=11.6 p=0.71 | G=1.0 p=0.8 | G=3.1 p=0.87 | - | - | - |
| Synthetic synthetic lsbzero+k_uniform seed1 synthetic P-256 | 3000 | G=13.1 p=0.6 | G=4.5 p=0.21 | G=9.0 p=0.25 | - | - | - |
| Synthetic synthetic modred64+k_uniform seed1 synthetic P-256 | 3000 | G=15.7 p=0.4 | G=1.4 p=0.71 | G=9.3 p=0.23 | - | - | - |
| Synthetic synthetic short+k_uniform seed1 synthetic P-256 | 3000 | G=6.3 p=0.97 | G=3.0 p=0.39 | G=5.8 p=0.56 | - | - | - |
| Synthetic synthetic topbit+k_uniform seed1 synthetic P-256 | 3000 | G=16.8 p=0.33 | G=0.3 p=0.96 | G=3.8 p=0.81 | - | - | - |
| Synthetic synthetic uniform+k_highs seed1 synthetic P-256 | 3000 | G=17.2 p=0.31 | G=4.4 p=0.22 | G=8.1 p=0.32 | - | - | - |
| Synthetic synthetic uniform+k_lsbzero seed1 synthetic P-256 | 3000 | G=12.6 p=0.63 | G=0.4 p=0.94 | **G=8317.8 p=0** | - | - | - |
| Synthetic synthetic uniform+k_rfc6979 seed1 synthetic P-256 | 3000 | G=22.6 p=0.092 | G=2.7 p=0.45 | G=32.0 p=4.1e-05 | - | - | - |
| Synthetic synthetic uniform+k_top8zero seed1 synthetic P-256 | 3000 | **G=16635.5 p=0** | **G=12476.6 p=0** | G=12.9 p=0.075 | - | - | - |
| Synthetic synthetic uniform+k_uniform seed1 synthetic P-256 | 3000 | G=10.2 p=0.81 | G=0.7 p=0.87 | G=12.3 p=0.09 | - | - | - |
| Synthetic synthetic uniform+k_uniform seed2 synthetic P-256 | 3000 | G=8.5 p=0.9 | G=1.0 p=0.81 | G=13.3 p=0.065 | - | - | - |
