# G test against the uniform model: nonce_v1

| source | keys | k_msb5 | k_deficit | k_lsb3 | low_s | r_len | s_len |
|---|---:|---|---|---|---|---|---|
| Library Go 1.24.7 run1 go P-256 | 300000 | G=15.1 p=0.45 | G=0.9 p=0.83 | G=5.3 p=0.62 | - | - | - |
| Library Go 1.24.7 run1 go P-384 | 300000 | G=16.8 p=0.33 | G=6.2 p=0.1 | G=8.2 p=0.32 | - | - | - |
| Library Go 1.24.7 run2 go P-256 | 300000 | G=19.0 p=0.21 | G=3.8 p=0.29 | G=4.6 p=0.71 | - | - | - |
| Library Go 1.24.7 run2 go P-384 | 300000 | G=23.0 p=0.085 | G=3.7 p=0.3 | G=11.1 p=0.13 | - | - | - |
| Library OpenSSL 3.0.13 run1 openssl-ecparam P-256 | 300000 | G=18.1 p=0.25 | G=2.0 p=0.58 | G=2.8 p=0.91 | - | - | - |
| Library OpenSSL 3.0.13 run1 openssl-genpkey P-256 | 300000 | G=21.9 p=0.11 | G=5.0 p=0.17 | G=15.7 p=0.028 | - | - | - |
| Library OpenSSL 3.0.13 run1 openssl-genpkey P-384 | 300000 | G=18.8 p=0.22 | G=5.7 p=0.13 | G=6.4 p=0.49 | - | - | - |
| Library OpenSSL 3.0.13 run1 openssl-genpkey secp256k1 | 300000 | G=14.1 p=0.52 | G=0.9 p=0.82 | G=1.7 p=0.98 | - | - | - |
| Library OpenSSL 3.0.13 run2 openssl-genpkey P-256 | 300000 | G=30.3 p=0.011 | G=13.0 p=0.0046 | G=18.0 p=0.012 | - | - | - |
| Library OpenSSL 3.0.13 run2 openssl-genpkey P-384 | 300000 | G=14.6 p=0.48 | G=1.1 p=0.79 | G=8.0 p=0.34 | - | - | - |
| Library OpenSSL 3.0.13 run2 openssl-genpkey secp256k1 | 300000 | G=17.0 p=0.32 | G=2.1 p=0.55 | G=4.5 p=0.72 | - | - | - |
| Library libsecp256k1 (coincurve) 21.0.0 run1 coincurve secp256k1 | 300000 | G=18.5 p=0.24 | G=0.1 p=0.99 | G=8.0 p=0.33 | - | - | - |
| Library libsecp256k1 (coincurve) 21.0.0 run2 coincurve secp256k1 | 300000 | G=17.3 p=0.3 | G=2.8 p=0.43 | G=10.0 p=0.19 | - | - | - |
| Library pycryptodome 4.6.0 run1 pycryptodome P-256 | 300000 | G=16.3 p=0.37 | G=4.4 p=0.22 | G=8.7 p=0.27 | - | - | - |
| Library pycryptodome 4.6.0 run1 pycryptodome-rfc6979 P-256 | 300000 | G=26.0 p=0.038 | G=0.7 p=0.87 | G=11.5 p=0.12 | - | - | - |
| Library pycryptodome 4.6.0 run2 pycryptodome P-256 | 300000 | G=10.8 p=0.76 | G=1.8 p=0.62 | G=3.7 p=0.81 | - | - | - |
| Library pycryptodome 4.6.0 run2 pycryptodome-rfc6979 P-256 | 300000 | G=14.7 p=0.47 | G=0.9 p=0.83 | G=16.0 p=0.025 | - | - | - |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run1 python-cryptography P-256 | 300000 | G=11.7 p=0.7 | G=0.5 p=0.93 | G=11.5 p=0.12 | - | - | - |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run1 python-cryptography P-384 | 300000 | G=9.3 p=0.86 | G=1.4 p=0.71 | G=3.2 p=0.87 | - | - | - |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run1 python-cryptography secp256k1 | 300000 | G=12.7 p=0.63 | G=0.1 p=0.99 | G=6.2 p=0.51 | - | - | - |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run2 python-cryptography P-256 | 300000 | G=20.7 p=0.15 | G=6.2 p=0.1 | G=9.1 p=0.25 | - | - | - |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run2 python-cryptography P-384 | 300000 | G=18.8 p=0.22 | G=0.9 p=0.81 | G=4.7 p=0.7 | - | - | - |
| Library python-cryptography 50.0.1 (OpenSSL 4.0.2 25 Aug 2026) run2 python-cryptography secp256k1 | 300000 | G=16.8 p=0.33 | G=3.0 p=0.4 | G=4.5 p=0.73 | - | - | - |
| Library python-ecdsa 0.19.2 run1 python-ecdsa P-256 | 300000 | G=29.9 p=0.012 | G=6.4 p=0.093 | G=6.2 p=0.51 | - | - | - |
| Library python-ecdsa 0.19.2 run1 python-ecdsa secp256k1 | 300000 | G=26.6 p=0.032 | G=4.0 p=0.26 | G=4.9 p=0.67 | - | - | - |
| Library python-ecdsa 0.19.2 run1 python-ecdsa-rfc6979 P-256 | 300000 | G=24.8 p=0.053 | G=0.6 p=0.9 | G=15.1 p=0.035 | - | - | - |
| Library python-ecdsa 0.19.2 run2 python-ecdsa P-256 | 300000 | G=15.2 p=0.44 | G=1.9 p=0.6 | G=11.3 p=0.13 | - | - | - |
| Library python-ecdsa 0.19.2 run2 python-ecdsa secp256k1 | 300000 | G=17.0 p=0.32 | G=0.2 p=0.99 | G=6.0 p=0.54 | - | - | - |
| Library python-ecdsa 0.19.2 run2 python-ecdsa-rfc6979 P-256 | 300000 | G=23.4 p=0.077 | G=0.4 p=0.94 | G=6.7 p=0.46 | - | - | - |
| Synthetic synthetic clamp+k_uniform seed1 synthetic P-256 | 300000 | G=11.7 p=0.7 | G=1.2 p=0.76 | G=7.9 p=0.35 | - | - | - |
| Synthetic synthetic modred64+k_uniform seed1 synthetic P-256 | 300000 | G=8.9 p=0.88 | G=4.0 p=0.26 | G=2.2 p=0.94 | - | - | - |
| Synthetic synthetic short+k_uniform seed1 synthetic P-256 | 300000 | G=15.8 p=0.4 | G=5.8 p=0.12 | G=9.1 p=0.24 | - | - | - |
| Synthetic synthetic topbit+k_uniform seed1 synthetic P-256 | 300000 | G=19.1 p=0.21 | G=1.9 p=0.59 | G=4.6 p=0.71 | - | - | - |
| Synthetic synthetic uniform+k_rfc6979 seed1 synthetic P-256 | 300000 | G=32.4 p=0.0057 | G=6.0 p=0.11 | G=9.5 p=0.22 | - | - | - |
| Synthetic synthetic uniform+k_top8zero seed1 synthetic P-256 | 300000 | **G=1663553.2 p=0** | **G=1247664.9 p=0** | G=5.5 p=0.6 | - | - | - |
| Synthetic synthetic uniform+k_uniform seed1 synthetic P-256 | 300000 | G=8.1 p=0.92 | G=1.2 p=0.76 | G=4.3 p=0.74 | - | - | - |
| Synthetic synthetic uniform+k_uniform seed2 synthetic P-256 | 300000 | G=5.5 p=0.99 | G=0.5 p=0.91 | G=5.0 p=0.66 | - | - | - |
| Library GnuPG (libgcrypt) 2.4.4 libgcrypt-1.10.3 run1 gpg P-256 | 30000 | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | - | - | - |
| Library GnuPG (libgcrypt) 2.4.4 libgcrypt-1.10.3 run2 gpg P-256 | 30000 | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | - | - | - |
| Library OpenSSL 3.0.13 run2 openssl-ecparam P-256 | 300000 | G=14.8 p=0.46 | G=4.4 p=0.22 | G=5.4 p=0.61 | - | - | - |
