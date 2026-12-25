# G test against the uniform model: nonce_v1

| source | keys | k_msb5 | k_deficit | k_lsb3 | low_s | r_len | s_len |
|---|---:|---|---|---|---|---|---|
| Library GnuPG (libgcrypt) 2.1.18 libgcrypt-1.7.6-beta run1 gpg P-256 | 15000 | **G=0.0 p=1 +15000 unexpected** | **G=0.0 p=1 +15000 unexpected** | **G=0.0 p=1 +15000 unexpected** | - | - | - |
| Library GnuPG (libgcrypt) 2.1.18 libgcrypt-1.7.6-beta run2 gpg P-256 | 15000 | **G=0.0 p=1 +15000 unexpected** | **G=0.0 p=1 +15000 unexpected** | **G=0.0 p=1 +15000 unexpected** | - | - | - |
| Library GnuPG (libgcrypt) 2.2.12 libgcrypt-1.8.4 run1 gpg P-256 | 30000 | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | - | - | - |
| Library GnuPG (libgcrypt) 2.2.12 libgcrypt-1.8.4 run2 gpg P-256 | 30000 | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | - | - | - |
| Library GnuPG (libgcrypt) 2.2.27 libgcrypt-1.8.8 run1 gpg P-256 | 30000 | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | - | - | - |
| Library GnuPG (libgcrypt) 2.2.27 libgcrypt-1.8.8 run2 gpg P-256 | 30000 | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | - | - | - |
| Library GnuPG (libgcrypt) 2.2.27 libgcrypt-1.9.4 run1 gpg P-256 | 30000 | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | - | - | - |
| Library GnuPG (libgcrypt) 2.2.27 libgcrypt-1.9.4 run2 gpg P-256 | 30000 | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | - | - | - |
| Library GnuPG (libgcrypt) 2.2.40 libgcrypt-1.10.1 run1 gpg P-256 | 30000 | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | - | - | - |
| Library GnuPG (libgcrypt) 2.4.7 libgcrypt-1.11.0 run1 gpg P-256 | 30000 | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | - | - | - |
| Library GnuPG (libgcrypt) 2.4.7 libgcrypt-1.11.0 run2 gpg P-256 | 30000 | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | **G=0.0 p=1 +30000 unexpected** | - | - | - |
| Library Go 1.11.6 run1 go P-256 | 300000 | G=13.9 p=0.53 | G=1.4 p=0.7 | G=4.8 p=0.69 | - | - | - |
| Library Go 1.11.6 run1 go P-384 | 300000 | G=17.6 p=0.28 | G=1.5 p=0.69 | G=0.7 p=1 | - | - | - |
| Library Go 1.11.6 run2 go P-256 | 300000 | G=15.7 p=0.4 | G=1.1 p=0.78 | G=4.9 p=0.67 | - | - | - |
| Library Go 1.11.6 run2 go P-384 | 300000 | G=12.5 p=0.64 | G=1.4 p=0.71 | G=11.3 p=0.12 | - | - | - |
| Library Go 1.15.15 run1 go P-256 | 300000 | G=12.5 p=0.64 | G=0.5 p=0.93 | G=6.6 p=0.47 | - | - | - |
| Library Go 1.15.15 run1 go P-384 | 300000 | G=23.6 p=0.072 | G=7.7 p=0.053 | G=9.9 p=0.2 | - | - | - |
| Library Go 1.15.15 run2 go P-256 | 300000 | G=18.5 p=0.24 | G=0.4 p=0.93 | G=7.9 p=0.34 | - | - | - |
| Library Go 1.15.15 run2 go P-384 | 300000 | G=17.2 p=0.31 | G=3.6 p=0.3 | G=4.3 p=0.74 | - | - | - |
| Library Go 1.17.13 run1 go P-256 | 300000 | G=20.1 p=0.17 | G=4.9 p=0.18 | G=13.5 p=0.06 | - | - | - |
| Library Go 1.17.13 run1 go P-384 | 300000 | G=17.5 p=0.29 | G=1.9 p=0.58 | G=12.0 p=0.099 | - | - | - |
| Library Go 1.17.13 run2 go P-256 | 300000 | G=23.2 p=0.081 | G=1.6 p=0.66 | G=10.0 p=0.19 | - | - | - |
| Library Go 1.17.13 run2 go P-384 | 300000 | G=17.0 p=0.32 | G=1.9 p=0.59 | G=7.6 p=0.37 | - | - | - |
| Library Go 1.18.1 run1 go P-256 | 300000 | G=18.9 p=0.22 | G=3.8 p=0.28 | G=9.3 p=0.23 | - | - | - |
| Library Go 1.18.1 run1 go P-384 | 300000 | G=7.6 p=0.94 | G=1.0 p=0.8 | G=2.3 p=0.94 | - | - | - |
| Library Go 1.18.1 run2 go P-256 | 300000 | G=12.8 p=0.62 | G=2.1 p=0.56 | G=8.9 p=0.26 | - | - | - |
| Library Go 1.18.1 run2 go P-384 | 300000 | G=10.9 p=0.76 | G=1.5 p=0.69 | G=3.3 p=0.85 | - | - | - |
| Library Go 1.19.13 run1 go P-256 | 300000 | G=9.2 p=0.87 | G=2.2 p=0.54 | G=11.9 p=0.1 | - | - | - |
| Library Go 1.19.13 run1 go P-384 | 300000 | G=10.2 p=0.8 | G=2.7 p=0.45 | G=14.8 p=0.038 | - | - | - |
| Library Go 1.19.13 run2 go P-256 | 300000 | G=11.5 p=0.72 | G=1.2 p=0.76 | G=4.2 p=0.76 | - | - | - |
| Library Go 1.19.13 run2 go P-384 | 300000 | G=12.0 p=0.68 | G=2.4 p=0.5 | G=6.9 p=0.44 | - | - | - |
| Library Go 1.19.8 run1 go P-256 | 300000 | G=12.5 p=0.64 | G=1.3 p=0.73 | G=3.5 p=0.83 | - | - | - |
| Library Go 1.19.8 run1 go P-384 | 300000 | G=14.7 p=0.48 | G=5.3 p=0.15 | G=13.9 p=0.054 | - | - | - |
| Library Go 1.19.8 run2 go P-256 | 300000 | G=13.3 p=0.58 | G=1.6 p=0.65 | G=5.7 p=0.57 | - | - | - |
| Library Go 1.19.8 run2 go P-384 | 300000 | G=24.1 p=0.063 | G=1.2 p=0.76 | G=6.2 p=0.52 | - | - | - |
| Library Go 1.20.14 run1 go P-256 | 300000 | G=12.6 p=0.63 | G=0.6 p=0.89 | G=18.1 p=0.012 | - | - | - |
| Library Go 1.20.14 run1 go P-384 | 300000 | G=21.0 p=0.14 | G=2.3 p=0.52 | G=6.8 p=0.45 | - | - | - |
| Library Go 1.20.14 run2 go P-256 | 300000 | G=8.8 p=0.89 | G=0.5 p=0.93 | G=6.2 p=0.52 | - | - | - |
| Library Go 1.20.14 run2 go P-384 | 300000 | G=17.8 p=0.27 | G=1.4 p=0.69 | G=1.6 p=0.98 | - | - | - |
| Library Go 1.23.9 run1 go P-256 | 300000 | G=24.5 p=0.057 | G=6.2 p=0.1 | G=2.9 p=0.9 | - | - | - |
| Library Go 1.23.9 run2 go P-256 | 300000 | G=14.4 p=0.5 | G=0.6 p=0.91 | G=5.0 p=0.66 | - | - | - |
| Library Go 1.24.4 run1 go P-256 | 300000 | G=16.9 p=0.32 | G=2.1 p=0.56 | G=8.1 p=0.33 | - | - | - |
| Library Go 1.24.4 run1 go P-384 | 300000 | G=19.9 p=0.18 | G=2.2 p=0.53 | G=2.1 p=0.96 | - | - | - |
| Library Go 1.24.4 run2 go P-256 | 300000 | G=22.0 p=0.11 | G=3.5 p=0.32 | G=2.0 p=0.96 | - | - | - |
| Library Go 1.24.4 run2 go P-384 | 300000 | G=14.3 p=0.5 | G=3.8 p=0.29 | G=6.8 p=0.45 | - | - | - |
| Library Go 1.7.4 run1 go P-256 | 300000 | G=15.8 p=0.4 | G=5.3 p=0.15 | G=3.3 p=0.86 | - | - | - |
| Library Go 1.7.4 run1 go P-384 | 300000 | G=32.4 p=0.0056 | G=3.1 p=0.37 | G=3.3 p=0.85 | - | - | - |
| Library Go 1.7.4 run2 go P-256 | 300000 | G=7.1 p=0.96 | G=0.4 p=0.95 | G=1.6 p=0.98 | - | - | - |
| Library Go 1.7.4 run2 go P-384 | 300000 | G=10.8 p=0.77 | G=2.8 p=0.42 | G=4.2 p=0.76 | - | - | - |
| Library OpenSSL 1.0.2u-src run1 openssl-ecparam P-256 | 300000 | G=8.8 p=0.89 | G=1.3 p=0.73 | G=7.2 p=0.4 | - | - | - |
| Library OpenSSL 1.0.2u-src run1 openssl-genpkey P-256 | 300000 | G=13.2 p=0.59 | G=4.6 p=0.2 | G=4.9 p=0.67 | - | - | - |
| Library OpenSSL 1.0.2u-src run1 openssl-genpkey P-384 | 300000 | G=23.3 p=0.077 | G=5.6 p=0.13 | G=7.5 p=0.38 | - | - | - |
| Library OpenSSL 1.0.2u-src run1 openssl-genpkey secp256k1 | 300000 | G=19.7 p=0.19 | G=3.7 p=0.3 | G=11.1 p=0.14 | - | - | - |
| Library OpenSSL 1.0.2u-src run2 openssl-ecparam P-256 | 300000 | G=25.8 p=0.04 | G=10.4 p=0.016 | G=4.9 p=0.67 | - | - | - |
| Library OpenSSL 1.0.2u-src run2 openssl-genpkey P-256 | 300000 | G=8.8 p=0.89 | G=1.6 p=0.66 | G=2.4 p=0.93 | - | - | - |
| Library OpenSSL 1.0.2u-src run2 openssl-genpkey P-384 | 300000 | G=13.9 p=0.53 | G=1.7 p=0.63 | G=8.1 p=0.32 | - | - | - |
| Library OpenSSL 1.0.2u-src run2 openssl-genpkey secp256k1 | 300000 | G=17.8 p=0.27 | G=3.4 p=0.34 | G=1.1 p=0.99 | - | - | - |
| Library OpenSSL 1.1.0l run1 openssl-ecparam P-256 | 300000 | G=20.4 p=0.16 | G=8.6 p=0.035 | G=3.2 p=0.86 | - | - | - |
| Library OpenSSL 1.1.0l run1 openssl-genpkey P-256 | 300000 | G=17.4 p=0.29 | G=7.0 p=0.073 | G=9.5 p=0.22 | - | - | - |
| Library OpenSSL 1.1.0l run1 openssl-genpkey P-384 | 300000 | G=8.9 p=0.88 | G=2.6 p=0.46 | G=6.9 p=0.44 | - | - | - |
| Library OpenSSL 1.1.0l run1 openssl-genpkey secp256k1 | 300000 | G=28.9 p=0.017 | G=6.7 p=0.083 | G=3.2 p=0.87 | - | - | - |
| Library OpenSSL 1.1.0l run2 openssl-ecparam P-256 | 300000 | G=15.9 p=0.39 | G=1.4 p=0.71 | G=10.2 p=0.17 | - | - | - |
| Library OpenSSL 1.1.0l run2 openssl-genpkey P-256 | 300000 | G=9.0 p=0.88 | G=4.4 p=0.23 | G=12.8 p=0.078 | - | - | - |
| Library OpenSSL 1.1.0l run2 openssl-genpkey P-384 | 300000 | G=32.0 p=0.0065 | G=2.7 p=0.43 | G=2.7 p=0.91 | - | - | - |
| Library OpenSSL 1.1.0l run2 openssl-genpkey secp256k1 | 300000 | G=21.7 p=0.11 | G=4.5 p=0.21 | G=6.8 p=0.45 | - | - | - |
| Library OpenSSL 1.1.1n run1 openssl-genpkey P-256 | 300000 | G=8.3 p=0.91 | G=2.9 p=0.41 | G=4.4 p=0.73 | - | - | - |
| Library OpenSSL 1.1.1n run1 openssl-genpkey P-384 | 300000 | G=16.6 p=0.34 | G=3.4 p=0.34 | G=4.8 p=0.68 | - | - | - |
| Library OpenSSL 1.1.1n run1 openssl-genpkey secp256k1 | 300000 | G=9.9 p=0.83 | G=1.3 p=0.72 | G=9.3 p=0.23 | - | - | - |
| Library OpenSSL 1.1.1n run2 openssl-genpkey P-256 | 300000 | G=10.9 p=0.76 | G=3.3 p=0.34 | G=6.8 p=0.45 | - | - | - |
| Library OpenSSL 1.1.1n run2 openssl-genpkey P-384 | 300000 | G=15.0 p=0.45 | G=1.9 p=0.59 | G=6.6 p=0.47 | - | - | - |
| Library OpenSSL 1.1.1n run2 openssl-genpkey secp256k1 | 300000 | G=12.0 p=0.68 | G=0.1 p=0.99 | G=3.5 p=0.84 | - | - | - |
| Library OpenSSL 1.1.1w run1 openssl-genpkey P-256 | 300000 | G=4.0 p=1 | G=0.7 p=0.87 | G=7.3 p=0.4 | - | - | - |
| Library OpenSSL 1.1.1w run1 openssl-genpkey P-384 | 300000 | G=10.6 p=0.78 | G=0.9 p=0.82 | G=3.7 p=0.81 | - | - | - |
| Library OpenSSL 1.1.1w run1 openssl-genpkey secp256k1 | 300000 | G=16.9 p=0.33 | G=1.2 p=0.75 | G=4.5 p=0.72 | - | - | - |
| Library OpenSSL 1.1.1w run2 openssl-genpkey P-256 | 300000 | G=12.7 p=0.63 | G=1.0 p=0.8 | G=6.2 p=0.52 | - | - | - |
| Library OpenSSL 1.1.1w run2 openssl-genpkey P-384 | 300000 | G=5.5 p=0.99 | G=0.5 p=0.91 | G=6.9 p=0.44 | - | - | - |
| Library OpenSSL 1.1.1w run2 openssl-genpkey secp256k1 | 300000 | G=16.2 p=0.37 | G=3.2 p=0.36 | G=2.7 p=0.91 | - | - | - |
| Library OpenSSL 3.0.22 run1 openssl-genpkey P-256 | 300000 | G=15.5 p=0.42 | G=1.7 p=0.63 | G=4.7 p=0.7 | - | - | - |
| Library OpenSSL 3.0.22 run1 openssl-genpkey P-384 | 300000 | G=24.8 p=0.052 | G=5.6 p=0.13 | G=14.3 p=0.046 | - | - | - |
| Library OpenSSL 3.0.22 run1 openssl-genpkey secp256k1 | 300000 | G=15.9 p=0.39 | G=0.2 p=0.97 | G=5.5 p=0.6 | - | - | - |
| Library OpenSSL 3.0.22 run2 openssl-genpkey P-256 | 300000 | G=11.4 p=0.72 | G=0.9 p=0.82 | G=7.4 p=0.39 | - | - | - |
| Library OpenSSL 3.0.22 run2 openssl-genpkey P-384 | 300000 | G=12.5 p=0.64 | G=4.7 p=0.2 | G=11.2 p=0.13 | - | - | - |
| Library OpenSSL 3.0.22 run2 openssl-genpkey secp256k1 | 300000 | G=13.4 p=0.57 | G=0.8 p=0.85 | G=3.7 p=0.81 | - | - | - |
| Library OpenSSL 3.0.22 run3 openssl-genpkey P-256 | 300000 | G=14.5 p=0.49 | G=1.3 p=0.72 | G=13.2 p=0.068 | - | - | - |
| Library OpenSSL 3.0.2 run1 openssl-genpkey P-256 | 300000 | G=13.9 p=0.53 | G=6.3 p=0.097 | G=1.3 p=0.99 | - | - | - |
| Library OpenSSL 3.0.2 run1 openssl-genpkey P-384 | 300000 | G=22.2 p=0.1 | G=2.2 p=0.54 | G=3.3 p=0.86 | - | - | - |
| Library OpenSSL 3.0.2 run1 openssl-genpkey secp256k1 | 300000 | G=27.5 p=0.025 | G=1.1 p=0.78 | G=3.6 p=0.83 | - | - | - |
| Library OpenSSL 3.0.2 run2 openssl-genpkey P-256 | 300000 | G=15.1 p=0.45 | G=4.5 p=0.21 | G=10.4 p=0.16 | - | - | - |
| Library OpenSSL 3.0.2 run2 openssl-genpkey P-384 | 300000 | G=19.8 p=0.18 | G=3.6 p=0.31 | G=6.5 p=0.49 | - | - | - |
| Library OpenSSL 3.0.2 run2 openssl-genpkey secp256k1 | 300000 | G=23.3 p=0.078 | G=4.8 p=0.18 | G=4.4 p=0.73 | - | - | - |
| Library OpenSSL 3.3.7 run1 openssl-genpkey P-256 | 300000 | G=16.5 p=0.35 | G=5.2 p=0.16 | G=8.8 p=0.27 | - | - | - |
| Library OpenSSL 3.3.7 run1 openssl-genpkey P-384 | 300000 | G=13.8 p=0.54 | G=0.9 p=0.83 | G=12.3 p=0.09 | - | - | - |
| Library OpenSSL 3.3.7 run1 openssl-genpkey secp256k1 | 300000 | G=14.1 p=0.52 | G=0.3 p=0.95 | G=7.7 p=0.36 | - | - | - |
| Library OpenSSL 3.3.7 run2 openssl-genpkey P-256 | 300000 | G=16.1 p=0.38 | G=2.2 p=0.53 | G=11.4 p=0.12 | - | - | - |
| Library OpenSSL 3.3.7 run2 openssl-genpkey P-384 | 300000 | G=8.0 p=0.93 | G=0.5 p=0.92 | G=13.6 p=0.059 | - | - | - |
| Library OpenSSL 3.3.7 run2 openssl-genpkey secp256k1 | 300000 | G=13.6 p=0.55 | G=1.1 p=0.78 | G=4.8 p=0.69 | - | - | - |
| Library OpenSSL 3.5.9 run1 openssl-genpkey P-256 | 300000 | G=9.4 p=0.85 | G=0.8 p=0.85 | G=14.3 p=0.046 | - | - | - |
| Library OpenSSL 3.5.9 run1 openssl-genpkey P-384 | 300000 | G=8.1 p=0.92 | G=0.7 p=0.87 | G=1.3 p=0.99 | - | - | - |
| Library OpenSSL 3.5.9 run1 openssl-genpkey secp256k1 | 300000 | G=18.6 p=0.23 | G=6.6 p=0.087 | G=7.4 p=0.39 | - | - | - |
| Library OpenSSL 3.5.9 run2 openssl-genpkey P-256 | 300000 | G=20.3 p=0.16 | G=2.4 p=0.5 | G=8.2 p=0.31 | - | - | - |
| Library OpenSSL 3.5.9 run2 openssl-genpkey P-384 | 300000 | G=18.0 p=0.26 | G=2.9 p=0.42 | G=9.1 p=0.25 | - | - | - |
| Library OpenSSL 3.5.9 run2 openssl-genpkey secp256k1 | 300000 | G=13.3 p=0.58 | G=1.8 p=0.62 | G=9.2 p=0.24 | - | - | - |
| Library libsecp256k1 (coincurve) 13.0.0 run1 coincurve secp256k1 | 300000 | G=14.4 p=0.5 | G=2.9 p=0.41 | G=8.7 p=0.27 | - | - | - |
| Library libsecp256k1 (coincurve) 13.0.0 run2 coincurve secp256k1 | 300000 | G=12.1 p=0.67 | G=1.5 p=0.68 | G=25.8 p=0.00055 | - | - | - |
| Library libsecp256k1 (coincurve) 21.0.0 run1 coincurve secp256k1 | 300000 | G=26.3 p=0.035 | G=4.6 p=0.2 | G=12.7 p=0.081 | - | - | - |
| Library libsecp256k1 (coincurve) 21.0.0 run2 coincurve secp256k1 | 300000 | G=25.8 p=0.041 | G=2.0 p=0.58 | G=16.8 p=0.019 | - | - | - |
| Library pycryptodome 3.9.9 run1 pycryptodome P-256 | 300000 | G=15.0 p=0.45 | G=4.4 p=0.22 | G=4.8 p=0.68 | - | - | - |
| Library pycryptodome 3.9.9 run2 pycryptodome P-256 | 300000 | G=18.5 p=0.24 | G=0.2 p=0.97 | G=4.4 p=0.74 | - | - | - |
| Library pycryptodome 4.6.0 run1 pycryptodome P-256 | 300000 | G=9.8 p=0.83 | G=1.0 p=0.81 | G=5.5 p=0.6 | - | - | - |
| Library pycryptodome 4.6.0 run2 pycryptodome P-256 | 300000 | G=15.8 p=0.4 | G=0.6 p=0.89 | G=6.8 p=0.45 | - | - | - |
| Library python-cryptography 3.4.8 (OpenSSL 1.1.1l  24 Aug 2021) run1 python-cryptography P-256 | 300000 | G=22.8 p=0.088 | G=0.5 p=0.93 | G=5.8 p=0.56 | - | - | - |
| Library python-cryptography 3.4.8 (OpenSSL 1.1.1l  24 Aug 2021) run1 python-cryptography secp256k1 | 300000 | G=7.8 p=0.93 | G=1.1 p=0.78 | G=4.6 p=0.71 | - | - | - |
| Library python-cryptography 3.4.8 (OpenSSL 1.1.1l  24 Aug 2021) run2 python-cryptography P-256 | 300000 | G=14.5 p=0.49 | G=5.3 p=0.15 | G=8.5 p=0.29 | - | - | - |
| Library python-cryptography 3.4.8 (OpenSSL 1.1.1l  24 Aug 2021) run2 python-cryptography secp256k1 | 300000 | G=15.6 p=0.41 | G=2.8 p=0.42 | G=6.7 p=0.46 | - | - | - |
| Library python-cryptography 50.0.2 (OpenSSL 4.0.3 29 Sep 2026) run1 python-cryptography P-256 | 300000 | G=18.5 p=0.24 | G=4.1 p=0.25 | G=11.8 p=0.11 | - | - | - |
| Library python-cryptography 50.0.2 (OpenSSL 4.0.3 29 Sep 2026) run1 python-cryptography secp256k1 | 300000 | G=15.2 p=0.44 | G=8.8 p=0.031 | G=3.9 p=0.79 | - | - | - |
| Library python-cryptography 50.0.2 (OpenSSL 4.0.3 29 Sep 2026) run2 python-cryptography P-256 | 300000 | G=17.2 p=0.31 | G=4.3 p=0.23 | G=3.9 p=0.79 | - | - | - |
| Library python-cryptography 50.0.2 (OpenSSL 4.0.3 29 Sep 2026) run2 python-cryptography secp256k1 | 300000 | G=17.4 p=0.3 | G=2.6 p=0.47 | G=2.7 p=0.91 | - | - | - |
| Library python-ecdsa 0.13.3 run1 python-ecdsa P-256 | 300000 | G=9.8 p=0.83 | G=1.6 p=0.65 | G=20.3 p=0.0051 | - | - | - |
| Library python-ecdsa 0.13.3 run1 python-ecdsa secp256k1 | 300000 | G=20.4 p=0.16 | G=2.6 p=0.46 | G=12.3 p=0.092 | - | - | - |
| Library python-ecdsa 0.13.3 run2 python-ecdsa P-256 | 300000 | G=13.7 p=0.55 | G=6.4 p=0.094 | G=1.4 p=0.99 | - | - | - |
| Library python-ecdsa 0.13.3 run2 python-ecdsa secp256k1 | 300000 | G=15.6 p=0.41 | G=2.7 p=0.44 | G=5.4 p=0.61 | - | - | - |
| Library python-ecdsa 0.16.1 run1 python-ecdsa P-256 | 300000 | G=10.9 p=0.76 | G=2.2 p=0.54 | G=3.2 p=0.87 | - | - | - |
| Library python-ecdsa 0.16.1 run2 python-ecdsa P-256 | 300000 | G=16.6 p=0.34 | G=4.6 p=0.21 | G=12.9 p=0.075 | - | - | - |
| Library python-ecdsa 0.19.2 run1 python-ecdsa P-256 | 300000 | G=14.3 p=0.51 | G=0.5 p=0.91 | G=13.2 p=0.067 | - | - | - |
| Library python-ecdsa 0.19.2 run1 python-ecdsa-rfc6979 P-256 | 300000 | G=41.3 p=0.00028 | G=19.4 p=0.00022 | G=8.0 p=0.33 | - | - | - |
| Library python-ecdsa 0.19.2 run2 python-ecdsa P-256 | 300000 | G=17.1 p=0.32 | G=6.4 p=0.093 | G=4.8 p=0.68 | - | - | - |
| Library python-ecdsa 0.19.2 run2 python-ecdsa-rfc6979 P-256 | 300000 | G=5.6 p=0.99 | G=0.7 p=0.88 | G=8.2 p=0.32 | - | - | - |
| Synthetic synthetic clamp+k_uniform seed1 synthetic P-256 | 300000 | G=11.7 p=0.7 | G=1.2 p=0.76 | G=7.9 p=0.35 | - | - | - |
| Synthetic synthetic modred64+k_uniform seed1 synthetic P-256 | 300000 | G=8.9 p=0.88 | G=4.0 p=0.26 | G=2.2 p=0.94 | - | - | - |
| Synthetic synthetic short+k_uniform seed1 synthetic P-256 | 300000 | G=15.8 p=0.4 | G=5.8 p=0.12 | G=9.1 p=0.24 | - | - | - |
| Synthetic synthetic topbit+k_uniform seed1 synthetic P-256 | 300000 | G=19.1 p=0.21 | G=1.9 p=0.59 | G=4.6 p=0.71 | - | - | - |
| Synthetic synthetic uniform+k_rfc6979 seed1 synthetic P-256 | 300000 | G=32.4 p=0.0057 | G=6.0 p=0.11 | G=9.5 p=0.22 | - | - | - |
| Synthetic synthetic uniform+k_top8zero seed1 synthetic P-256 | 300000 | **G=1663553.2 p=0** | **G=1247664.9 p=0** | G=5.5 p=0.6 | - | - | - |
| Synthetic synthetic uniform+k_uniform seed1 synthetic P-256 | 300000 | G=8.1 p=0.92 | G=1.2 p=0.76 | G=4.3 p=0.74 | - | - | - |
| Synthetic synthetic uniform+k_uniform seed2 synthetic P-256 | 300000 | G=5.5 p=0.99 | G=0.5 p=0.91 | G=5.0 p=0.66 | - | - | - |
| Library OpenSSL 1.1.1w-src run1 openssl-genpkey P-256 | 300000 | G=23.9 p=0.067 | G=1.3 p=0.73 | G=5.5 p=0.6 | - | - | - |
| Library OpenSSL 1.1.1w-src run1 openssl-genpkey P-384 | 300000 | G=16.2 p=0.37 | G=5.6 p=0.13 | G=6.4 p=0.49 | - | - | - |
| Library OpenSSL 1.1.1w-src run1 openssl-genpkey secp256k1 | 300000 | G=11.8 p=0.7 | G=0.6 p=0.9 | G=7.0 p=0.43 | - | - | - |
| Library OpenSSL 1.1.1w-src run2 openssl-genpkey P-256 | 300000 | G=16.5 p=0.35 | G=3.0 p=0.4 | G=2.9 p=0.89 | - | - | - |
| Library OpenSSL 1.1.1w-src run2 openssl-genpkey P-384 | 300000 | G=13.8 p=0.54 | G=3.7 p=0.29 | G=3.4 p=0.84 | - | - | - |
| Library OpenSSL 1.1.1w-src run2 openssl-genpkey secp256k1 | 300000 | G=14.8 p=0.47 | G=2.3 p=0.5 | G=1.4 p=0.99 | - | - | - |
