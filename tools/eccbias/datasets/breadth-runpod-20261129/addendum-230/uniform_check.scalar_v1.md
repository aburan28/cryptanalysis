# G test against the uniform model: scalar_v1

| source | keys | msb5 | deficit | lsb3 | wrap | clamped |
|---|---:|---|---|---|---|---|
| Library GnuPG (libgcrypt) 2.1.18 libgcrypt-1.7.6-beta run1 gpg Ed25519 | 5000 | G=29.9 p=0.52 | G=1.4 p=0.85 | G=6.6 p=0.47 | - | G=1.6 p=0.21 |
| Library GnuPG (libgcrypt) 2.1.18 libgcrypt-1.7.6-beta run1 gpg P-256 | 5000 | G=32.6 p=0.39 | G=0.4 p=0.98 | G=15.5 p=0.03 | G=0.0 p=1 | G=0.4 p=0.53 |
| Library GnuPG (libgcrypt) 2.1.18 libgcrypt-1.7.6-beta run2 gpg Ed25519 | 5000 | G=39.6 p=0.14 | G=10.7 p=0.03 | G=10.3 p=0.17 | - | G=3.0 p=0.084 |
| Library GnuPG (libgcrypt) 2.1.18 libgcrypt-1.7.6-beta run2 gpg P-256 | 5000 | G=24.4 p=0.79 | G=2.7 p=0.61 | G=10.4 p=0.17 | G=0.0 p=1 | G=9.2 p=0.0024 |
| Library GnuPG (libgcrypt) 2.2.12 libgcrypt-1.8.4 run1 gpg Ed25519 | 10000 | G=24.1 p=0.81 | G=3.7 p=0.45 | G=4.2 p=0.76 | - | G=0.7 p=0.4 |
| Library GnuPG (libgcrypt) 2.2.12 libgcrypt-1.8.4 run1 gpg P-256 | 10000 | G=25.2 p=0.76 | G=0.3 p=0.99 | G=3.4 p=0.85 | G=0.0 p=1 | G=0.1 p=0.8 |
| Library GnuPG (libgcrypt) 2.2.12 libgcrypt-1.8.4 run1 gpg X25519 | 10000 | **G=27730.4 p=0** | **G=27725.9 p=0** | **G=41588.8 p=0** | - | **G=69314.7 p=0** |
| Library GnuPG (libgcrypt) 2.2.12 libgcrypt-1.8.4 run2 gpg Ed25519 | 10000 | G=24.8 p=0.77 | G=0.1 p=1 | G=4.0 p=0.78 | - | G=0.5 p=0.47 |
| Library GnuPG (libgcrypt) 2.2.12 libgcrypt-1.8.4 run2 gpg P-256 | 10000 | G=21.6 p=0.9 | G=5.5 p=0.24 | G=10.9 p=0.14 | G=0.0 p=1 | G=0.3 p=0.59 |
| Library GnuPG (libgcrypt) 2.2.12 libgcrypt-1.8.4 run2 gpg X25519 | 10000 | **G=27729.2 p=0** | **G=27725.9 p=0** | **G=41588.8 p=0** | - | **G=69314.7 p=0** |
| Library GnuPG (libgcrypt) 2.2.27 libgcrypt-1.8.8 run1 gpg Ed25519 | 10000 | G=26.3 p=0.71 | G=1.1 p=0.89 | G=6.1 p=0.53 | - | G=0.0 p=0.98 |
| Library GnuPG (libgcrypt) 2.2.27 libgcrypt-1.8.8 run1 gpg P-256 | 10000 | G=30.3 p=0.5 | G=1.4 p=0.84 | G=11.6 p=0.11 | G=0.0 p=1 | G=1.0 p=0.31 |
| Library GnuPG (libgcrypt) 2.2.27 libgcrypt-1.8.8 run1 gpg X25519 | 10000 | **G=27732.7 p=0** | **G=27725.9 p=0** | **G=41588.8 p=0** | - | **G=69314.7 p=0** |
| Library GnuPG (libgcrypt) 2.2.27 libgcrypt-1.8.8 run2 gpg Ed25519 | 10000 | G=38.7 p=0.16 | G=11.4 p=0.023 | G=3.5 p=0.83 | - | G=0.6 p=0.44 |
| Library GnuPG (libgcrypt) 2.2.27 libgcrypt-1.8.8 run2 gpg P-256 | 10000 | G=27.8 p=0.63 | G=4.6 p=0.34 | G=4.9 p=0.68 | G=0.0 p=1 | G=0.0 p=0.84 |
| Library GnuPG (libgcrypt) 2.2.27 libgcrypt-1.8.8 run2 gpg X25519 | 10000 | **G=27730.2 p=0** | **G=27725.9 p=0** | **G=41588.8 p=0** | - | **G=69314.7 p=0** |
| Library GnuPG (libgcrypt) 2.2.27 libgcrypt-1.9.4 run1 gpg Ed25519 | 10000 | G=33.7 p=0.34 | G=6.0 p=0.2 | G=4.4 p=0.74 | - | G=0.4 p=0.55 |
| Library GnuPG (libgcrypt) 2.2.27 libgcrypt-1.9.4 run1 gpg P-256 | 10000 | G=33.9 p=0.33 | G=5.6 p=0.23 | G=7.4 p=0.38 | G=0.0 p=1 | G=0.4 p=0.55 |
| Library GnuPG (libgcrypt) 2.2.27 libgcrypt-1.9.4 run1 gpg X25519 | 10000 | **G=27728.3 p=0** | **G=27725.9 p=0** | **G=41588.8 p=0** | - | **G=69314.7 p=0** |
| Library GnuPG (libgcrypt) 2.2.27 libgcrypt-1.9.4 run2 gpg Ed25519 | 10000 | G=34.5 p=0.3 | G=1.9 p=0.75 | G=2.6 p=0.92 | - | G=6.0 p=0.015 |
| Library GnuPG (libgcrypt) 2.2.27 libgcrypt-1.9.4 run2 gpg P-256 | 10000 | G=34.5 p=0.31 | G=3.5 p=0.48 | G=2.6 p=0.92 | G=0.0 p=1 | G=0.0 p=0.89 |
| Library GnuPG (libgcrypt) 2.2.27 libgcrypt-1.9.4 run2 gpg X25519 | 10000 | **G=27730.0 p=0** | **G=27725.9 p=0** | **G=41588.8 p=0** | - | **G=69314.7 p=0** |
| Library GnuPG (libgcrypt) 2.2.40 libgcrypt-1.10.1 run1 gpg Ed25519 | 10000 | G=37.8 p=0.19 | G=12.4 p=0.014 | G=7.6 p=0.37 | - | G=0.8 p=0.37 |
| Library GnuPG (libgcrypt) 2.2.40 libgcrypt-1.10.1 run1 gpg P-256 | 10000 | G=28.2 p=0.61 | G=3.8 p=0.43 | G=13.0 p=0.072 | G=0.0 p=1 | G=0.2 p=0.62 |
| Library GnuPG (libgcrypt) 2.2.40 libgcrypt-1.10.1 run1 gpg X25519 | 10000 | **G=27728.5 p=0** | **G=27725.9 p=0** | **G=41588.8 p=0** | - | **G=69314.7 p=0** |
| Library GnuPG (libgcrypt) 2.2.40 libgcrypt-1.10.1 run2 gpg Ed25519 | 10000 | G=37.0 p=0.21 | G=0.9 p=0.93 | G=2.7 p=0.91 | - | G=0.0 p=0.89 |
| Library GnuPG (libgcrypt) 2.2.40 libgcrypt-1.10.1 run2 gpg X25519 | 10000 | **G=27742.7 p=0** | **G=27725.9 p=0** | **G=41588.8 p=0** | - | **G=69314.7 p=0** |
| Library GnuPG (libgcrypt) 2.4.7 libgcrypt-1.11.0 run1 gpg Ed25519 | 10000 | G=25.5 p=0.75 | G=0.8 p=0.93 | G=9.5 p=0.22 | - | G=0.0 p=0.89 |
| Library GnuPG (libgcrypt) 2.4.7 libgcrypt-1.11.0 run1 gpg P-256 | 10000 | G=35.0 p=0.28 | G=1.8 p=0.78 | G=5.1 p=0.65 | G=0.0 p=1 | G=0.1 p=0.8 |
| Library GnuPG (libgcrypt) 2.4.7 libgcrypt-1.11.0 run1 gpg X25519 | 10000 | **G=27731.9 p=0** | **G=27725.9 p=0** | **G=41588.8 p=0** | - | **G=69314.7 p=0** |
| Library GnuPG (libgcrypt) 2.4.7 libgcrypt-1.11.0 run2 gpg Ed25519 | 10000 | G=47.0 p=0.033 | G=2.7 p=0.61 | G=5.8 p=0.56 | - | G=0.0 p=0.84 |
| Library GnuPG (libgcrypt) 2.4.7 libgcrypt-1.11.0 run2 gpg P-256 | 10000 | G=24.1 p=0.81 | G=7.4 p=0.12 | G=5.9 p=0.55 | G=0.0 p=1 | G=0.1 p=0.71 |
| Library GnuPG (libgcrypt) 2.4.7 libgcrypt-1.11.0 run2 gpg X25519 | 10000 | **G=27738.2 p=0** | **G=27725.9 p=0** | **G=41588.8 p=0** | - | **G=69314.7 p=0** |
| Library Go 1.11.6 run1 go P-256 | 100000 | G=27.9 p=0.63 | G=4.4 p=0.36 | G=20.6 p=0.0044 | G=0.0 p=0.99 | G=2.9 p=0.086 |
| Library Go 1.11.6 run1 go P-384 | 100000 | G=44.4 p=0.056 | G=2.9 p=0.57 | G=4.0 p=0.78 | G=0.0 p=1 | G=0.1 p=0.7 |
| Library Go 1.11.6 run2 go P-256 | 100000 | G=31.6 p=0.44 | G=3.5 p=0.48 | G=4.0 p=0.78 | G=0.0 p=0.99 | G=2.1 p=0.15 |
| Library Go 1.11.6 run2 go P-384 | 100000 | G=17.4 p=0.98 | G=1.7 p=0.8 | G=3.1 p=0.88 | G=0.0 p=1 | G=1.4 p=0.24 |
| Library Go 1.15.15 run1 go Ed25519 | 100000 | G=40.6 p=0.12 | G=3.6 p=0.47 | G=9.9 p=0.2 | - | G=1.0 p=0.31 |
| Library Go 1.15.15 run1 go P-256 | 100000 | G=28.7 p=0.59 | G=3.1 p=0.55 | G=9.4 p=0.23 | G=0.0 p=0.99 | G=3.8 p=0.051 |
| Library Go 1.15.15 run1 go P-384 | 100000 | G=30.8 p=0.48 | G=2.6 p=0.62 | G=5.9 p=0.56 | G=0.0 p=1 | G=3.2 p=0.073 |
| Library Go 1.15.15 run2 go Ed25519 | 100000 | G=30.7 p=0.48 | G=0.2 p=0.99 | G=2.9 p=0.9 | - | G=0.3 p=0.56 |
| Library Go 1.15.15 run2 go P-256 | 100000 | G=41.6 p=0.097 | G=9.2 p=0.055 | G=4.0 p=0.78 | G=0.0 p=0.99 | G=0.0 p=0.87 |
| Library Go 1.15.15 run2 go P-384 | 100000 | G=19.6 p=0.94 | G=1.1 p=0.89 | G=3.3 p=0.86 | G=0.0 p=1 | G=0.1 p=0.72 |
| Library Go 1.17.13 run1 go Ed25519 | 100000 | G=25.6 p=0.74 | G=3.0 p=0.55 | G=5.9 p=0.56 | - | G=0.2 p=0.62 |
| Library Go 1.17.13 run1 go P-256 | 100000 | G=30.3 p=0.5 | G=3.9 p=0.42 | G=7.0 p=0.43 | G=0.0 p=0.99 | G=2.9 p=0.086 |
| Library Go 1.17.13 run1 go P-384 | 100000 | G=28.3 p=0.61 | G=8.1 p=0.09 | G=3.3 p=0.86 | G=0.0 p=1 | G=2.5 p=0.12 |
| Library Go 1.17.13 run2 go Ed25519 | 100000 | G=27.4 p=0.65 | G=4.2 p=0.38 | G=12.0 p=0.1 | - | G=0.6 p=0.44 |
| Library Go 1.17.13 run2 go P-256 | 100000 | G=32.1 p=0.41 | G=0.5 p=0.97 | G=15.4 p=0.032 | G=0.0 p=0.99 | G=0.2 p=0.68 |
| Library Go 1.17.13 run2 go P-384 | 100000 | G=31.3 p=0.45 | G=3.1 p=0.55 | G=12.9 p=0.075 | G=0.0 p=1 | G=0.3 p=0.57 |
| Library Go 1.18.1 run1 go Ed25519 | 100000 | G=33.6 p=0.34 | G=3.5 p=0.48 | G=1.9 p=0.96 | - | G=0.1 p=0.81 |
| Library Go 1.18.1 run1 go P-256 | 100000 | G=40.3 p=0.12 | G=0.8 p=0.93 | G=9.9 p=0.19 | G=0.0 p=0.99 | G=1.3 p=0.26 |
| Library Go 1.18.1 run1 go P-384 | 100000 | G=38.1 p=0.18 | G=3.8 p=0.43 | G=6.6 p=0.47 | G=0.0 p=1 | G=3.0 p=0.083 |
| Library Go 1.18.1 run2 go Ed25519 | 100000 | G=23.0 p=0.85 | G=4.6 p=0.34 | G=2.4 p=0.94 | - | G=1.9 p=0.17 |
| Library Go 1.18.1 run2 go P-256 | 100000 | G=35.0 p=0.28 | G=1.7 p=0.8 | G=5.0 p=0.66 | G=0.0 p=0.99 | G=1.1 p=0.3 |
| Library Go 1.18.1 run2 go P-384 | 100000 | G=26.0 p=0.72 | G=2.9 p=0.57 | G=8.2 p=0.32 | G=0.0 p=1 | G=0.0 p=0.96 |
| Library Go 1.19.13 run1 go Ed25519 | 100000 | G=19.7 p=0.94 | G=1.7 p=0.79 | G=6.6 p=0.47 | - | G=0.0 p=0.87 |
| Library Go 1.19.13 run1 go P-256 | 100000 | G=19.1 p=0.95 | G=1.9 p=0.76 | G=5.2 p=0.64 | G=0.0 p=0.99 | G=0.0 p=0.86 |
| Library Go 1.19.13 run1 go P-384 | 100000 | G=17.1 p=0.98 | G=3.9 p=0.41 | G=16.8 p=0.019 | G=0.0 p=1 | G=1.3 p=0.25 |
| Library Go 1.19.13 run2 go Ed25519 | 100000 | G=19.8 p=0.94 | G=0.3 p=0.99 | G=5.6 p=0.58 | - | G=0.1 p=0.81 |
| Library Go 1.19.13 run2 go P-256 | 100000 | G=38.4 p=0.17 | G=3.5 p=0.48 | G=10.1 p=0.18 | G=0.0 p=0.99 | G=0.1 p=0.74 |
| Library Go 1.19.13 run2 go P-384 | 100000 | G=48.3 p=0.025 | G=1.4 p=0.84 | G=6.7 p=0.46 | G=0.0 p=1 | G=0.8 p=0.37 |
| Library Go 1.19.8 run1 go Ed25519 | 100000 | G=14.2 p=1 | G=2.2 p=0.69 | G=6.8 p=0.45 | - | G=0.0 p=0.83 |
| Library Go 1.19.8 run1 go P-256 | 100000 | G=35.9 p=0.25 | G=4.3 p=0.37 | G=12.0 p=0.1 | G=0.0 p=0.99 | G=1.4 p=0.23 |
| Library Go 1.19.8 run1 go P-384 | 100000 | G=36.6 p=0.23 | G=0.4 p=0.98 | G=20.8 p=0.004 | G=0.0 p=1 | G=0.0 p=0.84 |
| Library Go 1.19.8 run2 go Ed25519 | 100000 | G=25.6 p=0.74 | G=3.5 p=0.47 | G=2.1 p=0.95 | - | G=3.5 p=0.06 |
| Library Go 1.19.8 run2 go P-256 | 100000 | G=33.1 p=0.37 | G=0.6 p=0.96 | G=6.7 p=0.46 | G=0.0 p=0.99 | G=0.3 p=0.6 |
| Library Go 1.19.8 run2 go P-384 | 100000 | G=35.0 p=0.29 | G=2.3 p=0.68 | G=6.0 p=0.54 | G=0.0 p=1 | G=0.6 p=0.42 |
| Library Go 1.20.14 run1 go Ed25519 | 100000 | G=30.4 p=0.5 | G=5.2 p=0.27 | G=5.3 p=0.62 | - | G=1.5 p=0.22 |
| Library Go 1.20.14 run1 go P-256 | 100000 | G=16.6 p=0.98 | G=2.6 p=0.63 | G=3.3 p=0.85 | G=0.0 p=0.99 | G=0.4 p=0.55 |
| Library Go 1.20.14 run1 go P-384 | 100000 | G=39.1 p=0.15 | G=0.9 p=0.93 | G=7.9 p=0.34 | G=0.0 p=1 | G=1.3 p=0.26 |
| Library Go 1.20.14 run1 go X25519 | 100000 | G=20.2 p=0.93 | G=3.9 p=0.42 | G=2.8 p=0.9 | - | G=0.6 p=0.46 |
| Library Go 1.20.14 run2 go Ed25519 | 100000 | G=24.1 p=0.81 | G=0.3 p=0.99 | G=4.9 p=0.68 | - | G=0.1 p=0.77 |
| Library Go 1.20.14 run2 go P-256 | 100000 | G=33.8 p=0.34 | G=6.9 p=0.14 | G=7.2 p=0.41 | G=0.0 p=0.99 | G=1.1 p=0.29 |
| Library Go 1.20.14 run2 go P-384 | 100000 | G=33.3 p=0.36 | G=3.7 p=0.44 | G=8.2 p=0.31 | G=0.0 p=1 | G=0.1 p=0.74 |
| Library Go 1.20.14 run2 go X25519 | 100000 | G=42.4 p=0.083 | G=4.3 p=0.36 | G=0.5 p=1 | - | G=0.4 p=0.55 |
| Library Go 1.23.9 run1 go Ed25519 | 100000 | G=36.6 p=0.22 | G=8.2 p=0.085 | G=5.2 p=0.63 | - | G=1.7 p=0.19 |
| Library Go 1.23.9 run1 go P-256 | 100000 | G=20.7 p=0.92 | G=0.9 p=0.93 | G=10.4 p=0.16 | G=0.0 p=0.99 | G=1.0 p=0.31 |
| Library Go 1.23.9 run1 go X25519 | 100000 | G=20.2 p=0.93 | G=0.5 p=0.97 | G=8.8 p=0.26 | - | G=0.0 p=0.86 |
| Library Go 1.23.9 run2 go Ed25519 | 100000 | G=34.7 p=0.29 | G=1.4 p=0.85 | G=16.1 p=0.024 | - | G=0.1 p=0.78 |
| Library Go 1.23.9 run2 go P-256 | 100000 | G=32.1 p=0.41 | G=1.3 p=0.86 | G=5.9 p=0.55 | G=0.0 p=0.99 | G=0.2 p=0.68 |
| Library Go 1.23.9 run2 go X25519 | 100000 | G=20.3 p=0.93 | G=5.9 p=0.21 | G=3.7 p=0.82 | - | G=0.0 p=0.9 |
| Library Go 1.24.4 run1 go Ed25519 | 100000 | G=17.0 p=0.98 | G=2.5 p=0.64 | G=8.2 p=0.31 | - | G=0.1 p=0.76 |
| Library Go 1.24.4 run1 go P-256 | 100000 | G=25.1 p=0.76 | G=2.6 p=0.62 | G=4.5 p=0.72 | G=0.0 p=0.99 | G=0.0 p=0.97 |
| Library Go 1.24.4 run1 go P-384 | 100000 | G=32.0 p=0.41 | G=4.0 p=0.41 | G=11.6 p=0.11 | G=0.0 p=1 | G=0.5 p=0.49 |
| Library Go 1.24.4 run1 go X25519 | 100000 | G=26.6 p=0.69 | G=1.4 p=0.84 | G=9.5 p=0.22 | - | G=2.9 p=0.089 |
| Library Go 1.24.4 run2 go Ed25519 | 100000 | G=31.0 p=0.47 | G=2.4 p=0.66 | G=5.0 p=0.66 | - | G=0.1 p=0.7 |
| Library Go 1.24.4 run2 go P-256 | 100000 | G=23.8 p=0.82 | G=4.9 p=0.3 | G=1.4 p=0.99 | G=0.0 p=0.99 | G=0.1 p=0.74 |
| Library Go 1.24.4 run2 go P-384 | 100000 | G=33.0 p=0.37 | G=2.3 p=0.69 | G=6.8 p=0.45 | G=0.0 p=1 | G=1.7 p=0.19 |
| Library Go 1.24.4 run2 go X25519 | 100000 | G=32.3 p=0.4 | G=1.1 p=0.89 | G=7.8 p=0.35 | - | G=0.8 p=0.36 |
| Library Go 1.7.4 run1 go P-256 | 100000 | G=43.1 p=0.073 | G=7.4 p=0.12 | G=8.9 p=0.26 | G=0.0 p=0.99 | G=0.1 p=0.76 |
| Library Go 1.7.4 run1 go P-384 | 100000 | G=28.8 p=0.58 | G=1.7 p=0.8 | G=4.1 p=0.77 | G=0.0 p=1 | G=0.1 p=0.7 |
| Library Go 1.7.4 run2 go P-256 | 100000 | G=21.2 p=0.91 | G=3.1 p=0.54 | G=12.8 p=0.076 | G=0.0 p=0.99 | G=0.4 p=0.51 |
| Library Go 1.7.4 run2 go P-384 | 100000 | G=22.4 p=0.87 | G=4.9 p=0.3 | G=18.1 p=0.011 | G=0.0 p=1 | G=1.2 p=0.28 |
| Library OpenSSL 1.0.2u-src run1 openssl-ecparam P-256 | 100000 | G=33.3 p=0.35 | G=9.9 p=0.043 | G=6.2 p=0.52 | G=0.0 p=0.99 | G=0.2 p=0.64 |
| Library OpenSSL 1.0.2u-src run1 openssl-genpkey P-256 | 100000 | G=47.0 p=0.032 | G=7.9 p=0.096 | G=11.3 p=0.13 | G=0.0 p=0.99 | G=4.5 p=0.034 |
| Library OpenSSL 1.0.2u-src run1 openssl-genpkey P-384 | 100000 | G=30.0 p=0.51 | G=3.7 p=0.45 | G=4.9 p=0.67 | G=0.0 p=1 | G=0.0 p=0.87 |
| Library OpenSSL 1.0.2u-src run1 openssl-genpkey secp256k1 | 100000 | G=25.2 p=0.76 | G=7.4 p=0.12 | G=2.7 p=0.91 | G=0.0 p=1 | G=1.5 p=0.22 |
| Library OpenSSL 1.0.2u-src run2 openssl-ecparam P-256 | 100000 | G=35.6 p=0.26 | G=1.2 p=0.87 | G=3.1 p=0.88 | G=0.0 p=0.99 | G=2.4 p=0.12 |
| Library OpenSSL 1.0.2u-src run2 openssl-genpkey P-256 | 100000 | G=20.7 p=0.92 | G=2.9 p=0.58 | G=13.4 p=0.063 | G=0.0 p=0.99 | G=0.1 p=0.79 |
| Library OpenSSL 1.0.2u-src run2 openssl-genpkey P-384 | 100000 | G=27.6 p=0.64 | G=1.0 p=0.91 | G=8.3 p=0.3 | G=0.0 p=1 | G=0.0 p=0.99 |
| Library OpenSSL 1.0.2u-src run2 openssl-genpkey secp256k1 | 100000 | G=33.1 p=0.37 | G=10.5 p=0.033 | G=3.6 p=0.83 | G=0.0 p=1 | G=0.2 p=0.69 |
| Library OpenSSL 1.1.0l run1 openssl-ecparam P-256 | 100000 | G=19.2 p=0.95 | G=2.3 p=0.68 | G=14.3 p=0.047 | G=0.0 p=0.99 | G=0.9 p=0.35 |
| Library OpenSSL 1.1.0l run1 openssl-genpkey P-256 | 100000 | G=15.0 p=0.99 | G=1.2 p=0.88 | G=2.1 p=0.95 | G=0.0 p=0.99 | G=5.5 p=0.019 |
| Library OpenSSL 1.1.0l run1 openssl-genpkey P-384 | 100000 | G=29.8 p=0.53 | G=1.3 p=0.86 | G=5.2 p=0.64 | G=0.0 p=1 | G=0.2 p=0.64 |
| Library OpenSSL 1.1.0l run1 openssl-genpkey secp256k1 | 100000 | G=31.2 p=0.45 | G=0.7 p=0.95 | G=14.3 p=0.047 | G=0.0 p=1 | G=1.8 p=0.18 |
| Library OpenSSL 1.1.0l run2 openssl-ecparam P-256 | 100000 | G=22.1 p=0.88 | G=1.1 p=0.9 | G=2.3 p=0.94 | G=0.0 p=0.99 | G=0.0 p=0.83 |
| Library OpenSSL 1.1.0l run2 openssl-genpkey P-256 | 100000 | G=52.0 p=0.011 | G=5.5 p=0.24 | G=2.7 p=0.91 | G=0.0 p=0.99 | G=0.3 p=0.59 |
| Library OpenSSL 1.1.0l run2 openssl-genpkey P-384 | 100000 | G=12.2 p=1 | G=1.0 p=0.91 | G=9.8 p=0.2 | G=0.0 p=1 | G=3.7 p=0.055 |
| Library OpenSSL 1.1.0l run2 openssl-genpkey secp256k1 | 100000 | G=24.1 p=0.81 | G=0.7 p=0.95 | G=7.1 p=0.42 | G=0.0 p=1 | G=0.5 p=0.5 |
| Library OpenSSL 1.1.1n run1 openssl-genpkey Ed25519 | 100000 | G=31.8 p=0.43 | G=5.8 p=0.22 | G=3.9 p=0.8 | - | G=1.0 p=0.32 |
| Library OpenSSL 1.1.1n run1 openssl-genpkey P-256 | 100000 | G=30.2 p=0.51 | G=4.4 p=0.36 | G=8.1 p=0.32 | G=0.0 p=0.99 | G=1.1 p=0.3 |
| Library OpenSSL 1.1.1n run1 openssl-genpkey P-384 | 100000 | G=32.8 p=0.38 | G=2.4 p=0.66 | G=8.3 p=0.31 | G=0.0 p=1 | G=0.0 p=0.9 |
| Library OpenSSL 1.1.1n run1 openssl-genpkey X25519 | 100000 | **G=277268.3 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library OpenSSL 1.1.1n run1 openssl-genpkey secp256k1 | 100000 | G=32.6 p=0.39 | G=3.7 p=0.45 | G=8.6 p=0.28 | G=0.0 p=1 | G=1.2 p=0.27 |
| Library OpenSSL 1.1.1n run2 openssl-genpkey Ed25519 | 100000 | G=14.6 p=0.99 | G=2.7 p=0.6 | G=11.0 p=0.14 | - | G=0.4 p=0.51 |
| Library OpenSSL 1.1.1n run2 openssl-genpkey P-256 | 100000 | G=33.5 p=0.35 | G=1.6 p=0.8 | G=3.5 p=0.84 | G=0.0 p=0.99 | G=0.1 p=0.81 |
| Library OpenSSL 1.1.1n run2 openssl-genpkey P-384 | 100000 | G=28.2 p=0.61 | G=3.3 p=0.51 | G=3.8 p=0.8 | G=0.0 p=1 | G=0.3 p=0.56 |
| Library OpenSSL 1.1.1n run2 openssl-genpkey X25519 | 100000 | **G=277270.6 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library OpenSSL 1.1.1n run2 openssl-genpkey secp256k1 | 100000 | G=23.1 p=0.85 | G=1.4 p=0.85 | G=9.7 p=0.21 | G=0.0 p=1 | G=0.5 p=0.48 |
| Library OpenSSL 1.1.1w run1 openssl-genpkey Ed25519 | 100000 | G=49.6 p=0.019 | G=4.1 p=0.4 | G=6.4 p=0.49 | - | G=1.2 p=0.27 |
| Library OpenSSL 1.1.1w run1 openssl-genpkey P-256 | 100000 | G=29.7 p=0.53 | G=7.1 p=0.13 | G=2.5 p=0.93 | G=0.0 p=0.99 | G=0.9 p=0.35 |
| Library OpenSSL 1.1.1w run1 openssl-genpkey P-384 | 100000 | G=26.9 p=0.68 | G=3.0 p=0.55 | G=9.4 p=0.22 | G=0.0 p=1 | G=2.3 p=0.13 |
| Library OpenSSL 1.1.1w run1 openssl-genpkey X25519 | 100000 | **G=277271.0 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library OpenSSL 1.1.1w run1 openssl-genpkey secp256k1 | 100000 | G=47.1 p=0.032 | G=0.9 p=0.93 | G=6.6 p=0.47 | G=0.0 p=1 | G=0.8 p=0.37 |
| Library OpenSSL 1.1.1w run2 openssl-genpkey Ed25519 | 100000 | G=33.3 p=0.35 | G=1.5 p=0.83 | G=13.8 p=0.055 | - | G=0.1 p=0.73 |
| Library OpenSSL 1.1.1w run2 openssl-genpkey P-256 | 100000 | G=20.3 p=0.93 | G=3.3 p=0.5 | G=4.2 p=0.76 | G=0.0 p=0.99 | G=0.0 p=0.9 |
| Library OpenSSL 1.1.1w run2 openssl-genpkey P-384 | 100000 | G=15.9 p=0.99 | G=2.3 p=0.68 | G=10.3 p=0.17 | G=0.0 p=1 | G=0.4 p=0.54 |
| Library OpenSSL 1.1.1w run2 openssl-genpkey X25519 | 100000 | **G=277266.8 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library OpenSSL 1.1.1w run2 openssl-genpkey secp256k1 | 100000 | G=18.8 p=0.96 | G=2.4 p=0.67 | G=8.4 p=0.3 | G=0.0 p=1 | G=0.4 p=0.52 |
| Library OpenSSL 3.0.22 run1 openssl-genpkey Ed25519 | 100000 | G=31.0 p=0.47 | G=2.5 p=0.65 | G=4.4 p=0.73 | - | G=1.1 p=0.3 |
| Library OpenSSL 3.0.22 run1 openssl-genpkey P-256 | 100000 | G=28.9 p=0.57 | G=3.5 p=0.48 | G=4.3 p=0.75 | G=0.0 p=0.99 | G=0.0 p=0.97 |
| Library OpenSSL 3.0.22 run1 openssl-genpkey P-384 | 100000 | G=45.9 p=0.042 | G=6.8 p=0.15 | G=9.2 p=0.24 | G=0.0 p=1 | G=2.5 p=0.11 |
| Library OpenSSL 3.0.22 run1 openssl-genpkey X25519 | 100000 | **G=277268.8 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library OpenSSL 3.0.22 run1 openssl-genpkey secp256k1 | 100000 | G=48.0 p=0.027 | G=4.7 p=0.32 | G=4.5 p=0.72 | G=0.0 p=1 | G=0.0 p=0.94 |
| Library OpenSSL 3.0.22 run2 openssl-genpkey Ed25519 | 100000 | G=41.0 p=0.11 | G=5.6 p=0.23 | G=4.6 p=0.7 | - | G=2.4 p=0.12 |
| Library OpenSSL 3.0.22 run2 openssl-genpkey P-256 | 100000 | G=29.2 p=0.56 | G=0.9 p=0.93 | G=4.8 p=0.69 | G=0.0 p=0.99 | G=0.1 p=0.74 |
| Library OpenSSL 3.0.22 run2 openssl-genpkey P-384 | 100000 | G=31.0 p=0.47 | G=11.6 p=0.02 | G=8.4 p=0.3 | G=0.0 p=1 | G=0.3 p=0.59 |
| Library OpenSSL 3.0.22 run2 openssl-genpkey X25519 | 100000 | **G=277271.6 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library OpenSSL 3.0.22 run2 openssl-genpkey secp256k1 | 100000 | G=20.5 p=0.92 | G=1.7 p=0.8 | G=5.1 p=0.64 | G=0.0 p=1 | G=3.9 p=0.048 |
| Library OpenSSL 3.0.22 run3 openssl-genpkey P-256 | 100000 | G=31.5 p=0.44 | G=3.2 p=0.53 | G=13.8 p=0.054 | G=0.0 p=0.99 | G=0.0 p=0.83 |
| Library OpenSSL 3.0.2 run1 openssl-genpkey Ed25519 | 100000 | G=39.9 p=0.13 | G=6.4 p=0.17 | G=5.7 p=0.57 | - | G=2.5 p=0.11 |
| Library OpenSSL 3.0.2 run1 openssl-genpkey P-256 | 100000 | G=30.8 p=0.48 | G=1.3 p=0.87 | G=5.9 p=0.55 | G=0.0 p=0.99 | G=0.5 p=0.47 |
| Library OpenSSL 3.0.2 run1 openssl-genpkey P-384 | 100000 | G=42.8 p=0.078 | G=10.5 p=0.033 | G=5.4 p=0.61 | G=0.0 p=1 | G=2.6 p=0.1 |
| Library OpenSSL 3.0.2 run1 openssl-genpkey X25519 | 100000 | **G=277260.0 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library OpenSSL 3.0.2 run1 openssl-genpkey secp256k1 | 100000 | G=38.8 p=0.16 | G=5.0 p=0.29 | G=6.3 p=0.51 | G=0.0 p=1 | G=0.2 p=0.64 |
| Library OpenSSL 3.0.2 run2 openssl-genpkey Ed25519 | 100000 | G=35.3 p=0.27 | G=9.2 p=0.057 | G=15.6 p=0.029 | - | G=2.5 p=0.12 |
| Library OpenSSL 3.0.2 run2 openssl-genpkey P-256 | 100000 | G=16.6 p=0.98 | G=2.1 p=0.71 | G=4.2 p=0.76 | G=0.0 p=0.99 | G=0.0 p=0.94 |
| Library OpenSSL 3.0.2 run2 openssl-genpkey P-384 | 100000 | G=28.5 p=0.59 | G=1.8 p=0.77 | G=10.1 p=0.19 | G=0.0 p=1 | G=0.5 p=0.48 |
| Library OpenSSL 3.0.2 run2 openssl-genpkey X25519 | 100000 | **G=277265.1 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library OpenSSL 3.0.2 run2 openssl-genpkey secp256k1 | 100000 | G=23.5 p=0.83 | G=1.8 p=0.78 | G=3.5 p=0.83 | G=0.0 p=1 | G=0.0 p=0.99 |
| Library OpenSSL 3.3.7 run1 openssl-genpkey Ed25519 | 100000 | G=34.0 p=0.32 | G=1.1 p=0.89 | G=2.9 p=0.9 | - | G=0.1 p=0.77 |
| Library OpenSSL 3.3.7 run1 openssl-genpkey P-256 | 100000 | G=21.0 p=0.91 | G=0.4 p=0.99 | G=3.1 p=0.88 | G=0.0 p=0.99 | G=0.1 p=0.7 |
| Library OpenSSL 3.3.7 run1 openssl-genpkey P-384 | 100000 | G=22.4 p=0.87 | G=4.4 p=0.35 | G=3.2 p=0.86 | G=0.0 p=1 | G=0.0 p=0.99 |
| Library OpenSSL 3.3.7 run1 openssl-genpkey X25519 | 100000 | **G=277263.6 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library OpenSSL 3.3.7 run1 openssl-genpkey secp256k1 | 100000 | G=20.9 p=0.91 | G=1.9 p=0.75 | G=1.8 p=0.97 | G=0.0 p=1 | G=1.6 p=0.21 |
| Library OpenSSL 3.3.7 run2 openssl-genpkey Ed25519 | 100000 | G=26.0 p=0.72 | G=0.3 p=0.99 | G=14.3 p=0.046 | - | G=0.7 p=0.4 |
| Library OpenSSL 3.3.7 run2 openssl-genpkey P-256 | 100000 | G=45.8 p=0.043 | G=7.8 p=0.1 | G=3.8 p=0.8 | G=0.0 p=0.99 | G=0.2 p=0.69 |
| Library OpenSSL 3.3.7 run2 openssl-genpkey P-384 | 100000 | G=16.9 p=0.98 | G=0.5 p=0.97 | G=3.5 p=0.83 | G=0.0 p=1 | G=0.9 p=0.34 |
| Library OpenSSL 3.3.7 run2 openssl-genpkey X25519 | 100000 | **G=277270.8 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library OpenSSL 3.3.7 run2 openssl-genpkey secp256k1 | 100000 | G=40.4 p=0.12 | G=10.0 p=0.041 | G=4.7 p=0.7 | G=0.0 p=1 | G=0.1 p=0.76 |
| Library OpenSSL 3.5.9 run1 openssl-genpkey Ed25519 | 100000 | G=30.1 p=0.51 | G=7.3 p=0.12 | G=8.3 p=0.3 | - | G=1.5 p=0.22 |
| Library OpenSSL 3.5.9 run1 openssl-genpkey P-256 | 100000 | G=39.1 p=0.15 | G=4.7 p=0.32 | G=8.2 p=0.32 | G=0.0 p=0.99 | G=0.0 p=0.99 |
| Library OpenSSL 3.5.9 run1 openssl-genpkey P-384 | 100000 | G=42.4 p=0.083 | G=4.3 p=0.36 | G=12.0 p=0.1 | G=0.0 p=1 | G=0.0 p=0.83 |
| Library OpenSSL 3.5.9 run1 openssl-genpkey X25519 | 100000 | **G=277267.5 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library OpenSSL 3.5.9 run1 openssl-genpkey secp256k1 | 100000 | G=41.5 p=0.098 | G=0.3 p=0.99 | G=5.3 p=0.62 | G=0.0 p=1 | G=1.4 p=0.24 |
| Library OpenSSL 3.5.9 run2 openssl-genpkey Ed25519 | 100000 | G=36.8 p=0.22 | G=5.6 p=0.23 | G=2.7 p=0.91 | - | G=1.0 p=0.33 |
| Library OpenSSL 3.5.9 run2 openssl-genpkey P-256 | 100000 | G=30.5 p=0.49 | G=1.4 p=0.85 | G=9.5 p=0.22 | G=0.0 p=0.99 | G=0.5 p=0.48 |
| Library OpenSSL 3.5.9 run2 openssl-genpkey P-384 | 100000 | G=44.4 p=0.056 | G=16.9 p=0.002 | G=10.2 p=0.18 | G=0.0 p=1 | G=0.7 p=0.41 |
| Library OpenSSL 3.5.9 run2 openssl-genpkey X25519 | 100000 | **G=277264.8 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library OpenSSL 3.5.9 run2 openssl-genpkey secp256k1 | 100000 | G=34.5 p=0.3 | G=5.7 p=0.22 | G=7.6 p=0.36 | G=0.0 p=1 | G=0.1 p=0.74 |
| Library libsecp256k1 (coincurve) 13.0.0 run1 coincurve secp256k1 | 100000 | G=33.1 p=0.37 | G=4.2 p=0.39 | G=2.3 p=0.94 | G=0.0 p=1 | G=1.4 p=0.24 |
| Library libsecp256k1 (coincurve) 13.0.0 run2 coincurve secp256k1 | 100000 | G=32.9 p=0.37 | G=3.1 p=0.54 | G=5.0 p=0.66 | G=0.0 p=1 | G=0.5 p=0.47 |
| Library libsecp256k1 (coincurve) 21.0.0 run1 coincurve secp256k1 | 100000 | G=24.3 p=0.8 | G=0.5 p=0.98 | G=8.7 p=0.28 | G=0.0 p=1 | G=0.5 p=0.5 |
| Library libsecp256k1 (coincurve) 21.0.0 run2 coincurve secp256k1 | 100000 | G=37.0 p=0.21 | G=7.3 p=0.12 | G=15.1 p=0.035 | G=0.0 p=1 | G=0.4 p=0.52 |
| Library libsodium (PyNaCl) 1.4.0 (libsodium ?) run1 pynacl Ed25519 | 100000 | G=33.5 p=0.34 | G=1.3 p=0.87 | G=1.5 p=0.98 | - | G=0.3 p=0.57 |
| Library libsodium (PyNaCl) 1.4.0 (libsodium ?) run1 pynacl X25519 | 100000 | G=30.8 p=0.48 | G=2.3 p=0.68 | G=9.9 p=0.2 | - | G=0.4 p=0.52 |
| Library libsodium (PyNaCl) 1.4.0 (libsodium ?) run2 pynacl Ed25519 | 100000 | G=32.3 p=0.4 | G=4.2 p=0.38 | G=10.4 p=0.17 | - | G=1.8 p=0.18 |
| Library libsodium (PyNaCl) 1.4.0 (libsodium ?) run2 pynacl X25519 | 100000 | G=34.0 p=0.33 | G=2.1 p=0.72 | G=2.3 p=0.94 | - | G=0.0 p=0.94 |
| Library libsodium (PyNaCl) 1.6.2 (libsodium ?) run1 pynacl Ed25519 | 100000 | G=35.9 p=0.25 | G=5.1 p=0.28 | G=6.4 p=0.5 | - | G=0.7 p=0.4 |
| Library libsodium (PyNaCl) 1.6.2 (libsodium ?) run1 pynacl X25519 | 100000 | G=45.9 p=0.042 | G=15.6 p=0.0037 | G=15.2 p=0.034 | - | G=0.2 p=0.68 |
| Library libsodium (PyNaCl) 1.6.2 (libsodium ?) run2 pynacl Ed25519 | 100000 | G=27.4 p=0.65 | G=2.4 p=0.66 | G=1.5 p=0.98 | - | G=0.4 p=0.51 |
| Library libsodium (PyNaCl) 1.6.2 (libsodium ?) run2 pynacl X25519 | 100000 | G=34.7 p=0.29 | G=2.6 p=0.63 | G=4.0 p=0.78 | - | G=0.7 p=0.4 |
| Library pycryptodome 3.9.9 run1 pycryptodome P-256 | 100000 | G=30.2 p=0.51 | G=4.7 p=0.32 | G=8.6 p=0.28 | G=0.0 p=0.99 | G=0.5 p=0.5 |
| Library pycryptodome 3.9.9 run2 pycryptodome P-256 | 100000 | G=27.9 p=0.62 | G=4.6 p=0.33 | G=10.1 p=0.18 | G=0.0 p=0.99 | G=0.8 p=0.36 |
| Library pycryptodome 4.6.0 run1 pycryptodome P-256 | 100000 | G=29.4 p=0.55 | G=3.0 p=0.55 | G=0.6 p=1 | G=0.0 p=0.99 | G=0.0 p=0.87 |
| Library pycryptodome 4.6.0 run2 pycryptodome P-256 | 100000 | G=37.4 p=0.2 | G=3.6 p=0.46 | G=5.5 p=0.6 | G=0.0 p=0.99 | G=0.3 p=0.56 |
| Library python-cryptography 3.4.8 (OpenSSL 1.1.1l  24 Aug 2021) run1 python-cryptography Ed25519 | 100000 | G=35.0 p=0.28 | G=10.7 p=0.031 | G=11.5 p=0.12 | - | G=0.2 p=0.62 |
| Library python-cryptography 3.4.8 (OpenSSL 1.1.1l  24 Aug 2021) run1 python-cryptography P-256 | 100000 | G=30.7 p=0.48 | G=3.3 p=0.51 | G=2.2 p=0.95 | G=0.0 p=0.99 | G=1.1 p=0.29 |
| Library python-cryptography 3.4.8 (OpenSSL 1.1.1l  24 Aug 2021) run1 python-cryptography X25519 | 100000 | **G=277269.2 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library python-cryptography 3.4.8 (OpenSSL 1.1.1l  24 Aug 2021) run1 python-cryptography secp256k1 | 100000 | G=34.3 p=0.31 | G=4.1 p=0.39 | G=5.5 p=0.6 | G=0.0 p=1 | G=0.2 p=0.64 |
| Library python-cryptography 3.4.8 (OpenSSL 1.1.1l  24 Aug 2021) run2 python-cryptography Ed25519 | 100000 | G=34.3 p=0.31 | G=4.3 p=0.37 | G=3.2 p=0.87 | - | G=0.0 p=0.87 |
| Library python-cryptography 3.4.8 (OpenSSL 1.1.1l  24 Aug 2021) run2 python-cryptography P-256 | 100000 | G=30.2 p=0.51 | G=3.9 p=0.41 | G=2.9 p=0.89 | G=0.0 p=0.99 | G=0.0 p=0.94 |
| Library python-cryptography 3.4.8 (OpenSSL 1.1.1l  24 Aug 2021) run2 python-cryptography X25519 | 100000 | **G=277273.9 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library python-cryptography 3.4.8 (OpenSSL 1.1.1l  24 Aug 2021) run2 python-cryptography secp256k1 | 100000 | G=34.2 p=0.32 | G=0.8 p=0.94 | G=5.6 p=0.59 | G=0.0 p=1 | G=0.2 p=0.62 |
| Library python-cryptography 50.0.2 (OpenSSL 4.0.3 29 Sep 2026) run1 python-cryptography Ed25519 | 100000 | G=37.2 p=0.21 | G=3.9 p=0.43 | G=3.8 p=0.8 | - | G=1.3 p=0.25 |
| Library python-cryptography 50.0.2 (OpenSSL 4.0.3 29 Sep 2026) run1 python-cryptography P-256 | 100000 | G=35.2 p=0.28 | G=7.2 p=0.13 | G=7.3 p=0.4 | G=0.0 p=0.99 | G=0.9 p=0.34 |
| Library python-cryptography 50.0.2 (OpenSSL 4.0.3 29 Sep 2026) run1 python-cryptography X25519 | 100000 | **G=277265.1 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library python-cryptography 50.0.2 (OpenSSL 4.0.3 29 Sep 2026) run1 python-cryptography secp256k1 | 100000 | G=38.7 p=0.16 | G=6.4 p=0.17 | G=6.6 p=0.48 | G=0.0 p=1 | G=0.3 p=0.57 |
| Library python-cryptography 50.0.2 (OpenSSL 4.0.3 29 Sep 2026) run2 python-cryptography Ed25519 | 100000 | G=32.2 p=0.41 | G=5.2 p=0.27 | G=7.1 p=0.41 | - | G=0.2 p=0.62 |
| Library python-cryptography 50.0.2 (OpenSSL 4.0.3 29 Sep 2026) run2 python-cryptography P-256 | 100000 | G=25.4 p=0.75 | G=3.7 p=0.45 | G=4.6 p=0.71 | G=0.0 p=0.99 | G=1.0 p=0.32 |
| Library python-cryptography 50.0.2 (OpenSSL 4.0.3 29 Sep 2026) run2 python-cryptography X25519 | 100000 | **G=277267.4 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library python-cryptography 50.0.2 (OpenSSL 4.0.3 29 Sep 2026) run2 python-cryptography secp256k1 | 100000 | G=18.0 p=0.97 | G=2.6 p=0.63 | G=5.1 p=0.65 | G=0.0 p=1 | G=0.2 p=0.68 |
| Library python-ecdsa 0.13.3 run1 python-ecdsa P-256 | 100000 | G=38.9 p=0.16 | G=2.3 p=0.69 | G=4.2 p=0.76 | G=0.0 p=0.99 | G=0.2 p=0.64 |
| Library python-ecdsa 0.13.3 run1 python-ecdsa secp256k1 | 100000 | G=17.9 p=0.97 | G=1.4 p=0.84 | G=14.5 p=0.043 | G=0.0 p=1 | G=4.2 p=0.041 |
| Library python-ecdsa 0.13.3 run2 python-ecdsa P-256 | 100000 | G=28.4 p=0.6 | G=8.3 p=0.081 | G=3.5 p=0.84 | G=0.0 p=0.99 | G=0.5 p=0.47 |
| Library python-ecdsa 0.13.3 run2 python-ecdsa secp256k1 | 100000 | G=25.6 p=0.74 | G=1.9 p=0.76 | G=6.7 p=0.46 | G=0.0 p=1 | G=0.2 p=0.62 |
| Library python-ecdsa 0.16.1 run1 python-ecdsa P-256 | 100000 | G=33.0 p=0.37 | G=3.2 p=0.52 | G=4.8 p=0.68 | G=0.0 p=0.99 | G=2.0 p=0.15 |
| Library python-ecdsa 0.16.1 run2 python-ecdsa P-256 | 100000 | G=35.3 p=0.27 | G=4.1 p=0.39 | G=2.1 p=0.95 | G=0.0 p=0.99 | G=0.0 p=0.86 |
| Library python-ecdsa 0.19.2 run1 python-ecdsa P-256 | 100000 | G=38.3 p=0.17 | G=1.7 p=0.79 | G=10.3 p=0.17 | G=0.0 p=0.99 | G=0.4 p=0.53 |
| Library python-ecdsa 0.19.2 run1 python-ecdsa-rfc6979 P-256 | 100000 | G=20.4 p=0.93 | G=2.1 p=0.72 | G=12.4 p=0.087 | G=0.0 p=0.99 | G=0.0 p=0.93 |
| Library python-ecdsa 0.19.2 run2 python-ecdsa P-256 | 100000 | G=24.5 p=0.79 | G=5.7 p=0.22 | G=4.4 p=0.73 | G=0.0 p=0.99 | G=0.4 p=0.54 |
| Library python-ecdsa 0.19.2 run2 python-ecdsa-rfc6979 P-256 | 100000 | G=29.6 p=0.54 | G=1.0 p=0.91 | G=6.2 p=0.52 | G=0.0 p=0.99 | G=0.3 p=0.61 |
| Synthetic synthetic clamp+k_uniform seed1 synthetic P-256 | 100000 | **G=277266.1 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | G=0.0 p=0.99 | **G=693147.2 p=0** |
| Synthetic synthetic modred64+k_uniform seed1 synthetic P-256 | 100000 | G=32.8 p=0.38 | G=5.3 p=0.26 | G=9.2 p=0.24 | G=0.0 p=0.99 | G=0.6 p=0.44 |
| Synthetic synthetic short+k_uniform seed1 synthetic P-256 | 100000 | **G=693147.2 p=0** | **G=554517.7 p=0** | G=3.9 p=0.79 | G=0.0 p=0.99 | **G=6349.7 p=0** |
| Synthetic synthetic topbit+k_uniform seed1 synthetic P-256 | 100000 | **G=138644.1 p=0** | **G=138629.4 p=0** | G=6.9 p=0.44 | G=0.0 p=0.99 | **G=6349.7 p=0** |
| Synthetic synthetic uniform+k_rfc6979 seed1 synthetic P-256 | 100000 | G=27.4 p=0.65 | G=2.1 p=0.72 | G=7.0 p=0.43 | G=0.0 p=0.99 | G=2.2 p=0.14 |
| Synthetic synthetic uniform+k_top8zero seed1 synthetic P-256 | 100000 | G=25.8 p=0.73 | G=6.3 p=0.18 | G=3.5 p=0.83 | G=0.0 p=0.99 | G=-0.0 p=1 |
| Synthetic synthetic uniform+k_uniform seed1 synthetic P-256 | 100000 | G=37.0 p=0.21 | G=10.2 p=0.038 | G=11.9 p=0.11 | G=0.0 p=0.99 | G=1.4 p=0.23 |
| Synthetic synthetic uniform+k_uniform seed2 synthetic P-256 | 100000 | G=35.4 p=0.27 | G=2.3 p=0.68 | G=7.9 p=0.34 | G=0.0 p=0.99 | G=0.4 p=0.54 |
| Library OpenSSL 1.1.1w-src run1 openssl-genpkey Ed25519 | 100000 | G=34.7 p=0.3 | G=2.9 p=0.58 | G=12.0 p=0.1 | - | G=0.0 p=0.94 |
| Library OpenSSL 1.1.1w-src run1 openssl-genpkey P-256 | 100000 | G=33.7 p=0.34 | G=4.8 p=0.31 | G=14.5 p=0.042 | G=0.0 p=0.99 | G=1.2 p=0.28 |
| Library OpenSSL 1.1.1w-src run1 openssl-genpkey P-384 | 100000 | G=33.2 p=0.36 | G=4.1 p=0.39 | G=8.2 p=0.32 | G=0.0 p=1 | G=0.2 p=0.62 |
| Library OpenSSL 1.1.1w-src run1 openssl-genpkey X25519 | 100000 | **G=277262.8 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library OpenSSL 1.1.1w-src run1 openssl-genpkey secp256k1 | 100000 | G=28.6 p=0.59 | G=1.6 p=0.82 | G=11.2 p=0.13 | G=0.0 p=1 | G=0.0 p=0.96 |
| Library OpenSSL 1.1.1w-src run2 openssl-genpkey Ed25519 | 100000 | G=45.2 p=0.048 | G=8.5 p=0.075 | G=7.1 p=0.41 | - | G=3.9 p=0.049 |
| Library OpenSSL 1.1.1w-src run2 openssl-genpkey P-256 | 100000 | G=35.1 p=0.28 | G=0.5 p=0.97 | G=2.4 p=0.94 | G=0.0 p=0.99 | G=0.8 p=0.36 |
| Library OpenSSL 1.1.1w-src run2 openssl-genpkey P-384 | 100000 | G=34.0 p=0.33 | G=3.5 p=0.48 | G=4.9 p=0.67 | G=0.0 p=1 | G=0.1 p=0.73 |
| Library OpenSSL 1.1.1w-src run2 openssl-genpkey X25519 | 100000 | **G=277267.5 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | - | **G=693147.2 p=0** |
| Library OpenSSL 1.1.1w-src run2 openssl-genpkey secp256k1 | 100000 | G=57.5 p=0.0026 | G=14.0 p=0.0073 | G=4.4 p=0.73 | G=0.0 p=1 | G=0.7 p=0.4 |
