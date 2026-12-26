# G test against the uniform model: scalar_v1

| source | keys | msb5 | deficit | lsb3 | wrap | clamped |
|---|---:|---|---|---|---|---|
| Library BoringSSL 0.20251002.0 (API 36) run1 boringssl Ed25519 | 100000 | G=19.2 p=0.95 | G=2.1 p=0.72 | G=6.7 p=0.46 | - | G=0.6 p=0.46 |
| Library BoringSSL 0.20251002.0 (API 36) run1 boringssl P-224 | 100000 | G=25.2 p=0.76 | G=4.4 p=0.36 | G=15.1 p=0.035 | G=0.0 p=1 | G=1.0 p=0.32 |
| Library BoringSSL 0.20251002.0 (API 36) run1 boringssl P-256 | 100000 | G=25.4 p=0.75 | G=3.8 p=0.44 | G=11.7 p=0.11 | G=0.0 p=0.99 | G=0.3 p=0.6 |
| Library BoringSSL 0.20251002.0 (API 36) run1 boringssl P-384 | 100000 | G=30.1 p=0.51 | G=1.6 p=0.81 | G=10.3 p=0.17 | G=0.0 p=1 | G=4.0 p=0.044 |
| Library BoringSSL 0.20251002.0 (API 36) run1 boringssl P-521 | 100000 | G=42.4 p=0.084 | G=6.3 p=0.18 | G=9.2 p=0.24 | G=0.0 p=1 | G=0.2 p=0.69 |
| Library BoringSSL 0.20251002.0 (API 36) run1 boringssl X25519 | 100000 | **G=277260.1 p=0** | **G=138629.4 p=0** | **G=415888.3 p=0** | - | **G=6349.7 p=0** |
| Library BoringSSL 0.20251002.0 (API 36) run2 boringssl Ed25519 | 100000 | G=32.6 p=0.39 | G=4.0 p=0.41 | G=2.2 p=0.95 | - | G=0.4 p=0.55 |
| Library BoringSSL 0.20251002.0 (API 36) run2 boringssl P-224 | 100000 | G=22.3 p=0.87 | G=9.1 p=0.058 | G=9.8 p=0.2 | G=0.0 p=1 | G=0.0 p=0.84 |
| Library BoringSSL 0.20251002.0 (API 36) run2 boringssl P-256 | 100000 | G=36.5 p=0.23 | G=5.8 p=0.21 | G=8.2 p=0.32 | G=0.0 p=0.99 | G=0.5 p=0.48 |
| Library BoringSSL 0.20251002.0 (API 36) run2 boringssl P-384 | 100000 | G=26.7 p=0.69 | G=1.9 p=0.75 | G=14.3 p=0.047 | G=0.0 p=1 | G=0.8 p=0.38 |
| Library BoringSSL 0.20251002.0 (API 36) run2 boringssl P-521 | 100000 | G=31.9 p=0.42 | G=6.7 p=0.15 | G=11.4 p=0.12 | G=0.0 p=1 | G=0.9 p=0.36 |
| Library BoringSSL 0.20251002.0 (API 36) run2 boringssl X25519 | 100000 | **G=277262.5 p=0** | **G=138629.4 p=0** | **G=415888.3 p=0** | - | **G=6349.7 p=0** |
| Synthetic synthetic clamp+k_uniform seed1 synthetic P-256 | 100000 | **G=277266.1 p=0** | **G=277258.9 p=0** | **G=415888.3 p=0** | G=0.0 p=0.99 | **G=693147.2 p=0** |
| Synthetic synthetic modred64+k_uniform seed1 synthetic P-256 | 100000 | G=32.8 p=0.38 | G=5.3 p=0.26 | G=9.2 p=0.24 | G=0.0 p=0.99 | G=0.6 p=0.44 |
| Synthetic synthetic short+k_uniform seed1 synthetic P-256 | 100000 | **G=693147.2 p=0** | **G=554517.7 p=0** | G=3.9 p=0.79 | G=0.0 p=0.99 | **G=6349.7 p=0** |
| Synthetic synthetic topbit+k_uniform seed1 synthetic P-256 | 100000 | **G=138644.1 p=0** | **G=138629.4 p=0** | G=6.9 p=0.44 | G=0.0 p=0.99 | **G=6349.7 p=0** |
| Synthetic synthetic uniform+k_rfc6979 seed1 synthetic P-256 | 100000 | G=27.4 p=0.65 | G=2.1 p=0.72 | G=7.0 p=0.43 | G=0.0 p=0.99 | G=2.2 p=0.14 |
| Synthetic synthetic uniform+k_top8zero seed1 synthetic P-256 | 100000 | G=25.8 p=0.73 | G=6.3 p=0.18 | G=3.5 p=0.83 | G=0.0 p=0.99 | G=-0.0 p=1 |
| Synthetic synthetic uniform+k_uniform seed1 synthetic P-256 | 100000 | G=37.0 p=0.21 | G=10.2 p=0.038 | G=11.9 p=0.11 | G=0.0 p=0.99 | G=1.4 p=0.23 |
| Synthetic synthetic uniform+k_uniform seed2 synthetic P-256 | 100000 | G=35.4 p=0.27 | G=2.3 p=0.68 | G=7.9 p=0.34 | G=0.0 p=0.99 | G=0.4 p=0.54 |
