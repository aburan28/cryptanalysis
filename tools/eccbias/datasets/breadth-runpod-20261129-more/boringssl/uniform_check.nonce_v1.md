# G test against the uniform model: nonce_v1

| source | keys | k_msb5 | k_deficit | k_lsb3 | low_s | r_len | s_len |
|---|---:|---|---|---|---|---|---|
| Library BoringSSL 0.20251002.0 (API 36) run1 boringssl P-224 | 300000 | G=21.2 p=0.13 | G=1.2 p=0.76 | G=5.3 p=0.63 | - | - | - |
| Library BoringSSL 0.20251002.0 (API 36) run1 boringssl P-256 | 300000 | G=26.1 p=0.037 | G=10.2 p=0.017 | G=6.3 p=0.51 | - | - | - |
| Library BoringSSL 0.20251002.0 (API 36) run1 boringssl P-384 | 300000 | G=16.2 p=0.37 | G=2.0 p=0.57 | G=8.0 p=0.34 | - | - | - |
| Library BoringSSL 0.20251002.0 (API 36) run1 boringssl P-521 | 300000 | G=23.1 p=0.082 | G=4.3 p=0.23 | G=5.1 p=0.65 | - | - | - |
| Library BoringSSL 0.20251002.0 (API 36) run2 boringssl P-224 | 300000 | G=13.3 p=0.58 | G=4.5 p=0.21 | G=11.4 p=0.12 | - | - | - |
| Library BoringSSL 0.20251002.0 (API 36) run2 boringssl P-256 | 300000 | G=19.1 p=0.21 | G=2.1 p=0.56 | G=8.4 p=0.3 | - | - | - |
| Library BoringSSL 0.20251002.0 (API 36) run2 boringssl P-384 | 300000 | G=13.2 p=0.59 | G=1.2 p=0.74 | G=3.7 p=0.81 | - | - | - |
| Library BoringSSL 0.20251002.0 (API 36) run2 boringssl P-521 | 300000 | G=13.3 p=0.58 | G=4.1 p=0.25 | G=5.2 p=0.63 | - | - | - |
| Synthetic synthetic clamp+k_uniform seed1 synthetic P-256 | 300000 | G=11.7 p=0.7 | G=1.2 p=0.76 | G=7.9 p=0.35 | - | - | - |
| Synthetic synthetic modred64+k_uniform seed1 synthetic P-256 | 300000 | G=8.9 p=0.88 | G=4.0 p=0.26 | G=2.2 p=0.94 | - | - | - |
| Synthetic synthetic short+k_uniform seed1 synthetic P-256 | 300000 | G=15.8 p=0.4 | G=5.8 p=0.12 | G=9.1 p=0.24 | - | - | - |
| Synthetic synthetic topbit+k_uniform seed1 synthetic P-256 | 300000 | G=19.1 p=0.21 | G=1.9 p=0.59 | G=4.6 p=0.71 | - | - | - |
| Synthetic synthetic uniform+k_rfc6979 seed1 synthetic P-256 | 300000 | G=35.5 p=0.0021 | G=4.6 p=0.2 | G=27.5 p=0.00027 | - | - | - |
| Synthetic synthetic uniform+k_top8zero seed1 synthetic P-256 | 300000 | **G=1663553.2 p=0** | **G=1247664.9 p=0** | G=5.5 p=0.6 | - | - | - |
| Synthetic synthetic uniform+k_uniform seed1 synthetic P-256 | 300000 | G=8.1 p=0.92 | G=1.2 p=0.76 | G=4.3 p=0.74 | - | - | - |
| Synthetic synthetic uniform+k_uniform seed2 synthetic P-256 | 300000 | G=5.5 p=0.99 | G=0.5 p=0.91 | G=5.0 p=0.66 | - | - | - |
