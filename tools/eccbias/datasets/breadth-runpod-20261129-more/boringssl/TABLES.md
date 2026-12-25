### Sources

| source | keys | verified | seconds | host |
|---|---:|---:|---:|---|
| BoringSSL 0.20251002.0 (API 36) run1 boringssl Ed25519 | 100000 | 5000 | 14.1 | 9ba2b2772839 |
| BoringSSL 0.20251002.0 (API 36) run1 boringssl P-224 | 100000 | 5000 | 38.2 | 9ba2b2772839 |
| BoringSSL 0.20251002.0 (API 36) run1 boringssl P-256 | 100000 | 5000 | 33.6 | 9ba2b2772839 |
| BoringSSL 0.20251002.0 (API 36) run1 boringssl P-384 | 100000 | 5000 | 241.8 | 9ba2b2772839 |
| BoringSSL 0.20251002.0 (API 36) run1 boringssl P-521 | 100000 | 5000 | 579.7 | 9ba2b2772839 |
| BoringSSL 0.20251002.0 (API 36) run1 boringssl X25519 | 100000 | 5000 | 14.1 | 9ba2b2772839 |
| BoringSSL 0.20251002.0 (API 36) run2 boringssl Ed25519 | 100000 | 5000 | 14.0 | 9ba2b2772839 |
| BoringSSL 0.20251002.0 (API 36) run2 boringssl P-224 | 100000 | 5000 | 38.2 | 9ba2b2772839 |
| BoringSSL 0.20251002.0 (API 36) run2 boringssl P-256 | 100000 | 5000 | 33.7 | 9ba2b2772839 |
| BoringSSL 0.20251002.0 (API 36) run2 boringssl P-384 | 100000 | 5000 | 241.2 | 9ba2b2772839 |
| BoringSSL 0.20251002.0 (API 36) run2 boringssl P-521 | 100000 | 5000 | 580.2 | 9ba2b2772839 |
| BoringSSL 0.20251002.0 (API 36) run2 boringssl X25519 | 100000 | 5000 | 14.0 | 9ba2b2772839 |
| synthetic clamp+k_uniform seed1 synthetic P-256 | 100000 | 5000 | 197.3 | ca4ed9bc5c00 |
| synthetic modred64+k_uniform seed1 synthetic P-256 | 100000 | 5000 | 197.6 | ca4ed9bc5c00 |
| synthetic short+k_uniform seed1 synthetic P-256 | 100000 | 5000 | 196.7 | ca4ed9bc5c00 |
| synthetic topbit+k_uniform seed1 synthetic P-256 | 100000 | 5000 | 197.3 | ca4ed9bc5c00 |
| synthetic uniform+k_rfc6979 seed1 synthetic P-256 | 100000 | 5000 | 200.9 | ca4ed9bc5c00 |
| synthetic uniform+k_top8zero seed1 synthetic P-256 | 100000 | 5000 | 194.5 | ca4ed9bc5c00 |
| synthetic uniform+k_uniform seed1 synthetic P-256 | 100000 | 5000 | 197.4 | ca4ed9bc5c00 |
| synthetic uniform+k_uniform seed2 synthetic P-256 | 100000 | 5000 | 197.2 | ca4ed9bc5c00 |

### Admission controls (protocol §4.5)

| transformation | cut | groups | A/A pairs | max A/A ratio | control result |
|---|---:|---:|---:|---:|---|
| control_mod3 | 0.050 | 1 | 7 | 1.26 | one group: yes |
| encoding_v1 | 0.050 | 4 | 7 | - | 1 planted arm(s) alone |
| nonce_v1 | 0.069 | 4 | 5 | 1.00 | 1 planted arm(s) alone |
| scalar_v1 | 0.116 | 6 | 7 | 1.22 | 3 planted arm(s) alone |
| weight_v1 | 0.050 | 8 | 7 | 1.28 | 3 planted arm(s) alone |

### A/A replicates (scalar_v1, nonce_v1)

| source (run1) | scalar d / floor | nonce d / floor | same group |
|---|---|---|---|
| BoringSSL 0.20251002.0 (API 36) run1 boringssl Ed25519 | 0.034 / 0.038 | - | yes |
| BoringSSL 0.20251002.0 (API 36) run1 boringssl P-224 | 0.042 / 0.037 | 0.022 / 0.023 | yes |
| BoringSSL 0.20251002.0 (API 36) run1 boringssl P-256 | 0.039 / 0.037 | 0.023 / 0.023 | yes |
| BoringSSL 0.20251002.0 (API 36) run1 boringssl P-384 | 0.045 / 0.037 | 0.020 / 0.023 | yes |
| BoringSSL 0.20251002.0 (API 36) run1 boringssl P-521 | 0.041 / 0.037 | 0.022 / 0.022 | yes |
| BoringSSL 0.20251002.0 (API 36) run1 boringssl X25519 | 0.006 / 0.009 | - | yes |
| synthetic uniform+k_uniform seed1 synthetic P-256 | 0.041 / 0.037 | 0.016 / 0.019 | yes |

### Groups: scalar_v1 (cut 0.116)

- **2** (13): BoringSSL 0.20251002.0 (API 36) run1 boringssl P-224; BoringSSL 0.20251002.0 (API 36) run1 boringssl P-256; BoringSSL 0.20251002.0 (API 36) run1 boringssl P-384; BoringSSL 0.20251002.0 (API 36) run1 boringssl P-521; BoringSSL 0.20251002.0 (API 36) run2 boringssl P-224; BoringSSL 0.20251002.0 (API 36) run2 boringssl P-256; BoringSSL 0.20251002.0 (API 36) run2 boringssl P-384; BoringSSL 0.20251002.0 (API 36) run2 boringssl P-521; synthetic modred64+k_uniform seed1 synthetic P-256; synthetic uniform+k_rfc6979 seed1 synthetic P-256; synthetic uniform+k_top8zero seed1 synthetic P-256; synthetic uniform+k_uniform seed1 synthetic P-256; synthetic uniform+k_uniform seed2 synthetic P-256
- **1** (2): BoringSSL 0.20251002.0 (API 36) run1 boringssl Ed25519; BoringSSL 0.20251002.0 (API 36) run2 boringssl Ed25519
- **3** (2): BoringSSL 0.20251002.0 (API 36) run1 boringssl X25519; BoringSSL 0.20251002.0 (API 36) run2 boringssl X25519
- **4** (1): synthetic clamp+k_uniform seed1 synthetic P-256
- **5** (1): synthetic short+k_uniform seed1 synthetic P-256
- **6** (1): synthetic topbit+k_uniform seed1 synthetic P-256

### Groups: nonce_v1 (cut 0.069)

- **3** (7): synthetic clamp+k_uniform seed1 synthetic P-256; synthetic modred64+k_uniform seed1 synthetic P-256; synthetic short+k_uniform seed1 synthetic P-256; synthetic topbit+k_uniform seed1 synthetic P-256; synthetic uniform+k_rfc6979 seed1 synthetic P-256; synthetic uniform+k_uniform seed1 synthetic P-256; synthetic uniform+k_uniform seed2 synthetic P-256
- **1** (6): BoringSSL 0.20251002.0 (API 36) run1 boringssl P-224; BoringSSL 0.20251002.0 (API 36) run1 boringssl P-256; BoringSSL 0.20251002.0 (API 36) run1 boringssl P-384; BoringSSL 0.20251002.0 (API 36) run2 boringssl P-224; BoringSSL 0.20251002.0 (API 36) run2 boringssl P-256; BoringSSL 0.20251002.0 (API 36) run2 boringssl P-384
- **2** (2): BoringSSL 0.20251002.0 (API 36) run1 boringssl P-521; BoringSSL 0.20251002.0 (API 36) run2 boringssl P-521
- **4** (1): synthetic uniform+k_top8zero seed1 synthetic P-256

### Groups: encoding_v1 (cut 0.050)

- **2** (8): BoringSSL 0.20251002.0 (API 36) run1 boringssl P-224; BoringSSL 0.20251002.0 (API 36) run1 boringssl P-256; BoringSSL 0.20251002.0 (API 36) run1 boringssl P-384; BoringSSL 0.20251002.0 (API 36) run1 boringssl P-521; BoringSSL 0.20251002.0 (API 36) run2 boringssl P-224; BoringSSL 0.20251002.0 (API 36) run2 boringssl P-256; BoringSSL 0.20251002.0 (API 36) run2 boringssl P-384; BoringSSL 0.20251002.0 (API 36) run2 boringssl P-521
- **3** (7): synthetic clamp+k_uniform seed1 synthetic P-256; synthetic modred64+k_uniform seed1 synthetic P-256; synthetic short+k_uniform seed1 synthetic P-256; synthetic topbit+k_uniform seed1 synthetic P-256; synthetic uniform+k_top8zero seed1 synthetic P-256; synthetic uniform+k_uniform seed1 synthetic P-256; synthetic uniform+k_uniform seed2 synthetic P-256
- **1** (4): BoringSSL 0.20251002.0 (API 36) run1 boringssl Ed25519; BoringSSL 0.20251002.0 (API 36) run1 boringssl X25519; BoringSSL 0.20251002.0 (API 36) run2 boringssl Ed25519; BoringSSL 0.20251002.0 (API 36) run2 boringssl X25519
- **4** (1): synthetic uniform+k_rfc6979 seed1 synthetic P-256

### Uniform-model flags at the Bonferroni level (library sources)

- `nonce_v1`: 48 tests, level 2.1e-05. Findings: none.
- `scalar_v1`: 96 tests, level 1.0e-05. Findings: none.
  - known structure, stored anti-clamped X25519 scalar (low 3 bits set, bit 254 clear, bit 255 set: BoringSSL X25519_keypair, so that peers that skip the clamp fail every time): BoringSSL 0.20251002.0 (API 36) boringssl

### Attribution (tables from replicate 1, keys/signatures of replicate 2)

| transformation | table | n=1 top-1/2/3 | n=10 | n=100 | groups |
|---|---|---|---|---|---:|
| encoding_v1 | complex-a0.0 | 100.0/100.0/100.0 | 100.0/100.0/100.0 | 100.0/100.0/100.0 | 4 |
| encoding_v1 | complex-a0.5 | 85.7/85.7/85.7 | 85.7/85.7/85.7 | 85.7/85.7/85.7 | 4 |
| encoding_v1 | naive-a0.5 | 100.0/100.0/100.0 | 100.0/100.0/100.0 | 100.0/100.0/100.0 | 4 |
| nonce_v1 | complex-a0.0 | 65.0/94.3/99.8 | 99.7/100.0/100.0 | 97.7/100.0/100.0 | 4 |
| nonce_v1 | complex-a0.5 | 65.0/94.3/99.8 | 100.0/100.0/100.0 | 100.0/100.0/100.0 | 4 |
| nonce_v1 | naive-a0.5 | 64.7/84.1/99.1 | 100.0/100.0/100.0 | 100.0/100.0/100.0 | 4 |
| scalar_v1 | complex-a0.0 | 58.5/97.2/100.0 | 99.9/100.0/100.0 | 100.0/100.0/100.0 | 6 |
| scalar_v1 | complex-a0.5 | 58.5/98.3/100.0 | 99.9/100.0/100.0 | 100.0/100.0/100.0 | 6 |
| scalar_v1 | naive-a0.5 | 58.5/99.0/100.0 | 99.9/100.0/100.0 | 100.0/100.0/100.0 | 6 |
