# Report: Synthetic Prime-Field HNP Nonce-Leakage LLL Control (`HNP-NONCE-LEAK-CONTROL-20261222`)

- **Study ID:** `HNP-NONCE-LEAK-CONTROL-20261222`
- **Branch:** `research/prime-hnp-nonce-leak-ctrl-20261222`
- **Verdict:** **`PASS`** (frozen falsifier **NOT fired**) `[pcc:unverified]`
- **Standing:** Strictly synthetic toy prime-order curves (`32`-bit and `48`-bit, public parameters only, zero real keys). Every empirical count, ratio, exponent, or finding carries `[pcc:unverified]`. Zero `PCC-*` identifiers are minted.

## 1. Summary

Across `106` blind coordinate-only prime-order ECDLP PRs, zero sub-rho algorithms were found `[pcc:unverified]`. This study exercises a standalone zero-dependency **Hidden Number Problem (HNP) Kannan-embedding LLL solver** over `i128` (with double-double `106`-bit Gram-Schmidt orthogonalization, `#![forbid(unsafe_code)]`) on synthetic ECDSA signatures with controlled MSB nonce leakage `l in {0, 1, 2, 3, 4, 6, 8}` bits across two independent streams (Stream A and Stream A', `40` trials per stream per cell, `1,120` total LLL solves) `[pcc:unverified]`:

1. **Null control (`l = 0`):** `0 / 80` (`0.0%`) recovery on `toy32` and `0 / 80` (`0.0%`) recovery on `toy48` — zero false positives `[pcc:unverified]`.
2. **Biased positive control (`l = 6, 8`):** `40 / 40` (`100.0%`) exact scalar recovery `[d]G == Q` in every stream (A and A') at both `toy32` and `toy48` `[pcc:unverified]`.
3. **Verification & stability:** `100%` of recovered scalars pass `[d_hat]G == Q` and appear in the canonical Kannan embedding row (`v[m+1] = +-n`), with `0` integer overflows across all `1,120` solves `[pcc:unverified]`.
4. **Separation from blind coordinate-only ECDLP:** At `l = 8`, mean HNP LLL solve wall time is `95.2 µs` on `toy32` (`~159x` faster than measured `cyclefree_pollard_rho` at `15.1 ms`) and `254.8 µs` on `toy48` (`~11,650x` faster than measured `cyclefree_pollard_rho` at `2.97 s`) `[pcc:unverified]`.
5. **Runtime budget:** Total measurement wall time was `7.9545 s` (`< 60 s` budget) `[pcc:unverified]`.

## 2. Combined Results (Stream A + Stream A')

| Curve | `l` | `d_sig` | Stream A | Stream A' | Combined | Mean ns | Mean LLL iters | Mean swaps | Overflows |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `toy32` | `0` | `12` | `0/40 (0.0%)` | `0/40 (0.0%)` | `0/80 (0.0%)` | `406,423` | `983.5` | `491.8` | `0` `[pcc:unverified]` |
| `toy32` | `1` | `24` | `0/40 (0.0%)` | `0/40 (0.0%)` | `0/80 (0.0%)` | `2,851,614` | `2,927.2` | `1,454.9` | `0` `[pcc:unverified]` |
| `toy32` | `2` | `20` | `38/40 (95.0%)` | `35/40 (87.5%)` | `73/80 (91.3%)` | `1,545,831` | `2,454.3` | `1,221.9` | `0` `[pcc:unverified]` |
| `toy32` | `3` | `14` | `40/40 (100.0%)` | `40/40 (100.0%)` | `80/80 (100.0%)` | `477,134` | `1,451.4` | `725.5` | `0` `[pcc:unverified]` |
| `toy32` | `4` | `12` | `40/40 (100.0%)` | `40/40 (100.0%)` | `80/80 (100.0%)` | `293,441` | `1,101.1` | `551.9` | `0` `[pcc:unverified]` |
| `toy32` | `6` | `10` | `40/40 (100.0%)` | `40/40 (100.0%)` | `80/80 (100.0%)` | `172,802` | `802.4` | `403.9` | `0` `[pcc:unverified]` |
| `toy32` | `8` | `8` | `40/40 (100.0%)` | `40/40 (100.0%)` | `80/80 (100.0%)` | `95,241` | `515.8` | `261.6` | `0` `[pcc:unverified]` |
| `toy48` | `0` | `12` | `0/40 (0.0%)` | `0/40 (0.0%)` | `0/80 (0.0%)` | `717,762` | `1,491.2` | `749.3` | `0` `[pcc:unverified]` |
| `toy48` | `1` | `24` | `0/40 (0.0%)` | `0/40 (0.0%)` | `0/80 (0.0%)` | `4,687,930` | `4,587.1` | `2,287.0` | `0` `[pcc:unverified]` |
| `toy48` | `2` | `24` | `3/40 (7.5%)` | `6/40 (15.0%)` | `9/80 (11.3%)` | `4,726,112` | `4,689.2` | `2,338.3` | `0` `[pcc:unverified]` |
| `toy48` | `3` | `20` | `40/40 (100.0%)` | `40/40 (100.0%)` | `80/80 (100.0%)` | `2,363,834` | `3,822.1` | `1,908.6` | `0` `[pcc:unverified]` |
| `toy48` | `4` | `16` | `40/40 (100.0%)` | `40/40 (100.0%)` | `80/80 (100.0%)` | `1,122,441` | `2,679.9` | `1,341.2` | `0` `[pcc:unverified]` |
| `toy48` | `6` | `12` | `40/40 (100.0%)` | `40/40 (100.0%)` | `80/80 (100.0%)` | `446,883` | `1,606.1` | `807.8` | `0` `[pcc:unverified]` |
| `toy48` | `8` | `10` | `40/40 (100.0%)` | `40/40 (100.0%)` | `80/80 (100.0%)` | `254,818` | `1,142.7` | `577.5` | `0` `[pcc:unverified]` |

## 3. Blind `cyclefree_pollard_rho` Baselines

| Curve | Stream | Trials | Recovered | Exact check | Mean ns | Mean group ops |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `toy32` | `A` | `8` | `8/8` | `8/8` | `14,492,330` | `117,453` `[pcc:unverified]` |
| `toy32` | `A_prime` | `8` | `8/8` | `8/8` | `15,741,584` | `120,782` `[pcc:unverified]` |
| `toy48` | `A` | `1` | `1/1` | `1/1` | `2,718,091,207` | `15,782,453` `[pcc:unverified]` |
| `toy48` | `A_prime` | `1` | `1/1` | `1/1` | `3,220,269,828` | `17,853,385` `[pcc:unverified]` |

## 4. Lean 4 Formal Proof

`lean/HnpLattice.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`) establishes `9` Lean 4 theorems (using only standard axioms `[propext, Quot.sound]`) `[pcc:unverified]`:
- `modEq_refl`, `modEq_of_dvd`, `modEq_symm`, `modEq_trans`, `modEq_mul_left`
- `ecdsa_to_hnp_modEq`: `s·k - z - r·d ≡ 0 (mod n)` and `sInv·s ≡ 1 (mod n)` imply `k ≡ (sInv·r)·d + sInv·z (mod n)`
- `hnp_centered_witness`, `kannan_scaled_coord`, `kannan_embedding_membership`: exact integer witness placement of the target vector `(S·(k_0 - K), ..., S·(k_{m-1} - K), d, n)` in the Kannan-embedding lattice span.

## 5. Predictions vs Outcomes

- **P1 (`l = 0` null control):** **Supported** — `0/80` on `toy32` and `0/80` on `toy48` `[pcc:unverified]`.
- **P2 (`l = 6, 8` >= 90% recovery):** **Supported** — `80/80` (`100.0%`) in every `l = 6, 8` cell across both streams and both curves `[pcc:unverified]`.
- **P3 (Leakage transition):** **Supported** — sharp transition at `l = 2` (`91.3%` on `toy32`, `11.3%` on `toy48`) to `100.0%` at `l >= 3` `[pcc:unverified]`.
- **P4 (Cost contrast vs blind rho):** **Supported** — `~159x` (`toy32`) and `~11,650x` (`toy48`) speedup at `l = 8` `[pcc:unverified]`.
- **P5 (Budget < 60 s):** **Supported** — `7.9545 s` total wall time `[pcc:unverified]`.
- **Frozen falsifier:** **`NOT FIRED`** (`verdict: PASS`) `[pcc:unverified]`.

## 6. Scope & Limitations

This is a **positive/negative control study** on synthetic `32`-bit and `48`-bit curves with known MSB nonce leakage. It makes zero claims about real-world keys, standards curves, or blind coordinate-only ECDLP.
