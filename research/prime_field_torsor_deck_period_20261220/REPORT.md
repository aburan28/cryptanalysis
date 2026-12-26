# Torsor / Deck-Period Homomorphic Selectors on Prime-Order Curves (`TORSOR-DECK-20261220`)

## Executive summary

We tested whether any algebraic `k`-descent, torsor, or deck-period coordinate selector (`chi_k(x)`, `chi_k(y)`, `chi_k(psi_k(x))`, `chi_k(x - c)`) on ordinary prime-order elliptic curves `E/F_p` (`gcd(r, k) = 1`, `k in {2, 3, 5, 7}`) acts as a nontrivial homomorphism `E(F_p) -> Z/kZ` or exhibits non-uniform mutual information with `log_G(P) mod k` `[pcc:unverified]`. Across all **128 prime-order cells** (6 primary curves at `p in {100003, 131071}` plus 2 auxiliary `p = 100591 = 1 mod 210` curves, 4 selectors, `k in {2, 3, 5, 7}`), **no falsifier fired** (`falsifier_fired = false`): every prime-order cell matches the uniform-random null (`V_hom >= 48.71%`, `MI <= 0.009960` bits), while all three planted `k | #E(F_p)` algebraic descent controls exhibit exact `0.00%` homomorphism violation (`0 / 30,000` pairs) and full `log_2(k)` bits of mutual information `[pcc:unverified]`.

- **P1 confirmed (Lean 4 formalization):** `lean/TorsorDeck.lean` (zero external dependencies, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms `[propext, Quot.sound]` only) proves that every additive homomorphism from an `r`-torsion group `G` (or `Z/rZ`) to `Z/kZ` is identically zero when `Nat.Coprime r k`, together with the `k | r` planted-control projection converse `[pcc:unverified]`.
- **P2 confirmed (Prime-order coordinate selectors):** Across all 96 primary cells (`p in {100003, 131071}`), `min V_hom = 49.19%` (well above the `40%` floor) and `max MI = 0.009960` bits (well below the `0.05` bits falsifier); across all 128 cells including `p = 100591 = 1 mod 210`, `min V_hom = 48.71%` and `max MI = 0.009960` bits, with permutation-null tail counts calibrated (`12/128 > p95`, `2/128 > p99`, `min p = 0.0100`) `[pcc:unverified]`.
- **P3 confirmed (Planted `k`-descent controls):** On ordinary curves with `k | #E(F_p)` (`k in {2, 3, 5}`), the rational-coordinate algebraic descent maps `delta_2(P) = chi_2(x - x_T)`, `delta_3(P) = chi_3(L_T(x, y))`, and `delta_5(P) = chi_5(f_{5, T}(P))` achieve exact **`0 / 10,000` (`0.00%`)** homomorphism violations each and `MI = 0.9997`, `1.5848`, `2.3213` bits (`log_2(k) = 1.0000, 1.5850, 2.3219`) `[pcc:unverified]`.
- **Otto harness decision (`refuted`, audit PASS):** In `otto_lab/`, `96/96` runs completed across `baseline`, `aa`, `planted_control`, and `candidate`; negative control `aa` passed (`168,965` vs `169,059`, `+556 ppm`), positive control `planted_control` passed (`0` vs `169,059`, `+1,000,000 ppm`), and `candidate` was killed (`169,751` vs `169,059`, `-4,094 ppm`); `otto audit` reports `99 entries ... chain intact, every decision re-derived` `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing the benchmark record. This closes `LEAD-EXO-torsor-deck-period` (`TORSOR-DECK`) for rational-coordinate `k`-torsion / deck-period selectors on prime-order curves `[pcc:unverified]`.

![Prime-order selectors vs planted k-descent controls across k in {2, 3, 5, 7}](REPORT.svg)

## Per-`k` summary across prime-order curves (`128` cells)

| `k` | Cells | Uniform null `(k-1)/k` | Mean `V_hom` | Min `V_hom` | Max `V_hom` | Mean `MI` (bits) | Max `MI` (bits) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | 32 | `50.00%` | `49.98%` | `48.71%` | `51.47%` | `0.000190` | `0.001247` |
| `3` | 32 | `66.67%` | `66.64%` | `65.95%` | `68.02%` | `0.000872` | `0.002802` |
| `5` | 32 | `80.00%` | `80.05%` | `79.25%` | `80.98%` | `0.003228` | `0.005702` |
| `7` | 32 | `85.71%` | `85.78%` | `85.33%` | `86.34%` | `0.006457` | `0.009960` |

All measurements are from `results-summary.json` (`10,000` pairs and `4,096` MI points per cell, `200` permutation-null trials, total runtime `6.481 s`) `[pcc:unverified]`.

## Per-selector summary (`32` cells per selector)

| Selector | Cells | Min `V_hom` | Max `MI` (bits) | Min permutation `p` | Verdict |
|---|---:|---:|---:|---:|---|
| `chi_k(x)` | 32 | `49.19%` | `0.008865` | `0.0249` | Matches uniform null (P2 confirmed) |
| `chi_k(y)` | 32 | `48.71%` | `0.008551` | `0.0100` | Matches uniform null (P2 confirmed) |
| `chi_k(psi_k(x))` | 32 | `49.54%` | `0.008103` | `0.0100` | Matches uniform null (P2 confirmed) |
| `chi_k(x - c)` | 32 | `49.62%` | `0.009960` | `0.0149` | Matches uniform null (P2 confirmed) |

All entries carry `[pcc:unverified]`.

## Planted `k`-torsion positive controls (`k | #E(F_p)`)

| `k` | Prime `p` | Curve `y^2 = x^3 + 3x + b` | Subgroup order | Algebraic descent map | Violations (`/10,000`) | `MI` (bits) | `log_2(k)` | Perm `p` |
|---:|---:|---|---:|---|---:|---:|---:|---:|
| `2` | `100003` | `b = 1` | `99,810` | `chi_2(x - x_T)` | `0` (`0.00%`) | `0.999667` | `1.000000` | `0.0050` |
| `3` | `100003` | `b = 1` | `99,810` | `chi_3(L_T(x, y))` | `0` (`0.00%`) | `1.584801` | `1.584963` | `0.0050` |
| `5` | `131071` | `b = 3` | `130,590` | `chi_5(f_{5, T}(P))` | `0` (`0.00%`) | `2.321308` | `2.321928` | `0.0050` |

All three planted controls pass P3 with `0` homomorphism violations across `30,000` total pairs and maximal mutual information (`p = 1/201`) `[pcc:unverified]`.

## Lean 4 formalization (`lean/TorsorDeck.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` and `lean TorsorDeck.lean` exit `0`, `0 sorry`, `#print axioms` reports only `propext` and `Quot.sound`):

- `TorsorDeck.hom_torsion_trivial`: for any additive group `(G, zero, add)` with `nsmul zero add r x = zero` for all `x : G` and `Nat.Coprime r k`, every additive homomorphism `f : G -> Z/kZ` satisfies `f x % k = 0` for all `x`.
- `TorsorDeck.zmod_hom_trivial`: explicit `Z/rZ -> Z/kZ` form for `r`-periodic additive maps modulo `k`.
- `TorsorDeck.int_dvd_of_bezout`: explicit integer Bezout identity `u * r + v * k = 1` proof.
- `TorsorDeck.zmod_projection_hom` and `TorsorDeck.zmod_projection_nontrivial`: when `k | r` and `k >= 2`, `x -> x % k` is a well-defined nontrivial additive homomorphism `Z/rZ -> Z/kZ` (the formal counterpart to P3).

## Controls, implementation notes, and claim limits

- **Unit tests & static analysis:** `cargo test --release` passes `4/4` tests (exact `chi_k` multiplicativity on `p = 100591 = 1 mod 210`, exact vanishing of `psi_2, psi_3, psi_5, psi_7` on `k`-torsion points, exact `0`-violation planted controls, and prime-order curve invariants); `cargo clippy --all-targets -- -D warnings` passes with `0` warnings and `#![forbid(unsafe_code)]` `[pcc:unverified]`.
- **Pre-outcome implementation note on auxiliary prime:** Frozen `PROTOCOL.md` listed `p = 100171` as an auxiliary `1 mod 210` check; `100171 = 109 x 919` is composite, so without editing frozen `PROTOCOL.md` or `PREDICTIONS.md`, the auxiliary `p = 1 mod 210` panel was executed at the smallest prime `> 100000` satisfying `p = 1 mod 210`, namely `p = 100591` (`100590 = 2 x 3 x 5 x 7 x 479`). The primary 6-curve panel at `p in {100003, 131071}` is completely unchanged `[pcc:unverified]`.
- **Claim limits:** Toy prime-field curves (`p <= 131071`) and four rational-coordinate selector families only. No coordinate-input ECDLP solver is constructed; no `PCC-*` claim is minted.
