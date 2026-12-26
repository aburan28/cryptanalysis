# Wave 97D Report: Prime-Field `E(F_p)` Rabin/BBS Point Halving, `N`-Free Quartic Halving, and Hardcore-Bit `LSB(k)`-Oracle Reduction Wall

- **Study ID:** `PRIME-RABIN-BBS-POINT-HALVING-HARDCORE-LSB-REDUCTION-EC-20261225`
- **Experiment ID:** `EXP-PRAB-001`
- **Branch:** `research/prime-rabin-bbs-halving-hardcore-lsb-20261225`
- **Benchrec ID:** `20261226T1350Z-prime-rabin-bbs-halving-hardcore-lsb` (`commit_dirty: false`, `wall_s = 0.899 s`) [pcc:unverified]
- **Artifacts:** `REPORT.svg`, `REPORT.pdf`, `benchmarks/20261225-prime-rabin-bbs-halving-hardcore-lsb/results.json`, `lean/RabinBbsHalvingHardcoreLsbEcWall.lean` [pcc:unverified]

## Executive Summary

We empirically and formally contrasted exponent halving in unknown-order Blum multiplicative groups `(Z/MZ)^*` against point halving `Q |-> [(N+1)/2]Q` and `N`-free quartic algebraic halving on prime-order prime-field elliptic curves `E(F_p)`, testing whether trivial elliptic point halving exposes any hardcore-bit (`LSB(k)`) weakness on cold prime-order curves [pcc:unverified]. All five panels ran end-to-end in `0.899 s` (`commit_dirty: false`) under a zero-dependency `#![forbid(unsafe_code)]` Rust harness (`0` clippy warnings) paired with `130` zero-dependency Core Lean 4 (`v4.34.1`, `0 sorry`, `[propext, Quot.sound]` only) constructive theorems [pcc:unverified]:

1. **Panel 1 — Live Rabin Factoring & BBS Reversal Positive Control A (`24` Blum moduli `24b..56b`):** A blind square-root oracle factors `24/24` (`100.0%`) Blum moduli (`384/384` trials verified) in mean `2.0495` queries with flat OLS scaling slope `+0.0023` (`95% CI [-0.0065, +0.0111] << 0.50`), and the `(p, q)` principal square-root trapdoor reverses `24/24` moduli across `240/240` (`100.0%`) backwards Blum–Blum–Shub squaring states identically [pcc:unverified].
2. **Panel 2 — Prime-Order `E(F_p)` Halving, `N`-Free Quartic Halving & `LSB(k)`-Oracle Reduction Positive Control B (`24` curves `12b..22b`):** Exact scalar halving verifies `[2]([(N+1)/2]Q) == Q` on `24,000/24,000` (`100.0%`) points, while `N`-free quartic algebraic halving (`phi_2(x) - x(Q) psi_2(x)^2 = 0 mod p` via Cantor–Zassenhaus) recovers the unique `F_p`-rational root `x([(N+1)/2]Q)` (`deg == 1`) on `2,400/2,400` (`100.0%`) points without knowing `N` — contrasting cleanly with `400/400` (`100.0%`) `deg == 4` splitting on `8` full-`2`-torsion control curves [pcc:unverified]. Feeding an exact `100%` `LSB(k)` oracle into the bit-by-bit halving reduction recovers `96/96` (`100.0%`) full keys (`[k_rec]G == Q`) in exact `ceil(log2 N)` halvings (`OLS = 0.0878 [0.0835, 0.0920] << 0.50`, `ec_ops OLS = 0.1806`), beating matched `W = 16` `O(1)`-RAM Pollard rho (`96/96` solved, `ec_ops OLS = 0.5615`) by `206.9x` in steps (`4,551.7` vs `22.0`) and `22.4x` in total EC ops (`15,381.8` vs `687.5`) at `22b` [pcc:unverified]. Amplifying a stateless `80%`-accurate `LSB(k)` oracle via `T = 75` randomized even shifts `Q_j + [2r]G` recovers `96/96` (`100.0%`) keys at `OLS = 0.0821 [0.0747, 0.0895] << 0.50` [pcc:unverified].
3. **Panel 3 — Cold Prime-Order `E(F_p)` Hardcore-Bit & Halving-Orbit Wall (`28` curves `12b..18b`, `28,000` targets):** All `28,000/28,000` cold targets exhibit `100.0%` exact `8`-step halving-orbit reversibility (`224,000/224,000` checks), `100.0%` unique quartic root rigidity (`28,000/28,000` `deg == 1` matching `x([(N+1)/2]Q)`), and `100.0%` cubic-cofactor Galois `A_3` quadratic-residue discriminants (`(Delta(c_Q)/p) == +1` on `28,000/28,000`) [pcc:unverified]. Yet all five cold `LSB(k)` predictors (`x mod 2`, `y mod 2`, Legendre `(x/p)`, `x([(N+1)/2]Q) mod 2`, and `Delta(c_Q) mod 2`) sit squarely at `50.0%` chance (`AUC ∈ [0.4965, 0.5015]`, `MI_bc ∈ [0.00020, 0.00063]` bits, `max |Z| <= 2.47`, `0/28` leaking curves), and plugging them into the exact Panel 2B halving reduction recovers `0/28` cold curves (`0/112` targets) [pcc:unverified].
4. **Panel 4 — Live Benchmarks & Panel 5 — Core Lean 4 Formalization:** On the same `28` cold curves (`12b..18b`), `cold_ec_pollard_rho_w16_neg` solves `112/112` (`100.0%`) targets in `704 B` `O(1)` RAM with generic square-root scaling (`steps OLS = 0.5455 [0.4376, 0.6535]`, `ec_ops OLS = 0.4365 [0.3406, 0.5325]`), confirming the cold hardcore-bit wall [pcc:unverified]. All key algebraic and reduction theorems — Rabin factoring soundness, odd-order halving bijection, constructive inductive `LSB(k)`-oracle recovery for all `m : Nat` and `k < 2^m`, randomized even-shift `LSB` preservation, quartic algebra, and the `secp256k1` `2^{256}` wall — are certified by `130` public constructive theorems in `lean/RabinBbsHalvingHardcoreLsbEcWall.lean` (`0 sorry`, `1.66 s` build, `[propext, Quot.sound]` only) [pcc:unverified].

![Wave 97D Four-Panel Summary](REPORT.svg)

## Panel 1: Live Rabin Factoring & BBS Trapdoor Reversal Positive Control A

Across `24` balanced Blum moduli `M = p * q` (`p ≡ q ≡ 3 mod 4`, `3` moduli at each of `24, 28, 32, 36, 40, 44, 48, 56` bits), each blind square-root oracle query splits `M` via `gcd(|x - r|, M)` with exact theoretical probability `1/2`, yielding `E[queries] = 2.0` independent of bit-length [pcc:unverified]. Because squaring is a permutation on `QR_M` for Blum integers, the principal square root `(y^{(p+1)/4} mod p, y^{(q+1)/4} mod q)` via CRT reverses `BBS` deterministically [pcc:unverified].

| Bit-length `log2(M)` | Moduli Factored | Rabin Trials Checked | Mean Rabin Queries | BBS Moduli Reversed | BBS Backwards Steps Exact |
|---:|---:|---:|---:|---:|---:|
| `24b` | `3/3` | `48/48` | `2.000` | `3/3` | `30/30` |
| `28b` | `3/3` | `48/48` | `2.000` | `3/3` | `30/30` |
| `32b` | `3/3` | `48/48` | `2.042` | `3/3` | `30/30` |
| `36b` | `3/3` | `48/48` | `1.833` | `3/3` | `30/30` |
| `40b` | `3/3` | `48/48` | `2.062` | `3/3` | `30/30` |
| `44b` | `3/3` | `48/48` | `2.354` | `3/3` | `30/30` |
| `48b` | `3/3` | `48/48` | `2.083` | `3/3` | `30/30` |
| `56b` | `3/3` | `48/48` | `2.021` | `3/3` | `30/30` |
| **Total / Global** | **`24/24` (`100.0%`)** | **`384/384` (`100.0%`)** | **`2.0495` (`OLS +0.0023`)** | **`24/24` (`100.0%`)** | **`240/240` (`100.0%`)** |

*Table 1: Live Panel 1 Rabin square-root factoring and BBS trapdoor reversal results across 24 Blum moduli (`24b..56b`) [pcc:unverified].*

## Panel 2: Prime-Order `E(F_p)` Point Halving, `N`-Free Quartic Halving & `LSB(k)`-Oracle Reduction

### Panel 2A — Exact Scalar Halving & `N`-Free Quartic Algebraic Halving

For `y^2 = x^3 + a x + b`, the duplication abscissa satisfies `x([2]P) = phi_2(x) / psi_2(x)^2`, giving the monic degree-`4` halving polynomial `f_Q(x) = x^4 - 4 x_Q x^3 - 2 a x^2 - (8 b + 4 a x_Q) x + (a^2 - 4 b x_Q)` using zero knowledge of `N` [pcc:unverified]. Because `y([2]P) = r(x) / y`, any `F_p`-rational root `x` of `f_Q` for `Q ∈ E(F_p)` forces `x^3 + a x + b = r(x)^2 / y_Q^2` to be a square in `F_p`, ruling out quadratic-twist preimages completely; odd order `#E(F_p) = N` therefore guarantees a unique `F_p`-rational root (`deg(gcd(f_Q, x^p - x)) == 1`) [pcc:unverified].

- **Prime-order scalar halving (`24` curves, `12b..22b`):** `24,000/24,000` (`100.0%`) verified `[2]([(N+1)/2]Q) == Q` [pcc:unverified].
- **Prime-order `N`-free quartic halving (`24` curves):** `2,400/2,400` (`100.0%`) verified `deg(gcd(f_Q, x^p - x)) == 1` with exact lift `H == [(N+1)/2]Q` [pcc:unverified].
- **Full-`2`-torsion contrast (`8` curves, `4 | #E(F_p)`):** `400/400` (`100.0%`) doubled points `Q = [2]P` split completely into `4` rational roots (`deg(gcd(f_Q, x^p - x)) == 4`) [pcc:unverified].

### Panel 2B — Exact & Noisy `80%` `LSB(k)`-Oracle Halving Reduction vs Matched `W = 16` Pollard Rho

Across `96` targets (`24` curves × `4` targets/curve, `12b..22b`), both the exact `100%` `LSB(k)` oracle and the stateless `80%`-accurate oracle (amplified by majority voting over `T = 75` randomized even shifts `Q_j + [2r]G`, which preserve `LSB(k_j)` unconditionally for all `j >= 1` because `k_j < N / 2`) recover `96/96` (`100.0%`) keys with verified `[k_rec]G == Q` [pcc:unverified].

| Bit-length `log2(N)` | Exact `LSB` Solved | Mean Exact Halvings | Mean Exact EC Ops | Noisy `80%` Solved | Mean Noisy Queries | Matched `W=16` Rho Solved | Mean Rho Steps | Mean Rho EC Ops |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `16/16` | `12.00` | `202.9` | `16/16` | `956.2` | `16/16` | `53.3` | `293.5` |
| `14b` | `16/16` | `14.00` | `262.4` | `16/16` | `1050.0` | `16/16` | `81.9` | `385.6` |
| `16b` | `16/16` | `16.00` | `367.3` | `16/16` | `1200.0` | `16/16` | `179.8` | `708.5` |
| `18b` | `16/16` | `18.00` | `436.6` | `16/16` | `1350.0` | `16/16` | `542.4` | `1936.6` |
| `20b` | `16/16` | `20.00` | `579.2` | `16/16` | `1500.0` | `16/16` | `1044.2` | `3537.0` |
| `22b` | `16/16` | `22.00` | `687.5` | `16/16` | `1650.0` | `16/16` | `4551.7` | `15381.8` |
| **Total / OLS** | **`96/96`** | **`OLS 0.0878`** | **`OLS 0.1806`** | **`96/96`** | **`OLS 0.0821`** | **`96/96`** | **`OLS 0.6371`** | **`OLS 0.5615`** |

*Table 2: Panel 2B exact and noisy-`80%` `LSB(k)`-oracle halving reductions vs matched `W = 16` Pollard rho (`22b` speedup: `206.9x` in steps, `22.4x` in full EC ops) [pcc:unverified].*

## Panel 3: Core Prime-Field Cold `E(F_p)` Hardcore-Bit & Halving-Orbit Wall

Across `28` disjoint cold prime-order curves (`12b..18b`, `1,000` targets/curve = `28,000` cold targets):

- **Halving-orbit bijection (Panel 3A):** `224,000/224,000` (`100.0%`) `8`-step orbit checks `[2^j]([(N+1)/2]^j Q) == Q` verified identically [pcc:unverified].
- **Quartic unique-root & Galois rigidity (Panel 3B):** `28,000/28,000` (`100.0%`) cold targets satisfy `deg(gcd(f_Q, x^p - x)) == 1`, `28,000/28,000` match `x([(N+1)/2]Q)` exactly, and `28,000/28,000` irreducible cubic cofactors `c_Q(x) = f_Q(x)/(x - x_H)` have quadratic-residue discriminants `(Delta(c_Q)/p) == +1` (Galois group `A_3 ≅ Z/3`) [pcc:unverified].
- **Zero `LSB(k)` hardcore-bit leakage (Panels 3A & 3B):**

| Cold `LSB(k)` Predictor | Targets | Global Accuracy | Global ROC AUC | Mean `MI_bc` (bits) | Max `|Z|` (28 curves) | Leaking Curves (`|Z| > 4`) |
|---|---:|---:|---:|---:|---:|---:|
| `x_parity` (`x(Q) mod 2`) | `28,000` | `0.501036` | `0.501057` | `0.000314` | `1.771` | `0/28` |
| `y_parity` (`y(Q) mod 2`) | `28,000` | `0.501500` | `0.501510` | `0.000633` | `2.467` | `0/28` |
| `x_legendre` (`(x(Q)/p) == +1`) | `28,000` | `0.499893` | `0.499914` | `0.000284` | `2.087` | `0/28` |
| `half_x_parity` (`x([(N+1)/2]Q) mod 2`) | `28,000` | `0.500107` | `0.500093` | `0.000204` | `1.581` | `0/28` |
| `quartic_disc_parity` (`Delta(c_Q) mod 2`) | `28,000` | `0.496464` | `0.496485` | `0.000326` | `2.340` | `0/28` |

*Table 3: Panel 3 cold prime-order `E(F_p)` `LSB(k)` predictor statistics across `28` curves (`28,000` targets) [pcc:unverified].*

- **Cold plug-in halving failure (Panel 3C):** Plugging any of the `4` coordinate predictors or `Delta(c_Q) mod 2` (single-shot or `15`-vote even-shift majority) into the exact Panel 2B halving reduction solves `0/28` cold curves (`0/112` targets) [pcc:unverified].

## Panel 4: End-to-End Live Benchmark Comparison

| Live Method | Regime | Checked Solves | Primary Scaling OLS (`95% CI`) | Secondary / Resource Metric |
|---|---|---:|---:|---|
| `rabin_sqrt_oracle_factoring_o1` | Blum `24b..56b` (Control A) | `24/24` (`384/384` trials) | `+0.0023 [-0.0065, +0.0111]` (`log2 q`) | Mean `2.0495` queries (`O(1)`) |
| `ec_lsb_oracle_halving_ologn2` | Prime `E(F_p)` `12b..22b` (Control B) | `96/96` exact, `96/96` noisy-`80%` | `0.0878 [0.0835, 0.0920]` (halvings) | `ec_ops OLS 0.1806`; `206.9x` vs rho at `22b` |
| `cold_ec_pollard_rho_w16_neg` | Cold `E(F_p)` `12b..18b` | `112/112` (`100.0%`) | `0.5455 [0.4376, 0.6535]` (steps) | `ec_ops OLS 0.4365 [0.3406, 0.5325]`; `704 B` RAM |
| `cold_ec_coord_lsb_halving_probe` | Cold `E(F_p)` `12b..18b` | `0/28` curves (`0/112`) | — (zero solves) | Single-shot + `15`-vote majority plug-in |
| `cold_ec_quartic_halving_disc_probe` | Cold `E(F_p)` `12b..18b` | `0/28` curves (`0/112`) | — (zero solves) | Single-shot + `15`-vote majority plug-in |

*Table 4: Consolidated Panel 4 live benchmark comparison (`wall_s = 0.899 s`, `commit_dirty: false`) [pcc:unverified].*

## Panel 5: Zero-Dependency Core Lean 4 Formalization (`130` Constructive Theorems)

`lean/RabinBbsHalvingHardcoreLsbEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `1.66 s` with zero external dependencies, `130` public constructive theorems, `0 sorry`, `0` warnings, and axioms strictly within `[propext, Quot.sound]` (`17` zero-axiom, `20` `[propext]`, `93` `[propext, Quot.sound]`, zero `Classical.choice`) [pcc:unverified]:

- **Rabin Factoring & Blum Invariants (`22` theorems):** Constructive Euclid's lemma (`isPrime_dvd_mul`), exact `rabin_factoring_soundness` (`Nat.gcd (x - r) (p * q) = p ∨ Nat.gcd (x - r) (p * q) = q`), `rabin_factoring_nontrivial`, symmetric case `rabin_factoring_symm`, and Blum modulus invariants (`M % 4 = 1`, `4 * ((p + 1) / 4) = p + 1`) [pcc:unverified].
- **Odd-Order Halving Bijection (`22` theorems):** `two_mul_inv2Odd_mod`, `doubleMod_halfMul`, `halfMul_doubleMod`, injectivity/surjectivity on `[0, N)`, and inductive `j`-step orbit reversibility `iterDouble_iterHalf` / `iterHalf_iterDouble` [pcc:unverified].
- **Constructive Inductive `LSB(k)`-Oracle Recovery (`24` theorems):** `recoverScalar_trueLsb_exact` proving `recoverScalar N m trueLsbOracle k = k` for all odd `N >= 3`, all `m : Nat`, and all `k < 2^m` with `k < N`; randomized even-shift `LSB` preservation (`even_shift_lsb_nat`, `even_shift_lsb_after_first_halving`); and majority-vote soundness (`majBit_recovers_true_bit`, `noisy_oracle_amp_recover`) [pcc:unverified].
- **Quartic Halving Algebra, Generic Wall & `secp256k1` (`62` theorems):** Exact `duplication_numerator_identity`, `quartic_root_splits_cubic_cofactor`, `vieta_four_roots_sum`, odd-order `2`-torsion triviality (`odd_order_no_nontrivial_2torsion`) vs even-order splitting (`even_order_has_nontrivial_2torsion`), generic birthday wall (`generic_sqrt_wall`, `advice_tradeoff_time_lb`), and exact `secp256k1` theorems (`secp256k1_lsb_oracle_recovery` in `256` steps vs `secp256k1_cold_generic_wall_127b` and `secp256k1_cold_st2_wall`) [pcc:unverified].

## Verdict & Decision Rule Evaluation

All preregistered decision rules (`R1`, `R2`, `R3`) pass cleanly without triggering any invalidation condition [pcc:unverified]. While exponent halving collapses unknown-order Blum moduli in `O(1)` queries and prime-order `E(F_p)` halving collapses full ECDLP to exact or noisy `LSB(k)` in `O(log^2 N)` operations, cold prime-order `E(F_p)` curves exhibit zero detectable `LSB(k)` leakage across affine coordinates, half-point orbits, and `N`-free quartic halving discriminants, leaving the generic `Omega(sqrt(N))` Pollard rho barrier completely intact [pcc:unverified].
