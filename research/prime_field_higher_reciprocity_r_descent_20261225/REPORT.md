# Wave 93D Report: Higher Power-Residue Characters, Eisenstein/Gauss Reciprocity, & Tate–Lichtenbaum `r`-Descent Character-Vanishing on Prime-Order `E(F_p)`

- **Study ID:** `PRIME-HIGHER-RECIPROCITY-R-DESCENT-CHARACTER-VANISHING-EC-20261225` (`EXP-PHPR-001`)
- **Verdict:** **`CLOSED_OBSTRUCTED`** — Scoped negative result on cold prime-order `E(F_p)` with calibrated $O(\log p)$ positive controls (`[pcc:unverified]`).
- **Benchrec Record:** `benchmarks/records/20261226T1244Z-prime-higher-reciprocity-r-descent.json` (`commit_dirty: false`, `wall_s = 0.411 s`, host `wrx90`) (`[pcc:unverified]`).
- **Code & Formalization:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`0` clippy warnings, `5/5` release tests in `0.00 s`) + zero-dependency Core Lean 4 (`leanprover/lean4:v4.34.1`, `186` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `3.108 s` build) (`[pcc:unverified]`).

![Wave 93D Summary Figure](REPORT.svg)

## 1. Executive Summary

Higher power-residue characters $\chi_r(x) = x^{(p-1)/r} \bmod p$ ($r \in \{2, 3, 4, 5, 7\}$) and Tate–Lichtenbaum $r$-descent homomorphisms $\delta_r(Q) = \chi_r(f_{r,T}(Q))$ leak exact $\log_2(r)$ bits of $k \bmod r$ in $O(\log p)$ time whenever a nontrivial homomorphism exists out of the target group — specifically on $\mathbb{F}_p^*$ with $420 \mid (p - 1)$ (`2,000/2,000` exact CRT `k mod 420`, `8.714` theoretical / `8.547` empirical bits, OLS slope `0.1085`) and on cofactor-divisible elliptic curves with $r \mid \#E(\mathbb{F}_p)$ (`3,600/3,600` exact $k \bmod r$ across $r \in \{2, 3, 5\}$, $\text{MI}_{\text{bc}} = 0.9975 / 1.5823 / 2.3116$ bits, OLS slopes `0.0808..0.0871`) (`[pcc:unverified]`).

On cold prime-order elliptic curves $E(\mathbb{F}_p)$ with $60 \mid (p - 1)$ and $\gcd(N, p - 1) = 1$, prime order forces both $E(\mathbb{F}_p)/rE(\mathbb{F}_p) = \{0\}$ and $\operatorname{Hom}(E(\mathbb{F}_p), \mathbb{F}_p^*) = \{1\}$ identically (`[pcc:unverified]`). Across `28` cold prime-order curves (`12b..18b`) and `28,000` targets, we measure **`0/140`** rational $r$-torsion pairs (`0/84` via independent division polynomials $\psi_2, \psi_3, \psi_5$), **`28,000/28,000` (`100.0%`)** exact $r$-divisibility ($Q = [r]([r^{-1} \bmod N]Q)$ across `140,000/140,000` checks), and **`0/28`** cold curves leaking $k \bmod r$ across `448` character-observable channels (`mean MI_bc = 0.001424` bits, `max |Z_test| = 3.387 < 4.0`), while matched `W = 16` cycle-free negation-map Pollard $\rho$ verifies `112/112` solves at $O(\sqrt{N})$ (`OLS = 0.5548`, `mean S = 2.425`, `720 B` state) (`[pcc:unverified]`). All algebraic obstructions and `secp256k1` (`2^256`) coprimality bounds are certified in `186` constructive zero-`sorry` Core Lean 4 theorems (`[pcc:unverified]`).

## 2. Panel-by-Panel Experimental Results

### Panel 1 — Higher Power-Residue Characters & Gauss/Eisenstein Reciprocity (Positive Control A)

Across `20` primes (`14b..22b`) satisfying $420 \mid (p - 1)$ and `2,000` random targets (`100` per prime), $\chi_2, \chi_3, \chi_4, \chi_5, \chi_7$ achieve `100.0%` exact $O(\log p)$ recovery (`OLS log_2(ops) vs b = 0.1085 << 0.50`) (`[pcc:unverified]`):

| Character / Law | Corpus / Pairs | Exact Recovery / Pass | Empirical `MI_bc` (bits) | Theoretical `log_2(r)` |
|---|---:|---:|---:|---:|
| $\chi_2$ (quadratic) | `20` primes, `2,000` targets | `2,000 / 2,000` (`100.0%`) | `0.9996` | `1.0000` |
| $\chi_3$ (cubic, $\mathbb{Z}[\omega]$) | `20` primes, `2,000` targets | `2,000 / 2,000` (`100.0%`) | `1.5832` | `1.5850` |
| $\chi_4$ (quartic, $\mathbb{Z}[i]$) | `20` primes, `2,000` targets | `2,000 / 2,000` (`100.0%`) | `1.9945` | `2.0000` |
| $\chi_5$ (quintic) | `20` primes, `2,000` targets | `2,000 / 2,000` (`100.0%`) | `2.3157` | `2.3219` |
| $\chi_7$ (septic) | `20` primes, `2,000` targets | `2,000 / 2,000` (`100.0%`) | `2.7937` | `2.8074` |
| **CRT `k mod 420`** | `20` primes, `2,000` targets | **`2,000 / 2,000` (`100.0%`)** | **`8.5473`** | **`8.7142`** |
| **Gauss Quartic Reciprocity ($\mathbb{Z}[i]$)** | `25` primary primes (`300` pairs) | **`300 / 300` (`100.0%`)** | — | exact law |
| **Eisenstein Cubic Reciprocity ($\mathbb{Z}[\omega]$)** | `25` primary primes (`300` pairs) | **`300 / 300` (`100.0%`)** | — | exact law |

*(All Panel 1 empirical counts, ratios, mutual-information values, and OLS slope `0.1085` carry `[pcc:unverified]`.)*

### Panel 2 — Live Tate–Lichtenbaum `2`-, `3`-, & `5`-Descent on Cofactor-Divisible `E(F_p)` (Positive Control B)

On cofactor-divisible curves (`12b..20b`) with $r \mid \#E(\mathbb{F}_p)$, $r^2 \nmid \#E(\mathbb{F}_p)$, and $p \equiv 1 \pmod r$, the exact Miller functions $x(Q) - x_0$ ($\operatorname{div} = 2(T) - 2(\mathcal{O})$), tangent line $L_T(Q) = y - y_T - \lambda_T(x - x_T)$ ($\operatorname{div} = 3(T) - 3(\mathcal{O})$), and $f_{5,T}(Q) = \ell_{T,T}(Q)^2 \ell_{2T,2T}(Q) / v_{2T}(Q)^2$ ($\operatorname{div} = 5(T) - 5(\mathcal{O})$) recover `100.0%` of $k \bmod r$ in $O(\log p)$ (`[pcc:unverified]`):

| Descent Order | Curves (`12..20b`) | Exact `k mod r` | Homomorphism Check | `MI_bc` (bits) | `log_2(r)` | OLS Slope |
|---|---:|---:|---:|---:|---:|---:|
| **2B: `2`-Descent** $\chi_2(x(Q)-x_0)$ | `12` | `1,200 / 1,200` (`100.0%`) | `1,200 / 1,200` (`100.0%`) | `0.9975` | `1.0000` | `0.0871` |
| **2A: `3`-Descent** $\chi_3(L_T(Q))$ | `12` | `1,200 / 1,200` (`100.0%`) | `1,200 / 1,200` (`100.0%`) | `1.5823` | `1.5850` | `0.0854` |
| **2B: `5`-Descent** $\chi_5(f_{5,T}(Q))$ | `12` | `1,200 / 1,200` (`100.0%`) | `1,200 / 1,200` (`100.0%`) | `2.3116` | `2.3219` | `0.0808` |

*(All Panel 2 empirical counts, mutual-information values, and OLS slopes carry `[pcc:unverified]`.)*

### Panel 3 — Cold Prime-Order `E(F_p)` Character-Vanishing & `r`-Divisibility Wall (`28` Curves, `28,000` Targets)

Every curve in the `28`-curve cold corpus (`12b..18b`, `4` per bit-length) satisfies $60 \mid (p - 1)$ (so $\chi_2, \chi_3, \chi_4, \chi_5$ are all non-trivial on $\mathbb{F}_p^*$), prime group order $N = \#E(\mathbb{F}_p) > 7$, and $\gcd(N, p - 1) = 1$ (`[pcc:unverified]`):

- **Panel 3A (`r`-Divisibility & Zero Rational `r`-Torsion):** `0/140` `(curve, r)` pairs ($r \in \{2, 3, 4, 5, 7\}$) exhibit any non-trivial $\mathbb{F}_p$-rational $r$-torsion point (`0/84` via explicit Cantor–Zassenhaus root checks on $\psi_2, \psi_3, \psi_5$), and `28,000/28,000` (`100.0%`) targets (`140,000/140,000` checks) satisfy $Q == [r]([r^{-1} \bmod N]Q)$, directly verifying $E(\mathbb{F}_p)/rE(\mathbb{F}_p) = \{0\}$ (`[pcc:unverified]`).
- **Panel 3B (Zero Character Leakage Across `448` Channels):** Evaluating $\chi_r(x(Q))$, $\chi_r(y(Q))$, $\chi_r(x(Q) - x(G))$, and $\chi_r(L_G(Q))$ for $r \in \{2, 3, 4, 5\}$ across `28,000` cold targets yields **`0/28`** leaking curves (`max |Z_test| = 3.387 < 4.0`, overall `mean MI_bc = 0.001424` bits, `max MI_bc = 0.019922` bits) (`[pcc:unverified]`):

| Character Order $r$ | Chance `1/r` | Cold Mean Held-Out Acc | Cold Mean `MI_bc` (bits) | Cold Max `MI_bc` (bits) | Max `|Z_test|` | Control `MI_bc` (bits) |
|---:|---:|---:|---:|---:|---:|---:|
| `r = 2` | `0.5000` | `0.5020` | `0.000433` | `0.005342` | `2.952` | `0.9996` / `0.9975` |
| `r = 3` | `0.3333` | `0.3386` | `0.001119` | `0.013580` | `3.387` | `1.5832` / `1.5823` |
| `r = 4` | `0.2500` | `0.2513` | `0.001414` | `0.011475` | `2.789` | `1.9945` |
| `r = 5` | `0.2000` | `0.2041` | `0.002731` | `0.019922` | `2.795` | `2.3157` / `2.3116` |

*(All Panel 3 counts, accuracies, mutual-information values, and Z-scores carry `[pcc:unverified]`.)*

### Panel 4 — End-to-End Live Benchmarks

| Benchmark Arm | Outcome | Complexity / OLS Slope | Leaked Bits / Cost |
|---|---|---:|---|
| `fp_star_crt_power_residue_mod420_o1` | **`20 / 20`** (`2,000/2,000`) | $O(\log p)$ (`OLS = 0.1085`) | `8.714` theoretical (`8.547` empirical) bits |
| `ec_3descent_5descent_tate_o1` | **`24 / 24`** (`2,400/2,400`) | $O(\log p)$ (`OLS = 0.0854 / 0.0808`) | `1.585 / 2.322` bits (`1.582 / 2.312` empirical) |
| `cold_ec_pollard_rho_w16_neg` | **`112 / 112`** verified `[pcc:unverified]` | $O(\sqrt{N})$ (`OLS = 0.5548`) | `mean S = 2.425`, `720 B` (`O(1)` RAM) |
| `cold_ec_higher_reciprocity_probe` | **`0 / 28`** leaked/solved | — | `mean MI_bc = 0.0014` bits (`max |Z| = 3.387`) |
| `cold_ec_r_descent_quotient_probe` | **`0 / 28`** leaked/solved | — | `0/140` torsion, `E/rE = {0}` on `28,000/28,000` |

*(All Panel 4 benchmark outcomes, slopes, and costs carry `[pcc:unverified]`.)*

### Panel 5 — Core Lean 4 Formalization (`lean/HigherReciprocityRDescentEcWall.lean`)

- **Tooling & Axioms:** Zero external dependencies (`leanprover/lean4:v4.34.1`), **`186` public constructive theorems**, `0 sorry`, `0` warnings, `3.108 s` build time, and exhaustive all-theorem `#print axioms` audit confirming **`[propext, Quot.sound]` only** (zero `Classical.choice`, zero `native_decide`) (`[pcc:unverified]`).
- **Certified Theorems:** Power-residue character multiplicativity & periodicity (`chi_mul`, `chi_residue_invariance`); CRT mod-`420` uniqueness (`crt_uniqueness_420`); exact norm multiplicativity in $\mathbb{Z}[i]$ (`gNorm_mul`) and $\mathbb{Z}[\omega]$ (`eNorm_mul`); constructive extended Euclidean algorithm (`egcd_bezout`) yielding `prime_order_r_quotient_trivial` ($E(\mathbb{F}_p)/rE(\mathbb{F}_p) = \{0\}$) and `prime_order_r_torsion_trivial` ($E[r](\mathbb{F}_p) = \{\mathcal{O}\}$); exact character-vanishing (`addHom_vanishes_of_coprime`, `mulHom_vanishes_of_coprime`, `mulHom_ec_to_fp_star_trivial`); exact Miller $5$-torsion divisor telescoping (`divMillerF5_exact_5T_minus_5O`); cofactor vs prime-order dichotomy (`cofactor_vs_prime_dichotomy_3`, `cofactor_vs_prime_dichotomy_5`); and exact `2^256` `secp256k1` certification (`secp256k1_p_mod_6_eq_1`, `secp256k1_gcd_n_pm1_eq_1`, `secp256k1_hom_fp_star_trivial`, `secp256k1_sqrt_lower_bound_127`) (`[pcc:unverified]`).

## 3. Reproducibility & Verification

- Clean-tree benchmark record: `benchmarks/records/20261226T1244Z-prime-higher-reciprocity-r-descent.json` (`commit_dirty: false`, `wall_s = 0.411 s`) (`[pcc:unverified]`).
- Pinned Otto certificate ledger: `research/prime_field_higher_reciprocity_r_descent_20261225/otto_lab/ledger.jsonl` (`check_wave93d.py`, `otto audit --reverify` exit `0`) (`[pcc:unverified]`).
- Pre-registration spec: `research/prime_field_higher_reciprocity_r_descent_20261225/EXP-PHPR-001.yaml` (`expspec validate` = `0` errors) (`[pcc:unverified]`).
