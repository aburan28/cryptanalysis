# Wave 97B Report — Prime-Field $E(\mathbb{F}_p)$ Cauchy–Padé Extended-Euclidean (`EEA`) Rational Function Interpolation Wall (`EXP-PPAD-001`)

**Study ID:** `PRIME-CAUCHY-PADE-RATIONAL-INTERPOLATION-EC-WALL-20261225`
**Experiment ID:** `EXP-PPAD-001`
**Verdict:** `CLOSED_OBSTRUCTION` (`falsifier_triggered = false`) [pcc:unverified]
**Benchrec ID:** `20261226T1343Z-prime-cauchy-pade-rational-interp` (`commit_dirty: false`, `wall_s = 0.593 s`) [pcc:unverified]
**Visuals:** [REPORT.svg](REPORT.svg) | [REPORT.pdf](REPORT.pdf)

---

## 1. Executive Summary

Low-degree rational functions $f(x) = P(x) / Q(x) \in \mathbb{F}_p(x)$ evade dense polynomial interpolation and Ben-Or–Tiwari sparse polynomial interpolation because their polynomial expansion modulo $x^p - x$ saturates maximal degree $\sim p - 2$, yet **Cauchy–Padé Extended-Euclidean (`EEA`) Rational Function Reconstruction** recovers them **exactly** in $O((\deg P + \deg Q)^2)$ field operations from only $\deg P + \deg Q + 2$ evaluation pairs [pcc:unverified]. Across five panels combining zero-dependency Rust (`#![forbid(unsafe_code)]`, `0.593 s` clean-tree `benchrec`) and a `190`-theorem zero-dependency Core Lean 4 (`v4.34.1`, `0 sorry`, `[propext, Quot.sound]`) formalization, we establish an exact structural wall [pcc:unverified]:

1. **Panel 1 (Random Rational Positive Control A):** Exact zero-dep Cauchy–Padé `EEA` recovers **`96/96` (`100.0%`)** random coprime degree-$(d, d)$ rational functions ($24$ primes $12..20\text{b}$, $d \in \{2, 4, 6, 8\}$) from $2d + 2$ points, predicting **`9,600/9,600` (`100.0%`)** disjoint held-out points with `fmul` OLS slope **`0.0000`** (`<< 0.50`) in $\log_2(p)$, while `8/8` small-prime dense polynomial expansion checks confirm maximal polynomial degree (`min ratio = 1.0000`, $\sim p - 2$) [pcc:unverified].
2. **Panel 2 (Black-Box Lattès $L_2$ & $L_3$ Positive Control B):** Given **only** black-box coordinate evaluations $(x(P_i), x([2]P_i))$ ($10$ pairs) and $(x(P_i), x([3]P_i))$ ($20$ pairs) across $24$ prime-order $E(\mathbb{F}_p)$ curves ($12..18\text{b}$), Cauchy–Padé `EEA` recovers **`24/24` (`100.0%`)** exact degree-$(4, 3)$ doubling maps $L_2(x) = \phi_2(x)/\psi_2(x)^2$ (`226.0` mean `fmuls`, `OLS = 0.0000`) and **`24/24` (`100.0%`)** exact degree-$(9, 8)$ tripling maps $L_3(x) = \phi_3(x)/\psi_3(x)^2$ (`960.9` mean `fmuls`, `OLS = 0.0001`), predicting **`4,800/4,800` (`100.0%`)** held-out curve points in $O(1)$ [pcc:unverified].
3. **Panel 3A (Exhaustive Minimal Rational-Degree Ceiling):** Over the full $x$-domain $M = (N - 1)/2$ across $16$ prime-order curves ($p \in [151, 509]$, `2,534/2,534` exact interpolation checks), full-trace `EEA` certifies that **`16/16` (`100.0%`)** curves saturate $\mathrm{sum}_{\min} = \min(\deg P + \deg Q) \ge M - 2$ (`max deficit = 2`, `mean sum/M = 0.9892` vs random-permutation null `0.9911`, `OLS = 1.0123`, $R^2 = 0.9999$) and **`16/16` (`100.0%`)** saturate $\mathrm{rdeg} \ge \lfloor M/2 \rfloor - 1$ (`OLS = 0.9987`, $R^2 = 0.9987$), whereas $L_2(x)$ on the exact same $M$ nodes stays constant at $\mathrm{sum}_{\min} = 7$ on **`16/16`** curves [pcc:unverified].
4. **Panel 3B (Cold $\mathrm{DLP}_G$ & $\mathrm{SQDH}$ Generalization Wall):** Across $28$ cold prime-order curves ($12..18\text{b}$) and `28,000` held-out targets, **`0/28` curves (`0/112` fits, $d \in \{4, 8, 16, 24\}$)** generalize on $\mathrm{DLP}_G$ (`13/112,000` exact hits $= 0.000116 \approx 1/p$, mean `AUC = 0.4998`, max pooled $|\mathrm{AUC}-0.5| = 0.00460$, max pooled $\mathrm{MI}_{\mathrm{bc}} = 0.000078$ bits) and **`0/28` curves (`0/84` fits, $d \in \{4, 8, 16\}$)** generalize on $\mathrm{SQDH}: x([k]G) \mapsto x([k^2]G)$ (`6/84,000` hits $= 0.000071 \approx 1/p$, mean `AUC = 0.5049`, max pooled $|\mathrm{AUC}-0.5| = 0.00621$, max pooled $\mathrm{MI}_{\mathrm{bc}} = 0.000413$ bits) [pcc:unverified].
5. **Panel 4 (E2E Head-to-Head Benchmarks):** Matched $W = 16$ negation-map Pollard rho verifies **`112/112` (`100.0%`)** cold solves (`mean S = 0.9689`, steps `OLS = 0.5370`, `max DP stored = 149`, $O(1)$ RAM), beating both cold Cauchy–Padé probes (`0/28` solved) and the full-domain `EEA` $\Theta(M^2)$ cost floor (`OLS = 2.0001`, **`20.07M x`** more `fmuls` than Pollard rho at $18\text{b}$) on **`28/28`** cold curves [pcc:unverified].
6. **Panel 5 (Lean 4 Formalization):** [CauchyPadeRationalInterpEcWall.lean](lean/CauchyPadeRationalInterpEcWall.lean) proves **`190`** public constructive theorems (`0 sorry`, `[propext, Quot.sound]` only, `1.334 s` build) covering Cauchy–Padé uniqueness, exact `EEA` Bézout/determinant/degree-drop completeness, Lattès degree separation, the rational counting wall, and concrete `secp256k1` certification ($\mathrm{rdeg} \ge 2^{253}-1$, full `EEA` $\ge 2^{508} = 2^{380} \cdot 2^{128}$ vs Pollard rho) [pcc:unverified].

---

## 2. Panel-by-Panel Results

### 2.1 Panel 1 — Live Cauchy–Padé `EEA` Random Rational Control (`24` Primes `12..20b`, `d in {2, 4, 6, 8}`)

| Metric | Measured Value | Target / Gate |
|---|---|---|
| Exact coprime $(P, Q)$ coefficient recovery | `96 / 96` (`100.0%`) [pcc:unverified] | `96 / 96` |
| Disjoint held-out exact evaluations | `9,600 / 9,600` (`100.0%`) [pcc:unverified] | `9,600 / 9,600` |
| Training Newton interpolant $\deg(H) > d$ | `96 / 96` (`100.0%`) [pcc:unverified] | `96 / 96` |
| Small-prime full dense polynomial expansion ($p \in [101, 137]$) | `8 / 8` maximal (`min ratio = 1.0000`) [pcc:unverified] | `8 / 8` |
| `fmul` OLS slope vs $\log_2(p)$ (by $d = 2, 4, 6, 8$) | `0.0000, 0.0000, 0.0000, 0.0000` (mean `0.0000`) [pcc:unverified] | `< 0.05 << 0.50` |
| Mean `fmuls` at $d = 8$ ($n = 18$ nodes) | `815.0` `fmuls` [pcc:unverified] | $O(d^2)$ constant in $p$ |

Every random degree-$(d, d)$ rational function expands to maximal degree $\sim p - 2$ as a dense polynomial over $\mathbb{F}_p$, yet Cauchy–Padé `EEA` recovers $(P, Q)$ bit-for-bit from $2d + 2$ points in constant $O(d^2)$ work independent of $p$ [pcc:unverified].

### 2.2 Panel 2 — Black-Box Lattès $L_2(x)$ & $L_3(x)$ Reconstruction (`24` Prime-Order Curves `12..18b`)

| Map | True Degree $(d_{\mathrm{num}}, d_{\mathrm{den}})$ | Black-Box Pairs | Exact Symbolic Recovery | Held-Out Accuracy | Mean `fmuls` | `fmul` OLS vs $\log_2(p)$ |
|---|---|---|---|---|---|---|
| $L_2(x) = x([2]P)$ | `(4, 3)` | `10` | `24 / 24` (`100.0%`) [pcc:unverified] | `2,400 / 2,400` (`100.0%`) [pcc:unverified] | `226.0` [pcc:unverified] | `0.0000` [pcc:unverified] |
| $L_3(x) = x([3]P)$ | `(9, 8)` | `20` | `24 / 24` (`100.0%`) [pcc:unverified] | `2,400 / 2,400` (`100.0%`) [pcc:unverified] | `960.9` [pcc:unverified] | `0.0001` [pcc:unverified] |

Without knowing curve parameters $(A, B)$, black-box Cauchy–Padé `EEA` recovers exact symbolic division-polynomial ratios $\phi_2/\psi_2^2$ and $\phi_3/\psi_3^2$ and predicts all `4,800 / 4,800` held-out points in $O(1)$ time [pcc:unverified].

### 2.3 Panel 3A — Exhaustive Minimal Rational Degree $\mathrm{rdeg}(\mathrm{DLP}_G)$ (`16` Curves, `p in [151, 509]`)

By the `EEA` Completeness Theorem (Section 4 of [CauchyPadeRationalInterpEcWall.lean](lean/CauchyPadeRationalInterpEcWall.lean)), **every** valid coprime rational representation $P(x)/Q(x)$ on all $M = (N - 1)/2$ nodes with $\deg P + \deg Q < M$ appears up to a nonzero scalar as an `EEA` convergent $(r_j, t_j)$ with $\gcd(r_j, t_j) = 1$ and $t_j(x_k) \neq 0$ on all $M$ nodes [pcc:unverified]. Running full-trace `EEA` across all `16` curves (`2,534/2,534` exact interpolation checks) yields exact global minima:

| $p$ | $N$ | $M$ | Valid Conv. | $\mathrm{DLP}_G$ $\mathrm{rdeg}_{\min}$ | $\mathrm{DLP}_G$ $\mathrm{sum}_{\min}$ | $\max \deg(q_j)$ | Null $\mathrm{sum}_{\min}$ | $L_2$ $\mathrm{sum}_{\min}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 151 | 131 | 65 | 43 | 32 | 63 | 2 | 64 | 7 |
| 163 | 157 | 78 | 51 | 41 | 77 | 1 | 77 | 7 |
| 173 | 179 | 89 | 56 | 45 | 87 | 2 | 88 | 7 |
| 193 | 173 | 86 | 53 | 43 | 85 | 1 | 85 | 7 |
| 223 | 229 | 114 | 64 | 57 | 113 | 1 | 112 | 7 |
| 257 | 263 | 131 | 79 | 66 | 130 | 1 | 130 | 7 |
| 271 | 269 | 134 | 77 | 67 | 132 | 2 | 133 | 7 |
| 281 | 311 | 155 | 82 | 77 | 154 | 2 | 154 | 7 |
| 347 | 317 | 158 | 102 | 79 | 157 | 1 | 157 | 7 |
| 379 | 353 | 176 | 121 | 88 | 174 | 2 | 175 | 7 |
| 401 | 419 | 209 | 117 | 105 | 208 | 1 | 208 | 7 |
| 419 | 421 | 210 | 127 | 106 | 208 | 2 | 208 | 7 |
| 433 | 443 | 221 | 135 | 111 | 220 | 1 | 220 | 7 |
| 443 | 449 | 224 | 142 | 116 | 223 | 1 | 222 | 7 |
| 487 | 491 | 245 | 144 | 122 | 243 | 2 | 244 | 7 |
| 491 | 479 | 239 | 143 | 120 | 237 | 2 | 237 | 7 |

*Table values `[pcc:unverified]`.* Summary: **`16/16`** curves satisfy $\mathrm{sum}_{\min} \ge M - 2$ (`mean sum/M = 0.9892` vs random-permutation null `0.9911`, `OLS = 1.0123`, $R^2 = 0.9999$), **`16/16`** satisfy $\mathrm{rdeg}_{\min} \ge \lfloor M/2 \rfloor - 1$ (`OLS = 0.9987`, $R^2 = 0.9987$), and **`16/16`** $L_2(x)$ controls collapse to exact $\mathrm{sum}_{\min} = 7$ [pcc:unverified]. Notice that on $p = 163$ and $p = 443$ the midpoint convergent develops a spurious pole on the domain, pushing valid $\mathrm{rdeg}_{\min}$ strictly *above* $\lfloor M/2 \rfloor$ (`41 > 39`, `116 > 112`) [pcc:unverified].

### 2.4 Panel 3B — Cold Generalization Wall on $\mathrm{DLP}_G$ & $\mathrm{SQDH}$ (`28` Curves `12..18b`, `28,000` Held-Out Targets)

| Target Map | Degrees Fitted | Total Fits | Generalized Curves | Exact Hits / Evals | Mean Exact Acc. | Mean LSB `AUC` | Max Pooled $|\mathrm{AUC}-0.5|$ | Max Pooled $\mathrm{MI}_{\mathrm{bc}}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Cold $\mathrm{DLP}_G: x([k]G) \mapsto k$ | `d in {4, 8, 16, 24}` | `112` | `0 / 28` [pcc:unverified] | `13 / 112,000` [pcc:unverified] | `0.000116` ($\approx 1/p$) [pcc:unverified] | `0.4998` [pcc:unverified] | `0.00460` [pcc:unverified] | `0.000078` bits [pcc:unverified] |
| Cold $\mathrm{SQDH}: x([k]G) \mapsto x([k^2]G)$ | `d in {4, 8, 16}` | `84` | `0 / 28` [pcc:unverified] | `6 / 84,000` [pcc:unverified] | `0.000071` ($\approx 1/p$) [pcc:unverified] | `0.5049` [pcc:unverified] | `0.00621` [pcc:unverified] | `0.000413` bits [pcc:unverified] |

Whereas scalar doubling $k \mapsto 2k$ ($L_2$) is a degree-$(4, 3)$ algebraic endomorphism recovered at `100.0%` from `10` pairs, scalar squaring $k \mapsto k^2$ ($\mathrm{SQDH}$) is non-algebraic on $E(\mathbb{F}_p)$ and collapses to pure random guessing (`0/84` fits, `AUC = 0.5049`, $\mathrm{MI}_{\mathrm{bc}} \le 0.000413$ bits), identically to $\mathrm{DLP}_G$ (`0/112` fits) [pcc:unverified].

### 2.5 Panel 4 — Live End-to-End Benchmarks (`28` Cold Curves `12..18b` + Positive Controls)

| Arm | Matches / Solved | Scaling OLS Slope | Key Cost / Ratio | Memory |
|---|---:|---:|---|---|
| `cauchy_pade_random_rational_o1` | `96 / 96` (`9,600 / 9,600`) [pcc:unverified] | `0.0000` [pcc:unverified] | `815` `fmuls` @ $d=8$ [pcc:unverified] | $O(d)$ |
| `cauchy_pade_lattes_l2_l3_o1` | `48 / 48` (`4,800 / 4,800`) [pcc:unverified] | `0.0000 / 0.0001` [pcc:unverified] | `226 / 961` `fmuls` ($L_2 / L_3$) [pcc:unverified] | $O(1)$ |
| `cold_ec_pollard_rho_w16_neg` | `112 / 112` (`28 / 28` curves) [pcc:unverified] | `0.5370` [pcc:unverified] | `mean S = 0.9689`, wins `28 / 28` [pcc:unverified] | $O(1)$ (`max DP = 149`) [pcc:unverified] |
| `cold_ec_cauchy_pade_dlp_probe` ($d=24$) | `0 / 28` curves (`0 / 112` targets) [pcc:unverified] | — (unsolved) | `6,376` wasted `fmuls` / curve [pcc:unverified] | $O(d)$ |
| `cold_ec_cauchy_pade_sqdh_probe` ($d=16$) | `0 / 28` curves (`0 / 112` targets) [pcc:unverified] | — (unsolved) | `2,976` wasted `fmuls` / curve [pcc:unverified] | $O(d)$ |
| Full-domain `EEA` $\Theta(M^2)$ floor | — | `2.0001` [pcc:unverified] | `20.07M x` slower than rho @ $18\text{b}$ [pcc:unverified] | $\Theta(N)$ |

---

## 3. Formal Lean 4 Certification (Panel 5)

The standalone zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`) module [CauchyPadeRationalInterpEcWall.lean](lean/CauchyPadeRationalInterpEcWall.lean) compiles in **`1.334 s`** with **`190`** public constructive theorems, **`0 sorry`**, zero warnings, and standard axioms **`[propext, Quot.sound]`** only [pcc:unverified]:

- **Cauchy–Padé Uniqueness (`cauchy_pade_uniqueness`, `cauchy_pade_ratio_uniqueness`, `lattes_l2_unique_from_10_points`, `lattes_l3_unique_from_20_points`):** Constructive synthetic-division root-count bound over any field `FieldK` proving that if $P_1 Q_2 - P_2 Q_1$ vanishes on $> \max(\deg P_1 + \deg Q_2, \deg P_2 + \deg Q_1)$ distinct points, then $P_1 Q_2 = P_2 Q_1$ identically [pcc:unverified].
- **Exact `EEA` Bézout, Unimodular Determinant, Degree-Drop & Completeness (`eea_full_bezout`, `eea_full_det`, `eea_full_cross_rem`, `eea_coprime_st`, `eea_completeness_congruence`, `eea_completeness_unit_factor`, `eea_deg_step_inv`, `eea_completeness_deg_bounds`):** Proves $s_i A + t_i B = r_i$, $s_{i-1} t_i - s_i t_{i-1} = (-1)^i$, $\deg(r_{i-1}) + \deg(t_i) = \deg(A)$, and that any valid coprime rational $(P, Q)$ with $\deg P + \deg Q < M$ must appear up to a unit factor as an exact `EEA` convergent [pcc:unverified].
- **Counting Wall & Concrete `secp256k1` Bounds (`rational_counting_wall`, `eea_quadratic_exceeds_N`, `half_gcd_exceeds_pollard_rho`, `secp256k1_eea_exceeds_rho_by_380_bits`, `secp256k1_half_gcd_exceeds_rho_by_126_bits`, `prime_cauchy_pade_rational_interp_ec_wall_master`):** Certifies that on `secp256k1`, $M \ge 2^{254}$, $\mathrm{rdeg}(\mathrm{DLP}_G) \ge 2^{253} - 1$, quadratic `EEA` requires $\ge 2^{508}$ ops (`>= 380` bits above $2^{128}$ Pollard rho), and even sub-quadratic Half-GCD ($\ge M$) exceeds Pollard rho by `>= 126` bits [pcc:unverified].

---

## 4. Reproducibility & Verification Checklist

- **Rust crate:** [Cargo.toml](native/Cargo.toml) (`#![forbid(unsafe_code)]`, zero external crates, `cargo clippy --all-targets -- -D warnings` = `0` warnings, `cargo test --release` `6/6` pass in `0.00 s`) [pcc:unverified].
- **Raw data:** [results.json](../../benchmarks/20261225-prime-cauchy-pade-rational-interp/results.json) (`26,490 B`, SHA-256 `b115db22f9d8ea39c558f1de9f43c0a926143b2707fa8e9539a9dc06ee074991`) [pcc:unverified].
- **Benchrec:** [20261226T1343Z-prime-cauchy-pade-rational-interp.json](../../benchmarks/records/20261226T1343Z-prime-cauchy-pade-rational-interp.json) (`commit_dirty: false`, `wall_s = 0.593 s`) [pcc:unverified].
- **Otto certificate:** [check_wave97b.py](otto_lab/check_wave97b.py) and [ledger.jsonl](otto_lab/ledger.jsonl) (`otto verify` + `otto audit --reverify` exit `0`, `otto lint-prose REPORT.md` exit `0`) [pcc:unverified].
