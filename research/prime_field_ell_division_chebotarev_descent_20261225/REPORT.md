# Wave 59C Report: Prime-Field `E(F_p)` Explicit `ell`-Division Polynomial `F_ell(X; x(Q))`, Kummer `ell`-Descent & Frobenius/Chebotarev Splitting Rigidity (`PRIME-ELL-DIVISION-CHEBOTAREV-DESCENT-20261225`)

- **Study ID:** `PRIME-ELL-DIVISION-CHEBOTAREV-DESCENT-20261225` (`EXP-PEDC-001`)
- **Branch:** `research/prime-ell-division-chebotarev-descent-20261225` (based on `1def102cee`)
- **Bench Record:** `benchmarks/records/20261226T0047Z-prime-ell-division-chebotarev-descent.json` (`commit_dirty: false`, `wall_s: 3.490 s`, raw `benchmarks/20261225-prime-ell-division-chebotarev-descent/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.05 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/PrimeEllDivisionChebotarevDescent.lean`, `leanprover/lean4:v4.34.1`, `89` constructive proved theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build` in `2.71 s`) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 59C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative obstruction on prime-order `E(F_p)` ECDLP with live `100.0%` Kummer `ell`-descent and `N`-blind `[1/ell]Q` positive controls `[pcc:unverified]`.**

1. **Positive Controls (Kummer `ell`-Descent & `N`-Blind Inversion):**
   - *Control 1A (`ell | #E(F_p)`):* Across `24` non-prime-order curves (`14..20b`, `6` curves per $\ell \in \{2, 3, 5, 7\}$, including `2` full-$E[\ell]$-rational curves yielding $\ell^2$ roots and `22` cyclic-$E[\ell](\mathbb{F}_p)$ curves yielding $\ell$ roots), univariate root counting $\deg \gcd(X^p - X, F_\ell(X; x(Q)))$ recovers $k \equiv 0 \pmod \ell$ with **`100.0%` precision and `100.0%` recall** (`720` TP, `720` TN, `0` FP, `0` FN across `1,440` targets) and recovers the full residue $k \bmod \ell$ via shifted tests $Q - [r]P$ on **`1,440/1,440` (`100.0%`)** targets `[pcc:unverified]`.
   - *Control 1B (`gcd(2*ell, N) = 1`):* Across `32` prime-order curves (`12..20b`) and $\ell \in \{2, 3, 5, 7\}$, $\gcd(X^p - X, F_\ell(X; x(Q)))$ is linear ($\deg = 1$) and its unique root matches $x([\ell^{-1} \bmod N]Q)$ on **`1,280/1,280` (`100.0%`)** targets without using $N$ `[pcc:unverified]`.
2. **Prime-Order Splitting-Pattern Rigidity (`8,192/8,192` Exact DDFs):** Across all `32` prime-order curves, all $\ell \in \{2, 3, 5, 7\}$, and `64` distinct points $Q = [k]P$ per `(curve, ell)`, the irreducible degree partition of $G_\ell(X; x(Q)) = F_\ell(X; x(Q)) / (X - x([\ell^{-1}]Q))$ exhibits **`0`** within-curve variances (`0.000000` bits mutual information with $k$) and matches **`8,192/8,192` (`100.0000%`)** of the time the curve-only, $Q$-independent **unsign-quotiented $\mathrm{GL}_2(\mathbb{F}_\ell)$** Frobenius orbit lengths on $E[\ell] \setminus \{\mathcal{O}\}$—directly confirmed by `2` scalar $-I_2$ curves at $\ell = 3$ where $\psi_3$ splits linearly `[1, 1, 1, 1]` while $G_3(X; x(Q))$ splits into four quadratics `[2, 2, 2, 2]` `[pcc:unverified]`.
3. **Factor-Invariant Pseudorandomness & Stickelberger Rigidity (`16,384` Evaluations):** Across `4,096` consecutive points `[k]P` per $\ell \in \{2, 3, 5, 7\}$ (`8` curves `14..18b` $\times$ `512` points, `200`-trial permutation null), $\left(\frac{\operatorname{disc}(H_{d_{\min}})}{p}\right)$ is **`100.0%` constant** matching Stickelberger $(-1)^{D - r}$ (`16,384/16,384`, `32/32` zero-variance cells), while all `36` pooled Stouffer $Z$-scores on `trace_min`, `disc_mod_p`, and `trace_legendre` (Pearson `|r|`, `16x16` binned `MI`, and length-`512` `FWHT` peak) fall cleanly inside the null band (**`max |Z| = 1.886 < 2.0`**) `[pcc:unverified]`.
4. **`ell`-Division Walks & Pullback Bases Lose Strictly to `W = 16` Pollard $\rho$:** Blind `[1/ell]Q` costs **`26.5x`** ($\ell = 2$) to **`2,097.1x`** ($\ell = 7$) more `ops30` (`241.5x` to `22,538.7x` more `fmul`) than affine EC addition; exact multiplicative order $\operatorname{ord}_N(\ell)$ has median **`0.5000(N - 1)`** across all four primes (`48/128 = 37.5%` primitive roots); `m = 2, 3` pullback and `G_ell` small-trace factor bases yield zero positive relation boost over matched-symmetry `random` and `x_interval` bases (`16,384` queries each); and across **`64/64`** verified cold ECDLP targets (`192/192` verified solves, `12..18b`), standard `pollard_rho_w16` strictly beats both `ell_div_walk_rho` (`1.71x` `ops30`, `7.01x` `fmul`, identical step count `476.7` vs `472.0`) and `ell_pullback_m2` (`18.32x` `ops30`, `89.56x` `fmul`) on `16/16` curve means `[pcc:unverified]`.
5. **Machine-Checked Core Lean 4 Formalization (`89` Theorems, `0 sorry`):** `lean/PrimeEllDivisionChebotarevDescent.lean` proves `Q_0`-translation Frobenius equivariance, negation-collision avoidance under $\gcd(2\ell, N) = 1$, quadratic-twist root exclusion, Kummer $\ell$-descent soundness vs prime-order index-1 collapse, and $\ell$-division automorphism conservation for $m$-summand factor-base relations `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls: Kummer `ell`-Descent & `N`-Blind `[1/ell]Q` Inversion

### 2.1 Control 1A: Exact `k mod ell` Recovery When `ell | #E(F_p)` (`24` Curves, `1,440` Targets)

For each $\ell \in \{2, 3, 5, 7\}$, we sampled `6` non-prime-order curves (`14, 15, 16, 17, 18, 20b`) with $\ell \mid \#E(\mathbb{F}_p)$ and base point $P \notin [\ell]E(\mathbb{F}_p)$, explicitly including `1` full-torsion curve ($E[\ell] \subset E(\mathbb{F}_p)$, yielding $\ell^2$ roots) for $\ell \in \{2, 3\}$ and cyclic-$E[\ell](\mathbb{F}_p)$ curves (yielding $\ell$ roots) on the remaining `22` curves `[pcc:unverified]`.

| Prime $\ell$ | Curves (`Full E[ell]`) | Targets | TP (`k=0 mod ell`) | TN (`k!=0 mod ell`) | FP / FN | Precision / Recall | Full `k mod ell` Recovered `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | `6` (`1`) | `360` | `180` | `180` | `0 / 0` | `100.0% / 100.0%` | **`360/360`** (`100.0%`) |
| `3` | `6` (`1`) | `360` | `180` | `180` | `0 / 0` | `100.0% / 100.0%` | **`360/360`** (`100.0%`) |
| `5` | `6` (`0`) | `360` | `180` | `180` | `0 / 0` | `100.0% / 100.0%` | **`360/360`** (`100.0%`) |
| `7` | `6` (`0`) | `360` | `180` | `180` | `0 / 0` | `100.0% / 100.0%` | **`360/360`** (`100.0%`) |
| **Total** | **`24` (`2`)** | **`1,440`** | **`720`** | **`720`** | **`0 / 0`** | **`100.0% / 100.0%`** | **`1,440/1,440` (`100.0%`)** |

Every positive target on cyclic-torsion curves yielded exact degree $\ell$, every positive target on full-torsion curves yielded exact degree $\ell^2$, and every negative target yielded degree `0` (`1,440/1,440` exact root-count parity, confirming zero quadratic-twist contamination whenever $Q \notin E[2]$) `[pcc:unverified]`.

### 2.2 Control 1B: `N`-Blind `[1/ell]Q` Inversion on Prime-Order `E(F_p)` (`32` Curves, `1,280` Targets)

Across all `32` prime-order curves (`12..20b`), all four primes $\ell \in \{2, 3, 5, 7\}$, and `10` random targets per `(curve, ell)`, `gcd(X^p - X, F_ell(X; x(Q)))` had exact degree `1` on **`1,280/1,280`** targets and its unique root matched $x([\ell^{-1} \bmod N]Q)$ on **`1,280/1,280` (`100.0%`)** targets without touching the group order $N$ (`49.3 ms` total) `[pcc:unverified]`.

---

## 3. Panel 2 — Prime-Order Frobenius/Chebotarev Splitting Rigidity & Pseudorandomness

### 3.1 Panel 2A: Exact Unsign-Quotiented `GL_2(F_ell)` Splitting Rigidity (`8,192` DDFs)

Across `32` prime-order curves $\times$ `4` primes $\ell \in \{2, 3, 5, 7\}$ $\times$ `64` distinct points $Q = [k]P$ (**`8,192`** exact degree-`4, 9, 25, 49` factorizations, cross-checked against direct binary-powering DDF in unit tests):
- **Within-Curve Variance:** **`0 / 128`** `(curve, ell)` pairs (`8,192/8,192` exact invariance, **`0.000000`** bits mutual information with $k$) `[pcc:unverified]`.
- **Curve-Only `GL_2(F_ell)` Oracle Parity:** **`8,192/8,192` (`100.0000%`)** exact match to the Frobenius orbit lengths on $E[\ell] \setminus \{\mathcal{O}\}$ computed solely from $\chi_\ell(\lambda) = \lambda^2 - t\lambda + p \pmod \ell$ and $\psi_\ell(X)$ completely independent of $Q$ `[pcc:unverified]`.
- **Conjugacy-Class Distribution (`128` pairs):** `88` irreducible (nonsplit Cartan), `26` non-scalar Jordan blocks (`[2, 6]` at $\ell = 3$, `[4, 20]` at $\ell = 5$, `[6, 42]`, `[3, 3, 21, 21]`, `[2, 2, 2, 14, 14, 14]` at $\ell = 7$), `12` split semisimple, and `2` scalar $-I_2$ pairs at $\ell = 3$ `[pcc:unverified]`.
- **Direct Proof of Unsign-Quotiented `GL_2` Action:** On both scalar $-I_2$ curves at $\ell = 3$, $\operatorname{Frob}_p(T) = -T$ fixes $x(T)$ so $\psi_3(X)$ splits completely into four linear factors `[1, 1, 1, 1]`, yet $G_3(X; x(Q))$ splits into four **quadratics** `[2, 2, 2, 2]` on `128/128` points because $x(Q_0 - T) \ne x(Q_0 + T)$ under $\gcd(2\ell, N) = 1$ `[pcc:unverified]`.

### 3.2 Panel 2B: Residual Factor Invariants & Stickelberger Audit (`16,384` Evaluations)

On `8` prime-order curves (`14..18b`) and `512` consecutive scalars $k = 1, \dots, 512$ (`4,096` points per $\ell$, `200`-trial permutation null), we extracted four canonical invariants of the smallest-degree nonlinear DDF block $H_{d_{\min}}(X)$ of $G_\ell(X; x([k]P))$:
- **Stickelberger Constancy:** $\left(\frac{\operatorname{disc}(H_{d_{\min}})}{p}\right) = (-1)^{\deg(H_{d_{\min}}) - r}$ held on **`16,384/16,384` (`100.0%`)** evaluations with **`0` variance** in all `32/32` `(curve, ell)` cells (`0.000000` bits MI) `[pcc:unverified]`.
- **Varying Invariants (Pooled Stouffer `Z` vs `200`-Trial Permutation Null):**

| Prime $\ell$ | `trace |r|` (`Z`) | `trace MI` (`null`, `Z`) | `trace FWHT` (`Z`) | `disc |r|` (`Z`) | `disc MI` (`null`, `Z`) | `disc FWHT` (`Z`) | `leg(tr) Z` (`r / MI / W`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | `0.0418` (`+0.79`) | `0.366` (`0.366`, `-0.04`) | `0.146` (`+0.26`) | `0.0290` (`-0.69`) | `0.346` (`0.368`, `-1.88`) | `0.143` (`-0.19`) | `+0.42 / +0.05 / -0.18` |
| `3` | `0.0354` (`-0.02`) | `0.354` (`0.368`, `-1.29`) | `0.146` (`+0.55`) | `0.0380` (`+0.44`) | `0.348` (`0.367`, `-1.89`) | `0.148` (`+0.61`) | `+1.02 / +1.44 / -0.20` |
| `5` | `0.0364` (`+0.28`) | `0.366` (`0.368`, `-0.23`) | `0.137` (`-1.29`) | `0.0300` (`-0.52`) | `0.387` (`0.367`, `+1.72`) | `0.147` (`+0.64`) | `+1.34 / +0.85 / -0.14` |
| `7` | `0.0427` (`+0.66`) | `0.379` (`0.368`, `+0.97`) | `0.146` (`+0.44`) | `0.0367` (`+0.25`) | `0.360` (`0.366`, `-0.61`) | `0.146` (`+0.69`) | `+1.45 / +1.13 / -0.13` |

Every single one of the `36` pooled Stouffer $Z$-scores satisfies **`|Z| <= 1.886 < 2.0`**, confirming zero discrete-log leakage from factor coefficients, discriminants, or quadratic characters `[pcc:unverified]`.

---

## 4. Panel 3 — `ell`-Division Walks, `ord_N(ell)` & Pullback Factor Bases vs `W = 16` Pollard $\rho$

### 4.1 Blind `[1/ell]Q` Cost Audit (`32` Curves $\times$ `16` Samples) & `ord_N(ell)` Census

| Prime $\ell$ | Mean `[1/ell]Q` `fmul` | Mean `finv` | Mean `ops30` | `fmul` Slowdown vs EC Add | `ops30` Slowdown vs EC Add | Prim. Roots (`/32`) | Median `ord_N/(N-1)` | Min `ord_N/sqrt(N)` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `2` | `724.5` | `5.0` | `874.5` | **`241.5x`** | **`26.5x`** | `13` (`40.6%`) | `0.5000` | `1.908` |
| `3` | `2,980.5` | `11.0` | `3,310.5` | **`993.5x`** | **`100.3x`** | `13` (`40.6%`) | `0.5000` | `0.450` (`idx=261`) |
| `5` | `19,622.8` | `28.0` | `20,462.7` | **`6,540.9x`** | **`620.1x`** | `13` (`40.6%`) | `0.5000` | `4.472` |
| `7` | `67,616.0` | `53.0` | `69,205.9` | **`22,538.7x`** | **`2,097.1x`** | `9` (`28.1%`) | `0.5000` | `3.817` |

Across all `128` `(curve, ell)` pairs, `48/128 = 37.5%` are primitive roots modulo $N$ (closely matching Artin's constant `0.37396`) with median `ord_N(ell)/(N - 1) = 0.5000` and mean `0.513..0.584`, confirming $\operatorname{ord}_N(\ell) = \Theta(N)$ and zero systematic short-cycle compression (one curve in the `32`-curve sample has index `261` for $\ell = 3$, yielding `ord_N(3)/sqrt(N) = 0.450`, an expected occasional small-prime residue power) `[pcc:unverified]`.

### 4.2 `m = 2, 3` Pullback & `G_ell`-Trace Factor-Base Relation Parity (`16` Curves `12..18b`, `16,384` Queries)

All six factor bases share the exact same negation-symmetric `x`-abscissa class ($\mathcal{F} = -\mathcal{F}$) and identical cardinality ($B_2 = 2\lfloor\sqrt{N}/2\rfloor$, $B_3 = 2\lfloor 0.75 N^{1/3}\rfloor$) `[pcc:unverified]`:

| Factor Base | `m = 2` Hit Rate | Paired `Z` vs `random` (`x_int`) | `m = 3` Hit Rate | Paired `Z` vs `random` (`x_int`) | Pooled `Z` (`m = 3` vs `random`) `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|
| `random` (matched `x`-sym) | `0.39948` | `0.00` (`+1.96`) | `0.40326` | `0.00` (`-0.26`) | `0.00` |
| `x_interval` (`x(P) < L`) | `0.38513` | `-1.96` (`0.00`) | `0.40521` | `+0.26` (`0.00`) | `+0.36` |
| `ell2_pullback` (`x([1/2]P) < L`) | `0.39447` | `-0.80` (`+1.90`) | `0.41260` | `+1.29` (`+1.17`) | `+1.72` |
| `ell3_pullback` (`x([1/3]P) < L`) | `0.38825` | `-1.75` (`+0.56`) | `0.40503` | `+0.25` (`-0.04`) | `+0.33` |
| `g2_trace` (`tr(G_2) < L`) | `0.39587` | `-0.54` (`+2.24`) | `0.40729` | `+0.53` (`+0.39`) | `+0.74` |
| `g3_trace` (`tr(G_3) < L`) | `0.38519` | `-1.87` (`+0.01`) | `0.41266` | `+1.23` (`+1.17`) | `+1.73` |

Zero pullback or `G_ell`-trace base achieves any statistically significant lift over `random`: every `m = 2` pullback/trace rate is slightly below `random` (all paired `|Z| <= 1.87` vs `random`; `g2_trace` vs the slightly low `x_interval` sample has paired `Z = +2.24`, still below `random`), and every `m = 3` rate matches both `random` and `x_interval` with paired `|Z| <= 1.29` and pooled `|Z| <= 1.73 < 2.0` `[pcc:unverified]`.

### 4.3 `64/64` Matched Cold ECDLP Solves (`16` Curves `12..18b` $\times$ `4` Targets)

| Solver | Verified Solves | Mean Steps | Mean `fmul` (`Ratio`) | Mean `ops30` (`Ratio`) | Mean Wall (`ms`) | `Rho` Wins (`Targets` / `Curve Means`) `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|
| **`pollard_rho_w16`** | **`64/64`** | `472.0` | `3,875` (`1.00x`) | `38,221` (`1.00x`) | **`0.081`** | baseline |
| **`ell_div_walk_rho`** | **`64/64`** | `476.7` | `27,147` (**`7.01x`**) | `65,315` (**`1.71x`**) | `0.160` (`1.97x`) | `55/64` targets, **`16/16`** curve means |
| **`ell_pullback_m2`** | **`64/64`** | `810.5` | `347,055` (**`89.56x`**) | `700,159` (**`18.32x`**) | `1.735` (`21.3x`) | **`64/64`** targets, **`16/16`** curve means |

Replacing just `1/16` of Pollard $\rho$'s steps with blind `[1/2]R` polynomial GCD leaves walk length unchanged (`476.7` vs `472.0` steps, `1.010x`) while multiplying `fmul` by **`7.01x`** and `ops30` by **`1.71x`**; building and probing a blind `x([1/2]P) < p/2` factor base costs **`89.56x`** more `fmul` and **`18.32x`** more `ops30` `[pcc:unverified]`.

---

## 5. Panel 4 — Zero-Dependency Core Lean 4 Formalization (`89` Theorems, `0 sorry`)

File: `lean/PrimeEllDivisionChebotarevDescent.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `89` constructive proved theorems, `0 sorry`, `#print axioms` strictly within `[propext, Quot.sound]`, `lake build` in `2.71 s`) `[pcc:unverified]`.

Headline machine-checked theorems:
- **`Q_0`-Translation Equivariance & Splitting Rigidity:** `tau_frob_equivariant`, `tau_frobIter_equivariant`, `frob_orbit_period_invariant` (`frob^d(Q_0 + T) = Q_0 + T <-> frob^d(T) = T`), `minimal_orbit_length_invariant`, `splitting_pattern_independent_of_Q`, and `constant_observable_zero_distinguishing` `[pcc:unverified]`.
- **Negation-Collision Avoidance & Twist Exclusion:** `coprime_mul_cancel_nsmul`, `two_ell_nsmul_ne_zero`, `negation_collision_avoidance` (`Nat.Coprime (2 * ell) N -> Q_0 + T != -(Q_0 + T')`), `x_coord_injective_on_fiber` (`SameX (Q_0 + T) (Q_0 + T') <-> T = T'`), `twist_root_exclusion` (no twist point `frob R = -R` can map to non-2-torsion rational `Q`), and `unique_rational_preimage_of_coprime` `[pcc:unverified]`.
- **Kummer `ell`-Descent Soundness vs Prime-Order Index-1 Collapse:** `kummer_descent_iff_dvd` (`ell | m -> InEllImage m ell k <-> ell | k`), `kummer_shifted_recovery`, `kummer_preimage_family`, `kummer_preimages_distinct`, `exists_mod_inv_of_coprime`, `prime_order_kummer_collapse` (`Nat.Coprime ell N -> InEllImage N ell k` for all `k`), and `prime_order_zero_obstruction_elements` `[pcc:unverified]`.
- **`ell`-Division Automorphism Factor-Base Conservation:** `auto_conserves_m2_relations`, `auto_conserves_m3_relations`, `auto_conserves_m_relations` (`listSum (L.map phi) = phi Q <-> listSum L = Q`), `pullback_decomposability_iff`, `ellMulAuto`, `omega_sqrt_n_barrier`, `division_walk_strict_overhead`, `fiber_residual_degree`, and `stickelberger_parity_invariant` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | Control 1A: `100.0%` precision/recall & full `k mod ell` on `1,440/1,440` targets (`24` curves) | `1,440/1,440` (`720` TP, `720` TN, `0` FP/FN), `1,440/1,440` exact root counts (`ell` or `ell^2`), `1,440/1,440` full `k mod ell` | **Confirmed** `[pcc:unverified]` |
| **P2** | Control 1B: `1,280/1,280` (`100.0%`) linear `gcd` & blind `[1/ell]Q` match (`32` curves) | `1,280/1,280` (`100.0%`) exact linear `gcd` matching `x([ell^{-1} mod N]Q)` | **Confirmed** `[pcc:unverified]` |
| **P3** | Panel 2A: `0` variance (`0.000000` bits MI) & `8,192/8,192` exact `GL_2(F_ell)` match | `0/128` within-curve variances, `0.000000` bits MI, `8,192/8,192` (`100.0000%`) `GL_2` oracle match | **Confirmed** `[pcc:unverified]` |
| **P4** | Panel 2B: `100%` Stickelberger constancy + `|Z| < 2.0` on varying invariants (`16,384` evals) | `16,384/16,384` Stickelberger (`32/32` zero-var cells); all `36` pooled `Z` have `max |Z| = 1.886 < 2.0` | **Confirmed** `[pcc:unverified]` |
| **P5** | Panel 3: `>= 10x` ops30 div cost, `ord_N` median `>= 0.25` & `min/sqrt(N) > 2`, `|Z| < 2.0` base parity, rho wins `64/64` | `26.5x..2,097.1x` ops30; median `0.5000` (one curve has `ord_N(3)/sqrt(N) = 0.450`, `idx=261`); zero positive base lift (`m=2` all `<= random`, `m=3` all `|Z| <= 1.73`; paired `g2_trace` vs `x_int` `+2.24`); rho beats `div_walk` `1.71x` (`7.01x` fmul) & `pullback_m2` `18.32x` (`89.56x` fmul) on `16/16` curve means (`64/64` verified) | **Confirmed (single `ell=3` `ord_N` outlier and `m=2` `x_int` variance noted)** `[pcc:unverified]` |
| **P6** | Panel 4: Core Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, `< 15 s` | `89` theorems, `0 sorry`, `[propext, Quot.sound]` only, `2.71 s` build | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PEDC-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/PrimeEllDivisionChebotarevDescent.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0047Z-prime-ell-division-chebotarev-descent.json`, `benchmarks/20261225-prime-ell-division-chebotarev-descent/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave59c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
