# Protocol: Néron–Tate Canonical Height, Mazur Torsion Rigidity, and `LLL`-Minimized `Xedni` Lifting Obstruction on Prime-Order `E(F_p)` (`PRIME-NERON-TATE-HEIGHT-MAZUR-TORSION-LIFT-20261225`)

- **Study ID:** `PRIME-NERON-TATE-HEIGHT-MAZUR-TORSION-LIFT-20261225`
- **Expspec ID:** `EXP-PNTH-001`
- **Branch:** `research/prime-neron-tate-height-mazur-torsion-lift-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`, exact arbitrary-precision `BigInt` / reduced `BigRat` / `E(Q)` / `LLL` / `E(F_p)` / `W = 16` Pollard rho) and zero-dependency core Lean 4 (`lean/NeronTateHeightMazurTorsionLift.lean`, `leanprover/lean4:v4.34.1`, `>= 65` constructive theorems, `0 sorry`, standard axioms only). Synthetic prime-order curves and classical public Cremona / Tate curves only.

## 1. Core Scientific Question

Why do characteristic-`0` rational lifting attacks (`Xedni` calculus / Mordell–Weil `E(Q)` lifting) fail to produce a sub-rho algorithm for prime-order $E(\mathbb{F}_p)$ ECDLP—even when `LLL` is used to minimize the coefficients of the lifted characteristic-`0` curve $\tilde{E}(\mathbb{Q})$?

We decompose and test the obstruction across three exact experimental panels and a machine-checked core Lean 4 formalization:

- **Q1 (Panel 1 — Positive Controls: Exact `BigInt`/`BigRat` `E(Q)`, Lutz–Nagell Torsion & Cremona Quadratic Néron–Tate Height):** Does our exact zero-dep `BigInt`/`BigRat` `E(Q)` engine verify:
  - **(1A)** `100.0%` exact order `[m]T = O`, Lutz–Nagell integrality (`x, y in Z` and `y == 0` or `y^2 | Delta_E`), and bounded naive height (`hat{h}(T) == 0.0000`) across explicit integer short-Weierstrass torsion curves of orders `m in {3, 4, 5, 6, 7, 8}` (`27/27` non-identity torsion points) `[pcc:unverified]`?
  - **(1B)** `100.0%` quadratic Néron–Tate height scaling $h(x([k]P)) / k^2 \to 2 \hat{h}(P)$ (`R^2 >= 0.995` vs $k^2$ for $k = 1..12$) AND live `O(1)` height-ratio recovery $k_{\text{est}} = \mathrm{round}(\sqrt{\hat{h}(Q) / \hat{h}(P)})$ (`60/60`, `100.0%`, with exact `[k_est]P == Q` verification and exact `BigRat` bit-lengths reaching `680..4,348` bits) across known rank-`1`/`2` Cremona curves `37a1, 43a1, 53a1, 61a1, 389a1` `[pcc:unverified]`?
- **Q2 (Panel 2 — Cold Prime-Order `E(F_p)` Lifts: Naive vs `LLL`-Minimized `Xedni` Lifts, `12..24b`):** Across `16` cold prime-order $E(\mathbb{F}_p)$ curves (`12..24b`, all prime order $N > 16$):
  - **(2A — Naive Minimal-Representative Lift):** Lifting $\tilde{A} \in (-p/2, p/2)$, $\tilde{G} = (\tilde{x}_G, \tilde{y}_G) \in (-p/2, p/2)^2$, $\tilde{B} = \tilde{y}_G^2 - \tilde{x}_G^3 - \tilde{A}\tilde{x}_G \equiv B \pmod p$, does exact `BigRat` $[k]\tilde{G}$ (`k = 1..8`) verify `100.0%` reduction $[k]\tilde{G} \bmod p == [k]G$ while $\log_2 H(x([k]\tilde{G}))$ scales strictly as $\Theta(k^2 \log_2 p)$ (`R^2 >= 0.99`, $\hat{h}(\tilde{G}) = \Omega(\log p)$, extrapolating to `> 10^{10}` bits at $k = 2^{16}$) `[pcc:unverified]`?
  - **(2B — `LLL`-Minimized `Xedni` Lift of `r = 4` Points):** Using the exact Mestre–Silverman–Tate `PGL_3(F_p)` cubic parameterization + `3D` integer-kernel `LLL` coefficient minimization + exact birational map to an integer general Weierstrass curve $\tilde{E}(\mathbb{Q})$ passing through all `r = 4` lifted points $\tilde{P}_1, \dots, \tilde{P}_4$, do `16/16` curves verify `100.0%` exact $\tilde{E}(\mathbb{Q})$ membership and `mod p` group-homomorphism reduction while STILL suffering strict quadratic $k^2 \cdot \Omega(\log p)$ height blowup on `[k]\tilde{P}_1` (`k = 1..6`, `R^2 >= 0.99`) and `\tilde{P}_1 + \tilde{P}_2` `[pcc:unverified]`?
- **Q3 (Panel 3 — Silverman–Suzuki Multi-Prime Rank Certification vs Cold `W = 16` Pollard Rho):** Across `48` `LLL`-minimized `Xedni` lifts of `r = 4` points from cold prime-order $E(\mathbb{F}_p)$ curves (`12..20b`), testing all `1,200` nontrivial small-coefficient integer combinations $\sum_{i=1}^4 c_i \tilde{P}_i = \mathcal{O}$ (`|c_i| <= 3`, up to global sign) via `6` good auxiliary primes $q_1, \dots, q_6 \ge 101$:
  - Does our positive control (`8` planted dependent `4`-tuples `P_4 = P_1 + 2 P_2 - P_3` on `37a1` and `389a1`) pass all `6` auxiliary primes and exact `BigRat` `[0]` verification on `8/8` (`100.0%`) instances `[pcc:unverified]`?
  - Do `0/48` (`0.0%`) cold `LLL`-minimized `Xedni` lifts produce a single genuine $\tilde{E}(\mathbb{Q})$ relation (confirming Silverman–Suzuki generic Mordell–Weil independence), paired with `64/64` verified cold `W = 16` Pollard rho solves (`12..22b`, OLS slope $\alpha_\rho \approx 0.50$, `O(1)` memory) `[pcc:unverified]`?
- **Q4 (Lean 4 Formalization):** Can we certify the Parallelogram-to-Quadraticity Theorem (`H([k]P) = k^2 H(P)` for all `k in Z` by constructive strong induction), Torsion Height-Vanishing (`[m]T = 0, m > 0 => H(T) = 0`), Non-Torsion Positivity & Mazur `N > 16` Non-Torsion Rigidity, Exact Multi-Prime Auxiliary Obstruction, and `k = sqrt(N)` Exponential Bit-Length Explosion in zero-dep core Lean 4 (`v4.34.1`, `>= 65` theorems, `0 sorry`, standard axioms only) `[pcc:unverified]`?

## 2. Panel 1 — Positive Controls: Exact `E(Q)` Arithmetic, Lutz–Nagell Torsion & Cremona Height-Ratio DLP Recovery

### 2.1 Exact Arbitrary-Precision Arithmetic (`#![forbid(unsafe_code)]`)
- `BigInt`: sign-magnitude `Vec<u64>` limbs (base $2^{64}$) with exact `add`, `sub`, `mul`, `div_rem`, Stein binary `gcd`, exact `bit_len`, non-overflowing `log2_approx`, and `rem_u64`.
- `BigRat`: canonical reduced fraction `num / den` (`den > 0`, `gcd(|num|, den) == 1`), exact Weil naive logarithmic height $h(a/b) = \ln \max(|a|, b)$ and bit-length height $h_2(a/b) = \log_2 \max(|a|, b)$.
- General Weierstrass $E(\mathbb{Q}): y^2 + a_1 x y + a_3 y = x^3 + a_2 x^2 + a_4 x + a_6$ with exact affine chord-and-tangent addition/doubling, double-and-add scalar multiplication, discriminant $\Delta_E = -b_2^2 b_8 - 8 b_4^3 - 27 b_6^2 + 9 b_2 b_4 b_6$, and `mod q` reduction to $E(\mathbb{F}_q)$ for any good prime $q \nmid \Delta_E$.

### 2.2 Control 1A — Lutz–Nagell Rational Torsion Curves (`m in {3, 4, 5, 6, 7, 8}`)
Six explicit integer short-Weierstrass curves $y^2 = x^3 + A x + B$ derived from Tate normal form:
- `m = 3`: $y^2 = x^3 + 16$, $T = (0, 4)$
- `m = 4`: $y^2 = x^3 - 11 x + 6$, $T = (-1, -4)$
- `m = 5`: $y^2 = x^3 - 432 x + 8208$, $T = (-12, -108)$
- `m = 6`: $y^2 = x^3 - 108 x + 297$, $T = (-6, -27)$
- `m = 7`: $y^2 = x^3 - 43 x + 166$, $T = (-5, -16)$
- `m = 8`: $y^2 = x^3 - 44091 x + 3304854$, $T = (-141, -2592)$

For every `m in {3, 4, 5, 6, 7, 8}`, verify:
1. `[k]T != O` for all `1 <= k < m` and exact `[m]T == O`,
2. `100.0%` Lutz–Nagell integrality on all `27` non-identity multiples: `x([k]T), y([k]T) in Z` (`den == 1`) AND `(y == 0 || (4 A^3 + 27 B^2) % y^2 == 0)` (hence `y^2 | Delta_E`),
3. Bounded naive height $\max_{1 \le k < m} h(x([k]T)) = O(1)$ and exact canonical height $\hat{h}(T) = 0.0000$ (also verified via Tate doubling $\lim_{n \to \infty} 4^{-n} h(x([2^n]T)) / 2 \to 0$).

### 2.3 Control 1B — Known Rank-`1`/`2` Cremona Curves (`37a1, 43a1, 53a1, 61a1, 389a1`)
Minimal Cremona Weierstrass models and standard small-height generators:
- `37a1` (rank 1): $y^2 + y = x^3 - x$, $P = (0, 0)$
- `43a1` (rank 1): $y^2 + y = x^3 + x^2$, $P = (0, 0)$
- `53a1` (rank 1): $y^2 + x y + y = x^3 - x^2$, $P = (0, 0)$
- `61a1` (rank 1): $y^2 + x y = x^3 - 2 x + 1$, $P = (1, 0)$
- `389a1` (rank 2): $y^2 + y = x^3 + x^2 - 2 x$, $P = (0, 0)$ (with second independent generator $P_2 = (-1, 1)$)

For every curve and `k = 1..12` (`60` targets total):
1. Compute exact `BigRat` $[k]P$, verifying exact curve membership,
2. Fit linear regression of $h(x([k]P))$ against $k^2$ (`R^2 >= 0.995` required) and verify $h(x([k]P)) / k^2 \to 2 \hat{h}(P)$,
3. Estimate $\hat{h}(Q)$ for $Q = [k]P$ via $m = 3$ exact Tate doublings $\hat{h}_3(Q) = h(x([8]Q)) / (2 \cdot 4^3)$ (and $\hat{h}_4(P) = h(x([16]P)) / (2 \cdot 4^4)$), exercising exact `BigRat` bit-lengths up to `680..4,348` bits,
4. Perform live `O(1)` height-ratio recovery $k_{\text{est}} = \mathrm{round}(\sqrt{\hat{h}_3(Q) / \hat{h}_4(P)})$ and verify exact $k_{\text{est}} == k$ AND $[k_{\text{est}}]P == Q$ (`60/60`, `100.0%`).

## 3. Panel 2 — Cold Prime-Order `E(F_p)` Characteristic-`0` Lifts (`Naive` vs `LLL`-Minimized `Xedni`, `12..24b`)

### 3.1 Cold Prime-Order Curve Corpus (`16` Curves, `12..24b`)
Deterministically sampled from `SEEDS.json` (`panel2_curve_gen`) across bit-lengths:
`[12, 12, 14, 14, 15, 15, 16, 16, 18, 18, 20, 20, 22, 22, 24, 24]`.
Every curve $E: y^2 = x^3 + A x + B$ over $\mathbb{F}_p$ has:
- exact prime $p$ of target bit-length $b$,
- strictly prime group order $N = \#E(\mathbb{F}_p) > 16$ (verified by exact BSGS/point counting and deterministic Miller–Rabin primality),
- non-singular $\Delta_p = -16(4 A^3 + 27 B^2) \not\equiv 0 \pmod p$, $j(E) \notin \{0, 1728\}$,
- cold generator $G \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ of exact order $N$.

### 3.2 Panel 2A — Naive Minimal-Representative Lift (`k = 1..8`)
For each of the `16` curves:
- Lift $\tilde{A} \in (-p/2, p/2)$ with $\tilde{A} \equiv A \pmod p$, lift $\tilde{G} = (\tilde{x}_G, \tilde{y}_G) \in (-p/2, p/2)^2$ with $\tilde{G} \equiv G \pmod p$, and set $\tilde{B} = \tilde{y}_G^2 - \tilde{x}_G^3 - \tilde{A} \tilde{x}_G \equiv B \pmod p$ so $\tilde{G} \in \tilde{E}(\mathbb{Q})$ exactly.
- Compute exact `BigRat` $[k]\tilde{G}$ for `k = 1..8` (`128` multiples total).
- Verify `100.0%` exact curve membership on $\tilde{E}(\mathbb{Q})$ AND exact reduction $[k]\tilde{G} \bmod p == [k]G$ in $E(\mathbb{F}_p)$ (`128/128`).
- Measure exact bit-length height $h_2(x([k]\tilde{G})) = \log_2 \max(|n_k|, d_k)$, fit $h_2(x([k]\tilde{G}))$ vs $k^2$ (`R^2`), compute $\hat{h}_2(\tilde{G}) = h_2(x([8]\tilde{G})) / (2 \cdot 64)$ and ratio $\hat{h}_2(\tilde{G}) / \log_2 p$, and extrapolate bit-length at $k = 2^{16}$ ($\approx 2 \cdot 2^{32} \hat{h}_2(\tilde{G}) > 10^{10}$ bits).

### 3.3 Panel 2B — `LLL`-Minimized `Xedni` Lift of `r = 4` Points (`k = 1..6`)
For each of the `16` curves, draw `4` cold non-identity points $P_1, P_2, P_3, P_4 \in E(\mathbb{F}_p)$ plus a non-flex anchor $R \in E(\mathbb{F}_p)$ (from `SEEDS.json`):
- Construct the unique $\phi \in \mathrm{PGL}_3(\mathbb{F}_p)$ mapping $R \mapsto [0:0:1]$, tangent $T_R \mapsto \{y = 0\}$, $-2R \mapsto [1:0:0]$, $P_1 \mapsto [0:1:1]$, $P_2 \mapsto [1:2:1]$, and mapping $P_3, P_4$ to balanced integer lifts $(x_3, y_3), (x_4, y_4) \in (-p/2, p/2)^2$.
- Parameterize the `7`-coefficient Silverman–Tate cubic family vanishing at $R, -2R, P_1, P_2$ (`5` free integer parameters) and compute the exact `3`-dimensional integer lattice $\Lambda_3 \subset \mathbb{Z}^7$ of cubics vanishing identically at all `4` lifted points AND congruent to $\lambda F_p \pmod p$.
- Run exact rational-Gram–Schmidt `LLL` ($\delta = 3/4$) on $\Lambda_3$ to select the shortest non-degenerate integer cubic $\tilde{C}_{\text{LLL}}$ (`max_bits` recorded before and after `LLL`), and apply the exact Silverman–Tate birational isomorphism to obtain the integer general Weierstrass curve $\tilde{E}_{\text{LLL}}(\mathbb{Q})$ and exact rational points $\tilde{P}_1, \tilde{P}_2, \tilde{P}_3, \tilde{P}_4 \in \tilde{E}_{\text{LLL}}(\mathbb{Q})$.
- Verify `100.0%` exact $\tilde{E}_{\text{LLL}}(\mathbb{Q})$ membership for all `64` lifted points (`16 x 4`), exact `mod p` reduction of `[k]\tilde{P}_1` (`k = 1..6`, `96/96`) and `\tilde{P}_1 + \tilde{P}_2` (`16/16`) matching `[k](P_1 - R) + R` and `P_1 + P_2 - R` on $E(\mathbb{F}_p)$ via the inverse birational isomorphism $\psi$.
- Measure $h_2(x(\tilde{P}_1 + \tilde{P}_2))$ and $h_2(x([k]\tilde{P}_1))$ for `k = 1..6`, fitting $h_2$ vs $k^2$ (`R^2`) and confirming quadratic $k^2 \cdot \Omega(\log p)$ blowup persists after `LLL` minimization.

## 4. Panel 3 — Silverman–Suzuki Multi-Prime Rank Certification vs Cold `W = 16` Pollard Rho

### 4.1 Positive Control (`8` Planted Dependent `4`-Tuples on `37a1` & `389a1`)
Construct `8` dependent `4`-tuples `(P_1, P_2, P_3, P_4)` (`4` on `37a1`, `4` on `389a1`, all satisfying `P_4 = P_1 + 2 P_2 - P_3` with distinct non-identity points). Test all `1,200` nontrivial integer coefficient vectors $c = (c_1, c_2, c_3, c_4) \in \{-3, \dots, 3\}^4 \setminus \{0\}$ (up to global sign) through `6` good auxiliary primes $q_1 < \dots < q_6$ ($q_j \ge 101$, $q_j \nmid \Delta_E$, $q_j \nmid \text{den}(P_i)$), followed by exact `BigRat` verification $\sum c_i P_i = \mathcal{O}$ in $E(\mathbb{Q})$. Require `8/8` (`100.0%`) detection and exact verification.

### 4.2 Cold `Xedni` Linear-Dependence Audit (`48` `LLL`-Minimized Lifts, `12..20b`)
Across `16` cold prime-order $E(\mathbb{F}_p)$ curves (`[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 20, 20]`, `3` independent `r = 4` tuples per curve = `48` `LLL`-minimized `Xedni` lifts):
- Verify `100.0%` (`192/192`) exact $\tilde{E}_{\text{LLL}}(\mathbb{Q})$ membership and `mod p` reduction.
- Screen all `1,200` nontrivial coefficient tuples $|c_i| \le 3$ (`57,600` total relation tests) sequentially across `6` good auxiliary primes $q_1, \dots, q_6 \ge 101$ ($q_j \ne p$, $q_j \nmid \Delta_{\tilde{E}}$, $q_j \nmid \text{den}(\tilde{P}_i)$). Any candidate surviving all `6` auxiliary primes is tested exactly in `BigRat` $\tilde{E}_{\text{LLL}}(\mathbb{Q})$.
- Record survivor counts after `1, 2, 3, 4, 5, 6` auxiliary primes and exact verified $\tilde{E}(\mathbb{Q})$ relation count (`0/48` expected).

### 4.3 Cold `W = 16` Pollard Rho Baseline (`12..22b`, `64` Verified Solves)
Across `16` cold prime-order $E(\mathbb{F}_p)$ curves (`[12, 12, 14, 14, 15, 15, 16, 16, 18, 18, 19, 19, 20, 20, 22, 22]`, `4` scalar-blind targets per curve = `64` solves), run Teske `W = 16`-adding Pollard rho with Brent cycle detection, verifying `[k_rec]G == Q` on `64/64` (`100.0%`) solves, recording exact `ops30 = fmul + 30 * finv`, `steps`, `S_rho = steps / sqrt(N)`, peak working memory (`< 2 KiB`), and OLS scaling exponent $\alpha_\rho$ with `95%` CI.

## 5. Invalidating & Censoring Conditions
- Any Panel 1A torsion point failing `[m]T == O`, integrality, or Lutz–Nagell divisibility invalidates Panel 1A.
- Any Panel 1B Cremona curve with `R^2 < 0.995` or `< 12/12` exact height-ratio recovery invalidates Panel 1B.
- Any Panel 2A/2B lifted point failing exact `E_tilde(Q)` membership or `mod p` group-homomorphism reduction invalidates Panel 2.
- Any Panel 3 positive control failing detection/exact `[0]` verification, or any Panel 3 Pollard rho solve failing `[k_rec]G == Q`, invalidates Panel 3.
- Any `sorry`, custom axiom, or `native_decide` invalidates the Lean 4 formalization.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
