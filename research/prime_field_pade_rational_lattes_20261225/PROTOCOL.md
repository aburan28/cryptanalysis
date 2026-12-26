# Preregistered Protocol: Padé / Cauchy Rational-Function Reconstruction of Secret Lattès Maps on Prime-Order `E(F_p)` (`PRIME-PADE-RATIONAL-LATTES-20261225`)

- **Study ID:** `PRIME-PADE-RATIONAL-LATTES-20261225`
- **Experiment ID:** `EXP-PPRL-001`
- **Status:** Preregistered (Commit 1; `SEEDS.json` frozen prior to implementation and measurement)
- **Scope:** Public synthetic prime-order elliptic curves `E(F_p): y^2 = x^3 + a x + b` (`p > 3` prime, `#E(F_p) = N` prime) only. Zero external crates (`#![forbid(unsafe_code)]`), zero `PCC-*` claims minted. All empirical counts, ratios, exponents, and findings are tagged `[pcc:unverified]`.

## 1. Research Question & Attack Model

Given a public prime-order ECDLP instance `(E, P, Q = [k]P)` over `F_p`, an attacker obtains unlimited **free** evaluation pairs
$$(x_i, z_i) = \bigl(x([i]P),\; x([i]Q)\bigr), \qquad i = 1, 2, \dots, m = \frac{N - 1}{2}$$
of the secret rational Lattès map
$$L_k(x) = \frac{\phi_k(x)}{\psi_k(x)^2} \in F_p(x)$$
without knowing `k`. Because `N` is an odd prime and `x([-R]) = x(R)`, all `m = (N - 1)/2` abscissas `x_1, ..., x_m` are distinct in `F_p`, every `z_i = L_k(x_i)` is finite (`[i]Q != O` for `1 <= i <= m`), and `L_k` permutes `{x_1, ..., x_m}` bijectively.

This study tests rigorously whether exact Cauchy / Padé rational-function interpolation, hidden low-degree endomorphism detection, or bounded-degree rational approximants `A_D(x)/B_D(x)` can recover `k` or predict held-out pairs `(x([j]P), x([j]Q))` faster than Pollard rho on prime-order `E(F_p)` [pcc:unverified].

## 2. Exact Algorithms & Controls

### 2.1 Exact Cauchy / Padé Rational Reconstruction (`F_p`)
Given `M` distinct evaluation pairs `(x_i, z_i)` and degree bound `D`:
1. Form the homogeneous `M x (2D + 2)` linear system over `F_p`:
   $$\sum_{r=0}^{D} a_r x_i^r - z_i \sum_{s=0}^{D} b_s x_i^s \equiv 0 \pmod p \qquad (i = 1, \dots, M).$$
2. Compute exact reduced row echelon form over `F_p` and extract a nonzero right-kernel vector `(A, B)` (`deg A <= D`, `deg B <= D`).
3. Reduce by `g = gcd(A, B)` in `F_p[x]` to minimal reduced rational form `u(x) = A(x)/g(x)`, `v(x) = B(x)/g(x)`, normalized with `v` monic.
4. Check exact evaluation `u(x_j) == z_j * v(x_j) mod p` with `v(x_j) != 0` on held-out pairs `(x([j]P), x([j]Q))`.

### 2.2 Panel 1 — Positive Controls (`16..24b` Prime-Order `E(F_p)`)
- **Positive Control 1 (Small-`k` Lattès):** `16` generic prime-order curves across `16..24b` (`j != 0, 1728`) and `k in {2, 3, 4, 5, 6}` (`80` instances total). At `D = k^2` with `M = 2D + 2` training pairs, verify `80/80` (`100.0%`) exact reduced rational recovery (`deg u == k^2`, `deg v == k^2 - 1`), `8,000/8,000` (`100.0%`) held-out prediction (`100` held-out pairs per instance), and `80/80` exact `k = sqrt(deg u)` recovery [pcc:unverified]. Also check `D = k^2 - 1` (`M = 2D + 2`) as an under-degree sharpness negative control (`0/80` kernel solutions) [pcc:unverified].
- **Positive Control 2 (Small-Norm CM Endomorphisms on `j = 0`, `D = -3`):** `16` prime-order `j = 0` curves (`y^2 = x^3 + b`, `p == 1 mod 3`) across `16..24b`, with CM endomorphism `\phi(x, y) = (\zeta_3 x, y)` acting as scalar `\lambda` (`\lambda^2 + \lambda + 1 == 0 mod N`) and `5` small-norm Eisenstein endomorphisms `\alpha = a + b\phi` for `(a, b) in {(2, 1), (0, 2), (3, 1), (0, 3), (4, 1)}` having exact norms `N(\alpha) = a^2 - ab + b^2 in {3, 4, 7, 9, 13}` (`80` instances total). Despite `k = (a + b\lambda) mod N` being a full-size scalar mod `N`, verify `80/80` (`100.0%`) exact rational recovery at `D = N(\alpha)` (`deg u == N(\alpha)`, `deg v == N(\alpha) - 1`) and `8,000/8,000` (`100.0%`) held-out prediction (`100` held-out pairs each) [pcc:unverified].

### 2.3 Panel 2A — Exact Minimal Rational-Degree `D_min(k)` Census (`10..12b`)
- **Generic arm:** `12` generic prime-order curves (`4` each at `10b, 11b, 12b`), `64` random full-size targets `k in [1..N-1]` per curve (`768` targets), plus `64` matched `random_involution_function_null` permutations of `{x_1, ..., x_m}` per curve (`768` null instances) [pcc:unverified].
- **`j = 0` CM arm:** `6` prime-order `j = 0` curves (`2` each at `10b, 11b, 12b`), `64` random full-size targets `k in [1..N-1]` per curve (`384` targets), plus `64` matched `random_involution_function_null` permutations per curve (`384` null instances), and exact minimal Eisenstein lattice norm `N_min(\alpha_k) = min_{a + b\lambda == k mod N} (a^2 - ab + b^2)` computed by exact 2D Gauss-Lagrange reduction on the ideal lattice `(\pi)` [pcc:unverified].
- **Exact `D_min(k)` computation:** Compute `M(x) = prod_{i=1}^m (x - x_i)` and exact Lagrange interpolant `I_k(x)` (`deg I_k < m`) over `F_p`, then run the exact Extended Euclidean Algorithm on `(M, I_k)` producing `(r_j, t_j)` with `deg r_j + deg t_{j+1} = m` and `gcd(t_j, M) = gcd(r_j, t_j)`. By the exact Cauchy/EEA theorem, a valid rational interpolant `(u, v)` of degree `<= D` (`v(x_i) != 0` for all `i`) exists iff, at the unique index `j` with `deg r_j > D >= deg r_{j+1}`, either (`max(deg r_{j+1}, deg t_{j+1}) <= D` and `gcd(r_{j+1}, t_{j+1}) = 1`) OR `D >= m - deg r_{j+1}` (witnessed constructively by `(r_{j+2} + c r_{j+1}, t_{j+2} + c t_{j+1})` avoiding all roots of `M`). Every computed `D_min(k)` is witness-checked on all `m` curve points (`100%` exactness check) and cross-checked against direct Gaussian elimination on small toy curves in unit tests [pcc:unverified].
- **Metrics:** Normalized ratio `R(k) = D_min(k) / ((N - 1)/4)`, two-sample `Z`-score vs `random_involution_function_null`, log-log scaling exponent `d(log D_min) / d(log N)`, and on `j = 0`, exact comparison against the Eisenstein hexagonal Voronoï expectation `1 - pi*sqrt(3)/12 = 0.54654` and incircle exact-equality check `D_min(k) == N_min(\alpha_k)` [pcc:unverified].

### 2.4 Panel 2B — Bounded-Degree Padé Held-Out Prediction & Matched `W = 16` Pollard Rho (`14..18b`)
- `24` prime-order curves across `14..18b` (`18` generic + `6` `j = 0`), `4` random full-size targets `k` per curve (`96` targets total) [pcc:unverified].
- For each target and each Padé degree `D in {4, 8, 16, 32, 64}` (`480` fits), fit exact `(D, D)` Cauchy/Padé approximant `(u_D, v_D)` on `M = 2D + 1` points `(x([i]P), x([i]Q))` (`i = 1..2D+1`), check the `(2D+2)`-th overdetermined point, and evaluate on `1,000` held-out pairs (`j = 2D+2 .. 2D+1001`; `480,000` total held-out evaluations). Compare observed match count and rate against exact uniform chance `1 / p` [pcc:unverified].
- On the exact same `96` instances (`24` curves x `4` targets), run cycle-free `W = 16` additive-walk Pollard rho, verifying `[k_rec]P == Q` and `k_rec == k` on `96/96` solves, and compare measured `G_rho` (`S_rho = G_rho / sqrt(N)`) directly against Padé Gaussian-elimination cost `(2D+2)^3 / 3` at `D = D_min(k)` (`Theta(N^3)` -> `Omega(N^{5/2})` worse than rho) and against the `k < N^{1/4}` small-scalar threshold (where Pollard kangaroo achieves `O(k) << O(k^2) << O(k^6)`) [pcc:unverified].

### 2.5 Panel 3 — Core Lean 4 Formalization (`lean/PadeRationalLattesInterp.lean`)
- Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, no Mathlib, `0 sorry`, no `axiom`, no `native_decide`, `lake build < 5 s`).
- Prove `>= 35` theorems formalizing: (a) polynomial root-factor & root-count bound over an abstract field and exact rational-function uniqueness (`M > max(deg A1 + deg B2, deg A2 + deg B1) => A1*B2 = A2*B1`), (b) Padé sample-count lower bound (`M >= 2D + 1` for uniqueness, non-uniqueness / rank-nullity bound for `M <= 2D`), (c) `L_k` negation symmetry (`x([-k]P) = x([k]P)`), `k^2` degree threshold (`k^4 > N => (k^2)^2 > N`), dense Padé cost vs rho & kangaroo domination (`k < k^2 < k^6`), and Eisenstein norm multiplicativity/positivity for `j = 0`, (d) exact finite-field reduced rational-function count `C(D) = p^(2D+1)` via the divisor recursion `T(D) = C(D) + p * T(D-1)` and pigeonhole lower bounds (`D >= (m-1)/2` for full function coverage; `D = Omega(m)` for permutation coverage) [pcc:unverified].

## 3. Invalidation & Censoring Rules

The run is invalidated if:
- Any Panel 1 positive control (PC1 `80/80` or PC2 `80/80`) fails exact degree recovery or held-out `100%` prediction.
- Any PC1 under-degree control (`D = k^2 - 1`) falsely finds a consistent kernel vector.
- Any Panel 2A `D_min(k)` witness fails exact interpolation on any of the `m = (N-1)/2` abscissas.
- Any Panel 2B Pollard rho solve fails `[k_rec]P == Q` verification (`< 96/96`).
- Any `sorry`, custom `axiom`, or `native_decide` appears in `lean/PadeRationalLattesInterp.lean`.
- `benchrec` records `commit_dirty: true` or exceeds `45 s` wall time.

Any step hitting a timeout is recorded as censored and never silently dropped.
