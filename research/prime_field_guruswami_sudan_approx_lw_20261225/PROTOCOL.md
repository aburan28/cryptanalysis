# Protocol: Prime-Field `E(F_p)` Guruswami–Sudan Multiplicity-`s` List-Decoding & Approximate Lange–Winterhof (`tau^2 N`) Barrier (`PRIME-GURUSWAMI-SUDAN-APPROX-LW-20261225`)

- **Study ID:** `PRIME-GURUSWAMI-SUDAN-APPROX-LW-20261225`
- **Expspec ID:** `EXP-PGSA-001`
- **Branch:** `research/prime-guruswami-sudan-approx-lw-20261225`
- **Base Commit:** `b940448038`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only), synthetic prime-order curves only.

## 1. Research Questions

Exact Lagrange (`#3530`) and Padé (`#3528`) interpolation require `100%` agreement on all sampled evaluations, leaving open whether an attacker could exploit **partial-agreement / noisy low-degree polynomial or rational relations** on prime-order $E(\mathbb{F}_p)$ using **Guruswami–Sudan multiplicity-$s$ list-decoding** (which recovers degree-$d$ polynomials all the way down to the Johnson radius $t > \sqrt{d \cdot n}$, tolerating `> 70%` corruption!). We test this rigorously across four panels:

- **Q1 (Positive Controls — Live Guruswami–Sudan List-Decoding Beyond Half the Minimum Distance & Noisy Small-$k$ Lattès Recovery):**
  - **Control 1A:** Does our exact $\mathbb{F}_p$ multiplicity-$s$ ($s \in \{2, 3\}$) Hasse-derivative Guruswami–Sudan interpolator + exact Roth–Ruckenstein / Cantor–Zassenhaus factor extractor recover `48/48` (`100.0%`) planted degree-$d$ ($d \in \{2, 3, 4\}$) Reed–Solomon polynomials over `14..20b` primes under `66.7%–75.0%` random corruption (strictly below the unique-decoding threshold $(n + d)/2$, where Berlekamp–Welch unique decoding recovers `0/48`) `[pcc:unverified]`?
  - **Control 1B:** Does our exact $(1, 1)$/bidegree multiplicity-$2$ rational Guruswami–Sudan list-decoder + Roth–Ruckenstein power-series Padé reconstruction recover exact Lattès rational maps $L_k(x) = u(x)/v(x)$ ($\deg u = k^2, \deg v = k^2 - 1$) and exact $k = \sqrt{\deg u}$ on `32/32` (`100.0%`) instances ($k \in \{2, 3\}$ across `16` prime-order curves `14..20b`) under **`60.0%` adversarial corruption** (`40.0%` agreement) `[pcc:unverified]`?
- **Q2 (Cold Prime-Order `E(F_p)` Guruswami–Sudan List-Decoding Audit):** Running the identical multiplicity-$s$ ($s \in \{1, 2, 3\}$) Guruswami–Sudan engine across `24` prime-order curves (`12..18b`) on four cold $E(\mathbb{F}_p)$ channels—`(x([i]P), x([i]Q))`, `(x([i]P), x(Q + [i]P))`, `(i, x([i]P))`, and `(x([i]P), min(i, N - i))`—versus matched random-permutation nulls, do we observe `0` extracted low-degree ($d \le 8$) factors exceeding the Johnson threshold $t > \sqrt{d \cdot n}$ and null-indistinguishable candidate agreement (`max |pooled Z| < 2.0`) `[pcc:unverified]`?
- **Q3 (Empirical Verification of the Approximate Lange–Winterhof $\tau^2 N$ Shift-Collision Bound & Matched Pollard $\rho$):** Across `24` prime-order curves (`8..12b`) and degrees $d \in \{1, 2, 4, 8, 16, 32\}$, does `100.0%` of exact full-curve agreement counts $|A(f)|$ satisfy the Approximate Lange–Winterhof deterministic ceiling $|A(f)| \le \sqrt{2 d N} + 1$ (and exact Cauchy–Schwarz shift-overlap lower bound $\max_{a \ne 0} |S \cap (S - a)| \ge |S|(|S|-1)/(N-1)$), while typically lying near the pseudorandom $d + 1 + \text{Poisson}(1)$ floor, alongside `64/64` verified $W = 16$ Pollard $\rho$ solves `[pcc:unverified]`?
- **Q4 (Constructive Lean 4 Formalization):** Can we prove the exact Guruswami–Sudan multiplicity-$s$ vanishing/root-counting theorem, the exact Cauchy–Schwarz shift-overlap pigeonhole lemma on $\mathbb{Z}/N\mathbb{Z}$, the exact Approximate Lange–Winterhof $\tau^2 N$ degree lower bound, and the Johnson-radius sample-complexity cancellation barrier ($n > N/D$) constructively in zero-dependency core Lean 4 (`v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only) `[pcc:unverified]`?

## 2. Panel 1: Positive Controls — Multiplicity-$s$ Guruswami–Sudan & Noisy Small-$k$ Lattès List-Decoding

### 2.1 Control 1A — Noisy Reed–Solomon Polynomial List-Decoding (`48` Instances, `66.7%–75.0%` Corruption)
Deterministically sampled from `SEEDS.json` (`panel1a_rs_gen`, `panel1a_rs_noise`) across `6` parameter blocks $\times$ `8` primes (`14..20b`) = `48` instances:
1. `(n=24, d=2, s=3, t=8)` (`66.7%` corruption; unique threshold `13.0`; $C=144, D=23, M=156 > 144, s t = 24 > 23$),
2. `(n=32, d=2, s=2, t=10)` (`68.8%` corruption; unique threshold `17.0`; $C=96, D=19, M=110 > 96, s t = 20 > 19$),
3. `(n=32, d=2, s=3, t=9)` (`71.9%` corruption; unique threshold `17.0`; $C=192, D=26, M=196 > 192, s t = 27 > 26$),
4. `(n=48, d=2, s=3, t=12)` (`75.0%` corruption; unique threshold `25.0`; $C=288, D=33, M=306 > 288, s t = 36 > 33$),
5. `(n=48, d=3, s=3, t=14)` (`70.8%` corruption; unique threshold `25.5`; $C=288, D=41, M=315 > 288, s t = 42 > 41$),
6. `(n=48, d=4, s=3, t=16)` (`66.7%` corruption; unique threshold `26.0`; $C=288, D=47, M=312 > 288, s t = 48 > 47$).

For each instance:
- Plant a random degree-$d$ polynomial $f(X) \in \mathbb{F}_p[X]$ with nonzero leading coefficient, evaluate at $n$ distinct points $x_i$, keep exactly $t$ uncorrupted points, and replace the remaining $n - t$ values with random $\mathbb{F}_p \setminus \{f(x_i)\}$ noise.
- Run **Berlekamp–Welch unique decoding** (`s = 1`, linear-in-$Y$ $E(X) Y - N(X) = 0$) as a baseline check (expected `0/48` recovery because $t < (n + d)/2$).
- Run exact **multiplicity-$s$ Guruswami–Sudan interpolation**: solve the homogeneous linear system $D_{a,b} Q(x_i, y_i) = 0$ ($a + b < s$, $i = 1, \dots, n$) over $\mathbb{F}_p$ for $Q(X, Y)$ of $(1, d)$-weighted degree $\le D$, verify $Q \not\equiv 0$ and all $n \binom{s+1}{2}$ Hasse derivatives vanish identically, then run exact **Roth–Ruckenstein + Cantor–Zassenhaus** root extraction to find all factors $Y - g(X) \mid Q(X, Y)$ of degree $\le d$.
- Verify exact equality $g(X) == f(X)$ and exact agreement count `== t`.

### 2.2 Control 1B — Noisy Rational Small-$k$ Lattès List-Decoding (`32` Instances, `60.0%` Corruption)
Deterministically sampled from `SEEDS.json` (`panel1b_curve_gen`, `panel1b_lattes_noise`) across `16` prime-order curves $E(\mathbb{F}_p)$ (`14..20b`, $j \notin \{0, 1728\}$) and $k \in \{2, 3\}$ (`32` total instances):
- True Lattès map $L_k(x) = \phi_k(x) / \psi_k(x)^2$ ($\deg \phi_k = k^2$, $\deg \psi_k^2 = k^2 - 1$), verified point-by-point against $x([k]P)$ on every curve.
- Sample $n$ distinct points $P_i = [i]G$ ($n = 80, t = 32$ for $k = 2$; $n = 150, t = 60$ for $k = 3$; exactly `40.0%` true pairs $(x(P_i), x([k]P_i))$ and `60.0%` adversarial random $\mathbb{F}_p$ noise).
- Solve exact multiplicity-$2$ bidegree-$(\Delta_X, \ell)$ Guruswami–Sudan interpolation ($(\Delta_X, \ell) = (30, 7)$ for $k=2$, $M = 248 > 240 = C$, $s t = 64 > 58 = \Delta_X + \ell k^2$; $(\Delta_X, \ell) = (64, 6)$ for $k=3$, $M = 455 > 450 = C$, $s t = 120 > 118 = \Delta_X + \ell k^2$).
- Extract exact rational factors $v(X) Y - u(X) \mid Q(X, Y)$ via Roth–Ruckenstein power-series expansion to depth $2 k^2$ at a non-pole shift $x_0$ ($\text{lc}_Y(Q)(x_0) \ne 0$) followed by Extended Euclidean Padé rational reconstruction, verifying exact divisibility in $\mathbb{F}_p[X, Y]$, exact coefficient identity with normalized $L_k(x)$, and exact $k_{\text{rec}} = \sqrt{\deg u} = k$ on `32/32` (`100.0%`) instances.

## 3. Panel 2: Cold Prime-Order `E(F_p)` Guruswami–Sudan List-Decoding Audit (`24` Curves `12..18b`)

Deterministically sample `24` prime-order curves $E(\mathbb{F}_p)$ (`12..18b`, $j \notin \{0, 1728\}$) with generator $P$ and cold secret target $Q = [k_{\text{cold}}]P$ ($k_{\text{cold}} \in [0.1 N, 0.9 N]$).
On each curve, construct `4` channels of $n = 36$ points with distinct abscissas:
1. `lattes_transfer`: $(x([i]P), x([i]Q))$,
2. `shift_relation`: $(x([i]P), x(Q + [i]P))$,
3. `scalar_to_coord`: $(i, x([i]P))$,
4. `coord_to_dlog`: $(x([i]P), \min(i, N - i))$,
plus a **matched random-permutation null** for every `(curve, channel)` pair (identical $x$-coordinates, Fisher–Yates permuted $y$-coordinates).
For every `(curve, channel, arm)` and every $(s, d) \in \{1, 2, 3\} \times \{2, 4, 8\}$:
- Run the identical multiplicity-$s$ Guruswami–Sudan interpolator + Roth–Ruckenstein factor extractor.
- Record:
  1. `johnson_hits`: exact count of extracted degree-$\le d$ factors $Y - f(X) \mid Q(X, Y)$ achieving agreement $t > \sqrt{d \cdot n}$ (expected `0` across all `24` curves, `4` channels, `9` $(s, d)$ settings),
  2. `gs_extracted_count`: total linear-in-$Y$ factors extracted,
  3. `q_root_count`: exact number of roots of $Q(x_0, Y)$ in $\mathbb{F}_p$ (direct algebraic null diagnostic on $Q$),
  4. `tau_max`: maximum agreement fraction $t / n$ across all extracted GS factors and `16` deterministic degree-$d$ Lagrange subset interpolants.
- Compute pooled two-sample $Z$-scores comparing `ec` vs `null` across all `24` curves for each channel (requiring `max |pooled Z| < 2.0`).

## 4. Panel 3: Approximate Lange–Winterhof `tau^2 N` Shift-Collision Bound & Matched Pollard $\rho$

### 4.1 Full-Curve Agreement & Shift-Overlap Audit (`24` Prime-Order Curves `8..12b`)
Deterministically sample `24` prime-order curves (`8..12b`) with $N = \#E(\mathbb{F}_p) < p$ (ensuring $\{1, \dots, N-1\} \hookrightarrow \mathbb{F}_p$ is strictly injective with zero mod-$p$ wrap-around) and compute the complete exact discrete-log table $\text{dlog}(P) \in \{1, \dots, N-1\}$ for all $N - 1$ non-identity points.
For each curve and each degree $d \in \{1, 2, 4, 8, 16, 32\}$:
- Sample `32` independent random $(d+1)$-subsets with distinct abscissas, interpolate the exact degree-$\le d$ polynomial $f(X) \in \mathbb{F}_p[X]$ matching $\text{dlog}(P)$ on the subset, and evaluate full-curve agreement $A(f) = \{ i \in \{1, \dots, N-1\} : f(x([i]G)) \equiv i \pmod p \}$ across ALL $N - 1$ points (`24 * 6 * 32 = 4,608` polynomials total).
- Verify on `100.0%` of trials:
  1. **Approximate Lange–Winterhof Ceiling:** $|A(f)| \le \sqrt{2 d N} + 1$ (using $D = 2$ for short-Weierstrass addition, and even the stricter half-group bound),
  2. **Cauchy–Schwarz Shift-Overlap Identity & Pigeonhole Bound:** compute exact $\sum_{a=1}^{N-1} |S \cap (S - a)| == |S|(|S| - 1)$ and $\max_{a \ne 0} |S \cap (S - a)| \ge \lceil |S|(|S| - 1) / (N - 1) \rceil$ directly on every $S = A(f)$ with $|S| \ge 2$,
  3. **Typical Pseudorandom Floor:** measure empirical mean extra agreement $|A(f)| - (d + 1)$ versus exact random-oracle expectation $(N - 1 - 2(d + 1)) / p \approx 1.0$.

### 4.2 Matched $W = 16$ Pollard $\rho$ Reference (`64/64` Verified Solves)
Run exact Teske $W = 16$ cycle-free Pollard $\rho$ (Brent cycle detection + deterministic restarts) across `16` prime-order curves (`12..18b` from Panel 2) $\times$ `4` targets per curve = `64` solves, verifying `[k_rec]G == Q` on `64/64` (`100.0%`), recording exact `ops30`, OLS scaling exponent with `95%` CI, and `O(1)` memory footprint (`< 2 KiB`).

## 5. Panel 4: Zero-Dependency Core Lean 4 Formalization

- File: `lean/GuruswamiSudanApproxLw.lean`
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `>= 55` constructive proved theorems, `0 sorry`, standard axioms only (`#print axioms` checked).
- Formalizes and proves:
  1. Univariate polynomials over an abstract field `FieldLike F`, Bézout coprimality of $(X - a)^s$ and $(X - b)^t$ ($a \ne b$), and the **Exact Guruswami–Sudan Multiplicity-$s$ Vanishing / Root-Counting Theorem** ($\deg P < s \cdot t$ and vanishing to multiplicity $\ge s$ at $t$ distinct points $\implies P = 0$, hence $(Y - f(X)) \mid Q(X, Y)$ whenever $s t > \deg_{1, d}(Q)$),
  2. **Exact Cauchy–Schwarz Shift-Overlap Identity & Pigeonhole Lemma on $\mathbb{Z}/N\mathbb{Z}$**: $\sum_{a = 1}^{N - 1} |S \cap (S - a)| = |S|(|S| - 1)$ and existence of $a \ne 0$ with $(N - 1)|S \cap (S - a)| \ge |S|(|S| - 1)$,
  3. **Exact Approximate / Noisy Lange–Winterhof Theorem ($\tau^2 N$ Degree Lower Bound)** and the **Johnson-Radius Cancellation Barrier** ($D \cdot n > N$ regardless of degree $d$, proving list-decoding cannot bypass $\Omega(\sqrt{N})$).

## 6. Invalidating & Censoring Conditions
- Any Control 1A or Control 1B recovery failure (`< 48/48` or `< 32/32`) or any nonzero Hasse-derivative residual invalidates the list-decoding engine.
- Any Control 1B recovered rational map failing coefficient identity with $L_k(x)$ or $k_{\text{rec}} \ne k$ invalidates rational reconstruction.
- Any Panel 3 Cauchy–Schwarz shift-overlap identity mismatch or any Pollard $\rho$ solve failing `[k_rec]G == Q` invalidates Panel 3.
- Any `sorry`, custom axiom, or `native_decide` in Lean 4 invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
