# Protocol — Wave 69D: Weil–Bombieri Exponential Sums, 2D Weyl Spectrum & Erdős–Turán–Koksma Discrepancy on Prime-Order `E(F_p)` (`PRIME-WEIL-EXPONENTIAL-SUM-DISCREPANCY-20261225`)

- **Study ID:** `PRIME-WEIL-EXPONENTIAL-SUM-DISCREPANCY-20261225` (`EXP-PWED-001`)
- **Branch:** `research/prime-weil-exponential-sum-discrepancy-20261225`
- **Seeds Manifest:** `SEEDS.json` (immutable after Commit 1; deterministic `splitmix64-v1` streams)
- **Evidence Hygiene:** Every empirical quantity, ratio, Z-score, exponent, and conclusion will be tagged `[pcc:unverified]`. Zero `PCC-*` claims will be minted.

## 1. Scientific Question

Analytic number theory controls complete and incomplete exponential sums over elliptic curves via the Weil–Bombieri bound (`|S(f; E)| <= (2g - 2 + s + deg(f)_infty) * sqrt(p)`, bounded generically by `2 * deg * sqrt(p)`) and Kohel–Shparlinski square-root cancellation, while Gauss and Jacobi character sums yield exact closed-form Frobenius traces `t_E = p + 1 - #E(F_p)` on CM curves `j in {0, 1728}`.

We test whether the **`2D` joint discrete-logarithm graph**
$$\mathcal{G}_E = \left\{\left(\frac{k}{N}, \frac{x([k]G)}{p}\right) : 1 \le k \le N - 1\right\} \subset [0, 1)^2$$
of a cold prime-order elliptic curve $E(\mathbb{F}_p)$ exhibits **any** excess `2D` Weyl exponential-sum resonance
$$W(u, v) = \sum_{k=1}^{N-1} e_p\!\left(u \, x([k]G)\right) e_N(v k), \qquad e_m(z) = \exp(2\pi i z / m),$$
incomplete Kohel–Shparlinski additive or multiplicative Legendre cancellation anomaly, or `2D` grid / Erdős–Turán–Koksma star discrepancy deviating from matched uniform random permutations—or whether uniform square-root cancellation (`|W(u, v)| = O(sqrt(N))` across all `(u, v) != (0, 0)`) locks every character-sum distinguisher and peak-search solver behind the $\Omega(\sqrt{N})$ generic barrier.

## 2. Experimental Design (3 Rigorous Panels)

All computations run in a single deterministic, zero-dependency, `#![forbid(unsafe_code)]` Rust crate (`native/`) consuming `SEEDS.json` with clean-tree `benchrec` wall time `< 20 s`.

### Panel 1 — Positive Controls: CM Gauss/Jacobi Trace Identity, `2D` Linear/Anomalous Weyl Spikes, & Weil–Bombieri Complete Sums

1. **Control 1A (Exact CM Jacobi & Gauss-Sum Trace Formula, `24` primes `10..15b`):**
   - `12` primes $p \equiv 1 \pmod 4$ (`10..15b`) with CM curve $j = 1728$: $E_D: y^2 = x^3 - D x$ ($D \in \mathbb{F}_p^\times$ from PRNG). Compute the exact quartic Jacobi sum $J(\chi_4, \rho) = \sum_{v=2}^{p-1} \chi_4(v) \rho(1-v) \in \mathbb{Z}[i]$ in exact integer Gaussian arithmetic and verify:
     - exact integer trace recovery $t_E = -2 \operatorname{Re}(\overline{\chi_4}(D) J(\chi_4, \rho)) = p + 1 - \#E_D(\mathbb{F}_p)$,
     - exact norm $|J(\chi_4, \rho)|^2 = p$,
     - exact complex Gauss-sum relation $J(\chi_4, \rho) = g(\chi_4) g(\rho) / g(\chi_4 \rho)$ (`err < 1e-9`).
   - `12` primes $p \equiv 1 \pmod 3$ (`10..15b`) with CM curve $j = 0$: $E_B: y^2 = x^3 + B$ ($B \in \mathbb{F}_p^\times$ from PRNG). Compute the exact cubic-quadratic Jacobi sum $J(\chi_3, \rho) = \sum_{v=2}^{p-1} \chi_3(v) \rho(1-v) \in \mathbb{Z}[\zeta_6]$ in exact Eisenstein integer arithmetic and verify:
     - exact integer trace recovery $t_E = -2 \operatorname{Re}(\overline{\chi_6}(B) J(\chi_3, \rho)) = p + 1 - \#E_B(\mathbb{F}_p)$,
     - exact norm $|J(\chi_3, \rho)|^2 = p$,
     - exact complex Gauss-sum relation $J(\chi_3, \rho) = g(\chi_3) g(\rho) / g(\chi_3 \rho)$ (`err < 1e-9`).

2. **Control 1B (`2D` Joint Weyl Resonance Spike on Linear `(F_p, +)` & Live Smart Anomalous `#E(F_p) = p` Lift):**
   - `8` linear maps $f_{\text{lin}}(k) = (a k + b) \bmod p$ (`10..12b`, with $a = p - 1$ so the resonant ridge $v = (-a u) \bmod p = u$ lands directly inside $u, v \in \{1, \dots, 32\}$) and `8` real anomalous prime-order elliptic curves $E(\mathbb{F}_p)$ with $\#E(\mathbb{F}_p) = p$ (`10..12b`) equipped with a live Hensel $p$-adic lift to $\tilde{E}(\mathbb{Z}/p^2\mathbb{Z})$ evaluating $\psi_{\text{Smart}}(P) = -(\tilde{x}([p]\tilde{P}) / \tilde{y}([p]\tilde{P})) / p \bmod p$ and normalized $f_{\text{Smart}}(k) = -\psi_{\text{Smart}}([k]G) \cdot \psi_{\text{Smart}}(G)^{-1} \bmod p = (-k) \bmod p$.
   - Verify on all `16/16` controls:
     - exact `100.0%` resonance spike $|W(u, -a u)| / (N - 1) = 1.000000$ (and $|W_{\text{full}}(u, -a u)| / N = 1.000000$ when including $k = 0$), exceeding the $\sqrt{N}$ floor by $> 30\sigma$ (and $> 50\sigma$ at `12b` where $\sqrt{N} > 60$),
     - macroscopic `2D` box discrepancy on `K x K` grids (`K in {4, 8, 16}`): $D_K \ge (K - 1)/K^2 - O(1/N) \gg 1/\sqrt{N}$ and $\chi^2 \approx (K - 1) N \gg K^2 - 1$.

3. **Control 1C (Exact Weil–Bombieri Complete Exponential Sums `S(a, 0; E)` & `S(0, b; E)`):**
   - `24` prime-order curves $E(\mathbb{F}_p)$ across `10..13b` (`6` curves each at `10, 11, 12, 13b`) and `64` nonzero frequencies per curve (`1,536` exact $x$-sums and `1,536` exact $y$-sums).
   - For genus $g = 1$ with a single pole at $\mathcal{O}$ ($s = 1$), Grothendieck–Ogg–Shafarevich / Bombieri (1966, Theorem 6) yields exact $L$-function degrees $\deg L = 2g - 2 + s + \deg(h)_\infty$:
     - Hasse trace ($a = b = 0$): $|t_E| \le 2\sqrt{p}$ (`deg L = 2`),
     - Complete $x$-sum ($a \ne 0$, $\deg(x)_\infty = 2$): sharp bound $|S(a, 0; E)| \le 3\sqrt{p}$ (and generic $2 \deg(x)_\infty \sqrt{p} = 4\sqrt{p}$),
     - Complete $y$-sum ($b \ne 0$, $\deg(y)_\infty = 3$): sharp bound $|S(0, b; E)| \le 4\sqrt{p}$ (and generic $2 \deg(y)_\infty \sqrt{p} = 6\sqrt{p}$).
   - We verify `100.0%` compliance with Hasse (`2 sqrt(p)`), sharp Bombieri (`3 sqrt(p)` for $S(a,0)$, `4 sqrt(p)` for $S(0,b)$), and generic Weil–Bombieri (`2 * deg * sqrt(p)`), AND explicitly report how often frequencies lie in `(2, 3] * sqrt(p)` for $S(a,0)$ and `(3, 4] * sqrt(p)` for $S(0,b)$, empirically confirming the exact Swan-conductor $+1$ degree shift on $E \setminus \{\mathcal{O}\}$.

### Panel 2 — Exact `2D` Joint Discrete-Logarithm Graph Weyl Spectrum, Discrepancy & Incomplete Sums (`16` Cold Prime-Order Curves `9..12b`)

Across `16` cold non-CM prime-order curves (`4` each at `9, 10, 11, 12b`, $N \neq p$, exhaustive over all $N - 1$ nonzero points $[k]G$), compare directly against `R = 24` matched uniform random permutations per curve (`384` total null realizations). To account rigorously for the Weierstrass negation involution $x([N - k]G) = x([k]G)$, we evaluate:
- **Full-orbit (`k = 1..N-1`)** against matched negation-symmetric permutations ($\pi(N - k) = \pi(k)$ over the $(N-1)/2$ distinct $x$-coordinates), AND
- **Half-orbit (`k = 1..(N-1)/2`)** where $k \mapsto x([k]G)$ is an exact bijection onto the $(N-1)/2$ distinct $x$-coordinates, compared against unrestricted uniform random bijections!

Metrics:
1. **`2D` Joint Weyl Spectrum `W(u, v)` (`u in 1..32, v in 1..32`, `1,024` pairs/curve = `16,384` exact `2D` sums):**
   - Mean $|W(u, v)| / \sqrt{N - 1}$ (Rayleigh theory: $\sqrt{\pi}/2 = 0.886227$),
   - Normalized `L^2` Parseval energy $\frac{1}{1024}\sum_{u,v} |W(u, v)|^2 / (N - 1)$ (theory: `1.0000`),
   - Extreme peak $\max_{u,v} |W(u, v)| / \sqrt{(N - 1) \ln(1024)}$,
   - Pooled Z-scores comparing the `16`-curve EC mean against the `384`-draw permutation null (`|Z| < 2.0`), plus `0` spikes violating square-root cancellation.
2. **`2D` Grid / Box Discrepancy (`K in {4, 8, 16}`), Star Discrepancy `D_M^*` & Toroidal `2D` Nearest-Neighbor Spacing:**
   - Exact `chi^2` and `L^infty` box discrepancy on `K x K` grids (`K in {4, 8, 16}`) for both full-orbit (vs negation-symmetric null) and half-orbit (vs unrestricted bijection null),
   - Anchored `2D` star discrepancy $D_M^*$ on a `32 x 32` anchor grid and `2D` Erdős–Turán–Koksma Fourier bound from `W(u, v)`,
   - Exact toroidal `2D` nearest-neighbor spacing $\sqrt{H}\, d_{\text{NN}}$ on the half-orbit $[0, 1)^2$ (Poisson theory: `0.5000`), compared via pooled Z-score against matched random bijections (`|Z| < 2.0`).
3. **Kohel–Shparlinski Incomplete Additive Sums & Multiplicative Legendre Sums (`M in {N^0.25, N^0.50, N^0.75}`):**
   - Additive: $S_M(a) = \sum_{k=1}^M e_p(a \, x([k]G))$ for `a in 1..64` (`3,072` sums across `16` curves $\times$ `3` scales): mean $|S_M(a)|/\sqrt{M}$ (Rayleigh `0.8862`) and mean $|S_M(a)|^2 / M$ (`1.0000`) vs matched permutation null (`max |Z| < 2.0`).
   - Multiplicative Legendre: $L_M(c) = \sum_{k=1}^M \left(\frac{x([k]G) - c}{p}\right)$ for `c in 0..63` (`3,072` sums): mean $|L_M(c)|/\sqrt{M}$ (half-normal $\sqrt{2/\pi} = 0.7979$) and mean $L_M(c)^2 / M$ (`1.0000`) vs matched permutation null (`max |Z| < 2.0`).

### Panel 3 — Character-Sum / `2D`-Weyl Peak-Search Floor vs Cold `W = 16` Pollard Rho (`12..20b`)

1. **Live Character-Sum / `2D`-Weyl Peak-Search & Phase-Correlator Attack (`10` curves `10..14b`, `4` targets/curve = `40` EC targets, plus `40` matched linear/Smart control targets):**
   - Given $Q = [k^*]G$ and $M \in \{\lfloor N^{0.25}\rfloor, \lfloor N^{0.50}\rfloor, \lfloor N^{0.75}\rfloor\}$ shifted samples $Q + [j]G$ ($j = 0, \dots, M-1$), test two live attacks:
     - (a) **Frequency-phase correlator** projecting the target incomplete sum onto the strongest curve Weyl frequency $(u^*, v^*)$ (which recovers $k^*$ with `100%` accuracy at $M = 4$ on linear/Smart controls, while on cold $E(\mathbb{F}_p)$ its empirical SNR scales as $\sqrt{M/N}$ and remains $< 1$ at $M = N^{0.25}, N^{0.50}$, giving chance-level recovery!).
     - (b) **Direct candidate-shift correlation** scoring $\hat{k}$ via $|\sum_{j=0}^{M-1} e_p(u(x(Q+[j]G) - x([\hat{k}+j]G)))|$: requires $M = \Omega(1)$ per candidate $\hat{k}$ only when $\hat{k}$ is queried explicitly, forcing $\Omega(N)$ candidate queries (or $\Omega(\sqrt{N})$ via BSGS collision) with zero shortcut from the Weyl spectrum.
2. **Cold `W = 16` Pollard Rho Baseline (`16` curves `12..20b`, `4` targets/curve = `64/64` verified solves):**
   - Verify `64/64` (`100.0%`) exact `[k_rec]G == Q` recovery using a `W = 16` Teske additive walk with Brent cycle detection and `O(1)` memory (`< 2 KiB`), measuring OLS scaling exponent $\alpha_\rho \approx 0.50$ and mean $S_\rho = \text{steps}/\sqrt{N}$.

### Formalization — Zero-Dependency Core Lean 4 (`v4.34.1`)

`lean/WeilExponentialSumDiscrepancy.lean` (zero external dependencies, `>= 65` constructive theorems, `0 sorry`, `0` custom axioms, no `native_decide`, `lake build < 15 s`) formalizing:
1. Exact discrete character orthogonality over any conjugation ring with a primitive root of unity (`∑_{k=0}^{N-1} ω^{mk} = 0` for `ω^m ≠ 1`, `= N` for `ω^m = 1`),
2. Exact `1D` and `2D` Parseval energy conservation (`∑_{v=0}^{N-1} |W(u,v)|^2 = N^2`, `∑_{u=0}^{p-1} ∑_{v=0}^{N-1} |W(u,v)|^2 = p * N^2`),
3. Pigeonhole square-root lower bound (`∃ v, |W(u,v)|^2 ≥ N`) and exact linear-resonance characterization (`|W(u, -a u)|^2 = N^2` for `f(k) = a k + b`, plus resonance exclusivity forcing all off-ridge modes to `0`),
4. Cauchy–Schwarz incomplete-sum variance identity (`E[|S_M|^2] = M` vs deterministic ceiling `M^2`), Weil–Bombieri degree & norm inequalities, `2D` box discrepancy / $\chi^2$ lower bounds for linear diagonal clustering,
5. Exact $\Omega(\sqrt{N})$ signal-to-noise sample-complexity floor: `|W(u,v)|^2 ≤ C^2 N` implies `SNR^2 ≤ C^2 M / N`, forcing `M ≥ (tau^2 / C^2) * N` for single-frequency detection and `B + T ≥ 2 sqrt(N)` under BSGS/birthday collision matching.

## 3. Invalidation & Censoring Rules

- Any failure of exact CM Jacobi trace recovery (`< 24/24`), Gauss–Jacobi product error `>= 1e-8`, linear/Smart resonance `< 0.9999`, or sharp Weil–Bombieri compliance (`< 100%`) invalidates Panel 1.
- Any failure of `[k_rec]G == Q` in Panel 3 (`< 64/64` Pollard rho solves) invalidates Panel 3.
- Any `sorry`, custom `axiom`, or `native_decide` invalidates the Lean 4 formalization.
- Clean-tree `benchrec` wall time must remain `< 20 s` with `commit_dirty: false`.
