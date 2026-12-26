# Protocol: 2-Descent / $E(\mathbb{F}_p)/2E(\mathbb{F}_p)$ Kummer Homomorphisms, Char-0 Quartic Homogeneous Spaces, Exact Algebraic Point-Halving Chains, and Odd-Prime $\operatorname{LSB}(k)$ Indistinguishability (`PRIME-TWO-DESCENT-KUMMER-HALVING-TREE-20261225`)

- **Study ID:** `PRIME-TWO-DESCENT-KUMMER-HALVING-TREE-20261225`
- **Expspec ID:** `EXP-PTDKH-001`
- **Branch:** `research/prime-two-descent-kummer-halving-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, timing, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

In arithmetic geometry over $\mathbb{Q}$, $2$-descent maps $E(\mathbb{Q})/2E(\mathbb{Q})$ via the Kummer homomorphism $\delta(P) = x(P) - e_1 \bmod (\mathbb{Q}^*)^2$ onto quartic $2$-covering homogeneous spaces $C_d: w^2 = d u^4 + A u^2 + B/d$, achieving $2\times$–$4\times$ logarithmic height compression on rational Mordell--Weil points `[pcc:unverified]`. Similarly, over $\mathbb{F}_p$ when $2^e \mid \#E(\mathbb{F}_p)$ with an $\mathbb{F}_p$-rational $2$-torsion point $(e_1, 0)$, the exact same Legendre Kummer map $\delta(P) = \left(\frac{x(P) - e_1}{p}\right)$ extracts $\operatorname{LSB}(k) = k \bmod 2$ in $O(1)$ time (`1.000000` bit of mutual information `[pcc:unverified]`) and iterates with algebraic point halving to extract all $e$ low bits $k \bmod 2^e$ in $O(e)$ steps, yielding a live $\sim 2^{e/2}\times$ ECDLP speedup over generic Pollard $\rho$ `[pcc:unverified]`.

We rigorously audit whether **any** component of $2$-descent, Kummer homomorphisms, quartic covering spaces, or exact coordinate-only algebraic point-halving chains $Q_j = \operatorname{half}^j(Q)$ (solving the exact Weierstrass halving quartic $H_P(x) = 0 \bmod p$ with zero knowledge of $N$ or $k$) transfers any $\operatorname{LSB}(k)$ leakage or sub-$\rho$ speedup to cold prime-order $E(\mathbb{F}_p)$ (`#E(F_p) = N` odd prime):

- **Q1 (Live Positive Control A — Even-Order `2^e | #E(F_p)` Kummer Homomorphism & `2^e`-Sylow Halving Pohlig--Hellman, `12b..20b`):** On `18` deterministic cyclic even-order curves with `2^e | #E(F_p)` (`e in {1, 2, 3, 4, 5, 6}`, `3` curves per `e`, `E(F_p)[2] = {O, (e_1, 0)}`, plus `2` full-`2`-torsion `Z/2 x Z/2` multiplicity controls), does $\delta(P) = \left(\frac{x(P) - e_1}{p}\right)$ achieve `100.0%` homomorphism accuracy (`3,600` pairs), `100.0%` `O(1)` `LSB(k)` extraction (`9,000` targets, `MI = 1.000000` bit), exact `0`/`2` (and `0`/`4`) halving multiplicity, and `100.0%` verified live `2^e`-Sylow halving Pohlig--Hellman recovery (`72/72` solves) beating matched `<-1>`-rho by `~2^{e/2}x` `[pcc:unverified]`?
- **Q2 (Live Positive Control B — Exact Char-0 `2`-Descent Quartic Homogeneous Space Height Compression on `E(Q)`):** On `12` explicit rational curves $E/\mathbb{Q}: y^2 = x(x^2 + A x + B)$ with nontrivial rational points $(u, w)$ on $C_d: w^2 = d u^4 + A u^2 + B/d$, do exact arbitrary-precision maps $\pi_d(u, w) = (d u^2, d u w) \in E(\mathbb{Q})$, $\phi(\pi_d(u, w)) \in E'(\mathbb{Q})$, and $[2]\pi_d(u, w) \in E(\mathbb{Q})$ hold at `100.0%` with exact logarithmic height compression $h(x(P))/h(u) \approx 2\times$ and $h(X(\phi(P)))/h(u) \approx 4\times$ (and $h(x([2]P))/h(x(P)) \approx 4\times$), while reduction modulo primes `16..20b` collapses modular coordinate size to uniform `~1.00x` `[pcc:unverified]`?
- **Q3 (Core Cold Prime-Field `E(F_p)` Audit — Odd-Prime `E(F_p)/2E(F_p) = {0}` Collapse, Exact Algebraic Point-Halving Oracle, & Multi-Step Chain Leakage, `12b..20b`):** On `36` deterministic prime-order curves (`4` each at `12..20b`), (i) do `36/36` curves have `0` $\mathbb{F}_p$-rational `2`-torsion points (`x^3 + A x + B` irreducible mod `p`), (ii) does the coordinate-only Cantor--Zassenhaus halving quartic solver `half(P)` (using zero knowledge of `N` or `k`) achieve `10,800/10,800` (`100.0%`) exact `[2]half(P) == P` with `1` unique $\mathbb{F}_p$-rational half and `0` remaining-cubic roots, and (iii) across `18,000` cold targets and `16`-step iterated halving chains (`288,000` verified halvings), do all `6` chain observables yield `MI_bc ~ 0.0000` bits, `AUC in [0.49, 0.51]`, and `max |Z| < 2.5` against `LSB(k)`, `k mod 4`, `k mod 8`, and `MSB(k)` `[pcc:unverified]`?
- **Q4 (End-to-End Live ECDLP Benchmarks, `12b..18b`):** Across `16` prime-order curves (`4` each at `12, 14, 16, 18b`, `64` cold targets per arm, `192` prime-order solves + `144` even-order control solves = `336` verified `[k_rec]G == Q` solves), how do `halving_step_rho` (mixing `half(P)` steps into Pollard rho) and `halving_chain_bsgs` (`O(sqrt(N))` ops & RAM) compare to matched cold `<-1>`-rho (`W = 16`) in `group_ops`, `fmul`, wall-clock `ns`, and OLS scaling slopes $\alpha_{\text{gops}}, \alpha_{\text{fmul}}$, contrasted against the live `even_order_kummer_2sylow_ph_control` (`~2^{e/2}x` speedup) `[pcc:unverified]`?
- **Q5 (Zero-Dependency Core Lean 4 Formalization):** Can odd-order `[2]`-bijection, triviality of `E(F_p)/2E(F_p)`, `Hom(Z/NZ, Z/2Z) = {0}`, the even-vs-odd parity dichotomy ruling out any `Z/NZ`-invariant `LSB(k)` oracle, the exact Weierstrass doubling & halving quartic polynomial identity, the collinearity Kummer homomorphism identity, the exact char-0 `2`-descent covering identity `C_d -> E -> E'`, and `Omega(sqrt(N))` invariance of halving-step walks be certified in pure core Lean 4 (`v4.34.1`, `>= 80` constructive `0-sorry` theorems, zero external deps, `< 15 s` build) `[pcc:unverified]`?

## 2. Panel 1: Live Positive Control A — Even-Order `2^e | #E(F_p)` Kummer Map & `2^e`-Sylow Halving Pohlig--Hellman (`12b..20b`)

- **Corpus (`18` cyclic even-order curves + `2` full-`2`-torsion controls):** Deterministic search from `SEEDS.json` (`panel1_even_curve_gen`) for short Weierstrass curves $E/\mathbb{F}_p: y^2 = x^3 + A x + B$ having exactly one $\mathbb{F}_p$-rational root $e_1$ of $x^3 + A x + B \equiv 0 \pmod p$ (so $E(\mathbb{F}_p)[2] = \{\mathcal{O}, T\}$ with $T = (e_1, 0)$) and exact group order $N = 2^e \cdot r$ with $r$ an odd prime, across $e \in \{1, 2, 3, 4, 5, 6\}$ (`3` curves per $e$, spanning `12..20b` `[pcc:unverified]`). Additionally generate `2` curves with full $\mathbb{F}_p$-rational `2`-torsion $E(\mathbb{F}_p)[2] \cong \mathbb{Z}/2\mathbb{Z} \times \mathbb{Z}/2\mathbb{Z}$ (`3` distinct roots of $x^3 + A x + B$ mod $p$) to verify `0` vs `4` halving multiplicity.
- **Exact Kummer Map:** Define $\delta(\mathcal{O}) = +1$, $\delta(T) = \left(\frac{3 e_1^2 + A}{p}\right)$, and $\delta(P) = \left(\frac{x(P) - e_1}{p}\right)$ for $P \notin \{\mathcal{O}, T\}$. Verify:
  1. Homomorphism identity $\delta(P + Q) = \delta(P)\delta(Q)$ across `200` pairs per curve (`3,600` pairs total `[pcc:unverified]`).
  2. Exact $O(1)$ `LSB(k)` extraction: for `500` targets $Q = [k]G$ per curve (`9,000` total `[pcc:unverified]`), $(\delta(Q) == -1) \iff (k \bmod 2 == 1)$ with `100.0%` accuracy and exact `MI = 1.000000` bit.
  3. Halving multiplicity contrast: across `100` random points per cyclic curve (`1,800` queries), verify `delta(P) = -1` implies `0` $\mathbb{F}_p$-halves while `delta(P) = +1` implies exactly `2` $\mathbb{F}_p$-halves; on the `2` full-`2`-torsion controls (`200` queries), verify `0` or `4` $\mathbb{F}_p$-halves `[pcc:unverified]`.
- **Live `2^e`-Sylow Halving Pohlig--Hellman vs Matched `<-1>`-Rho:** On `4` cold targets per curve (`72` solves per arm = `144` verified solves `[pcc:unverified]`):
  - Iteratively extract bit $b_j = (\delta(Q_j) == -1)$ for $j = 0, \dots, e-1$, subtract $[b_j]G$, and apply coordinate-only algebraic halving `half(Q_j - [b_j]G)` (choosing either rational half; the $2$-torsion ambiguity $2^{e-1-j} r$ is even for all $j < e$, leaving $\delta(Q_{j+1})$ invariant!).
  - After recovering $k_0 = k \bmod 2^e$ in $O(e)$ steps, solve $Q - [k_0]G = [k_{\text{high}}]([2^e]G)$ in the odd-prime subgroup of order $r = N/2^e$ via matched `W = 16` `<-1>`-rho, verifying $[k_{\text{rec}}]G == Q$ on `72/72` targets and measuring `group_ops` speedup vs matched `<-1>`-rho on the full group `<G>` (`~2^{e/2}x` `[pcc:unverified]`).

## 3. Panel 2: Live Positive Control B — Exact Char-0 `2`-Descent Quartic Homogeneous Space (`C_d`) Height Compression on `E(Q)`

- Construct `12` explicit rational elliptic curves $E/\mathbb{Q}: y^2 = x(x^2 + A x + B)$ (`B = d c`, $\Delta \ne 0$) equipped with nontrivial coprime rational points $u = U/V \in \mathbb{Q}$ ($\gcd(U, V) = 1$, $\max(|U|, |V|) \ge 5$) and $w = W/V^2 \in \mathbb{Q}$ on the $2$-descent quartic $C_d: w^2 = d u^4 + A u^2 + c$ (spanning both square and non-square $d$ and classical congruent-number / Mordell curves `[pcc:unverified]`).
- Using exact zero-dependency arbitrary-precision `BigInt` rational arithmetic (zero floating-point rounding), verify `12/12` (`100.0%`) exact membership of:
  1. $P = \pi_d(u, w) = (d u^2, d u w) \in E(\mathbb{Q})$,
  2. $P' = \phi(P) = (w^2/u^2,\; w(d^2 u^4 - B)/(d u^3)) \in E'(\mathbb{Q}): Y^2 = X(X^2 - 2 A X + A^2 - 4 B)$,
  3. $P_2 = [2]P \in E(\mathbb{Q})$.
- Measure exact logarithmic naive heights $h(p/q) = \ln \max(|p|, |q|)$ (reduced fractions) and ratios $h(x(P))/h(u) \approx 2\times$, $h(X(P'))/h(u) \approx 4\times$, and $h(x(P_2))/h(x(P)) \approx 4\times$ `[pcc:unverified]`.
- Contrast by reducing each `(u, P, P', P_2)` modulo `12` deterministic good-reduction primes (`16..20b`), measuring the modular coordinate-bit ratio $\log_2(x \bmod p) / \log_2(u \bmod p) \approx 1.00\times$ (complete erasure of Archimedean height compression `[pcc:unverified]`).

## 4. Panel 3: Core Cold Prime-Field `E(F_p)` Audit (`36` Prime-Order Curves, `12b..20b`)

- **Corpus (`36` curves):** `4` prime-order curves $E(\mathbb{F}_p): y^2 = x^3 + A x + B$ (`N = #E(F_p)` odd prime) at each bit-length $b \in \{12, 13, 14, 15, 16, 17, 18, 19, 20\}$ (`panel3_prime_curve_gen` `[pcc:unverified]`).
- **3A (Irreducibility & Kummer Triviality):** Verify `0/36` curves have any $\mathbb{F}_p$-root of $x^3 + A x + B$ via exact polynomial $\gcd(x^p - x, x^3 + A x + B) == 1$ in $\mathbb{F}_p[x]$ (so $E(\mathbb{F}_p)[2] = \{\mathcal{O}\}$ and $E(\mathbb{F}_p)/2E(\mathbb{F}_p) = \{0\}$ `[pcc:unverified]`).
- **3B (Live Coordinate-Only Algebraic Point-Halving Oracle `half(P)`):**
  - Given ONLY `(A, B, p)` and affine `P = (x_P, y_P)` (strictly NO knowledge of `N` or `k`), form the exact Weierstrass halving quartic:
    $$H_P(x) = x^4 - 4 x_P x^3 - 2 A x^2 - (8 B + 4 A x_P) x + (A^2 - 4 B x_P) \equiv 0 \pmod p.$$
  - Factor $H_P(x)$ over $\mathbb{F}_p$ via zero-dep Cantor--Zassenhaus ($\gcd(x^p - x \bmod H_P, H_P)$ + randomized quadratic-residue splitting), recover $y_R$ via Tonelli--Shanks, and select the sign satisfying $[2](x_R, y_R) == P$.
  - Across `300` queries per curve (`10,800` halvings `[pcc:unverified]`), verify `10,800/10,800` (`100.0%`) exact `[2]half(P) == P`, `10,800/10,800` unique `1` $\mathbb{F}_p$-rational halving point, and `0/10,800` roots of the remaining cubic factor $H_P(x)/(x - x_{R})$.
- **3C (Multi-Step Halving Chain Statistical Leakage Audit, `j = 1..16`):**
  - Across all `36` prime-order curves, draw `500` cold targets $Q = [k]G$ per curve (`18,000` cold targets `[pcc:unverified]`) and iterate $Q_j = \operatorname{half}(Q_{j-1})$ for $j = 1, \dots, 16$ (`288,000` verified halving steps `[pcc:unverified]`).
  - Test `6` halving-chain observables:
    1. `x_q1_parity`: $x(Q_1) \bmod 2$,
    2. `legendre_x_q1`: $\left(\frac{x(Q_1)}{p}\right) \in \{0, 1\}$,
    3. `y_q1_half_range`: $\mathbb{I}[y(Q_1) < p/2]$,
    4. `rem_cubic_root_count`: number of $\mathbb{F}_p$-roots of $H_Q(x)/(x - x(Q_1))$,
    5. `quartic_disc_leg`: $\left(\frac{\operatorname{Disc}(H_Q)}{p}\right) \in \{0, 1\}$,
    6. `chain_parity_8`: 8-bit parity sequence $(x(Q_1)\bmod 2, \dots, x(Q_8)\bmod 2)$ (and 16-bit chain parity XOR / per-step `j=1..16` bit checks),
  - Against `4` secret-scalar targets: `LSB(k) = k mod 2`, `k mod 4`, `k mod 8`, and `MSB(k) = I[k >= N/2]`.
  - Compute Miller--Madow bias-corrected mutual information $\operatorname{MI}_{\text{bc}}$ (bits), binary ROC $\operatorname{AUC}$ (on `LSB(k)` and `MSB(k)`), and standardized $Z$-statistics, contrasting against `MI = 1.000000` bit on the Panel 1 even-order Kummer control `[pcc:unverified]`.

## 5. Panel 4: End-to-End Live ECDLP Benchmarks (`12b..18b`, `100%` Verified `[k_rec]G == Q`)

- Select `16` prime-order curves (`4` each at `b in {12, 14, 16, 18}`) with `4` cold targets per curve (`64` solves per arm = `192` prime-order solves `[pcc:unverified]`):
  1. `neg_rho_w16`: Matched cold $\langle -1 \rangle$-Pollard $\rho$ (`W = 16` Teske adding walk on $\{P, -P\}$ using Jacobian EC addition, Brent cycle detection + deterministic restart on degenerate collision).
  2. `halving_step_rho`: Pollard walk on $\{P, -P\}$ mixing `50%` coordinate-only `half(P)` steps (`8/16` partitions) and `50%` Teske adding steps (`8/16` partitions), tracking exact `group_ops`, `fmul`, and `wall_ns`.
  3. `halving_chain_bsgs`: Baby-step table of $m = \lceil \sqrt{N/2} \rceil$ negation-canonical points $\{[j]G : 0 \le j < m\}$ (`O(sqrt(N))` ops & RAM) paired with coordinate-only giant steps $Q_t = \operatorname{half}^t(Q)$ (shifting $Q \leftarrow Q + G$ if $\operatorname{ord}_N(2)$ cycles before hitting the table).
- Alongside the `144` even-order solves from Panel 1 (`72` `even_order_kummer_2sylow_ph_control` + `72` matched `neg_rho_w16`), verify `336/336` (`100.0%`) `[k_rec]G == Q`, and compute OLS log-log scaling slopes $\alpha_{\text{gops}}$ and $\alpha_{\text{fmul}}$ with 95% confidence intervals `[pcc:unverified]`.

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization

- File: `lean/PrimeTwoDescentKummerHalving.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 80` constructive `0-sorry` theorems, standard axioms only (`#print axioms` verified), `< 15 s` `lake build` `[pcc:unverified]`.
- Covers: odd-order `[2]`-bijection and triviality of `E(F_p)/2E(F_p)` & `Hom(Z/NZ, Z/2Z) = {0}`; even-vs-odd parity dichotomy proving non-existence of any `Z/NZ`-invariant `LSB(k)` oracle; exact algebraic Weierstrass doubling & halving quartic polynomial derivation; collinearity Kummer homomorphism identity `(x_P - e_1)(x_Q - e_1)(x_R - e_1) = (m e_1 + b)^2`; exact char-0 `2`-descent covering identity `C_d -> E -> E'`; and `Omega(sqrt(N))` invariance + `fmul` overhead dominance of halving-step walks `[pcc:unverified]`.

## 7. Invalidating & Censoring Conditions

- Any failure of the Panel 1 Kummer homomorphism (`< 100%`), `LSB(k)` extraction (`< 100%`), or `2^e`-Sylow halving Pohlig--Hellman verification (`< 72/72`) invalidates Positive Control A.
- Any failure of the Panel 2 exact `BigInt` char-0 covering maps `pi_d`, `phi`, or `[2]` (`< 12/12`) invalidates Positive Control B.
- Any prime-order curve having rational `2`-torsion, any halving oracle failure (`[2]half(P) != P`), or any unverified ECDLP solve (`[k_rec]G != Q`) invalidates Panels 3–4.
- Any `sorry`, custom axiom, `< 80` theorems, or `lake build` failure invalidates Panel 5.
