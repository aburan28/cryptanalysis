# Protocol: Base-Change Trace-Fiber Lifting (`E(F_p) -> E(F_{p^r})`) & Weil-Descended `F_{p^r} / F_p` Decomposition (`PRIME-BASECHANGE-TRACEFIBER-DESCENT-20261225`)

- **Study ID:** `PRIME-BASECHANGE-TRACEFIBER-DESCENT-20261225`
- **Expspec ID:** `EXP-BCTF-001`
- **Branch:** `research/prime-basechange-tracefiber-descent-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

Weil-descent index calculus (Gaudry 2009, Diem 2011) asymptotically beats Pollard $\rho$ on *genuine non-subfield* extension-field curves $E_{\text{ext}} / \mathbb{F}_{p^r}$ ($r \ge 3$, $j(E_{\text{ext}}) \notin \mathbb{F}_p$), achieving $O(p^{2 - 2/r}) = O(p^{4/3}) < O(p^{3/2})$ at $r = 3$ by decomposing into the $\mathbb{F}_p$-rational abscissa base $V = \{P \in E_{\text{ext}}(\mathbb{F}_{p^r}) : x(P) \in \mathbb{F}_p\}$ via a fixed-degree $O(p^0)$ Weil-descended $S_4$ system.

This study tests the tempting **base-change trace-fiber loophole** for prime-order $E / \mathbb{F}_p$: lift $E$ by base change to $\mathbb{F}_{p^r}$ ($r \in \{2, 3\}$), lift the target $Q \in E(\mathbb{F}_p)$ to the entire $(r-1)$-dimensional Frobenius trace-zero fiber $Q + T_r(E) \subset E(\mathbb{F}_{p^r})$ (where $T_r(E) = \ker(\mathrm{Tr}_r)$ has size $\approx p^{r-1}$ free targets), and attempt Weil-descended decomposition into an extension-field line factor base $\mathcal{F}_{\text{ext}} = \{(c + t \alpha, y) \in E(\mathbb{F}_{p^r}) \setminus E(\mathbb{F}_p) : t \in [1..L]\}$.

We evaluate three questions:

- **Q1 (Exact Trace-Fiber Conservation & Yield Invariance):** Across `24` prime-order $E(\mathbb{F}_p)$ curves (`12..18b`) lifted to $\mathbb{F}_{p^2}$ and $\mathbb{F}_{p^3}$, do the Frobenius trace identities and the exact two-way conservation biconditional
  $$R_1 + \dots + R_m \in Q + T_r(E) \iff \mathrm{Tr}_r(R_1) + \dots + \mathrm{Tr}_r(R_m) = [r]Q \text{ in } E(\mathbb{F}_p)$$
  hold with `100.0%` exactness (`0` counterexamples across `100,000+` `m = 2, 3` tuples), and does the projected base $\mathrm{Tr}_r(\mathcal{F}_{\text{ext}}) \subset E(\mathbb{F}_p)$ offer zero relation-yield advantage (`|Z| < 2.5`) over plain $E(\mathbb{F}_p)$ `x`-interval and random bases (`[pcc:unverified]`)?
- **Q2 (Live `msolve 0.11.0` F4 Weil-Descent Comparison & Matched E2E Pricing):** While genuine non-subfield $E_{\text{ext}} / \mathbb{F}_{p^3}$ (`j notin F_p`, `p in {11, 13, 17, 19}`) solves Weil-descended $S_4$ over $V = \mathbb{F}_p$ in fixed-degree $O(p^0)$ F4 systems, does base-changing $E / \mathbb{F}_p$ into $\mathbb{F}_{p^2}$ / $\mathbb{F}_{p^3}$ (`p in {103, 307, 1009}`, `|B| in {4, 6, 8}`) strictly inflate F4 degree $d_{F4}$ and peak Macaulay matrix cells while preserving `100.0%` solution-set parity with direct $E(\mathbb{F}_p)$ $S_3$ and exhaustive $B^2$? And across `16` matched `12..18b` E2E solves, do `trace_fiber_f2_ic` and `trace_fiber_f3_ic` strictly inflate $\mathbb{F}_p$ field-op cost (`3x–9x`+) over `direct_fp_m2_ic` while remaining strictly behind matched `W = 16` cycle-free Pollard $\rho$ (`[pcc:unverified]`)?
- **Q3 (Machine-Checked Core Lean 4 Formalization):** Can we prove `>= 35` constructive/algebraic theorems in zero-dependency Lean 4 (`v4.34.1`, `0 sorry`, standard axioms only) establishing the Frobenius-trace homomorphism, fixed-point scaling, trace-zero kernel characterization, exact two-way trace-fiber conservation biconditional, $\gcd(r, N) = 1$ scalar invertibility, exact extension order factorizations, and $\Omega(\sqrt{N})$ prime-field barrier preservation (`[pcc:unverified]`)?

## 2. Panel 1: Exact $\mathbb{F}_{p^2}$ & $\mathbb{F}_{p^3}$ Base-Change Trace-Fiber Construction & Conservation (`24` Curves, `12..18b`)

### 2.1 Curve Corpus (`24` Prime-Order Curves)
Deterministic selection from `SEEDS.json` over primes $p \equiv 1 \pmod 3$ across bit-lengths $b \in \{12, 13, 14, 15, 16, 17, 18\}$ with strictly prime group order $N = \#E(\mathbb{F}_p)$ (cofactor $h = 1$, so $\gcd(2, N) = \gcd(3, N) = 1$):
- **`generic` (`16` curves):** $E: y^2 = x^3 + A x + B$ with $j(E) \notin \{0, 1728\}$ (`12b: 3, 13b: 3, 14b: 3, 15b: 3, 16b: 2, 17b: 1, 18b: 1`).
- **`j = 0` (`8` curves):** $E: y^2 = x^3 + B$ with $j(E) = 0$ (`12b: 1, 13b: 1, 14b: 1, 15b: 1, 16b: 2, 17b: 1, 18b: 1`).

### 2.2 Exact Tower Arithmetic & Frobenius Trace Identities
For each prime $p \equiv 1 \pmod 3$:
- $\mathbb{F}_{p^2} = \mathbb{F}_p[u]/(u^2 - d)$ with smallest quadratic non-residue $d \in \mathbb{F}_p^*$, exact Frobenius $\pi(a_0 + a_1 u) = a_0 - a_1 u$.
- $\mathbb{F}_{p^3} = \mathbb{F}_p[v]/(v^3 - c)$ with smallest cubic non-residue $c \in \mathbb{F}_p^*$, exact Frobenius $\pi(a_0 + a_1 v + a_2 v^2) = a_0 + \omega a_1 v + \omega^2 a_2 v^2$ where $\omega = c^{(p-1)/3} \in \mathbb{F}_p^*$ is a primitive cube root of unity.
- On `500` deterministic random points per curve in each extension (`12,000` points in $E(\mathbb{F}_{p^2})$ and `12,000` points in $E(\mathbb{F}_{p^3})$, `24,000` total):
  1. $\mathrm{Tr}_r(R) = \sum_{j=0}^{r-1} \pi^j(R) \in E(\mathbb{F}_p)$ (zero non-base coordinates and satisfies $E/\mathbb{F}_p$).
  2. $\mathrm{Tr}_r(R_1 + R_2) = \mathrm{Tr}_r(R_1) + \mathrm{Tr}_r(R_2)$ (homomorphism).
  3. $\mathrm{Tr}_r(P) = [r]P$ for all $P \in E(\mathbb{F}_p)$.
  4. For every $Z = R - \pi(R) \in T_r(E)$: $\mathrm{Tr}_r(Z) = \mathcal{O}$ AND $[|T_r(E)|]Z = \mathcal{O}$, where $|T_2(E)| = \#E^d(\mathbb{F}_p) = p + 1 + t_E$ (independently checked by exact point counting of the quadratic twist $E^d(\mathbb{F}_p)$ on all `24` curves `[pcc:unverified]`) and $|T_3(E)| = p^2 - p + 1 + (p + 1) t_E + t_E^2$ (`t_E = p + 1 - N`).

### 2.3 Two-Way Trace-Fiber Conservation (`> 100,000` Tuples) & Projected Yield Comparison
- For each curve and $r \in \{2, 3\}$, construct the extension-field line factor base $\mathcal{F}_{\text{ext}}^{(r)} = \{ (c_{\text{line}} + t \alpha, y_t) \in E(\mathbb{F}_{p^r}) \setminus E(\mathbb{F}_p) : t \in [1..L] \}$ of size `64` (`alpha = u` for `r = 2`, `alpha = v` for `r = 3`, canonical `y_t` sign).
- Check the exact two-way biconditional
  $$\mathrm{lhs}(R_1, \dots, R_m; Q) := \big(\mathrm{Tr}_r((R_1 + \dots + R_m) - Q) = \mathcal{O}\big) \iff \mathrm{rhs}(R_1, \dots, R_m; Q) := \big(\mathrm{Tr}_r(R_1) + \dots + \mathrm{Tr}_r(R_m) = [r]Q\big)$$
  across all `2,080` unordered `m = 2` pairs (`99,840` pairs across `24` curves $\times 2$ degrees) and `2,500` deterministic `m = 3` triples (`120,000` triples across `24` curves $\times 2$ degrees; **`219,840` total tuples**), evaluated against `4` targets per `(curve, r)` (`2` planted-hit targets + `2` scalar-blind random targets) to verify both TRUE-TRUE and FALSE-FALSE arms with `0` counterexamples.
- **Projected Relation-Yield Parity:** With matched factor-base size $B = 96$ (`12..15b`) and $B = 192$ (`16..18b`) and `256` scalar-blind random targets per curve, compare exact `m = 2` relation counts (`\pm P_i \pm P_j = T_s`) across four equal-size $E(\mathbb{F}_p)$ bases: `proj_tr2_line`, `proj_tr3_line`, `fp_interval_x`, and `fp_random`, computing exact pooled Poisson Z-scores (`|Z| < 2.5` expected).

## 3. Panel 2: Live `msolve 0.11.0` F4 Weil-Descent Comparison & E2E Solves (`12..18b`)

### 3.1 Positive Control: Genuine Non-Subfield $E_{\text{ext}} / \mathbb{F}_{p^3}$ (`p in {11, 13, 17, 19}`)
- For each prime $p \in \{11, 13, 17, 19\}$, construct a genuine non-subfield curve $E_{\text{ext}} / \mathbb{F}_{p^3}: y^2 = x^3 + A x + B$ (`A, B in F_{p^3}`, explicitly verifying $j(E_{\text{ext}}) \notin \mathbb{F}_p$).
- Enumerate $V = \{ P \in E_{\text{ext}}(\mathbb{F}_{p^3}) : x(P) \in \mathbb{F}_p \}$ (`|V| ~ p/2 = Theta(|E_ext|^{1/3})`).
- Across `3` targets $Q \in E_{\text{ext}}(\mathbb{F}_{p^3})$ per prime (`12` live `msolve 0.11.0` solves), expand the symmetrized 4th Semaev polynomial $S_4(e_1, e_2, e_3; x_Q) = 0$ over the $\mathbb{F}_p$-basis $\{1, v, v^2\}$ into `3` degree-`4` equations in `3` $\mathbb{F}_p$-variables $(e_1, e_2, e_3)$.
- Solve live via `msolve 0.11.0 -v 2`, factor $T^3 - e_1 T^2 + e_2 T - e_3$ over $\mathbb{F}_p$, verify `100.0%` exact solution-set parity against exhaustive $V^3$ search, and verify constant $O(p^0)$ F4 degree $d_{F4}$ and peak Macaulay matrix dimensions across `p in {11, 13, 17, 19}`.

### 3.2 Base-Changed $E / \mathbb{F}_p$ in $\mathbb{F}_{p^2}$ & $\mathbb{F}_{p^3}$ (`msolve 0.11.0`, `p in {103, 307, 1009}`, `|B| in {4, 6, 8}`)
- On `3` prime-order curves $E / \mathbb{F}_p$ (`p in {103, 307, 1009}`, all $p \equiv 1 \pmod 3$) and factor-base sizes `|B| in {4, 6, 8}` (`9` cells):
  1. **Base-changed $\mathbb{F}_{p^2}$ free-fiber Weil descent (`4` vars `w0, w1, t1, t2`, `5` eqs):** $f_B(t_1) = 0$, $f_B(t_2) = 0$, the `1`- and `u`-components of $S_3(c + t_1 u, c + t_2 u, w_0 + w_1 u) = 0$, and the exact pole-free trace-fiber equation $F_{\text{fiber}}(w_0, w_1) = S_3(w_0 + w_1 u, w_0 - w_1 u, x([2]Q)) = 0$.
  2. **Direct $E(\mathbb{F}_p)$ `S_3` on $\mathrm{Tr}_2(\mathcal{F}_{\text{ext}}^{(2)})$ (`2` vars `x1, x2`, `3` eqs):** $g_B(x_1) = 0$, $g_B(x_2) = 0$, $S_3(x_1, x_2, x([2]Q)) = 0$.
  3. **Base-changed $\mathbb{F}_{p^3}$ oracle-shifted Weil descent (`2` vars `t1, t2`, `5` eqs):** Given a genuine trace-zero shift $Z_0 \in T_3(E)$ so $R_a + R_b = Q + Z_0$, split $S_3(c + t_1 v, c + t_2 v, x(Q + Z_0)) = 0$ into `3` $\mathbb{F}_p$-equations alongside $f_B(t_1) = f_B(t_2) = 0$ (measuring inflation even BEFORE freeing the 2D fiber $T_3(E)$, whose trace constraint $S_4(e_1(w), e_2(w), e_3(w); x([3]Q)) = 0$ has degree `12` in `w0, w1, w2`).
- Verify `100.0%` exact solution-set parity of every `msolve` solve against exhaustive $B^2$ enumeration, and measure exact $d_{F4}$ and peak Macaulay cell inflation (`cells(ext_f2) / cells(direct_fp)`).

### 3.3 Matched E2E Solves (`12..18b`, `16` Prime-Order Curves)
- Across `16` prime-order curves from Panel 1 (`12b: 3, 13b: 3, 14b: 2, 15b: 2, 16b: 2, 17b: 2, 18b: 2`), run `4` matched scalar-blind E2E ECDLP solvers (`64` full solves total):
  1. `pollard_rho_w16`: matched `W = 16` cycle-free Teske walk with Brent cycle detection.
  2. `direct_fp_m2_ic`: direct $E(\mathbb{F}_p)$ `m = 2` pair-table IC (`B = ceil(1.2 * N^{1/3})`, `B + 6` relations, exact mod-$N$ Gaussian elimination).
  3. `trace_fiber_f2_ic`: $E(\mathbb{F}_{p^2})$ line-base trace-fiber `m = 2` IC (exact $E(\mathbb{F}_{p^2})$ pair arithmetic, explicit $Z \in T_2(E)$ verification, mod-$N$ linear algebra recovering $[2]Q \mapsto k_{\text{rec}}$).
  4. `trace_fiber_f3_ic`: $E(\mathbb{F}_{p^3})$ line-base trace-fiber `m = 2` IC (exact $E(\mathbb{F}_{p^3})$ pair arithmetic, explicit $Z \in T_3(E)$ verification, mod-$N$ linear algebra recovering $[3]Q \mapsto k_{\text{rec}}$).
- Verify `64/64` (`100.0%`) exact `[k_rec]G == Q` recovery and track exact group ops, $\mathbb{F}_p$ multiplications (`fp_muls`), $\mathbb{F}_p$ inversions (`fp_invs`), and total weighted field ops (`fp_ops = fp_muls + 10 * fp_invs`).

## 4. Panel 3: Zero-Dependency Lean 4 Formalization

File: `lean/BaseChangeTraceFiber.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms only (`#print axioms` verified `[pcc:unverified]`). Proves `>= 35` theorems covering Frobenius-trace homomorphism, fixed-point scaling, trace-zero kernel characterization, exact two-way trace-fiber conservation biconditional, fiber solution-set invariance, $\gcd(r, N) = 1$ scalar invertibility, exact $r \in \{2, 3\}$ order factorizations, and $\Omega(\sqrt{N})$ barrier preservation (`[pcc:unverified]`).

## 5. Invalidating & Censoring Conditions
- Any trace-identity failure or trace-fiber conservation counterexample invalidates Panel 1.
- Any `msolve` solution-set parity mismatch vs exhaustive search (`V^3` or `B^2`) invalidates Panel 2.
- Any unverified E2E solve (`[k_rec]G != Q`) invalidates Panel 2C.
- Any `sorry`, custom axiom, or build failure invalidates Panel 3.
