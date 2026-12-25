# Frozen Protocol — Matched `|V| = 64` Vélu / Chained-`xDBL` F4 Wall & `ENC-0.2` `w > 0` Distinguished-Point Collector

- **Experiment ID:** `B5-A5-VELU-V64-AND-CHAINED-XDBL-20261221`
- **Branch:** `research/prime-b5-velu-v64-20261221`
- **Directory:** `research/prime_field_b5_velu_v64_20261221/`
- **Frozen:** `2026-12-21` (Commit 1, prior to any Rust/Lean implementation or timed measurement)
- **Seeds manifest:** [`SEEDS.json`](SEEDS.json) (`experiment-seeds/v1`)
- **Predictions & Falsifiers:** [`PREDICTIONS.md`](PREDICTIONS.md)

**Standing.** Public synthetic prime-field fixtures only. Every empirical number, ratio, slope, count, or prior-study reference in this document and its companion report is an unverified assertion tagged `[pcc:unverified]`. Zero `PCC-*` ledger identifiers are minted on this branch.

---

## 1. Scientific Question & Unification Scope

This protocol executes two coupled, pre-registered tests unifying three open prime-field ECDLP index-calculus questions:

1. **Arm 1 (`B5` + `LEAD-SYN-S2` + `IDEA-20261109-42f44f`):** Prior `B5` characterisation established that ordinary short-Weierstrass curves with rational $8$-torsion ($E[8] \subset E(\mathbb{F}_p)$, $64 \mid \#E(\mathbb{F}_p)$) admit non-degenerate $6$-step shifted Vélu $2$-isogeny chains yielding fully $\mathbb{F}_p$-rational shifted cosets $V \subset x(E(\mathbb{F}_p))$ of exact cardinality $|V| = 2^k$ across $k \in \{3, 4, 5, 6\}$ ($|V| \in \{8, 16, 32, 64\}$) [pcc:unverified]. Does presenting factor-base membership via the quadratic Vélu chain (`velu_chain`) or the chained $x$-doubling ladder (`xdbl_chain`) lower the F4 log-column growth slope by `> 15%` relative to the multiplicative squaring tower (`squaring_chain`) and unstructured random split polynomial (`random_split_poly`) across $k = 3..6$ on Semaev `S_3` ($m = 2$) and $k = 3..5$ on Semaev `S_4` ($m = 3$)?
2. **Arm 2 (`A5` — `ENC-0.2` pushed to `w > 0` DP bit-weight):** Prior `ENC-0.2` measurements at $w = 0$ exhibited a `29x–94x` operational gap above matched Pollard $\rho$ across toy prime-order curves [pcc:unverified]. Does introducing a non-zero distinguished-point bit-weight $w \in \{2, 4, 6\}$ move total priced $\mathbb{F}_p$ operations below `1.0x` matched distinguished-point Pollard $\rho$ across $20$-, $22$-, and $24$-bit prime-order curves, or does the $(1 / 2^w)$ sampling factor cancel against batch/segment amortization so the gap remains $\gg 1.0\times$ invariant of $w$?

---

## 2. Arm 1 — Matched 5-Presentation F4 Wall Comparison

### 2.1 Curves & Verified 6-Step Vélu Cosets

Frozen in [`SEEDS.json`](SEEDS.json) (`arm1_instances`):

1. **`V1_131713`:** $p_1 = 131713$ ($p_1 - 1 = 64 \times 2058$), $E_1: y^2 = x^3 + 6 x + 131706$, $2$-torsion shift $x_0 = 1$, $\#E_1(\mathbb{F}_{p_1}) = 131776 = 2^7 \cdot 3^2 \cdot 11 \cdot 79$ ($j \notin \{0, 1728\}$), seed abscissa $x_{\text{seed}} = 2$, coset targets $c_3 = 7645$, $c_4 = 73331$, $c_5 = 9307$, $c_6 = 55728$ [pcc:unverified].
2. **`V2_65537`:** $p_2 = 65537$ ($p_2 - 1 = 2^{16} = 64 \times 1024$), $E_2: y^2 = x^3 + 61594 x + 34758$, $2$-torsion shift $x_0 = 50275$, $\#E_2(\mathbb{F}_{p_2}) = 65344 = 2^6 \cdot 1021$ ($j \notin \{0, 1728\}$), seed abscissa $x_{\text{seed}} = 4$, coset targets $c_3 = 20083$, $c_4 = 46029$, $c_5 = 19889$, $c_6 = 49902$ [pcc:unverified].

Both primes satisfy $64 \mid (p - 1)$ and $64 \mid \#E(\mathbb{F}_p)$, ensuring both $\mu_{64} \subset \mathbb{F}_p^\times$ and $E[8] \subset E(\mathbb{F}_p)$ exist over the base field without extension [pcc:unverified].

### 2.2 Semaev Decomposition Systems (`S_3` and `S_4`)

- **`S_3` ($m = 2$, $k \in \{3, 4, 5, 6\}$, $|V| \in \{8, 16, 32, 64\}$):** For target abscissa $x_R \in \mathbb{F}_p$, base variables $(x_1, x_2)$ satisfy the degree-$4$ bidegree-$(2,2)$ third summation polynomial:
  $$S_3(x_1, x_2, x_R) = (x_1 - x_2)^2 x_R^2 - 2\big((x_1 + x_2)(x_1 x_2 + a) + 2 b\big) x_R + (x_1 x_2 - a)^2 - 4 b (x_1 + x_2) = 0.$$
- **`S_4` ($m = 3$, $k \in \{3, 4, 5\}$, $|V| \in \{8, 16, 32\}$):** Chained internal-node presentation with internal abscissa $w$ and base variables $(x_1, x_2, x_3)$:
  $$S_3(x_1, x_2, w) = 0, \qquad S_3(w, x_3, x_R) = 0.$$
  Variable ordering in `msolve` (degrevlex / DRL): `(x_1, ..., x_m)` (preceded by `w` when $m = 3$), followed by summand-by-summand auxiliary chain variables in ascending step order.

### 2.3 The Five Algebraic Presentations

Let $A_0 = 3 x_0 \bmod p$, $B_0 = (3 x_0^2 + a) \bmod p$, and $A_{j+1} = -2 A_j \bmod p$, $B_{j+1} = (A_j^2 - 4 B_j) \bmod p$ for $j = 0, \dots, 5$ (all $B_j \not\equiv 0 \pmod p$ checked by independent curve gate [pcc:unverified]). For each summand $i \in \{1, \dots, m\}$:

1. **`velu_chain` (`ENC-0.2` quadratic Vélu 2-isogeny tower):** Introduces $k - 1$ auxiliary variables $u_{i,1}, \dots, u_{i,k-1}$, sets $u_{i,0} = x_i - x_0$ and $u_{i,k} = c_k$, and imposes $k$ quadratic equations:
   $$u_{i,j+1} u_{i,j} - \big(u_{i,j}^2 + A_j u_{i,j} + B_j\big) = 0 \qquad (j = 0, \dots, k-1).$$
2. **`xdbl_chain` (`IDEA-20261109-42f44f` chained curve `x`-doubling ladder):** Uses the algebraic identity $\hat{\phi}_0 \circ \phi_0 = [2]_E$ ($u_{2s} = 4^s (z_s - x_0)$) to present the **exact same** Vélu coset $V$ via $\lfloor k/2 \rfloor$ degree-$4$ `xDBL` steps plus $(k \bmod 2)$ quadratic $2$-isogeny step ($\lceil k/2 \rceil - 1$ auxiliary variables $z_{i,1}, \dots, z_{i,\lceil k/2 \rceil - 1}$, $z_{i,0} = x_i$):
   $$4(z_{i,s}^3 + a z_{i,s} + b) z_{i,s+1} - \big((z_{i,s}^2 - a)^2 - 8 b z_{i,s}\big) = 0 \qquad (s = 0, \dots, \lfloor k/2 \rfloor - 1),$$
   with $z_{i,r} = (x_0 + 4^{-r} c_k) \bmod p$ when $k = 2r$, and closing with $c_{\text{odd}}(z_{i,r} - x_0) - ((z_{i,r} - x_0)^2 + A_0(z_{i,r} - x_0) + B_0) = 0$ ($c_{\text{odd}} = 4^{-r} c_k \bmod p$) when $k = 2r + 1$.
3. **`squaring_chain` (Kummer / Graeffe $\mu_{2^k}$ coset tower):** Introduces $k - 1$ auxiliary variables $q_{i,1}, \dots, q_{i,k-1}$ on the coset $V_{\text{sq}} = \{x \in \mathbb{F}_p^\times : x^{2^k} = c_{\text{sq}}\}$ ($c_{\text{sq}} = \alpha_{\text{sq}}^{2^k} \bmod p$):
   $$q_{i,1} - x_i^2 = 0, \quad q_{i,j+1} - q_{i,j}^2 = 0 \;\; (j = 1, \dots, k-2), \quad q_{i,k-1}^2 - c_{\text{sq}} = 0.$$
4. **`flat_kernel_poly` (eliminated univariate Vélu coset polynomial):** Zero chain variables; single degree-$2^k$ monic polynomial on the exact Vélu coset $V$:
   $$L_V(x_i) = \prod_{v \in V} (x_i - v) = 0.$$
5. **`random_split_poly` (unstructured random on-curve split polynomial):** Zero chain variables; single degree-$2^k$ monic polynomial on a uniform random $|V|$-subset $V_{\text{rand}} \subset x(E(\mathbb{F}_p))$:
   $$L_{V_{\text{rand}}}(x_i) = \prod_{v \in V_{\text{rand}}} (x_i - v) = 0.$$

### 2.4 Targets, Solver Invocation & Metrics

- **Cell Matrix:** $2$ primes $\times$ ($4$ sizes on `S_3` $+$ $3$ sizes on `S_4`) $\times$ $5$ presentations $\times$ ($10$ planted SAT $+$ $10$ uniform random UNSAT targets) $= 1{,}400$ primary `msolve` runs [pcc:unverified].
- **Solver Binary & Caps:** `~/.local/bin/msolve -g 2 -v 2 -t 1 -f <in> -o <out>` (single-threaded reduced grevlex Gröbner basis computation so first-GB `D_wall`, Macaulay matrix width, and SAT/UNSAT status `[1]` vs non-unit GB are measured directly without multi-restart FGLM coordinate shifts), capped at `60 s` wall time and `3,500,000 kB` virtual memory per call. On `S_3` ($k \in \{3, 4, 5, 6\}$) and `S_4` ($k \in \{3, 4\}$) planted cells, a cross-check panel without `-g 2` (`~/.local/bin/msolve -v 2 -t 1`) additionally verifies `degree of ideal` against the independent Rust exact decomposition counter.
- **Recorded Metrics per Cell:**
  1. `D_wall`: maximum F4 step degree in the first Gröbner basis computation.
  2. `max_f4_cols`: maximum F4 Macaulay matrix column count across all rounds of the first Gröbner basis computation.
  3. `msolve_wall_s`: elapsed seconds reported by `msolve` (`overall(elapsed)`) and outer process wall clock.
  4. `system_build_fp_ops`: exact counted $\mathbb{F}_p$ `add`, `mul`, `sqr`, and `inv` operations to construct the per-relation polynomial system, alongside an explicit accounting note that `msolve`'s internal C linear-algebra field operations are estimated from dense/sparse row-reduction counts (`rows_reduced * max_f4_cols` proxy) and flagged separate from instrumented native Rust $\mathbb{F}_p$ counters.
  5. `sat_bijection_ok`: exact $100\%$ SAT/UNSAT agreement check across `velu_chain`, `xdbl_chain`, `flat_kernel_poly`, and the independent Rust exhaustive coset oracle on all planted and random targets.
  6. `log_col_slope`: ordinary least-squares slope of $\log_2(\text{median } \text{max\_f4\_cols})$ vs $k \in \{3, 4, 5, 6\}$ (for `S_3`) and $k \in \{3, 4, 5\}$ (for `S_4`).

---

## 3. Arm 2 — `A5` (`ENC-0.2` Vélu-Chain Collector at `w in {0, 2, 4, 6}` vs Matched Pollard Rho)

### 3.1 Curve Panel & Blind Challenge Protocol

Frozen in [`SEEDS.json`](SEEDS.json) (`arm2_instances`):

- **`A5_20BIT`:** $p = 786433$, prime-order target curve $E_{20}: y^2 = x^3 + 3 x + 28$ of prime order $r = 785333$, auxiliary $6$-step Vélu curve $E_{\text{aux},20}: y^2 = x^3 + 786192 x + 240$ ($x_0 = 1, c_6 = 475778, |V| = 64, |F| = 35$ points on $E_{20}$) [pcc:unverified].
- **`A5_22BIT`:** $p = 3146497$, prime-order target curve $E_{22}: y^2 = x^3 + 3 x + 3$ of prime order $r = 3146041$, auxiliary $6$-step Vélu curve $E_{\text{aux},22}: y^2 = x^3 + 3145626 x + 870$ ($x_0 = 1, c_6 = 229759, |V| = 64, |F| = 32$ points on $E_{22}$) [pcc:unverified].
- **`A5_24BIT`:** $p = 12583297$, prime-order target curve $E_{24}: y^2 = x^3 + 3 x + 85$ of prime order $r = 12580571$, auxiliary $6$-step Vélu curve $E_{\text{aux},24}: y^2 = x^3 + 12581998 x + 2590$ ($x_0 = 2, c_6 = 5789540, |V| = 64, |F| = 35$ points on $E_{24}$) [pcc:unverified].

For each curve bit-size $b \in \{20, 22, 24\}$, the harness draws $8$ independent blind challenge scalars $x_{\text{secret}} \in \{1, \dots, r-1\}$ from `arm2_dlp_targets` [pcc:unverified]. Both `ENC-0.2` and matched distinguished-point Pollard $\rho$ receive **only** `(p, a, b, G, r, Q)` where $Q = [x_{\text{secret}}]G$, and must recover $x_{\text{rec}} \equiv x_{\text{secret}} \pmod r$ checked via `[x_rec]G == Q` [pcc:unverified].

### 3.2 `ENC-0.2` Collector & Matched DP Pollard Rho at `w in {0, 2, 4, 6}`

Both arms run in the **same Rust binary** using identical `FpCounter` instrumentation (`add`, `mul`, `sqr`, `inv`, and unified priced $\mathbb{F}_p$-multiplication equivalents `priced_fp_ops = mul + sqr + inv * inv_mul_cost` where `inv_mul_cost` is the exact counted binary-exponentiation / Fermat inversion multiplication count $\lfloor \log_2(p-2) \rfloor + \operatorname{popcount}(p-2) - 1$, alongside raw unmerged `(mul, sqr, inv, add)` tuples):

1. **Cold Setup (`ENC-0.2`):** Evaluates the $6$-step projective Vélu tower $\Phi_6(x) = c_6$ to extract the $64$-element coset $V$, lifts $V \cap x(E(\mathbb{F}_p))$ via Tonelli–Shanks to canonical factor-base points $F = \{P_1, \dots, P_{|F|}\}$, and builds the sorted `m = 2` coset-sum abscissa index $\{x(P_u \pm P_v)\}$ via Montgomery batch-inverted affine additions. Every setup operation is charged to `ENC-0.2` cold total.
2. **DP-Segmented Walk & Vélu Coset Decomposition (`w in {0, 2, 4, 6}`):**
   - Deterministic $32$-branch $R$-adding walk $R_{t+1} = R_t + S_{h(R_t)}$ with $S_j = [\alpha_j]G + [\beta_j]Q$.
   - Distinguished-point predicate: `(x & ((1 << w) - 1)) == 0` (firing rate $\theta_w = 2^{-w}$; at $w = 0$, every step flushes immediately).
   - Walk transitions accumulate in DP-delimited segments of expected length $2^w$ (capped at $256$ to bound tail latency) sharing Montgomery batch inversion (`1 inv + 3(L - 1) mul` per segment of length $L$), evaluate the $6$-step projective Vélu coset filter, and on every candidate coset-pair hit invoke the algebraic `S_3` decomposition polynomial oracle to extract and verify $[a_t]G + [b_t]Q = P_u \pm P_v$ on $E(\mathbb{F}_p)$.
   - As a secondary diagnostic recorded in parallel, the harness also prices naive `dp_thinned` subsampling (probing the algebraic filter only on $w$-bit DP points without segment buffering) to confirm that thinning by $2^{-w}$ stretches required walk steps by $2^w$.
3. **Linear Algebra (`ENC-0.2`):** Once $|F| + 12$ checked relations (with $\ge 1$ non-zero $b_t \bmod r$ row) are collected, solves the sparse relation system over $\mathbb{F}_r$ via Preconditioned Black-Box Berlekamp–Massey **Sparse Wiedemann** (charging every scalar multiplication, addition, and inversion in $\mathbb{F}_r$ at $1:1$ field-op parity) to recover $x_{\text{rec}} = \log_G(Q)$ [pcc:unverified].
4. **Matched Reference Arm (Distinguished-Point Negation-Map Pollard Rho at identical `w in {0, 2, 4, 6}`):** Runs on the exact same $8$ blind targets $(E, G, r, Q)$ at each $w \in \{0, 2, 4, 6\}$, using negation classes $\{X, -X\}$, identical $w$-bit DP storage predicate `(x & ((1 << w) - 1)) == 0`, identical $w$-delimited Montgomery batch-inversion segments, and `[x_rec]G == Q` recomputation [pcc:unverified].

---

## 4. Controls & Formal Verification Gates

1. **$2^k$ Vélu Kernel Sanity Gate:** Before any sweep, independently verifies on both Arm 1 curves and all three Arm 2 auxiliary curves that $x_0^3 + a x_0 + b \equiv 0 \pmod p$, $B_j \not\equiv 0 \pmod p$ for $j = 0..5$, $|V| = 2^k$ for all $k \in \{1..6\}$, and $L_V(x)$ agrees $100\%$ across all $x \in \mathbb{F}_p$ with both `velu_chain` and `xdbl_chain`.
2. **Planted Positive Control:** $100\%$ of planted SAT targets in Arm 1 must evaluate as SAT in `msolve` and match the independent Rust decomposition oracle; $100\%$ of blind ECDLP challenges in Arm 2 ($96 / 96$ paired solves across $3$ bit-sizes $\times 4$ weights $\times 8$ targets) must recover the exact secret scalar $x_{\text{secret}}$ [pcc:unverified].
3. **A/A Replicate & Replay Control:** Re-runs baseline arms on disjoint `aa` seeds (bounding seed-to-seed instrument noise inside Otto) and replays deterministic `msolve` / `ENC-0.2` runs to confirm $0$ metric mismatches.
4. **Core Lean 4 Formal Proof Package (`lean/VeluChainTower.lean`, `leanprover/lean4:v4.34.1`, zero Mathlib, `0 sorry`, standard axioms only):**
   - **(a) Degree-Doubling Recursion:** Formalizes the shifted Vélu $2$-isogeny step polynomial recursion $P_0(u) = u - c_0$, $P_{k+1}(u) \leftrightarrow u' u = u^2 + A u + B$, proving $\deg(P_{k+1}) = 2 \cdot \deg(P_k)$ and $\deg(P_6) = 64$.
   - **(b) Zero-Set Equivalence:** Proves exact algebraic zero-set equivalence over any commutative field between the $k$-step auxiliary chain equations $u_{j+1} u_j - (u_j^2 + A_j u_j + B_j) = 0$ ($j = 0..k-1$, $u_k = c_k$) and the eliminated univariate kernel polynomial $P_k(u_0) = 0$ whenever $B_j \ne 0$ (which automatically forces every intermediate denominator $u_j \ne 0$).
   - **(c) DP Weight Cancellation:** Proves exact algebraic cancellation of the distinguished-point factor $(1 / 2^w)$ between walk DP sampling probability $2^{-w}$ and batch/segment amortization $2^w$, establishing $w$-invariance of the per-step collision-to-relation ratio.
