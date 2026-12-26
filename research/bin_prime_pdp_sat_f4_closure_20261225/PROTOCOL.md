# Protocol: Wave 59B — Binary & Prime-Field PDP Matched CDCL (`cadical`, `kissat`) vs Gröbner F4 (`msolve`) vs Exact Enumeration/MITM Closure (`BIN-PRIME-PDP-SAT-F4-CLOSURE-20261225`)

- **Experiment ID:** `EXP-BPPD-001`
- **Resolving Atlas Leads:** `LEAD-ICP-icperf-binary-pdp-solver` (`H-ICPERF-c9380d`) and `LEAD-ICB-decomposition-encoding-and-sat`
- **Seed Manifest (immutable after Commit 1):** `research/bin_prime_pdp_sat_f4_closure_20261225/SEEDS.json`
- **PCC Policy:** Every empirical quantity, ratio, exponent, and conclusion is tagged `[pcc:unverified]`; zero `PCC-*` claims are minted.

## 1. Scientific Scope & Algebraic Formulations

### 1.1 Binary Elliptic Curves $E(\mathbb{F}_{2^n})$
We study six seeded ordinary binary elliptic curves $E: y^2 + xy = x^3 + ax^2 + b$ over prime-degree fields $\mathbb{F}_{2^n}$ ($n \in \{11, 13, 17\}$, irreducible polynomials $t^{11}+t^2+1$, $t^{13}+t^4+t^3+t+1$, $t^{17}+t^3+1$), pairing one Koblitz curve ($b=1$) and one generic binary curve ($b = t+1$) at each degree. The factor-base subspace is the canonical polynomial-basis subspace $V_l = \operatorname{span}_{\mathbb{F}_2}(1, t, \dots, t^{l-1})$ of dimension $l$.

- **$S_3$ ($m = 2$, decomposing $Q = P_1 + P_2$):**
  $$S_3(x_1, x_2, x_Q) = x_1^2 x_2^2 + (x_1^2 + x_2^2) x_Q^2 + x_1 x_2 x_Q + b = 0.$$
- **$S_4$ ($m = 3$, decomposing $Q = P_1 + P_2 + P_3$):**
  Chained quadratic Weil-descended system
  $$S_3(x_1, x_2, z) = 0, \qquad S_3(z, x_3, x_Q) = 0, \qquad x_1, x_2, x_3 \in V_l,\ z \in \mathbb{F}_{2^n},$$
  cross-checked against the exact unchained symmetric resultant $S_4(x_1, x_2, x_3, x_Q) = \sigma_3^4 + \sigma_1^4 b^2 + \sigma_1^2 \sigma_4^2 + \sigma_3^2 \sigma_4 + \sigma_3^2 b + \sigma_1^2 \sigma_4 b = 0$ on every ground-truth instance.
- **Exact `E`-Membership Artin–Schreier Trace Side Constraint:**
  On an ordinary binary curve $y^2 + xy = x^3 + ax^2 + b$, a coordinate $x \in \mathbb{F}_{2^n}$ lifts to $E(\mathbb{F}_{2^n})$ if and only if $x = 0$ (yielding the 2-torsion point $(0, \sqrt{b})$) or
  $$\operatorname{Tr}_{\mathbb{F}_{2^n}/\mathbb{F}_2}\!\left(x + a + \frac{b}{x^2}\right) = 0.$$
  (Note: the naive supersingular trace identity $\operatorname{Tr}(x^3 + ax^2 + b) = \operatorname{Tr}(x^2)$ does not hold on ordinary curves; using the exact Artin–Schreier trace condition guarantees 100% soundness and completeness.) For each $x_i \in V_l$, we compile the exact Boolean membership predicate $T_E(x_i) = 0$ into (i) its exact Boolean ANF polynomial over $\mathbb{F}_2[u_{i,0},\dots,u_{i,l-1}]$ for `msolve 0.11.0`, and (ii) exact minimized/forbidding CNF clauses for `cadical 2.1.3` and `kissat 4.0.3`.
- **Four Matched Encoding Variants (`direct`, `sym`, `emem`, `sym_emem`):**
  1. `direct`: Direct coordinates $(x_1, \dots, x_m) \in V_l^m$ without `E`-membership.
  2. `sym`: Elementary symmetric coordinates ($e_1 = x_1 + x_2$, $e_2 = x_1 x_2$ for $S_3$; $e_1 = x_1 + x_2 + x_3$, $s_{12} = x_1 + x_2$, $p_{12} = x_1 x_2$ for $S_4$) coupled with exact $S_m$ lexicographic quotienting $x_1 \le_{\text{lex}} \dots \le_{\text{lex}} x_m$.
  3. `emem`: `direct` plus exact `E`-membership trace constraints $T_E(x_i) = 0$ for $i = 1, \dots, m$.
  4. `sym_emem`: `sym` plus exact `E`-membership trace constraints $T_E(x_i) = 0$.

### 1.2 Prime-Field Elliptic Curves $E(\mathbb{F}_p)$
We evaluate five non-anomalous prime-order curves $E(\mathbb{F}_p): y^2 = x^3 + ax + b$ across bit lengths $b \in \{6, 7, 8, 9, 10\}$ ($p \in \{53, 101, 211, 467, 1009\}$, prime orders $\#E \in \{61, 109, 223, 443, 1013\}$) with on-curve factor bases $B \subset x(E(\mathbb{F}_p))$ of size $|B| \approx \sqrt{p} \in \{8, 11, 16, 22, 32\}$. Every instance encodes the exact same $S_3(x_1, x_2, x_Q) \equiv 0 \pmod p$ with $x_1, x_2 \in B$ across:
1. Bit-blasted modular-arithmetic CNF solved by `cadical 2.1.3` and `kissat 4.0.3`,
2. Native $\mathbb{F}_p$ polynomial system $\{S_3(x_1, x_2, x_Q), \prod_{r \in B}(x_1 - r), \prod_{r \in B}(x_2 - r)\}$ solved by `msolve 0.11.0` F4,
3. Exact hash-table MITM ($O(|B|)$ curve additions),
4. Verified Pollard rho baseline on the same prime-order curves.

## 2. Panels & Exact Measurements

- **Panel 1 — Positive Controls & Exact Side-Classified Ground-Truth Table:**
  - *Control 1A:* `12` planted full-rank linear $\mathbb{F}_2$ XOR/affine systems ($k \in \{8, 12, 16, 20\}$) in `msolve 0.11.0` (`d_F4 <= 1`, $O(1)$ ms, `100%` unique witness recovery); plus `18` planted binary $S_3$ ($l \in \{4, 5, 6\}$) and `12` planted binary $S_4$ ($l \in \{3, 4\}$) on-curve decompositions across all 6 curves, verifying `100%` recovery by `cadical`, `kissat`, `msolve`, and exact MITM, with every recovered tuple verified against exact elliptic-curve group addition $P_1 + \dots + P_m = Q$.
  - *Control 1B:* Exact ground-truth enumeration classification (`SAT_ON_CURVE`, `SAT_TWIST_ONLY`, `UNSAT_ALGEBRAIC`) across all `(n, m, l)` cells ($n \in \{11, 13, 17\}$, $S_3$ at $l \in \{3, 4, 5, 6\}$, $S_4$ at $l \in \{3, 4, 5\}$ — `63` side-classified instances), verifying `100.0%` exact SAT/UNSAT agreement across all 4 solvers (`cadical 2.1.3`, `kissat 4.0.3`, `msolve 0.11.0` F4, exact enumeration/MITM) with zero solver discrepancies.
- **Panel 2 — Matched Binary $S_3$ & $S_4$ Solver Race & Scaling Exponents:**
  - Across all 6 binary curves and all 4 encodings (`direct`, `sym`, `emem`, `sym_emem`), run matched UNSAT benchmarks across all 4 solvers (`cadical`, `kissat`, `msolve` F4, exact MITM).
  - Record exact wall time (`ms`), SAT `conflicts` & `decisions`, `msolve` peak Macaulay degree `d_solv`, `peak_cells`, and `pairs_reduced`, exact SAT-vs-Gröbner wall-time ratio (testing the `>= 10x` structural-gap discriminator of `LEAD-ICP-icperf-binary-pdp-solver`), exact `E`-membership reduction factor on `UNSAT` vs `SAT_TWIST_ONLY`, and OLS scaling exponent $\alpha$ of $\log_2(\text{cost})$ vs $l$ compared directly against the sub-rho threshold $\alpha < m/2 - 1$.
- **Panel 3 — Prime-Field $E(\mathbb{F}_p)$ $S_3$ Bit-Blasted CDCL vs $\mathbb{F}_p$ F4 vs Exact MITM:**
  - Across $b \in \{6, 7, 8, 9, 10\}$ (`2` planted SAT + `3` UNSAT per curve = `25` matched instances plus `20` verified Pollard rho solves), verify `100%` exact 4-solver SAT/UNSAT parity and measure the exact blowup of bit-blasted CDCL and $\mathbb{F}_p$ F4 over exact MITM (`transfers_to_prime_field_fp: false`).
- **Panel 4 — Zero-Dep Core Lean 4 (`v4.34.1`) Formalization:**
  - Prove constructively (`>= 55` theorems, `0 sorry`, standard axioms only) the Sub-Rho Per-Attempt Exponent Threshold Theorem ($\alpha < m/2 - 1$), `E`-Membership Soundness & $\le 2^m$ Twist-Factor Ceiling, $S_m$ Symmetrisation $\le m!$ Multiplicity Ceiling, and Prime-Field $E(\mathbb{F}_p)$ Bit-Blasting & $\Omega(|B|) = \Omega(\sqrt{N})$ MITM Lower Bound.

## 3. Verification, Censoring & Execution Discipline
- All solver binaries (`msolve 0.11.0`, `cadical 2.1.3`, `kissat 4.0.3`) are invoked live with zero mocks and explicit per-call timeouts (`8000 ms` per call; any censored call is explicitly flagged and never silently dropped).
- Independent worker threads (`8` threads) execute single-threaded solver calls (`msolve -t 1`, default single-threaded `cadical`/`kissat`) so full clean-tree `benchrec.py` completes well under `25 s`.
- Reproducibility is audited via `otto audit --reverify`, `otto lint-prose REPORT.md`, and `tools/prepush_research_gate.py --base origin/main` `[pcc:unverified]`.
