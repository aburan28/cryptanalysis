# Protocol: SYMMETRIC-SEMAEV-RESULTANT-20261222

## 1. Objective & Scope
Benchmark **elementary symmetric polynomial (`e_1, e_2, e_3`) compression** combined with **direct Sylvester resultant elimination** for `m = 3, 4` Semaev summation polynomials on ordinary prime-order elliptic curves $E/\mathbb{F}_p : y^2 = x^3 + ax + b$ ($j(E) \notin \{0, 1728\}$), compared against:
1. `m4_mitm_join`: flat `m = 4` meet-in-the-middle pair join over the factor base $\mathcal{F} = \{[k]G : 1 \le k \le B\}$.
2. `m3_mitm_join`: flat `m = 3` meet-in-the-middle join over a matched factor base.
3. `cyclefree_pollard_rho`: cycle-free r-adding Pollard's rho baseline (16-way partition, Floyd/Brent cycle-free walk with known-coefficient tracking).

Earlier PR `#3372` tested `S_3` quadratic root-finding vs MITM join (`s3_mitm_join` beat `s3_semaev_quad` by `216.7x` wall at 20b). This experiment tests the distinct question of whether representing pairs in the compressed elementary symmetric basis $(e_1, e_2) = (x_1 + x_2, x_1 x_2)$ (avoiding $m!$ ordering expansion) and applying exact $4 \times 4$ Sylvester resultant elimination $\operatorname{Res}_u(S_3^{\text{sym}}(e_{12}, e_{22}, u), S_3^{\text{sym}}(e_{34}, e_{44}, u))$ beats flat `m4_mitm_join` or `cyclefree_pollard_rho`.

## 2. Exact Polynomial Identities
- Pair-symmetric $S_3$:
  $$S_3^{\text{sym}}(e_1, e_2, u) = (e_1^2 - 4e_2) u^2 - 2\bigl(e_1(e_2 + a) + 2b\bigr) u + (e_2 - a)^2 - 4b e_1$$
- Full-symmetric $S_3$ ($e_1' = x_1+x_2+x_3$, $e_2' = x_1x_2+x_1x_3+x_2x_3$, $e_3' = x_1x_2x_3$):
  $$S_3^{\text{full}}(e_1', e_2', e_3') = (e_2' - a)^2 - 4 e_1' (e_3' + b)$$
- Exact $4 \times 4$ Sylvester resultant of two quadratics $f(u) = A_1 u^2 + B_1 u + C_1$ and $g(u) = A_2 u^2 + B_2 u + C_2$:
  $$\operatorname{Res}_u(f, g) = \det \operatorname{Syl}_{2,2}(f, g) = (A_1 C_2 - A_2 C_1)^2 - (A_1 B_2 - A_2 B_1)(B_1 C_2 - B_2 C_1)$$
- Formal verification: Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) proving exact `S_3` symmetric invariance (both pair and full) and exact Sylvester resultant determinant / common-root equivalence with `0 sorry` and standard axioms only.

## 3. Curve Panel & Streams
- Bit sizes: $p \in \{14, 16, 18\}$ bits.
- Curve class: ordinary prime-order $E/\mathbb{F}_p$ with $j(E) \notin \{0, 1728\}$, $a \ne 0$, $b \ne 0$, $\#E(\mathbb{F}_p) = n$ prime.
- Streams:
  - **Stream A (primary):** deterministic seed set in `SEEDS.json`, 4 curves per bit size, 2 blind targets $Q = [x]G$ per curve (8 blind solves per bit size, 24 total).
  - **Stream A' (independent replication):** disjoint seed set in `SEEDS.json`, 4 curves per bit size, 2 blind targets per curve (8 blind solves per bit size, 24 total).
- Factor base sizing for `m = 4`: $B$ chosen per bit size so $\binom{B+1}{2}^2 \cdot 16 / n \ge 8$ (small fixed $B$ ensuring high solve probability across blind targets, deterministic fallback increment if needed to guarantee `100%` `[x]G == Q` on all blind solves).
- Total compute budget: `< 90 s` wall clock.

## 4. Arms & Cost Accounting
- Cold `ops30`: total counted field-op cost (`mul + sqr + 30 * inv`) per blind solve, including factor-base build, table/symmetric compression, and elimination/search.
- Wall `ns/solve`: median and mean monotonic wall-clock nanoseconds per blind solve.
- Consistency check: `100%` verification that:
  1. $S_3^{\text{sym}}(e_1, e_2, x_3) = S_3^{\text{full}}(e_1', e_2', e_3')$ on sampled triples.
  2. Direct Bézout resultant formula equals $4 \times 4$ Sylvester matrix determinant on `100%` of sampled pairs/quadruples, and vanishes whenever $P_1 + P_2 + P_3 + P_4 = \mathcal{O}$.
  3. Every blind solve satisfies $[x]G = Q$ (`100%` verified).

## 5. Frozen Falsifier
**Hypothesis passes iff:** `sym_resultant_s4` beats `m4_mitm_join` in cold `ops30` **AND** wall-clock `ns/solve` at `p = 18` bits, **OR** beats `cyclefree_pollard_rho` in both cold `ops30` and wall-clock `ns/solve` at `p = 18` bits, with `100%` `[x]G == Q` across all blind solves.

Otherwise, the verdict is **FALSIFIED** (negative result for symmetric-resultant elimination vs flat MITM join / Pollard's rho at toy prime-field sizes).

## 6. Governance
- Strict 3-commit protocol: Commit 1 (freeze), Commit 2 (implement + Lean proof), Commit 3 (measure + Otto audit + report).
- Frozen files (`PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`) are never edited after Commit 1.
- Every empirical count, ratio, exponent, or finding in `.md` files and PR body is tagged `[pcc:unverified]`. Zero `PCC-*` IDs minted.
