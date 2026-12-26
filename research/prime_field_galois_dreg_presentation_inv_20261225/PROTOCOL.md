# Protocol: PRIME-GALOIS-DREG-PRESENTATION-INV-20261225

Date: 2026-12-25
Status: **FROZEN** before implementation, Lean 4 formalization, and measurement.
Atlas Lead: `LEAD-ICE-curve-presentation-invariance` (`open_blocked`; `EXP-DREG-b2e82f`, `H-DREG-59fb8b`, `IDEA-20260922-fac3e7`).

## 1. Scientific Question & Prior Context

Resolve the remaining open Gröbner/F4 solving-degree transport and special-$j$ arms of the `ic-engine` atlas lead **`LEAD-ICE-curve-presentation-invariance`** (*"Does decomposition difficulty change across an isogeny class, curve model or special j (transport to an easier presentation)?"*):

- **Strict Extension (Zero Duplication) of Prior Merged Studies:**
  - PR `#3397` (`NON-WEIERSTRASS-SUMMATION-MODELS-20261222`) audited prime-field birational model changes (Edwards/Montgomery/Weierstrass) for $m = 5$ MITM IC and proved multidegree $\ge (2, 2, 2)$ for 7 coordinate $S_3$ models.
  - PR `#3424` Panel D (`ECDLP-IDEA-434`) audited prime-field Vélu 3-volcano factor-base **yield** invariance under $m = 3$ MITM Pure-IC.
  - Neither study executed the unrun Gröbner/F4 solving-degree transport experiment **`EXP-DREG-b2e82f`** (`H-DREG-59fb8b`: Galois-matched exact zero-gap control, `GL(l, F_2)` coordinate-change noise floor, certified binary Vélu $\ell \in \{3, 5\}$ edge F4 transport, and pre-registered degeneracy labels fixing `EXP-DREG-dd668d`'s `degenerate-unit-ideal` failure) nor the prime-field special-$j$ / Vélu F4 solving-degree test **`IDEA-20260922-fac3e7`** (`S_3` monomial support `9` at $j = 0$, `10` at $j = 1728$, `13` generic).

This study closes `LEAD-ICE-curve-presentation-invariance` across three tightly coupled panels: (1) binary `EXP-DREG-b2e82f` Galois-matched zero-gap control and certified Vélu $\ell \in \{3, 5\}$ F4 transport over $\mathbb{F}_{2^n}$ ($n \in \{13, 15, 17\}$, $(m, l) \in \{(3, 4), (3, 5)\}$ plus descended $m = 2$ full-column rank-profile audit) using both `msolve 0.11.0` and zero-dependency Rust Boolean F4; (2) prime-field special-$j$ and certified Vélu $\ell \in \{3, 5\}$ F4 solving-degree invariance over $\mathbb{F}_p$ ($p \in \{307, 1009, 4099\}$, $m = 3$, $|B| \in \{4, 6, 8\}$) via `msolve 0.11.0 --signature-f4 0`; and (3) a zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) formalization proving `>= 26` kernel-checked theorems (`0 sorry`).

## 2. Panel 1 — Binary `EXP-DREG-b2e82f` Exact Zero-Gap Galois Control & Certified Vélu F4 Transport

Over ordinary binary elliptic curves $E_{a,b} / \mathbb{F}_{2^n} : y^2 + xy = x^3 + a x^2 + b$ ($b \neq 0$, $a \in \{0, 1\}$, odd $n \in \{13, 15, 17\}$ with frozen irreducible polynomials $t^{13}+t^4+t^3+t+1$, $t^{15}+t+1$, $t^{17}+t^3+1$):
- **Binary Semaev Polynomial:** $S_3(x_1, x_2, x_3; b) = (x_1 x_2 + x_1 x_3 + x_2 x_3)^2 + x_1 x_2 x_3 + b$.
- **Galois-Conjugate Curve (`H-DREG-59fb8b`):** $E^{(2)} : y^2 + xy = x^3 + a x^2 + b^2$ paired with exact Frobenius-transported factor-base subspace $V^{(2)} = \{v^2 : v \in V\}$ and target $x_R^{(2)} = x_R^2$. Because Frobenius $\sigma(z) = z^2$ is a field automorphism of $\mathbb{F}_{2^n}$, $\sigma(S_3(x_1, x_2, x_3; b)) = S_3(x_1^2, x_2^2, x_3^2; b^2)$, yielding an exact zero-gap algebraic isomorphism control.
- **Certified Binary Vélu $\ell$-Isogeny Edges ($\ell \in \{3, 5\}$):** For a cyclic $\mathbb{F}_{2^n}$-rational subgroup $K \subset E_{a,b}(\mathbb{F}_{2^n})$ of odd order $\ell \in \{3, 5\}$ with half-kernel representatives $S \subset (K \setminus \{\mathcal{O}\}) / \{\pm 1\}$ and $v = \sum_{Q \in S} x_Q$, Vélu's map $\phi(P) = (x(P) + \sum_{T \in K \setminus \{\mathcal{O}\}}(x(P+T) + x(T)),\; y(P) + \sum_{T \in K \setminus \{\mathcal{O}\}}(y(P+T) + y(T)) + v)$ maps $E_{a,b}$ onto the canonical ordinary curve $E'_{a, b'}$ with $b' = b + v + v^2$. Every edge is certified before solving by verifying: (i) $\#E'(\mathbb{F}_{2^n}) = \#E(\mathbb{F}_{2^n})$, (ii) $b'$ is NOT in the Frobenius orbit $\{b^{2^k}\}$ of $b$ (genuinely non-conjugate isogenous curve), (iii) $\phi(K) = \{\mathcal{O}\}$, and (iv) $\phi(P_1 + P_2) = \phi(P_1) + \phi(P_2)$ on sampled curve points. Exact $\mathbb{F}_{2^n}$ field operations (`velu_fmul`, `velu_finv`) for evaluating $\phi(R)$ are charged to the transport arm.

### Five Matched Presentation Arms (Identical ECDLP Instances)

1. **`source_curve_s3`:** Source curve $E_{a,b}$, canonical subspace $V = \operatorname{span}_{\mathbb{F}_2}(1, t, \dots, t^{l-1})$, target $R$.
2. **`galois_zero_gap_ctrl`:** Galois-conjugate curve $E^{(2)}_{a, b^2}$, Frobenius-transported subspace $V^{(2)} = V^2$, target $x_R^{(2)} = x_R^2$ (exact `0.00%` gap control `H-DREG-59fb8b`).
3. **`gl_coord_change_ctrl`:** Same curve $E_{a,b}$, target $R$, and identical subspace $V$ under a deterministic random invertible basis change $A \in \mathrm{GL}(l, \mathbb{F}_2)$ (measuring exact grevlex coordinate-order noise floor $\nu$).
4. **`velu_isogenous_target`:** Certified Vélu $\ell$-isogenous codomain $E'_{a, b'} = E / \langle K \rangle$ ($\ell \in \{3, 5\}$), same-dimension canonical subspace $V' = V$, transported target $R' = \phi(R)$, charging exact Vélu transport ops.
5. **`random_enrichment_ctrl`:** Independent random ordinary curve $E_{\text{rand}}$ in a different isogeny class ($\#E_{\text{rand}} \neq \#E$) over the same $\mathbb{F}_{2^n}$, same subspace $V$, matched UNSAT/SAT draw.

### Sub-Panels & Pre-Registered Degeneracy Labels

- **Panel 1A (`EXP-DREG-b2e82f` Descended $S_3$ Exact Full-Column Rank Profile & Dual-Solver Control):**
  - `6` cells: `n in {13, 15, 17}` $\times$ `l in {4, 5}` (`2l in {8, 10}` Boolean vars, $m = 2$ single descended $S_3(x_1, x_2, x_R; b) = 0$).
  - Per cell: `2` certified source curves (one with $\ell = 3$ Vélu edge, one with $\ell = 5$ Vélu edge) $\times$ `2` draws (`1` planted-SAT + `1` exhaustively verified clean-UNSAT) = `24` instances $\times$ `5` arms = **`120` paired solves** executed in **BOTH** zero-dependency Rust Boolean F4 (exact full-column Macaulay rank profile $r(d)$ for $d = 2..5$, `d_solv`, peak matrix cells, counted bit-XOR ops) **AND** `msolve 0.11.0 -g 2 -v 2 -t 1` (`boolean` ring).
  - Additionally records `24` **unmatched Galois-confound** probes (`E^{(2)}` keeping fixed un-transported $V$ and $x_R$, replicating `EXP-DREG-b2e82f`'s P2 factor-base-position confound check).
- **Panel 1B (Chained `m = 3` Binary F4 Transport Ladder, `(m, l) in {(3, 4), (3, 5)}`, `n in {13, 15, 17}`):**
  - `6` cells: `n in {13, 15, 17}` $\times$ `(m, l) in {(3, 4), (3, 5)}` ($3l + n \in \{25, 27, 28, 29, 30, 32\}$ Boolean vars, $2n$ equations: $S_3(x_1, x_2, u; b) = 0$ and $S_3(u, x_3, x_R; b) = 0$).
  - Per cell: `2` certified source curves ($\ell = 3$ and $\ell = 5$) $\times$ `2` draws (`1` planted-SAT + `1` exhaustively verified clean-UNSAT) = `24` instances $\times$ `5` arms = **`120` `msolve 0.11.0 -g 2 -v 2 -t 4` Boolean F4 runs**, PLUS **zero-dep Rust Boolean F4 cross-check** on all `n = 13, (m, l) = (3, 4)` instances (`4` instances $\times$ `5` arms = `20` chained `m = 3` Rust Boolean F4 solves).
- **Pre-Registered Degeneracy Labels (Every Panel 1 Run):**
  - `SAT_PLANTED`: verified elliptic-curve witness exists in $V^m$, solver returns non-unit Gröbner basis (`1 not in GB`), and exact planted witness is recovered and verified on the curve.
  - `UNSAT_CLEAN`: exhaustive group-law enumeration confirms zero decompositions in $V^m$ (with $x_R \neq 0$, non-degenerate $E, V$), and solver refutes cleanly (`GB = [1]`) at non-trivial F4 degree $d_{\text{solv}} \ge 3$.
  - `DEGENERATE_UNIT`: any planted-SAT draw falsely refuted (`GB = [1]`), any UNSAT draw trivially collapsing at $d_{\text{solv}} \le 2$, or any witness-set mismatch vs exhaustive group-law enumeration. Required count: **`0`**.

## 3. Panel 2 — Prime-Field Special-`j` & Certified Vélu $\ell$-Isogeny F4 Solving-Degree Audit (`IDEA-20260922-fac3e7`)

Over short Weierstrass curves $E_{a,b} / \mathbb{F}_p : y^2 = x^3 + ax + b$ across **`p in {307, 1009, 4099}`**, **`m = 3`**, and factor-base sizes **`|B| in {4, 6, 8}`** (`9` `(p, |B|)` cells):
- **Five Matched Prime-Field Arms:**
  1. `j0_a0` ($j = 0$, $a = 0, b = 1$; exact `9`-monomial $S_3$),
  2. `j1728_b0` ($j = 1728$, $a = 1, b = 0$; exact `10`-monomial $S_3$),
  3. `generic_j_source` (generic $j \notin \{0, 1728\}$ with $15 \mid \#E(\mathbb{F}_p)$: `(1, 15)` at $p=307$, `(1, 6)` at $p=1009$, `(1, 13)` at $p=4099$; exact `13`-monomial $S_3$),
  4. `velu_ell3_neighbor` (certified prime-field Vélu $\ell = 3$ codomain $E'_3 = E / \langle K_3 \rangle$ with transported target $\phi_3(R)$),
  5. `velu_ell5_neighbor` (certified prime-field Vélu $\ell = 5$ codomain $E'_5 = E / \langle K_5 \rangle$ with transported target $\phi_5(R)$).
- **Polynomial System & Solver:** For each draw, construct the exact resultant summation polynomial $S_4(x_1, x_2, x_3, x_R) = \operatorname{Res}_u(S_3(x_1, x_2, u), S_3(x_3, x_R, u)) = 0$ together with univariate factor-base vanishing polynomials $M_B(x_i) = \prod_{\beta \in B}(x_i - \beta) = 0$ ($i = 1, 2, 3$, where $B \subset \{x(P) : P \in E(\mathbb{F}_p)\}$ with $x_R \notin B$). Solve using **`msolve 0.11.0 -g 2 -v 2 -t 1 --signature-f4 0`** (classic DRL F4 over $\mathbb{F}_p$).
- **Matrix:** `9` `(p, |B|)` cells $\times$ `5` arms $\times$ `4` draws (`2` planted-SAT + `2` clean-UNSAT) = **`180` prime-field `msolve 0.11.0` F4 runs**.
- **Exact Observables & Solution-Set Parity:** Measure exact `S_3` monomial count (`9 / 10 / 13`), `S_4` monomial count, max F4 solving degree `d_solv`, `peak_f4_cells`, `total_f4_cells`, and `wall_ms`. On every single run (`180 / 180`), verify **100% solution-set parity** against exhaustive $O(|B|^3)$ group-law enumeration on $E(\mathbb{F}_p)$ by evaluating every polynomial in the reduced Gröbner basis over all $|B|^3 \le 512$ triples in $B^3$.

## 4. Panel 3 — Zero-Dependency Core Lean 4 Formalization (`lean/GaloisDregPresentationInv.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 26` kernel-checked theorems, `0 sorry`, standard axioms only):
1. **Characteristic-2 Frobenius Galois-Conjugation Ring Isomorphism (`H-DREG-59fb8b`):** Prove $\sigma(x) = x^2$ is a ring endomorphism in char 2 mapping $S_3(E; x_1, x_2, x_3) = 0 \iff S_3(E^{(2)}; x_1^2, x_2^2, x_3^2) = 0$ (both single $S_3$ and chained $m = 3$), preserving curve membership and $\mathbb{F}_2$-subspaces, and establishing exact `0`-gap Hilbert-series and degree-of-regularity invariance under graded ring isomorphisms.
2. **Invertible Linear Change of Variables (`GL(N, F_2)`):** Prove $\deg(f(A x)) = \deg(f)$ for invertible linear substitutions $A$, proving `GL(N, F_2)` coordinate changes preserve graded ideal dimension, solution count, and degree of regularity.
3. **Prime-Field `S_3` Monomial Support & Universal Degree-4 Invariance (`IDEA-20260922-fac3e7`):** Prove exact `S_3` monomial support counts (`13` generic, `9` at $a = 0$ [$j = 0$], `10` at $b = 0$ [$j = 1728$]) together with universal total degree `4` and per-variable degree `2` independent of $(a, b)$, plus the char-2 Vélu canonical-form shift identity $b' = b + v + v^2$.

## 5. Correctness Gates & Frozen Numeric Falsifier

- **Invalidation Gates (Must All Hold):**
  1. `0` `DEGENERATE_UNIT` artifacts across all `240` Panel 1 solves; `100%` planted-witness recovery; `100%` Rust-vs-`msolve` UNSAT/SAT and `d_solv` parity (`140 / 140` dual-solver runs).
  2. Exact `0.00%` Galois-matched control gap: `d_solv(E, V) == d_solv(E^{(2)}, V^{(2)})` in `100%` of Panel 1A and Panel 1B instances (`48 / 48` pairs), and exact `0` full-column rank-profile gap $\max_d |r_d(E, V) - r_d(E^{(2)}, V^{(2)})| = 0$ in `24 / 24` Panel 1A pairs.
  3. `100%` (`180 / 180`) prime-field Panel 2 solution-set parity against exhaustive group-law enumeration, and exact `S_3` monomial counts `(9, 10, 13)` at `(j=0, j=1728, generic)` across all `9` cells.
  4. `100%` binary and prime-field Vélu $\ell \in \{3, 5\}$ edge certifications pass; total clean-tree runtime `< 45 s`; `>= 26` Lean 4 theorems with `0 sorry`.
- **Frozen Numeric Falsifier (`FALSIFIER-PRESENTATION-DREG-DROP`):**
  Triggered if **EITHER**:
  1. **(Binary Vélu Transport Win):** In Panel 1A or Panel 1B, `velu_isogenous_target` achieves a strictly lower F4 solving/refutation degree `d_solv` than BOTH `source_curve_s3`, `gl_coord_change_ctrl` (exceeding the `GL` order-noise range $\nu$), AND `random_enrichment_ctrl` on `>= 75%` of UNSAT instances in any `(n, m, l)` cell AND lowers total F4 work (including charged Vélu transport cost) by `>= 20%`; **OR**
  2. **(Prime-Field Special-$j$ or Vélu Win):** In Panel 2, `j0_a0`, `j1728_b0`, `velu_ell3_neighbor`, or `velu_ell5_neighbor` achieves a strictly lower F4 solving degree `d_solv` than `generic_j_source` on `>= 75%` of instances in any `(p, |B|)` cell OR achieves a `>= 1.25x` systematic reduction in `peak_f4_cells` across all `3` primes at `|B| = 8` (beyond `< 1.15x` constant-factor sparsity noise).

## 6. Governance & Freeze Discipline

Strict 3-commit protocol: Commit 1 freezes `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json` (zero edits after Commit 1), `experiment.yaml`, and top `docs/ACTIVE.md` bullet; Commit 2 implements zero-dep `#![forbid(unsafe_code)]` Rust (`native/`) and zero-dep core Lean 4 (`lean/`); Commit 3 records clean-tree `tools/benchrec.py` (`< 45 s`), `/home/adamburan/work/otto/bin/otto audit --reverify` (exit `0`) + `lint-prose`, `REPORT.{md,svg,pdf}` (`< 64 KiB` each), `[pcc:unverified]` on every empirical number/claim, zero `PCC-*` IDs, and `tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).
