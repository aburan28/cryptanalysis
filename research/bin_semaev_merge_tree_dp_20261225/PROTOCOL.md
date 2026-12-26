# Protocol: Binary Semaev Merge-Tree Topology Invariance, Transfer-Matrix DP Elimination, Chain Length `t <= m`, & Memory-Charged `vOW` Crossover (`BIN-SEMAEV-MERGE-TREE-DP-20261225`)

- **Study ID:** `EXP-BSMT-001` (`BIN-SEMAEV-MERGE-TREE-DP-20261225`)
- **Resolves:** `LEAD-ICE-semaev-chain-cost-model` (`IDEA-20261016-7a138a`, `GOAL-SEMBIN-cbf422`, `EV-SEMBIN-1d36a3`, `EV-SEMBIN-4125ec`)
- **Branch:** `research/bin-semaev-merge-tree-dp-20261225` (based on intact commit `90d8b167a9`)
- **Scope & non-transfer disclosure:** Standalone binary-field `E(F_{2^n})` toy measurements (`n in {5, 7, 9, 11}`), closed-form cost-model derivations (`n in [250, 600]` plus NIST/Certicom degrees `{131, 163, 233, 283, 409, 571}`), and machine-checked Lean 4 (`v4.34.1`) proofs. No deployed key recovery, no cryptographic break claimed, and **`transfers_to_prime_field_fp: false`** (binary Weil descent relies on Frobenius linearity `(x + y)^2 = x^2 + y^2` and nontrivial subfield `F_2 subset F_{2^n}`, both absent over prime fields `F_p`) `[pcc:unverified]`.

---

## 1. Research Questions

1. **Q1 (Binary Merge-Tree Topology Invariance under Live F4 & `GF(2)` Closure):** On identical ordinary binary curves `E / F_{2^n}: y^2 + x y = x^3 + a x^2 + b`, identical typed affine leaf subspaces `V_1, ..., V_m` of dimension `l`, and identical targets `R in E(F_{2^n})`, does ANY non-caterpillar full binary merge tree at `m = 4` (`2` topologies) or `m = 5` (`3` topologies) reduce the live `msolve 0.11.0` F4 solving degree `d_F4(topology)` or peak Macaulay matrix size below the caterpillar chain, while preserving exact witness parity `[pcc:unverified]`?
2. **Q2 (Transfer-Matrix DP Elimination — Symbolic vs Value-Table & Cut-Describability Gate `IDEA-20261016-7a138a`):** Along any binary merge tree of `S_3` blocks, (a) does bottom-up symbolic resultant elimination of internal `F_{2^n}` link variables `z_j` conserve the exact unchained `S_{m+1}` per-variable degree `2^{m-1}` (`2 -> 4 -> 8 -> 16 -> 32`) identically across all topologies; and (b) does finite-state value-table DP / low-degree cut-closure (`phi_D`, `d_zero`) suffer generic cut entropy (`Omega(2^n)` state width, `d_zero` matching size-matched random subsets) rather than constant-degree closure `[pcc:unverified]`?
3. **Q3 (Chain Length `t <= m` & Memory-Charged `vOW` `6 n W` Crossover Replication):** Do independent zero-dependency Rust re-implementations of Semaev 2015's eqs. (11), (15)–(17) and `HEUR-VOW-CURVE` (`T = W(1/M + 1/w)`, `Mem = 3n max(w, M)`) replicate `t* = m*` across `100%` of `n in [250, 600]` (and NIST/Certicom degrees), the exact `T x Mem = 6 n W` invariance ray (`+29.0`-bit excess at the dominated record point `(M=1, w=2^{30})`), and the dense/sparse crossovers under `M0` (time-only), `M1` (mesh `AT = T * Mem^{1/2}`), and `M2` (`T x Mem` against coherent `6 n W`, including `block_n4w` vs `macaulay4` and `D = 5` sensitivity) `[pcc:unverified]`?
4. **Q4 (Core Lean 4 Mechanization):** Can the inductive full binary merge-tree invariants (`internalNodes = m - 1`, `internalEdges = m - 2`, `N(T) = (m-2)n + ml`), symbolic resultant elimination degree conservation (`2^{m-1}` independent of tree shape), exact `vOW` `T x Mem >= 6 n W` ray optimality, yield-loss ratio `2^k / t`, finite-state `2^n` vs `2^{n/2}` gap, and prime-field non-transfer (`transfers_to_prime_field_fp = false`) be proved in zero-dep Lean 4 (`v4.34.1`, `>= 35` theorems, `0 sorry`, standard axioms only) `[pcc:unverified]`?

---

## 2. Exact Mathematical Objects & Constructions

### 2.1 Binary `S_3` Summation Polynomial & Weil Descent
For an ordinary binary elliptic curve `E / F_{2^n}: y^2 + x y = x^3 + a x^2 + b` (`b != 0`, irreducible defining polynomial over `GF(2)`), Semaev's third summation polynomial is:
$$S_3(x_1, x_2, x_3) = (x_1 x_2 + x_1 x_3 + x_2 x_3)^2 + x_1 x_2 x_3 + b \in \mathbb{F}_{2^n}[x_1, x_2, x_3].$$
Because squaring is `F_2`-linear in characteristic `2`, substituting `x_i = v_i + \sum_{r=0}^{l-1} y_{i,r} w_{i,r}` (for leaf `i`) and `z_j = \sum_{r=0}^{n-1} z_{j,r} \alpha^r` (for internal link `j`) yields `n` Boolean equations of algebraic degree `<= 3` per non-root `S_3` block and `<= 2` at the root block (where `x(R)` is constant), together with field equations `v^2 + v = 0` for all `N` Boolean variables.

### 2.2 Complete Unlabelled Full Binary Merge-Tree Catalog (`m = 4` & `m = 5`)
- **`m = 4` (`a(4) = 2` distinct unlabelled trees; `3` `S_3` blocks, `2` `F_{2^n}` links, `N = 2n + 4l`, `3n` equations):**
  1. `m4_caterpillar`: `(((x_1, x_2), x_3), x_4)` — blocks `(x_1,x_2,z_1), (z_1,x_3,z_2), (z_2,x_4,x_R)`
  2. `m4_balanced`: `((x_1, x_2), (x_3, x_4))` — blocks `(x_1,x_2,z_1), (x_3,x_4,z_2), (z_1,z_2,x_R)`
- **`m = 5` (`a(5) = 3` distinct unlabelled trees; `4` `S_3` blocks, `3` `F_{2^n}` links, `N = 3n + 5l`, `4n` equations):**
  1. `m5_caterpillar`: `((((x_1, x_2), x_3), x_4), x_5)` — blocks `(x_1,x_2,z_1), (z_1,x_3,z_2), (z_2,x_4,z_3), (z_3,x_5,x_R)`
  2. `m5_hybrid_2_3`: `(((x_1, x_2), x_3), (x_4, x_5))` — blocks `(x_1,x_2,z_1), (z_1,x_3,z_2), (x_4,x_5,z_3), (z_2,z_3,x_R)`
  3. `m5_balanced_2_2_1`: `(((x_1, x_2), (x_3, x_4)), x_5)` — blocks `(x_1,x_2,z_1), (x_3,x_4,z_2), (z_1,z_2,z_3), (z_3,x_5,x_R)`

Note on Lemma 2 twist-parity filtering: any `E(F_{2^n})`-rational decomposition `(P_1, ..., P_m)` (including every planted-SAT witness, where `Tr(x_i + a + b/x_i^2) = 0`) has `F_{2^n}`-rational partial sums at EVERY internal node of EVERY merge tree, guaranteeing `100%` exact `E(F_{2^n})`-rational witness parity across topologies. Any spurious solution containing twist points `P_i in E'(F_{2^n})` is classified by its trace parity `Tr(x_i + a + b/x_i^2) = 1`.

---

## 3. Experimental Panels & Frozen Schedule (`SEEDS.json`)

### Panel 1 — Binary Merge-Tree Topologies via Live `msolve 0.11.0` F4 & Exact `GF(2)` Closure
- **Arm 1A (Live `msolve 0.11.0` F4):** `64` live `msolve -t 1 -s 14 -v 2 -g 2` runs over `GF(2)` (DRL) across `28` distinct instances (`16` planted-SAT + `12` random-target):
  - `m = 4` (`2` topologies): `(n, l) in {(5,2), (5,3), (7,2), (7,3), (9,2), (11,2)}` (`40` solves).
  - `m = 5` (`3` topologies): `(n, l) in {(5,2), (7,2)}` (`24` solves).
  - Metrics per solve: exact `N`, exact `M_eq`, `sigma_top` cubic term count, `d_F4` (max F4 pair degree), peak Macaulay matrix `(rows, cols, rows*cols)` cells, `#pairs reduced`, `#zero reductions`, wall time, SAT/UNSAT status, and `100%` reduced-GB witness evaluation check on every planted-SAT instance.
  - Native bit-packed `GF(2)` Macaulay degree-`D` (`D in {2, 3, 4}`) cross-check on `(n=5, m=4, l=2)` (`8` systems) verifying rank/fall-degree independently of `msolve`.
- **Arm 1B (Exact `GF(2)` Cut-Closure Degree `phi_D`, `d_zero` per `IDEA-20261016-7a138a`):** Exhaustive grid over `n in {5, 7, 9, 11}`, `l in {2, 3, 4}`, `m in {4, 5}`, ALL topologies (`60` `(n, l, topology)` cells, `2` instances per `(n, l, m)` = `120` tree evaluations), measuring exact `phi_D(P_u)` and `d_zero(P_u)` at every internal link `u`:
  - **Positive control:** Affine leaf subspaces `P_1 = V_1` must give `d_zero = 1` and `phi_1 = 0.0` at `100%` of cells.
  - **Negative control:** `20` size-matched random subsets of `F_2^n` per `(n, |P_u|)` cell, reporting `phi_D(P_u) / phi_D(null)` and `d_zero(P_u)` vs `d_count(|P_u|) = min{D : sum_{r<=D} C(n, r) > |P_u|}`.

### Panel 2 — Transfer-Matrix DP Elimination Along Merge Trees
- **Arm 2A (Symbolic Algebraic Elimination DP):** Exact Sylvester resultant elimination over `F_{2^n}[x_1]` bottom-up along ALL distinct unlabelled full binary trees for `m in {2, 3, 4, 5, 6}` (`1, 1, 2, 3, 6` trees = `13` shapes) at `n in {7, 11}` (`3` planted instances per `(n, m)`), verifying:
  - Exact degree doubling `2 -> 4 -> 8 -> 16 -> 32` (`deg_{x_1} = 2^{m-1}`),
  - Bit-for-bit equality of the normalized monic resultant polynomial across ALL topologies of the same `m`,
  - Exact root evaluation `P(x_1^*) = 0` at `100%` of planted witnesses.
- **Arm 2B (Finite-State Value-Table Transfer-Matrix DP):** Exact bottom-up reachable `x`-coordinate table propagation `P_u subset F_{2^n}` across `n in {5, 7, 9, 11}`, `l in {2, 3, 4}`, `m in {4, 5}` (all topologies, `2` planted instances per cell = `120` runs), verifying:
  - `100%` exact planted-SAT solution recovery via DP backtracking across all topologies,
  - Exact internal link state-table occupancy `|P_u|` and full state-vector width `2^n` vs `2^{n/2}` Pollard rho.

### Panel 3 — Chain Length `t <= m` & Memory-Charged `vOW` (`6 n W`) Crossover (`n in [250, 600]`)
- Independent zero-dep Rust implementation of Semaev 2015 eqs. (11), (15)–(17) and `HEUR-VOW-CURVE` across:
  - All `351` integers `n in [250, 600]` (tabulated at step `10` plus exact NIST/Certicom degrees `{131, 163, 233, 283, 409, 571}`),
  - Joint `(m, t)` optimization over `2 <= t <= m <= 20` under `block_n4w`, `f4_std`, and `macaulay4` (`omega in {2.376, 2.807, 3.0}`, both `k = ceil(n/m)` and `k = n/m`), plus `0`-saturated-cell check and `proves_too_much` `10`-bit/link shortening-reward positive control at `n in {250, 300, 409, 500, 571}` and zero-yield control (`t* = 2`),
  - Memory-charged `vOW` surface across `(log2 w, log2 M) in [0, 60]^2` verifying `T x Mem >= 6 n W` with equality on `w = M` and `+29.0`-bit excess at `(M=1, w=2^{30})`,
  - Crossovers under `M0` (`time_only`), `M1` (`mesh_AT = T * Mem^{0.5}`), and `M2` (`T x Mem` against both record-point and coherent `6 n W` `vOW`) for `dense` and `semaev_sparse` storage under `block_n4w` (`D=4` and `D=5`) and `macaulay4` (`D=4`), with mandatory dual search-floor probe (`floor = 100` vs `250`) per `GOAL-SEMBIN-cbf422`,
  - Explicit prime-field non-transfer verification (`transfers_to_prime_field_fp: false`).

### Panel 4 — Core Lean 4 Formalization (`lean/BinSemaevMergeTreeDp.lean`)
- Zero-dep Lean 4 (`leanprover/lean4:v4.34.1`), `>= 35` constructive/algebraic theorems, `0 sorry`, `0 axiom`, `0 native_decide`, checked with `#print axioms` and `lake build` (`< 5 s`) `[pcc:unverified]`.

---

## 4. Reproducibility, Verification & Hygiene
- PRNG: deterministic `splitmix64-v1` driven strictly from frozen `SEEDS.json` (never edited after Commit 1).
- Rust crate: zero external dependencies, `#![forbid(unsafe_code)]`, `cargo test --release` `< 3 s`, `cargo clippy --all-targets -- -D warnings` with `0` warnings.
- Clean-tree `tools/benchrec.py` (`commit_dirty: false`, `< 45 s`), pinned Otto V0-certificate verification (`otto audit --reverify` exit `0`, `otto lint-prose`), vector `REPORT.svg` & `REPORT.pdf` (`< 64 KiB` each), and `tools/prepush_research_gate.py --base 90d8b167a9` (`STATUS: OK`).
- Every empirical count, ratio, exponent, or finding carries `[pcc:unverified]`; zero `PCC-*` IDs minted.
