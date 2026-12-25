# REPORT: QUARTIC-ISOGENY-BRIDGE-N3-20261222

- **Experiment ID:** `QUARTIC-ISOGENY-BRIDGE-N3-20261222`
- **Follow-up To:** `WEIL-RESTRICTION-JACOBIAN-CLASS-20261222` (PR `#3286`) `[pcc:unverified]`
- **Branch:** `research/prime-quartic-isogeny-bridge-n3-20261222`
- **Commit 1 (Freeze):** `e6405a65cf3b3ab26c55fabbe1603c70037b2e7b`
- **Commit 2 (Implement):** `4eb919f21371f3d61adcaf7804b257f3aadbf6df` (includes `t.base[{2,3,4} % q]` fix over `c49fe3e8b7`)
- **Pre-registered Falsifier Verdict:** **NOT TRIGGERED** (`0.00%` of audited odd-$t_E$ smooth plane quartics at `q in {3, 5, 7}` carry any $\mathbb{F}_q$-automorphism or $\mathbb{F}_{q^3}$-rational involution — `0/380` pooled vs `20%` threshold) `[pcc:unverified]`
- **PCC Standing:** Every empirical number and claim in this report is `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## Executive Summary

We audited smooth plane quartics $C/\mathbb{F}_q$ ($q \in \{2, 3, 5, 7\}$) inside the Weil-restriction $L$-polynomial slice $L(C) = T^6 - t_E T^3 + q^3$ ($a_1 = 0, a_2 = 0, a_3 = -t_E$) for exact $\mathbb{F}_q$-rational automorphisms ($|\mathrm{Aut}_{\mathbb{F}_q}(C)|$), exact $\mathbb{F}_{q^3}$-rational involutions ($|\mathrm{Inv}_{\mathbb{F}_{q^3}}(C)|$ via the odd-characteristic homology theorem), Galois-twisted Ciani $V_4$ subgroups, and explicit degree-2 elliptic quotients `[pcc:unverified]`.

1. **Zero automorphisms or involutions on odd-$t_E$ matched quartics (`0/380`):** Across `q = 3` (`0/200`), `q = 5` (`0/120`), and `q = 7` (`0/60`), **none** of the audited odd-$t_E$ non-hyperelliptic quartics carry an $\mathbb{F}_q$-rational automorphism ($|\mathrm{Aut}_{\mathbb{F}_q}(C)| \ge 2$) or an $\mathbb{F}_{q^3}$-rational involution ($|\mathrm{Inv}_{\mathbb{F}_{q^3}}(C)| \ge 1$) `[pcc:unverified]`. At `q = 2` (exhaustive), `0/60` audited matched quartics have $|\mathrm{Aut}_{\mathbb{F}_2}(C)| > 1` `[pcc:unverified]`.
2. **Galois-twisted Ciani $V_4(\mathbb{F}_{q^3})$ bridge appears ONLY for even $t_E$:** While every audited even-$t_E$ quartic also has $|\mathrm{Aut}_{\mathbb{F}_q}(C)| = 1$ and $|\mathrm{Inv}_{\mathbb{F}_q}(C)| = 0$, a striking fraction carry a **Galois-conjugate Klein four-group $V_4 \subset \mathrm{Aut}_{\mathbb{F}_{q^3}}(C)$** whose three coordinate involutions yield elliptic quotients matching $t_E$ in **`100%` (`110/110`)** of detected cases: **`83/200` (`41.50%`)** at `q = 3`, **`19/120` (`15.83%`)** at `q = 5`, and **`8/60` (`13.33%`)** at `q = 7` `[pcc:unverified]`.
3. **Plain $\mathbb{F}_q$-rational Ciani $V_4$ quartics miss the slice completely:** Exhaustively enumerating smooth Ciani quartics over $\mathbb{F}_q$ yields **`0/16`** (`q = 3`), **`0/800`** (`q = 5`), and **`0/6,624`** (`q = 7`) curves in the $(a_1 = 0, a_2 = 0)$ slice (`0` hits across `7,440` smooth Ciani curves) `[pcc:unverified]`.
4. **Formal proof (`lean/CianiAutQuotient.lean`):** Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) proves Ciani $V_4$ invariance under `sigmaX`, `sigmaY`, `sigmaZ`, projective Klein-four closure, the degree-2 quotient maps onto $E_x$ and $E_y$, and the Ciani $L$-polynomial slice identity `[pcc:unverified]`.

## Primary Audit Results

### Odd-$t_E$ vs Even-$t_E$ Matched Smooth Plane Quartics (`q in {3, 5, 7}`)

| `q` | Trials | Slice Curves | Audited Odd | `Aut_{F_q}>1` (Odd) | `Inv_{F_{q^3}}>0` (Odd) | Odd Non-Trivial % | Audited Even | `Aut_{F_q}>1` (Even) | `Inv_{F_q}>0` (Even) | `Inv_{F_{q^3}}>0` (Even) | `V_4(F_{q^3})` (Even) | Quot. Match `t_E` | Even Non-Trivial % | `gcd` OK |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `3` | `300,000` `[pcc:unverified]` | `8,991` `[pcc:unverified]` | `200` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `200` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` | `83` `[pcc:unverified]` | `83` `[pcc:unverified]` | `83/83` `[pcc:unverified]` | `41.50%` `[pcc:unverified]` | `true` `[pcc:unverified]` |
| `5` | `300,000` `[pcc:unverified]` | `5,833` `[pcc:unverified]` | `120` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `120` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` | `19` `[pcc:unverified]` | `19` `[pcc:unverified]` | `19/19` `[pcc:unverified]` | `15.83%` `[pcc:unverified]` | `true` `[pcc:unverified]` |
| `7` | `300,000` `[pcc:unverified]` | `3,645` `[pcc:unverified]` | `60` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0.00%` `[pcc:unverified]` | `60` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` | `8` `[pcc:unverified]` | `8` `[pcc:unverified]` | `8/8` `[pcc:unverified]` | `13.33%` `[pcc:unverified]` | `true` `[pcc:unverified]` |

Every audited curve at `q in {3, 5, 7}` had `odd_aut_inexact = 0`, `even_aut_inexact = 0`, `odd_aut3_div = 0`, `even_aut3_div = 0`, and verified exact `#Jac(C)(F_q) = q^3 + 1 - t_E = #E(F_{q^3})` with `gcd(#Jac(C)(F_q), #E(F_{q^3})) = #E(F_{q^3})` `[pcc:unverified]`.

At `q = 2` (exhaustive over `32,767` plane quartics), `1,148` smooth curves fell in the $(a_1, a_2) = (0, 0)$ slice, `504` matched target traces `[-3, -1]`, and `0/60` audited matched curves had $|\mathrm{Aut}_{\mathbb{F}_2}(C)| > 1$ (`max = 1`, `gcd_all_ok = true`) `[pcc:unverified]`.

### Exhaustive $\mathbb{F}_q$-Rational Ciani $V_4$ Census

| `q` | Tested | Smooth Ciani | Distinct `L`-Polys | Slice `(a_1, a_2) = (0, 0)` | Matched Even | Matched Odd | Elapsed (ms) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `3` | `108` `[pcc:unverified]` | `16` `[pcc:unverified]` | `3` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` |
| `5` | `2,000` `[pcc:unverified]` | `800` `[pcc:unverified]` | `19` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` |
| `7` | `12,348` `[pcc:unverified]` | `6,624` `[pcc:unverified]` | `26` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` | `0` `[pcc:unverified]` | `1` `[pcc:unverified]` |

## Controls & Verification

- **Planted Ciani $V_4$ positive controls (`planted_ciani_all_ok = true`):**
  - `q = 3`: `[1,1,1,0,0,0]`, `aut_fq = 24`, `inv_fq = 9`, `inv_fq3 = 9`, `has_v4_fq = true`, `quotient_traces = [0, 0, 0]`, `lpoly = [0, 9, 0]` `[pcc:unverified]`.
  - `q = 5`: `[1,1,1,0,1,1]`, `aut_fq = 8`, `inv_fq = 5`, `inv_fq3 = 5`, `has_v4_fq = true`, `quotient_traces = [2, 0, 0]`, `lpoly = [-2, 15, -20]` `[pcc:unverified]`.
  - `q = 7`: `[1,1,1,0,0,0]`, `aut_fq = 24`, `inv_fq = 9`, `inv_fq3 = 9`, `has_v4_fq = true`, `quotient_traces = [0, 0, 0]`, `lpoly = [0, 21, 0]` `[pcc:unverified]`.
- **A/A replay (`q = 5`, seed `20261222501`):** Exact byte-for-byte match excluding `elapsed_ms` (`aa_replay_exact = true`) `[pcc:unverified]`.
- **A/A independent replicate (`q = 5`, seed `20261222502`):** Matched `0/120` (`0.00%`) odd non-trivial, `20/120` (`16.67%`) even `V_4(F_{q^3})` with `20/20` quotient matches to $t_E$, and the identical `15` odd / `10` even distinct target traces `[pcc:unverified]`.
- **Bugfix note:** Initial draft used `t.base[3]` and `t.base[4]` without `% q` inside `eval_shifted_coeff_chart`, `ec_poly_from_f024`, and `find_involutions_fq3`, which corrupted `q = 3` only (producing false `15/200` `inv_fq` hits where `aut_fq = 1`). Fixed in `4eb919f213` and re-run cleanly; `q = 5` and `q = 7` outputs were unaffected `[pcc:unverified]`.
- **Rust quality gates:** `#![forbid(unsafe_code)]`, zero external dependencies, `5/5` release unit tests pass (field irreducibility, Klein/PGL3(2)-invariant `F_2` automorphism counts `3` and `168`, Fermat involutions, conjugated Ciani homology invariance, planted Ciani controls), `cargo clippy --all-targets -- -D warnings` exit `0` `[pcc:unverified]`.
- **Lean 4 proof:** `lake build` exit `0`, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only `[pcc:unverified]`.
- **Figures:** `REPORT.svg` (`6,907` bytes) and `REPORT.pdf` (`23,768` bytes), both `< 64 KiB` `[pcc:unverified]`.

## Interpretation & Limits

1. **The odd-$t_E$ quartic slice lacks low-degree involution covers:** Even though smooth plane quartics hit `75%–96.6%` of ordinary non-subfield $P_E(T^3)$ classes in PR `#3286`, every audited odd-$t_E$ quartic across `q in {3, 5, 7}` (`0/380`) is automorphism-trivial over $\mathbb{F}_q$ and has zero $\mathbb{F}_{q^3}$-rational involutions `[pcc:unverified]`.
2. **Galois-twisted Ciani $V_4$ explains part of even-$t_E$ only:** A shrinking fraction (`41.50% -> 15.83% -> 13.33%`) of even-$t_E$ quartics carry a Frobenius-twisted Ciani $V_4(\mathbb{F}_{q^3})$ subgroup inducing an explicit degree-2 map $C \to E$ over $\mathbb{F}_{q^3}$, explaining why $\mathrm{Jac}(C) \cong \mathrm{Res}(E)$ can occur geometrically without any $\mathbb{F}_q$-rational automorphism `[pcc:unverified]`.
3. **Limits:** Results cover small prime fields `q in {2, 3, 5, 7}` and test $\mathbb{F}_q$-automorphisms and $\mathbb{F}_{q^3}$-rational involutions (plus $\mathbb{F}_q$ order-3 divisibility); they do not rule out higher-degree correspondences or non-diagonalizable order-3 automorphisms over $\mathbb{F}_{q^3}$ `[pcc:unverified]`.
