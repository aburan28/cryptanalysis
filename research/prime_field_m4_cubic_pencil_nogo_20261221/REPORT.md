# Shioda–Tate Plane-Cubic Pencil Theorem and Geometric Dictionary for Function-Field Xedni (`M4-CUBIC-PENCIL-NOGO-20261221`)

## Executive summary

We tested Mythos 5.1 Lead 4 (`M4-CUBIC-PENCIL-NOGO`): whether lifting `r` prescribed points `P_1, ..., P_r in E(F_q) \ {O}` (`r <= 8`) and `O = [0 : 1 : 0]` on a prime-order short-Weierstrass curve `E / F_q` into a rational elliptic surface `S -> P^1` defined by a plane-cubic pencil `F + t G = 0` (`G in V(S_0)` of exact dimension `10 - (r + 1) = 9 - r`, or `8 - r` modulo `F`) can induce nontrivial Mordell–Weil section relations `sum_{i=1}^r n_i sigma_i = 0` beyond pre-existing small-height relations already holding on `E(F_q)` `[pcc:unverified]`.

Across `24,000` primary non-degenerate random `r`-tuples (`q in {31, 61, 127, 251}`, `N in {29, 71, 139, 281}`, `r in {3, 5, 6}`, `3` reduced 9-base-point pencils + `1` unfiltered diagnostic pencil per tuple = `96,000` primary pencils), `8,000` A/A curve-invariance control tuples, and `1,600` planted positive controls, **the falsifier did not fire** (`falsifier_fired = false`), and all three preregistered predictions **P1**, **P2**, and **P3** hold `[pcc:unverified]`:

- **P1 (`100%` positive-control recovery):** `800 / 800` planted collinear 3-tuples (`P_1 + P_2 + P_3 = O`) and `800 / 800` planted pure irreducible-coconic 6-tuples (`sum_{i=1}^6 P_i = O`) admitted an explicit `F_q`-rational reducible fiber `u F + v G = L x Q` whose component-incidence kernel recovered the exact planted relation (`0` false negatives, `0` specialization violations) `[pcc:unverified]`.
- **P2 (`0` non-generic dependencies & `O(1 / N)` pre-existing relation rate):** Out of `24,000` primary random tuples (`72,000` reduced 9-base-point pencils) and `8,000` A/A control tuples (`24,000` reduced pencils), **`0`** non-collinear / non-coconic configurations produced a reducible-fiber component relation (`non_collinear_non_coconic_hits = 0`), **`0`** collinear/coconic configurations were missed (`dictionary_false_negatives = 0`), and **`0`** tuples disagreed across the `3` sampled reduced pencils (`pencil_disagreements = 0`, matching Cayley–Bacharach subspace codimension `1`) `[pcc:unverified]`. Even on the `24,000` unfiltered non-transverse diagnostic pencils, **`0`** hits occurred without a pre-existing `|n_i| <= 2` relation on `E(F_q)` (`unfiltered_no_b2_violations = 0`, `specialization_violations = 0`) `[pcc:unverified]`. Empirical hit rates track `(C(r, 3) + C(r, 6)) / N` on pure `{P_1, ..., P_r}` subsets (`1/N`, `10/N`, `21/N`) and `(C(r, 3) + C(r + 1, 6)) / N` including `O`-containing conics (`1/N`, `11/N`, `27/N`), never exceeding `0.057241 x (3^r / N)` in any cell (`<< 3^r / N` and `> 174x` below the `10 x 3^r / N` falsifier), with `r = 3` `-log(rate)` vs `log(N)` OLS slope `0.8359` on `curve_set = 0` and `0.8478` on `curve_set = 1` (both inside `[0.75, 1.25]`; `r = 5` slope `0.9922`, `r = 6` slope `0.9525`) `[pcc:unverified]`.
- **P3 (A/A invariance, brute-force factoring parity & Otto corroboration):** The A/A `r = 3` slope gap is `0.0119` (`<= 0.30`), `find_linear_factors_fast` matched exhaustive trial division over all `q^2 + q + 1` projective lines across `1,200` test cubics with `0` mismatches, and the preregistered Otto lab (`otto_lab/`, `24 / 24` runs across `8` seeds x `3` arms) reached `supported` (`reducible_hits_r3` reduced `8,000 -> 132` = `983,500 ppm`; `reducible_hits_r6` reduced `8,000 -> 2,787` = `651,625 ppm`; negative controls `0 ppm`), replayed `24 / 24` with `0` mismatches (`corroborated`), and passed `otto audit` `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing the benchmark record. This closes `M4-CUBIC-PENCIL-NOGO` as an algebraic specialization and Cayley–Bacharach obstruction for function-field Xedni plane-cubic pencils `[pcc:unverified]`.

![Empirical reducible-fiber dependency rates and N-scaled Cayley-Bacharach invariants](REPORT.svg)

## Exact measurements across `(q, r)` cells

### Planted positive controls (`curve_set = 0`)

| `q` | `N = #E(F_q)` | Planted collinear `r = 3` (`P_1+P_2+P_3=O`) | Planted pure coconic `r = 6` (`sum_6 P_i=O`) | False negatives | Spec. violations |
|---:|---:|---:|---:|---:|---:|
| 31 | 29 | `200 / 200` (`100.0%`) | `200 / 200` (`100.0%`) | `0` | `0` |
| 61 | 71 | `200 / 200` (`100.0%`) | `200 / 200` (`100.0%`) | `0` | `0` |
| 127 | 139 | `200 / 200` (`100.0%`) | `200 / 200` (`100.0%`) | `0` | `0` |
| 251 | 281 | `200 / 200` (`100.0%`) | `200 / 200` (`100.0%`) | `0` | `0` |

All planted control counts are from `results-summary.json` (`wall_seconds = 2.587 s`) `[pcc:unverified]`.

### Random non-degenerate `r`-tuples (`2,000` tuples per cell, `curve_set = 0`)

| `q` (`N`) | `r` | `S_0` hits (`rate`) | Theory `(C(r,3)+C(r+1,6))/N` | Pure `{P_i}` hits (`rate`) | Theory `(C(r,3)+C(r,6))/N` | `3^r / N` bound | Non-generic FP / Dict FN |
|---|---:|---:|---:|---:|---:|---:|---:|
| 31 (`29`) | 3 | `62` (`0.0310`) | `0.0345` | `62` (`0.0310`) | `0.0345` | `0.9310` | `0 / 0` |
| 31 (`29`) | 5 | `800` (`0.4000`) | `0.3793` | `732` (`0.3660`) | `0.3448` | `8.3793` | `0 / 0` |
| 31 (`29`) | 6 | `1472` (`0.7360`) | `0.9310` | `1246` (`0.6230`) | `0.7241` | `25.1379` | `0 / 0` |
| 61 (`71`) | 3 | `28` (`0.0140`) | `0.0141` | `28` (`0.0140`) | `0.0141` | `0.3803` | `0 / 0` |
| 61 (`71`) | 5 | `313` (`0.1565`) | `0.1549` | `286` (`0.1430`) | `0.1408` | `3.4225` | `0 / 0` |
| 61 (`71`) | 6 | `706` (`0.3530`) | `0.3803` | `578` (`0.2890`) | `0.2958` | `10.2676` | `0 / 0` |
| 127 (`139`) | 3 | `10` (`0.0050`) | `0.0072` | `10` (`0.0050`) | `0.0072` | `0.1942` | `0 / 0` |
| 127 (`139`) | 5 | `161` (`0.0805`) | `0.0791` | `144` (`0.0720`) | `0.0719` | `1.7482` | `0 / 0` |
| 127 (`139`) | 6 | `377` (`0.1885`) | `0.1942` | `297` (`0.1485`) | `0.1511` | `5.2446` | `0 / 0` |
| 251 (`281`) | 3 | `11` (`0.0055`) | `0.0036` | `11` (`0.0055`) | `0.0036` | `0.0961` | `0 / 0` |
| 251 (`281`) | 5 | `84` (`0.0420`) | `0.0391` | `78` (`0.0390`) | `0.0356` | `0.8648` | `0 / 0` |
| 251 (`281`) | 6 | `167` (`0.0835`) | `0.0961` | `129` (`0.0645`) | `0.0747` | `2.5943` | `0 / 0` |

At `(q, r) = (31, 6)`, the empirical union rate `0.7360` sits below the first-moment sum `27 / 29 = 0.9310` because multiple 3-subsets / 6-subsets overlap on the same tuple (`1 - (1 - 1/29)^27 = 0.612` under independence), and converges tightly to `27 / N` and `21 / N` as `N` grows (`0.0835` vs `0.0961` and `0.0645` vs `0.0747` at `N = 281`) `[pcc:unverified]`.

### A/A curve-invariance control (`r = 3`, `2,000` tuples per prime, `curve_set = 1`)

| `q` | Curve `(A, B)` | `N = #E(F_q)` | Hits / `2,000` | Empirical rate | Theory `1 / N` | Non-generic FP |
|---:|---|---:|---:|---:|---:|---:|
| 31 | `(18, 6)` | 41 | `36` | `0.0180` | `0.0244` | `0` |
| 61 | `(56, 25)` | 67 | `24` | `0.0120` | `0.0149` | `0` |
| 127 | `(109, 113)` | 107 | `21` | `0.0105` | `0.0093` | `0` |
| 251 | `(234, 50)` | 229 | `8` | `0.0040` | `0.0044` | `0` |

Both `curve_set = 0` (`slope = 0.8359`) and `curve_set = 1` (`slope = 0.8478`) follow `O(N^-1)` decay (`aa_gap = 0.0119`) with `0` non-collinear/non-coconic dependencies `[pcc:unverified]`.

## Theoretical mechanism and Lean 4 formalization (`lean/PencilSpecialization.lean`)

1. **Disjoint base-point partition on smooth 9-point blowups:** Any shared point `U in C_1 cap C_2` of two components of a reducible plane cubic `H = C_1 C_2` satisfies `nabla H(U) = 0`, forcing intersection multiplicity `m_U(H, E) >= 2`. Hence whenever `div_E(G)` is reduced (9 distinct base points `B_1, ..., B_9` over `bar(F_q)`), the components of any reducible fiber `H = u F + v G` partition `{B_1, ..., B_9}` disjointly into subsets of size `3 x deg(C_j) in {3, 6}`. Unprescribed base points `U notin S_0` cannot cancel across components, so `w^T B_unpresc = 0` projects to a nonzero relation on `(sigma_1, ..., sigma_r)` **if and only if** `3` points of `S_0` are collinear or `6` points of `S_0` are coconic. Conversely, `dim W_L = 6 - (r - 2) = 8 - r` and `dim W_Q = 3 - (r - 5) = 8 - r` have codimension `1` inside `dim V(S_0) = 9 - r`, so **every** reduced pencil `<F, G>` meets `W_L` or `W_Q` over `F_q`.
2. **Core Lean 4 proofs (`lean/PencilSpecialization.lean`):** Zero external dependencies (`leanprover/lean4:v4.34.1`, `lake build` and `lean PencilSpecialization.lean` exit `0`, `0 sorry`, `#print axioms` reports only `[propext, Classical.choice, Quot.sound]`):
   - `GroupHom.map_zsmul`, `GroupHom.map_finLinComb`, `specialization_pushes_relation`, `lifting_creates_no_new_relation`: for any additive commutative groups `M, G` and specialization homomorphism `sp : M -> G`, `sum_{i=1}^r n_i sigma_i = 0` in `M` implies `sum_{i=1}^r n_i (sp sigma_i) = 0` in `G`; lifting never creates relations absent on `E(F_q)`.
   - `card_coeffBox`, `nodup_coeffBox`, `mem_coeffBox_iff`, `card_nonzeroCoeffBox`, `mem_nonzeroCoeffBox_iff`: exact duplicate-free enumeration proving `#([-B, B]^r) = (2 B + 1)^r` and `#([-B, B]^r \ {0}) = (2 B + 1)^r - 1`.

## Controls, Otto audit, and claim limits

- **Otto preregistered lab (`otto_lab/`):** Question `94bfcdb3c288`, hypothesis `050efe3f5642` (`corroborated`, `24 / 24` runs, `24 / 24` replay with `0` mismatches, `otto audit` exit `0` over `28` hash-chained ledger entries, head `bd029a4e0bb6`) `[pcc:unverified]`.
- **Rust verification (`native/`):** `#![forbid(unsafe_code)]`, zero external crates, `cargo clippy --all-targets -- -D warnings` (`0` warnings), `cargo test --release` (`3 / 3` tests passing) `[pcc:unverified]`.
- **Claim limits:** Toy prime-order curves (`q <= 251`, `N <= 281`) and arities `r in {3, 5, 6}`. No coordinate-input ECDLP solver is constructed; no `PCC-*` claim is minted.
