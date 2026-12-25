# Report: CONORMAL-WNU-TORSOR-DESCENT-20261223

**Experiment ID:** `EXP-CONORMAL-WNU-TORSOR-DESCENT-001` (`CONORMAL-WNU-TORSOR-DESCENT-20261223`)
**Atlas Lead:** `LEAD-EXO-ideas-corpus-algebraic-transforms` (`ECDLP-IDEA-159`, `ECDLP-IDEA-158`, `ECDLP-IDEA-010`)
**Frozen Protocol / Predictions / Seeds:** [PROTOCOL.md](PROTOCOL.md) (`sha256:264d9b875297e774`), [PREDICTIONS.md](PREDICTIONS.md) (`sha256:d43bdfe14cff4e13`), [SEEDS.json](SEEDS.json) (`sha256:e24134848d5b560c`)
**Measured Data:** [results/measurements.json](results/measurements.json) (`sha256:1647c4b8b0c165e5`, `32.129 s`, `117,812 KiB` peak RSS) `[pcc:unverified]`
**Benchmark Record:** [20261225T1346Z-conormal-wnu-torsor-descent.json](../../benchmarks/records/20261225T1346Z-conormal-wnu-torsor-descent.json) (clean tree `a387d176d7`, `commit_dirty: false`) `[pcc:unverified]`
**Visual Summary:** [REPORT.svg](REPORT.svg) | [REPORT.pdf](REPORT.pdf)
**Lean 4 Formalization:** [lean/ConormalWnuTorsor.lean](lean/ConormalWnuTorsor.lean) (`leanprover/lean4:v4.34.1`, `35` proved theorems, `0 sorry`, standard axioms only: `Classical.choice`, `Quot.sound`, `propext`) `[pcc:unverified]`
**Otto Audit Ledger:** [otto/ledger.jsonl](otto/ledger.jsonl) (`13` entries, head `sha256:0521620ea7ca04f4`, `otto audit --reverify` exit `0`) `[pcc:unverified]`

---

## 1. Frozen Outcome & Executive Summary

**Frozen Decision Verdict:** `TRIPLE-OBSTRUCTION-CONFIRMED-GENERIC-STALK-KUMMER-WNU-TORSOR-BRANCH` `[pcc:unverified]`

All five preregistered predictions (`P1`–`P5`) and all `27` frozen exactness and outcome gates hold across independent streams `A` and `A'`, refuting `ECDLP-IDEA-159`, `ECDLP-IDEA-158`, and `ECDLP-IDEA-010` as sub-$\rho$ prime-field ECDLP mechanisms `[pcc:unverified]`:

| Hypothesis | Mechanism Tested | Key Measured Result | Positive Control | Frozen Outcome |
|---|---|---|---|---|
| `ECDLP-IDEA-159` | Conormal-polar / relative Jacobian / Semaev-chain Rees blowup ($m \in \{3,4,5\}$, `48` ordinary curves) | `57,600 / 57,600` (`100.00%`) generic étale unit stalk for $J_{\mathrm{Fit}}^{(m)}$, $J_{\mathrm{Semaev}}^{(m)}$, and 3-projection $J_{\mathrm{pol}}^{(m)}$ (`0` exceptional generic Rees atoms); `28,800 / 28,800` (`100.00%`) ramified valuation collisions `[pcc:unverified]` | `4,800 / 4,800` (`100.00%`) planted nodal & cuspidal toric Rees branch recovery; `599 / 599` 2-torsion vanishing hits on `12` even-order curves `[pcc:unverified]` | Refuted (generic-stalk unitness + ramified collision) `[pcc:unverified]` |
| `ECDLP-IDEA-158` | 4-state Kummer orientation, proper sign-branch deletion ($m \in \{3,4,5\}$), & sparse factor-base WNU search (`|F_x| in {4..7}`) | `41,116` exhaustive elements (`0` collisions), `24,000 / 24,000` sampled 4-window + 7-atom `Add_D` exact (`71,964 / 71,964` sign flips rejected); `3,158,496 / 3,158,496` (`100.00%`) proper branch subsets fail $x$-only lift-invariance; `0 / 96` non-degenerate Kummer WNU survivors (`0` non-projection oriented affine survivors) `[pcc:unverified]` | `96 / 96` (`100.00%`) planted non-affine semilattice WNU discovered within `50,000`-node cap (mean `50..532` nodes) `[pcc:unverified]` | Refuted (Kummer faithful orientation + $-\psi_3$ WNU obstruction) `[pcc:unverified]` |
| `ECDLP-IDEA-010` | Split degree-$d$ Vélu torsor covers (`12b..20b`, $d \in \{2,3,4,5,7\}$) & non-split $[d]_E$ covers (`16b, 20b`) vs $W=16$ Pollard $\rho$ | `1,240 / 1,240` (`100.00%`) cold solves `[x]P == Q` (`0` false certs, `1,000 / 1,000` corrupted certs rejected); Regime I coset defect `0.5000` ($d=2$) to `0.8530` ($d=7$) collapses yield to `0.5161x`..`0.1546x`; Regime II exact `1.0000x` yield parity; at `20b`, $W=16$ Pollard $\rho$ beats ablated IC by `13.21x`, exhaustive cover IC by `109.79x`, pooled canonical cover IC by `450.58x`, and $d=7$ canonical cover IC by `2,162.29x` in median cold `ops30` `[pcc:unverified]` | `oracle_branch_posctrl` restores `0.972x..1.044x` yield at `20b` with `1` charged branch probe; `1,000 / 1,000` full deck-orbit pushforward cancellations verified `[pcc:unverified]` | Refuted ($\Gamma$-coset drift & branch work conservation) `[pcc:unverified]` |

---

## 2. Panel 1 — `ECDLP-IDEA-159` (Conormal-Polar & Relative Jacobian Generic-Stalk Audit)

Across `48` ordinary prime-order curves (`10b..18b`: $p \in \{1031, 4099, 16411, 65537, 131101, 262147\}$, `24` Stream `A` + `24` Stream `A'`) and arities $m \in \{3, 4, 5\}$, we evaluated `57,600` all-distinct generic étale incidence witnesses (`9,600` per stream-arity cell), `28,800` ramified diagonal/anti-diagonal source pairs, `599` 2-torsion witnesses across `12` auxiliary even-order curves, and `4,800` planted nodal/cuspidal toric Rees blowup controls `[pcc:unverified]`:

| Stream | Arity $m$ | Curves | Étale Witnesses | $J_{\mathrm{Fit}}^{(m)}$ Unit | $J_{\mathrm{Semaev}}^{(m)}$ Unit | $\partial_z S_3 = -4 y_1 y_2$ Mismatches | Single $\Delta_{L^{(1)}} \ne 0$ | 3-Proj $J_{\mathrm{pol}}^{(m)}$ Unit | Ramified Collisions |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `A` | 3 | 24 | 9,600 | 9,600 | 9,600 | 0 | 9,599 | 9,600 | 4,800 / 4,800 `[pcc:unverified]` |
| `A` | 4 | 24 | 9,600 | 9,600 | 9,600 | 0 | 9,598 | 9,600 | 4,800 / 4,800 `[pcc:unverified]` |
| `A` | 5 | 24 | 9,600 | 9,600 | 9,600 | 0 | 9,597 | 9,600 | 4,800 / 4,800 `[pcc:unverified]` |
| `A'` | 3 | 24 | 9,600 | 9,600 | 9,600 | 0 | 9,599 | 9,600 | 4,800 / 4,800 `[pcc:unverified]` |
| `A'` | 4 | 24 | 9,600 | 9,600 | 9,600 | 0 | 9,597 | 9,600 | 4,800 / 4,800 `[pcc:unverified]` |
| `A'` | 5 | 24 | 9,600 | 9,600 | 9,600 | 0 | 9,599 | 9,600 | 4,800 / 4,800 `[pcc:unverified]` |
| **Total** | **3..5** | **48** | **57,600** | **57,600 (100.00%)** | **57,600 (100.00%)** | **0** | **57,589 (99.98%)** | **57,600 (100.00%)** | **28,800 / 28,800 (100.00%)** `[pcc:unverified]` |

- **Generic-Stalk Unitness & Single-Projection Cartier Zeros:** Both $J_{\mathrm{Fit}}^{(m)}$ and $J_{\mathrm{Semaev}}^{(m)}$ generate the unit stalk $\mathbb{F}_p$ on `57,600 / 57,600` (`100.00%`) generic étale witnesses with `0` mismatches against the Lean-checked derivative law $\partial_{x_3} S_3(x_1, x_2, z_{12}) = -4 y_1 y_2$ `[pcc:unverified]`. Single-direction polar determinants $\Delta_{L^{(1)}}$ vanish on `11 / 57,600` (`0.0191%`, $O(1/p)$ Cartier divisor density), and the 3-projection net $J_{\mathrm{pol}}^{(m)} = (\Delta_{L^{(1)}}, \Delta_{L^{(2)}}, \Delta_{L^{(3)}})$ is unit on `57,600 / 57,600` (`100.00%`) generic witnesses, leaving `0` exceptional Rees blowup atoms `[pcc:unverified]`.
- **Ramified Sub-Strata & Planted Toric Positive Control:** Empirical signed factor-base pair-diagonal density matches $1/B$ identically across `48` curves (`0.125000` at $B=8$, `0.062500` at $B=16$, `0.031250` at $B=32$), and `28,800 / 28,800` (`100.00%`) distinct ramified diagonal/anti-diagonal source pairs collide at identical exceptional valuation order `2` `[pcc:unverified]`. On `12` auxiliary even-order curves, `599 / 599` (`100.00%`) 2-torsion witnesses trigger exact $\partial_z S_3 = 0$ vanishing `[pcc:unverified]`. By contrast, the planted 3-branch nodal and cuspidal toric Rees blowup positive control recovers exact branch slopes in `4,800 / 4,800` (`100.00%`) trials `[pcc:unverified]`.

---

## 3. Panel 2 — `ECDLP-IDEA-158` (Kummer Orientation, Branch Deletion & Sparse WNU Search)

### 3.1 Gate 2A: 4-State Kummer Orientation & 7-Atom `S_3` Faithful Signed Addition
- **Exhaustive Sweeps (`16` curves, $p \in \{1031, 4099\}$):** Across all `41,116` group elements, 4 adjacent Kummer abscissas $\mathrm{Enc}(A) = (x(A), x(A+P), x(A+2P), x(A+3P))$ produce `0` collisions and `0` mismatches on the 6-atom $S_3$ domain relation `[pcc:unverified]`.
- **Sampled Orientation & 7-Atom `Add_D` (`48` curves, `10b..18b`):** Across `24,000` sampled point pairs, the $x$-shift formula recovers exact signed $A \in E(\mathbb{F}_p)$ in `24,000 / 24,000` (`100.00%`) trials, the 7-atom $S_3$ gadget accepts `24,000 / 24,000` (`100.00%`) true sums $C = A + B$, and rejects `71,964 / 71,964` (`100.00%`) distinct sign-flipped alternatives `[pcc:unverified]`.

### 3.2 Gate 2B: Exhaustive Proper Sign-Branch Deletion Lift-Invariance Audit
Across all `48` ordinary curves, every proper non-empty subset of the $L_m = 2^{m-1}$ signed summation branch hyperplanes fails $x$-only quotient lift-invariance (`3,158,496 / 3,158,496` = `100.00%`) `[pcc:unverified]`:

| Arity $m$ | Signed Branches $L_m = 2^{m-1}$ | Proper Non-Empty Subsets | Curves | Curve-Subsets Checked | Lift-Invariance Failures | Failure Rate |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 4 | 14 | 48 | 672 | 672 | 100.00% `[pcc:unverified]` |
| 4 | 8 | 254 | 48 | 12,192 | 12,192 | 100.00% `[pcc:unverified]` |
| 5 | 16 | 65,534 | 48 | 3,145,632 | 3,145,632 | 100.00% `[pcc:unverified]` |
| **Total** | — | — | **48** | **3,158,496** | **3,158,496** | **100.00%** `[pcc:unverified]` |

### 3.3 Gate 2C: Induced Sparse Factor-Base WNU Polymorphism Search (`96` Cells)
Across `24` ordinary curves (`12` Stream `A` + `12` Stream `A'`) and $|F_x| \in \{4, 5, 6, 7\}$ (`96` cells, strict `50,000`-node cap), exact forward-checking backtracking discovers a non-affine idempotent ternary WNU in `96 / 96` (`100.00%`) planted semilattice controls, whereas `0 / 96` (`0.00%`) non-degenerate induced Kummer templates admit ANY preserving ternary WNU (pruned immediately at `4..7` nodes by the doubling obstruction $S_3(u,u,u) = -\psi_3(u) \ne 0$) `[pcc:unverified]`:

| $|F_x|$ | Cells | Planted Non-Affine WNU Found | Planted Mean Nodes | Blind Single-Slice Vacuous WNU (`<=1` Edge) | Non-Degenerate Kummer WNU Survivors | Non-Degenerate Mean Nodes | Oriented-Lift Non-Projection Affine Survivors |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 24 | 24 / 24 | 50.00 | 24 / 24 (`24`) | 0 / 24 | 4.00 | 0 `[pcc:unverified]` |
| 5 | 24 | 24 / 24 | 130.00 | 24 / 24 (`24`) | 0 / 24 | 5.00 | 0 `[pcc:unverified]` |
| 6 | 24 | 24 / 24 | 280.00 | 24 / 24 (`23`) | 0 / 24 | 6.00 | 0 `[pcc:unverified]` |
| 7 | 24 | 24 / 24 | 532.00 | 22 / 24 (`22`) | 0 / 24 | 7.00 | 0 `[pcc:unverified]` |
| **Total** | **96** | **96 / 96 (100.00%)** | — | **94 / 96 (`93`)** | **0 / 96 (0.00%)** | — | **0** `[pcc:unverified]` |

Blind single-target slices $S_3|_{F_x^2 \times \{x(R)\}}$ exhibit vacuous WNU survival on `94 / 96` cells solely because `93 / 96` slices contain `<= 1` undirected edge on a sparse random target, collapsing immediately to `0 / 96` once the induced factor-base relation $S_3|_{F_x^3}$ is included `[pcc:unverified]`.

---

## 4. Panel 3 — `ECDLP-IDEA-010` (Torsor Deck-Orbit Canonicalization vs $W = 16$ Pollard $\rho$)

All `1,240 / 1,240` (`100.00%`) cold ECDLP solves across Regime I (`1,000` solves over `25` `(bits, d)` cells $\times$ `8` targets $\times$ `5` arms) and Regime II (`240` solves over `10` `(bits, d)` cells $\times$ `8` targets $\times$ `3` arms) satisfy `[x]P == Q`, with `0` false pushforward certificates, `1,000 / 1,000` corrupted negative-control certificates rejected, and `1,000 / 1,000` full deck-orbit pushforward cancellations confirmed `[pcc:unverified]`.

### 4.1 Regime I: Split $\Gamma(\mathbb{F}_p) \cong \mathbb{Z}/d\mathbb{Z}$ Vélu Torsor Covers (`12b..20b`, Selected Rungs & Full `20b` Ladder)

| Bits | $d$ | $N$ | $B$ | Coset Defect | Can / Abl Yield | Exh / Abl Yield | Pollard $\rho$ `ops30` (`us`) | Ablated IC `ops30` (`us`) | Oracle PosCtrl `ops30` | Exhaustive IC `ops30` (`us`) | Canonical IC `ops30` (`us`) | Can / $\rho$ `ops30` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 2 | 3,109 | 20 | 0.5000 | 0.5639 | 0.9946 | 48,729 (`127`) | 20,342 (`79`) | 58,774 | 59,039 (`185`) | 103,418 (`315`) | 2.12x `[pcc:unverified]` |
| 12 | 7 | 3,049 | 20 | 0.8750 | 0.1566 | 1.0036 | 48,739 (`142`) | 23,637 (`101`) | 407,732 | 408,801 (`1,488`) | 3,088,215 (`11,508`) | 63.36x `[pcc:unverified]` |
| 16 | 2 | 49,297 | 50 | 0.5000 | 0.5049 | 1.0068 | 70,154 (`229`) | 135,891 (`631`) | 433,971 | 436,048 (`1,556`) | 862,705 (`2,983`) | 12.30x `[pcc:unverified]` |
| 16 | 7 | 49,177 | 50 | 0.8500 | 0.1574 | 1.0366 | 70,761 (`264`) | 152,815 (`689`) | 3,780,330 | 3,790,100 (`14,240`) | 25,780,115 (`96,781`) | 364.33x `[pcc:unverified]` |
| 18 | 2 | 197,077 | 80 | 0.5000 | 0.5076 | 1.0000 | 83,254 (`307`) | 465,895 (`2,022`) | 1,976,794 | 1,983,936 (`7,077`) | 4,536,753 (`15,742`) | 54.49x `[pcc:unverified]` |
| 18 | 7 | 196,799 | 80 | 0.8500 | 0.1597 | 1.0660 | 82,320 (`344`) | 529,349 (`2,517`) | 9,599,687 | 9,626,055 (`38,910`) | 62,829,263 (`243,934`) | 763.23x `[pcc:unverified]` |
| 20 | 2 | 785,779 | 128 | 0.4850 | 0.5070 | 1.0000 | 98,610 (`416`) | 1,306,537 (`6,180`) | 3,970,860 | 3,993,596 (`16,494`) | 7,123,825 (`27,648`) | 72.24x `[pcc:unverified]` |
| 20 | 3 | 786,901 | 128 | 0.6750 | 0.3356 | 1.0038 | 97,260 (`405`) | 1,137,381 (`5,401`) | 7,735,352 | 7,767,077 (`34,075`) | 22,873,455 (`100,121`) | 235.18x `[pcc:unverified]` |
| 20 | 4 | 786,307 | 128 | 0.7900 | 0.2590 | 0.9721 | 99,767 (`426`) | 1,287,432 (`6,007`) | 10,818,112 | 10,861,170 (`45,084`) | 44,572,774 (`180,863`) | 446.77x `[pcc:unverified]` |
| 20 | 5 | 787,069 | 128 | 0.8100 | 0.2012 | 1.0437 | 98,923 (`426`) | 1,342,204 (`6,309`) | 17,386,491 | 17,449,614 (`69,208`) | 85,862,101 (`339,654`) | 867.97x `[pcc:unverified]` |
| 20 | 7 | 786,271 | 128 | 0.8600 | 0.1429 | 1.0158 | 99,527 (`441`) | 1,315,090 (`6,318`) | 28,069,014 | 28,147,218 (`110,128`) | 215,206,549 (`840,765`) | 2,162.29x `[pcc:unverified]` |

- **Coset-Homomorphism Drift & Yield Collapse:** Across all five bit rungs (`12b..20b`), mean scalar-blind canonical $\Gamma$-coset defect equals `0.5000` at $d=2$ (theoretical $(d-1)/d = 0.5000$) and `0.8530` at $d=7$ (theoretical $6/7 = 0.8571$), reducing per-trial relation yield to `0.5161x` at $d=2$ and `0.1546x` at $d=7$ (`0.1429x` at `20b`, matching $1/7 = 0.1429$) `[pcc:unverified]`.
- **Branch-Catalog Work Conservation & Dominance by $W=16$ Pollard $\rho$:** Both `exhaustive_branch_ic` and `oracle_branch_posctrl` restore `0.972x..1.044x` per-target yield at `20b`, yet still incur full degree-$d$ fiber root-finding and lifting costs (`10.86M` pooled `ops30` vs `1.31M` for `cover_ablated_base_ic` and `98.9k` for $W=16$ `cyclefree_pollard_rho`) `[pcc:unverified]`. Pooled `20b` median ratios relative to Pollard $\rho$ are `13.21x` (`cover_ablated_base_ic`), `109.79x` (`exhaustive_branch_ic`), `450.58x` (`canonical_deck_orbit_ic` pooled), and `2,162.29x` (`canonical_deck_orbit_ic` at $d=7$), with matching Stream `A` vs `A'` replication (`215.2M` vs `217.2M` `ops30` at `20b, d=7`) `[pcc:unverified]`.

### 4.2 Regime II: Non-Split Prime-Order $[d]_E : E \to E$ Torsor Covers ($\Gamma(\mathbb{F}_p) = \{\mathcal{O}\}$)
Across all `10` cells (`16b` and `20b`, $d \in \{2, 3, 4, 5, 7\}$, `240` cold solves), rational fiber size equals `1` identically (`10 / 10`), and trial-yield parity against `cover_ablated_base_ic` is `1.000000` in every cell (`10 / 10`), while the added `[d^{-1} mod N]` lift raises `20b` median `ops30` from `1.21M..1.36M` (ablated) to `7.79M..9.39M` (non-split `[d]_E`) vs `95.2k..105.0k` for $W=16$ Pollard $\rho$ (`79x..89x` slower) `[pcc:unverified]`.

---

## 5. Lean 4 Formalization Map (`lean/ConormalWnuTorsor.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` clean, `35` proved theorems, `0 sorry`, `0` custom axioms; `#print axioms` audit shows only `Classical.choice`, `Quot.sound`, `propext`) `[pcc:unverified]`:

- **Section 1 (`ECDLP-IDEA-159`, `10` theorems):** `field_ideal_one_mem_of_nonzero`, `field_ideal_eq_top_of_nonzero`, `field_generic_stalk_dichotomy`, `rees_chart_ratio_well_defined_on_unit_stalk`, `rees_chart_ratio_unique`, `semaev3_symm_12`, `semaev3_symm_23`, `semaev3_partial_z_chord_identity`, `semaev3_partial_z_ne_zero_on_etale`, `diagonal_ramified_leading_coeff_collision`, `nodal_blowup_strict_transform_separates_branches` (`11` theorems total) `[pcc:unverified]`.
- **Section 2 (`ECDLP-IDEA-158`, `13` theorems):** `kummer_xshift_sign_identity`, `kummer_xshift_formula_field`, `kummer_xshift_uniquely_determines_yA`, `kummer_negation_flips_shifted_abscissa`, `semaev3_diagonal_eq_neg_psi3`, `wnu_doubling_triple_forces_diagonal`, `no_ternary_wnu_on_prime_order_kummer_doubling`, `sign_flip_transitivity_on_branches`, `zmod_maltsev_identities`, `commring_maltsev_preserves_add_and_not_wnu`, `affine_ternary_wnu_unique_average`, `semilattice_min_is_idempotent_nonaffine_wnu`, `signed_branch_and_proper_subset_counts`, `projection_not_ternary_wnu` (`14` theorems total) `[pcc:unverified]`.
- **Section 3 (`ECDLP-IDEA-010`, `10` theorems):** `torsor_deck_orbit_averaging_law`, `orbit_atom_pushforward_collapse`, `two_mul_rangeNatSum`, `cyclic_odd_deck_sum_mod_zero`, `cyclic_even_deck_sum_mod_half`, `coprime_mul_injective_zmod`, `coprime_mul_unique_singleton_fiber`, `coprime_mul_homomorphic_relation_equivalence`, `split_torsor_coset_consistency_condition`, `explicit_branch_catalog_work_conservation` (`10` theorems total; `11 + 14 + 10 = 35` theorems) `[pcc:unverified]`.

---

## 6. Reproducibility, Scope & Limits

- **Scope:** Public synthetic ordinary prime-field curves (`10b..20b`, $N$ prime, $j \notin \{0, 1728\}$), zero-dep `#![forbid(unsafe_code)]` Rust (`1.98.0`), zero-dep core Lean 4 (`v4.34.1`). No production keys or non-public targets were used `[pcc:unverified]`.
- **Limits:** `IDEA-158` backtracking WNU search (`|F_x| in {4..7}`) is exact within `50,000` nodes (actually pruning all `96` non-degenerate Kummer instances in `4..7` nodes), and the algebraic impossibility theorem `no_ternary_wnu_on_prime_order_kummer_doubling` holds unconditionally for all prime-order curves devoid of 3-torsion containing any doubling pair `[pcc:unverified]`. `IDEA-010` covers cyclic degree-$d$ covers $d \in \{2,3,4,5,7\}$ over `12b..20b`; larger-degree non-cyclic covers obey the same deck-coset obstruction proved in `split_torsor_coset_consistency_condition` and `explicit_branch_catalog_work_conservation` `[pcc:unverified]`.
- **Re-run:** `cargo test --release --manifest-path research/prime_field_conormal_wnu_torsor_descent_20261223/native/Cargo.toml && lake --dir research/prime_field_conormal_wnu_torsor_descent_20261223/lean build && /home/adamburan/work/otto/bin/otto --lab research/prime_field_conormal_wnu_torsor_descent_20261223/otto audit --reverify` `[pcc:unverified]`.
