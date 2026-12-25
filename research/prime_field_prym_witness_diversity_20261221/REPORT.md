# Prime-Field Prym-Variety Witness Relation Diversity & Atom-Log Identifiability (`PRYM-WITNESS-RELATION-DIVERSITY-20261221`)

- **Study ID:** `PRYM-WITNESS-RELATION-DIVERSITY-20261221` `[pcc:unverified]`
- **Branch:** `research/prime-prym-witness-diversity-20261221` `[pcc:unverified]`
- **Lead Atlas Target:** `LEAD-ICP-prym-witness-relation-diversity` (`open_blocked` prime-field index-calculus lead on bielliptic / `(2,2)`-glued genus-2 Prym witness diversity, involution-pair rank collapse, and target-`Q` attachment) `[pcc:unverified]`
- **Falsifier Verdict:** **FALSIFIER NOT FIRED (`false`) — `LEAD-ICP-prym-witness-relation-diversity` CLOSED (`negative-for-this-protocol`)** `[pcc:unverified]`
- **Standing:** Public synthetic toy prime-field curves only (`p in {257, 1009, 4099, 16411}`). Every empirical measurement, count, ratio, slope, and finding in this report carries `[pcc:unverified]`. Zero `PCC` claim identifiers are minted `[pcc:unverified]`.

## 1. Executive Summary

`LEAD-ICP-prym-witness-relation-diversity` recorded an unlocated owner-brief observation (`4,587,520` attempts reducing `97` and `67` accepted witnesses to `13` and `9` distinct equations with rank deficit below `|B|`) and remained blocked pending a genuine prime-field genus-2 Prym witness diversity census plus a prescribed target-`Q` attachment comparison against native genus-1 baselines `[pcc:unverified]`.

Executing `4,400,000` naive anti-invariant `im(1 - iota_1)` Prym witness attempts, `1,200,000` odd-cubic `V(X) = v_3 X^3 + v_1 X` pencil attempts, `56,674,515` target-`Q`-attached symmetry-broken Prym Cantor trials, and `320,487` matched native genus-1 Semaev `S_3` trials across `24` structural cells (`2` cover families x `4` prime rungs `p in {257, 1009, 4099, 16411}` x `3` atom factor-base sizes `|B| in {16, 24, 32}`) and `2` independent A/A replicates (`48` blind `(G, Q)` DLP instances) settles both structural hazards `[pcc:unverified]`:

1. **Hazard 1 Reproduced & Proved (`unfolded_naive_prym_witness`):** Every anti-invariant Prym witness in `im(1 - iota_1) subset ker(phi_1)` over `|B| = 2k` involution-paired lift atoms `{P_i^+, P_i^-}` satisfies `row[2i] + row[2i + 1] = 0 (mod r)` (`0` parity violations in `4,400,000` attempts), annihilating `k = |B|/2` linearly independent `2`-sparse parity vectors `e_{2i} + e_{2i+1}` plus the homogeneous `E_2` log vector `[pcc:unverified]`. Matrix rank never exceeds `|B|/2 - 1` (`7/16 = 43.75%`, `11/24 = 45.83%`, `15/32 = 46.875%`), `0` individual unfolded atom logarithms are identifiable across all `24/24` cells, and static `F_C`-only sampling suffers extreme equation duplication — reaching `41,180` accepted witnesses collapsing onto `5` distinct equations (`duplication_ratio = 8,236.0x`, `rank = 4/16`) at `1,000,000` attempts on `(p = 1009, |B| = 16)` `[pcc:unverified]`.
2. **Hazard 1 Cured (`symmetry_broken_attached_prym`):** Folding `V_4`/`iota_1` orbits onto the canonical quotient basis `B_folded = phi_2(F_C)` (`k = |B|/2` columns), pulling back walked targets `R_j = [a_j]G + [b_j]Q` as `F_p`-rational balanced Mumford divisors `(X^2 - s_2, k_3 X)`, and breaking `iota_1` symmetry via `0`-unknown ergodic `E_1`-coset shifts `phi_1^(pull)(S_1)` produces non-even residual quadratics (`u_1 = 2 k_3 y_1 != 0`) that couple distinct orbits `[pcc:unverified]`. This restores **`100%` folded atom-log identifiability (`rank_atoms == |B|/2` on `48/48` runs)** and **`48/48` (`100%`) blind `[x_rec]G == Q` recoveries** across both cofactor-even bielliptic Prym covers (`#E_2 = 2r`) and universal `(2,2)`-self-gluing prime-order covers (`#E = r`) `[pcc:unverified]`.
3. **Hazard 2 Fatal (`Theta(p / |B|)` Clifford–Riemann–Roch Prym Residual Tax):** Despite full batch-inversion parity and `0`-inversion projective Mumford filtering, genus-2 balanced reduction requires two simultaneous degree-1 factors on `C` (`P_hit = Theta((|B|/p)^2)`) versus `Theta(|B|/p)` per fiber pair for native genus-1 Semaev `S_3` on `E_2(F_p)` `[pcc:unverified]`. Across `p in {1009, 4099, 16411}`, `symmetry_broken_attached_prym` costs **`42.3x–226.7x` (`p = 1009`)**, **`221.9x–902.3x` (`p = 4099`)**, and **`979.1x–5,194.7x` (`p = 16411`)** more charged `F_p` multiplications per linearly independent relation than `native_s3_pure_ic` (and **`9,465x–45,127x`** more per cold solve at `p = 16411` than `cyclefree_pollard_rho`, which records `0` 2-cycles across `48/48` solves) `[pcc:unverified]`. It beats `S_3` or `rho` on **`0 / 3` prime rungs `p >= 1009`**, leaving the pre-registered falsifier unfired `[pcc:unverified]`.

## 2. Kernel-Checked Core Lean 4.34.1 Formalization (`lean/PrymWitnessRank.lean`)

`lean/PrymWitnessRank.lean` compiles with zero external dependencies under `leanprover/lean4:v4.34.1` (`lake build` exit `0`, `0 sorry`, standard core axioms `{propext, Classical.choice, Quot.sound}` only) `[pcc:unverified]`:

| Theorem Group (`PrymWitnessRank.lean`) | Formalized Statement Over Arbitrary `CommRing R` | Status |
| :--- | :--- | :--- |
| `phi1_maps_to_E1`, `reciprocal_chart_maps_to_C_rec`, `phi2_maps_to_E2` | `(X, Y)` on `C : Y^2 = a_6 X^6 + a_4 X^4 + a_2 X^2 + a_0` projects via `(X^2, Y)` to `E_1` and via `(1/X^2, Y/X^3)` (factoring through `(1/X, Y/X^3)` on `C_rec`) to `E_2` | Kernel-checked `[pcc:unverified]` |
| `iota1_projection_action`, `iota2_deck_projection_action`, `palindromic_reciprocal_involution` | `iota_1(-X, Y)` fixes `phi_1` (`+1` on `E_1`) and negates `phi_2` (`-1` on `E_2`); `iota_2_deck(-X, -Y)` fixes `phi_2` and negates `phi_1`; palindromic `(1/X, Y/X^3)` swaps `phi_1, phi_2` | Kernel-checked `[pcc:unverified]` |
| `projective_balanced_mumford_division` | Closed-form `0`-inversion cubic `V_num(X)` satisfies `(s_2 - s_1)^2 F_6(X) - V_num(X)^2 = (X^2 - s_1)(X^2 - s_2)(u_2 X^2 + u_1 X + u_0)` | Kernel-checked `[pcc:unverified]` |
| `anti_invariant_factors_through_half_dim`, `anti_invariant_annihilates_pairSumBasis`, `invariant_annihilates_pairDiffBasis` | Every `m x (2k)` anti-invariant Prym matrix (`A[r, 2i] + A[r, 2i+1] = 0`) factors through `R^k` and annihilates all `k` vectors `e_{2i} + e_{2i+1}` (dually `e_{2i} - e_{2i+1}`) | Kernel-checked `[pcc:unverified]` |
| `pairSumBasis_linear_independent`, `pairDiffBasis_linear_independent`, `anti_invariant_atom_log_non_identifiable` | `{e_{2i} + e_{2i+1}}_{i < k}` are linearly independent (`rank <= |B|/2`), and for any `z`, orbit `i`, and `target : R`, `exists z'` with `A z' = A z` and `z'_{2i} = target` for all `m` | Kernel-checked `[pcc:unverified]` |

## 3. Empirical Results Across All `24` Cells & `10^6`-Attempt Traces

### 3.1 `1,000,000`-Attempt Naive Prym Scaling Traces (`Arm (a)`)

Static `F_C`-only `im(1 - iota_1)` Mumford reduction (`|B| = 16`, `k = 8`) freezes in rank by `1,000` attempts on `(Family I, p = 1009)` and starves completely on `(Family II, p = 4099)` (`0` parity violations, `0` identifiable atoms) `[pcc:unverified]`:

| Trace Cell (`|B| = 16`) | Attempts | Accepted Witnesses | Distinct Equations | Duplication Ratio | Mod-`r` Rank (`rank / |B|`) | Nullity | Identifiable Atoms |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `bielliptic` (`p = 1009, r = 521`) | `1,000` | `41` | `5` | `8.20x` | `4 / 16` (`0.2500`) | `12` | `0 / 16` `[pcc:unverified]` |
| `bielliptic` (`p = 1009, r = 521`) | `10,000` | `373` | `5` | `74.60x` | `4 / 16` (`0.2500`) | `12` | `0 / 16` `[pcc:unverified]` |
| `bielliptic` (`p = 1009, r = 521`) | `100,000` | `4,066` | `5` | `813.20x` | `4 / 16` (`0.2500`) | `12` | `0 / 16` `[pcc:unverified]` |
| `bielliptic` (`p = 1009, r = 521`) | `1,000,000` | `41,180` | `5` | `8,236.00x` | `4 / 16` (`0.2500`) | `12` | `0 / 16` `[pcc:unverified]` |
| `self_gluing` (`p = 4099, r = 4049`) | `1,000..1,000,000` | `0` | `0` | `0.00x` | `0 / 16` (`0.0000`) | `16` | `0 / 16` `[pcc:unverified]` |

### 3.2 Complete `24`-Cell 4-Arm Panel (`rep = 0` Shown; `48 / 48` Blind Solves Verified Across `rep in {0, 1}`)

Every cell ran `100,000` `im(1 - iota_1)` attempts + `50,000` odd-cubic pencil attempts in Arm (a), planted `3|B|`-row positive control (`24/24` full rank `|B| - 1`), and blind `(G, Q)` solves in Arms (b), (c), (d) (`charged_fp_muls = fmul + fsqr + 10 * finv`) `[pcc:unverified]`:

| Family | `p` (`r`) | `|B|` (`k`) | Naive Acc / Dist (`Dup`) | Naive Rank (`ID`) | Prym Trials (`rep0`) | Prym Muls / Indep Rel | Native `S_3` Muls / Indep Rel | Prym / `S_3` Overhead | Rho Cold Solve Muls (`2-cyc`) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `bielliptic` | `257` (`131`) | `16` (`8`) | `8877 / 11` (`807.0x`) | `7/16` (`0`) | `1,262` | `8,487.0` | `349.4` | `24.29x` | `4,228` (`0`) `[pcc:unverified]` |
| `bielliptic` | `257` (`131`) | `24` (`12`) | `15128 / 54` (`280.1x`) | `11/24` (`0`) | `534` | `3,347.6` | `249.8` | `13.40x` | `4,458` (`0`) `[pcc:unverified]` |
| `bielliptic` | `257` (`131`) | `32` (`16`) | `21166 / 175` (`120.9x`) | `15/32` (`0`) | `633` | `2,902.8` | `169.6` | `17.12x` | `5,373` (`0`) `[pcc:unverified]` |
| `bielliptic` | `1009` (`521`) | `16` (`8`) | `4218 / 5` (`843.6x`) | `4/16` (`0`) | `22,124` | `115,171.2` | `795.6` | `144.77x` | `5,518` (`0`) `[pcc:unverified]` |
| `bielliptic` | `1009` (`521`) | `24` (`12`) | `4694 / 17` (`276.1x`) | `8/24` (`0`) | `14,479` | `52,806.7` | `489.2` | `107.96x` | `5,349` (`0`) `[pcc:unverified]` |
| `bielliptic` | `1009` (`521`) | `32` (`16`) | `5600 / 45` (`124.4x`) | `15/32` (`0`) | `11,815` | `33,191.7` | `351.0` | `94.56x` | `6,197` (`0`) `[pcc:unverified]` |
| `bielliptic` | `4099` (`2087`) | `16` (`8`) | `1092 / 1` (`1092.0x`) | `1/16` (`0`) | `214,897` | `1,006,585.8` | `3,602.1` | `279.44x` | `7,150` (`0`) `[pcc:unverified]` |
| `bielliptic` | `4099` (`2087`) | `24` (`12`) | `852 / 3` (`284.0x`) | `3/24` (`0`) | `134,492` | `436,911.0` | `1,466.5` | `297.94x` | `8,658` (`0`) `[pcc:unverified]` |
| `bielliptic` | `4099` (`2087`) | `32` (`16`) | `492 / 5` (`98.4x`) | `5/32` (`0`) | `103,406` | `257,191.8` | `973.2` | `264.26x` | `8,019` (`0`) `[pcc:unverified]` |
| `bielliptic` | `16411` (`8161`) | `16` (`8`) | `0 / 0` (`0.0x`) | `0/16` (`0`) | `7,313,545` | `37,346,929.7` | `7,189.4` | `5,194.69x` | `10,841` (`0`) `[pcc:unverified]` |
| `bielliptic` | `16411` (`8161`) | `24` (`12`) | `0 / 0` (`0.0x`) | `0/24` (`0`) | `3,957,981` | `13,993,238.9` | `5,799.2` | `2,412.95x` | `10,630` (`0`) `[pcc:unverified]` |
| `bielliptic` | `16411` (`8161`) | `32` (`16`) | `458 / 3` (`152.7x`) | `3/32` (`0`) | `2,514,239` | `6,798,353.7` | `4,202.2` | `1,617.80x` | `9,320` (`0`) `[pcc:unverified]` |
| `self_gluing` | `257` (`281`) | `16` (`8`) | `2935 / 3` (`978.3x`) | `3/16` (`0`) | `2,780` | `16,430.0` | `442.9` | `37.10x` | `4,833` (`0`) `[pcc:unverified]` |
| `self_gluing` | `257` (`281`) | `24` (`12`) | `5074 / 20` (`253.7x`) | `11/24` (`0`) | `1,934` | `7,974.8` | `335.8` | `23.75x` | `4,886` (`0`) `[pcc:unverified]` |
| `self_gluing` | `257` (`281`) | `32` (`16`) | `8687 / 74` (`117.4x`) | `15/32` (`0`) | `888` | `3,014.9` | `271.3` | `11.11x` | `4,828` (`0`) `[pcc:unverified]` |
| `self_gluing` | `1009` (`1013`) | `16` (`8`) | `0 / 0` (`0.0x`) | `0/16` (`0`) | `31,335` | `163,119.7` | `1,178.8` | `138.38x` | `6,783` (`0`) `[pcc:unverified]` |
| `self_gluing` | `1009` (`1013`) | `24` (`12`) | `2007 / 7` (`286.7x`) | `5/24` (`0`) | `18,052` | `65,453.8` | `972.2` | `67.33x` | `6,412` (`0`) `[pcc:unverified]` |
| `self_gluing` | `1009` (`1013`) | `32` (`16`) | `3463 / 25` (`138.5x`) | `12/32` (`0`) | `14,028` | `38,897.2` | `920.2` | `42.27x` | `6,680` (`0`) `[pcc:unverified]` |
| `self_gluing` | `4099` (`4049`) | `16` (`8`) | `0 / 0` (`0.0x`) | `0/16` (`0`) | `295,739` | `1,399,631.7` | `5,074.3` | `275.83x` | `8,191` (`0`) `[pcc:unverified]` |
| `self_gluing` | `4099` (`4049`) | `24` (`12`) | `161 / 1` (`161.0x`) | `1/24` (`0`) | `413,735` | `1,355,105.3` | `2,747.5` | `493.22x` | `8,833` (`0`) `[pcc:unverified]` |
| `self_gluing` | `4099` (`4049`) | `32` (`16`) | `442 / 4` (`110.5x`) | `4/32` (`0`) | `260,551` | `652,900.7` | `1,346.9` | `484.75x` | `8,273` (`0`) `[pcc:unverified]` |
| `self_gluing` | `16411` (`16657`) | `16` (`8`) | `0 / 0` (`0.0x`) | `0/16` (`0`) | `7,817,442` | `40,565,551.1` | `15,530.6` | `2,611.98x` | `9,049` (`0`) `[pcc:unverified]` |
| `self_gluing` | `16411` (`16657`) | `24` (`12`) | `0 / 0` (`0.0x`) | `0/24` (`0`) | `5,465,747` | `19,635,481.5` | `8,374.9` | `2,344.56x` | `9,816` (`0`) `[pcc:unverified]` |
| `self_gluing` | `16411` (`16657`) | `32` (`16`) | `0 / 0` (`0.0x`) | `0/32` (`0`) | `3,122,405` | `8,578,860.3` | `7,321.5` | `1,171.73x` | `20,380` (`0`) `[pcc:unverified]` |

## 4. Controls, Predictions P1–P5, Otto Lab & Benchrec Audit

- **Evaluation of frozen predictions `P1`–`P5`:**
  - `P1` (**Confirmed**): `rank_max <= |B|/2 - 1` (`<= 0.46875 |B|`), `0` parity/log violations, and `0` identifiable unfolded atoms across all `24/24` cells and `10^6`-attempt traces `[pcc:unverified]`.
  - `P2` (**Confirmed**): non-starved `im(1 - iota_1)` duplication ratios span `98.4x–1,092.0x` at `10^5` attempts (`8,236.0x` at `10^6` attempts), and odd-cubic `V(X) = v_3 X^3 + v_1 X` `2`-orbit pencils collapse `620 -> 20` (`31.0x`) and `341 -> 9` (`37.9x`) at `p = 257` before starving at larger `p` `[pcc:unverified]`.
  - `P3` (**Confirmed**): `symmetry_broken_attached_prym` achieves `rank_atoms == |B|/2` (`100%` folded atom logs verified on-curve) and `48/48` (`100%`) blind `[x_rec]G == Q` recoveries across both `rep = 0` and `rep = 1` `[pcc:unverified]`.
  - `P4` (**Confirmed; falsifier NOT fired**): `symmetry_broken_attached_prym / native_s3_pure_ic` cost per independent relation exceeds `1.0x` on all `48/48` runs (`42.3x–226.7x` at `p = 1009`, `221.9x–902.3x` at `p = 4099`, `979.1x–5,194.7x` at `p = 16411`, with identical direction under raw `fmul + fsqr`), beating `S_3` or `rho` on `0/3` rungs `p >= 1009` `[pcc:unverified]`.
  - `P5` (**Confirmed**): `0` Pollard `rho` 2-cycles across `48/48` runs; A/A summed `charged_fp_muls_per_indep_rel` drift is `22.24% <= 25%` (`symmetry_broken_attached_prym`) and `12.17% <= 25%` (`native_s3_pure_ic`); projective-vs-polynomial Cantor unit cross-checks have `0` mismatches; and `PrymWitnessRank.lean` builds with `0 sorry` `[pcc:unverified]`.
- **Otto Lab (`otto_lab/`) & Clean-Tree Benchrec (`benchmarks/records/20261222T0625Z-prime-prym-witness-diversity.json`):** `H1` (`identifiability`, `96/96` runs + `96/96` independent validator replay) judged **`supported` (`corroborated`, `+408.6%` rank ratio, A/A `0.0%`)**; `H2` (`cost_vs_baselines`, `54/54` runs on `p >= 1009`) judged **`refuted`**; all `3/3` formal & study-invariant claims (`O1` `V1-lean`, `O2` `V1-lean`, `O3` `V0-certificate`) **`accepted`**; facts `F1` (`observation`) and `F2` (`dead_end`) distilled; and `otto audit --reverify` exits `0` `[pcc:unverified]`.
