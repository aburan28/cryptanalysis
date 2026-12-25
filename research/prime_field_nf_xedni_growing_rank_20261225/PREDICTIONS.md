# Pre-registered Predictions: NF-XEDNI-GROWING-RANK-20261225

Date: 2026-12-25
Status: **FROZEN** before implementation, Lean formalization, and measurement.

All statements below are pre-experimental hypotheses (not measured claims).

1. **Panel 1 — Prop 3 Number-Field Lifts (`K in {Q(sqrt(-1)), Q(sqrt(-3)), Q(sqrt(2)), Q(2^{1/3})}`, `f in {1, 2}`, `10b..18b`):**
   - **Absolute-vs-relative height normalization matches Minkowski:** Across all `8` `(K, f)` strata (`3,200` exact `i128` LLL congruence lifts), the OLS slope of `h_abs(x_tilde)` vs `log p` will track `f / d` within `±0.12` (`~0.50` for quadratic split, `~1.00` for quadratic inert, `~0.33` for cubic split, `~0.67` for cubic inert), while the **relative** height slope `slope(h_K vs log p)` will track `f` within `±0.15` (`~1.00` for all four `f = 1` strata regardless of `d in {2, 3}`, and `~2.00` for all four `f = 2` strata), directly confirming degree-`d` invariance of Minkowski bit-volume and strict worsening for `f > 1`.
   - **Planted positive controls (`100.0%`):** All `80/80` planted small-height dependent `E(K)` tuples (`m in {3, 4}`, `max |n_i| <= 2`, across all `4` fields) will be recovered and certified with `100.0%` accuracy.
   - **Blind lifts yield zero excess:** Across `1,280` blind `m = 3, 4` trials, `0` non-trivial global `E_tilde(K)` dependencies will occur, and non-trivial mod-`mathfrak{p}` relations (after subtracting global collisions) will remain within generic `O(1/p^f)` (`z < 3.0`, `0` hits on `f = 2` and on `b >= 14`).

2. **Panel 2 — Prop 4 & Round 7–8 High-Rank `r in {6, 7, 8, 9, 10, 12}` & Reused-Mask Audit (`8b..14b`):**
   - **Planted rank-deficient positive controls (`100.0%`):** All `30/30` planted `r in {9, 10, 12}` dependent `E'(Q)` tuples (`max |n_i| <= 2`) will achieve `100.0%` cubic-rank-drop detection and `100.0%` exact small-coefficient dependency recovery.
   - **Linear cubic overdetermination at `r = 10, 12`:** `0%` (`0/256`) of blind `r in {10, 12}` lifted tuples will admit a non-trivial plane cubic (`rank = 10` full column rank), proving linear cubic fitting terminates sharply at `r = 9`.
   - **Curve-fit discriminant blowup & preregistered `T3` stabilization:** For `r in {6, 7, 8, 9}`, exact curve discriminant `log |Delta(E')|` will grow linearly with `r * log p` (steepest at `r = 9` tangent-origin); at `r = 9`, the preregistered unimodular `T3` basis will reduce the height ratio `rho_T3` substantially below `rho_raw` and well below Round 7's `4.94` threshold.
   - **Fresh-mask vs reused-mask yield & E2E cost dominance:** Across all `768` honest Xedni trials (`8b..14b`, `r = 6..12`, both mask models), after SA-05b global `E'(Q)` collision subtraction, non-trivial mod-`p` yield will remain at generic `O(1/p)` (`z < 3.0` on `b >= 10`), and total charged E2E `ops30` will strictly exceed matched cold `W = 16` `cyclefree_pollard_rho` (`> 1.0x`) in every `(b, r)` cell for both `fresh_mask` and `reused_mask`, with `256/256` (`100.0%`) verified rho/rho_aa solves and `0` A/A drift.

3. **Panel 3 — Concrete 256-Bit Silverman–Suzuki Rank-Growth Margin Audit (`r = 2..32`):**
   - Exact Theorem 1 `C_sharp` margins with `T = 16` will reproduce Closure Note checker margins (`+114.8` at `r = 2` through `+18.1` at `r = 6`, turning negative at `r = 7` `-27.8` through `r = 9` `-149.5` and continuing monotonically negative to `r = 32`).
   - Exact Silverman–Suzuki Prop 4 packing at `b = 256, T = 16` will require super-polynomial `X / lambda > 2^{25}` for `s <= 9`, only dropping to `X / lambda ~ 46.8` at `s = 32 = 256 / log2(256)` — where Weierstrass fitting is overdetermined by `27` equations and general plane-cubic fitting is overdetermined by `23` equations.
   - Petsche 2006 Thm 2 constant at `sigma = 1` will fall short of `c_req(r)` by `> 10^{13}` across `r >= 7`.

4. **Panel 4 — Zero-Dependency Core Lean 4 Formalization (`lean/NfXedniGrowingRank.lean`):**
   - `lake build` on `leanprover/lean4:v4.34.1` will succeed with `>= 26` kernel-checked theorems, `0 sorry`, zero external dependencies, and standard axioms only.
   - `FALSIFIER-NF-XEDNI-GROWING-RANK` will **NOT** trigger (`falsifier_triggered = false`), and full Panel 1 + Panel 2 + Panel 3 execution will complete in `< 40 s`.
