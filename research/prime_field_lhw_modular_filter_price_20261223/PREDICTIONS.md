# Pre-registered Predictions: LHW-MODULAR-FILTER-PRICE-20261223

Date: 2026-12-23
Status: **FROZEN** before implementation, Lean formalization, and measurement.

All statements below are pre-experimental hypotheses (not measured claims).

1. **Panel 1 exact identities & controls (`M1`, `M2`, `M5`, `EXP-LHW-9adf78`):**
   - Exact bit-position DP and independent exhaustive enumeration of `W(m, w)` will agree identically (`0` mismatches) on all `140` `(m, w, M)` cells (`7` regimes × `20` moduli), with `sum_sigma n_sigma == C(m, w)` and exact first-moment checksum `sum_{x in W} x == (2^m - 1) * C(m - 1, w - 1)`.
   - Every Mersenne (`2^k - 1`) and Fermat (`2^k + 1`) modulus with `w <= k <= m` will satisfy `G_M >= C(k, w)` (`M2`, zero violations), and every Mersenne modulus with `w < k` will strictly fold below `M`, satisfying `G_{2^k - 1} <= sum_{j=1}^w C(k, j) < 2^k - 1` (e.g., `G_255 <= 162 < 255` at `w = 4`, `G_1023 <= 385 < 1023`, `G_4095 <= 793 < 4095`).
   - Blocking positive control `P_c` (`x mod 255 in {17, 18, 19}`, `|P_c| = max(|W|, 2^{m/2 + 1})`) will achieve `G_255 = 3` and `C_255^worst / B = 3 / sqrt(255) = 0.1879 <= 0.25` across all `7` cells (`M5` PASS), and `D_255` will decrease strictly monotonically along the decay ladder `q in {0.0, 0.25, 0.50, 0.75, 1.0}`.
   - Disjoint-split representation-sum conservation will hold with `S_join(rho_M(W)) / (|L_1| * |L_2|) == 1.000000` across all `140` `(m, w, M)` cells (zero net pair-join savings).
   - Outcome `E1` (`H-LHW-371a91`): Across all `7` primary cells and all `20` moduli, `R_worst = min_M (C_M^worst / B) >= 0.50` everywhere (and non-fold prime `D_M / sqrt(M) < 1.0` for `M <= |W|`), closing class-`F_M` guess-and-kangaroo filtering.

2. **Panel 2 exact recovery & visible-control speedup (`planted_visible_mod_M_rep`):**
   - All `4,480 / 4,480` (`100%`) E2E prime-order `E(F_p)` solves across all `5` regimes `(20, 4), (24, 4), (24, 5), (32, 4), (32, 5)` will recover exact `x` satisfying `[x]P == Q`, `x < 2^m`, and `popcount(x) == w` in `< 20 s` total release runtime (well below the `40 s` budget).
   - When `x mod M` is visible (`planted_visible_mod_M_rep`), the modular representation filter will achieve **`~M`-fold** peak-table memory reduction (`|L_1| / M`), **`>= M`-fold** candidate-pair reduction vs full unfiltered `|L_1| * |L_2|`, and **`~2.0x–6.0x` lower `ops30`** than unfiltered `coppersmith_split_mitm` across all `(m, w, M)` cells.

3. **Panel 2 prime-order residue-guess erasure (`group_mod_M_rep_guess`):**
   - When `x mod M` is hidden in prime-order `E(F_p)`, iterating over `r in rho_M(W(m, w))` will completely erase the modular filtering gain across **every** modulus family (Mersenne `63, 255`, Fermat `65`, generic prime `61`) under **both** optimal descending-mass and canonical residue orderings.
   - Even under optimal descending-mass residue ordering, `group_mod_M_rep_guess` will cost **`>= 10x` MORE `ops30`** than `planted_visible_mod_M_rep` and **`>= 5x` (up to `> 100x` at `M = 255`) MORE `ops30`** than unfiltered `coppersmith_split_mitm` across all `20` `(m, w, M)` cells, with `M = 255` Mersenne folding (`G_255 < 255`) reducing guesses only by `~1.2x–1.7x` relative to `M = 255` while still paying `A_255 ~ 40–100` passes.
   - `FALSIFIER-LHW-MODULAR-FILTER-WIN` will **NOT** trigger (`falsifier_triggered = false`).

4. **Panel 2 generic baseline (`cyclefree_pollard_rho`):**
   - `W = 16` cycle-free tame-wild Pollard interval walks on `[0, 2^m)` will achieve `100%` recovery (`320 / 320`) with mean group ops within `0.8x–2.0x` of the asymptotic kangaroo law `2 * 2^{m/2}` (`~2,048` at `m = 20`, `~8,192` at `m = 24`, `~131,072` at `m = 32`), confirming `coppersmith_split_mitm` sits much closer to the `sqrt(|W(m, w)|)` generic floor while `group_mod_M_rep_guess` degrades above unfiltered MITM.

5. **Panel 3 Lean 4 formalization (`lean/LhwModularFilterPrice.lean`):**
   - `lake build` on `leanprover/lean4:v4.34.1` will succeed with `>= 24` kernel-checked theorems, `0 sorry`, zero external dependencies, and standard axioms only.
