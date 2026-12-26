# Pre-registered Predictions: BIN-HALVING-RHO-STEP-20261225

Date: 2026-12-25
Status: **FROZEN** before implementation, Lean formalization, and measurement.

All statements below are pre-experimental hypotheses (not measured claims).

1. **Panel 1 — `sect113r1` (`n = 113`) Correctness & Native Step Throughput (`W in {1, 16, 64}`):**
   - **Exact algebraic certification:** `10,000 / 10,000` (`100.0%`) random `sect113r1` subgroup points will satisfy `[2](half(P)) == P` and `half(P) == [(r + 1) / 2]P`, and `10,000 / 10,000` mixed lazy-state steps (`p_H = 0.50`) will match canonical affine `(x, y)` reference arithmetic identically.
   - **A/A noise floor:** Paired interleaved A/A controls on `affine_batched_add_rho` will stay within `1.00 +- 0.05` (`< 10%` falsifier bound) at all `W in {1, 16, 64}`.
   - **Pure halving vs batched addition throughput:**
     - Pure halving (`p_H = 1.00`, `1M + H + sqrt`, `0` inversions) will be dramatically faster than `affine_batched_add_rho` at `W = 1` (`~0.15x–0.30x` `ns/step`, since unbatched affine add pays a full 9M Itoh–Tsujii inversion + `2M` = `11M + 112S`) and still substantially faster at `W = 64` (`~0.25x–0.45x` `ns/step`, since batched affine add pays `~5.14M` vs `1M + H + sqrt`).
     - `ld_projective_add_rho` (`9M + 5S`, `0` inversions) will beat unbatched `affine_batched_add_rho` at `W = 1` (`~0.75x–0.90x`) but LOSE to Montgomery-batched `affine_batched_add_rho` at `W = 16` and `W = 64` (`~1.5x–1.9x`, since `9M > 5.14M`).
     - Mixed Zhang–Wang lazy-state walks (`p_H in {0.25, 0.50, 0.75}`) will decrease `ns/step` monotonically with `p_H` at `W = 1` (since expected inversions drop as `1 - p_H^2`), and will show a smaller (or crossover-dependent) per-step gain at `W = 64` where Montgomery batching already amortizes inversions to `3M/lane` (and where `(x, y) <-> (x, lambda)` state conversions add `1M` on `ADD -> HALVE` and `HALVE -> ADD` transitions: expected muls drop from `5.14M` at `p_H = 0` to `~4.8M / 4.3M / 3.0M` + `p_H * (H + sqrt)`).

2. **Panel 2 — Toy-to-Medium DP-Replayed ECDLP (`n in {23, 29, 37, 43}`, `4,096` Solves) & Net `ns / useful_step`:**
   - **100% exact verification & negative control:** All `4,096 / 4,096` (`100.0%`) solves will pass independent DP chain replay and `[x]P == Q`, and `halving_only_degenerate_ctrl` (`p_H = 1.00`) will produce **exact `0` non-trivial collisions** across all `256` walks on all `4` curves.
   - **Mixing / collision-step inflation with `p_H`:**
     - At `p_H = 0.00`, `E[steps] / sqrt(r)` under negation-map quotient will sit near the theoretical random-mapping constant `sqrt(pi / 4) ≈ 0.8862` (plus `< 4%` DP tail + fruitless 2-cycle overhead -> `~0.90–0.95`).
     - Increasing `p_H` from `0.00 -> 0.25 -> 0.50 -> 0.75` will modestly inflate `E[steps] / sqrt(r)` (because halving is a bijection with in-degree `1`, reducing per-step collision probability as `1 - p_H` or via Teske-type multiplicative-branch variance): we predict mild inflation at `p_H = 0.25` (`~1.01x–1.06x`), moderate inflation at `p_H = 0.50` (`~1.05x–1.18x`), and noticeable inflation at `p_H = 0.75` (`~1.20x–1.55x`).
     - All `4` arms (`p_H in {0.0, 0.25, 0.50, 0.75}`) will exhibit OLS log-log scaling exponent `beta = 0.500 +- 0.015` across `n in {23, 29, 37, 43}` (confirming `0` change to the `Omega(sqrt(r))` exponent!).
   - **Net `ns / useful_step` discriminator:**
     - At `W = 1` (unbatched), `zw_mixed_p50` or `zw_mixed_p75` will likely achieve `net_ratio < 0.95` because `1 - p_H^2` inversion savings outweigh step-count inflation.
     - At `W = 64` (production Montgomery-batched rho), the trade-off between `~15%–40%` cheaper per-step arithmetic (`p_H = 0.50–0.75`) and `~5%–45%` higher collision steps is genuinely close to the `0.95` / `1.00` gate; we pre-register the exact discriminator without assuming which side `W = 64` lands on.

3. **Panel 3 — Core Zero-Dependency Lean 4 Formalization (`lean/BinHalvingRhoStep.lean`):**
   - `lake build` under `leanprover/lean4:v4.34.1` will compile with `>= 24` kernel-checked theorems, `0 sorry`, zero external dependencies, and standard axioms only.
   - `FALSIFIER-EXPONENT-OR-CONTROL-BREACH` will NOT trigger (`falsifier_triggered = false`), and full Panel 1 + Panel 2 release execution will finish in `< 40 s`.
