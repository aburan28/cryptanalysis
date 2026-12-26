# Protocol: RHO-ADVICE-AND-GRUMPY-20261222

Date: 2026-12-22
Branch: `research/prime-rho-advice-grumpy-20261222`
Directory: `research/prime_field_rho_advice_grumpy_20261222/`
Leads: `LEAD-RHO-advice-table-variants`, `LEAD-RHO-grumpy-store-all-schedules`
Status: **FROZEN** before implementation and measurement.

## 1. Scientific Question

On prime-order elliptic curves `E / F_p` of order `r` (`16..20` bits, full group without negation map `{X, -X}`), what are the exact empirical average-case constants `c = E[steps] / sqrt(r)`, charged `F_p` operation counts (`inv_w in {10, 30}`), and peak stored memory entries of four collision schedules?

1. **`plain_dp_rho`**: `W = 16` Montgomery-batched cycle-free distinguished-point (DP) Pollard rho (`32`-branch `r`-adding walk, affine EC additions, 1 batch inversion per `W = 16` lanes, DP probability `p_dp = 2^{-dp_bits}`, fresh offset restart on cycle cap).
2. **`best_of_2_shared_pm_w16`**: `W = 16` Montgomery-batched DP rho using shared-inversion `(P + R, P - R)` evaluation (1 shared denominator `x_2 - x_1` per lane computes both `P + R` and `P - R`; DP-first selection rule picks a DP candidate when available, otherwise deterministic hash tie-break).
3. **`grumpy_store_all`**: zero-precomputation store-all `r`-adding random-walk collision schedule (stores every visited point `(x, y) -> (a, b)` with no DP filter; stops on first collision with distinct `b` coefficients). Reference deterministic balanced BSGS (`bsgs_balanced`, `M = floor(sqrt(r / 2))`, no negation) is also recorded as a diagnostic row.
4. **`advice_table_bl`**: Bernstein–Lange precomputed distinguished-point advice table of `T_adv` entries reused across a batch of `K = 16` independent targets on the same curve. Offline table construction uses the same `32`-branch `r`-adding walk with `dp_bits` chosen near `log2(sqrt(r / T_adv))` so `T_adv * L^2 ~ r` (`L = 2^{dp_bits}`). Online solves walk from `Q_k + [c_0]G` until hitting a stored DP and verify `[a - c]G == Q_k`.

Negation map `{X, -X}` is **not** used in any of the four primary schedules so all constants are directly comparable on the full prime-order group `⟨G⟩` of size `r`. (We note separately in the report that canonical `±Y` equivalence divides effective group size by `2` and scales collision constants by `1 / sqrt(2)`.)

## 2. Test Curves (Verified Prime Order)

| Label | Bits | `p` | Curve `y^2 = x^3 + ax + b` | Prime order `r` | Generator `G` | `sqrt(r)` |
| --- | ---: | ---: | --- | ---: | --- | ---: |
| `c16` | 16 | `65537` | `a = 2, b = 25` | `65371` | `(2, 13243)` | `255.68` |
| `c18` | 18 | `262147` | `a = 1, b = 6` | `262111` | `(2, 4)` | `511.97` |
| `c20` | 20 | `1048583` | `a = 2, b = 22` | `1048799` | `(1, 1048578)` | `1024.11` |

## 3. Experimental Design & Reproducibility

- **Blind solves per cell:** `n = 100` independent random secrets `x_secret in [1, r - 1]` with `Q = [x_secret]G`. Solvers receive only `(E, G, r, Q)` and must return `x` satisfying `[x]G == Q`.
- **Multi-target batch for `advice_table_bl`:** `K = 16` independent targets per precomputed advice table (reporting both per-target online cost and amortized total cost `W_off / K + T_online` over `K = 16`). Across `n = 100` targets, tables are built in sequential batches of `K = 16` (last partial batch still reports amortized cost with `K = 16` using the shared table).
- **Schedule parameters:**
  - `c16`: `dp_bits = 4` (`plain_dp_rho`, `best_of_2_shared_pm_w16`), `advice_table_bl` `T_adv = 64, dp_bits = 5`.
  - `c18`: `dp_bits = 5` (`plain_dp_rho`, `best_of_2_shared_pm_w16`), `advice_table_bl` `T_adv = 128, dp_bits = 5`.
  - `c20`: `dp_bits = 5` (`plain_dp_rho`, `best_of_2_shared_pm_w16`), `advice_table_bl` `T_adv = 256, dp_bits = 6`.
- **A/A replicate control:** Every curve/schedule cell runs a second independent seed stream (`aa_seed`) of `n = 100` blind solves. We verify that A vs A' means agree within sampling noise (`|c_A - c_A'| / c_A`).
- **Charged `F_p` cost model:** Track exact counts of field multiplications (`mul`), squarings (`sqr`), additions/subtractions (`add`), and inversions (`inv`). Charged op count at inversion weight `w in {10, 30}` is:
  `ops(w) = mul + sqr + w * inv`
  (reported separately for both `inv_w = 10` and `inv_w = 30`). Montgomery batch inversion of `m` elements charges `3 * (m - 1)` multiplications and `1` inversion.

## 4. Metrics

For every `(curve, schedule, seed_stream)`:
1. `exact_recovery_rate` (must be `1.000`, i.e., `100/100` blind solves verified `[x]G == Q`).
2. `mean_steps` and normalized constant `c = mean_steps / sqrt(r)` (with sample standard error `se_c`).
3. `mean_ops_w10`, `mean_ops_w30`, and `ops_per_step_w10`, `ops_per_step_w30`.
4. `mean_peak_entries` (and `max_peak_entries`): peak stored table entries in memory (`advice_table_bl` reports `T_adv`; `grumpy_store_all` reports stored visited points; DP rho reports stored DP entries).
5. For `advice_table_bl`: `mean_offline_steps`, `mean_offline_ops_w10`, `mean_offline_ops_w30`, `amortized_steps_k16 = mean_offline_steps / 16 + mean_online_steps`, and the TMD product `tmd_prod_steps = mean_online_steps * sqrt(T_adv) / sqrt(r)` and `tmd_prod_ops_w10 = mean_online_ops_w10 * sqrt(T_adv) / sqrt(r)`.

## 5. Pre-registered Falsifier

The experiment falsifies the classical TMD / store-all bounds **if and only if** either condition holds across the measured cells (`c16`, `c18`, `c20`):
1. `grumpy_store_all` achieves `E[steps] / sqrt(r) < 0.80` (with zero precomputation and no negation map), **OR**
2. `advice_table_bl` achieves `online_ops_w10 * sqrt(table_entries) < 0.50 * sqrt(r)` (beating the `T^2 S = Omega(r)` Bernstein–Lange / Hellman TMD tradeoff bound).

## 6. Lean 4 Formalization Scope

`lean/TmdTradeoff.lean` (zero-dependency core Lean 4 `v4.34.1`, `0 sorry`, standard axioms only) proves:
1. Balanced store-all AM-GM product floor: `N <= M * T -> 4 * N <= (M + T)^2`, with exact equality when `M = T` and `M * M = N`.
2. Advice-table amortization identity: exact `Rat` / `Nat` identity `amortized_cost(P, T_on, K) = P / K + T_on` and monotonicity in batch size `K`.
3. Bernstein–Lange / Hellman tradeoff product floor: for any positive `S, L` with `S * L^2 <= r` (or exact scaled form), `(r + S * L^2)^2 >= 4 * r * S * L^2`, implying `T_on^2 * S >= 4 * r` for `T_on = r / (S * L) + L`.
