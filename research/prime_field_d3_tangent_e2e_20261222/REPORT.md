# REPORT: D3-TANGENT-COVER-E2E-20261222

**Experiment ID:** `D3-TANGENT-COVER-E2E-20261222`
**Follow-up to:** PR `#3347` (`CYCLIC-COVER-GENUS-SWEEP-20261222`, Branch 2 relation-scan caveat)
**Branch:** `research/prime-d3-tangent-cover-e2e-20261222`
**Date:** 2026-12-22
**Status:** Measured (pre-registered falsifier evaluated verbatim: **NOT TRIGGERED / REFUTED**) `[pcc:unverified]`

## 1. Executive Summary & Falsifier Verdict

We built and measured a **complete, cold, blind end-to-end `d = 3, g = 3` cyclic tangent cover DLP solver** (`C : z^3 = ell_tan(x, y)`) over prime fields `F_q` (`q in {13, 19, 31, 61, 103, 199}`, all `3 | q - 1`, exact prime-order curves `order == r` for every prime), charging every `F_q` and `F_r` operation in unified `FPM` (`mul = 1, sqr = 1, inv = ceil(log2(q))`) `[pcc:unverified]`.

- **Pre-registered Falsifier Verdict:** **NOT TRIGGERED / REFUTED** (`falsifier_triggered = false`, `0` of `3` primes `q >= 61` beat `cyclefree_pollard_rho`; threshold `>= 2`) `[pcc:unverified]`. In fact, `0` of `6` tested primes beat either `cyclefree_pollard_rho` or `best_of_2_shared_pm` (`W = 16`) `[pcc:unverified]`.
- **Blind Recovery Accuracy:** `18/18` (`100%`) exact cold blind `[x_hat] G == Q` recovery for the `d = 3` cover solver, `18/18` for `cyclefree_pollard_rho`, and `18/18` for `best_of_2_shared_pm` (`W = 16`) `[pcc:unverified]`.
- **Resolution of PR `#3347` Branch 2 Caveat:** PR `#3347`'s relation-scan lower bound looked cheaper at `q = 103` (`1,355` vs `2,214 FPM`), but omitted setup, factor-base lifts, divisor pullback, cube-root extraction, linear algebra, and verification `[pcc:unverified]`. Once all phases are honestly charged on prime-order curves (`r = 103`), the complete cold cover solver costs `8,976.33 FPM` — `3.190x` slower than `cyclefree_pollard_rho` (`2,814.00 FPM`) and `3.155x` slower than `best_of_2_shared_pm` (`2,844.67 FPM`) `[pcc:unverified]`.
- **`F_{q^3}` Base-Field Obstruction:** `3/3` tested ordinary curves `E / F_{q^3}` with `j(E) not in F_q` (`q in {7, 13, 19}`) yield `lam not in F_q` (`frob(lam) != lam`, `minimal_field_degree = 3`), confirming `C : z^3 = ell_tan(x, y)` is defined over `F_{q^3}`, not `F_q`, without Weil descent `[pcc:unverified]`.
- **Formal Verification:**
  - Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`): `cargo test --release` (`4/4` passed), `cargo clippy --all-targets -- -D warnings` (`0` warnings) `[pcc:unverified]`.
  - Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lean/D3TangentPullback.lean`): `8` theorems compiled with `0 sorry` and standard axioms only (`propext`, `Quot.sound`) `[pcc:unverified]`.

## 2. End-to-End FPM Results (`18/18` Blind Recoveries)

All values are means over `3` independent deterministic `splitmix64` blind instances per prime (`base_seed = 0xD37A_96E2_2026_1222`) `[pcc:unverified]`:

| `q` | Curve `(a, b)` | `r` (prime order) | `rho` FPM | `pm16` FPM | Cover E2E FPM | P1 Setup+FB | P2 Pullback | P3 LA | P4 Verify | Cover/`rho` | Cover/`pm16` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 13 | `(1, 6)` | 13 | 946.00 | 932.67 | 1,070.00 | 235.00 | 785.67 | 35.67 | 13.67 | `1.131x` | `1.147x` |
| 19 | `(1, 4)` | 19 | 1,411.33 | 1,178.00 | 1,916.67 | 503.00 | 1,342.33 | 33.33 | 38.00 | `1.358x` | `1.627x` |
| 31 | `(1, 3)` | 41 | 1,621.33 | 1,826.00 | 2,897.67 | 704.00 | 2,073.00 | 92.00 | 28.67 | `1.787x` | `1.587x` |
| 61 | `(1, 9)` | 73 | 2,289.67 | 2,462.67 | 6,759.67 | 2,324.00 | 4,205.33 | 155.00 | 75.33 | `2.952x` | `2.745x` |
| 103 | `(1, 4)` | 103 | 2,814.00 | 2,844.67 | 8,976.33 | 2,646.00 | 6,092.67 | 161.67 | 76.00 | `3.190x` | `3.155x` |
| 199 | `(1, 3)` | 197 | 4,115.33 | 3,832.67 | 24,392.00 | 8,991.00 | 14,967.00 | 318.00 | 116.00 | `5.927x` | `6.364x` |

The ratio `Cover / Rho` grows monotonically from `1.131x` (`q = 13`) to `5.927x` (`q = 199`), and `Cover / PM16` reaches `6.364x` (`q = 199`), dominated by Phase 1 (`FB` enumeration + cubic-residue/cube-root lifts: `36.9%` at `q = 199`) and Phase 2 (pullback + degree-3 line intersection + cube-root checks: `61.4%` at `q = 199`) `[pcc:unverified]`.

## 3. `F_{q^3}` Base-Field Obstruction Check

For each `q in {7, 13, 19}`, we constructed an ordinary curve `E : y^2 = x^3 + t x + 1` over `F_{q^3} = F_q[t] / (t^3 - c_1 t - c_0)` with `j(E) not in F_q`, picked a rational point `T in E(F_{q^3})`, formed the tangent cover `C : z^3 = y - lam x - c_0`, and applied Frobenius `x -> x^q` `[pcc:unverified]`:

| `q` | Irreducible `(c_0, c_1)` | `j(E) in F_q` | `lam in F_q` | `c_0 in F_q` | `frob(lam) != lam` | Minimal Field Degree | Obstructed |
|---:|---|---:|---:|---:|---:|---:|---:|
| 7 | `(1, 3)` | `false` | `false` | `true` | `true` | `3` | `true` |
| 13 | `(1, 1)` | `false` | `false` | `true` | `true` | `3` | `true` |
| 19 | `(1, 4)` | `false` | `false` | `true` | `true` | `3` | `true` |

In `3/3` cases, the tangent cover is defined over `F_{q^3}` rather than `F_q`, so it does not directly yield a genus-3 curve over `F_q` without Weil descent `[pcc:unverified]`.

## 4. Lean 4 Formalization (`lean/D3TangentPullback.lean`)

Eight theorems verified under `leanprover/lean4:v4.34.1` with `0 sorry` and standard axioms only (`propext`, `Quot.sound`) `[pcc:unverified]`:
- `pushforward_append`, `dlogSum_append`, `pushforwardDlog_append`, `pushforwardDlog_eq_sum`
- `pushforward_galois_invariant` (no axioms; cyclic `Z/3Z` deck invariance)
- `relation_preserved_mod_r`, `cofactor_scales_relation_mod_r`, `blind_recovery_mod_r`

## 5. Reproduction & Artifacts

- Data: `data/{trials,prime_summary,fq3_obstruction,summary}.json`
- Ledger: `otto_lab/ledger.jsonl` (`audit --reverify` exit `0`, `1` entry) `[pcc:unverified]`
- Visuals: `REPORT.svg`, `REPORT.pdf` (both `< 64 KiB`) `[pcc:unverified]`
- Note: `native/target/` and `lean/.lake/` removed before commit.
