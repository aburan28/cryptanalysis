# Protocol: `BIN-HYBRID-GUESS-E8-20261225` (`LEAD-ICE-hybrid-guess-determine-l7` Resolution & Stretch Cell `E8 = (3, 22, 8)`)

- **Lead:** `LEAD-ICE-hybrid-guess-determine-l7` (previously `open_blocked` solely on an expired S3 resume-checkpoint upload token, not a mathematical obstruction).
- **Predecessors:** `dreg_hybrid_guess_20261024` (`(m, l) = (3, 7)` baseline: `10/10` UNSAT draws refuted at degree `4` with `k* <= 2`, five at `k* = 1` and five at `k* = 2` `[pcc:unverified]`), `dreg_closure_guess3_20261023`, and frozen protocol `dreg_hybrid_e8_20261118/PROTOCOL.md`.
- **Class:** Stage diagnostic and scaling audit on public synthetic binary Koblitz curves `E_a / F_{2^n}: y^2 + x y = x^3 + a x^2 + 1` (`b = 1`). No sub-rho speed claim and zero new `PCC-*` claims; all empirical values carry `[pcc:unverified]`.

## 1. Research Question & Binary Decision Gate

For the chained `m = 3` Weil-descended binary Semaev system over `F_{2^n}` (`N = 3l + n` Boolean unknowns: `x_1, x_2, x_3 in V <= F_{2^n}` of dimension `l` occupying coordinates `[0, l)`, `[l, 2l)`, `[2l, 3l)` and intermediate `u in F_{2^n}` occupying `[3l, 3l + n)`; `2n` Boolean equations from `S_3(x_1, x_2, u) = 0` of degree `3` and `S_3(u, x_3, x_r) = 0` of degree `2` in `F_2[x_0, ..., x_{N-1}] / (x_i^2 + x_i)`):

- **Q1 (`k*(l)` Scaling & Stretch Cell `E8`):** Under the nested variable-specialisation rule `R1^+ = [l - 1, 2l - 1, 3l - 1, l - 2, 2l - 2, 3l - 2]` (extending parent `R1 = [l - 1, 2l - 1, 3l - 1]`), what is the exact minimum number of fixed variables `k*` such that EVERY branch `b in [0, 2^k)` refutes at degree `<= 4` (`1 in Closure_4(F|_b)`) across `l in {4, 5, 6, 7, 8}` including **`E8 = (m, n, l) = (3, 22, 8)`** (`N = 46`, `44` equations)?
- **Q2 (Decision Gate on `LEAD-ICE-hybrid-guess-determine-l7`):** Let `kappa(l) = max k*` across UNSAT draws at subspace dimension `l`.
  - **`S_const` alive:** `kappa(8) <= 2` (`k* <= 2` on every `E8` draw, keeping the optimistic constant-`k` `ECC2K-130 m = 4` row at `+8.43` bits over rho vs `+10.32` at degree `5` `[pcc:unverified]`).
  - **`S_lin` favoured (LEAD CLOSED PERMANENTLY):** `kappa(8) >= 3` (and even stronger if `kappa(8) >= 4`), shifting the implied `ECC2K-130 m = 4` row to `+30.72`..`+84.82` bits over rho `[pcc:unverified]` and closing hybrid guess-and-determine permanently.
- **Q3 (Controls, Cost Comparison, and Prime-Field Non-Transfer):**
  - Cross-verify `100%` of UNSAT/SAT classifications and degree-`4` refutation verdicts against live `msolve 0.11.0` (`boolean` ring, `-g 2`) on matched `(m = 3, l in {4, 5, 6})` draws plus planted-SAT positive controls (`0%` false-UNSAT rate and `100%` witness verification against all `2n` equations).
  - Compare `rule R1` against matched `random_var_order` controls and `semi_regular_null` Boolean systems of identical `(N, 2n, degree/support)` profile (plus exact semi-regular Hilbert series `d_reg`).
  - Price measured hybrid work `H(d) = sum_{b=0}^{2^{k*}-1} ops(b)` against unspecialised degree-`5` projection `ops_4 * (C(N, <= 5) / C(N, <= 4))^e` for `e in {3.0, 4.1, 4.25}` and `g in {0, 0.1, 1.0}`, plug measured `k*(l)` into the `ECC2K-130 m = 4` (`n = 131`, rho `2^60.81`) cost model, and confirm `transfers_to_prime_field_fp: false`.

## 2. Exact Algebra, Oracle & Escalation Rule

1. **Field & Curve Representation:** For each `n in {10, 13, 16, 19, 22}`, `F_{2^n} = F_2[t] / (P_n(t))` where `P_n(t)` is the lexicographically first sparse irreducible polynomial of degree `n` (`find_irreducible_sparse(n)`): e.g. `t^10 + t^3 + 1`, `t^13 + t^4 + t^3 + t + 1`, `t^16 + t^5 + t^3 + t + 1`, `t^19 + t^5 + t^2 + t + 1`, `t^22 + t + 1`. Binary Koblitz curve constant `b = 1`.
2. **Exact Solution Certification:** For every candidate draw `(V, x_r)`, all solutions `(x_1, x_2, x_3, u) in V^3 x F_{2^n}` of `S_3(x_1, x_2, u) = 0` and `S_3(u, x_3, x_r) = 0` are enumerated exactly (by solving the quadratic `S_3(u, x_3, x_r) = 0` over `F_{2^n}` for all `2^l` values of `x_3` and matching against `S_3(x_1, x_2, u) = 0` over `V^2`) and every witness assignment is evaluated against all `2n` Boolean equations.
3. **Degree-`4` Refutation Oracle:** Zero-dependency `#![forbid(unsafe_code)]` Rust degree-`D`-truncated Boolean F4 (`D = 4`) over `F_2[x_0, ..., x_{N-1}] / (x_i^2 + x_i)` under graded reverse lexicographic (DRL) order on `u64` square-free monomial bitmasks, with Gebauer-Möller pair filtering, Boolean field self-pairs `(x_v + 1) g`, Faugère-Lachartre sparse-`A` / dense-`u64`-`D` block reduction (`std::thread::scope`), and strict bounded memory/round caps. Returns `Refuted { degree <= 4, word_ops, max_cols, max_rows }` when `1` enters the basis, or `Saturated { degree: 4, ... }` when all pairs of degree `<= 4` reduce to `0` without producing `1` (certifying `d_refute > 4`).
4. **Branch Escalation (`k = 0..=k_max`, `k_max = 3` + diagnostic `R1+` `k = 4` branch-0 probe on `E8`):**
   - At level `k`, test branches `b in 0..(1 << k)` with `v[j] = (b >> j) & 1`.
   - Early-fail stop rule (matching `dreg_hybrid_e8_20261118/PROTOCOL.md` §6): the first non-refuting branch fails level `k` and escalates to `k + 1`.
   - If all `2^k` branches refute at degree `<= 4`, record exact `k* = k` and stop.
   - If level `k = k_max = 3` fails on branch `b`, certify `k* > 3` (`k* >= 4`), and on `E8 = (3, 22, 8)` additionally run a diagnostic `R1+` `k = 4` branch-0 (`v = [7, 15, 23, 6] = 0`) probe to distinguish `k = 4` branch-0 refutation vs `k* >= 5`.

## 3. Experimental Panels & Budgets

- **Panel 1 (Oracle Cross-Verification & `(3, 7)` Baseline):**
  - `msolve 0.11.0` cross-verification on `8` UNSAT + `2` planted-SAT draws at `l = 4` (`(3, 10, 4)`), `4` UNSAT + `2` planted-SAT at `l = 5` (`(3, 13, 5)`), and `4` UNSAT + `2` planted-SAT at `l = 6` (`(3, 16, 6)`): require `100%` agreement on UNSAT/SAT and `d_refute <= 4`, `0%` false-UNSAT on SAT draws, `100%` witness verification.
  - `(3, 19, 7)` baseline: `10` UNSAT draws (`2` historical draws `0, 1` from `m3-19-7f.jsonl` + `8` fresh deterministic draws) + `2` planted-SAT controls.
- **Panel 2 (Scaling Ladder `l = 4..8` & Stretch Cell `E8 = (3, 22, 8)`):**
  - Ladder: `8` UNSAT draws at `(3, 10, 4)`, `10` at `(3, 13, 5)`, `10` at `(3, 16, 6)`, `10` at `(3, 19, 7)`, and **`8` UNSAT draws at `E8 = (3, 22, 8)`** (`4` frozen draws `0, 3, 5, 6` from `m3-22-8.jsonl` + `4` fresh deterministic draws) plus frozen `E8` planted-SAT control (`draw 1`, `6` solutions `[pcc:unverified]`).
  - Controls: `random_var_order` (`4` matched draws per `l in {5, 6, 7, 8}`) and `semi_regular_null` (`4` support/degree-matched random `GF(2)` draws per `l in {5, 6, 7, 8}` plus analytical semi-regular Hilbert `d_reg`).
- **Panel 3 (`ECC2K-130 m = 4` Cost Model & Prime-Field Non-Transfer):**
  - Recompute exact `m in {3, 4}`, `w in {1, 2}` table (`n = 131`, `rho = 2^60.81`), empirical linear-`k(l)` projection from `l = 4..8`, break-even `k` against degree `5`, and prime-field non-transfer audit (`transfers_to_prime_field_fp: false`).
- **Panel 4 (Core Lean 4 Formalization):**
  - `lean/BinHybridGuessE8.lean` (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only, `>= 30` theorems covering binary branching soundness/completeness, `2^k` inductive branching, refutation monotonicity, Boolean Macaulay column shrinkage, crossover inequalities, and `ECC2K-130` floor invariance).
- **Resource Envelope:** Total `benchrec` wall time `< 45 s` (target `< 25 s`), peak RSS (`VmHWM`) `< 1 GiB`.
