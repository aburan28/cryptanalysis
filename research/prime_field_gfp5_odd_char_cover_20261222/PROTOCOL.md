# PROTOCOL — GFP5-ODD-CHAR-COVER-20261222

**Experiment ID:** `GFP5-ODD-CHAR-COVER-20261222`
**Leads investigated:** `LEAD-ICP-gfp5-odd-char-cover`, `LEAD-ICP-gfp5-oa-sdhp-jv` (G42 atlas / `crypto-autoresearcher` `knowledge/leads/ecdlp/ic-prime/`)
**Status:** FROZEN before implementation and measurement (Commit 1)
**Standing:** `[pcc:unverified]` (zero `PCC-*` IDs minted)

## 1. Scope & Non-Duplication

This study evaluates the two open `F_{p^5}` odd-characteristic elliptic-curve leads from the G42 atlas without duplicating:
- `ODD-GHS-AND-HUMBERT-G5` (`#3271`), which measured GHS Kummer pullback floors for `n=3, 5` and twisted-Humbert `V_4` genus-5 covers over `F_{q^4}`;
- `FP6-JV-WALK-AND-TESKE` (`#3280`), which measured `F_{p^6}` JV walk cost, cold sieve vs rho, and Teske census;
- the toy coverage sweeps in `research/lead_sweep_20261110/LEAD-ICP-gfp5-odd-char-cover` and `LEAD-ICP-gfp5-oa-sdhp-jv`.

Specifically, we measure:
1. **Part A (`LEAD-ICP-gfp5-odd-char-cover`):** Exact Weil-restriction Frobenius characteristic polynomial `P_W(T) = T^{10} - t T^5 + p^5` factorization / irreducibility and dimension-5 genus floor (`g(C) >= 5`) across non-subfield ordinary curves `E/F_{p^5}` (`j(E) not in F_p`) for odd primes `p in {7, 11, 13, 17, 19}` (20 curves per prime = 100 curves), plus planted subfield controls (`j(E) in F_p`, 4 curves per prime = 20 controls).
2. **Part B (`LEAD-ICP-gfp5-oa-sdhp-jv`):** Exact `x in F_p` factor-base cardinality `|F|`, empirical 4-point (`S_4` / `pdp4`) and 5-point (`S_5`) splitting probabilities on `E(F_{p^5})`, and end-to-end verified ECDLP solves on blind Stream A and independent Stream A' for odd primes `p in {5, 7, 11}` (comparing our `x in F_p` index-calculus solver directly against matched `cyclefree_pollard_rho` in `F_p` field multiplications, group ops, and wall-clock `ns/solve`).
3. **Part C (JV `(n-1)` closure arithmetic):** Exact arithmetic projection of OA-SDH (`~24 p C_pdp4` with static-DH oracle) and full-ECDLP JV `(n-1)` (`~24 p^2 C_pdp4`) against Pollard rho (`sqrt(p^5) = p^{2.5}`) at `p = 2^64 - 2^32 + 1`, grounded in the measured empirical splitting factor and `C_pdp4` cost bounds.

## 2. Field & Curve Construction

- Field: `F_{p^5} = F_p[u] / (f(u))` where `f(u)` is the lexicographically first monic irreducible quintic polynomial `u^5 + c_1 u + c_0` (or lowest-weight monic irreducible quintic over `F_p` with `c_4 = c_3 = c_2 = 0` when available, otherwise lexicographically first monic irreducible quintic over `F_p`).
- Curves: Short Weierstrass `E: y^2 = x^3 + a x + b` over `F_{p^5}` with discriminant `4 a^3 + 27 b^2 != 0` and ordinary trace `t = p^5 + 1 - #E(F_{p^5})` satisfying `p not | t`.
- Part A non-subfield curves: `j(E) not in F_p`, deterministic PRNG (`SplitMix64`) seeded from `SEEDS.json`.
- Part A planted subfield controls: `a, b in F_p` (so `j(E) in F_p` and `E` is a base change `E_0 x_{F_p} F_{p^5}`), where `P_W(T)` MUST split over `Q` (containing the degree-2 factor `T^2 - t_0 T + p`).
- Part B DLP curves: For each `p in {5, 7, 11}`, select a non-subfield ordinary curve `E/F_{p^5}` (`j(E) not in F_p`) with a large prime-order subgroup `G` of prime order `r` (specifically `r` the largest prime factor of `#E(F_{p^5})`, requiring `r > p^3` so the DLP is non-trivial and representative).
  - Factor base: `F = {P in <G> : x(P) in F_p}` (with `P` and `-P` identified in the relation matrix, storing canonical sign so `|F_half| <= p` or exact cardinality measured). Note: for `p in {5, 7, 11}` we also record the exact fraction of `F_p`-x-coordinates that yield a point in `<G>` vs `E(F_{p^5})`.
  - Stream A and Stream A': 5 independent blind targets `Q = [x_true] G` per prime per stream (total 30 main DLP solves + 30 Stream A' replicates = 60 solves per solver, plus 3 planted subfield controls verified with `[x]G == Q`).

## 3. Solvers & Cost Accounting

Every arithmetic operation is counted explicitly in `F_p` field multiplications (`fpm`), in addition to group operations and wall-clock `ns/solve`:
- `cyclefree_pollard_rho`: Negation-free / deterministic 16-way r-adding walk over `<G>` with Brent cycle detection and exact `F_p`-FPM accounting (every `F_{p^5}` mul counts as 25 schoolbook `F_p` muls, sqr as 15, inv via EEA/Fermat counted explicitly).
- `gfp5_s4_s5_ic`: Cold index-calculus solver using `F = {P in <G> : x(P) in F_p}`:
  - Phase 1 (FB build): enumerate `x in F_p`, lift to `E(F_{p^5})`, project to `<G>` (counting exact `F_p` FPMs).
  - Phase 2 (Relation collection via exact `S_4` / `S_5` decomposition): build a 2-sum lookup table of `F_half` (`O(|F|^2)` group ops) to perform exact `pdp4` (`4`-point decomposition `R = P_1 + P_2 + P_3 + P_4` in `F`), falling back to `5`-point decomposition (`R - P_5` in 4-sum table) when a 4-sum miss occurs. Every trial point `R = a G + b Q` counts its exact `F_p` FPMs for point evaluation and lookup/verification.
  - Phase 3 (Linear algebra mod `r`): Gaussian elimination over `Z/rZ` to recover `x` such that `[x]G == Q` (exact FPM/op count recorded).
- **Mandatory verification:** Every single recovered scalar `x` is checked directly by computing `[x]G == Q` on the curve (`100%` pass required).

## 4. Weil-Restriction Factorization Test (Part A)

For `E/F_{p^5}` with trace `t = p^5 + 1 - #E(F_{p^5})`:
- The Frobenius characteristic polynomial of `W = Res_{F_{p^5}/F_p}(E)` is `P_W(T) = T^{10} - t T^5 + p^5` (degree 10).
- By construction, if `E` is a base change `E_0/F_p` with trace `t_0`, then `T^2 - t_0 T + p` divides `P_W(T)` over `Z`.
- We test exact divisibility over `Z` of `P_W(T)` by:
  1. Any quadratic factor `T^2 - t_0 T + p` with `|t_0| <= 2 sqrt(p)` (exact integer polynomial division),
  2. Capelli's theorem criterion: `P_W(T) = P_E(T^5)` reduces over `Q` if and only if a root `alpha` of `P_E(X) = X^2 - t X + p^5` is a 5th power in `Q(alpha)`, which implies the norm `N(alpha) = p^5` is a 5th power (always true: `p^5 = p^5`) AND the trace `t = Tr(beta^5)` for some algebraic integer `beta = (u + v sqrt(D)) / 2` with `N(beta) = p` (where `D` is the squarefree part of `t^2 - 4 p^5`). We enumerate ALL exact algebraic integers `beta` of norm `p` in `Q(sqrt(D))` (finite, tiny search!) and test whether `Tr(beta^5) == t` (equivalently `alpha = beta^5`).
- This test is **100% exact** (necessary and sufficient by Capelli's theorem for `T^{10} - t T^5 + p^5` to have a factor of degree `< 10` over `Q` when `p` is prime and `p not | t` — and for degree 5 specifically, `X^5 - alpha` has a proper factor over `K` iff `alpha` is a 5th power in `K`, because 5 is prime!).

## 5. Pre-registered Numeric Falsifier

The primary falsifier **`gfp5_cover_or_jv_beats_rho`** is **TRIGGERED** if and only if **either**:
1. **(Cover dimension floor broken):** At least one of the 100 non-subfield ordinary curves (`j(E) not in F_p`, `p in {7, 11, 13, 17, 19}`) yields a reducible Weil-restriction Frobenius polynomial `P_W(T)` over `Q` (violating the `g(C) >= 5` floor for curves mapping to `W`), **OR**
2. **(Cold `S_4`/`S_5` IC beats rho):** At the largest measured prime `p = 11` (on Stream A median across 5 targets), `ic_total_fpm / rho_fpm < 1.0`.

Otherwise, the falsifier is **NOT TRIGGERED** (consistent with the odd-characteristic dimension-5 cover obstruction and JV `(n-1)` / `S_4`/`S_5` cold index-calculus losing to `cyclefree_pollard_rho`).

## 6. Runtime Budget & Reproducibility

- Total wall-clock runtime budget: `< 90 s` (expected `< 10 s` in Rust `--release`).
- Zero external dependencies in Rust (`#![forbid(unsafe_code)]`).
- Zero external dependencies in Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only).
- Seeds frozen in `SEEDS.json` prior to any implementation or measurement.
