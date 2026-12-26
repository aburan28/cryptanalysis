# Wave 58D Report: Multi-Curve Vélu Isogeny-Class Union Factor Bases & Cross-Curve Simultaneous `S_3` Decompositions on Prime-Order `E(F_p)`

- **Study ID:** `PRIME-ISOGENY-UNION-FACTORBASE-20261225` (`EXP-PIUF-001`)
- **Branch:** `research/prime-isogeny-union-factorbase-20261225`
- **Benchrec Record:** `benchmarks/records/20261226T0058Z-prime-isogeny-union-factorbase.json` (`commit_dirty: false`, `wall_s = 18.336 s`, Commit 2 `8bef8f788365c9bdb194b5923487eb01cb22c1df`) `[pcc:unverified]`
- **Raw Evidence:** `benchmarks/20261225-prime-isogeny-union-factorbase/results.json` (`sha256: fb544d5e6cd3f99d61d201f52a8f80e5c9e47add16c06e47dfe318f5dc6491be`) `[pcc:unverified]`
- **Visuals:** `REPORT.svg`, `REPORT.pdf` (both `< 64 KiB`)
- **Otto Certificate Audit:** `otto_lab/ledger.jsonl` + `otto_lab/check_wave58d.py` (`otto audit --reverify` exit `0`) `[pcc:unverified]`
- **Scope:** Toy / calibration prime-order curves `E_0(F_p)` (`12..18b` for Panels 1–2; `p in {103, 307, 1009}` for Panel 3 `msolve 0.11.0`) plus zero-dependency core Lean 4 (`v4.34.1`) formal proofs (Panel 4). No production-curve break is claimed `[pcc:unverified]`.

## Executive Verdict: `CLOSED_OBSTRUCTION` `[pcc:unverified]`

Transporting a prime-order ordinary curve `E_0(F_p)` across `K` distinct isogenous neighbor curves `E_1, ..., E_{K-1}` (distinct `j`-invariants) via explicit `F_p`-rational small-degree Kohel–Vélu isogenies (`deg ell in {3, 5, 7}`) produces **zero relation-collection speedup and zero `S_3` algebraic speedup**, while strictly inflating charged `F_p` arithmetic and F4 Macaulay-matrix cost `[pcc:unverified]`:

1. **Positive Controls Pass at `100.0%`:** `72` explicit `F_p`-rational Kohel–Vélu isogenies across `24` prime-order curves (`12..18b`, `deg in {3, 5, 7}`) verify `11,520 / 11,520` (`100.0%`) exact group homomorphisms and exact dual identities `hat{psi}(psi(P)) == [ell]P` (`0` failures), and Control 1B recovers `384 / 384` (`100.0%`) planted weak-neighbor targets vs `28 / 384` (`7.29%`) accidental hits on `E_0` (`13.71x` lift) `[pcc:unverified]`.
2. **Exact Hypergeometric Overlap Null & Pushforward Tautology:** Across `672` unordered neighbor pairs (`24` curves x `C(8, 2)`), pullback overlaps match the exact hypergeometric null (`L = M/8`: `5` vs `3.846`, `Z_pooled = +0.589`, `mean Z^2 = 0.937`; high-power `L = M`: `249` vs `246.120`, `obs/exp = 1.012`, `Z_pooled = +0.186`), and same-base pushforward across `57,600` trials (`403,200` curve-point checks) shows `100.0000%` parity (`0` discrepancies, `0` new relations) `[pcc:unverified]`.
3. **Exact `K`-Cancellation & Strict Work Inflation (`240 / 240` Verified ECDLP Solves):** Holding total factor-base budget `M = K * L` constant across `K in {1, 2, 4, 8}` on `48` cold scalar-blind targets (`12..18b`), relation yield remains invariant (`0.9999x` at `K = 2`, `1.0360x` at `K = 4`, `1.0083x` at `K = 8`), while charged `ops30` inflates monotonically to `2.03x -> 4.61x -> 11.90x` unbatched (`2.03x -> 2.92x -> 5.86x` even with Montgomery batch inversion; raw `fmul` `2.92x -> 9.31x -> 27.05x`), with all IC arms scaling at OLS slope `1.000..1.034` (`417x..4,658x` behind matched `W = 16` Pollard rho at `18b`, rho slope `0.554 [0.376, 0.733]`) `[pcc:unverified]`.
4. **Live `msolve 0.11.0` Cross-Curve `S_3` Redundancy & Macaulay Blowup:** Across `12 / 12` (`p in {103, 307, 1009}`, `deg in {3, 5}`) coupled vs direct systems, solution sets over `F_0 x F_0` are `100.0%` identical (`0` new algebraic constraints; `7 / 7` exact `(x_1, x_2)`-GB match whenever `|roots| = 2`), while peak F4 Macaulay-matrix cells inflate by `9.82x` at `deg = 3` (`9,579` vs `975`) and `18.24x` mean (up to `19.01x`, `18,537` vs `975`) at `deg = 5` `[pcc:unverified]`.
5. **Constructive Lean 4 Formalization:** `lean/IsogenyUnionFactorBase.lean` proves `80` constructive theorems (`>= 55`, `0 sorry`, axioms `[propext]` / `[propext, Quot.sound]` only, clean build `9.05 s`) certifying isomorphism relation-set invariance, multi-curve `K`-cancellation, dual-isogeny prime-order bijectivity, and pullback `S_m` redundancy + Macaulay monomial-space blowup `[pcc:unverified]`.

---

## Panel 1: Positive Controls — Live Kohel–Vélu Construction & Weak-Curve Transport `[pcc:unverified]`

For every prime-order curve `E_0(F_p)` (`N > 11` prime), `E_0[ell](F_p) = {O}` for `ell in {3, 5, 7}`, yet `F_p`-rational `ell`-isogenies exist whenever `X^2 - t X + p` has roots in `F_ell` (note: for prime `N > 3`, `t^2 - 4p mod 3` cannot equal `+1`; `3`-isogenies arise cleanly when `3 | (t^2 - 4p)` with `p == N == 1 (mod 3)` and `3 | #E_0^twist`). Every kernel polynomial `h(x) in F_p[x]` of degree `(ell - 1)/2` was factored from `psi_ell(x)` and accepted only after passing the exact polynomial morphism identity in `F_p[x]`.

| Control | Scope | Tested | Passed | Rate / Lift | Status |
|---|---|---:|---:|---:|---|
| 1A (`deg = 3` Vélu) | 24 curves (`12..18b`) | 3,840 pairs | 3,840 hom / 3,840 dual | 100.0% `[pcc:unverified]` | PASS |
| 1A (`deg = 5` Vélu) | 24 curves (`12..18b`) | 3,840 pairs | 3,840 hom / 3,840 dual | 100.0% `[pcc:unverified]` | PASS |
| 1A (`deg = 7` Vélu) | 24 curves (`12..18b`) | 3,840 pairs | 3,840 hom / 3,840 dual | 100.0% `[pcc:unverified]` | PASS |
| 1A Total | 72 depth-1 isogenies | 11,520 pairs | 11,520 on-curve / hom / dual | 100.0% `[pcc:unverified]` | PASS |
| 1B (Planted Weak Neighbor) | 24 curves x 16 planted | 384 targets | 384 via `psi_1` vs 28 on `E_0` | 100.0% vs 7.29% (`13.71x` lift) `[pcc:unverified]` | CALIBRATED |

---

## Panel 2: Isogeny-Union Overlap, Pushforward Tautology & Exact `K`-Cancellation `[pcc:unverified]`

### Panel 2A & 2B: Pseudorandom Overlap Null & Same-Base Pushforward Tautology

- **Panel 2A (`672` unordered neighbor pairs across `24` curves, `K = 8` distinct `j`-invariants):**
  - Primary budget (`L = M / 8` pairs per curve): observed overlap sum `5.0` vs hypergeometric expectation `3.8456` (`obs/exp = 1.300`, `Z_pooled = +0.589`, `mean Z^2 = 0.937` vs null `1.000`) `[pcc:unverified]`.
  - High-power check (`L = M` pairs per curve, `32..96` pairs): observed overlap sum `249.0` vs hypergeometric expectation `246.1197` (`obs/exp = 1.0117`, `Z_pooled = +0.186`) `[pcc:unverified]`.
- **Panel 2B (Same-base pushforward across `57,600` random points x `7` neighbors = `403,200` checks):**
  - `17,446` 2-sum hits on `E_0(F_p)` and exactly `122,122 = 7 * 17,446` hits across `E_1..E_7`, with **`0` discrepancies (`100.0000%` parity, `0` new relations)** `[pcc:unverified]`.

### Panel 2C: Live Scalar-Blind ECDLP Solves (`240 / 240` Verified `[k_rec]G == Q`, `12..18b`) `[pcc:unverified]`

Every solver received only `(E_0, G, Q, N)` (strictly scalar-blind) and asserted `[k_rec]G == Q` on all `48` targets (`24` curves x `2` targets). Total factor-base budget `M = K * L` (`32..96` `+/-` pairs) was held fixed across `K in {1, 2, 4, 8}`.

| Solver Arm | Verified Solves `[pcc:unverified]` | Mean `|B_union|/M` | Yield Ratio vs `K=1` | Unbatched `ops30` vs `K=1` | Batched `ops30` vs `K=1` | Raw `fmul` vs `K=1` | OLS Slope `[95% CI]` | Ratio vs Rho (`18b`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `W=16` Pollard Rho | 48 / 48 | — | — | — | — | — | `0.554 [0.376, 0.733]` `[pcc:unverified]` | `1.00x` |
| `K = 1` Single-Curve IC | 48 / 48 | `1.0000` | `1.0000x` | `1.0000x` | `1.0000x` | `1.0000x` | `1.006 [0.964, 1.048]` `[pcc:unverified]` | `417.16x` |
| `K = 2` Union IC | 48 / 48 | `0.9987` | `0.9999x` | `2.0345x` | `2.0345x` | `2.9167x` | `1.034 [0.991, 1.076]` `[pcc:unverified]` | `803.40x` |
| `K = 4` Union IC | 48 / 48 | `1.0000` | `1.0360x` | `4.6075x` | `2.9222x` | `9.3147x` | `1.000 [0.953, 1.047]` `[pcc:unverified]` | `1,529.54x` / `968.02x` |
| `K = 8` Union IC | 48 / 48 | `0.9944` | `1.0083x` | `11.8951x` | `5.8628x` | `27.0467x` | `1.002 [0.945, 1.059]` `[pcc:unverified]` | `4,658.14x` / `2,292.07x` |

---

## Panel 3: Live `msolve 0.11.0` F4 Cross-Curve `S_3` Coupling vs Direct `E_0` `S_3` `[pcc:unverified]`

For each `(p, ell)` (`p in {103, 307, 1009}`, `ell in {3, 5}`, `2` planted decomposable targets per pair, `|F_0| = 8`), we solved both the direct 2-variable system `{S_3^{(E_0)}(x_1, x_2, x_Q), V_0(x_1), V_0(x_2)}` and the coupled 4-variable system adjoining `{u_1 h(x_1)^2 - N(x_1), u_2 h(x_2)^2 - N(x_2), S_3^{(E_1)}(u_1, u_2, psi_x(x_Q))}` in `msolve 0.11.0` (`-v 2 -g 2 -t 1`). All `24` calls completed well inside the `5 s` cap (`0` censored) `[pcc:unverified]`.

| `p` | `N` | `ell` | Target | Roots (Direct = Coupled) | Exact Parity | Direct F4 Max Matrix (Cells) | Coupled F4 Max Matrix (Cells) | Cell Blowup | Rows Reduced (D -> C) |
|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|
| 103 | 97 | 3 | 0 | 6 = 6 | YES | `25 x 39` (`975`) | `93 x 103` (`9,579`) | `9.82x` `[pcc:unverified]` | `98 -> 330` |
| 103 | 97 | 3 | 1 | 6 = 6 | YES | `25 x 39` (`975`) | `93 x 103` (`9,579`) | `9.82x` `[pcc:unverified]` | `98 -> 330` |
| 103 | 113 | 5 | 0 | 4 = 4 | YES | `25 x 39` (`975`) | `107 x 163` (`17,441`) | `17.89x` `[pcc:unverified]` | `106 -> 367` |
| 103 | 113 | 5 | 1 | 4 = 4 | YES | `25 x 39` (`975`) | `107 x 162` (`17,334`) | `17.78x` `[pcc:unverified]` | `106 -> 367` |
| 307 | 337 | 3 | 0 | 2 = 2 | YES (`GB=`) | `25 x 39` (`975`) | `93 x 103` (`9,579`) | `9.82x` `[pcc:unverified]` | `113 -> 310` |
| 307 | 337 | 3 | 1 | 2 = 2 | YES (`GB=`) | `25 x 39` (`975`) | `93 x 103` (`9,579`) | `9.82x` `[pcc:unverified]` | `113 -> 310` |
| 307 | 331 | 5 | 0 | 2 = 2 | YES (`GB=`) | `25 x 39` (`975`) | `107 x 163` (`17,441`) | `17.89x` `[pcc:unverified]` | `113 -> 352` |
| 307 | 331 | 5 | 1 | 2 = 2 | YES (`GB=`) | `25 x 39` (`975`) | `111 x 167` (`18,537`) | `19.01x` `[pcc:unverified]` | `113 -> 354` |
| 1009 | 991 | 3 | 0 | 2 = 2 | YES (`GB=`) | `25 x 39` (`975`) | `93 x 103` (`9,579`) | `9.82x` `[pcc:unverified]` | `113 -> 310` |
| 1009 | 991 | 3 | 1 | 2 = 2 | YES (`GB=`) | `25 x 39` (`975`) | `93 x 103` (`9,579`) | `9.82x` `[pcc:unverified]` | `113 -> 310` |
| 1009 | 991 | 5 | 0 | 2 = 2 | YES (`GB=`) | `25 x 39` (`975`) | `111 x 167` (`18,537`) | `19.01x` `[pcc:unverified]` | `113 -> 352` |
| 1009 | 991 | 5 | 1 | 4 = 4 | YES | `25 x 39` (`975`) | `107 x 163` (`17,441`) | `17.89x` `[pcc:unverified]` | `106 -> 367` |

- **Mean Blowup:** `9.82x` at `deg = 3` and `18.24x` (`17.78x..19.01x`) at `deg = 5`, with `12 / 12` (`100.0%`) exact solution-set parity and `0` new algebraic constraints `[pcc:unverified]`.

---

## Panel 4: Zero-Dependency Core Lean 4 (`v4.34.1`) Formalization `[pcc:unverified]`

File: `research/prime_field_isogeny_union_factorbase_20261225/lean/IsogenyUnionFactorBase.lean` (`sha256: 4545e4bc8bc9a80f61650c69fe4cbe4632e4b0810cdcb0230a859a87f35d8160`, **`80` constructive proved theorems**, **`0 sorry`**, clean build `9.05 s`, standard axioms `[propext]` and `[propext, Quot.sound]` only — zero `Classical.choice`, zero `native_decide`) `[pcc:unverified]`.

Core certified theorems:
- `isomorphism_relation_invariance`, `isomorphism_relation_existence_equiv`, `same_base_pushforward_two_sum_tautology`, `same_base_pushforward_signed_tautology` (exact relation-tuple bijection, `0` new relations under pushforward).
- `card_unionFamily_le_mul`, `card_union_strict_lt_of_overlap`, `sumset_coverage_dominated_by_single_curve`, `strict_cost_inflation_mul`, `strict_cost_inflation_velu`, `monotone_k_cost_ladder`, `exact_k_cancellation_work_dominance` (fixed-budget `M = K * L` union coverage `<= M^m` with strict `K`-fold cost dominance for every `K >= 2`).
- `extGcd_spec`, `coprime_exists_mod_inv`, `dual_isogeny_injective`, `dual_isogeny_surjective`, `dual_isogeny_to_iso`, `isogeny_preserves_dlog` (`hat{psi} o psi = [ell]` with `gcd(ell, N) = 1` constructively induces a group isomorphism preserving discrete logs identically).
- `pullback_sm_automatic`, `coupled_sm_redundant`, `multi_curve_coupled_sm_redundant`, `graph_coupled_sm_equiv`, `macaulay_monomial_space_strict_blowup` (adjoining pullback `S_m` equations adds `0` constraints while strictly enlarging the ambient Macaulay monomial space from `binom(m + D, D)` to `binom(2m + D, D)`).

---

## Visual Summary

![Wave 58D Summary Visual](REPORT.svg)

## Prediction Scorecard `[pcc:unverified]`

| ID | Preregistered Prediction | Observed Outcome | Verdict |
|---|---|---|---|
| P1 | `100.0%` of `11,520` Vélu iso/dual checks (`deg 3, 5, 7`) | `11,520 / 11,520` (`100.0%`, `0` failures) `[pcc:unverified]` | CONFIRMED |
| P2 | Control 1B `100.0%` (`384/384`) vs `< 10%` on `E_0` | `384 / 384` (`100.0%`) vs `28 / 384` (`7.29%`, `13.71x` lift) `[pcc:unverified]` | CONFIRMED |
| P3 | Overlap `|Z_pooled| < 2.5`; pushforward `100.0000%` (`0` new rels) | `Z_pooled = +0.589` (`full-M +0.186`); `403,200` checks, `0` discrepancies `[pcc:unverified]` | CONFIRMED |
| P4 | `240/240` solves, yield `~1.00x`, work `>= 1.5x..8x`, slope `>= 0.50` > rho | `240/240` solves; yield `0.9999..1.036x`; `ops30` `2.03..11.90x` unb (`2.03..5.86x` bat); slope `1.000..1.034` vs rho `0.554` `[pcc:unverified]` | CONFIRMED |
| P5 | `12/12` `msolve` exact parity + `>= 5x` (`deg 3`) / `>= 25x` (`deg 5`) blowup | `12/12` exact parity; `9.82x` at `deg = 3`, `18.24x` mean (`19.01x` max) at `deg = 5` `[pcc:unverified]` | PARTIAL (parity & blowup direction confirmed; `deg = 5` blowup `18.24x` vs predicted `>= 25x` because `|F_0| = 8` saturates early) |
| P6 | Lean 4 builds `< 15 s`, `>= 55` theorems, `0 sorry` | `80` theorems, `0 sorry`, standard axioms only, `9.05 s` build `[pcc:unverified]` | CONFIRMED |
