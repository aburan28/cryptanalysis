# Wave 59B Report: Binary & Prime-Field PDP Matched CDCL (`cadical`, `kissat`) vs Gröbner F4 (`msolve`) vs Exact MITM Closure (`BIN-PRIME-PDP-SAT-F4-CLOSURE-20261225`)

- **Experiment ID:** `EXP-BPPD-001`
- **Resolving Atlas Leads:** `LEAD-ICP-icperf-binary-pdp-solver` (`H-ICPERF-c9380d`) and `LEAD-ICB-decomposition-encoding-and-sat` — **BOTH CLOSED (`OBSTRUCTED_NO_SUB_RHO_ROUTE`, `transfers_to_prime_field_fp: false`)** `[pcc:unverified]`
- **Clean-Tree Benchrec Record:** [`20261226T0103Z-bin-prime-pdp-sat-f4-closure.json`](../../benchmarks/records/20261226T0103Z-bin-prime-pdp-sat-f4-closure.json) (`commit_dirty: false`, `wall_s = 17.0 s`, Commit 2 SHA `6fa9fb9238`, live `cadical 2.1.3`, `kissat 4.0.3`, `msolve 0.11.0`) `[pcc:unverified]`
- **Raw Evidence:** [`benchmarks/20261225-bin-prime-pdp-sat-f4-closure/results.json`](../../benchmarks/20261225-bin-prime-pdp-sat-f4-closure/results.json) (`sha256: 10a302b3e364c2f20a5e0a0eb38ae7b768ee15d1032f39fba0e3f030ecb5db07`) `[pcc:unverified]`
- **Formal Verification:** [`lean/BinPrimePdpSatF4Closure.lean`](lean/BinPrimePdpSatF4Closure.lean) (`80` constructive proved theorems, `0 sorry`, Lean 4 `v4.34.1`, standard axioms `[propext, Quot.sound]` only, `4.14 s` build) `[pcc:unverified]`
- **Visual Summary:** [`REPORT.svg`](REPORT.svg) / [`REPORT.pdf`](REPORT.pdf)

---

## Executive Summary

We execute a matched, ground-truth-verified benchmark comparing live CDCL (`cadical 2.1.3`, `kissat 4.0.3`), Boolean and prime-field Gröbner F4 (`msolve 0.11.0`), and exact enumeration/MITM across `506` seeded binary and prime-field point decomposition problem (PDP) instances (`12` linear XOR controls, `30` planted binary EC decompositions, `63` side-classified binary instances, `328` binary UNSAT race runs across `4` encodings, `48` twist-ablation instances, and `25` prime-field $E(\mathbb{F}_p)$ $S_3$ instances plus `20` verified Pollard rho solves), backed by `80` constructive Lean 4 theorems `[pcc:unverified]`.

1. **Zero Solver Discrepancies & 100% Positive-Control Calibration:** `msolve 0.11.0` solves `12/12` planted full-rank linear `GF(2)` XOR/affine systems ($k \in \{8, 12, 16, 20\}$) at solving degree `d_solv = 1` (`mean 58.48 ms`, `100%` unique witness verified); all four solvers recover `30/30` (`18/18` $S_3$ + `12/12` $S_4$) planted binary decompositions with `100%` exact elliptic-curve group-addition verification $P_1 + \dots + P_m = Q$; and across `63` side-classified binary instances (`SAT_ON_CURVE`, `SAT_TWIST_ONLY`, `UNSAT_ALGEBRAIC`) plus `328` binary UNSAT race runs and `25` prime-field instances, there are **exact `0` uncensored solver discrepancies** (`msolve` `0` censored across all `506` runs) `[pcc:unverified]`.
2. **Resolution of `LEAD-ICP-icperf-binary-pdp-solver` (`H-ICPERF-c9380d`):** The `>= 10x` CDCL-vs-F4 structural gap discriminator triggers decisively on `5` binary $S_4$ ($m=3$) UNSAT cells, peaking at **`21.94x`** (`cadical 6,328.1 ms` vs `msolve 288.4 ms`, `kissat >= 8,004.2 ms` / `>= 27.75x`) on `m = 3, n = 17, l = 5, direct`, with `18.50x` (`emem`), `16.00x` (`sym`), and `10.59x` (`n = 13, l = 5, direct`), confirming that native `GF(2)` F4 handles chained Weil-descended polynomial structure far more efficiently than raw CNF-CDCL at `m = 3, l >= 4` (whereas on trivial $S_3$ instances `cadical` wins on constant startup latency `2.2–19.4 ms` vs `43–68 ms`) `[pcc:unverified]`.
3. **Resolution of `LEAD-ICB-decomposition-encoding-and-sat`:** Encoding transformations provide **bounded constant factors only** and never lower the asymptotic scaling exponent $\alpha$ below the Lean-proved sub-rho threshold $\alpha < m/2 - 1 = 0.50$ at $m = 3$: exact Artin–Schreier `E`-membership (`Tr(x_i + a + b/x_i^2) = 0`) eliminates `24/24` (`100%`) `SAT_TWIST_ONLY` instances and preserves `24/24` (`100%`) `SAT_ON_CURVE` instances while cutting $S_4$ UNSAT `cadical` conflicts by `2.556x` geomean (`<= 2^3 = 8x`); $S_3$ symmetrisation (`sym`) cuts conflicts by `1.502x` (`<= 3! = 6x`); and `sym_emem` cuts conflicts by `4.811x` (`<= 48x`), while pooled $S_4$ OLS scaling exponents remain `2.386–2.719` (`cadical` conflicts), `1.813–3.253` (`kissat` conflicts), `2.826–3.632` (`msolve` peak cells), and `0.781–0.896` (`msolve` wall ms, rising to `1.040–1.393` at `n = 17`) `[pcc:unverified]`.
4. **Universal Exact MITM Dominance & Prime-Field Non-Transfer (`transfers_to_prime_field_fp: false`):** Exact hash-table MITM beats `cadical`, `kissat`, and `msolve` F4 on **`328/328` (`100.0%`)** of tested binary UNSAT cells (`278x–10,315x` faster than `msolve`), and on prime-order $E(\mathbb{F}_p)$ ($b \in \{6..10\}$, $|B| \in \{8..32\}$, `25/25` 4-solver parity, `20/20` Pollard rho verified), bit-blasted CDCL and native $\mathbb{F}_p$ `msolve` F4 (`d_F4 = |B| + 3` = `11..35`) blow up by **`54,099x`** (`cadical`), **`134,902x`** (`kissat`), and **`2,750x`** (`msolve`) over exact MITM at `b = 10` (`0` sub-rho routes) `[pcc:unverified]`.

---

## 1. Panel 1 — Positive Controls & Exact Side-Classified Ground-Truth Table

### 1.1 Control 1A: Linear `GF(2)` XOR/Affine & Planted Binary $S_3$/$S_4$ Recovery
- **Planted Linear `GF(2)` XOR/Affine (`12` draws across `k in {8, 12, 16, 20}`):** `msolve 0.11.0` solves `12/12` (`100.0%`) at exact solving degree `d_solv = 1` (`mean wall = 58.48 ms`, `0` nonlinear rounds) with `12/12` unique reduced-GB witness verification `[pcc:unverified]`.
- **Planted Binary On-Curve Decompositions (`30` draws across all `6` binary curves: `k11, g11, k13, g13, k17, g17`):** `cadical 2.1.3`, `kissat 4.0.3`, `msolve 0.11.0`, and exact MITM recover `18/18` planted $S_3$ ($l \in \{4, 5, 6\}$) and `12/12` planted $S_4$ ($l \in \{3, 4\}$) decompositions (`30/30 = 100.0%`), with every recovered witness verified against exact binary elliptic-curve group addition $\pm P_1 \pm \dots \pm P_m = Q$ `[pcc:unverified]`.

### 1.2 Control 1B: Exact Side-Classified Ground-Truth Table (`63` Instances)
Across `k11`, `k13`, `k17` for $S_3$ ($l \in \{3, 4, 5, 6\}$) and $S_4$ ($l \in \{3, 4, 5\}$), one seeded instance from each exact ground-truth class (`SAT_ON_CURVE`, `SAT_TWIST_ONLY`, `UNSAT_ALGEBRAIC`) is solved by all four solvers on `direct` `[pcc:unverified]`:
- **Uncensored 4-solver agreement:** **`61/61` (`100.0%`, `0` discrepancies)** `[pcc:unverified]`.
- **Explicit censoring (`8,000 ms` per-call cap):** Exactly `2/63` instances (`k17, m = 3, l = 5` `SAT_ON_CURVE` in `kissat`; `k17, m = 3, l = 5` `UNSAT_ALGEBRAIC` in `cadical` & `kissat`) hit the `8,000 ms` CDCL timeout while `msolve 0.11.0` and exact MITM agreed on `63/63` (`100.0%`) `[pcc:unverified]`.

---

## 2. Panel 2 — Matched Binary $S_3$ & $S_4$ Solver Race Across Encodings

### 2.1 Exact Solver Comparison on Representative Binary $S_4$ ($m=3$) UNSAT Cells
Every cell below averages across seeded Koblitz and generic binary curves (`0` uncensored discrepancies across all `328` UNSAT runs; `msolve` `0/328` censored, `cadical` `2/328` censored, `kissat` `5/328` censored, all at `n = 17, l = 5`) `[pcc:unverified]`:

| Cell (`m=3`, UNSAT) | Encoding | CaDiCaL (ms / confl) | Kissat (ms) | `msolve` F4 (ms / `d_F4` / peak cells) | Exact MITM (ms) | Best CDCL / F4 | F4 / MITM |
|---|---|---:|---:|---:|---:|---:|---:|
| `n=11, l=3` | `direct` | `30.9` / `1,902` | `112.6` | `66.1` / `3.5` / `1.03M` | `0.0341` | `0.47x` | `1,938x` |
| `n=11, l=4` | `direct` | `181.8` / `10,410` | `304.4` | `94.5` / `4.0` / `58.9M` | `0.1360` | `1.92x` | `695x` |
| `n=11, l=5` | `direct` | `969.9` / `51,405` | `1,317.2` | `176.7` / `4.0` / `230.5M` | `0.5725` | `5.49x` | `309x` |
| `n=13, l=3` | `direct` | `51.1` / `3,183` | `247.5` | `64.7` / `4.0` / `4.10M` | `0.0495` | `0.79x` | `1,307x` |
| `n=13, l=4` | `direct` | `395.0` / `23,592` | `1,018.5` | `123.5` / `4.0` / `125.4M` | `0.2053` | `3.20x` | `602x` |
| `n=13, l=5` | `direct` | `1,877.0` / `84,519` | `3,610.5` | `177.2` / `4.0` / `363.1M` | `0.6364` | **`10.59x`** | `278x` |
| `n=17, l=3` | `direct` | `48.5` / `2,616` | `330.2` | `68.8` / `3.8` / `5.89M` | `0.0659` | `0.71x` | `1,045x` |
| `n=17, l=4` | `direct` | `913.6` / `43,860` | `3,191.3` | `179.9` / `4.0` / `338.0M` | `0.2622` | `5.08x` | `686x` |
| `n=17, l=4` | `sym_emem` | `123.1` / `4,965` | `314.3` | `201.3` / `4.0` / `228.7M` | `0.1209` | `0.61x` | `1,665x` |
| `n=17, l=5` | `direct` | `6,328.1` / `240,431` | `>=8,004.2` | `288.4` / `4.0` / `1,049.4M` | `1.0320` | **`21.94x`** | `280x` |
| `n=17, l=5` | `emem` | `5,012.8` / `186,178` | `5,850.8` | `270.9` / `4.0` / `1,048.4M` | `0.6354` | **`18.50x`** | `426x` |
| `n=17, l=5` | `sym` | `5,450.2` / `186,338` | `>=8,003.6` | `340.7` / `4.0` / `824.7M` | `0.6378` | **`16.00x`** | `534x` |
| `n=17, l=5` | `sym_emem` | `794.5` / `33,664` | `4,934.7` | `423.2` / `4.0` / `824.6M` | `0.3309` | `1.88x` | `1,279x` |

All table cells above are empirical measurements from `results.json` `[pcc:unverified]`.

### 2.2 Discriminating `H-ICPERF-c9380d`, Constant-Factor Encoding Ceilings, & OLS Exponents $\alpha$
- **`H-ICPERF-c9380d` (`>= 10x` Structural Gap):** `msolve 0.11.0` beats the faster CDCL solver (`cadical`) by `>= 10x` on `5` cells (`peak = 21.94x` on `m=3, n=17, l=5, direct`; `kissat / msolve` reaches `>= 27.75x`), because chained $S_3$ at `n = 17, l = 5` is overdetermined (`2n = 34 >= 3l + n = 32`), allowing `GF(2)` F4 to refute at `d_F4 = 4` while CNF-CDCL lacks native linear-XOR elimination and explodes exponentially in conflicts (`240,431` conflicts) `[pcc:unverified]`.
- **Exact `E`-Membership Twist Ablation (`48` paired instances across all `6` curves):** Adjoining the exact Artin–Schreier trace condition $\operatorname{Tr}(x_i + a + b/x_i^2) = 0$ eliminates **`24/24` (`100.0%`)** of `SAT_TWIST_ONLY` instances (`SAT -> UNSAT` across `cadical`, `kissat`, `msolve`) while preserving **`24/24` (`100.0%`)** of `SAT_ON_CURVE` instances (`SAT -> SAT` across all three solvers) `[pcc:unverified]`.
- **Bounded Constant-Factor UNSAT Reductions:** On paired $S_4$ UNSAT draws, `emem` reduces `cadical` conflicts by `2.556x` geomean (`2.131x` median, `2.342x` wall, strictly `<= 2^3 = 8x`), `sym` reduces conflicts by `1.502x` geomean (`1.342x` wall, strictly `<= 3! = 6x`), and `sym_emem` reduces conflicts by `4.811x` geomean (`4.071x` wall, strictly `<= 48x`); on $S_3$ UNSAT, `emem` yields `1.585x` (`<= 4x`) and `sym` yields `2.378x` (`~2x`) `[pcc:unverified]`.
- **Pooled OLS Scaling Exponents $\alpha$ (`log2(cost)` vs `l`) vs Sub-Rho Threshold ($\alpha < m/2 - 1$):**

| Arity & Threshold | Encoding | CaDiCaL conflicts $\alpha$ (`95% CI`) | Kissat conflicts $\alpha$ | `msolve` peak cells $\alpha$ | `msolve` wall ms $\alpha$ (`n=17`) | Exact MITM ops $\alpha$ |
|---|---|---:|---:|---:|---:|---:|
| `m=2` (`alpha < 0.00`) | `direct` | `1.553` `[1.38, 1.72]` | `3.723` | `2.014` | `0.016` (setup) | `1.000` |
| `m=2` (`alpha < 0.00`) | `sym_emem` | `1.707` `[1.46, 1.96]` | `0.466` | `1.402` | `0.005` (setup) | `0.998` |
| `m=3` (`alpha < 0.50`) | `direct` | **`2.576`** `[2.21, 2.94]` | `1.813` | **`3.632`** | `0.781` (`1.085`) | `1.937` |
| `m=3` (`alpha < 0.50`) | `sym` | **`2.692`** `[2.41, 2.98]` | `2.042` | **`2.826`** | `0.784` (`1.143`) | `1.833` |
| `m=3` (`alpha < 0.50`) | `emem` | **`2.719`** `[2.17, 3.27]` | `3.025` | **`3.626`** | `0.796` (`1.040`) | `1.795` |
| `m=3` (`alpha < 0.50`) | `sym_emem` | **`2.386`** `[1.99, 2.78]` | `3.253` | **`2.922`** | `0.896` (`1.393`) | `1.624` |

Every encoding and every solver stays far above the `alpha < 0.50` sub-rho threshold at `m = 3` (with `n = 17` `cadical` conflict slopes `2.607–3.556` and `msolve` peak-cell slopes `3.316–4.072`), and exact MITM beats `cadical`, `kissat`, and `msolve` on `328/328` (`100.0%`) of tested binary UNSAT cells `[pcc:unverified]`.

---

## 3. Panel 3 — Prime-Field $E(\mathbb{F}_p)$ $S_3$ Bit-Blasted CDCL vs $\mathbb{F}_p$ F4 vs Exact MITM

Across five non-anomalous prime-order curves ($b \in \{6, 7, 8, 9, 10\}$, `25` matched instances: `2` planted SAT + `3` UNSAT per curve; plus `20` verified Pollard rho solves), all four solvers achieve **`25/25` (`100.0%`) exact SAT/UNSAT parity** (`10/10` SAT witnesses EC-verified, `20/20` Pollard rho solves verified) `[pcc:unverified]`:

| Curve (`b`, `p`, `#E`) | `|B|` | CNF (`vars / clauses`) | CaDiCaL (ms) | Kissat (ms) | `msolve` $\mathbb{F}_p$ (ms / `d_F4` / cells) | Exact MITM (ms) | CaDiCaL / MITM | F4 / MITM | Rho steps |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `fp_6b` (`p=53, N=61`) | `8` | `2,311 / 7,748` | `118.02` | `233.87` | `63.60` / `11` / `975` | `0.0756` | `1,562x` | `842x` | `18.0` |
| `fp_7b` (`p=101, N=109`) | `11` | `3,207 / 10,851` | `140.44` | `518.77` | `57.55` / `14` / `1,767` | `0.0059` | `23,987x` | `9,829x` | `16.5` |
| `fp_8b` (`p=211, N=223`) | `16` | `4,615 / 15,763` | `359.71` | `705.04` | `73.27` / `19` / `3,567` | `0.0059` | `60,898x` | `12,404x` | `40.5` |
| `fp_9b` (`p=467, N=443`) | `22` | `5,809 / 20,086` | `834.54` | `1,690.71` | `69.13` / `25` / `6,519` | `0.0071` | `117,132x` | `9,703x` | `91.5` |
| `fp_10b` (`p=1009, N=1013`) | `32` | `7,723 / 27,217` | `1,342.82` | `3,348.47` | `68.25` / `35` / `13,359` | `0.0248` | **`54,099x`** | **`2,750x`** | `127.5` |

Native $\mathbb{F}_p$ `msolve` F4 tracks exact solving degree `d_F4 = |B| + 3` (`11 -> 35`, growing linearly with $\sqrt{p}$), while bit-blasted modular arithmetic explodes to `7,723` variables and `27,217` clauses at just `10` bits (`134,902x` slower than exact MITM for `kissat`), confirming **`transfers_to_prime_field_fp: false`** and **`0` sub-rho routes** `[pcc:unverified]`.

---

## 4. Panel 4 — Zero-Dependency Core Lean 4 (`v4.34.1`) Formalization

[`lean/BinPrimePdpSatF4Closure.lean`](lean/BinPrimePdpSatF4Closure.lean) compiles in `4.14 s` with **`80` constructive proved theorems**, **`0 sorry`**, zero external imports, and standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`:
1. **Sub-Rho Per-Attempt Exponent Threshold (`sub_rho_threshold_exact_rat`, `sub_rho_strict_iff`, `m2_no_sub_rho_for_any_nonneg_alpha`, `m3_alpha_ge_half_cannot_beat_rho`, `linear_algebra_omega2_floor`):** Proves that for optimal balance $l^* = n/m$, beating Pollard rho requires strictly $\alpha < m/2 - 1$ (`< 0` at $m=2$, `< 0.5` at $m=3$, `< 1` at $m=4$), and any $\alpha \ge m/2 - 1$ forces total IC work $\ge \Omega(2^{n/2})$ regardless of constant-factor speedups `[pcc:unverified]`.
2. **`E`-Membership Soundness & $\le 2^m$ Twist-Factor Ceiling (`emem_sound_eliminates_twist_tuple`, `emem_eliminates_sat_twist_only`, `emem_preserves_sat_on_curve`, `emem_domain_reduction_le_two_pow_m`, `frobenius_s4_twist_parity_even`):** Proves `100%` elimination of `SAT_TWIST_ONLY`, `100%` preservation of `SAT_ON_CURVE`, and the exact `<= 2^m` domain reduction ceiling (`<= 4x` at `m=2`, `<= 8x` at `m=3`) with zero effect on $\alpha$ `[pcc:unverified]`.
3. **$S_m$ Symmetrisation $\le m!$ Ceiling (`orderedCount_mul_fact_eq_risingFact`, `sym_general_multiset_ceiling`, `combined_emem_sym_ceiling`, `combined_m3_ceiling_48`):** Proves constructively for all arities $m$ that quotienting by $S_m$ permutations divides search space by at most $m!$ (`<= 2` at `m=2`, `<= 6` at `m=3`), and combined with `E`-membership gives at most `2^m * m!` (`<= 48` at `m=3`) `[pcc:unverified]`.
4. **Prime-Field $E(\mathbb{F}_p)$ Bit-Blasting & MITM Lower Bound (`fp_f4_deg_strict_mono`, `fp_ic_m2_idealized_ge_sqrt_N`, `fp_ic_m2_mitm_ge_N`, `fp_ic_m2_solver_blowup_ge_N`, `fp_pollard_rho_dominates_mitm_ic`):** Proves even an idealized $O(1)$-per-attempt $S_3$ oracle satisfies $W_{\text{IC}}^2 \ge N$, while any solver paying $\ge |B|$ (including MITM, bit-blasted CDCL, and $\mathbb{F}_p$ F4) incurs total work $\ge N \gg \sqrt{N}$ `[pcc:unverified]`.

---

## 5. Disposition of Atlas Leads & Audit Verification

- **`LEAD-ICP-icperf-binary-pdp-solver` (`H-ICPERF-c9380d`):** **CLOSED** — `msolve 0.11.0` `GF(2)` F4 outperforms pure CNF-CDCL (`cadical`, `kissat`) by up to `21.94x` (`>= 27.75x` vs `kissat`) on hard binary $S_4$ UNSAT cells (`5` cells `>= 10x`), yet both CDCL and F4 remain strictly super-rho (`alpha >> 0.50`) and lose to exact MITM on `328/328` (`100%`) of tested cells `[pcc:unverified]`.
- **`LEAD-ICB-decomposition-encoding-and-sat`:** **CLOSED** — `E`-membership (`2.556x <= 8x`), $S_m$ symmetrisation (`1.502x <= 6x`), and combined `sym_emem` (`4.811x <= 48x`) yield bounded constant factors only with zero reduction in asymptotic exponent $\alpha$, and prime-field transfer fails (`transfers_to_prime_field_fp: false`, `0` sub-rho routes) `[pcc:unverified]`.
- **Reproducibility & Verification:** Verified by clean-tree `benchrec` (`commit_dirty: false`, `17.0 s`), Otto V0 certificate audit (`otto audit --reverify` exit `0`), `otto lint-prose REPORT.md` (exit `0`), and `tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`) `[pcc:unverified]`.
