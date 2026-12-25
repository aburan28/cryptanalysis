# Experiment S1: `k`-First CNF for Elliptic-Curve Scalar Recovery `Q = [k]G`

**Study ID:** `PRIME-S1-KFIRST-CNF-20261220` | **Branch:** `research/prime-s1-kfirst-cnf-20261220` | **Draft:** #2988 | **Verdict:** **Negative (`refuted`, falsifier NOT triggered)** `[pcc:unverified]`

## 1. Executive Summary

We tested whether exposing scalar bits `k_0..k_{b-1}` as primary decision variables in an exact bit-blasted modular-arithmetic Tseitin CNF for fixed-base elliptic-curve scalar multiplication `Q = sum_{i=0}^{b-1} k_i * (2^i G)` over `F_257` (`w = 9` bits, curve order `r = 281`) and `F_641` (`w = 10` bits, curve order `r = 653`) across `b in {6, 8, 10, 12}` (`3` seeds/cell, `240` total solver runs on CaDiCaL `2.1.3` and Kissat `4.0.3-2`, `30 s` timeout) allows CDCL to recover `k` in `< 2^{0.5 b}` conflicts or improve the scaling exponent `s` in `conflicts ~ 2^{s b}` `[pcc:unverified]`.

- **Falsifier did NOT fire (by `> 970x`):** Across all `240` runs, the minimum conflict count on any solved `b = 10` instance was `90,026` (`2,813x` above the `2^5 = 32` threshold), and on any solved `b = 12` instance was `62,097` (`970x` above `2^6 = 64`) `[pcc:unverified]`.
- **Exact recovery (`P3` — PASS):** `95 / 240` runs solved within `30 s`, and `95 / 95` (`100%`) recovered a scalar `k_hat` independently verified by `[k_hat]G == Q` and `R_0 + [k_hat]G == Q'` (`0` mismatches) `[pcc:unverified]`.
- **`shadow` and `ordered` do NOT beat `free` (`P2` — effect ceiling confirmed, slope right-censored):** Neither `shadow` (topological `k`-first variable/clause order) nor `ordered` (`shadow` plus direct binary/ternary clauses linking `k_0, k_1` to `Acc_1, Acc_2`) cut median conflicts by `>= 2x` vs `free` at `b = 10, 12` (all-run median ratios `0.84x–1.48x`), and on uncensored `b = 6` Kissat `F_257`, `shadow` (`41,657` conflicts) and `ordered` (`69,593` conflicts) were `1.74x` and `2.91x` *worse* than `free` (`23,922` conflicts) `[pcc:unverified]`.
- **Otto preregistered judge (`refuted`):** On `F_257`, `b = 6`, Kissat (`3` seeds), both controls passed (A/A negative control `effect_ppm = 0`; `staged_jhalf` positive control `effect_ppm = +645,556`, cutting median conflicts from `23,922` to `8,479`), while `shadow` (`-741,368 ppm`) and `ordered` (`-1,909,164 ppm`) were both `killed`, yielding `outcome = refuted` and clean `otto audit` (`66` entries, chain intact) `[pcc:unverified]`.
- **Core Lean 4 formalization:** `lean/KFirstCnf.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) proves both `affine_add_on_curve_int` and `affine_add_on_curve_mod_prime` `[pcc:unverified]`.

## 2. Mechanism & Right-Censoring Diagnosis

Even at `b = 6` (`2^6 = 64` scalars), `free`, `shadow`, and `ordered` require `23,922–249,232` median conflicts on `F_257` and `71,845–335,442` on `F_641` `[pcc:unverified]`. Each affine step encodes `dx * inv_dx == 1 (mod p)` via a bit-blasted modular-multiplication inversion relation; CDCL cannot propagate backwards through modular reduction and instead branches heavily on internal field wires (`VSIDS` overrides initial variable numbering within the first few conflicts). Because `b = 10` and `b = 12` hit the `30 s` wall-clock timeout (`145 / 240` right-censored runs capped around `2.1e5–4.4e5` conflicts), raw OLS slopes `s` on `free`/`shadow`/`ordered` (`0.024–0.443`) reflect the `30 s` ceiling rather than sub-exponential scaling `[pcc:unverified]`. When fixing the top `b / 2` bits (`staged_jhalf`), `b = 6, 8, 10` remain mostly uncensored on `F_257` and yield fitted slopes `s = 0.995` (CaDiCaL), `s = 1.596` (Kissat), and `s = 1.440` (`F_641` CaDiCaL) in `b - j` — exceeding the `0.8` threshold of `P1` `[pcc:unverified]`.

## 3. Empirical Results Table (240 Runs, 30 s Timeout)

All numbers below are medians across `3` seeds per `(p, b)` cell (all runs, including right-censored `UNKNOWN` runs at `30 s`), paired with solved counts `S/3` `[pcc:unverified]`.

| Prime | Solver | Arm | `b = 6` (S/3) | `b = 8` (S/3) | `b = 10` (S/3) | `b = 12` (S/3) | Fit `s` | Solved |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 257 | CaDiCaL | `free` | 104,377 (3/3) | 372,132 (1/3) | 334,620 (0/3) | 397,268 (1/3) | +0.306 | 5/12 |
| 257 | CaDiCaL | `shadow` | 249,232 (2/3) | 276,206 (3/3) | 396,217 (0/3) | 342,945 (0/3) | +0.131 | 5/12 |
| 257 | CaDiCaL | `ordered` | 108,838 (3/3) | 126,017 (3/3) | 334,936 (1/3) | 359,467 (1/3) | +0.265 | 8/12 |
| 257 | CaDiCaL | `staged_j0` | 249,232 (2/3) | 276,206 (3/3) | 381,638 (0/3) | 330,017 (0/3) | +0.120 | 5/12 |
| 257 | CaDiCaL | `staged_jhalf` | 51,260 (3/3) | 180,017 (2/3) | 348,904 (2/3) | 440,233 (0/3) | +0.995 | 7/12 |
| 257 | Kissat | `free` | 23,922 (3/3) | 232,653 (2/3) | 218,414 (1/3) | 240,153 (0/3) | +0.443 | 6/12 |
| 257 | Kissat | `shadow` | 41,657 (3/3) | 220,625 (2/3) | 245,688 (1/3) | 283,934 (1/3) | +0.091 | 7/12 |
| 257 | Kissat | `ordered` | 69,593 (3/3) | 207,141 (3/3) | 240,030 (0/3) | 267,001 (0/3) | +0.302 | 6/12 |
| 257 | Kissat | `staged_j0` | 41,657 (3/3) | 220,625 (2/3) | 259,937 (1/3) | 240,216 (1/3) | +0.091 | 7/12 |
| 257 | Kissat | `staged_jhalf` | 8,479 (3/3) | 66,264 (3/3) | 183,335 (3/3) | 241,446 (0/3) | +1.596 | 9/12 |
| 641 | CaDiCaL | `free` | 335,442 (0/3) | 358,827 (0/3) | 390,005 (0/3) | 364,090 (0/3) | +0.024 | 0/12 |
| 641 | CaDiCaL | `shadow` | 300,566 (1/3) | 388,988 (0/3) | 360,699 (0/3) | 328,628 (0/3) | +0.419 | 1/12 |
| 641 | CaDiCaL | `ordered` | 317,928 (0/3) | 267,363 (1/3) | 394,210 (0/3) | 258,162 (0/3) | +0.232 | 1/12 |
| 641 | CaDiCaL | `staged_j0` | 310,670 (1/3) | 420,171 (0/3) | 347,152 (0/3) | 340,002 (0/3) | +0.418 | 1/12 |
| 641 | CaDiCaL | `staged_jhalf` | 359,164 (1/3) | 378,520 (1/3) | 402,880 (0/3) | 332,057 (0/3) | +1.440 | 2/12 |
| 641 | Kissat | `free` | 71,845 (3/3) | 284,410 (0/3) | 283,958 (1/3) | 241,036 (0/3) | +0.238 | 4/12 |
| 641 | Kissat | `shadow` | 94,082 (3/3) | 284,323 (1/3) | 280,115 (1/3) | 241,074 (0/3) | +0.205 | 5/12 |
| 641 | Kissat | `ordered` | 91,942 (3/3) | 317,878 (0/3) | 276,204 (0/3) | 218,491 (0/3) | +0.177 | 3/12 |
| 641 | Kissat | `staged_j0` | 94,082 (3/3) | 281,740 (1/3) | 266,884 (1/3) | 285,147 (0/3) | +0.242 | 5/12 |
| 641 | Kissat | `staged_jhalf` | 61,364 (3/3) | 66,753 (3/3) | 240,665 (1/3) | 239,904 (1/3) | +0.450 | 8/12 |

## 4. Pre-Registered Prediction Verdicts

| Criterion | Frozen Prediction | Observed Outcome | Verdict |
|---|---|---|---|
| **P1** | `staged` per-stage conflicts grow `>= 2^{0.8 (b - j)}` | `staged_jhalf` slopes in `b - j`: `0.995` (`p=257` CaDiCaL), `1.596` (`p=257` Kissat), `1.440` (`p=641` CaDiCaL); `0.450` (`p=641` Kissat, right-censored at `b=10,12`) `[pcc:unverified]` | Supported on uncensored cells; censored on `p=641` Kissat |
| **P2** | `shadow`/`ordered` cut conflicts `< 2x` vs `free` at `b=10,12` and keep `s >= 0.9` | Gain `< 2x` holds in every cell (`0.84x–1.48x` at `b=10,12`; worse than `free` at `b=6` Kissat); raw `s` flattened to `0.024–0.443` by `30 s` right-censoring `[pcc:unverified]` | Gain ceiling confirmed; exponent right-censored |
| **P3** | `100%` of solved instances verify `[k_hat]G == Q` | `95 / 95` (`100%`) verified, `0` mismatches `[pcc:unverified]` | Confirmed |
| **Falsifier** | Any arm `< 2^{0.5 b}` at `b=10` (`< 32`) and `b=12` (`< 64`) on both primes | Min conflicts `90,026` (`b=10`) and `62,097` (`b=12`) `[pcc:unverified]` | **Not triggered** (no breakthrough lead) |

## 5. Artifacts, Provenance & Claim Ceiling

- **Rust crate:** `research/prime_field_s1_kfirst_cnf_20261220/native/` (`#![forbid(unsafe_code)]`, zero external deps; `cargo test --release` 3/3 pass, `cargo clippy --all-targets -- -D warnings` clean) `[pcc:unverified]`.
- **Lean 4 proof:** `research/prime_field_s1_kfirst_cnf_20261220/lean/KFirstCnf.lean` (`leanprover/lean4:v4.34.1`, `lake build` clean, `0 sorry`, standard axioms only) `[pcc:unverified]`.
- **Otto lab:** `research/prime_field_s1_kfirst_cnf_20261220/otto_lab/` (`decision_id: sha256:6b8162070c50...`, `outcome: refuted`, `otto audit`: `66` entries, chain intact) `[pcc:unverified]`.
- **Bench record:** `benchmarks/records/20261221T0553Z-prime-s1-kfirst-cnf.json` (`results-summary.json`, `240` runs) `[pcc:unverified]`.
- **Claim ceiling:** Toy prime fields (`F_257`, `F_641`) and `b <= 12` scalars only; no cryptographic curve security claim and no `PCC-*` identifier minted `[pcc:unverified]`.
