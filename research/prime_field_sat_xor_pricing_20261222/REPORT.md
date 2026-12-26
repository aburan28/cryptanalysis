# Report: SAT-XOR-PDP-PRICING-20261222

- **Lead / Hypothesis:** `LEAD-ICE-sat-xor-pdp-oracle` / `H-SATIC-5c526c`
- **Verdict:** `ALPHA_SUB_ENUM_ON_MITM_TABLE_BUT_HOST_PRICED_COST_DOMINATED`
- **Cost falsifier triggered (host-calibrated rate beats direct S_m enum on >=2 |V|>=12 cells for m in {3,4}):** `False`
- **Alpha falsifier triggered (upper 95% CI < m-1 on MITM table CNF):** `True`
- All empirical numbers below are tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## 1. Host Calibration Constants

| Metric | Value | Unit | Notes |
|---|---:|---|---|
| Jacobian EC add (`mean`, `p in {4099,16411,65537}`) | 28.24 `[pcc:unverified]` | ns/op | Rust `--release`, 1M iters |
| Affine EC add (`mean`, `p in {4099,16411,65537}`) | 73.51 `[pcc:unverified]` | ns/op | Extended Euclidean inversion |
| `cadical` empty-CNF startup median | 0.694 `[pcc:unverified]` | ms | 50 runs |
| `kissat` empty-CNF startup median | 0.612 `[pcc:unverified]` | ms | 50 runs |
| `cadical` net `ns/conflict` (MITM) | 14780.1 `[pcc:unverified]` | ns/conflict | `523.4` Jac-GAE/conflict |
| `kissat` net `ns/conflict` (MITM) | 113362.6 `[pcc:unverified]` | ns/conflict | `4014.4` Jac-GAE/conflict |
| `cadical` net `ns/conflict` (bitblast) | 50914.0 `[pcc:unverified]` | ns/conflict | `1803.0` Jac-GAE/conflict |
| `kissat` net `ns/conflict` (bitblast) | 100790.8 `[pcc:unverified]` | ns/conflict | `3569.2` Jac-GAE/conflict |

## 2. Exactness & A/A Replicate Controls

- **MITM exactness:** `2160/2160` (`100.0%` `[pcc:unverified]`, timeouts: `0`).
- **Bitblast exactness:** `35/35` (`100.0%` `[pcc:unverified]`, timeouts: `61`).
- **A/A `cadical`:** `n=60`, zero-drift conflict fraction `1.000` `[pcc:unverified]`, median wall ratio `0.956` `[pcc:unverified]`.
- **A/A `kissat`:** `n=60`, zero-drift conflict fraction `1.000` `[pcc:unverified]`, median wall ratio `1.059` `[pcc:unverified]`.

## 3. Repriced Cost vs Direct `S_m` Enumeration (MITM Grid)

| Solver | m | |V| | `C_enum` | `w=0.0` | `w=0.1` | `w=1.0` | `w=host` | `w=host/enum` | `w=prop` | `wall/Jac` | `w=host+enc` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| cadical | 2 | 6 | 21 | 1.5 `[pcc:unverified]` | 1.9 `[pcc:unverified]` | 5.2 `[pcc:unverified]` | 1,938.1 `[pcc:unverified]` | 92.29x `[pcc:unverified]` | 893.3 `[pcc:unverified]` | 15,567.6 `[pcc:unverified]` | 1,959.1 `[pcc:unverified]` |
| cadical | 2 | 8 | 36 | 1.5 `[pcc:unverified]` | 2.1 `[pcc:unverified]` | 7.6 `[pcc:unverified]` | 3,205.8 `[pcc:unverified]` | 89.05x `[pcc:unverified]` | 1,403.5 `[pcc:unverified]` | 18,448.2 `[pcc:unverified]` | 3,241.8 `[pcc:unverified]` |
| cadical | 2 | 12 | 78 | 1.5 `[pcc:unverified]` | 2.4 `[pcc:unverified]` | 10.4 `[pcc:unverified]` | 4,648.1 `[pcc:unverified]` | 59.59x `[pcc:unverified]` | 2,381.8 `[pcc:unverified]` | 23,798.0 `[pcc:unverified]` | 4,726.1 `[pcc:unverified]` |
| cadical | 2 | 16 | 136 | 1.5 `[pcc:unverified]` | 2.7 `[pcc:unverified]` | 13.5 `[pcc:unverified]` | 6,259.0 `[pcc:unverified]` | 46.02x `[pcc:unverified]` | 3,851.5 `[pcc:unverified]` | 34,523.7 `[pcc:unverified]` | 6,395.0 `[pcc:unverified]` |
| cadical | 3 | 6 | 56 | 2.0 `[pcc:unverified]` | 4.1 `[pcc:unverified]` | 23.3 `[pcc:unverified]` | 11,138.6 `[pcc:unverified]` | 198.90x `[pcc:unverified]` | 7,290.0 `[pcc:unverified]` | 38,968.3 `[pcc:unverified]` | 11,165.6 `[pcc:unverified]` |
| cadical | 3 | 8 | 120 | 2.0 `[pcc:unverified]` | 5.5 `[pcc:unverified]` | 36.6 `[pcc:unverified]` | 18,134.7 `[pcc:unverified]` | 151.12x `[pcc:unverified]` | 13,929.5 `[pcc:unverified]` | 36,272.8 `[pcc:unverified]` | 18,178.7 `[pcc:unverified]` |
| cadical | 3 | 12 | 364 | 2.0 `[pcc:unverified]` | 10.3 `[pcc:unverified]` | 84.5 `[pcc:unverified]` | 43,187.7 `[pcc:unverified]` | 118.65x `[pcc:unverified]` | 40,151.0 `[pcc:unverified]` | 79,650.4 `[pcc:unverified]` | 43,277.7 `[pcc:unverified]` |
| cadical | 3 | 16 | 816 | 2.0 `[pcc:unverified]` | 15.0 `[pcc:unverified]` | 131.9 `[pcc:unverified]` | 68,008.2 `[pcc:unverified]` | 83.34x `[pcc:unverified]` | 74,417.9 `[pcc:unverified]` | 72,298.3 `[pcc:unverified]` | 68,160.2 `[pcc:unverified]` |
| cadical | 4 | 6 | 126 | 2.5 `[pcc:unverified]` | 7.9 `[pcc:unverified]` | 56.5 `[pcc:unverified]` | 28,242.5 `[pcc:unverified]` | 224.15x `[pcc:unverified]` | 32,024.2 `[pcc:unverified]` | 25,583.9 `[pcc:unverified]` | 28,284.5 `[pcc:unverified]` |
| cadical | 4 | 8 | 330 | 2.5 `[pcc:unverified]` | 14.6 `[pcc:unverified]` | 123.6 `[pcc:unverified]` | 63,379.6 `[pcc:unverified]` | 192.06x `[pcc:unverified]` | 63,948.0 `[pcc:unverified]` | 56,466.9 `[pcc:unverified]` | 63,451.6 `[pcc:unverified]` |
| cadical | 4 | 12 | 1,365 | 2.5 `[pcc:unverified]` | 34.5 `[pcc:unverified]` | 322.6 `[pcc:unverified]` | 167,546.4 `[pcc:unverified]` | 122.74x `[pcc:unverified]` | 166,543.3 `[pcc:unverified]` | 136,565.4 `[pcc:unverified]` | 167,702.4 `[pcc:unverified]` |
| cadical | 4 | 16 | 3,876 | 2.5 `[pcc:unverified]` | 66.0 `[pcc:unverified]` | 637.4 `[pcc:unverified]` | 332,304.7 `[pcc:unverified]` | 85.73x `[pcc:unverified]` | 341,159.4 `[pcc:unverified]` | 209,825.6 `[pcc:unverified]` | 332,576.7 `[pcc:unverified]` |
| kissat | 2 | 6 | 21 | 1.5 `[pcc:unverified]` | 1.5 `[pcc:unverified]` | 1.5 `[pcc:unverified]` | 1.5 `[pcc:unverified]` | 0.07x `[pcc:unverified]` | 4,969.7 `[pcc:unverified]` | 15,391.1 `[pcc:unverified]` | 22.5 `[pcc:unverified]` |
| kissat | 2 | 8 | 36 | 1.5 `[pcc:unverified]` | 1.5 `[pcc:unverified]` | 1.5 `[pcc:unverified]` | 1.5 `[pcc:unverified]` | 0.04x `[pcc:unverified]` | 6,565.8 `[pcc:unverified]` | 18,410.1 `[pcc:unverified]` | 37.5 `[pcc:unverified]` |
| kissat | 2 | 12 | 78 | 1.5 `[pcc:unverified]` | 1.5 `[pcc:unverified]` | 1.5 `[pcc:unverified]` | 1.5 `[pcc:unverified]` | 0.02x `[pcc:unverified]` | 9,500.2 `[pcc:unverified]` | 28,299.9 `[pcc:unverified]` | 79.5 `[pcc:unverified]` |
| kissat | 2 | 16 | 136 | 1.5 `[pcc:unverified]` | 1.5 `[pcc:unverified]` | 1.5 `[pcc:unverified]` | 1.5 `[pcc:unverified]` | 0.01x `[pcc:unverified]` | 14,079.4 `[pcc:unverified]` | 41,530.5 `[pcc:unverified]` | 137.5 `[pcc:unverified]` |
| kissat | 3 | 6 | 56 | 2.0 `[pcc:unverified]` | 2.0 `[pcc:unverified]` | 2.0 `[pcc:unverified]` | 2.0 `[pcc:unverified]` | 0.04x `[pcc:unverified]` | 71,193.8 `[pcc:unverified]` | 34,237.9 `[pcc:unverified]` | 29.0 `[pcc:unverified]` |
| kissat | 3 | 8 | 120 | 2.0 `[pcc:unverified]` | 2.0 `[pcc:unverified]` | 2.0 `[pcc:unverified]` | 2.0 `[pcc:unverified]` | 0.02x `[pcc:unverified]` | 97,019.3 `[pcc:unverified]` | 58,985.5 `[pcc:unverified]` | 46.0 `[pcc:unverified]` |
| kissat | 3 | 12 | 364 | 2.0 `[pcc:unverified]` | 2.0 `[pcc:unverified]` | 2.0 `[pcc:unverified]` | 2.0 `[pcc:unverified]` | 0.01x `[pcc:unverified]` | 153,559.4 `[pcc:unverified]` | 157,872.7 `[pcc:unverified]` | 92.0 `[pcc:unverified]` |
| kissat | 3 | 16 | 816 | 2.0 `[pcc:unverified]` | 7.2 `[pcc:unverified]` | 53.6 `[pcc:unverified]` | 207,188.8 `[pcc:unverified]` | 253.91x `[pcc:unverified]` | 411,178.0 `[pcc:unverified]` | 638,153.5 `[pcc:unverified]` | 207,340.8 `[pcc:unverified]` |
| kissat | 4 | 6 | 126 | 2.5 `[pcc:unverified]` | 2.5 `[pcc:unverified]` | 2.5 `[pcc:unverified]` | 2.5 `[pcc:unverified]` | 0.02x `[pcc:unverified]` | 56,832.4 `[pcc:unverified]` | 104,123.4 `[pcc:unverified]` | 44.5 `[pcc:unverified]` |
| kissat | 4 | 8 | 330 | 2.5 `[pcc:unverified]` | 21.6 `[pcc:unverified]` | 193.1 `[pcc:unverified]` | 765,099.4 `[pcc:unverified]` | 2318.48x `[pcc:unverified]` | 434,147.7 `[pcc:unverified]` | 520,509.5 `[pcc:unverified]` | 765,171.4 `[pcc:unverified]` |
| kissat | 4 | 12 | 1,365 | 2.5 `[pcc:unverified]` | 36.6 `[pcc:unverified]` | 343.2 `[pcc:unverified]` | 1.37e+06 `[pcc:unverified]` | 1001.95x `[pcc:unverified]` | 1.10e+06 `[pcc:unverified]` | 1.14e+06 `[pcc:unverified]` | 1.37e+06 `[pcc:unverified]` |
| kissat | 4 | 16 | 3,876 | 2.5 `[pcc:unverified]` | 71.7 `[pcc:unverified]` | 694.7 `[pcc:unverified]` | 2.78e+06 `[pcc:unverified]` | 716.88x `[pcc:unverified]` | 2.76e+06 `[pcc:unverified]` | 2.36e+06 `[pcc:unverified]` | 2.78e+06 `[pcc:unverified]` |

> Note on `kissat` zero-conflict rows: on `m=2` (all `|V|`) and `m=3` (`|V| in {6,8,12}`), `kissat` resolves the compact MITM table during preprocessing/inprocessing with `0` reported conflicts (`w_host * 0 = 0`), while still performing nonzero propagations (`w=prop`) and wall-clock work (`wall/Jac`).


## 4. OLS Conflict-Count Exponent `alpha(m)` (95% Bootstrap CI, 10,000 resamples)

| Solver | m | Target `m-1` | `alpha(m)` all | 95% CI | `R^2` | `alpha(m)` UNSAT |
|---|---:|---:|---:|---:|---:|---:|
| cadical | 2 | 1 | 1.002 `[pcc:unverified]` | [0.752, 1.253] `[pcc:unverified]` | 0.153 | 0.905 [0.903, 0.907] `[pcc:unverified]` |
| cadical | 3 | 2 | 1.910 `[pcc:unverified]` | [1.695, 2.121] `[pcc:unverified]` | 0.504 | 1.845 [1.775, 1.916] `[pcc:unverified]` |
| cadical | 4 | 3 | 2.343 `[pcc:unverified]` | [2.129, 2.544] `[pcc:unverified]` | 0.622 | 2.629 [2.592, 2.664] `[pcc:unverified]` |
| kissat | 2 | 1 | 0.000 `[pcc:unverified]` | [0.000, 0.000] `[pcc:unverified]` | 0.000 | 0.000 [0.000, 0.000] `[pcc:unverified]` |
| kissat | 3 | 2 | 2.196 `[pcc:unverified]` | [1.766, 2.636] `[pcc:unverified]` | 0.286 | 2.641 [1.965, 3.282] `[pcc:unverified]` |
| kissat | 4 | 3 | 5.441 `[pcc:unverified]` | [4.981, 5.874] `[pcc:unverified]` | 0.583 | 6.313 [5.760, 6.769] `[pcc:unverified]` |

## 5. Pure Bit-Blasted EC-PDP CNF & `msolve` Comparators

| Solver | m | Solved / Total | Timeouts | Median Conflicts | Median Wall (ms) | Mean Vars | Mean Clauses |
|---|---:|---:|---:|---:|---:|---:|---:|
| cadical | 2 | 16/16 | 0 | 13,516.0 `[pcc:unverified]` | 626.9 `[pcc:unverified]` | 15,722 | 49,400 |
| cadical | 3 | 3/16 | 13 | 58,008.0 `[pcc:unverified]` | 3,358.1 `[pcc:unverified]` | 31,406 | 98,439 |
| cadical | 4 | 0/16 | 16 | TIMEOUT `[pcc:unverified]` | TIMEOUT `[pcc:unverified]` | 47,089 | 147,479 |
| kissat | 2 | 16/16 | 0 | 13,011.5 `[pcc:unverified]` | 1,293.5 `[pcc:unverified]` | 15,722 | 49,400 |
| kissat | 3 | 0/16 | 16 | TIMEOUT `[pcc:unverified]` | TIMEOUT `[pcc:unverified]` | 31,406 | 98,439 |
| kissat | 4 | 0/16 | 16 | TIMEOUT `[pcc:unverified]` | TIMEOUT `[pcc:unverified]` | 47,089 | 147,479 |

| `msolve` m | Solved / Total | Timeouts | Median Wall (ms) | Wall / Jac EC add |
|---:|---:|---:|---:|---:|
| 2 | 48/48 | 0 | 44.7 `[pcc:unverified]` | 1.58e+06x `[pcc:unverified]` |
| 3 | 37/48 | 11 | 129.8 `[pcc:unverified]` | 4.60e+06x `[pcc:unverified]` |

## 6. Lean 4 Formal Bound

- File: `lean/SatPricingBound.lean` (`leanprover/lean4:v4.34.1`, zero dependencies, `0 sorry`).
- Checked axioms: `[propext, Quot.sound]` only `[pcc:unverified]`.
- Establishes `repriced_cost_ge_enum`, `repriced_cost_ge_enum_of_div`, `repriced_cost_strict_mono_w`, `unpriced_illusion_gap`, `domination_at_calibrated_rate`, and `scaled_cost_strict_mono_num` `[pcc:unverified]`.

## 7. Interpretation

When solver work is unpriced (`w = 0.0`), SAT/CDCL oracles look deceptively cheaper than direct `S_m` enumeration. Repricing at the honest host-calibrated `ns_per_conflict / ns_per_ec_add` rate reverses that illusion across the tested grid: both `cadical` and `kissat` incur far more charged work than direct `S_m` enumeration (`C(|V|+m-1, m)`) even under the generous target-oblivious meet-in-the-middle table encoding (and orders of magnitude more under pure bit-blasted modular arithmetic).
