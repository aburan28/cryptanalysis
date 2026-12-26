# Quenched All-Target Decomposition Census, Coordinate Tilt Budget, and the Sidon `B_m` Yield Ceiling (`L1-M1-QUENCHED-SIDON-20261221`)

## Executive summary

We executed an exact all-target decomposition multiplicity census `N_m(Q) = #{ unordered m-subsets of V summing to Q }` across every point `Q in E(F_p)` on six ordinary prime-order elliptic curves `y^2 = x^3 + 3x + b` (`p in {4099, 16411, 65537}`, `2` curves per prime, `r = #E(F_p)` prime), two Semaev arities (`m = 2` at `B = floor(sqrt(r))` and `m = 3` at `B = floor(r^(1/3))`), and four factor-base families (`x_interval`, `kummer_dickson`, `sidon_bm` Bose-Chowla/greedy log-space oracle ceiling, and `random_negclosed`), totaling `48` exact census cells (`2.305 s` single-thread wall time) `[pcc:unverified]`.

**All three preregistered predictions (`P1`, `P2`, `P3`) hold, no falsifier fired (`falsifier_fired = false`), both Otto hypotheses (`H1`, `H2`) are corroborated across `66/66` runs and replays (`otto audit` clean), and `lean/SidonCeiling.lean` compiles with `0 sorry` and standard Lean 4 axioms only** `[pcc:unverified]`:

- **M1 — Sidon `B_m` yield ceiling and Poisson adherence (`P1` and `P3` confirmed):** Across `48/48` cells, `|S_m| <= min(r, C(|V|, m))`, `(sum_Q N_m(Q))^2 <= |S_m| * sum_Q N_m(Q)^2`, and `Y(V) / Y_Poisson(lambda) <= lambda / (1 - exp(-lambda)) <= e / (e - 1) = 1.581977` hold identically `[pcc:unverified]`. Across all `24/24` coordinate-constructible cells (`x_interval` and `kummer_dickson`), the empirical decomposable fraction `Y(V)` sits within `+-2.73%` (`max_coord_poisson_rel_dev = 0.027292`, inside both `+-3%` and `P1`'s `+-4%` band) of `Y_Poisson(lambda) = 1 - exp(-lambda)` `[pcc:unverified]`. Only the discrete-log-oracle planted Bose-Chowla/greedy Sidon `B_m` set (`sidon_bm`) avoids collisions (`0` non-trivial collisions and `max_Q N_m(Q) = 1` across `12/12` cells for both `m = 2` and `m = 3`), saturating `Y(V) / Y_Poisson(lambda) = lambda / (1 - exp(-lambda))` (`1.1255..1.1307` at `m = 2`, `1.0224..1.0576` at `m = 3`) `[pcc:unverified]`.
- **L1 — Quenched cumulants and null degree-`d` coordinate tilt gain `G_hat` (`P2` confirmed):** Across all `24` `m = 3` cells, `TV(N_3, Poisson(lambda)) <= 0.033028 <= 0.04`, and on coordinate bases (`x_interval`, `kummer_dickson`) `TV(N_3, Poisson(lambda))` drops from `<= 0.003885` at `p = 4099` to `0.000045..0.000884` at `p = 65537` `[pcc:unverified]`. Coordinate Fano dispersion ratios `kappa_2 / lambda` lie in `[0.934285, 1.023210]` across all `24` coordinate cells (converging to `0.9999..1.0036` at `p = 65537, m = 3` with `kappa_1 ~ kappa_2 ~ kappa_3 ~ kappa_4 ~ lambda`), whereas `random_negclosed` incurs heavy cumulant spikes (`kappa_4` up to `4024.86` at `m = 2` from `B/2` pairs summing to `O`) and an `m = 3` yield deficit (`Y / Y_Poisson = 0.7183..0.9511`) caused by trivial `{Q, R, -R}` antipodal cancellations `[pcc:unverified]`. Held-out degree-`d` (`d in {1, 2, 3}`) polynomial/Legendre coordinate filters `w(x(Q))` trained and tested on strictly abscissa-disjoint curve halves achieve `max_g_hat = 1.009894 < 1.10` (`G_hat ~ 1.000` across all `48` cells), whereas the calibrated positive control `planted_x_oracle` (`1_{x(Q) < p/4}`) reaches `G_hat(3) in [3.196318, 3.259364]` `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing the benchmark record. This closes the coordinate Sidon collision-avoidance (`M1`) and low-degree coordinate decomposability tilt (`L1`) mechanisms on the tested ordinary prime-order family `[pcc:unverified]`.

![Sidon yield ceiling and quenched coordinate tilt summary](REPORT.svg)

## Exact census summary across primes, arities, and factor-base families

Values below report exact two-curve means per `(p, m, base)` cell from `results-summary.json` (`16/16` cells at `p = 4099` elementwise verified against naive `O(C(|V|, m))` subset enumeration with `0` target discrepancies) `[pcc:unverified]`.

| `p` (orders `r_0, r_1`) | `m` | Base | `|V|` | `lambda` | `Y(V) / Y_Poi` | Ceiling `lambda / Y_Poi` | `kappa_2 / lambda` | `kappa_4 / lambda` | `TV(N_m, Poi)` | Max `G_hat` (`d=1..3`) |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 4099 (`4027, 4091`) | 2 | `x_interval` | 63 | `0.4812` | `1.0143` | `1.2598` | `0.9648` | `0.8315` | `0.0084` | `1.0023` |
| 4099 (`4027, 4091`) | 2 | `kummer_dickson` | 63 | `0.4812` | `1.0192` | `1.2598` | `0.9587` | `0.9396` | `0.0122` | `1.0019` |
| 4099 (`4027, 4091`) | 2 | `sidon_bm` | 45 | `0.2439` | `1.1269` | `1.1269` | `0.7561` | `-0.0805` | `0.0528` | `1.0024` |
| 4099 (`4027, 4091`) | 2 | `random_negclosed` | 62 | `0.4659` | `1.0075` | `1.2510` | `1.4162` | `458.51` | `0.0093` | `1.0001` |
| 4099 (`4027, 4091`) | 3 | `x_interval` | 15 | `0.1121` | `1.0118` | `1.0571` | `0.9736` | `0.7950` | `0.0023` | `1.0092` |
| 4099 (`4027, 4091`) | 3 | `kummer_dickson` | 15 | `0.1121` | `1.0095` | `1.0571` | `0.9780` | `0.8175` | `0.0022` | `1.0085` |
| 4099 (`4027, 4091`) | 3 | `sidon_bm` | 15 | `0.1121` | `1.0571` | `1.0571` | `0.8879` | `0.3577` | `0.0119` | `1.0019` |
| 4099 (`4027, 4091`) | 3 | `random_negclosed` | 14 | `0.0897` | `0.7784` | `1.0455` | `2.3004` | `58.28` | `0.0251` | `0.9783` |
| 16411 (`16603, 16231`) | 2 | `x_interval` | 127.5 | `0.4912` | `1.0016` | `1.2657` | `0.9958` | `0.9666` | `0.0026` | `1.0001` |
| 16411 (`16603, 16231`) | 2 | `kummer_dickson` | 127.5 | `0.4912` | `1.0070` | `1.2657` | `0.9835` | `0.8820` | `0.0047` | `1.0004` |
| 16411 (`16603, 16231`) | 2 | `sidon_bm` | 90 | `0.2440` | `1.1270` | `1.1270` | `0.7560` | `-0.0806` | `0.0528` | `1.0001` |
| 16411 (`16603, 16231`) | 2 | `random_negclosed` | 127 | `0.4874` | `1.0061` | `1.2634` | `1.4622` | `1969.9` | `0.0079` | `1.0005` |
| 16411 (`16603, 16231`) | 3 | `x_interval` | 25 | `0.1401` | `0.9953` | `1.0717` | `1.0090` | `1.0386` | `0.0015` | `1.0004` |
| 16411 (`16603, 16231`) | 3 | `kummer_dickson` | 25 | `0.1401` | `1.0228` | `1.0717` | `0.9542` | `0.7291` | `0.0058` | `1.0002` |
| 16411 (`16603, 16231`) | 3 | `sidon_bm` | 20 | `0.0694` | `1.0351` | `1.0351` | `0.9306` | `0.5697` | `0.0047` | `0.9991` |
| 16411 (`16603, 16231`) | 3 | `random_negclosed` | 24 | `0.1233` | `0.8922` | `1.0629` | `2.2670` | `165.08` | `0.0140` | `1.0015` |
| 65537 (`65983, 65657`) | 2 | `x_interval` | 256 | `0.4959` | `1.0048` | `1.2684` | `0.9884` | `0.9296` | `0.0032` | `1.0001` |
| 65537 (`65983, 65657`) | 2 | `kummer_dickson` | 256 | `0.4959` | `1.0040` | `1.2684` | `0.9928` | `0.9932` | `0.0030` | `1.0002` |
| 65537 (`65983, 65657`) | 2 | `sidon_bm` | 182 | `0.2502` | `1.1303` | `1.1303` | `0.7498` | `-0.0943` | `0.0554` | `1.0001` |
| 65537 (`65983, 65657`) | 2 | `random_negclosed` | 256 | `0.4959` | `1.0034` | `1.2684` | `1.4795` | `8096.6` | `0.0035` | `1.0001` |
| 65537 (`65983, 65657`) | 3 | `x_interval` | 40 | `0.1501` | `0.9988` | `1.0769` | `1.0017` | `0.9993` | `0.0005` | `1.0000` |
| 65537 (`65983, 65657`) | 3 | `kummer_dickson` | 40 | `0.1501` | `0.9998` | `1.0769` | `1.0007` | `1.0080` | `0.0001` | `1.0005` |
| 65537 (`65983, 65657`) | 3 | `sidon_bm` | 27.5 | `0.0471` | `1.0237` | `1.0237` | `0.9529` | `0.6967` | `0.0022` | `1.0001` |
| 65537 (`65983, 65657`) | 3 | `random_negclosed` | 40 | `0.1501` | `0.9478` | `1.0769` | `2.3309` | `509.73` | `0.0079` | `1.0006` |

## Otto harness (`otto_lab/`) and core Lean 4 (`lean/SidonCeiling.lean`)

- **Otto auto-research audit (`otto_lab/ledger.jsonl`):** `73` hash-chained entries, `otto audit` verified (`chain intact, every decision re-derived`) `[pcc:unverified]`:
  - `H1` (`b0364be03774`, `[corroborated]`, `30/30` runs + `30/30` independent replays with `0` mismatches): `x_interval_m2`, `kummer_dickson_m2`, and `random_negclosed_m2` reduce `abs_poisson_yield_gap_ppm` by `94.37%`, `92.15%`, and `94.49%` relative to `sidon_bm_m2` (`A/A` control `0 ppm` drift) `[pcc:unverified]`.
  - `H2` (`5a36763d4fcc`, `[corroborated]`, `36/36` runs + `36/36` independent replays with `0` mismatches): held-out degree-`1..3` polynomial/Legendre coordinate `tilt_excess_ppm` on `x_interval` and `kummer_dickson` (`m = 2, 3`) is `99.86%..99.96%` lower than on the calibrated `planted_x_oracle` baseline (`A/A` control `0 ppm` drift) `[pcc:unverified]`.
- **Core Lean 4 formalization (`lean/SidonCeiling.lean`):** Zero external dependencies (`leanprover/lean4:v4.34.1`, `lake build` and `lean SidonCeiling.lean` exit `0`, `0 sorry`, standard axioms `propext, Classical.choice, Quot.sound` only):
  - `intSupportCount_le_intSumCounts` and `supportCount_le_sumCounts`: `sum_q (if N_q > 0 then 1 else 0) <= sum_q N_q` for all non-negative integer counts `N_q`.
  - `intSupportCount_eq_intSumCounts_iff_sidon` and `supportCount_eq_sumCounts_iff_sidon`: equality holds if and only if `forall q, N_q <= 1` (the exact `B_m` Sidon zero-collision characterization).
  - `intSumCounts_sq_le_intSupportCount_mul_intSumSqCounts` and `sumCounts_sq_le_supportCount_mul_sumSqCounts`: `(sum_q N_q)^2 <= (count_{N_q > 0}) * (sum_q N_q^2)` via the ring identity `cauchy_schwarz_step_identity`.

## Controls and claim limits

- **Verification & limits:** `cargo test --release` (`4/4` unit tests) and `cargo clippy --all-targets -- -D warnings` (`0` warnings) pass cleanly `[pcc:unverified]`. Measurements cover synthetic ordinary prime-order curves `y^2 = x^3 + 3x + b` at `p in {4099, 16411, 65537}`, arities `m in {2, 3}`, and degree-`1..3` polynomial/Legendre coordinate predictors; no coordinate-input ECDLP solver is constructed and no `PCC-*` identifier is minted.
