# L1E: Decoder Ladder at Operational Arity Including Structured 3-SUM / NTT Cyclic Convolution (`L1E-20261220`)

## Executive summary

We evaluated four exact factor-base decoders at operational arities `m = 3` (`B = round(r^(1/3))`) and `m = 4` (`B = round(r^(1/4))`) on five ordinary non-special prime-order curves `y^2 = x^3 + 3x + b` over `F_p` (`p in {1031, 4099, 16411, 65537, 131071}`), plus a matched 32-branch Teske-Brent Pollard rho reference in the same zero-dependency Rust crate (`#![forbid(unsafe_code)]`) `[pcc:unverified]`. Across all `10` cells (`100` target evaluations), **all three pre-registered predictions hold (`P1 = true`, `P2 = true`, `P3 = true`), the falsifier did not fire, and no decoder approaches the sub-rho benchmark `T_bench = r^((m - 2)/(2 m)) / m!`** `[pcc:unverified]`.

- **P1 confirmed (`T_D >= 10 * T_bench` for `p >= 16411`):** At `p = 131071` (`r = 131321`), the fastest coordinate-accessible decoder (`pair_mitm`) still costs **`85.8x`** `T_bench` at `m = 3` (`102.0` vs `1.188` group ops) and **`479.1x`** `T_bench` at `m = 4` (`380.0` vs `0.793` group ops) `[pcc:unverified]`. Direct enumeration (`direct_enum`) costs `2,231.9x` (`m = 3`) and `9,126.5x` (`m = 4`); algebraic split-graph `m = 3` Semaev `S_3` Horner (`split_horner`) costs `20,762.6x` in field ops (`46.2x` in group ops alone); and the oracle-ceiling NTT cyclic-convolution decoder (`ntt_conv`, which assumes oracle discrete logs `log_G(V)` and `log_G(T)`) costs `159,090.2x` (`m = 3`) and `514,739.4x` (`m = 4`) even after amortizing the `O(r log r)` NTT over `B` targets `[pcc:unverified]`.
- **P2 confirmed (`c >= (m - 1) / 2`; falsifier did not fire):** Fitted OLS log-log per-attempt cost exponents `c` in `B` are `1.954` (`direct_enum`), `1.000` (`pair_mitm`, exact `2 B`), `2.997` (`split_horner`), and `2.830` (`ntt_conv`, oracle-ceiling) at `m = 3` (threshold `1.000`), and `2.895` (`direct_enum`), `1.912` (`pair_mitm`), and `4.318` (`ntt_conv`) at `m = 4` (threshold `1.500`) `[pcc:unverified]`. No 3-consecutive-prime window drops below `(m - 1) / 2` `[pcc:unverified]`.
- **P3 confirmed (all controls exact):** `0` bijection mismatches across all four decoders on `100/100` target evaluations, `0` NTT cyclic-convolution mismatches across all `437,810` residue checks (`conv2[s] == #{(u, v) in V^2 : (u + v) mod r == s}`), `50/50` matched Teske-Brent Pollard rho solves checked (`k * G == Q`), and max A/A relative gap `0.0018` (`<= 0.10`) `[pcc:unverified]`.
- **Otto harness & Lean 4:** `otto_lab` recorded the question, preregistered hypothesis, 50 runs, `supported` decision, and passed `otto audit` (53 entries, chain intact) `[pcc:unverified]`. `lean/FftDecoder.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only) establishes the exact cyclic-convolution counting identity over `Z/NZ` `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing the benchmark record. This closes Experiment L1E: none of the tested decoders (including oracle-ceiling NTT cyclic convolution over `Z/rZ`) breaches the `(m - 1) / 2` exponent floor or approaches the sub-rho benchmark `[pcc:unverified]`.

![L1E decoder ladder ratio to T_bench across operational arities m = 3 and m = 4](REPORT.svg)

## Fitted per-attempt exponents `c` in `B`

| Arity `m` | Decoder | Access model | Cost unit | Threshold `(m-1)/2` | Fitted `c` (all 5 primes) | 3-prime windows (`c`) | Falsifier |
|---:|---|---|---|---:|---:|---|---|
| `3` | `direct_enum` | Coordinate | `group_ops` | `1.000` | `1.954` | `1.940 / 1.961 / 1.972` | No |
| `3` | `pair_mitm` | Coordinate | `group_ops` | `1.000` | `1.000` | `1.000 / 1.000 / 1.000` | No |
| `3` | `split_horner` | Coordinate | `field_ops` | `1.000` | `2.997` | `2.981 / 3.009 / 3.013` | No |
| `3` | `ntt_conv` | Oracle-ceiling (`log_G`) | `field_ops` | `1.000` | `2.830` | `3.006 / 3.135 / 2.352` | No |
| `4` | `direct_enum` | Coordinate | `group_ops` | `1.500` | `2.895` | `2.863 / 2.903 / 2.925` | No |
| `4` | `pair_mitm` | Coordinate | `group_ops` | `1.500` | `1.912` | `1.889 / 1.918 / 1.934` | No |
| `4` | `ntt_conv` | Oracle-ceiling (`log_G`) | `field_ops` | `1.500` | `4.318` | `5.318 / 4.404 / 3.092` | No |

All exponents are OLS log-log slopes over amortized per-attempt costs (`setup / B + online`) from `results-summary.json` (total runtime `0.841 s`) `[pcc:unverified]`.

## Amortized per-attempt costs and ratios to `T_bench`

### Arity `m = 3` (`B = round(r^(1/3))`, `T_bench = r^(1/6) / 6`)

| `p` | `b` | `r` | `B` | `T_bench` | `direct_enum` (`x T_bench`) | `pair_mitm` (`x T_bench`) | `split_horner` field (`x T_bench_f`) | `ntt_conv` field (`x T_bench_f`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1031` | `23` | `971` | `10` | `0.524` | `110.0` (`209.7x`) | `20.0` (`38.1x`) | `1,986.2` (`366.1x`) | `23,541.2` (`4,339.6x`) |
| `4099` | `11` | `4027` | `16` | `0.665` | `272.0` (`409.2x`) | `32.0` (`48.1x`) | `7,963.1` (`1,137.9x`) | `69,111.2` (`9,875.5x`) |
| `16411` | `46` | `16603` | `26` | `0.842` | `702.0` (`833.9x`) | `52.0` (`61.8x`) | `34,263.1` (`3,831.6x`) | `414,658.0` (`46,370.7x`) |
| `65537` | `73` | `65983` | `40` | `1.059` | `1,640.0` (`1,547.9x`) | `80.0` (`75.5x`) | `125,481.0` (`11,183.4x`) | `1,209,161.5` (`107,765.1x`) |
| `131071` | `2` | `131321` | `51` | `1.188` | `2,652.0` (`2,231.9x`) | `102.0` (`85.8x`) | `260,951.0` (`20,762.6x`) | `1,999,500.2` (`159,090.2x`) |

### Arity `m = 4` (`B = round(r^(1/4))`, `T_bench = r^(1/4) / 24`) and matched Pollard rho

| `p` | `r` | `B` (`m=4`) | `T_bench` | `direct_enum` (`x T_bench`) | `pair_mitm` (`x T_bench`) | `ntt_conv` field (`x T_bench_f`) | Matched rho grp ops (`F_p/grp`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1031` | `971` | `6` | `0.233` | `258.0` (`1,109.2x`) | `42.0` (`180.6x`) | `31,726.0` (`13,187.5x`) | `934.2` (`10.34`) |
| `4099` | `4027` | `8` | `0.332` | `584.0` (`1,759.5x`) | `72.0` (`216.9x`) | `111,598.5` (`31,938.5x`) | `1,212.4` (`10.53`) |
| `16411` | `16603` | `11` | `0.473` | `1,463.0` (`3,093.2x`) | `132.0` (`279.1x`) | `789,450.5` (`157,128.9x`) | `1,486.2` (`10.62`) |
| `65537` | `65983` | `16` | `0.668` | `4,368.0` (`6,540.9x`) | `272.0` (`407.3x`) | `2,433,079.8` (`344,025.7x`) | `2,018.1` (`10.59`) |
| `131071` | `131321` | `19` | `0.793` | `7,239.0` (`9,126.5x`) | `380.0` (`479.1x`) | `4,318,503.6` (`514,739.4x`) | `2,304.3` (`10.58`) |

All numbers are exact counted operations from `results-summary.json` (`T_bench_f = T_bench * (F_p / grp)` from the matched rho walk) `[pcc:unverified]`.

## Lean 4 formalization (`lean/FftDecoder.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lean FftDecoder.lean` and `lake build` exit `0`, `0 sorry`, `#print axioms` reports only `propext, Classical.choice, Quot.sound`) `[pcc:unverified]`:

- `mod_add_eq_iff`: exact modular difference equivalence `(u + v) % N = s <-> v = (s + N - u) % N` for `u, v, s < N`.
- `cyclicConv_ind_eq_pairCount`: exact cyclic convolution counting identity `cyclicConv N (ind V) (ind V) s = pairCount N V s` for arbitrary residue lists `V` in `[0, N)`.
- `cyclicConv_bool_ind_eq_pairCount`: 0/1 indicator specialization `ind V = boolInd V` for duplicate-free factor bases `V.Nodup`.

## Controls and claim limits

- **Unit tests & lint:** `cargo test --release` passes `3/3` tests (`ntt_prime_and_root_valid`, `exact_bijection_and_ntt_identity_m3_and_m4`, `pollard_rho_recovers_exact_dlog`); `cargo clippy --all-targets -- -D warnings` passes with `0` warnings `[pcc:unverified]`.
- **Oracle-ceiling disclosure:** `ntt_conv` requires `log_G(V)` and `log_G(T)` to index into `Z/rZ`, which is itself ECDLP; it serves strictly as an upper-bound control demonstrating that even with a discrete-log oracle, cyclic NTT convolution over `Z/rZ` amortized over `B` targets scales as `O(r log r / B) = O(B^(m - 1) log B)` and remains orders of magnitude above `T_bench` `[pcc:unverified]`.
- **Claim ceiling:** Toy prime-order curves (`p <= 131071`) only; no cryptographic-size claim and no `PCC-*` identifier is minted `[pcc:unverified]`.
