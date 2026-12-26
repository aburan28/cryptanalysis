# Protocol: Decoder Ladder at Operational Arity Including Structured 3-SUM / NTT Cyclic Convolution (`L1E-20261220`)

- **Study ID:** `L1E-20261220`
- **Branch:** `research/prime-l1e-decoder-ladder-20261220`
- **Origin:** `EXPERIMENTS/L1E.md` (L1 decoder ladder at operational arity, including arm (e) structured 3-SUM / FFT cyclic-convolution decoder over `Z/rZ`).
- **Standing:** Public synthetic toy prime-order curves only (`p <= 131071`). Every empirical count, ratio, and fitted exponent carries `[pcc:unverified]`. No `PCC-*` identifier is minted.

## 1. Research question

On ordinary non-special prime-order elliptic curves `E: y^2 = x^3 + 3x + b` over `F_p` at `p in {1031, 4099, 16411, 65537, 131071}` (`r = #E(F_p)` prime, smallest `b >= 1` with `r` prime, `r != p`, `j(E) != 0, 1728`), does **any** exact `m = 3` or `m = 4` factor-base decoder beat the sub-rho per-attempt benchmark

`T_bench(r, m) = r^((m - 2) / (2 m)) / m!`

or achieve a charged per-attempt cost exponent `c < (m - 1) / 2` in the factor-base size `B`?

## 2. Operational instances (frozen before any measurement)

- **Primes:** `p in {1031, 4099, 16411, 65537, 131071}`.
- **Curve rule:** For each `p`, scan `b = 1, 2, ...` for the smallest `b` such that `E: y^2 = x^3 + 3x + b` is nonsingular (`4*3^3 + 27*b^2 != 0 mod p`), `j(E) not in {0, 1728}`, `r = #E(F_p)` is prime, and `r != p`. Select the deterministic generator `G` as the first affine point `(x, y)` with smallest `x >= 0` and `0 < y <= (p - 1) / 2`.
- **Operational arities and factor-base sizes:**
  - `m = 3`: `B = round(r^(1/3))`.
  - `m = 4`: `B = round(r^(1/4))`.
- **Factor base `V`:** Deterministic seeded selection of `B` distinct affine points `V = {V_0, ..., V_{B-1}}` with distinct `x`-coordinates and `0 < y <= (p - 1) / 2` (negation-free).
- **Targets:** `10` seeded targets per `(p, m)` cell (two disjoint sets of `5` targets each for A/A stability control), including planted decomposable targets (`V_{i_1} + ... + V_{i_m}`) and random curve targets. Every decoder is evaluated on the **identical** `(E, G, V, T)` tuples.
- **Exact decomposition task:** Given `(V, T)`, compute the exact count of ordered `m`-tuples `(i_1, ..., i_m) in {0, ..., B - 1}^m` satisfying `V_{i_1} + ... + V_{i_m} = T` (and output a checked witness tuple whenever the count is nonzero) `[pcc:unverified]`.

## 3. Decoders (arms) and exact cost accounting

All decoders run in the same standalone zero-dependency Rust binary (`#![forbid(unsafe_code)]`) with exact operation counters (`group_ops`, `fp_muls`, `fp_invs`, `fp_adds`, `ntt_field_ops`, `table_lookups`). One-time setup costs are amortized over `B` targets (the minimum number of relations required by index calculus) and both online-only and amortized totals are recorded:

1. **Arm (a) `direct_enum` (coordinate-accessible baseline):**
   - For `m = 3`: compute `R_i = T - V_i` (`B` ops), then `R_i - V_j` (`B^2` ops) and look up in `V_map`. Total `B + B^2 = O(B^2)` group ops per target (`c = 2.0`).
   - For `m = 4`: compute `R_i`, `R_{i,j}`, `R_{i,j} - V_k` and look up in `V_map`. Total `B + B^2 + B^3 = O(B^3)` group ops per target (`c = 3.0`).
2. **Arm (b) `pair_mitm` (coordinate-accessible MITM):**
   - One-time setup: build `PairMap` of all `B^2` ordered sums `V_i + V_j` (`B^2` group ops, amortized `B` ops/target over `B` targets).
   - Online `m = 3`: for `k in 0..B`, compute `T - V_k` (`B` group ops) and look up in `PairMap`. Amortized total `2 B = O(B)` group ops/target (`c = 1.0 = (m - 1) / 2`).
   - Online `m = 4`: for all `B^2` precomputed pair sums `S_{k,l}`, compute `T - S_{k,l}` (`B^2` group ops) and look up in `PairMap`. Amortized total `B^2 + B = O(B^2)` group ops/target (`c = 2.0 > 1.5 = (m - 1) / 2`).
3. **Arm (c) `ntt_conv` (structured-3SUM / NTT cyclic-convolution over `Z/rZ`, oracle-ceiling control):**
   - **Oracle-ceiling disclosure:** Indexing `V` and `T` by `log_G(V) subset Z/rZ` and `log_G(T) in Z/rZ` requires solving DLP first; this arm is an upper-bound / oracle-ceiling control, not a coordinate-accessible ECDLP decoder.
   - Exact radix-2 NTT over the 62-bit NTT-friendly prime `Q = 29 * 2^57 + 1 = 4179340454199820289` (`Q > 2 * r * B^4` across all cells) with transform size `N_ntt = next_power_of_two(2 * r)`.
   - Computes exact cyclic convolution `conv2 = conv(1_V, 1_V)` over `Z/rZ`, then `conv3 = conv(conv2, 1_V)` for `m = 3` and `conv4 = conv(conv2, conv2)` for `m = 4`, followed by `O(1)` lookup at `log_G(T)`.
   - Full `O(r log r)` NTT field operations (`F_Q` muls and adds) are charged and amortized over `B` targets: `O((r log r) / B) = O(B^(m - 1) log B)`.
4. **Arm (d) `split_horner` (coordinate-accessible algebraic split-graph `m = 3` Horner):**
   - Precomputes Semaev `S_3(x_i, x_j, X) = c_2 X^2 + c_1 X + c_0` coefficients for all `B(B - 1)/2` unordered pairs `i < j` and `x(2 V_i)` for `i = j` (amortized over `B` targets).
   - For each target `T`, computes `R_k = T - V_k` (`B` group ops) and evaluates `S_3(x_i, x_j, x(R_k))` via Horner's rule, verifying affine signs on roots `S_3 = 0`. Scales as `O(B^3)` field ops per target (`c ~ 3.0`).
5. **Reference `pollard_rho` (matched plain Teske-Brent Pollard rho):**
   - 32-branch Teske `r`-adding walk with Brent cycle detection in the same crate and `OpCounter` on the identical curves and 10 seeded targets per prime, verifying `k * G == Q` on every solve.

## 4. Controls

- **Exact bijection control:** Every decoder `(a), (b), (c), (d)` must return the exact same decomposition count on `100%` of targets (`0` mismatches).
- **Exact NTT cyclic-convolution identity control:** For every `(p, m)` cell, `conv2[s]` must equal the brute-force ordered pair count `#{(u, v) in V^2 : (u + v) mod r == s}` for all `s in 0..r` (`0` mismatches).
- **A/A control:** Target sets `0` and `1` (5 disjoint seeded targets each) must yield consistent per-attempt cost ratios (within `10%` relative difference).
- **Rho witness control:** Every Pollard rho solve must satisfy `k * G == Q` (`0` failures).

## 5. Decision rule and Lean 4 obligation

- **Closure of L1:** Every coordinate-accessible decoder satisfies `T_D >= 10 * T_bench` for `p >= 16411` at both `m = 3` and `m = 4`, every decoder has fitted per-attempt exponent `c >= (m - 1) / 2`, all controls pass, and `lean/FftDecoder.lean` compiles with `0 sorry` and standard axioms only.
- **Open breakthrough lead (falsifier fired):** Any coordinate-accessible decoder achieves fitted `c < (m - 1) / 2` across 3 consecutive primes with all controls passing; stop and flag as `OPEN BREAKTHROUGH LEAD`.
- **Lean 4 obligation (`lean/FftDecoder.lean`, `leanprover/lean4:v4.34.1`, zero external dependencies):** Formalize the exact cyclic convolution counting identity `conv (ind V) (ind V) s = count pairs (u, v) in V x V with (u + v) mod N = s` `[pcc:unverified]`.
