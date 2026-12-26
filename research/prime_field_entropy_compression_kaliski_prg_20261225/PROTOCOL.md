# Protocol: Prime-Field `E(F_p)` Universal Compression, `F_2` Linear Complexity, & Dual-EC / Kaliski PRG Audit (`PRIME-ENTROPY-COMPRESSION-KALISKI-PRG-20261225`)

- **Study ID:** `PRIME-ENTROPY-COMPRESSION-KALISKI-PRG-20261225`
- **Expspec ID:** `EXP-PECK-001`
- **Wave:** Wave 67C
- **Branch:** `research/prime-entropy-compression-kaliski-prg-20261225`
- **Seed Manifest:** `research/prime_field_entropy_compression_kaliski_prg_20261225/SEEDS.json` (immutable post-Commit 1)
- **Implementation:** Zero-dependency Rust (`native/`, `#![forbid(unsafe_code)]`) and zero-dependency core Lean 4 (`lean/EntropyCompressionKaliskiPrg.lean`, `leanprover/lean4:v4.34.1`)

---

## 1. Core Scientific Question

Could universal data compression (`LZ77`, Burrows–Wheeler Transform `BWT` + Move-to-Front `MTF` + Run-Length Encoding `RLE`), `Order-k` Markov/PPM conditional entropy-rate estimation, online `LZ78` dictionary prediction, or exact `F_2` Berlekamp–Massey linear-complexity analysis detect hidden redundancy, finite-state periodicity, or next-bit predictability in coordinate streams `x([k]G)` of a prime-order prime-field elliptic curve `E(F_p)` — and thereby beat `Omega(sqrt(N))` ECDLP or distinguish cold `E(F_p)` bitstreams from uniform randomness?

Conversely, does cold prime-order `E(F_p)` saturate theoretical full-entropy incompressibility (`L(s) / (n/2) = 1.000`, `max |Z| < 2.5`, `50.0%` out-of-sample next-bit accuracy) while the exact same instrument suite immediately breaks backdoored Dual-EC (`Q = [e]P` with trapdoor `d = e^{-1} mod N`), linear congruential generators (`LCG`), small-order elliptic subgroups, `F_2`-LFSRs, and biased-top-bit coordinate streams at `>> 20 sigma`?

---

## 2. Curve Ensemble & Deterministic Parameters

From `SEEDS.json` (`prng: splitmix64-v1`, `master_seed: 202612256703`):

- **Bit-length schedule:** `b in {14, 16, 18, 20, 22, 24}` (`6` bit-lengths).
- **Curves per bit-length:** `4` distinct prime-order prime-field curves `E(F_p): y^2 = x^3 + a x + b mod p` (`24` curves total), comprising `1` `j = 0` (`a = 0`), `1` `j = 1728` (`b = 0`, where prime-order `N` is infeasible since `2 | #E`, we use `a = 1, b = 1` or small-discriminant generic? Wait: note that for `y^2 = x^3 + a x`, `(0, 0)` is a `2`-torsion point so `#E(F_p)` is always even! Therefore ALL `24` prime-order curves have `b != 0`: specifically `1` `j = 0` (`a = 0, b != 0`) and `3` generic curves per bit-length — all strictly verified prime-order `N = #E(F_p)`, `N != p` non-anomalous, `ord_N(2) > 4096` so doubling traversal `x([2^k]G)` visits `2,048` distinct points without trivial wraparound, and `[N]G = O`, `G != O`).
- **Stream length (Panels 1 & 2):** `n = 2,048` bits (`256` bytes) per bitstream. Notice `2,048 < N / 2` for every `14..24b` curve (`N >= 8,192`, `N / 2 >= 4,096`), preventing trivial `x([-k]G) = x([k]G)` wrap-around palindromes.
- **Null calibration:** `1,000` independent `SplitMix64` uniform `2,048`-bit streams establish exact empirical null means `mu_0` and standard deviations `sigma_0` for every compressor, entropy, Berlekamp–Massey, and randomness statistic; in addition, every cold `E(F_p)` cell is paired directly against a matched uniform `F_p` stream over the same prime `p`.

---

## 3. Experimental Panels

### Panel 1 — Positive Controls (Live Backdoored Dual-EC Trapdoor & Structured-Stream Detectors)

#### 1A. Live Backdoored Dual-EC `E(F_p)` State Recovery (`24` curves, `240` instances)
- Across all `24` prime-order curves (`10` instances per curve = `240` total instances):
  - Sample invertible trapdoor `e in [2, N - 2]`, compute `d = e^{-1} mod N`, set `Q = [e]P`, and verify `[d]Q == P`.
  - Initialize internal state `s_0 in [2, N - 2]` and evolve the Dual-EC DRBG:
    - Output block `r_i = x([s_i]Q)`
    - Next internal state `s_{i+1} = x([s_i]P)` (resampling `s_0` only if any state hits `0 mod N`).
  - Test three output-truncation regimes on every instance (`240` instances each, `720` total recoveries):
    1. `trunc = 0` (full `x`-coordinate observed): lift `r_0` to `R_0 in E(F_p)` via Tonelli–Shanks square root (`x([d](-R_0)) = x([d]R_0)`, so only `1` `x`-state candidate exists!), compute `s_1 = x([d]R_0)`, verify `r_1 = x([s_1]Q)`, and predict the next `4` output blocks `r_1, r_2, r_3, r_4`.
    2. `trunc = 2` (`2` MSB bits truncated, `<= 4` candidate lifts): enumerate all `<= 4` candidate `x` values consistent with the observed low bits, lift on-curve candidates to `R_cand`, compute `s_1 = x([d]R_cand)`, filter against truncated `r_1` (and `r_2` if needed), and predict the next `4` full output blocks `r_1..r_4`.
    3. `trunc = 4` (`4` MSB bits truncated, `<= 16` candidate lifts): enumerate all `<= 16` candidate `x` values, apply trapdoor `d`, disambiguate via `r_1` (and `r_2`), and predict the next `4` full output blocks `r_1..r_4`.
  - Record exact recovery fraction (`240/240 = 100.0%` required per regime), mean candidate lifts, mean curve scalar multiplications (`O(1)` vs `Omega(sqrt(N))`), and exact next-4-block prediction accuracy.

#### 1B. Universal Compressor, Entropy, & `F_2` Berlekamp–Massey Positive Controls
Run the full zero-dep instrument suite (`LZ77`, `BWT + MTF + RLE`, `Order-1/2/3` Markov conditional entropy `H_1, H_2, H_3`, `F_2` Berlekamp–Massey linear complexity `L(s)` & jump count `J(s)`, `Monobit`, `Runs`, `Autocorrelation lags 1..16`, `Approximate Entropy ApEn(m=2)`) on `4` weak positive controls (`24` streams each, `n = 2,048` bits):
1. **Linear LCG (`lcg_modp_linear`):** `s_{t+1} = (a s_t + c) mod p` with `a = 1, c = 3` (the exact linear `F_p` analogue of sequential `P_{t+1} = P_t + G`), taking `LSB(s_t)`. Also cross-checked with classic power-of-2 LCG `s_{t+1} = (1664525 s_t + 1013904223) mod 2^32` LSB.
2. **`F_2`-LFSR degree-16 (`lfsr_deg16`):** primitive polynomial `x^16 + x^14 + x^13 + x^11 + 1` (period `65,535 >> 2,048`). Must yield **exact `L(s) == 16`** (`L(s) / (n/2) = 0.015625 << 1.000`, `>> 100 sigma`).
3. **Small-order elliptic subgroup orbits (`small_order_16`, `small_order_32`, `small_order_64`):** real elliptic curves `E(F_p)` containing an explicit point `G` of exact order `ord(G) in {16, 32, 64}` (`8` curves per order = `24` streams). `LSB(x([k]G))` repeats periodically, causing massive `LZ77` and `BWT + MTF + RLE` compression collapse and `L(s) <= ord(G)` (`>> 50 sigma`).
4. **Biased-coordinate / unnormalized top-bit stream (`biased_top_bit`):** unnormalized top bit `(x >> (b - 1)) & 1` on curves with primes `p` near `1.20 * 2^{b-1}` (`P(1) ~ 0.17`), verifying `>> 20 sigma` detection across `Monobit`, `H_1`, `LZ77`, `BWT + MTF`, and `ApEn`.

---

### Panel 2 — Cold Prime-Order `E(F_p)` Orbit Incompressibility, `F_2` Linear Complexity & Spectral Entropy Audit

Across all `24` prime-order curves (`14..24b`), `4` deterministic traversal schedules:
- `sequential`: `P_t = [t + 1]G`
- `affine`: `P_t = [a_c * t + b_c]G` (deterministic per-curve invertible `a_c, b_c in [2, N - 2]`)
- `doubling`: `P_t = [2^t]G`
- `gray`: `P_t = [gray(t + 1)]G` where `gray(m) = m ^ (m >> 1)`

and `4` binary projections:
- `lsb`: `x & 1`
- `msb`: `1_{2x >= p}` (unbiased half-plane MSB)
- `legendre`: `1_{(x/p) = +1}` (Euler quadratic character)
- `y_parity`: `y & 1` (guaranteed exact 50/50 over `E(F_p) \ {O}`)

generating `24 * 4 * 4 = 384` cold `E(F_p)` bitstreams (`n = 2,048` bits each) and `384` matched uniform `F_p` streams:
- **Exact `LZ77`:** `256`-byte stream, sliding window `256` bytes, lookahead `32` bytes; encodes literals in `9` bits (`0 || byte`) and matches of length `>= 3` in `14` bits (`1 || dist_8 || len_5`). Verified lossless round-trip decompression on every stream (`0` decode mismatches). Report compressed bit ratio `bits_out / 2048` and pooled `Z`-score vs uniform null.
- **Exact `BWT + MTF + RLE`:** Exact cyclic-rotation suffix sort on `256` bytes (verified lossless inverse `BWT` on every stream, `0` mismatches), Move-to-Front coding, zero-order Shannon entropy `H_0(MTF)` (bits/byte), and `RLE` run count.
- **Exact `Order-1, 2, 3` Markov conditional entropy rates:** `H_1, H_2, H_3` in bits/bit.
- **Exact `F_2` Berlekamp–Massey linear complexity:** Exact `L(s)` and jump count `J(s)` on `n = 2,048` bits (verified LFSR recurrence reproduces all bits `t >= L(s)` on unit tests), normalized ratio `L(s) / (n / 2)` (expected `1.0000`).
- **Exact NIST-style statistical randomness battery:** `Monobit`, `Runs`, `Autocorrelation (lags 1..16)` max `|Z|`, and `Approximate Entropy ApEn(m=2)`.

---

### Panel 3 — Online `Order-k` PPM / `LZ78` Next-Bit Predictor & Cold `E(F_p)` Pollard Rho Baseline

#### 3A. Strictly Out-of-Sample Online Next-Bit Prediction (`24` curves, `3` projections)
- On each of the `24` prime-order curves (`14..24b`), generate `x([1]G), ..., x([4096]G)` (`T_train = 2,048`, `T_test = 2,048`, total `4,096 < N/2`).
- Evaluate `7` online predictors (`PPM-1`, `PPM-2`, `PPM-3`, `PPM-4`, `PPM-5`, `PPM-6` with escape backoff down to order `0`, and online `LZ78` incremental phrase-trie majority predictor) across `3` projections (`lsb`, `msb`, `y_parity`), strictly prequentially (at each test step `t in [2048, 4095]`, predict `b_t` using only `b_0..b_{t-1}`, then update counts): `24 * 3 * 2048 = 147,456` out-of-sample bit predictions per predictor (`1,032,192` total).
- Run identical online predictors on positive controls (`small_order_32`, `lcg_modp_linear`, plus `BM` online predictor on `lfsr_deg16` and trapdoor predictor on `dual_ec_trapdoor`), confirming `95%..100%` accuracy on every weak control vs `50.0%` coin-flip null (`max |Z| < 2.0`) on cold `E(F_p)`.

#### 3B. Live Verified `W = 16` Pollard Rho Cold Baseline (`64/64` verified `[k_rec]G == Q`)
- Solve `64` deterministic cold ECDLP instances distributed across all `24` prime-order curves (`14..24b`: `3` targets/curve on `14..20b`, `2` targets/curve on `22..24b` = `64` targets) using `W = 16`-walk cycle-free Pollard rho (with negation map and distinguished points).
- Independently verify `[k_rec]G == Q` on every single solve (`64/64`).
- Fit OLS exponent `alpha_rho` of `log2(ops)` vs `log2(N)` and mean `S_rho = ops / sqrt(N)`, directly contrasting cold `Omega(sqrt(N))` (`alpha_rho ~ 0.50`) against backdoored Dual-EC `O(1)` trapdoor recovery (`alpha_dual_ec = 0.00`).

---

## 4. Lean 4 Formalization (`lean/EntropyCompressionKaliskiPrg.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 65` constructive `theorem`s, `0 sorry`, `0` custom axioms, `0 native_decide`, `lake build < 15 s`), formalizing:
1. Prefix-code & Kraft/pigeonhole incompressibility (`<= 2^{n - c} - 1` strings of length `n` compress by `>= c` bits; lossless round-trip implies injectivity).
2. Bijection cardinality & uniformity preservation on prime-order cyclic groups (`sequential`, `affine`, `doubling`, `Gray` bijectivity, fixed-point-free negation involution giving exact 50/50 `y_parity`).
3. Dual-EC trapdoor algebraic state-recovery identity (`d * e = 1 mod N => [d]([s]([e]P)) = [s]P`), negation invariance `x([d](-R)) = x([d]R)`, `2^t` truncated-lift bound, and deterministic forward cascade.
4. `F_2` LFSR periodicity, finite-state pigeonhole recurrence, linear-complexity upper bound `<= m` for order-`m` subgroups, and non-periodicity of prime-order orbits.
5. Information-theoretic `Omega(sqrt(N))` birthday/generic collision lower bound (`q * (q - 1) >= N => q^2 > N`) and Yao next-bit / distinguishing equivalence.

---

## 5. Invalidation Criteria

The run is marked invalid if any of the following fail:
1. Any `LZ77` or `BWT` round-trip decode mismatch (`> 0`).
2. Any Dual-EC trapdoor recovery fails (`< 240/240` in `trunc in {0, 2, 4}`) or fails to predict all `4` next output blocks.
3. Any `F_2`-LFSR degree-16 positive control fails exact `L(s) == 16`, or any weak positive control (`lcg_modp_linear`, `lfsr_deg16`, `small_order_{16,32,64}`, `biased_top_bit`) fails `> 20 sigma` detection on its target detector.
4. Any Panel 3B Pollard rho recovery fails `[k_rec]G == Q` verification (`< 64/64`).
5. Clean-tree `benchrec` records `commit_dirty: true`, `otto audit --reverify` fails, or Lean 4 contains any `sorry`, custom `axiom`, or `native_decide`.
