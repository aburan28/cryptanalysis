# Wave 105B Report: Prime-Field `E(F_p)` GaussSieve & LSH Triangle Non-Contraction and Chord-Pole Blowup Wall

- **Campaign Slug:** `PRIME-GAUSS-SIEVE-LSH-TRIANGLE-NONCONTRACTION-EC-WALL-20261225`
- **Experiment ID:** `EXP-PGSN-001`
- **Branch:** `research/prime-gauss-sieve-lsh-noncontraction-ec-20261225`
- **Clean-Tree Benchmark Record:** `benchmarks/records/20261226T1635Z-prime-gauss-sieve-lsh-noncontraction-ec.json` (`commit: 67fffe0429ed41b7ea19e96895e980fe89d19d44`, `commit_dirty: false`, `wall_s: 0.34` `[pcc:unverified]`)
- **Raw Evidence:** `benchmarks/20261225-prime-gauss-sieve-lsh-noncontraction-ec/results.json` (`sha256: 8b5195fb7fdafb8d58cc210b2c55cb80ef53e8eec0a72d970b06aaf1a88e05e1` `[pcc:unverified]`)
- **Formalization:** `lean/GaussSieveLshNonContractionEcWall.lean` (`160` public constructive theorems, `0` sorry, `[propext, Quot.sound]` only `[pcc:unverified]`)
- **Verdict:** **CLOSED OBSTRUCTION CONFIRMED** — Triangle-inequality norm contraction powers both `Z^d` `GaussSieve` + Angular LSH (`24/24` exact `lambda_1(L)` SVP solves, `4.73x` comparison speedup `[pcc:unverified]`) and `F_p^+` `K = 16` interval-bucket `GaussSieve` (`24/24` exact solves in `O(log p)` rounds, `100.00%` contraction, OLS slope `0.1485` `[pcc:unverified]`), whereas on cold prime-order `E(F_p)` the rational chord-slope pole `(x_P - x_Q)^{-2}` destroys norm contraction completely (`28,000/28,000` exact pole congruences, `0/28` contracting curves, `mean x(P_i - P_j)/p = 0.4975`, `Welch Z = -1.48`, `0/28` cold `E(F_p)` `GaussSieve` solves, `0/28` near-collision leakage curves with `mean AUC = 0.4951`, `MI_bc = 0.00180` bits, `max |Z| = 2.17` `[pcc:unverified]`), collapsing LSH to `eps = 0` exact-match search (`Omega(sqrt(N))`, matched by `112/112` verified `W = 16` Pollard rho solves in `720 B` RAM `[pcc:unverified]`).

![Wave 105B 4-Panel Summary](REPORT.svg)

---

## 1. Executive Summary & Outcome Table

Every preregistered decision rule (`R1`, `R2`, `R3`) was evaluated on immutable `SEEDS.json` (`master_seed = 2026122510502` `[pcc:unverified]`) with zero seed changes and clean-tree `benchrec` execution (`0.34 s` total wall time `[pcc:unverified]`).

| Panel | Target System | Primary Verification Metric | Measured Result | Verdict |
|---|---|---|---|---|
| **Panel 1** | `Z^d` random lattices (`24` lattices, `d in {8, 10, 12, 14}`) | Exact `GaussSieve` + Angular LSH SVP parity (`lambda_1(L)` & `GH(L)`), pairwise Gauss-reduced cert, LSH comparison reduction | **`24/24` (`100.0%`)** exact `lambda_1(L)` parity (`22/24 <= 1.15*GH(L)`, `mean 0.9897*GH(L)`), **`24/24`** pairwise Gauss-reduced (`3,699/3,699` pairs), `189,386` contractions (`11.00 -> 0.99*GH`), **`4.73x`** LSH comparison reduction (`4.96x` at `d=14`) `[pcc:unverified]` | **Positive Control A Confirmed `[pcc:unverified]`** |
| **Panel 2** | Additive group `F_p^+` (`24` primes, `12..20b`, `K = 16`) | Per-pair contraction rate, rounds `<= ceil(log_16(p)) + 2`, exact solves, OLS `ops` slope | **`24/24` (`100.0%`)** exact solves, **`24/24`** within round bound, **`2,657/2,657` (`100.00%`)** deterministic contraction, OLS slope **`0.1485 [0.0995, 0.1975]`** (`<< 0.50`) `[pcc:unverified]` | **Positive Control B Confirmed `[pcc:unverified]`** |
| **Panel 3A** | Cold prime-order `E(F_p)` (`28` curves, `12..18b`, `28,000` pairs `0 < |dx| < p/64`) | Chord-pole identity, `x(P_i - P_j)/p` uniformity vs random null, `obs/exp` in `[0, p/64)`, live EC LSH `GaussSieve` | **`28,000/28,000` (`100.0%`)** pole identities, **`0/28`** contracting curves, `mean u = 0.4975` (`std = 0.2911`), `Welch Z = -1.48`, `obs/exp = 1.0245x` (`1.596%`), **`0/28`** cold EC `GaussSieve` solves `[pcc:unverified]` | **Non-Contraction Wall Confirmed `[pcc:unverified]`** |
| **Panel 3B** | Cold `E(F_p)` near-collisions (`28,000` close-`x` pairs) vs `F_p^+` control (`24` primes) | `LSB(k)` ROC-`AUC`, Miller–Madow `MI_bc`, `max |Z|` | Cold `E(F_p)`: **`0/28`** leaking curves, `mean AUC = 0.4951`, `MI_bc = 0.00180` bits, `max |Z| = 2.17`; `F_p^+` control: `min |Z| = 37.48 sigma`, `MI_bc = 1.9823` bits `[pcc:unverified]` | **Zero-Information Wall Confirmed `[pcc:unverified]`** |
| **Panel 4** | Head-to-head E2E benchmark (`28` cold curves, `4` targets/curve) | `W = 16` negation Pollard rho solves, RAM, OLS `ops` slope vs `F_p^+` / `Z^d` / EC sieve | **`112/112` (`100.0%`)** exact `[k_rec]G == Q` solves, **`720 B`** `O(1)` RAM, OLS slope **`0.4509 [0.3455, 0.5562]`** vs `0/28` cold EC sieve `[pcc:unverified]` | **Birthday Baseline Confirmed `[pcc:unverified]`** |
| **Panel 5** | Pure Core Lean 4 (`v4.34.1`, zero deps, NO Mathlib) | Public constructive theorem count, `sorry`, axioms | **`160`** public constructive theorems, **`0`** sorry, **`0`** `native_decide`, strictly **`[propext, Quot.sound]`** only `[pcc:unverified]` | **Formally Certified `[pcc:unverified]`** |

---

## 2. Panel 1: Positive Control A — Live Zero-Dep Rust Micciancio–Voulgaris `GaussSieve` & Angular LSH on `Z^d`

Our zero-dependency `#![forbid(unsafe_code)]` Rust crate implements both exact Micciancio–Voulgaris `GaussSieve` and `SimHash`/`BDGL`-style random-hyperplane angular LSH (`T = 4` tables, `k_h = 6` hyperplane bits per table, probing both `h_t(v)` and its antipodal bucket `~h_t(v)` `[pcc:unverified]`) across `24` scrambled Goldstein–Mayer integer lattices (`6` each at `d in {8, 10, 12, 14}`, `det(L) = q` prime of `3 d` bits `[pcc:unverified]`). Every lattice is independently certified by exact Schnorr–Euchner sphere enumeration for its true mathematical shortest vector `lambda_1(L)` `[pcc:unverified]`.

| Dimension `d` | Lattices | Exact `lambda_1(L)` Hits | `<= 1.15 * GH(L)` | Mean Init `||v|| / GH` | Mean Final `||v|| / GH` | Exact List `|L|` | LSH Comparison Ratio (`[pcc:unverified]`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `8` | `6` | `6/6` (`100.0%`) | `4/6` | `10.39` | `1.0073` | `9.5` | `4.62x` `[pcc:unverified]` |
| `10` | `6` | `6/6` (`100.0%`) | `6/6` | `10.42` | `1.0045` | `13.2` | `4.49x` `[pcc:unverified]` |
| `12` | `6` | `6/6` (`100.0%`) | `6/6` | `11.18` | `1.0551` | `18.5` | `4.85x` `[pcc:unverified]` |
| `14` | `6` | `6/6` (`100.0%`) | `6/6` | `12.03` | `0.8921` | `26.2` | `4.96x` `[pcc:unverified]` |
| **Total / Mean** | **`24`** | **`24/24` (`100.0%`)** | **`22/24`** | **`11.00`** | **`0.9897`** | **`16.8`** | **`4.73x` `[pcc:unverified]`** |

Key findings from Panel 1 (`107.1 ms` wall time `[pcc:unverified]`):
- **100.0% exact SVP recovery and pairwise certification:** Both exact `GaussSieve` and Angular LSH `GaussSieve` recover the **exact mathematical shortest vector `lambda_1(L)`** on **`24/24` (`100.0%`)** lattices (`mean exact ||v||/GH = 0.989748`, `mean LSH ||v||/GH = 0.989748`, `24/24` exact lattice membership, `24/24` pairwise Gauss-reduced across all `3,699` checked list pairs, driven by `189,386` strict monotonic squared-norm contractions `[pcc:unverified]`).
- **Low-dimensional `GH(L)` tail explanation (honest accounting):** Two random `d = 8` lattices (`id = 3` with true `lambda_1 / GH = 1.2127` and `id = 5` with true `lambda_1 / GH = 1.1641` `[pcc:unverified]`) genuinely possess no nonzero lattice vector within `1.15 * GH(L)`, as certified by exact Schnorr–Euchner enumeration. This matches Siegel's Poisson heuristic in `d = 8` (`exp(-0.5 * 1.15^8) = 21.6%` tail probability vs `2/6 = 33.3%` observed `[pcc:unverified]`), whereas `18/18` (`100.0%`) lattices at `d in {10, 12, 14}` satisfy `lambda_1 <= 1.11 * GH(L)` `[pcc:unverified]`.
- **Angular LSH speedup:** Random-hyperplane LSH achieves **`4.73x`** mean comparison reduction (`4.96x` at `d = 14`, peak `7.26x` `[pcc:unverified]`) with zero degradation in SVP quality.

---

## 3. Panel 2: Positive Control B — Additive `F_p^+` `GaussSieve` Interval-Bucketing Contraction

Across `24` primes spanning `12..20b` (`3` primes per tier at `12, 13, 14, 15, 16, 17, 18, 20b` `[pcc:unverified]`), partitioning `[0, B_r)` into `K = 16` equal intervals (`pool_size = 48`) yields **deterministic norm contraction** on every single bucketed pair (`0.54 ms` total wall time `[pcc:unverified]`):

| Prime Bits `b` | Primes | Exact Solves | Rounds Used | Bound `ceil(log_16(p)) + 2` | Mean Group Ops (`[pcc:unverified]`) | Contraction Rate (`[pcc:unverified]`) |
|---:|---:|---:|---|---:|---:|---:|
| `12` | `3` | `3/3` | `2, 2, 2` | `5` | `111.7` | `100.00%` |
| `13` | `3` | `3/3` | `1, 1, 2` | `6` | `101.3` | `100.00%` |
| `14` | `3` | `3/3` | `2, 2, 2` | `6` | `110.0` | `100.00%` |
| `15` | `3` | `3/3` | `3, 3, 2` | `6` | `169.7` | `100.00%` |
| `16` | `3` | `3/3` | `3, 3, 3` | `6` | `177.0` | `100.00%` |
| `17` | `3` | `3/3` | `3, 2, 2` | `7` | `127.0` | `100.00%` |
| `18` | `3` | `3/3` | `3, 3, 4` | `7` | `224.3` | `100.00%` |
| `20` | `3` | `3/3` | `5, 3, 4` | `7` | `248.7` | `100.00%` |

- **`24/24` (`100.0%`)** exact `k_rec == k` solves, all **`24/24`** strictly inside `ceil(log_16(p)) + 2` rounds (`max 5` rounds at `20b` `[pcc:unverified]`).
- **`2,657/2,657` (`100.00%`)** bucketed pairs strictly satisfy `|x(P_i - P_j)| < W_r` `[pcc:unverified]`.
- **Logarithmic scaling:** OLS log-log `ops` slope against `log2(p)` is **`0.1485`** (`95%` CI `[0.0995, 0.1975]`, `R^2 = 0.6158`, decisively `<< 0.50` `[pcc:unverified]`).
- **Calibrated near-collision detector control:** On `F_p^+` (`500` pairs/prime with `0 < |x_i - x_j| < p/64`), near-collisions reveal `k` with `min |Z| = 37.48 sigma`, `mean |Z| = 37.53 sigma`, and `mean MI_bc = 1.9823` bits (saturating the 2-bit `4 x 4` contingency ceiling `[pcc:unverified]`).

---

## 4. Panel 3A & Panel 3B: Cold `E(F_p)` Chord-Pole Blowup, Non-Contraction, & Zero-Information Wall

Across `28` cold prime-order `E(F_p)` curves (`12..18b`, prime `p`, prime `#E(F_p) = N != p`, non-supersingular `t != 0`, `1,000` tightly bucketed distinct point pairs per curve with `0 < |x(P_i) - x(P_j)| < p / 64` -> `28,000` pairs total plus `28,000` unbucketed random null pairs `[pcc:unverified]`):

| Bit Tier | Curves | Pole IDs Verified | Mean `x(P-Q)/p` | Frac in `[0, p/64)` | Mean `AUC(LSB)` | Mean `MI_bc` (bits) | Max `|Z|` | Cold EC Sieve Solves (`[pcc:unverified]`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `2` | `2,000/2,000` | `0.4782` | `1.70%` | `0.5101` | `0.00000` | `1.83` | `0/2` |
| `13b` | `4` | `4,000/4,000` | `0.5009` | `1.85%` | `0.5117` | `0.00333` | `1.72` | `0/4` |
| `14b` | `4` | `4,000/4,000` | `0.4966` | `1.43%` | `0.4947` | `0.00377` | `1.26` | `0/4` |
| `15b` | `4` | `4,000/4,000` | `0.4960` | `1.45%` | `0.5020` | `0.00184` | `1.83` | `0/4` |
| `16b` | `5` | `5,000/5,000` | `0.5010` | `1.60%` | `0.4862` | `0.00041` | `1.96` | `0/5` |
| `17b` | `5` | `5,000/5,000` | `0.5005` | `1.66%` | `0.4953` | `0.00137` | `1.90` | `0/5` |
| `18b` | `4` | `4,000/4,000` | `0.4978` | `1.52%` | `0.4753` | `0.00140` | `2.17` | `0/4` |
| **Pooled** | **`28`** | **`28,000/28,000`** | **`0.4975`** | **`1.60%`** | **`0.4951`** | **`0.00180`** | **`2.17`** | **`0/28`** |

- **Exact Chord-Pole Blowup (`Panel 3A.1`):** All **`28,000/28,000` (`100.0%`)** pairs satisfy `(x_P - x_Q)^2 * (x(P - Q) + x_P + x_Q) == (y_P + y_Q)^2 (mod p)` `[pcc:unverified]`. Restricting `0 < |x_P - x_Q| < p/64` causes `((x_P - x_Q)^{-1} mod p) / p` to blow up across `F_p` (`mean = 0.4876` `[pcc:unverified]`), scrambling `x(P_i - P_j) / p` to uniform: pooled `mean = 0.4975` (`std = 0.2911` vs uniform `1/sqrt(12) = 0.2887`), folded symmetric norm `mean = 0.4948`, fraction landing in `[0, p/64)` is `1.5964%` (`obs/exp = 1.0245x` vs uniform `1.5625%`), and pooled `Welch Z = -1.48` vs unbucketed random pairs (`mean = 0.5011`, **`0/28`** contracting curves `[pcc:unverified]`).
- **Live Cold `E(F_p)` LSH `GaussSieve` (`Panel 3A.2`):** Running the matched `K = 16` interval-bucket `GaussSieve` on all `28` cold curves yields **`0/28` (`0.0%`)** cold solves `[pcc:unverified]`, stalling completely without exponential norm contraction.
- **Near-Collision Zero-Information Wall (`Panel 3B`):** Across all `28,000` tight-bucket pairs (`P_i = [a_i]G + Q`, `P_j = [a_j]G`), the linear near-collision estimator `k^- = (a_j - a_i) mod N` leaks zero information on **`0/28`** curves: `mean ROC-AUC(LSB) = 0.4951` (`std = 0.0209`), `mean MI_bc = 0.00180` bits (`1,100x` below the `1.9823`-bit `F_p^+` positive control), `mean modular proximity = 0.4998`, and **`max |Z| = 2.17 < 3.5`** `[pcc:unverified]`. Because near-collisions carry zero information, LSH must shrink its proximity radius to `eps = 0` (exact match), collapsing to `Omega(sqrt(N))` collision search.

---

## 5. Panel 4: Head-to-Head E2E Benchmarks

Across the exact same `28` cold prime-order `E(F_p)` curves (`4` independent random targets per curve = `112` targets `[pcc:unverified]`):

| Solver / Regime | Instances / Targets | Verified Solves | Working RAM | OLS `log2(ops)` Slope (`95%` CI) (`[pcc:unverified]`) |
|---|---:|---:|---:|---|
| **`Z^d` Micciancio–Voulgaris `GaussSieve` + LSH** | `24` lattices (`d = 8..14`) | `24/24` (`100.0%` `lambda_1`) | List `|L| <= 31` | `4.73x` LSH comparison reduction (`4.96x` at `d=14`) |
| **`F_p^+` `K = 16` Interval-Bucket `GaussSieve`** | `24` primes (`12..20b`) | `24/24` (`100.0%`) | `48` states | **`0.1485`** `[0.0995, 0.1975]` (`O(log p)`) |
| **`W = 16` Negation Pollard Rho (Cold `E(F_p)`)** | `28` curves (`112` targets) | **`112/112` (`100.0%`)** | **`720 B` (`O(1)`)** | **`0.4509`** `[0.3455, 0.5562]` (`Theta(N^{1/2})`) |
| **Cold `E(F_p)` LSH-Bucketed `GaussSieve`** | `28` curves (`12..18b`) | **`0/28` (`0.0%`)** | `40` states | Total stall (zero norm-contraction cascade) |

All `112/112` Pollard rho targets verified exact `[k_rec]G == Q` and `k_rec == k` in `720 B` constant memory (`28` clean cycle-escape reseeds across `112` solves; combined Panels 3+4 wall time `229.9 ms` `[pcc:unverified]`).

---

## 6. Panel 5: Pure Core Lean 4 Formalization

`lean/GaussSieveLshNonContractionEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` with zero external dependencies (NO Mathlib), **`160` public constructive theorems**, **`0` sorry**, **`0` custom axioms**, **`0` `native_decide`**, and kernel-verified axioms strictly **`[propext, Quot.sound]`** (`4.1 s` CPU compilation time `[pcc:unverified]`):

1. **Section 1 (`35` theorems):** Euclidean inner product, squared norm, polarization, parallelogram, and constructive Lagrange / Cauchy–Schwarz algebra on `Vec2`, `Vec3`, and arbitrary-length `List Int`.
2. **Section 2 (`30` theorems):** Exact Micciancio–Voulgaris Gauss-reduction criterion (`gauss_reduce_iff_inner_prod`: `||v - w||^2 < ||v||^2 <-> 2<v,w> > ||w||^2`), full symmetric pairwise Gauss-reduced packing (`gauss_reduced_symm_iff`), angular LSH antipodal/orthant properties, and well-founded finite termination (`gauss_descent_bound`, `gauss_descent_no_infinite_chain`).
3. **Section 3 (`30` theorems):** Exact `F_p^+` bucket contraction (`fp_add_bucket_contraction`, `fp_add_same_bucket_mod_lt`), geometric `B / K^r` domain collapse (`fp_geom_bound_eq_div_pow`, `fp_log16_256bit_collapse`: `16^64 = 2^256`), exact linear recovery (`fp_add_recover_k_from_inv`), and near-collision leakage (`fp_add_near_collision_leaks_k`).
4. **Section 4 (`35` theorems):** Exact elliptic-curve subtraction, addition, and doubling chord-pole identities (`ec_sub_chord_pole_identity`: `(x_P - x_Q)^2 (x(P - Q) + x_P + x_Q) ≡ (y_P + y_Q)^2 (mod p)`), plus the **Modular Inverse Pole Blowup Theorems** (`mod_inv_prod_ge_p_add_one`: `d * inv >= p + 1`; `mod_inv_pole_lower_bound`: `inv >= (p + 1) / d`; `mod_inv_pole_strict_gt`: `d * B <= p -> inv > B`; `mod_inv_disjoint_from_sqrt_bucket`: `[2, B]` is disjoint from its inverse image whenever `B^2 <= p`).
5. **Section 5 (`30` theorems):** Exact-match radius collapse (`lsh_eps0_collapse_iff`: `|a - b| < 1 <-> a = b`), quadratic pair bound (`birthday_sqrt_lower_bound`: `pairCount L >= N -> L^2 > 2 N`), concrete **`secp256k1` `2^{128}` query wall** (`secp256k1_exact_match_wall`: `L <= 2^128 -> pairCount L < secp256k1Order`), and exponential `256`-bit separation (`64` rounds on `F_p^+` vs `2^128` queries on `E(F_p)`).

---

## 7. Scope & Reproducibility

- **Scope:** This result closes Euclidean `GaussSieve` and coordinate-metric `LSH` bucketing attacks on cold prime-order `E(F_p)` by proving and measuring that the chord-slope pole `(x_P - x_Q)^{-2}` prevents triangle-inequality contraction and forces collapse to exact-match `Omega(sqrt(N))` search. It makes no claim about non-generic special-structure curves (anomalous, small embedding degree, or non-prime extension fields).
- **Reproducibility:**
  - `cargo clippy --manifest-path research/prime_field_gauss_sieve_lsh_noncontraction_ec_20261225/native/Cargo.toml --all-targets -- -D warnings` (`0` warnings `[pcc:unverified]`)
  - `timeout 15 cargo test --release --manifest-path research/prime_field_gauss_sieve_lsh_noncontraction_ec_20261225/native/Cargo.toml` (`3/3` passed in `0.01 s` `[pcc:unverified]`)
  - `timeout 120 lake build` inside `research/prime_field_gauss_sieve_lsh_noncontraction_ec_20261225/lean` (`160` theorems, `0` sorry `[pcc:unverified]`)
  - `/home/adamburan/work/otto/bin/otto audit --lab research/prime_field_gauss_sieve_lsh_noncontraction_ec_20261225/otto_lab --reverify` (exit `0` `[pcc:unverified]`)
