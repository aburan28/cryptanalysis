# Wave 98C Report: Howgrave-Graham–Joux (`HGJ`) Representation Technique vs Prime-Order `E(F_p)` Simple-Group Quotient Wall (`PRIME-HGJ-REPRESENTATION-TECHNIQUE-SUBSETSUM-QUOTIENT-EC-20261225`)

- **Study ID:** `PRIME-HGJ-REPRESENTATION-TECHNIQUE-SUBSETSUM-QUOTIENT-EC-20261225` (`EXP-PHGJ-001`)
- **Branch:** `research/prime-hgj-representation-quotient-ec-20261225`
- **Benchrec Record:** [20261226T1404Z-prime-hgj-representation-quotient-ec.json](file:///home/adamburan/work/wt-prime-hgj-representation-quotient-ec-20261225/benchmarks/records/20261226T1404Z-prime-hgj-representation-quotient-ec.json) (`commit_dirty: false`, wall time `0.230 s` `[pcc:unverified]`)
- **Raw Data:** [results.json](file:///home/adamburan/work/wt-prime-hgj-representation-quotient-ec-20261225/benchmarks/20261225-prime-hgj-representation-quotient-ec/results.json)
- **Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-hgj-representation-quotient-ec-20261225/research/prime_field_hgj_representation_quotient_ec_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-hgj-representation-quotient-ec-20261225/research/prime_field_hgj_representation_quotient_ec_20261225/REPORT.pdf)
- **Lean 4 Formalization:** [HgjRepresentationQuotientEcWall.lean](file:///home/adamburan/work/wt-prime-hgj-representation-quotient-ec-20261225/research/prime_field_hgj_representation_quotient_ec_20261225/lean/HgjRepresentationQuotientEcWall.lean) (`161` public constructive theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, `[propext, Quot.sound]` only `[pcc:unverified]`)
- **Otto Audit:** [otto_lab/ledger.jsonl](file:///home/adamburan/work/wt-prime-hgj-representation-quotient-ec-20261225/research/prime_field_hgj_representation_quotient_ec_20261225/otto_lab/ledger.jsonl) (`otto audit --reverify` exit `0`, `V0-certificate` `accept` `[pcc:unverified]`)
- **Hygiene:** Zero `PCC-*` IDs minted; every empirical count, ratio, exponent, and finding carries `[pcc:unverified]`.

---

## 1. Executive Summary

We establish a **decisive, end-to-end negative obstruction** explaining why the Howgrave-Graham–Joux (`HGJ`, EUROCRYPT 2010) representation technique breaks the `O(2^{n/2})` Schroeppel–Shamir barrier on random `n`-bit Subset-Sum mod `2^n` down to strictly sub-`2^{n/2}` (`O(2^{0.337 n})`) yet collapses completely to `Omega(sqrt(N))` on prime-order `E(F_p)` despite identical `R = C(w, w/2)` overlapping binary scalar representations `[pcc:unverified]`:

1. **Panel 1 (Positive Control A — Live `HGJ` vs Standard MITM & Schroeppel–Shamir on `Z / 2^n Z` `[pcc:unverified]`):** Across `64/64` random `n`-bit weight-`n/2` Subset-Sum instances (`n in {12, 16, 20, 24}`, `16` per `n`), all three live zero-dep Rust solvers achieve **`64/64` (`100.0%`)** verified recovery `[pcc:unverified]`. Standard 2-List MITM scales at OLS work slope **`0.497`** (`RAM = 0.500`), Schroeppel–Shamir 4-List MITM scales at **`0.469`** (`RAM = 0.249`, `O(2^{n/4})`), whereas live `HGJ` achieves strictly sub-`2^{n/2}` work slope **`0.372 < 0.40 << 0.50`** (single-trial **`0.325`**) and cleanly beats Standard MITM by **`2.00x` at `n = 20`** (`752.5` vs `1,506.2` ops) and **`2.25x` at `n = 24`** (`2,636.1` vs `5,930.4` ops) `[pcc:unverified]`.
2. **Panel 2 (Positive Control B — Exact `R = C(w, w/2)` Overlapping Representations on `E(F_p)` `[pcc:unverified]`):** Across `24/24` cold prime-order `E(F_p)` curves (`12b..18b`), **`2,400/2,400` (`100.0%`)** sampled even-weight binary decompositions and **`24/24`** exhaustive `C(w, w/2)` enumerations (`880/880` total representations) satisfy exact `[k_L]G +_E [k_R]G == Q`, proving the obstruction is **not** a lack of overlapping representations `[pcc:unverified]`.
3. **Panel 3A (Simple-Group Quotient Wall `Hom(E(F_p), Z/M'Z) = {0}` `[pcc:unverified]`):** Across `28/28` cold prime-order curves (`12b..18b`), `N = #E(F_p)` is prime and **`1,687,764/1,687,764` (`100.0%`)** intermediate moduli `1 < M' < N` satisfy `gcd(N, M') == 1`, leaving **`0/28`** non-trivial intermediate quotients — vs **`392/392` (`100.0%`)** exact `2^m`-quotients on `Z/2^n Z` `[pcc:unverified]`.
4. **Panel 3B & 3C (Level-1 Hash-Join Collapse Across `28,000` Pairs & Live Probe Starvation `[pcc:unverified]`):** Across `28,000` conditioned point pairs and `t in {3, 4, 5, 6}`, `Z/2^n Z` exhibits **`100.0%`** exact predictability (`H(v|u) = 0.000` bits, `MI_bc = 3.00..5.90` bits), whereas cold `E(F_p)` collapses to uniform `2^{-t}` (`max MI_bc = 0.000071` bits at `t = 3` and `0.000000` bits for `t = 4, 5, 6`; `H(v|u) = 2.998..5.896` bits; out-of-sample modal `|Z| <= 1.65`) `[pcc:unverified]`. The live cold `E(F_p)` `HGJ` coordinate-hash probe achieves **`0/28`** cold solves, with Level-1 post-addition filter retention collapsing to **`5/363 = 1.38%`** (matching uniform `2^{-6} = 1.56%`, vs `100.0%` on `Z/2^n Z`) `[pcc:unverified]`.
5. **Panel 4 (End-to-End Live Benchmarks `[pcc:unverified]`):** Matched `W = 16` negation-map Pollard $\rho$ verifies **`112/112` (`100.0%`)** `[k_rec]G == Q` solves across all `28` cold curves in `720 B` (`O(1)`) RAM at OLS slope **`0.533`** (`mean S = 1.610`, `832.9` ops at `18b`), beating both `cold_ec_hgj_coord_hash_probe` (`0/28`) and the no-quotient quadratic Level-1 enumeration floor `2 * ceil(sqrt(N))` (`28/28` curves `>= 2*sqrt(N)`, `OLS = 0.498`, `O(sqrt(N))` RAM, `959.5` ops at `18b`) `[pcc:unverified]`. On `secp256k1` (`2^{256}`), the missing quotient creates a **`+41.7`-bit exponential gap** (`2^{128.0}` vs `2^{86.3}`) `[pcc:unverified]`.
6. **Panel 5 (Core Lean 4 Formalization `[pcc:unverified]`):** [HgjRepresentationQuotientEcWall.lean](file:///home/adamburan/work/wt-prime-hgj-representation-quotient-ec-20261225/research/prime_field_hgj_representation_quotient_ec_20261225/lean/HgjRepresentationQuotientEcWall.lean) compiles in `4.44 s` under `leanprover/lean4:v4.34.1` with zero external dependencies, **`161` public constructive theorems**, `0 sorry`, `0 axiom`, `0 native_decide`, and `#print axioms` restricted strictly to `[propext, Quot.sound]` `[pcc:unverified]`.

---

## 2. Pre-Registered Prediction Scorecard

| ID | Pre-Registered Prediction | Measured Outcome (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `64/64` Subset-Sum verified; MITM/SS OLS in `[0.44, 0.56]` (SS RAM `[0.20, 0.30]`); HGJ OLS `< 0.40`, beats MITM at `n = 20, 24` | `64/64` all 3 solvers; MITM `0.497` (RAM `0.500`), SS `0.469` (RAM `0.249`), HGJ **`0.372`** (1-trial `0.325`), beats MITM `2.00x` (`n=20`) & `2.25x` (`n=24`) | **Supported `[pcc:unverified]`** |
| **P2** | `24/24` curves, `2,400/2,400` sampled & `24/24` exhaustive `C(w, w/2)` EC decompositions verified | `2,400/2,400` (`100.0%`) sampled & `24/24` (`880/880`) exhaustive `[k_L]G +_E [k_R]G == Q` verified | **Supported `[pcc:unverified]`** |
| **P3** | `28/28` prime-order curves have `0/28` non-trivial intermediate quotients (`100%` coprime) vs `100%` on `Z/2^n Z` | `28/28` prime, `0/28` quotients (`1,687,764/1,687,764` coprime) vs `392/392` (`100.0%`) on `Z/2^n Z` | **Supported `[pcc:unverified]`** |
| **P4** | `28,000` pairs (`t=3..6`): `Z/2^n Z` `100%` vs EC `MI_bc <= 0.005`, `|Z| < 3.0`; live EC HGJ probe `0/28` | `Z/2^n Z` `100.0%` (`H=0.000`); EC `max MI_bc = 0.000071`, `max |Z|_add = 2.85`, `max |Z|_oos = 1.65`; live probe **`0/28`** (`5/363 = 1.38%` L1 hit) | **Supported `[pcc:unverified]`** |
| **P5** | `112/112` `W=16` Pollard $\rho$ (`OLS in [0.42, 0.58]`, `O(1)` RAM) vs `0/28` cold HGJ & `28/28` `>= 2*sqrt(N)` L1 floor | `112/112` verified (`OLS = 0.533`, `720 B` RAM) beats `0/28` cold HGJ and `28/28` `>= 2*sqrt(N)` L1 floor (`OLS = 0.498`, `O(sqrt(N))` RAM) | **Supported `[pcc:unverified]`** |
| **P6** | Lean 4 `v4.34.1`, `>= 120` constructive theorems, `0 sorry`, `< 15 s`, `[propext, Quot.sound]` | **`161` public theorems**, `0 sorry`, `0 axiom`, `0 native_decide`, `4.44 s`, `[propext, Quot.sound]` only | **Supported `[pcc:unverified]`** |

---

## 3. Panel 1: Live `HGJ` vs Standard MITM & Schroeppel–Shamir (`Z / 2^n Z` Control A)

| Bits `n` | `R = C(n/2, n/4)` | Quotient `m` | 2-List MITM Ops (RAM) | Schroeppel–Shamir Ops (RAM) | Live `HGJ` Total Ops (1-Trial / RAM) | `MITM / HGJ` Ratio (`[pcc:unverified]`) | Verified (All 3) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 20 | 3 | 95.1 (64.0) | 87.6 (42.2) | 100.7 (62.6 / 52.1) | `0.94x` | `16/16` |
| 16 | 70 | 5 | 378.0 (256.0) | 349.2 (82.8) | 441.8 (98.4 / 84.7) | `0.86x` | `16/16` |
| **20** | **252** | **6** | **1,506.2 (1,024.0)** | **1,130.8 (167.3)** | **752.5 (485.4 / 409.3)** | **`2.00x`** | **`16/16`** |
| **24** | **924** | **8** | **5,930.4 (4,096.0)** | **4,527.3 (333.8)** | **2,636.1 (743.1 / 638.3)** | **`2.25x`** | **`16/16`** |
| **OLS Slope** | — | — | **`0.497` (`0.500` RAM)** | **`0.469` (`0.249` RAM)** | **`0.372` (`0.325` 1-trial)** | **Strictly `< 0.40`** | **`64/64`** |

*All table metrics `[pcc:unverified]`. On `Z/2^n Z`, fixing a single quotient target `r mod 2^m` automatically forces `(s_3 + s_4) == (S - r) mod 2^m` for `100.0%` of valid representations, collapsing `O(2^{n/2})` MITM down to strictly sub-`2^{n/2}` work `[pcc:unverified]`.*

---

## 4. Panel 2 & Panel 3: Representation Multiplicity vs Simple-Group Quotient Wall

### 4.1 Level-1 Hash-Join Collapse (`28,000` Conditioned Point Pairs, `28` Cold Prime-Order Curves)

| Quotient `t` (`M = 2^t`) | Uniform `2^{-t}` | `Z/2^n Z` Acc (`H(v\|u)` / `MI_bc`) | Cold `E(F_p)` Add Acc (`Z`) | Cold `E(F_p)` OOS Modal Acc (`Z`) | Cold `E(F_p)` `H(v\|u)` (bits) | Cold `E(F_p)` `MI_bc` (bits) |
|---:|---:|---:|---:|---:|---:|---:|
| 3 (`M = 8`) | `0.12500` | `1.00000` (`0.000` / `2.998`) | `0.13032` (`+2.69`) | `0.12236` (`-0.95`) | `2.9983` | `0.000071` |
| 4 (`M = 16`) | `0.06250` | `1.00000` (`0.000` / `3.993`) | `0.06618` (`+2.54`) | `0.06036` (`-1.05`) | `3.9939` | `0.000000` |
| 5 (`M = 32`) | `0.03125` | `1.00000` (`0.000` / `4.974`) | `0.03421` (`+2.85`) | `0.02900` (`-1.53`) | `4.9749` | `0.000000` |
| 6 (`M = 64`) | `0.01563` | `1.00000` (`0.000` / `5.896`) | `0.01689` (`+1.71`) | `0.01736` (`+1.65`) | `5.8962` | `0.000000` |

*All table metrics `[pcc:unverified]`. In Panel 2, `24/24` curves confirm `2,400/2,400` sampled and `880/880` exhaustive exact `[k_L]G +_E [k_R]G == Q` representations; in Panel 3A, `0/28` curves admit any intermediate quotient `1 < M' < N` (`1,687,764/1,687,764` coprime); in Panel 3C, the live `t = 6` coordinate-hash `HGJ` probe achieves `0/28` cold solves with `5/363` (`1.38%` vs `1.56%` uniform) Level-1 post-addition retention `[pcc:unverified]`.*

---

## 5. Panel 4: End-to-End Live Benchmarks (`12b..18b` Cold Curves & `secp256k1`)

| Bits `n` | Mean $N$ | `pollard_rho_w16_neg` Ops (`S`, Checked) | `rho` RAM | No-Quotient L1 Floor `2*ceil(sqrt(N))` | L1 Floor RAM (Entries) | Cold EC `HGJ` Solves |
|---:|---:|---:|---:|---:|---:|---:|
| 12b | 3,379.5 | 97.3 (`1.66`, 16/16) | 720 B | 117.0 | 58.5 | `0/4` |
| 13b | 6,145.0 | 122.8 (`1.56`, 16/16) | 720 B | 157.0 | 78.5 | `0/4` |
| 14b | 13,242.0 | 136.8 (`1.20`, 16/16) | 720 B | 231.0 | 115.5 | `0/4` |
| 15b | 24,407.5 | 213.4 (`1.38`, 16/16) | 720 B | 312.5 | 156.3 | `0/4` |
| 16b | 48,271.5 | 394.3 (`1.83`, 16/16) | 720 B | 437.0 | 218.5 | `0/4` |
| 17b | 96,044.0 | 579.4 (`1.92`, 16/16) | 720 B | 618.5 | 309.3 | `0/4` |
| **18b** | **230,465.5** | **832.9 (`1.72`, 16/16)** | **720 B** | **959.5** | **479.8** | **`0/4`** |
| **OLS Slope** | — | **`0.533` (`112/112`)** | **`O(1)`** | **`0.498` (`28/28 >= 2*sqrt(N)`)** | **`O(sqrt(N))`** | **`0/28`** |
| **`secp256k1`** | $2^{256}$ | `128.00` bits ($\sqrt{N}$) | `O(1)` | **`>= 129.00` bits (`2^{129}`)** | **`>= 2^{128}`** | **Gap `+41.7` bits vs `86.3`b `HGJ`** |

*All table metrics `[pcc:unverified]`.*

---

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization (`161` Public Constructive Theorems)

File: [HgjRepresentationQuotientEcWall.lean](file:///home/adamburan/work/wt-prime-hgj-representation-quotient-ec-20261225/research/prime_field_hgj_representation_quotient_ec_20261225/lean/HgjRepresentationQuotientEcWall.lean) (`leanprover/lean4:v4.34.1`, zero external deps, `4.44 s` build, `0 sorry`, `0 axiom`, `0 native_decide`, `#print axioms` strictly `[propext, Quot.sound]` `[pcc:unverified]`):

1. **`Z/2^n Z` Quotient Homomorphism & Level-1 Exactness (`26` theorems):** `qProj_add`, `qProj_periodic`, `qProj_nontrivial`, `hgj_level1_key_unique`, `hgj_level1_bucket_lookup`, **`hgj_level1_right_sum_implied`** (proving `(s_3 + s_4 + r) % 2^t = S % 2^t` is 100% automatic on `Z/2^n Z`), `hgj_level1_right_residue_determined`.
2. **Binary Representation Multiplicity & Central Binomial Lower Bound (`25` theorems):** `choose_symm`, `choose_sum_eq_pow`, `choose_absorption`, `choose_le_central_even`, **`central_binomial_lower_bound`** (`4^r <= (2*r + 1) * C(2*r, r)`), `central_binomial_ge_pow2`, `ec_same_scalar_rep_split`.
3. **Prime-Order Simple-Group Quotient Wall (`32` theorems):** `isPrime_coprime_of_lt`, `odd_coprime_pow2`, `addHomMod_mul`, `addHomMod_eq_zero_of_coprime`, **`prime_order_hom_trivial`** (`IsPrimeNat N -> 1 < M < N -> forall h a, h.f a % M = 0`), `prime_order_no_pow2_quotient`, **`quotient_dichotomy_pow2_vs_prime`**.
4. **No-Hash-Join Quadratic Enumeration Collapse (`28` theorems):** constructive `isqrt_spec` (zero `Classical.choice`), `am_gm_nat_sq`, **`no_hash_join_quad_collapse_sq`**, **`no_hash_join_quad_collapse_sqrt`** (`N <= (L1*L2)*(L3*L4) -> 2*isqrt N <= L1*L2 + L3*L4`), `no_hash_join_max_branch_lb`, `ec_bruteforce_l1_floor_sq`.
5. **Independent Gate Starvation & `secp256k1` `2^{256}` Certification (`50` theorems):** `starvation_factor_pow2`, `rep_le_pow2_starves_indep_gate`, `secp256k1_sqrt_exact`, **`secp256k1_no_quotient_floor`** (`>= 2^{129}`), `secp256k1_hgj_subsetsum_gap_41_bits`, `secp256k1_order_no_pow2_quotient`, `nistP256_order_no_pow2_quotient`, `ed25519_order_no_pow2_quotient`, and **`hgj_ec_obstruction_master_theorem`**.

---

## 7. Reproducibility & Verification Commands

```bash
export PATH=$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$HOME/.elan/bin:$HOME/.local/bin:$PATH
expspec validate research/prime_field_hgj_representation_quotient_ec_20261225/EXP-PHGJ-001.yaml
(cd research/prime_field_hgj_representation_quotient_ec_20261225/native && cargo clippy --all-targets -- -D warnings && timeout 15 cargo test --release)
(cd research/prime_field_hgj_representation_quotient_ec_20261225/lean && lake build)
/home/adamburan/work/otto/bin/otto --lab research/prime_field_hgj_representation_quotient_ec_20261225/otto_lab audit --reverify
/home/adamburan/work/otto/bin/otto lint-prose research/prime_field_hgj_representation_quotient_ec_20261225/{PROTOCOL,PREDICTIONS,REPORT}.md
python3 tools/prepush_research_gate.py --base origin/main
```
