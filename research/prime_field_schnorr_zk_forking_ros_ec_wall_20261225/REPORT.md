# Wave 101D Report: Schnorr / BIP-340 Zero-Knowledge Proof Special Soundness, Concurrent `ROS` Forgery, Biased-Nonce `HNP`, and Perfect-`HVZK` Cold `E(F_p)` Wall (`EXP-PSCH-001`)

- **Campaign Slug:** `PRIME-ELLIPTIC-CURVE-PAIRING-FREE-ZERO-KNOWLEDGE-SCHNORR-FORK-20261225`
- **Experiment ID:** `EXP-PSCH-001`
- **Branch:** `research/prime-schnorr-zk-forking-ros-ec-20261225`
- **Benchrec Record:** [`20261226T1459Z-prime-schnorr-zk-forking-ros-ec-wall.json`](../../benchmarks/records/20261226T1459Z-prime-schnorr-zk-forking-ros-ec-wall.json) (`commit_dirty: false`, `wall_s = 0.487 s`) [pcc:unverified]
- **Raw Data:** [`results.json`](../../benchmarks/20261225-prime-schnorr-zk-forking-ros-ec-wall/results.json) [pcc:unverified]
- **Visuals:** [`REPORT.svg`](./REPORT.svg) | [`REPORT.pdf`](./REPORT.pdf)
- **Lean 4 Formalization:** [`SchnorrZeroKnowledgeForkingRosEcWall.lean`](./lean/SchnorrZeroKnowledgeForkingRosEcWall.lean) (`243` theorems, `0 sorry`, `[propext, Quot.sound]` only, `1.936 s` build) [pcc:unverified]
- **Verdict:** **`CLOSED_ZERO_LEAKAGE`** — All three side-condition attack positive controls (`O(1)` Pointcheval–Stern forking, `O(b)` live concurrent `ROS` forgery, and biased-nonce Kannan-`LLL` `HNP`) verify at `100.0%` (`2,400/2,400`, `24/24`, `24/24`), while cold single-target prime-order `E(F_p)` unbiased Schnorr transcripts, `k`-free `HVZK` self-simulation, and oracle-free `ROS` combinations leak `0` bits (`0/28` curves distinguished, `0/28` curves leaking, `MI_bc = 0.0009` bits) and achieve `0/28` cold key recoveries against `112/112` verified `W = 16` negation Pollard rho solves (`OLS = 0.5014`) [pcc:unverified].

![Wave 101D Summary Visuals](./REPORT.svg)

---

## 1. Executive Summary & Preregistered Decision Audit

All five preregistered predictions (`P1–P5` in [`PREDICTIONS.md`](./PREDICTIONS.md)) passed cleanly on the immutable `SEEDS.json` schedule with zero invalidation triggers and zero censored runs (`total_wall_s = 0.486 s`) [pcc:unverified]:

| Panel | Scope & Probe | Measured Result | Preregistered Gate | Outcome |
| :--- | :--- | :--- | :--- | :--- |
| **Panel 1A** | Pointcheval–Stern nonce-reuse & affine-nonce (`24` curves, `12..22b`) | `2,400/2,400` (`100.0%`) & `2,400/2,400` (`100.0%`), `OLS = 0.0000` [pcc:unverified] | `100.0%`, `OLS <= 0.05` [pcc:unverified] | **PASS** |
| **Panel 1B** | Live concurrent `ROS` forgery (`24` curves, `12..22b`) | `24/24` (`100.0%`) verified with fresh `c^*`, `OLS = 0.0836 [0.0795, 0.0878]` [pcc:unverified] | `24/24`, `OLS in [0.04, 0.16]` [pcc:unverified] | **PASS** |
| **Panel 2** | Biased-nonce `t = 4`, `d = 12` Kannan-`LLL` `HNP` vs `W = 16` Rho (`24` curves, `14..22b`) | `24/24` (`100.0%`), `OLS = 0.0728`, beating Rho `18.90x` ops / `17.14x` wall at `22b` [pcc:unverified] | `24/24`, `OLS < 0.25`, `> 10x` at `22b` [pcc:unverified] | **PASS** |
| **Panel 3A** | Cold `HVZK` indistinguishability & transcript-vs-`k` leakage (`28` curves, `12..18b`) | `28,000/28,000` real & `28,000/28,000` sim valid; `0/28` dist (`AUC 0.5008`, `max|Z| 2.58`); `0/28` leak (`MI_bc 0.0009` bits, `max|Z| 2.90`) [pcc:unverified] | `0/28` dist (`|Z| > 3.5`), `0/28` leak (`|Z| > 4.0`, `MI_bc <= 0.005`) [pcc:unverified] | **PASS** |
| **Panel 3B** | Cold unbiased `LLL`, passive non-repeating algebra, & `HVZK`-`ROS` (`28` curves, `12..18b`) | `0/28` unbiased `LLL`, `0/28` passive algebra (`0/3,360` PS pairs, `0/448` zero-nonce ratios), `0/28` `HVZK`-`ROS` target forgeries & `0/28` `k` recoveries [pcc:unverified] | `0/28` across all three cold probes [pcc:unverified] | **PASS** |
| **Panel 4** | Cold `W = 16` negation Pollard rho baseline (`28` curves, `12..18b`) | `112/112` (`100.0%`) verified solves, `OLS = 0.5014 [0.4238, 0.5791]`, `720 B` walk RAM [pcc:unverified] | `112/112`, `OLS in [0.44, 0.56]`, `O(1)` RAM [pcc:unverified] | **PASS** |
| **Panel 5** | Pure Core Lean 4 `v4.34.1` formalization (NO Mathlib) | `243` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `1.936 s` build [pcc:unverified] | `>= 150` theorems, `0 sorry`, `< 15 s` [pcc:unverified] | **PASS** |

---

## 2. Panel 1: Positive Control A — Live `O(1)` Pointcheval–Stern Forking & Live `O(b)` Concurrent `ROS` Forgery

Across `24` prime-order curves (`4` curves each at `b in {12, 14, 16, 18, 20, 22}`), our zero-dependency `#![forbid(unsafe_code)]` Rust harness confirmed exact `O(1)` secret-key extraction whenever nonces repeat (`r_2 = r_1`) or follow any known affine relation (`r_2 = a*r_1 + b mod N`), and exact `O(log2 N)` active concurrent-session `ROS` forgery (`[s^*]G == R^* + [c^*]Q` with `c^*` distinct from every queried session challenge) [pcc:unverified]:

| Bit Width `b` | Curves | Nonce-Reuse OK (`4` ops) | Affine-Nonce OK (`7` ops) | `ROS` Sessions `ell` | `ROS` Forgeries OK (Fresh `c^*`) | Mean `ROS` Solver Ops |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `12` | `4` | `400/400` [pcc:unverified] | `400/400` [pcc:unverified] | `12` [pcc:unverified] | `4/4` [pcc:unverified] | `37.0` [pcc:unverified] |
| `14` | `4` | `400/400` [pcc:unverified] | `400/400` [pcc:unverified] | `14` [pcc:unverified] | `4/4` [pcc:unverified] | `43.0` [pcc:unverified] |
| `16` | `4` | `400/400` [pcc:unverified] | `400/400` [pcc:unverified] | `16` [pcc:unverified] | `4/4` [pcc:unverified] | `49.0` [pcc:unverified] |
| `18` | `4` | `400/400` [pcc:unverified] | `400/400` [pcc:unverified] | `18` [pcc:unverified] | `4/4` [pcc:unverified] | `55.0` [pcc:unverified] |
| `20` | `4` | `400/400` [pcc:unverified] | `400/400` [pcc:unverified] | `20` [pcc:unverified] | `4/4` [pcc:unverified] | `61.0` [pcc:unverified] |
| `22` | `4` | `400/400` [pcc:unverified] | `400/400` [pcc:unverified] | `22` [pcc:unverified] | `4/4` [pcc:unverified] | `67.0` [pcc:unverified] |
| **Total / OLS** | **`24`** | **`2,400/2,400` (`OLS 0.0000`)** [pcc:unverified] | **`2,400/2,400` (`OLS 0.0000`)** [pcc:unverified] | `12..22` [pcc:unverified] | **`24/24` (`100.0%`)** [pcc:unverified] | **`OLS = 0.0836 [0.0795, 0.0878]`** [pcc:unverified] |

The `ROS` solver operation count scales strictly as `3*ell + 1 = O(log2 N)`, yielding log-log `OLS = 0.0836 << 0.50`, matching `1 / mean(ln N) ~ 0.085` [pcc:unverified]. Crucially, the `ROS` attack exploits **concurrent interactive access** to the signing oracle (`R_0, ..., R_{ell-1}` opened prior to closing any challenge) and forges a valid signature **without ever learning `k`** [pcc:unverified].

---

## 3. Panel 2: Positive Control B — Biased-Nonce Schnorr `LLL` / `HNP` vs Matched `W = 16` Pollard Rho

On `24` prime-order curves (`14..22b`), leaking the top `t = 4` MSBs (`r_i < N / 16`) across `d = 12` Schnorr signatures embeds `k' = k - floor(N/2)` as a short vector in a `14 x 14` centered Kannan lattice (`M = 32`). Incremental FP-LLL (`i128` exact basis rows + normalized `f64` GSO, Lovász `delta = 0.75`) recovered `24/24` (`100.0%`) exact keys with sub-logarithmic step scaling `OLS = 0.0728 [0.0583, 0.0873]`, decisively outperforming matched `W = 16` negation Pollard rho (`48/48` verified solves, `OLS = 0.5277 [0.4269, 0.6285]`) by **`18.90x` in ops** and **`17.14x` in wall time** at `22b` [pcc:unverified]:

| Bit Width `b` | Curves | Biased `HNP` OK | Mean `LLL` Steps / Swaps | Mean `HNP` Wall (`us`) | Matched `W = 16` Rho Ops | Matched Rho Wall (`us`) | `HNP` Ratio (Ops / Wall) [pcc:unverified] |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `14` | `5` | `5/5` [pcc:unverified] | `292.0 / 141.2` [pcc:unverified] | `28.7` [pcc:unverified] | `186.0` [pcc:unverified] | `67.1` [pcc:unverified] | `1.33x / 2.40x` [pcc:unverified] |
| `16` | `5` | `5/5` [pcc:unverified] | `337.2 / 164.0` [pcc:unverified] | `29.2` [pcc:unverified] | `303.7` [pcc:unverified] | `89.4` [pcc:unverified] | `1.85x / 3.06x` [pcc:unverified] |
| `18` | `5` | `5/5` [pcc:unverified] | `374.6 / 183.2` [pcc:unverified] | `32.7` [pcc:unverified] | `786.3` [pcc:unverified] | `183.0` [pcc:unverified] | `4.37x / 5.63x` [pcc:unverified] |
| `20` | `5` | `5/5` [pcc:unverified] | `403.0 / 197.2` [pcc:unverified] | `35.8` [pcc:unverified] | `1,305.1` [pcc:unverified] | `260.0` [pcc:unverified] | `6.63x / 7.31x` [pcc:unverified] |
| `22` | `4` | `4/4` [pcc:unverified] | `442.8 / 217.2` [pcc:unverified] | `39.8` [pcc:unverified] | `4,111.8` [pcc:unverified] | `677.4` [pcc:unverified] | **`18.90x / 17.14x`** [pcc:unverified] |
| **Total / OLS** | **`24`** | **`24/24` (`100.0%`)** [pcc:unverified] | **`OLS = 0.0728`** [pcc:unverified] | `28.7..39.8` [pcc:unverified] | **`48/48` (`OLS = 0.5277`)** [pcc:unverified] | `67.1..677.4` [pcc:unverified] | **`> 17x` at `22b`** [pcc:unverified] |

---

## 4. Panel 3A & 3B: Cold `E(F_p)` Perfect-`HVZK` Zero-Leakage Wall & Cold Obstruction Probes

### Panel 3A — Exact `HVZK` Indistinguishability & Transcript-vs-`k` Independence (`28` Curves, `12..18b`)

Across `28` cold prime-order curves (`7` curves per bit width), `28,000/28,000` (`100.0%`) real unbiased Schnorr transcripts and `28,000/28,000` (`100.0%`) `k`-free `HVZK`-simulated transcripts (`R = [s]G - [c]Q`) verified `[s]G == R + [c]Q` [pcc:unverified]. Across all four transcript coordinates `(x(R), y(R), c, s)`, real and simulated transcripts are statistically indistinguishable (`0/28` curves exceeding `|Z| > 3.5`, global `max |Z| = 2.58`, pooled mean `AUC = 0.5008`), and real transcripts exhibit zero mutual information with secret key `k` (`0/28` curves exceeding `|Z| > 4.0`, global `max |Z| = 2.90`, pooled mean `AUC = 0.4987`, pooled mean Miller–Madow `MI_bc = 0.000858` bits) [pcc:unverified]:

| Bit Width `b` | Cold Curves | Real / Sim OK [pcc:unverified] | Mean `AUC(real vs sim)` | Max `|Z|` (Dist) | Mean `AUC(tr -> k)` | Mean `MI_bc` (bits) | Max `|Z|` (Leak) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `12` | `7` | `7,000 / 7,000` [pcc:unverified] | `0.5022` [pcc:unverified] | `1.61` [pcc:unverified] | `0.5023` [pcc:unverified] | `+0.00277` [pcc:unverified] | `1.81` [pcc:unverified] |
| `14` | `7` | `7,000 / 7,000` [pcc:unverified] | `0.5013` [pcc:unverified] | `2.30` [pcc:unverified] | `0.4910` [pcc:unverified] | `-0.00020` [pcc:unverified] | `2.90` [pcc:unverified] |
| `16` | `7` | `7,000 / 7,000` [pcc:unverified] | `0.4983` [pcc:unverified] | `2.41` [pcc:unverified] | `0.5038` [pcc:unverified] | `+0.00106` [pcc:unverified] | `2.18` [pcc:unverified] |
| `18` | `7` | `7,000 / 7,000` [pcc:unverified] | `0.5015` [pcc:unverified] | `2.58` [pcc:unverified] | `0.4978` [pcc:unverified] | `-0.00021` [pcc:unverified] | `1.71` [pcc:unverified] |
| **Pooled** | **`28`** | **`28,000 / 28,000`** [pcc:unverified] | **`0.5008` (`0/28` dist)** [pcc:unverified] | **`2.58 < 3.5`** [pcc:unverified] | **`0.4987` (`0/28` leak)** [pcc:unverified] | **`0.000858`** [pcc:unverified] | **`2.90 < 4.0`** [pcc:unverified] |

### Panel 3B — Cold Obstruction Probes (`28` Curves, `12..18b`)

1. **Unbiased-Nonce `LLL` (`d = 12`, uniform `r_i in [1, N-1]`):** **`0/28`** recoveries (`0.0%`) — removing the `t = 4` MSB bias eliminates the lattice short-vector gap completely [pcc:unverified].
2. **Passive Non-Repeating Transcript Algebra (`16` distinct-nonce transcripts per curve):** **`0/28`** curves broken — **`0/3,360`** pairwise Pointcheval–Stern quotients `(s_i - s_j)*(c_i - c_j)^{-1} mod N` hit `k`, and **`0/448`** zero-nonce ratios `s_i * c_i^{-1} mod N` hit `k`, reflecting the exact algebraic impossibility proved in Lean 4 (`r_i != r_j => k_est != k`) [pcc:unverified].
3. **`HVZK`-Self-Simulated `ROS` Linear Combinations (`ell = ceil(log2 N)` simulated transcripts per curve, zero signing oracle):** `28/28` linear-combination sums `(sum R_j, sum c_j, sum s_j)` verify algebraically, yet **`0/28`** match an independent pre-committed target challenge `H(R^*, m^*)` and **`0/28`** recover secret scalar `k`, confirming both oracle-dependence of `ROS` and zero key extraction [pcc:unverified].

---

## 5. Panel 4: E2E Head-to-Head Benchmarks (`W = 16` Negation Pollard Rho vs Schnorr Attack Arms)

On the `28` cold curves (`12..18b`, `4` targets per curve), `O(1)`-memory `W = 16` negation-map Pollard rho (`720 B` walk state, 1/16 doubling branch breaking negation short cycles) solved **`112/112` (`100.0%`)** cold targets with exact `O(sqrt(N))` scaling (`OLS = 0.5014 [0.4238, 0.5791]`), whereas every Schnorr side-condition attack yields `0/28` cold recoveries [pcc:unverified]:

| Bit Width `b` | Cold Curves | `W = 16` Rho OK [pcc:unverified] | Mean Rho EC Ops | Mean Rho Wall (`us`) | Walk RAM (`B`) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `12` | `7` | `28/28` [pcc:unverified] | `84.3` [pcc:unverified] | `42.9` [pcc:unverified] | `720` [pcc:unverified] |
| `14` | `7` | `28/28` [pcc:unverified] | `156.2` [pcc:unverified] | `61.0` [pcc:unverified] | `720` [pcc:unverified] |
| `16` | `7` | `28/28` [pcc:unverified] | `311.4` [pcc:unverified] | `95.0` [pcc:unverified] | `720` [pcc:unverified] |
| `18` | `7` | `28/28` [pcc:unverified] | `762.3` [pcc:unverified] | `178.3` [pcc:unverified] | `720` [pcc:unverified] |
| **Total / OLS** | **`28`** | **`112/112` (`100.0%`)** [pcc:unverified] | **`OLS = 0.5014 [0.4238, 0.5791]`** [pcc:unverified] | `42.9..178.3` [pcc:unverified] | **`720 B` (`O(1)`)** [pcc:unverified] |

---

## 6. Panel 5: Pure Core Lean 4 Formalization (`243` Constructive Theorems)

[`lean/SchnorrZeroKnowledgeForkingRosEcWall.lean`](./lean/SchnorrZeroKnowledgeForkingRosEcWall.lean) builds under `leanprover/lean4:v4.34.1` with zero external libraries (no Mathlib) in `1.936 s`, containing **`243` public constructive theorems**, **`0 sorry`**, no custom `axiom`, no `native_decide`, and verified across all `243/243` theorems to depend ONLY on standard axioms `[propext, Quot.sound]` (`0` `Classical.choice`) [pcc:unverified]:

- **Special Soundness & Affine Extraction:** `schnorr_special_soundness`, `schnorr_affine_nonce_extraction`, `schnorr_offset_nonce_extraction`, `schnorr_sequential_nonce_extraction`, `schnorr_multiplicative_nonce_extraction`, `schnorr_negated_nonce_extraction`.
- **Exact Perfect `HVZK` Bijection & Zero Leakage:** `schnorr_hvzk_exact_bijection`, `simToReal_left_inv`, `realToSim_left_inv`, `schnorr_real_eq_sim_via_bijection`, `schnorr_sim_eq_real_via_bijection`, `validTranscript_unique_real_preimage`, `validTranscript_unique_sim_preimage`, `single_transcript_compatible_with_unique_k`, `hvzk_transcript_space_cardinality`.
- **Non-Repeating Nonce Impossibility:** `schnorr_distinct_nonce_extractor_ne_k`, `schnorr_ps_extract_eq_k_iff_nonce_reuse`, `schnorr_nonzero_nonce_ratio_ne_k`, `schnorr_affine_mismatch_ne_k`, `passive_batch_compatible_with_every_key`.
- **Exact `ROS` Binary-Basis Forgery & `HNP` Lattice Identity:** `ros_binary_basis_challenge_identity`, `ros_binary_basis_forgery_identity`, `ros_forged_transcript_in_hvzk_image`, `hvzk_self_simulated_ros_sum_valid`, `hnp_scaled_congruence`, `hnp_t4_coordinate_bound`, `hnp_unbiased_breaks_bound`.
- **Concrete `secp256k1` / BIP-340 & Master Certification:** `secp256k1_G_on_curve` (zero axioms), `secp256k1_hvzk_exact_bijection`, `secp256k1_special_soundness`, `secp256k1_distinct_nonce_wall`, `secp256k1_ros_dim_256`, `secp256k1_pollard_rho_barrier_128bit` (zero axioms), and `prime_field_schnorr_zk_forking_ros_ec_wall_master`.

---

## 7. Scientific Conclusion

Schnorr / BIP-340 zero-knowledge proofs exhibit a sharp, formally certified security dichotomy [pcc:unverified]:
1. **Active / Side-Condition Breakage:** Reused or affine-correlated nonces collapse `k` in `O(1)` (`2,400/2,400`), `t = 4` MSB nonce leakage collapses `k` via Kannan-`LLL` `HNP` in `O(log N)` steps (`24/24`, `18.90x` ops / `17.14x` wall faster than `W = 16` Pollard rho at `22b`), and `ell = ceil(log2 N)` open concurrent signing sessions permit polynomial-time `ROS` forgery in `O(log2 N)` ops (`24/24`, `OLS = 0.0836`) [pcc:unverified].
2. **Cold Prime-Order `E(F_p)` Wall:** Because `realToSim` and `simToReal` form an exact bijection onto all `N^2` valid transcripts independent of `k`, fresh unbiased Schnorr transcripts and `k`-free `HVZK` self-simulations carry **zero bits of mutual information** about `k` (`0/28` curves distinguished, `0/28` curves leaking, `MI_bc = 0.0009` bits) and produce **zero** cold key recoveries (`0/28` unbiased `LLL`, `0/3,360` passive non-repeating quotients, `0/28` `HVZK`-`ROS`), leaving `O(sqrt(N))` Pollard rho (`OLS = 0.5014`, `2^{128}` on `secp256k1`) completely intact [pcc:unverified].
