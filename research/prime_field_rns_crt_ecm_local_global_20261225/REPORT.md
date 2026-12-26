# Wave 84B Report: Residue Number Systems (`RNS` / CRT), Lenstra `ECM`, and Why Multi-Modular Parallelism Breaks Factoring & `E(Z/MZ)` DLP Yet Preserves `Omega(sqrt(p))` on Prime-Field `E(F_p)` (`PRIME-CHINESE-REMAINDER-RNS-ECM-LOCAL-GLOBAL-EC-20261225`) `[pcc:unverified]`

- **Study ID:** `PRIME-CHINESE-REMAINDER-RNS-ECM-LOCAL-GLOBAL-EC-20261225` (`EXP-PRNS-001`)
- **Branch:** `research/prime-rns-crt-ecm-local-global-20261225` (based on `0f676a343`)
- **Bench Record:** `benchmarks/records/20261226T0950Z-prime-rns-crt-ecm-local-global.json` (`commit_dirty: false`, `wall_s: 2.335 s`, raw `benchmarks/20261225-prime-rns-crt-ecm-local-global/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/RnsCrtEcmLocalGlobalWall.lean`, `leanprover/lean4:v4.34.1`, `173` public theorems, `0 sorry`, `2.13 s` build, standard axioms `[propext, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 84B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative obstruction on prime-field `E(F_p)` ECDLP backed by two live sub-`sqrt(M)` composite positive controls and a `173`-theorem zero-sorry Lean 4 proof `[pcc:unverified]`.**

1. **Positive Control A (Lenstra `ECM` Factorization over `Z/MZ`, `24..44b`):** Zero-dep stage-1 Lenstra `ECM` recovers exact nontrivial factors (`q_1 * q_2 == M`) on **`24/24` (`100.0%`)** composite moduli (`12` balanced semiprimes and `12` smooth-factor targets) with OLS group-op slope **`0.1587 [0.0672, 0.2503]`** overall and **`0.2447 [0.1194, 0.3699]`** on balanced semiprimes—decisively below `0.35 << 0.50` versus **`0.4902 [0.4346, 0.5459]`** (`0.4894` balanced) for odd trial division—delivering **`2,280.1x`** mean ops speedup at `44b` (max **`3,622.2x`**) `[pcc:unverified]`.
2. **Positive Control B (Multi-Prime `E(Z/MZ)` CRT-Split DLP, `21..33b`):** Across **`24`** `3`-prime composite curves $E(\mathbb{Z}/M\mathbb{Z})$ ($M = q_1 q_2 q_3$), both CRT-split and unsplit `W = 16` rho verify **`24/24` (`100.0%`)** exact `[k_rec]G == Q mod M`. CRT splitting collapses the OLS group-op slope to **`0.1716 [0.0991, 0.2442]`** (matching theoretical $1/6 = 0.1667$, strictly `< 0.25 << 0.50`) versus **`0.4582 [0.3577, 0.5586]`** for unsplit `E(Z/MZ)` rho, delivering **`10.7x..840.8x`** live speedups (`386.3x` mean at the `[10, 11, 11]` tier) `[pcc:unverified]`.
3. **Prime-Field `E(F_p)` Rigidity & Non-Commutativity Wall (`28` Cold Curves, `12..18b`):** Running the identical Weierstrass `ECM` engine over prime fields (`148,244` group steps, `147,837` inversions) yields **exact `0`** nontrivial $\gcd(\text{denom}, p)$ splits (`100.0%` $\gcd \in \{1, p\}$). Reducing cold points modulo `10` auxiliary primes $q \in \{11, \dots, 43\}$ (`280` `(curve, q)` pairs) breaks the Weierstrass equation on **`26,805 / 28,000` (`95.73%` `> 90%`)** of naive reductions (theory `95.36%`). Even exact CRT-repaired curve lifts (`28,000/28,000` mod-$p$ and mod-$q$ valid local dlogs) leak zero information about $k \bmod N$: **`AUC = 0.4967`** (half-split) and **`0.5046`** (parity), **`MI_bc = 0.000000` bits** (`<= 0.0002`), and **`0/28`** multi-prime CRT reconstructions recover $k$ `[pcc:unverified]`.
4. **Exact `RNS` Representation Parity & Overhead (`112/112` Cold Solves):** Replacing native $\mathbb{F}_p$ arithmetic inside `W = 16` `<-1>`-rho with a `4`-prime Garner `RNS` basis `{1009, 1013, 1019, 1021}` verifies **`112/112` (`100.0%`)** solves at **`1.0000x` exact group-op parity** (`112/112` bit-identical walk trajectories, identical OLS slope **`0.5483 [0.4665, 0.6301]`**) while incurring **`39.96x` `fmul` overhead**, **`4.55x` `ops30` overhead**, and **`6.20x` wall-time overhead** `[pcc:unverified]`.
5. **Machine-Checked Core Lean 4 Proof (`173` Theorems, `0 sorry`):** `lean/RnsCrtEcmLocalGlobalWall.lean` certifies the 2- and 3-prime CRT ring isomorphisms, prime-field zero-divisor impossibility and `ECM` rigidity, $\bmod p$ wrap-around non-commutativity modulo any $q \nmid p$, the exact CRT-split complexity collapse, and `RNS` walk-collision invariance `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Live Zero-Dep Lenstra `ECM` (`24..44b`)

Stage-1 Lenstra `ECM` (`B1 in [30, 378]`, `max_curves = 100`) catches non-invertible Weierstrass denominators $1 < \gcd(z, M) < M$ on **`24/24` (`100.0%`)** composite moduli (`q_1 * q_2 == M` verified on every instance) `[pcc:unverified]`.

| Idx | Bits | Target Class | Composite `M` | Recovered `q_1` | Recovered `q_2` | `B1` | Curves | `ecm_ops` | `td_ops` | `TD / ECM` `[pcc:unverified]` |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `24b` | balanced | `12,561,587` | `2,729` | `4,603` | `30` | `1` | `31` | `1,365` | `44.0x` |
| `4` | `28b` | balanced | `196,992,017` | `8,101` | `24,317` | `50` | `2` | `198` | `4,051` | `20.5x` |
| `8` | `32b` | balanced | `3,727,269,731` | `42,557` | `87,583` | `83` | `1` | `118` | `21,279` | `180.3x` |
| `12` | `36b` | balanced | `49,836,403,651` | `138,239` | `360,509` | `137` | `5` | `1,385` | `69,120` | `49.9x` |
| `16` | `40b` | balanced | `959,417,530,583` | `543,791` | `1,764,313` | `228` | `2` | `738` | `271,896` | `368.4x` |
| `20` | `44b` | balanced | `9,111,957,981,019` | `2,059,133` | `4,425,143` | `378` | `1` | `500` | `1,029,567` | **`2,059.1x`** |
| `21` | `44b` | smooth-factor | `10,198,221,623,987` | `1,094,983` | `9,313,589` | `378` | `1` | `182` | `547,492` | **`3,008.2x`** |
| `22` | `44b` | balanced | `15,219,888,468,751` | `2,191,087` | `6,946,273` | `378` | `4` | `2,543` | `1,095,544` | **`430.8x`** |
| `23` | `44b` | smooth-factor | `10,316,247,093,487` | `1,064,927` | `9,687,281` | `378` | `1` | `147` | `532,464` | **`3,622.2x`** |

- **OLS Scaling (`n = 24`, `24..44b`):** `ecm_group_ops` slope **`0.1587 [0.0672, 0.2503]`** (`ecm_ops30` **`0.1588`**) vs `td_ops` **`0.4902 [0.4346, 0.5459]`**; on the `12` balanced semiprimes alone, `ECM` scales at **`0.2447 [0.1194, 0.3699]`** vs `TD` **`0.4894 [0.4771, 0.5018]`** ($R^2 = 0.9987$) `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: Multi-Prime `E(Z/MZ)` CRT-Split DLP (`21..33b`)

Across `24` composite curves $E(\mathbb{Z}/M\mathbb{Z})$ with $M = q_1 q_2 q_3$ and pairwise-coprime prime component orders $N_1, N_2, N_3$, both `crt_split_ezmz_control` and `unsplit_ezmz_rho` verify **`24/24` (`100.0%`)** exact `[k_rec]G == Q mod M` `[pcc:unverified]`.

| Prime Bit Tier | Mean $\log_2(M)$ | Mean `crt_ops` | Mean `unsplit_ops` | Mean Speedup `unsplit / CRT` `[pcc:unverified]` | Verified |
|---|---:|---:|---:|---:|---:|
| `[7, 7, 7]` | `19.90` | `37.5` | `2,055.2` | `54.6x` | `4/4` |
| `[7, 8, 8]` | `21.47` | `46.8` | `2,830.8` | `83.0x` | `4/4` |
| `[8, 8, 9]` | `23.52` | `68.8` | `6,815.2` | `116.4x` | `4/4` |
| `[9, 9, 9]` | `25.66` | `87.8` | `17,716.0` | `323.4x` | `4/4` |
| `[9, 10, 10]` | `27.62` | `109.2` | `32,449.2` | `319.1x` | `4/4` |
| `[10, 11, 11]` | `30.80` | `136.5` | `51,144.5` | **`386.3x`** (max **`840.8x`**) | `4/4` |

- **OLS Scaling (`n = 24`):** `crt_split_ezmz_control` group-op slope **`0.1716 [0.0991, 0.2442]`** (matching exact theoretical $1/6 = 0.1667$, strictly `< 0.25 << 0.50`) vs `unsplit_ezmz_rho` **`0.4582 [0.3577, 0.5586]`** (`0.50` inside 95% CI), speedups **`10.7x..840.8x`** `[pcc:unverified]`.

---

## 4. Panel 3 — Cold Prime-Field `E(F_p)` Zero-Divisor Rigidity & Aux-Modulus Wall (`28` Curves, `12..18b`)

### 4.1 Sub-Panel 3A: Zero-Divisor Rigidity on `E(F_p)`
- Sweeping `[100!]P mod p` across `28` primes $\times$ `32` random curve starts executes **`148,244`** group operations and **`147,837`** modular inversions with **exact `0`** nontrivial $\gcd(\text{denom}, p)$ splits (`100.0%` $\gcd \in \{1, p\}$), contrasting directly with `24/24` (`100.0%`) zero-divisor splits in Panel 1 `[pcc:unverified]`.

### 4.2 Sub-Panel 3B: Auxiliary-Modulus $q \ne p$ Non-Commutativity (`280` `(curve, q)` Pairs)
- **Naive Reduction `(x(Q) mod q, y(Q) mod q)`:** Across `28,000` cold points ($q \in \{11, 13, 17, 19, 23, 29, 31, 37, 41, 43\}$), **`26,805 / 28,000` (`95.73%`)** fail $y^2 \equiv x^3 + Ax + B \pmod q$, matching the uniform null $1 - \text{mean}(1/q) = 95.36\%$ `[pcc:unverified]`.
- **Exact CRT-Repaired Curve Lift:** Lifting $(A_{\text{lift}}, B_{\text{lift}}, G_{\text{lift}}, Q_{\text{lift}}) \in \mathbb{Z}^6$ so both $G_{\text{lift}}, Q_{\text{lift}}$ reduce exactly mod $p$ AND lie on $E_{\text{lift}}(\mathbb{F}_q)$ (`28,000/28,000` verified on-curve mod $p$ and mod $q$) yields exact local discrete logs $k_q$ that carry zero statistical signal about $k \bmod N$ `[pcc:unverified]`:
  - `ROC-AUC` ($k_q / \text{ord}(G_q) \to \mathbf{1}[k \ge N/2]$): **`0.496707`** (inside `[0.493, 0.507]`) `[pcc:unverified]`.
  - `ROC-AUC` ($k_q / \text{ord}(G_q) \to (k \bmod 2)$): **`0.504628`** (inside `[0.493, 0.507]`) `[pcc:unverified]`.
  - Bias-corrected mutual information: **`MI_bc(parity) = 0.000000` bits** (`MI_raw = 0.000012`), **`MI_bc(mod 4) = 0.000000` bits** (`MI_raw = 0.000040`) — strictly `<= 0.0002` bits `[pcc:unverified]`.
  - Multi-prime CRT recombination across all `10` auxiliary primes (`rns_crt_local_lift_probe`): **`0/28`** cold recoveries (`0.0%`) `[pcc:unverified]`.

---

## 5. Panel 4 — End-to-End Live Benchmarks (`112/112` Cold Prime-Field Solves)

| Arm | Instances | Verified | Group-Op OLS Slope `[95% CI]` | Relative Cost vs Native `F_p` Rho `[pcc:unverified]` |
|---|---:|---:|---:|---|
| **`crt_split_ezmz_control`** (composite `E(Z/MZ)`) | `24` | `24/24` | **`0.1716`** `[0.099, 0.244]` | `10.7x..840.8x` faster than unsplit `E(Z/MZ)` `[pcc:unverified]` |
| **`ecm_factorization_control`** (composite `Z/MZ`) | `24` | `24/24` | **`0.1587`** `[0.067, 0.250]` | `2,280.1x` fewer ops than TD at `44b` |
| **`pollard_rho_w16_neg_fp`** (cold prime `E(F_p)`) | `112` | **`112/112`** | **`0.5483`** `[0.467, 0.630]` | `1.0000x` baseline (`0.50` inside 95% CI) |
| **`rns_arith_rho_w16_fp`** (`4`-prime Garner RNS) | `112` | **`112/112`** | **`0.5483`** `[0.467, 0.630]` | **`1.0000x`** group ops, **`39.96x`** `fmul`, **`4.55x`** `ops30`, **`6.20x`** wall |
| **`rns_crt_local_lift_probe`** (cold `10`-prime CRT) | `28` | **`0/28`** | N/A (`0%` recovery) | Complete collapse due to $\bmod p$ wrap-around |

Per-bit-length Panel 4 parity across `12..18b` (`4` curves $\times$ `4` seeds = `16` solves per bit length): mean group ops grow from `66.9` (`12b`) to `754.5` (`18b`) with **identical** counts on `112/112` solves (`rns / fp = 1.000000`), while `4`-prime Garner `RNS` (`{1009, 1013, 1019, 1021}`, dynamic range `1.063e12 > 15 * (2^{18})^2`) pays `39.89x..39.99x` `fmul` overhead and `5.84x..6.81x` wall-time overhead (`0.215 ms` native vs `1.253 ms` RNS at `18b`) `[pcc:unverified]`.

---

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`173` Theorems, `0 sorry`)

File: `lean/RnsCrtEcmLocalGlobalWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `2.13 s` build, `173` public theorems, `0 sorry`, `#print axioms` strictly within `[propext, Quot.sound]`, and `rns_first_collision_step_parity` uses zero axioms) `[pcc:unverified]`.

Key machine-checked theorems:
- **Constructive Bézout & CRT Ring Isomorphism:** `extGcd_spec`, `exists_bezout_nat`, `crt_iff`, `crtReconstruct2_mod_left`, `crtReconstruct2_mod_right`, `crt_surjective`, `crt3_iff`, `crt3_surjective`, `crt_reconstruct2_roundtrip`, `crt_map2_unit_iff`, `crt_map3_unit_iff` `[pcc:unverified]`.
- **Prime-Field Zero-Divisor Impossibility & `ECM` Rigidity:** `euclid_lemma`, `prime_no_zero_divisors`, `ecm_gcd_prime_trivial`, `ecm_prime_no_nontrivial_gcd_split`, `prime_invertible_iff_mod_ne_zero`, `composite_has_zero_divisors`, `ecm_composite_gcd_extracts_factor`, `ecm_ring_splitting_dichotomy` `[pcc:unverified]`.
- **Mod-$p$ Wrap-Around Non-Commutativity:** `no_wrap_mod_commutes`, `wrap_around_breaks_mod_q` ($\neg(q \mid p) \land a,b < p \land p \le a+b \implies ((a+b)\bmod p)\bmod q \ne (a\bmod q + b\bmod q)\bmod q$), `wrap_around_iff_commutes_for_non_dvd`, `wrap_mul_coprime_quotient_breaks_distinct_primes`, `no_additive_hom_fp_to_fq`, `no_ring_hom_fp_to_fq`, `wrap_breaks_weierstrass_rhs`, `crt_lift_free_mod_q_residue` `[pcc:unverified]`.
- **Complexity Dichotomy & `RNS` Representation Invariance:** `crt_split_beats_product_two`, `crt_split_beats_product_three` ($(a+b+c)^2 < a^2 b^2 c^2$ for all $a,b,c \ge 2$), `prime_order_sqrt_floor`, `rnsEncode_four_injective`, `rns_basis_4prime_dynamic_range_exceeds_18b_sq`, `rns_walk_commutes_with_encode`, `rns_walk_collision_iff_fp_collision`, `rns_first_collision_step_parity`, `rns_garner_4channel_overhead_exact`, `prime_field_double_wall_summary` `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24/24` composites factored; `ECM` slope `< 0.35 << 0.50` vs `TD` `~0.50` | `24/24` exact; `ECM` `0.1587` (`0.2447` balanced) vs `TD` `0.4902` (`44b` `2,280x` ops) | **Confirmed** `[pcc:unverified]` |
| **P2** | `24/24` `E(Z/MZ)` verified; CRT slope `< 0.25 << 0.50`; `10x..500x+` speedup | `24/24` CRT + `24/24` unsplit; CRT `0.1716` vs unsplit `0.4582`; `10.7x..840.8x` | **Confirmed** `[pcc:unverified]` |
| **P3** | `> 100,000` prime-field `ECM` steps -> `0` nontrivial splits | `148,244` group ops (`147,837` inversions) -> `0` nontrivial splits | **Confirmed** `[pcc:unverified]` |
| **P4** | Naive mod-$q$ fail `> 90%`; CRT lift `AUC in [0.493, 0.507]`, `MI_bc <= 0.0002`, `0/28` rec | Naive fail `95.73%`; `AUC = 0.4967` / `0.5046`; `MI_bc = 0.000000` bits; `0/28` rec | **Confirmed** `[pcc:unverified]` |
| **P5** | `112/112` `RNS` vs native rho: `1.0000x` group-op parity, `> 3x` `fmul`, slope `~0.50` | `112/112` verified, `1.0000x` exact parity, `39.96x` `fmul` / `6.20x` wall, slope `0.5483` (`0.50` in 95% CI) | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 105` theorems, `0 sorry`, `< 15 s` build | `173` public theorems, `0 sorry`, `2.13 s` build, `[propext, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 8. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PRNS-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/RnsCrtEcmLocalGlobalWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0950Z-prime-rns-crt-ecm-local-global.json`, `benchmarks/20261225-prime-rns-crt-ecm-local-global/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave84b.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
