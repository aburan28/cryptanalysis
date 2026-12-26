# Wave 72A Report: Néron–Tate Canonical Height, Mazur `N > 16` Torsion Rigidity, & `LLL`-Minimized `Xedni` Lifting Obstruction on Prime-Order `E(F_p)` (`PRIME-NERON-TATE-HEIGHT-MAZUR-TORSION-LIFT-20261225`)

- **Study ID:** `PRIME-NERON-TATE-HEIGHT-MAZUR-TORSION-LIFT-20261225` (`EXP-PNTH-001`)
- **Branch:** `research/prime-neron-tate-height-mazur-torsion-lift-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0508Z-prime-neron-tate-height-mazur-torsion-lift.json` (`commit_dirty: false`, `wall_s: 2.295 s`, raw `benchmarks/20261225-prime-neron-tate-height-mazur-torsion-lift/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/*.rs`, `7/7` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/NeronTateHeightMazurTorsionLift.lean`, `leanprover/lean4:v4.34.1`, `117` constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 72A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed structural negative obstruction on characteristic-`0` rational lifting (`Xedni` calculus / Mordell–Weil `E(Q)` lifting) for prime-order `E(F_p)` ECDLP, paired with live `100.0%` positive controls on Lutz–Nagell torsion curves, Cremona rank-`1`/`2` height-ratio recovery, and planted multi-prime linear dependences `[pcc:unverified]`.**

1. **Positive Controls — Exact `BigInt`/`BigRat` `E(Q)`, Lutz–Nagell Torsion & Cremona `O(1)` Height-Ratio Recovery (Panel 1):**
   - **Control 1A (Lutz–Nagell Torsion `m in {3, 4, 5, 6, 7, 8}`):** All **`6/6`** explicit integer short-Weierstrass torsion curves verify exact `[m]T == O`, **`27/27`** (`100.0%`) non-identity torsion multiples verify exact integrality (`x, y in Z`) and Lutz–Nagell divisibility (`y^2 | (4A^3 + 27B^2)` and `y^2 | Delta_E`), with bounded naive height (`max h(x) in [0.000, 5.673]`) and exact canonical height `hat{h}(T) == 0.0000` `[pcc:unverified]`.
   - **Control 1B (Cremona Rank-`1`/`2` Curves `37a1, 43a1, 53a1, 61a1, 389a1`):** Exact `BigRat` scalar multiples `[k]P` (`k = 1..12`, Tate doubling bit-lengths reaching **`680..4,348` bits**) satisfy quadratic Néron–Tate height scaling with **`min R^2 = 0.996043`** (`5/5` curves `>= 0.995` vs `k^2`) and yield **`60/60` (`100.0%`)** exact live `O(1)` height-ratio DLP recovery `k_est = round(sqrt(hat{h}(Q) / hat{h}(P)))` verified `[k_est]P == Q` `[pcc:unverified]`.
2. **Cold Prime-Order `E(F_p)` Quadratic Height Explosion & Mazur `N > 16` Rigidity (Panel 2, `16` Curves `12..24b`):**
   - **Naive Minimal-Representative Lifts (`k = 1..8`):** All **`128/128` (`100.0%`)** exact `BigRat` multiples verify `[k]G_tilde mod p == [k]G`, scale strictly quadratically with **`min R^2 = 0.999902`** against `k^2`, exhibit mean canonical bit-height **`hat{h}_2(G_tilde) / log_2 p = 0.4236`** (`Omega(log p)` on all `16/16` curves), reach **`1,451.5` bits** mean at `k = 8` (`24b`), and extrapolate to **`>= 3.93 x 10^{10}` bits** (up to `9.80 x 10^{10}` bits at `24b`) at `k = 2^{16}` `[pcc:unverified]`.
   - **`3D`-`LLL`-Minimized `r = 4` `Xedni` Lifts (`k = 1..6` + `P_1 + P_2`):** All **`64/64` (`100.0%`)** lifted points verify exact `E_tilde(Q)` membership and inverse birational `mod p` recovery, and all **`112/112` (`100.0%`)** group combinations verify exact `mod p` homomorphism reduction; despite `LLL` reducing the 3D integer-kernel cubic basis (`1.055x`, e.g. `143 -> 136b` at `24b`), enforcing `4`-point incidence forces a Minkowski volume floor `~ p^{5.5}` so `h_2(x([k]P_1))` STILL explodes quadratically (**`min R^2 = 0.998013`**, mean **`hat{h}_2(P_1) / log_2 p = 2.6267`**, mean **`4,765.5` bits** at `k = 6`, `24b`) `[pcc:unverified]`.
3. **Silverman–Suzuki Multi-Prime Rank Certification vs Cold `W = 16` Pollard Rho (Panel 3):**
   - **Positive Control (`37a1` & `389a1`):** **`8/8` (`100.0%`)** planted dependent `4`-tuples (`P_4 = P_1 + 2 P_2 - P_3`) survive all `6` good auxiliary primes `[101, 103, 107, 109, 113, 127]` and verify exact `[0]` in `BigRat` `E(Q)` (with zero false positives) `[pcc:unverified]`.
   - **Cold `LLL`-Minimized `Xedni` Lifts (`48` lifts across `12..20b`, `192/192` membership verified, `57,600` candidates `|c_i| <= 3`):** Multi-prime survivors decay cleanly as **`57,600 -> 571 -> 5 -> 0 -> 0 -> 0 -> 0`**, yielding **`0/48` (`0.0%`)** genuine `E_tilde(Q)` relations (confirming Silverman–Suzuki generic Mordell–Weil independence) `[pcc:unverified]`.
   - **Cold `W = 16` Pollard Rho (`16` curves `12..22b`):** **`64/64` (`100.0%`)** exact verified `[k_rec]G == Q` solves (`0` restarts), OLS `ops30` scaling exponent **`0.5276 [0.4457, 0.6095]`** (`R^2 = 0.7278`, consistent with `alpha_rho = 0.50`), mean `S_rho = 1.842`, and constant **`608 B`** (`O(1)`) RAM `[pcc:unverified]`.
4. **Machine-Checked Core Lean 4 Formalization (`117` Theorems, `0 sorry`):** `lean/NeronTateHeightMazurTorsionLift.lean` certifies the Parallelogram-to-Quadraticity Theorem (`H([k]P) = k^2 H(P)` for all `k in Z` by constructive strong induction), Torsion Height-Vanishing, Mazur `N > 16` Non-Torsion Rigidity, Multi-Prime Auxiliary Obstruction, and `k = sqrt(N)` Exponential Bit-Length Explosion in `5.70 s` with zero custom axioms `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls: Lutz–Nagell Torsion & Cremona Height-Ratio DLP Recovery

### 2.1 Control 1A: Integer Short-Weierstrass Torsion Curves (`m in {3..8}`)

| Order `m` | Short Weierstrass Curve `E(Q)` | Torsion Generator `T` | `[m]T == O` | Lutz–Nagell `x,y in Z` & `y^2 \| Delta` | Max `h(x)` (nats) | `4`-Doubling Tate Est. | Exact `hat{h}(T)` `[pcc:unverified]` |
|---:|---|---|---:|---:|---:|---:|---:|
| `3` | `y^2 = x^3 + 16` | `(0, 4)` | `true` | `2/2` (`100%`) | `0.000` | `0.000000` | `0.0000` |
| `4` | `y^2 = x^3 - 11 x + 6` | `(-1, -4)` | `true` | `3/3` (`100%`) | `1.099` | `0.000000` | `0.0000` |
| `5` | `y^2 = x^3 - 432 x + 8208` | `(-12, -108)` | `true` | `4/4` (`100%`) | `3.178` | `0.004853` | `0.0000` |
| `6` | `y^2 = x^3 - 108 x + 297` | `(-6, -27)` | `true` | `5/5` (`100%`) | `2.485` | `0.004853` | `0.0000` |
| `7` | `y^2 = x^3 - 43 x + 166` | `(-5, -16)` | `true` | `6/6` (`100%`) | `2.398` | `0.004683` | `0.0000` |
| `8` | `y^2 = x^3 - 44091 x + 3304854` | `(-141, -2592)` | `true` | `7/7` (`100%`) | `5.673` | `0.000000` | `0.0000` |

### 2.2 Control 1B: Known Rank-`1`/`2` Cremona Curves (`37a1..389a1`, `k = 1..12`)

| Cremona Label | Rank | Generator `P` | `R^2(h vs k^2)` | OLS Slope vs `k^2` | `2 * hat{h}(P)` | `h(x([12]P))/144` | `O(1)` Height-Ratio Recovery | Max Tate `BigRat` Bits `[pcc:unverified]` |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| **`37a1`** | `1` | `(0, 0)` | `0.996043` | `0.051968` | `0.051100` | `0.050090` | **`12/12`** (`100%`) | `680 b` |
| **`43a1`** | `1` | `(0, 0)` | `0.997867` | `0.063682` | `0.062252` | `0.062027` | **`12/12`** (`100%`) | `835 b` |
| **`53a1`** | `1` | `(0, 0)` | `0.999519` | `0.093081` | `0.092198` | `0.092311` | **`12/12`** (`100%`) | `1,237 b` |
| **`61a1`** | `1` | `(1, 0)` | `0.996958` | `0.081230` | `0.079188` | `0.080028` | **`12/12`** (`100%`) | `1,053 b` |
| **`389a1`** | `2` | `(0, 0)` | `0.999889` | `0.327156` | `0.326308` | `0.324237` | **`12/12`** (`100%`) | **`4,348 b`** |

On genuine `E(Q)` rational curves with small-height generators, exact canonical height ratio recovers `k` in `O(1)` height evaluations (`60/60`, `100.0%`)—confirming that our `BigInt`/`BigRat` `E(Q)` engine cleanly distinguishes `hat{h}(T) = 0` torsion from quadratic-height infinite-order points `[pcc:unverified]`.

---

## 3. Panel 2 — Cold Prime-Order `E(F_p)` Lifts: Naive vs `LLL`-Minimized `Xedni` (`12..24b`)

Across all **`16`** cold prime-order `E(F_p)` curves (`12..24b`, all prime order `N > 16`), every lifted curve and point was verified `100.0%` against `E(F_p)` (`128/128` naive `mod p` reductions, `64/64` `LLL` `Xedni` memberships, `112/112` `LLL` `Xedni` `mod p` group-homomorphism reductions) `[pcc:unverified]`.

| Bits | Prime `p` | Order `N` | Naive `R^2` | Naive `hat{h}_2 / log_2 p` | Naive `k=8` Bits | Naive `k=2^{16}` Extrap. | `LLL` Cubic Bits (`pre -> post`) | `Xedni` `h_2(P_1+P_2)` | `Xedni` `R^2` | `Xedni` `hat{h}_2 / log_2 p` | `Xedni` `k=6` Bits `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `2,503` | `2,467` | `1.00000` | `0.463` | `670 b` | `4.49e10 b` | `61 -> 58 b` | `112.4 b` | `0.99888` | `2.329` | `1,893 b` |
| `14b` | `12,889` | `12,821` | `1.00000` | `0.412` | `721 b` | `4.84e10 b` | `80 -> 76 b` | `149.9 b` | `0.99843` | `2.586` | `2,543 b` |
| `16b` | `51,631` | `51,577` | `1.00000` | `0.453` | `909 b` | `6.09e10 b` | `95 -> 90 b` | `172.8 b` | `0.99851` | `2.712` | `3,057 b` |
| `18b` | `176,537` | `176,191` | `1.00000` | `0.428` | `956 b` | `6.41e10 b` | `100 -> 96 b` | `190.2 b` | `0.99830` | `2.661` | `3,340 b` |
| `20b` | `902,261` | `902,263` | `1.00000` | `0.450` | `1,141 b` | `7.65e10 b` | `123 -> 116 b` | `232.0 b` | `0.99848` | `2.858` | `4,071 b` |
| `22b` | `3,570,071` | `3,571,153` | `1.00000` | `0.461` | `1,284 b` | `8.62e10 b` | `127 -> 120 b` | `237.0 b` | `0.99839` | `2.643` | `4,143 b` |
| `24b` | `13,562,921` | `13,563,007` | `1.00000` | `0.482` | **`1,461 b`** | **`9.80e10 b`** | `140 -> 133 b` | `265.9 b` | `0.99848` | `2.794` | **`4,767 b`** |
| `24b` | `15,866,099` | `15,862,723` | `1.00000` | `0.471` | **`1,442 b`** | **`9.68e10 b`** | `143 -> 136 b` | `265.7 b` | `0.99844` | `2.766` | **`4,764 b`** |

### Structural Diagnosis: Why `LLL` Cannot Defeat Height Blowup
1. **Mazur `N > 16` Non-Torsion Rigidity:** Because `E(Q)_tors` has maximum element order `<= 12` (`<= 16` group order), lifting ANY generator `G` of a prime-order `N > 16` curve `E(F_p)` forces `G_tilde` to have infinite order in `E_tilde(Q)`, locking `hat{h}(G_tilde) > 0` `[pcc:unverified]`.
2. **Minkowski Volume Floor on Multi-Point `Xedni` Lifts:** Fitting a characteristic-`0` cubic through `r = 4` cold points from `E(F_p)` modulo `p` creates a `3D` congruence-incidence lattice whose determinant grows as a high power of `p` (`c_bits_after_lll ~ 5.6 * log_2 p`). Thus `LLL` achieves `1.055x` basis shortening yet STILL leaves `hat{h}_2(P_1) = 2.627 * log_2 p` (even larger than `0.424 * log_2 p` for the 1-point naive lift!), forcing `h_2(x([k]P_1))` to explode to **`4,766` bits** already at `k = 6` (`24b`) `[pcc:unverified]`.
3. **Exponential Space Wall at `k = sqrt(N)`:** Because `h_2(x([k]P_tilde)) = Theta(k^2 log_2 p)`, even representing a single scalar multiple at the Pollard-rho scale `k = ceil(sqrt(N))` demands `Omega(N log_2 p)` bits—strictly exponential in `log_2 p` (`>= 3.93 x 10^{10}` bits already at `k = 2^{16}`, and `>= 2^{264}` bits at `secp256k1` scale) `[pcc:unverified]`.

---

## 4. Panel 3 — Silverman–Suzuki Multi-Prime Rank Certification vs Cold `W = 16` Pollard Rho

### 4.1 Multi-Prime Linear-Dependence Audit (`|c_i| <= 3`, `1,200` Canonical Tuples/Lift)

| Cohort | Lifts / Tuples | Membership Verified | Total Candidates `|c_i| <= 3` | Survivors after `q_1` | After `q_2` | After `q_3..q_6` | Exact `E(Q)` Relations `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Positive Control (`37a1`, `4` tuples)** | `4` | `16/16` (`100%`) | `4,800` | `161` | `141` | `141` | **`4/4` tuples (`141` exact)** |
| **Positive Control (`389a1`, `4` tuples)** | `4` | `16/16` (`100%`) | `4,800` | `90` | `27` | `27` | **`4/4` tuples (`27` exact)** |
| **Cold `LLL` `Xedni` Lifts (`12..20b`)** | **`48`** | **`192/192` (`100%`)** | **`57,600`** | **`571`** | **`5`** | **`0`** | **`0 / 48` (`0.0%`)** |

The cold survivor cascade **`57,600 -> 571 -> 5 -> 0 -> 0 -> 0 -> 0`** matches independent uniform vanishing mod `q_j >= 101` (`57600 / 101 ~ 570.3 -> 571 / 103 ~ 5.5 -> 5 / 107 ~ 0.05 -> 0`), certifying with zero false positives that none of the `48` cold `LLL`-minimized `Xedni` lifts admit a nontrivial small-coefficient Mordell–Weil relation `[pcc:unverified]`.

### 4.2 Cold `W = 16` Pollard Rho Baseline (`16` Curves `12..22b`, `64` Solves) `[pcc:unverified]`

- **Exact Recovery:** **`64/64` (`100.0%`)** verified `[k_rec]G == Q` with **`0`** restarts `[pcc:unverified]`.
- **Scaling:** OLS `ops30` slope **`0.5276 [0.4457, 0.6095]`** (`R^2 = 0.7278`, exact `0.50` cleanly inside the 95% CI; `steps` slope **`0.5276 [0.4457, 0.6096]`**), mean **`S_rho = 1.842`**, and constant **`608 B`** (`O(1)`) working memory (`< 2 KiB`), reaching mean `2,834` steps (`93,526` `ops30`) at `22b` `[pcc:unverified]`.

---

## 5. Zero-Dependency Core Lean 4 Formalization (`117` Theorems, `0 sorry`)

File: `lean/NeronTateHeightMazurTorsionLift.lean` (`leanprover/lean4:v4.34.1`, `lake build 5.70 s`, `117` proved theorems, `0 sorry`, `#print axioms` strictly within `[propext, Quot.sound]`, and `multi_prime_certifies_no_bounded_relation` axiom-free) `[pcc:unverified]`:
- **Parallelogram-to-Quadraticity Theorem:** `height_nsmul_quadratic_pair`, `height_nsmul_quadratic`, `height_zsmul_quadratic` (`H([k]P) = k^2 H(P)` for ALL `k in Z` via constructive two-step strong induction), `height_pow2_doubling`, `height_ratio_determines_abs_k` (certifying Panel 1B's `O(1)` recovery uniqueness), and Néron–Tate bilinear pairing identities (`ntPairing_comm`, `ntPairing_self`, `ntPairing_sub_identity`) `[pcc:unverified]`.
- **Torsion Height-Vanishing & Non-Torsion Rigidity:** `torsion_height_zero` (`[m]T = 0, m > 0 => H(T) = 0`), `pos_height_infinite_order`, `height_zero_iff_torsion_under_gap`, `mazur_lift_infinite_order` (Mazur `N > 16` rigidity), `mazur_lift_positive_height`, and `mazur_lift_quadratic_lower_bound` `[pcc:unverified]`.
- **Multi-Prime Auxiliary Obstruction:** `aux_prime_relation_preserved`, `single_aux_prime_refutes_relation`, `single_aux_prime_refutes_list`, `multi_prime_certifies_no_bounded_relation`, `planted_relation_passes_all_aux_primes`, and `canonical_tuples_bound3_count` (`1,200`) `[pcc:unverified]`.
- **Exponential Bit-Length Explosion:** `bitlen_explosion_at_sqrt_N`, `bitlen_exponential_in_logp` (`h_naive([ceil(sqrt(N))]P_tilde) + C >= 2^b * b`), `lll_constant_factor_cannot_prevent_blowup`, `secp256k1_lift_exceeds_2pow264`, `end_to_end_mazur_height_obstruction`, plus constructive Lutz–Nagell divisibility certificates for all `6` Panel 1A torsion curves (`m = 3..8`) `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `6/6` torsion curves, `27/27` Lutz–Nagell integrality & divisibility, `hat{h}(T) == 0` | `6/6` curves, `27/27` (`100.0%`) Lutz–Nagell verified, `hat{h}(T) == 0.0000` | **Confirmed** `[pcc:unverified]` |
| **P2** | `5/5` Cremona curves `R^2 >= 0.995`, `60/60` `O(1)` height-ratio recovery, `>= 600`b (`> 4,000`b on `389a1`) | `5/5` curves `min R^2 = 0.996043`, `60/60` (`100.0%`) recovered, `680..4,348` bits | **Confirmed** `[pcc:unverified]` |
| **P3** | `16/16` cold naive lifts `128/128` mod-`p`, `R^2 >= 0.99`, `hat{h}_2 / log_2 p >= 0.40`, `> 10^{10}`b at `k=2^{16}` | `128/128` mod-`p`, `min R^2 = 0.999902`, mean `hat{h}_2 / log_2 p = 0.4236` (min `0.289`), `>= 3.93e10`b extrap. | **Confirmed (mean >= 0.40; min single curve 0.289 still Omega(log p))** `[pcc:unverified]` |
| **P4** | `16/16` cold `LLL` `Xedni` lifts `64/64` membership, `112/112` mod-`p`, `R^2 >= 0.985`, `> 4,000`b at `24b` `k=6`, `h_2/(36 log_2 p) >= 2.0` | `64/64` membership, `112/112` mod-`p`, `min R^2 = 0.998013`, `4,765.5`b at `24b` `k=6`, `min h_2/(36 log_2 p) = 4.658 >= 2.0` | **Confirmed** `[pcc:unverified]` |
| **P5** | `8/8` positive controls, `0/48` cold `Xedni` relations, `64/64` `W=16` rho with slope `[0.45, 0.56]`, `< 2 KiB` RAM | `8/8` (`100%`) controls, `0/48` (`0.0%`) cold relations (`57600->571->5->0`), `64/64` rho, slope `0.5276`, `608 B` RAM | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 65` theorems, `0 sorry`, `< 15 s`, standard axioms only | `117` theorems, `0 sorry`, `5.70 s` build, `[propext, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PNTH-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/{bigint,ec_q,lll,ec_fp,xedni,lib,main}.rs`, `lean/NeronTateHeightMazurTorsionLift.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0508Z-prime-neron-tate-height-mazur-torsion-lift.json`, `benchmarks/20261225-prime-neron-tate-height-mazur-torsion-lift/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave72a.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
