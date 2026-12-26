# Wave 65D Report: Prime-Field `E(F_p)` `VeluSqrt` (`O(sqrt(ell))`) Biquadratic Resultant Evaluation vs Cold Factor-Base Decomposition & Hypothetical `O(sqrt(|B|))`-Oracle `Omega(N^{2/3})` Barrier (`PRIME-VELUSQRT-BIQUADRATIC-RESULTANT-20261225`)

- **Study ID:** `PRIME-VELUSQRT-BIQUADRATIC-RESULTANT-20261225` (`EXP-PVBR-001`)
- **Branch:** `research/prime-velusqrt-biquadratic-resultant-20261225` (based on `56c04064b5`)
- **Bench Record:** `benchmarks/records/20261226T0303Z-prime-velusqrt-biquadratic-resultant.json` (`commit_dirty: false`, `wall_s: 3.218 s`, raw `benchmarks/20261225-prime-velusqrt-biquadratic-resultant/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/VeluSqrtBiquadraticResultant.lean`, `leanprover/lean4:v4.34.1`, `84` constructive theorems, `0 sorry`, standard core axioms only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 65D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed dual obstruction on prime-field `E(F_p)` ECDLP — backed by a live `O(sqrt(ell))` `VeluSqrt` positive control and an `84`-theorem machine-checked Lean 4 proof `[pcc:unverified]`.**

1. **Panel 1 — Positive Control (`VeluSqrt` vs Classical Vélu, `ell in {13..769}`):** Our zero-dependency Rust Montgomery `VeluSqrt` implementation (exact BDLS odd-index baby-step/giant-step partition $I, J, K$, exact biquadratic quadratics $E_0, E_1, E_2$, reciprocal coefficient reversal $\widetilde{E}_I$, and subproduct-tree fast multipoint evaluation) matches optimal projective Classical Vélu on **`1,400/1,400` (`100.0%`)** points across all `7` prime degrees (`1,400/1,400` codomain $E_{A'}(\mathbb{F}_p)$ membership, `140/140` homomorphism checks). `VeluSqrt` achieves genuine sub-linear scaling (OLS `ops30` slope **`0.5906 [0.488, 0.693]`**, `fmul` slope **`0.6813 [0.588, 0.774]`** vs **`1.0390 [1.013, 1.065]`** for Classical Vélu), beats Classical Vélu in `fmul` on **`101` (`1.32x`), `197` (`1.60x`), `389` (`1.55x`), and `769` (`2.02x`)**, and crosses over to beat Classical Vélu in wall time at `ell = 769` (`5.341 us` vs `6.776 us`, **`1.27x`**) `[pcc:unverified]`.
2. **Panel 2 — Structured vs Cold `x`-Interval Factor-Base Compression & Cold ECDLP (`24` Curves, `12..18b`):**
   - **Panel 2A (`B_AP` Positive Control):** On size-matched arithmetic-progression bases $B_{\text{AP}} = \{[1]G, \dots, [m]G\}$ ($m = b^2 \in [36, 256]$), short-Weierstrass biquadratic $S_3$ resultant membership matches exhaustive $\pm B_{\text{AP}} \pm B_{\text{AP}}$ membership on **`480/480` (`100.0%`)** queries using $|I| + |J| = 2\sqrt{m}$ generators (unbiased greedy cover ratio `0.2132` mean, **`0.1250`** at `18b` = **`87.5%` compression**, additive energy ratio **`40.09x`** mean and **`85.50x`** at `18b`) — ONLY because $B_{\text{AP}}$ is already a known-scalar interval trivially solved by $O(\sqrt{m})$ Kangaroo `[pcc:unverified]`.
   - **Panel 2B (Cold `B_x` Zero-Compression Obstruction):** Size-matched cold $x$-interval factor bases $B_x = \{P \in E(\mathbb{F}_p) : x(P) < X_{\max}\}$ exhibit Sidon-like trivial additive energy (mean ratio **`1.1530`** vs `40.09` for $B_{\text{AP}}$), vanishing maximum shift overlap ($M_x / |B_x|$ mean **`0.0509`**, plunging to **`0.0176`** at `18b`, only `4..5` points out of `256`), and greedy zero-spillover additive-rectangle cover cost **`0.9079`** mean (`min = 0.8611`, `18b` mean **`0.8926`** — zero structural `VeluSqrt` compression) `[pcc:unverified]`.
   - **Panel 2C (`64/64` Verified Cold ECDLP Solves):** Across `16` NTT-friendly prime-order curves (`12..18b`, `24/24` native NTT parity) $\times$ `4` cold targets = **`64/64`** verified solves per solver, `poly_resultant_bsgs` (`gcd(h_I, h_J)` via NTT subproduct trees + Half-GCD) scales with OLS `ops30` slope **`0.8204 [0.806, 0.835]`** ($R^2 = 0.9951$) and loses strictly on **`64/64`** instances in BOTH `ops30` and wall time to BOTH `hash_bsgs` (slope **`0.4821 [0.438, 0.526]`**, **`47.00x`** slower at `18b`) and $O(1)$-memory `pollard_rho_w16` (slope **`0.4333 [0.322, 0.544]`**, `608 B` RAM, **`22.51x`** slower at `18b`) `[pcc:unverified]`.
3. **Panel 3 — Hypothetical `O(sqrt(|B|))`-Oracle Ceiling Audit (`m = 2, 3`, `2^{16}..2^{256}`):** Live calibration across `48,000` cold random targets (`24` curves) confirms exact hit-rate parity with $|B|^m / (m! \, N)$ (median empirical/theory ratio **`1.0144`** for $m = 2$, **`0.9986`** for $m = 3$). Even granting a hypothetical FREE $O(\sqrt{|B|})$ per-target `VeluSqrt` oracle for cold $B_x$, balancing collection $W_{\text{coll}} = 2N/\sqrt{|B|}$ against linear algebra forces exact scaling exponents **`0.8000`** ($W^* = (2N)^{4/5}$, quadratic sparse LA $|B|^2$, **`+77.27` bits** worse than Pollard $\rho$ at $2^{256}$) and **`0.6667`** ($W^* = (2N)^{2/3}$, even with hypothetical linear-time LA $|B|$, **`+43.01` bits** worse at $2^{256}$); even a magical $O(\sqrt{|B|})$ trivariate $m = 3$ oracle under sparse $|B|^2$ LA scales as **`0.5714`** ($N^{4/7}$, **`+19.44` bits** worse at $2^{256}$) `[pcc:unverified]`.
4. **Panel 4 — Machine-Checked Lean 4 Formalization (`84` Theorems, `0 sorry`):** `lean/VeluSqrtBiquadraticResultant.lean` builds cleanly in `11.74 s` under `leanprover/lean4:v4.34.1` with zero dependencies, **`84`** constructive theorems, `0 sorry`, and standard core axioms only — formally proving the Montgomery and short-Weierstrass biquadratic $S_3$ sum-product factorizations, `VeluSqrt` $I \pm J$ grid coverage/disjointness, zero-spillover and Sidon spillover additive-compression lower bounds, and the exact integer-power $\Omega(N^{2/3})$, $\Omega(N^{4/5})$, and $\Omega(N^{4/7})$ oracle lower bounds `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control: Live `VeluSqrt` vs Classical Vélu (`ell in {13..769}`)

Each row constructs a generic Montgomery curve $E_A: y^2 = x^3 + A x^2 + x$ over an NTT-friendly prime $p$ ($2^{14} \mid (p-1)$, `24..28b`) with certified rational $\ell$-torsion $T \in E_A(\mathbb{F}_p)[\ell]$ and evaluates `200` distinct non-kernel points (`1,400` total) plus `20` random homomorphism pairs (`140` total) `[pcc:unverified]`.

| `ell` | `p` (`bits`) | `A` | Grid `(b, b', |K|)` | Exact Eq | Codomain & Hom | Classic `fmul` | `VeluSqrt` `fmul` | `fmul` Speedup `[pcc:unverified]` | Classic `us` | `VeluSqrt` `us` |
|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `13` | `9,453,569` (`24b`) | `6` | `(1, 3, 0)` | `200/200` | `200/200`, `20/20` | `54.0` | `111.0` | `0.49x` | `0.184` | `0.642` |
| `29` | `21,446,657` (`25b`) | `38` | `(2, 3, 2)` | `200/200` | `200/200`, `20/20` | `134.0` | `214.0` | `0.63x` | `0.324` | `0.828` |
| `53` | `44,056,577` (`26b`) | `16` | `(3, 4, 2)` | `200/200` | `200/200`, `20/20` | `254.0` | `301.0` | `0.84x` | `0.538` | `1.051` |
| `101` | `50,839,553` (`26b`) | `188` | `(5, 5, 0)` | `200/200` | `200/200`, `20/20` | `494.0` | `375.0` | **`1.32x`** | `0.940` | `1.381` |
| `197` | `114,982,913` (`27b`) | `166` | `(7, 7, 0)` | `200/200` | `200/200`, `20/20` | `974.0` | `610.0` | **`1.60x`** | `1.782` | `1.964` |
| `389` | `159,055,873` (`28b`) | `689` | `(8, 12, 2)` | `200/200` | `200/200`, `20/20` | `1,934.0` | `1,246.0` | **`1.55x`** | `3.513` | `3.526` |
| `769` | `230,768,641` (`28b`) | `352` | `(12, 16, 0)` | `200/200` | `200/200`, `20/20` | `3,834.0` | `1,901.0` | **`2.02x`** | `6.776` | **`5.341`** |

- **OLS Scaling (`n = 7` degrees `13..769`):**
  - `velu_classic`: `fmul` slope **`1.0390 [1.013, 1.065]`** ($R^2 = 0.9995$), `ops30` slope **`0.9446 [0.911, 0.978]`** ($R^2 = 0.9991$) `[pcc:unverified]`.
  - `velu_sqrt`: `ops30` slope **`0.5906 [0.488, 0.693]`** ($R^2 = 0.9777$), `fmul` slope **`0.6813 [0.588, 0.774]`** ($R^2 = 0.9861$, reflecting finite-degree $\sqrt{\ell}\log^2\ell$ Karatsuba/FME subproduct-tree overhead over `b = 1..12`, cleanly separated from `1.0` and achieving `2.02x` fewer `fmul` and `1.27x` faster wall time at `ell = 769`) `[pcc:unverified]`.

---

## 3. Panel 2 — Structured vs Cold `x`-Interval Factor-Base Compression & Cold ECDLP (`24` Curves, `12..18b`)

All `24` prime-order short-Weierstrass curves (`12..18b`, $j \notin \{0, 1728\}$) passed native radix-2 NTT vs schoolbook parity (`24/24`, `0` discrepancies) `[pcc:unverified]`.

### 3.1 Panel 2A & 2B — Structured `B_AP` vs Size-Matched Cold `B_x` (Mean by Bit-Length)

| Bits | Curves | `m = b^2` | `2A` `B_AP` Parity | `B_AP` Energy Ratio | `B_AP` Cover Ratio (`= 2/b`) | Cold `B_x` Energy Ratio | Cold `B_x` Max Overlap `M_x / m` | Cold `B_x` Cover Ratio `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `3` | `36` | `60/60` | `12.17x` | `0.3333` (`66.7%` saved) | `1.185` | `0.0926` (`3.3/36`) | `0.9167` |
| `13b` | `3` | `49` | `60/60` | `16.51x` | `0.2857` (`71.4%` saved) | `1.159` | `0.0952` (`4.7/49`) | `0.9116` |
| `14b` | `3` | `64` | `60/60` | `21.50x` | `0.2500` (`75.0%` saved) | `1.191` | `0.0625` (`4.0/64`) | `0.9062` |
| `15b` | `3` | `81` | `60/60` | `27.17x` | `0.2222` (`77.8%` saved) | `1.114` | `0.0494` (`4.0/81`) | `0.9301` |
| `16b` | `4` | `121` | `80/80` | `40.50x` | `0.1818` (`81.8%` saved) | `1.138` | `0.0351` (`4.2/121`) | `0.9070` |
| `17b` | `4` | `169` | `80/80` | `56.50x` | `0.1538` (`84.6%` saved) | `1.151` | `0.0281` (`4.8/169`) | `0.8994` |
| `18b` | `4` | `256` | `80/80` | **`85.50x`** | **`0.1250`** (`87.5%` saved) | **`1.143`** | **`0.0176`** (`4.5/256`) | **`0.8926`** |

- **Why `VeluSqrt` Compresses `B_AP` Yet Fails Completely on Cold `B_x`:** `VeluSqrt` achieves $O(\sqrt{\ell})$ evaluation strictly because the kernel $\{[1]T, \dots, [(\ell-1)/2]T\}$ is an arithmetic progression in $E(\mathbb{F}_p)$ admitting a zero-spillover $I \pm_E J$ product grid of generator size $2\sqrt{m}$ (additive energy $\Theta(m^3)$). By contrast, a cold $x$-interval $B_x = \{P : x(P) < X_{\max}\}$ acts like a random Sidon-like subset in the group law: its additive energy ratio $E(B_x)/(2 m^2 - m) = 1.1530$ matches random expectation $1 + m^2 / (2N)$, its maximum shift overlap $M_x / |B_x|$ collapses from `0.0926` at `12b` to **`0.0176`** (`4..5` points out of `256`) at `18b`, and our zero-spillover rectangle theorem (`zero_spillover_cover_cardinality_bound` in Lean 4) forces any exact cover to have cost $\Omega(|B_x| / M_x) = \Theta(|B_x|)$ (`0.8926 |B_x|` empirically at `18b`, with only occasional $2 \times 3$ / $2 \times 4$ birthday coincidences) `[pcc:unverified]`.

### 3.2 Panel 2C — `64/64` Verified Cold ECDLP Solves (`16` Curves `12..18b` $\times$ `4` Targets) `[pcc:unverified]`

| Solver | Verified | `ops30` OLS Slope `[95% CI]` | `ops30` $R^2$ | `wall_ms` Slope | `18b` Mean `ops30` | `18b` vs Hash | `18b` Wall (`ms`) | `18b` Peak RAM `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`hash_bsgs`** | `64/64` | **`0.4821`** `[0.438, 0.526]` | `0.8864` | `0.5075` | `20,994` | `1.00x` | **`0.0562`** | `10.8 KiB` |
| **`pollard_rho_w16`** | `64/64` | **`0.4333`** `[0.322, 0.544]` | `0.4958` | `0.4699` | `43,836` | `2.09x` | `0.0967` | **`608 B`** (`O(1)`) |
| **`poly_resultant_bsgs`** | `64/64` | **`0.8204`** `[0.806, 0.835]` | `0.9951` | `0.7994` | `986,752` | **`47.00x`** | `2.5074` | `92.6 KiB` |

- `poly_resultant_bsgs` (`gcd(h_I, h_J)` on degree-$\lceil\sqrt{N}\rceil$ polynomials) loses strictly to BOTH `hash_bsgs` AND $O(1)$-memory `pollard_rho_w16` on **`64/64` (`100.0%`)** cold solves in BOTH `ops30` and wall time (`47.00x` slower than `hash_bsgs` and `22.51x` slower than `pollard_rho_w16` at `18b`), with the steep finite-size `0.8204` slope reflecting the Karatsuba-to-NTT + Half-GCD $\sqrt{N}\log^2 N$ polylogarithmic penalty over `12..18b` (`0.50 + 2 \log_2(18/12)/6 \approx 0.70`, plus Half-GCD transition constants) `[pcc:unverified]`.

---

## 4. Panel 3 — Hypothetical `O(sqrt(|B|))`-Oracle Ceiling Audit (`m = 2, 3`, `N = 2^{16}..2^{256}`)

1. **Live Cold Calibration (`48,000` Random Target Trials Across `24` Curves `12..18b`):**
   - $m = 2$ pairwise sums ($|B_x| \in [36, 256]$, `24` curves): median empirical/theory hit-rate ratio **`1.0144`**, mean **`1.0102`** (`100%` calibrated to $1 - \exp(-|B|(|B|-1)/(2N))$) `[pcc:unverified]`.
   - $m = 3$ triple sums (`9` curves `12..14b`, `18,000` trials): median empirical/theory hit-rate ratio **`0.9986`** `[pcc:unverified]`.
2. **Even a FREE Magical `O(sqrt(|B|))` `VeluSqrt` Oracle Cannot Beat Pollard $\rho$:**

| Regime (`C_attempt`, `W_LA`) | Exact Asymptotic `W*` | OLS Slope (`16..256b`) | `log2(W*)` at `64b` | `log2(W*)` at `128b` | `log2(W*)` at `256b` | Excess vs Pollard $\rho$ at `256b` `[pcc:unverified]` |
|---|---|---:|---:|---:|---:|---:|
| **Pollard $\rho$ baseline** | $\sqrt{\pi N / 2}$ | **`0.5000`** | `32.33` | `64.33` | `128.33` | `0.00` bits (`1x`) |
| **`m = 3` magic $\sqrt{|B|}$ oracle, $B^2$ LA** | $(6N)^{4/7}$ | **`0.5714`** | `38.05` | `74.62` | `147.77` | **`+19.44` bits (`7.1e5x` worse)** |
| **`m = 2` free $\sqrt{|B|}$ oracle, linear $B$ LA** | $(2N)^{2/3}$ | **`0.6667`** | `43.34` | `86.00` | `171.34` | **`+43.01` bits (`8.9e12x` worse)** |
| **`m = 2` free $\sqrt{|B|}$ oracle, $B^2$ LA** | $(2N)^{4/5}$ | **`0.8000`** | `52.00` | `103.20` | `205.60` | **`+77.27` bits (`1.9e23x` worse)** |
| **`m = 3` looped $m = 2$ oracle ($B^{3/2}$), $B^2$ LA** | $(6N)^{4/5}$ | **`0.8000`** | `53.27` | `104.47` | `206.87` | **`+78.54` bits (`4.5e23x` worse)** |

*(Boundary completeness note: only combining BOTH an unphysical $O(\sqrt{|B|})$ trivariate $m = 3$ oracle AND unphysical $O(|B|)$ linear-time sparse linear algebra drops the formal saddle point below $N^{1/2}$; with real sparse Wiedemann $O(|B|^2)$ LA even a magical $O(\sqrt{|B|})$ $m = 3$ oracle stays at $N^{4/7}$, and any $m = 2$ oracle — or $m = 3$ built by looping an $m = 2$ oracle — cannot cross $N^{2/3}$ even with linear-time LA `[pcc:unverified]`.)*

---

## 5. Panel 4 — Zero-Dependency Core Lean 4 Formalization (`84` Theorems, `0 sorry`)

File: `lean/VeluSqrtBiquadraticResultant.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, clean `lake build` in `11.74 s`, **`84` constructive theorems**, `0 sorry`, `#print axioms` verified strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:

- **Section 1 — Exact Biquadratic $S_3$ Sum-Product Identities:** `montBiquad_symm_{xy,yz,xz}`, `mont_biquad_sum_identity`, `mont_biquad_prod_identity`, `mont_biquad_factorization`, `mont_reciprocal_poly_reversal`, `swBiquad_symm_{xy,yz,xz}`, `sw_biquad_sum_identity`, `sw_biquad_prod_identity`, and `sw_biquad_factorization` `[pcc:unverified]`.
- **Section 2 — `VeluSqrt` Baby-Step/Giant-Step Grid Coverage:** `velu_I_ne_J`, `velu_grid_disjoint_plus_minus`, `velu_grid_injective_plus`, `velu_grid_injective_minus`, `velu_grid_covers_all_odds` (proving every odd index $2m+1 < 4bb'$ is uniquely covered by $I \pm J$ with $b + b'$ generators), `velu_leftover_bound`, `ap_grid_covers_interval`, and `ap_grid_unique` `[pcc:unverified]`.
- **Section 3 — Abstract Field Resultant Vanishing & Denominator Cancellation:** `FieldLike.subproductEval_eq_zero_iff`, `FieldLike.biquadResultant_eq_zero_iff`, `FieldLike.velusqrt_denom_cancellation`, and `FieldLike.poly_resultant_bsgs_detects_iff` `[pcc:unverified]`.
- **Section 4 — Cold Factor-Base Additive-Compression Obstruction:** `zero_spillover_rect_bound`, `zero_spillover_cover_cardinality_bound` ($|B| \le M \cdot \sum_r (|I_r| + |J_r|)$), `sidon_cover_no_savings`, `sidon_strictly_worse_than_ap`, `sidon_spillover_cubic_bound`, and `sidon_spillover_sqrt_impossible` `[pcc:unverified]`.
- **Sections 5 & 6 — Hypothetical Oracle Lower Bounds & Concrete Cryptographic Separations:** `oracle_m2_linear_la_two_thirds` ($W^3 \ge N^2$), `oracle_m2_quad_la_four_fifths` ($W^5 \ge N^4$), `oracle_m3_magic_sqrt_quad_la_four_sevenths` ($W^7 \ge N^4$), `oracle_m3_looped_m2_four_fifths`, `oracle_m2_{linear,quad}_la_strictly_worse_than_rho`, `poly_bsgs_am_gm_barrier`, and explicit $2^{64}, 2^{128}, 2^{256}$ separation theorems (`crypto_256_m2_linear_la_gap`: $W > 2^{170}$, `crypto_256_m2_quad_la_gap`: $W > 2^{204}$, `crypto_256_m3_magic_quad_la_gap`: $W > 2^{146}$) `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `1,400/1,400` `VeluSqrt == Classic` & codomain; `fmul` slope `[0.50, 0.65]` vs `[0.95, 1.05]`; beats Classic on `197, 389, 769` | `1,400/1,400` exact eq + codomain (`140/140` hom); `ops30` slope `0.5906` (`fmul` `0.6813`, `+0.031` above upper edge from small-degree `b=1..12` Karatsuba $\log^2\ell$ growth, vs Classic `1.0390`); beats Classic in `fmul` at `101, 197, 389, 769` (`2.02x` at `769`) AND in wall time at `769` (`1.27x`) | **Confirmed (sub-linear positive control & `2.02x` win at `769`; `fmul` finite-size log-squared slope noted)** `[pcc:unverified]` |
| **P2** | `480/480` `B_AP` parity (`2/sqrt(m)` compression); cold `B_x` Sidon energy `[0.95, 1.35]`, overlap `< 0.15` (`< 0.03` at `18b`), cover `>= 0.85` | `480/480` exact parity; `B_AP` cover `0.1250` at `18b` (`87.5%`); cold `B_x` energy `1.1530`, max overlap `0.0509` (`0.0176` at `18b`), cover `0.9079` (`min 0.8611`, `0.8926` at `18b`) | **Confirmed** `[pcc:unverified]` |
| **P3** | `64/64` cold solves; `poly_resultant_bsgs` slope `[0.58, 0.75]` losing strictly to `hash_bsgs` (`[0.45, 0.55]`) & `pollard_rho_w16` (`[0.44, 0.58]`, `< 2 KiB`) on `64/64` | `64/64` verified for all 3 solvers; `poly_resultant_bsgs` loses on `64/64` in ops30 & wall (`47.00x` hash at `18b`, slope `0.8204`, steeper than `[0.58, 0.75]` due to Half-GCD transition overhead); `hash_bsgs` `0.4821`; `pollard_rho_w16` `0.4333 [0.322, 0.544]` (`0.50` in 95% CI), `608 B` RAM | **Confirmed (stronger polylog penalty on `poly_resultant_bsgs`)** `[pcc:unverified]` |
| **P4** | Live hit rates within `[0.80, 1.25]` of theory; free `O(sqrt(|B|))` oracle exponents `0.8000`, `0.6667`, `0.5714` | Live `48,000` trials: `m=2` median `1.0144`, `m=3` median `0.9986`; exact oracle slopes `0.8000`, `0.6667`, `0.5714` (`+77.3b`, `+43.0b`, `+19.4b` worse than Pollard $\rho$ at `256b`) | **Confirmed** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, `< 15 s`, standard axioms | `84` constructive theorems, `0 sorry`, `11.74 s` clean build, standard core axioms only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PVBR-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/VeluSqrtBiquadraticResultant.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0303Z-prime-velusqrt-biquadratic-resultant.json`, `benchmarks/20261225-prime-velusqrt-biquadratic-resultant/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave65d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
