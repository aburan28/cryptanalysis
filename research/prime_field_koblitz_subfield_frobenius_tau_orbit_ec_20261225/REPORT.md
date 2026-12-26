# Wave 105C Report: Koblitz / Subfield Frobenius `tau`-Orbit Rho Speedup vs Prime-Field `E(F_p)` Wall (`PRIME-KOBLITZ-SUBFIELD-FROBENIUS-TAU-ORBIT-EC-WALL-20261225`) `[pcc:unverified]`

- **Study ID:** `PRIME-KOBLITZ-SUBFIELD-FROBENIUS-TAU-ORBIT-EC-WALL-20261225` (`EXP-PKOB-001`)
- **Branch:** `research/prime-koblitz-subfield-frobenius-tau-orbit-ec-20261225` (based on `b37a2790a0`)
- **Bench Record:** `benchmarks/records/20261226T1641Z-prime-koblitz-subfield-frobenius-tau-orbit-ec.json` (`commit_dirty: false`, `wall_s: 0.643 s`, raw `benchmarks/20261225-prime-koblitz-subfield-frobenius-tau-orbit-ec/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `4/4` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/KoblitzSubfieldFrobeniusTauOrbitEcWall.lean`, `leanprover/lean4:v4.34.1`, `212` constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical number, ratio, slope, count, or timing claim below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 105C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed structural separation: Wiener–Zuccherato / Gallant–Lambert–Vanstone `<-1, tau>` Frobenius-orbit quotient Pollard $\rho$ and doubling-free `TNAF` scalar multiplication work cleanly on binary Koblitz subfield curves $E_a(\mathbb{F}_{2^m})$, YET remain strictly logarithmic ($\sqrt{2 m} \ll N^\varepsilon$) AND collapse identically to $|\text{Orb}_\pi(P)| = 1$ (`1.0000x` = `0.0000` bits from Frobenius) on prime-field $E(\mathbb{F}_p)$ ($m = 1$), even after explicitly base-changing $E(\mathbb{F}_p) \hookrightarrow E(\mathbb{F}_{p^3})$ `[pcc:unverified]`.**

1. **Positive Control A — Live Binary Koblitz `E_a(F_{2^m})` Quotient Pollard $\rho$ (`m in {11, 13, 17, 19}`):** Across `4` standard prime-subgroup Koblitz curves (`400/400` verified exact Frobenius eigenvalue $[\lambda_\tau]P = \tau(P)$, characteristic equation $\tau^2 - \mu \tau + 2 = 0$, and exact orbit size $|\text{Orb}_{\langle -1, \tau \rangle}(P)| = 2 m$), all three $O(1)$-memory Brent Pollard $\rho$ engines verify **`64/64`** (`100.0%`) exact `[k_rec]G == Q` solves (`peak_bytes <= 1,304 B`) `[pcc:unverified]`. Full `<-1, tau>` quotient $\rho$ achieves **`3.91x..5.19x`** speedup over negation-only $\rho$ (tracking $\sqrt{m} \in [3.32, 4.36]$) and **`5.38x..6.18x`** over plain $\rho$ (tracking $\sqrt{2 m} \in [4.69, 6.16]$), while remaining locked at OLS scaling slope **`0.4539`** (`R^2 = 0.9888`, matching the exact local slope `0.451` of $\sqrt{N/(2m)}$ over `10..19b`) `[pcc:unverified]`.
2. **Positive Control B — Live Doubling-Free `TNAF` Scalar Multiplication:** Across **`640/640`** (`100.0%`) Koblitz scalars (`160` per curve), exact Solinas $\tau$-adic NAF matches binary double-and-add identically with **`640/640`** NAF non-adjacency and strictly **`0`** elliptic-curve point doublings (versus **`7,497`** binary doublings) `[pcc:unverified]`.
3. **Prime-Field `m = 1` Frobenius Triviality & Base-Change Fixed-Point Wall:** Across **`28`** cold generic prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, `28/28` with $j \notin \{0, 1728\}$ and $|\text{Aut}(E)| = 2$), **`28,000/28,000`** (`100.0%`) cold points satisfy $\pi(P) = (x^p, y^p) = P$ (`|Orb_pi(P)| == 1`, `0/28` curves with $|\text{Orb}_\pi| > 1$) `[pcc:unverified]`. Explicitly lifting **`16`** curves to $E(\mathbb{F}_{p^3})$ ($\mathbb{F}_{p^3} = \mathbb{F}_p[u]/(u^3 - c)$) proves **`1,600/1,600`** (`100.0%`) genuine extension points in $E(\mathbb{F}_{p^3}) \setminus E(\mathbb{F}_p)$ exhibit $|\text{Orb}_\pi(R)| = 3$, whereas **`1,600/1,600`** (`100.0%`) base-changed $\mathbb{F}_p$-rational points $P \in E(\mathbb{F}_p) \subset E(\mathbb{F}_{p^3})$ STILL satisfy $|\text{Orb}_\pi(P)| = 1$ `[pcc:unverified]`.
4. **Cold `E(F_p)` Quotient-Rho Ceiling:** Across **`112/112`** verified solves (`28` curves $\times$ `4` targets, `peak_bytes = 1,152 B`), negation `<-1>` delivers **`1.4643x`** (`0.5502` bits, Welch `Z = +4.443`, right on $\sqrt{2} = 1.4142$) over plain $\rho$, whereas adding $\pi$ over negation yields **`1.000000x`** (`0.000000` bits, Welch **`Z = 0.0000`**) while inflating field multiplications **`18.043x`** computing $(x^p, y^p) = (x, y)$ `[pcc:unverified]`.
5. **Core Lean 4 Certification (`212` Theorems, `0 sorry`):** `lean/KoblitzSubfieldFrobeniusTauOrbitEcWall.lean` proves **`212`** purely constructive theorems (`[propext, Quot.sound]` only) certifying Fermat/Frobenius prime-field triviality, base-change fixed-point invariance, Koblitz $\mathbb{Z}[\tau]$ and `TNAF` exactness, the sub-polynomial $\sqrt{2 m}$ ceiling, and concrete `NIST K-283` (`<= 4.58` bits saved), `NIST P-256` (`<= 0.50` bits, `>= 2^{127.5}`), and `secp256k1` (`<= 1.2925` bits, `>= 2^{126.7}`) bounds `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Binary Koblitz `E_a(F_{2^m})` Quotient Pollard $\rho$

Across `m in {11, 13, 17, 19}` (`400/400` orbit/eigenvalue audits, `64/64` exact `[k_rec]G == Q` solves per engine, `192/192` total) `[pcc:unverified]`:

| `m` | Curve `a` (`mu`) | Subgroup Order `N` | `lambda_tau` | `|Orb|` (`2m`) | Mean Plain Steps | Mean `<-1>` Steps | Mean `<-1, tau>` Steps | Speedup vs `<-1>` (Theory `sqrt(m)`) | Speedup vs Plain (Theory `sqrt(2m)`) | Bits Saved (`[pcc:unverified]`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `11` | `1` (`+1`) | `991` (`10b`) | `947` | `22` (`100/100`) | `72.06` | `54.50` | **`12.13`** | **`4.49x`** (`3.32x`) | **`5.94x`** (`4.69x`) | `2.57 b` |
| `13` | `0` (`-1`) | `2,003` (`11b`) | `89` | `26` (`100/100`) | `105.13` | `72.63` | **`17.00`** | **`4.27x`** (`3.61x`) | **`6.18x`** (`5.10x`) | `2.63 b` |
| `17` | `1` (`+1`) | `65,587` (`17b`) | `17,184` | `34` (`100/100`) | `563.25` | `392.69` | **`100.38`** | **`3.91x`** (`4.12x`) | **`5.61x`** (`5.83x`) | `2.49 b` |
| `19` | `1` (`+1`) | `262,543` (`19b`) | `84,450` | `38` (`100/100`) | `742.38` | `716.63` | **`138.06`** | **`5.19x`** (`4.36x`) | **`5.38x`** (`6.16x`) | `2.43 b` |

- **OLS Scaling (`log2(steps)` vs `log2(N)`, `n = 4` curves):**
  - `plain`: slope **`0.4326 [0.277, 0.588]`** ($R^2 = 0.9862$) `[pcc:unverified]`
  - `<-1>`: slope **`0.4679 [0.438, 0.498]`** ($R^2 = 0.9996$) `[pcc:unverified]`
  - `<-1, tau>`: slope **`0.4539 [0.307, 0.601]`** ($R^2 = 0.9888$) `[pcc:unverified]`
- **Why `<-1, tau>` stays strictly $\Omega(N^{1/2 - o(1)})$:** Over $m = 11 \to 19$, $\log_2(\sqrt{2m})$ grows only from `2.23` to `2.62` bits (`+0.39` bits across `+8.05` bits of $\log_2 N$), subtracting only `0.049` from the local exponent (`0.500 - 0.049 = 0.451`, matching observed `0.4539`). Even at NIST `K-283` (`m = 283`), $\sqrt{2m} = \sqrt{566} \approx 23.79$ saves at most `4.58` bits out of `281`, leaving `>= 135.9` bits of security `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: Live Doubling-Free Solinas `TNAF` Scalar Multiplication

Across `640` deterministic Koblitz scalars (`160` per curve across `m in {11, 13, 17, 19}`) `[pcc:unverified]`:

| `m` | Curve `a` | Targets | Exact Parity vs Binary | NAF Non-Adjacent | `TNAF` EC Doublings | Mean Binary Doublings | Mean `TNAF` Additions | Mean `TNAF` $\tau$-Squarings |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `11` | `1` | `160` | **`160/160`** | `160/160` | **`0`** | `8.044` | `5.619` | `17.456` |
| `13` | `0` | `160` | **`160/160`** | `160/160` | **`0`** | `9.012` | `6.419` | `19.425` |
| `17` | `1` | `160` | **`160/160`** | `160/160` | **`0`** | `13.912` | `9.544` | `29.331` |
| `19` | `1` | `160` | **`160/160`** | `160/160` | **`0`** | `15.887` | `11.556` | `33.644` |
| **Total** | — | **`640`** | **`640/640` (`100.0%`)** | **`640/640` (`100.0%`)** | **`0`** (vs **`7,497`**) | `11.714` | `8.285` | `24.964` |

Every scalar reproduces binary double-and-add identically while replacing all `7,497` elliptic-curve point doublings with cheap Frobenius squarings $\tau(x, y) = (x^2, y^2)$ `[pcc:unverified]`.

---

## 4. Panel 3A — Prime-Field `m = 1` Frobenius Triviality & `E(F_{p^3})` Base-Change Wall

Across **`28`** cold prime-order generic $E(\mathbb{F}_p)$ curves (`4` curves per bit-length `12..18b`, `16` with $p \equiv 1 \pmod 3$ and `12` with $p \equiv 2 \pmod 3$) `[pcc:unverified]`:

- **Direct `E(F_p)` Frobenius Audit (`28,000` cold points):** **`28,000/28,000`** (`100.0%`) satisfy $\pi(P) = (x^p \bmod p, y^p \bmod p) == P$ (`|Orb_pi(P)| == 1`), **`0/28`** curves exhibit $|\text{Orb}_\pi| > 1$, and **`28/28`** curves satisfy $j(E) \notin \{0, 1728\}$ (`|Aut(E)| = 2`, `|<-1, pi>| = 2`, Frobenius factor `sqrt(1) = 1.000x = 0.000` bits) `[pcc:unverified]`.
- **Explicit Base-Change Audit `E(F_p) -> E(F_{p^3})` (`16` curves, $\mathbb{F}_{p^3} = \mathbb{F}_p[u]/(u^3 - c)$):**
  - **Genuine extension points $R \in E(\mathbb{F}_{p^3}) \setminus E(\mathbb{F}_p)$:** **`1,600/1,600`** (`100.0%`) satisfy $\pi(R) \ne R$, $\pi^2(R) \ne R$, $\pi^3(R) = R$, giving **`|Orb_pi(R)| == 3`** `[pcc:unverified]`.
  - **Base-changed $\mathbb{F}_p$-rational points $P \in E(\mathbb{F}_p) \subset E(\mathbb{F}_{p^3})$:** **`1,600/1,600`** (`100.0%`) STILL satisfy $\pi(P) = P$, giving **`|Orb_pi(P)| == 1`** identically `[pcc:unverified]`.
  - **Mechanism:** Base-changing $E(\mathbb{F}_p) \hookrightarrow E(\mathbb{F}_{p^m})$ embeds $x \mapsto (x, 0, \dots, 0)$, which commutes with $p$-th powering; by Fermat's Little Theorem, $E(\mathbb{F}_p) = E(\mathbb{F}_{p^m})^{\text{Gal}(\mathbb{F}_{p^m}/\mathbb{F}_p)}$ is the exact fixed-point locus of Frobenius, so lifting a prime-field ECDLP instance to ANY extension field $\mathbb{F}_{p^m}$ NEVER creates a non-trivial Frobenius orbit on the target points `[pcc:unverified]`.

---

## 5. Panel 3B & Panel 4 — Cold `E(F_p)` Quotient-Rho Ceiling & E2E Head-to-Head

Across all **`28`** cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, `4` targets/curve = **`112`** cold targets), all three $O(1)$-memory Brent Pollard $\rho$ engines (`peak_bytes = 1,152 B`) verify **`112/112`** (`100.0%`) exact `[k_rec]G == Q` solves `[pcc:unverified]`:

| Bit-Length | Curves | Targets | Mean Plain Steps | Mean `<-1>` Steps | Mean `<-1, pi>` Steps | Plain / `<-1>` | `<-1>` / `<-1, pi>` | `fmul` Overhead `<-1, pi>` / `<-1>` (`[pcc:unverified]`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `4` | `16` | `104.0` | `78.8` | `78.8` | `1.320x` | **`1.0000x`** | `14.02x` |
| `13b` | `4` | `16` | `153.2` | `124.4` | `124.4` | `1.232x` | **`1.0000x`** | `15.38x` |
| `14b` | `4` | `16` | `257.5` | `140.2` | `140.2` | `1.837x` | **`1.0000x`** | `15.05x` |
| `15b` | `4` | `16` | `303.8` | `194.5` | `194.5` | `1.562x` | **`1.0000x`** | `17.22x` |
| `16b` | `4` | `16` | `441.5` | `348.7` | `348.7` | `1.266x` | **`1.0000x`** | `18.31x` |
| `17b` | `4` | `16` | `641.5` | `419.8` | `419.8` | `1.528x` | **`1.0000x`** | `19.25x` |
| `18b` | `4` | `16` | `790.4` | `482.1` | `482.1` | `1.640x` | **`1.0000x`** | `19.33x` |

### Panel 4 — E2E Head-to-Head Summary

| Regime & Engine | Verified Solves | `|Equiv|` | Step Gain vs Plain | Frobenius Gain over `<-1>` | Welch `Z` (vs `<-1>`) | OLS Steps Slope `[95% CI]` | Peak RAM (`[pcc:unverified]`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Koblitz `E_a(F_{2^m})` `<-1, tau>` $\rho$** | `64/64` (`100%`) | `2m` (`22..38`) | **`5.38x..6.18x`** | **`3.91x..5.19x`** (`~sqrt(m)`) | Positive control | **`0.4539`** `[0.307, 0.601]` | `1,304 B` |
| **Cold `E(F_p)` Plain $\rho$** | `112/112` (`100%`) | `1` | `1.000x` | — | — | **`0.4861`** `[0.412, 0.560]` | `1,152 B` |
| **Cold `E(F_p)` `<-1>` Negation $\rho$** | `112/112` (`100%`) | `2` | **`1.464x`** (`0.55 b`) | `1.000x` | `+4.443` (vs plain) | **`0.4542`** `[0.356, 0.553]` | `1,152 B` |
| **Cold `E(F_p)` `<-1, pi>` Frob-Neg $\rho$** | `112/112` (`100%`) | `2` (`|Orb_pi|=1`) | `1.464x` (`0.55 b`) | **`1.0000x` (`0.000 b`)** | **`0.0000`** (`18.04x fmul`) | **`0.4542`** `[0.356, 0.553]` | `1,152 B` |

---

## 6. Panel 5 — Core Lean 4 Formalization (`212` Constructive Theorems, `0 sorry`)

File: `lean/KoblitzSubfieldFrobeniusTauOrbitEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `212` public `theorem` declarations, `0 sorry`, `#print axioms` verified strictly within `[propext, Quot.sound]` with ZERO `Classical.choice` or `native_decide`) `[pcc:unverified]`:

- **Constructive Fermat & Prime-Field Frobenius Triviality:** `prime_dvd_mul`, `prime_dvd_choose`, `binomial_theorem`, `freshmans_dream_mod_prime`, `fermat_little_theorem`, `frobenius_fixes_fp_point`, `frobenius_iter_fixes_fp_point`, **`frobenius_orbit_size_one_over_fp`**, `frob_neg_pair_collapses_over_fp`, `frobenius_neg_orbit_size_le_two_over_fp` `[pcc:unverified]`.
- **Base-Change Fixed-Point Wall (`E(F_p) -> E(F_{p^3})`):** `embedFp3_frobenius`, `base_change_point_fixed_in_fp3`, `base_change_point_iter_fixed_in_fp3`, **`base_change_orbit_size_one`**, contrasted with `fp3_u_frob_formula` and `fp3_u_not_fixed_of_noncube` `[pcc:unverified]`.
- **Exact Koblitz $\mathbb{Z}[\tau]$ & Solinas `TNAF`:** `koblitz_frobenius_char_eq` ($\tau^2 - \mu\tau + 2 = 0$), `ztMul_conj_eq_norm`, `ztNorm_nonneg`, `ztNorm_eq_zero_iff`, **`tnaf_step_exact_identity`**, **`tnaf_nonadjacency_next_even`**, `tnaf_norm_halving`, `evalTnaf_zero_doublings`, and exact Lucas curve orders `koblitzOrder_m11_a1` (`1982`), `koblitzOrder_m13_a0` (`8012`), `koblitzOrder_m17_a1` (`131174`), `koblitzOrder_m19_a1` (`525086`) `[pcc:unverified]`.
- **Quotient Rho Logarithmic Ceiling & Concrete Certifications:** `wiener_zuccherato_speedup_sq_bound`, `koblitz_speedup_sub_quarter_power`, `koblitz_never_breaks_sqrt_minus_quarter`, `prime_field_generic_equiv_eq_two`, `prime_field_frobenius_strictly_worse_fmul`, plus concrete certifications:
  - **NIST `K-283`:** `k283_orbit_eq_566`, `k283_bits_saved_lt_4_58` (`566^25 < 2^229` $\implies \le 4.58$ bits saved), `k283_security_work_floor` (`>= 2^{135}`) `[pcc:unverified]`;
  - **NIST `K-409` & `K-571`:** `k409_bits_saved_lt_4_84` (`<= 4.84` bits), `k571_bits_saved_lt_5_08` (`<= 5.08` bits) `[pcc:unverified]`;
  - **NIST `P-256`:** `p256_equiv_eq_2`, `p256_frob_gain_zero`, `p256_security_sq_floor` (`W^2 >= 2^{254}`), `p256_security_half_bit_cert` (`>= 2^{127.5}`) `[pcc:unverified]`;
  - **`secp256k1`:** `secp256k1_equiv_eq_6`, `secp256k1_frob_gain_zero`, `secp256k1_bits_saved_lt_1_2925` (`6^400 < 2^1034` $\implies < 1.2925$ bits), `secp256k1_security_126_7_cert` (`>= 2^{126.7}`) `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `400/400` Koblitz `2*m` orbits & eigenvalues; `64/64` solves; `[2.5x, 5.2x]` over neg, `[3.5x, 7.5x]` over plain; OLS `[0.42, 0.58]` | `400/400` exact; `64/64` solves; `3.91x..5.19x` over neg, `5.38x..6.18x` over plain; OLS `0.4326..0.4679` (`frob_neg 0.4539`) | **Confirmed** `[pcc:unverified]` |
| **P2** | `640/640` `TNAF` vs binary parity; `0` EC point doublings; `100%` non-adjacency | `640/640` exact; `0` EC doublings (vs `7,497` binary); `640/640` non-adjacent | **Confirmed** `[pcc:unverified]` |
| **P3** | `28,000/28,000` `E(F_p)` fixed (`|Orb_pi|=1`, `28/28` `|Aut|=2`); `16` `E(F_{p^3})` curves: `1,600/1,600` ext `|Orb|=3` vs `1,600/1,600` base `|Orb|=1` | `28,000/28,000` fixed (`0/28` nontrivial); `1,600/1,600` ext `|Orb|=3` vs `1,600/1,600` base `|Orb|=1` | **Confirmed** `[pcc:unverified]` |
| **P4** | `112/112` cold `E(F_p)` solves; OLS `[0.45, 0.55]`; RAM `< 2 KiB`; neg `[1.20x, 1.65x]`; `pi` over neg `1.000x` (`|Z| < 1.0`, `0.000 b`) | `112/112` solves; OLS `0.4861 / 0.4542 / 0.4542`; RAM `1,152 B`; neg `1.4643x` (`Z=+4.443`); `pi` over neg `1.0000x` (`Z=0.0000`, `0.000 b`, `18.04x fmul`) | **Confirmed** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `>= 150` theorems, `0 sorry`, `[propext, Quot.sound]` only | `212` theorems, `0 sorry`, `[propext, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 8. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PKOB-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/KoblitzSubfieldFrobeniusTauOrbitEcWall.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T1641Z-prime-koblitz-subfield-frobenius-tau-orbit-ec.json`, `benchmarks/20261225-prime-koblitz-subfield-frobenius-tau-orbit-ec/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave105c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
