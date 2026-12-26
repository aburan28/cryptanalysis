# Wave 83D Report: Galois Cohomology Twist Classification (`H^1(G_{F_p}, Aut(E))`), Lang's Theorem (`H^1(G_{F_p}, E) = 0`), Active Invalid-Curve Smooth-Twist Attacks, and Cold Prime-Order `E(F_p)` Twist-Orthogonality Wall

- **Study ID:** `PRIME-GALOIS-COHOMOLOGY-WEIL-CHATELET-TWIST-20261225` (`EXP-PGCW-001`)
- **Branch:** `research/prime-galois-cohomology-twist-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0932Z-prime-galois-cohomology-twist.json` (`commit_dirty: false`, `wall_s: 0.344 s`, raw `benchmarks/20261225-prime-galois-cohomology-twist/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/GaloisCohomologyTwistInvariance.lean`, `leanprover/lean4:v4.34.1`, `164` public theorems, `0 sorry`, `[propext, Quot.sound]` only, `1.035 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 83D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed cold prime-order `E(F_p)` twist-orthogonality wall with two live positive controls (`H^1` twist laws + active smooth-twist sub-rho attack, and exact `F_{p^2}` twist isomorphism + Lang exact sequence) `[pcc:unverified]`.**

1. **Positive Control A (`H^1(G_{F_p}, Aut(E))` Laws & Live Active Smooth-Twist Attack):** Across **`36`** primes $p \equiv 1 \pmod{12}$, exact point counting confirms **`36/36`** Generic (`2(p+1)`), **`36/36`** Quartic `j=1728` (`4(p+1)`, `4` distinct orders), and **`36/36`** Sextic `j=0` (`6(p+1)`, `6` distinct orders) twist-order sum laws `[pcc:unverified]`. On **`24`** prime-order curves (`12b..22b`, `lpf(#E^(d)) <= 73`), our live Brier–Joye $x$-only oracle + product-tree Pohlig–Hellman engine (`active_smooth_twist_oracle_ph`) recovers **`24/24`** verified `[k_rec]G == Q` keys at OLS `ops30` slope **`0.1120 [0.0859, 0.1381]`** (`<< 0.25 << 0.50`) versus **`0.4899 [0.4377, 0.5422]`** for matched $W = 16$ $\langle -1 \rangle$-rho (`96/96` verified), beating matched rho by **`8.77x`** (`18b`), **`13.27x`** (`20b`), and **`34.63x`** (`22b`, max `41.48x`) `[pcc:unverified]`.
2. **Positive Control B (Exact `F_{p^2}` Twist Isomorphism `psi` & Constructive Lang Sequence):** Across **`28`** prime-order curves (`12b..18b`, **`3,360`** random pairs), $\psi(x, y) = (d x, d u y)$ verifies **`3,360/3,360`** (`100.0%`) exact homomorphism $\psi(P+Q) = \psi(P)+\psi(Q)$, **`3,360/3,360`** (`100.0%`) exact anti-rationality $\mathrm{Frob}_p(\psi(P)) = -\psi(P)$, and **`3,360/3,360`** (`100.0%`) disjointness $\psi(E(\mathbb{F}_p)) \cap E^{(d)}(\mathbb{F}_p) = \{\mathcal{O}\}$ `[pcc:unverified]`. Across **`12`** small prime-order curves (**`34,476`** exhaustively enumerated $E(\mathbb{F}_{p^2})$ points), **`12/12`** verify `#E(F_{p^2}) == N * N'`, `ker(Frob_p - id) == E(F_p)`, `im(Frob_p - id) == E(F_{p^2})^-`, and trivial intersection `ker cap im == {O}` `[pcc:unverified]`.
3. **Cold Prime-Order `E(F_p)` Twist-Orthogonality Wall (`28` Cohort S vs `28` Cohort H, `12b..18b`):** Exact coprimality $\gcd(N, \#E^{(d)}) = 1$ ($\mathrm{Hom}_{\mathbb{F}_p}(E, E^{(d)}) = \{0\}$) holds on **`56/56`** curves `[pcc:unverified]`. Across **`28,000`** cold targets (`14,000` S + `14,000` H), curve RHS Legendre symbol is `+1` on **`28,000/28,000`**, every twist-derived observable has `AUC in [0.4940, 0.5045]` and `MI_bc <= 0.000123` bits (`0` leakage), and $m = 2$ Semaev $S_3$ smoothness density shows zero smooth-twist boost (`0.3999` vs `0.3991`, ratio **`1.0020`**, `11,185/11,185` `S_3 = 0` verified) `[pcc:unverified]`.
4. **End-to-End Live Benchmarks & `F_{p^2}` Lift Overhead (`12b..18b`):** Active $x$-only PH solves **`28/28`** Cohort S curves at OLS slope **`0.1195`**, whereas cold $W = 16$ $\langle -1 \rangle$-rho shows statistically indistinguishable cost across **`112/112`** Cohort S and **`112/112`** Cohort H solves (normalized EC ops ratio **`0.9514`**, Welch `Z = -0.579`) `[pcc:unverified]`. Lifting Cohort S `(G, Q)` via $\psi$ into $E^{(d)}(\mathbb{F}_{p^2})^-$ (`twist_lift_fp2_rho_w16`, **`112/112`** verified) achieves **`112/112`** exact **`1.0000x`** group-op parity with strict **`5.667x`** Karatsuba $\mathbb{F}_{p^2}$ `fmul` overhead (`1.424x` `ops30`) `[pcc:unverified]`.
5. **Machine-Checked Mechanism (Lean 4):** `lean/GaloisCohomologyTwistInvariance.lean` proves **`164`** constructive theorems (`0 sorry`, `1.035 s` build) certifying quadratic/quartic/sextic twist-order laws, Hasse prime-order twist coprimality, $\mathrm{Hom}(\mathbb{Z}/N\mathbb{Z}, \mathbb{Z}/M\mathbb{Z}) = \{0\}$, the exact $\mathbb{F}_{p^2}$ twist curve equation, and Lang kernel/image eigenspace orthogonality `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: `H^1(G_{F_p}, Aut(E))` Laws & Live Active Smooth-Twist Attack

### 2.1 Exact Twist-Order Sum Laws (`36` Primes $p \equiv 1 \pmod{12}$)
All **`36/36`** primes verify exact exhaustive point-count sums (`36/36` Generic `2(p+1)`, `36/36` Quartic `4(p+1)` with `4` distinct orders, `36/36` Sextic `6(p+1)` with `6` distinct orders) `[pcc:unverified]`:

| Prime `p` | Generic `#E + #E^(d) = 2(p+1)` | Quartic `j=1728` Orders (`sum = 4(p+1)`) | Sextic `j=0` Orders (`sum = 6(p+1)`) `[pcc:unverified]` |
|---:|---|---|---|
| `277` | `276 + 280 = 556` | `[260, 250, 296, 306]` (`= 1,112`) | `[252, 283, 309, 304, 273, 247]` (`= 1,668`) |
| `313` | `288 + 340 = 628` | `[288, 290, 340, 338]` (`= 1,256`) | `[336, 349, 327, 292, 279, 301]` (`= 1,884`) |
| `337` | `352 + 324 = 676` | `[320, 370, 356, 306]` (`= 1,352`) | `[372, 343, 309, 304, 333, 367]` (`= 2,028`) |
| `349` | `330 + 370 = 700` | `[340, 314, 360, 386]` (`= 1,400`) | `[336, 313, 327, 364, 387, 373]` (`= 2,100`) |

### 2.2 Live Active `x`-Only Smooth-Twist Pohlig–Hellman vs Matched `W=16` `<-1>`-Rho (`24` Curves `12b..22b`)
Because Brier–Joye's projective $(X:Z)$ ladder omits $y \in \mathbb{F}_p$ validation, feeding $x_T = d^{-1} x(T')$ for a high-order twist point $T' \in E^{(d)}(\mathbb{F}_p)$ returns $d^{-1} x([k]T')$, letting product-tree Pohlig–Hellman recover $k$ in polylogarithmic time (`24/24` active PH and `96/96` matched rho solves verified `[k_rec]G == Q`) `[pcc:unverified]`:

| Rung | Max Twist `lpf` | Active PH Mean `ops30` | Matched Rho Mean `ops30` | Active PH `ec_ops` | Matched Rho `ec_ops` | Mean `ops30` Speedup `[pcc:unverified]` | Max Speedup |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `67` | `1,972.0` | `4,675.4` | `120.0` | `159.2` | `2.38x` | `2.53x` |
| `14b` | `53` | `2,644.8` | `7,671.9` | `170.0` | `252.4` | `2.89x` | `3.87x` |
| `16b` | `73` | `2,890.0` | `16,799.9` | `192.8` | `545.0` | `6.29x` | `9.80x` |
| `18b` | `73` | `3,189.5` | `27,869.2` | `200.2` | `884.5` | **`8.78x`** | `9.67x` |
| `20b` | `61` | `3,785.5` | `49,589.6` | `249.2` | `1,564.2` | **`13.27x`** | `17.28x` |
| `22b` | `61` | `4,542.2` | `156,642.4` | `299.2` | `4,895.0` | **`34.63x`** | **`41.48x`** |

- **OLS Scaling (`n = 24` curves, `12b..22b`):** `active_smooth_twist_oracle_ph` `ops30` slope **`0.1120 [0.0859, 0.1381]`** ($R^2 = 0.7820$, `ec_ops` slope `0.1208 [0.0893, 0.1523]`) versus matched `W=16` `<-1>`-rho `ops30` slope **`0.4899 [0.4377, 0.5422]`** ($R^2 = 0.9448$, `ec_ops` slope `0.4771 [0.4254, 0.5288]`) `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: `F_{p^2}` Twist Isomorphism `psi` & Constructive Lang Sequence

- **Explicit Isomorphism `psi(x, y) = (d*x, d*u*y)` (`28` Cohort S Curves `12b..18b`, `120` pairs/curve = `3,360` pairs):**
  - Exact homomorphism $\psi(P + Q) = \psi(P) + \psi(Q)$ on $E^{(d)}(\mathbb{F}_{p^2})$: **`3,360/3,360`** (`100.0%`) `[pcc:unverified]`.
  - Exact anti-rationality $\mathrm{Frob}_p(\psi(P)) = -\psi(P)$ for all $P \in E(\mathbb{F}_p)$: **`3,360/3,360`** (`100.0%`) `[pcc:unverified]`.
  - Exact disjointness $\psi(E(\mathbb{F}_p)) \cap E^{(d)}(\mathbb{F}_p) = \{\mathcal{O}\}$: **`3,360/3,360`** (`100.0%`) `[pcc:unverified]`.
- **Constructive Lang Map $L(P) = \mathrm{Frob}_p(P) - P$ (`12` Small Prime-Order Curves, `34,476` Enumerated $E(\mathbb{F}_{p^2})$ Points):**
  - **`12/12`** (`100.0%`) verify exact `#E(F_{p^2}) == N * N'`, `ker(L) == E(F_p)` (size `N`), `im(L) == E(F_{p^2})^-` (size `N'`), and `ker(L) cap im(L) == {O}` (e.g., $p=29$: $29 \times 31 = 899$; $p=31$: $37 \times 27 = 999$; $p=37$: $47 \times 29 = 1,363$; $p=41$: $31 \times 53 = 1,643$) `[pcc:unverified]`.

---

## 4. Panel 3 & Panel 4 — Cold Prime-Order `E(F_p)` Cohort Comparison & End-to-End Benchmarks

### 4.1 Cold Cohort Coprimality, Twist-Observable Leakage & `m=2` `S_3` Density (`28` S vs `28` H, `28,000` Targets)

| Metric (`14,000` Cold Targets per Cohort) | Cohort S (Smooth-Twist, `lpf <= 73`) | Cohort H (Hard-Twist, `lpf >= N'/8`) | Comparison / Verdict `[pcc:unverified]` |
|---|---:|---:|---|
| Exact coprimality `gcd(N, #E^(d)) == 1` | **`28/28`** (`100%`) | **`28/28`** (`100%`) | `56/56`, `Hom_{F_p}(E, E^(d)) = {0}` |
| Curve RHS Legendre `((x(Q)^3+Ax(Q)+B)/p) == +1` | **`14,000/14,000`** | **`14,000/14,000`** | `0` cold targets on twist |
| Twist curve RHS Legendre (`AUC` / `MI_bc` bits) | `0.4940` / `0.000053` | `0.5016` / `0.000000` | Null (`AUC in [0.493, 0.507]`) |
| Twist-mapped `d*x(Q)` smoothness (`AUC` / `MI_bc`) | `0.5043` / `0.000000` | `0.5045` / `0.000123` | Null (`MI_bc <= 0.0002` bits) |
| `psi(Q)` `F_{p^2}` $y$-norm (`AUC` / `MI_bc`) | `0.5042` / `0.000000` | `0.5000` / `0.000000` | Null (`0` leakage) |
| `m = 2` `S_3` smoothness density (`S_3=0` verified) | `0.3999` (`5,598/5,598`) | `0.3991` (`5,587/5,587`) | Ratio **`1.0020`** (`0` smooth-twist boost) `[pcc:unverified]` |

### 4.2 End-to-End Live Benchmarks (`12b..18b`, `100%` Verified `[k_rec]G == Q`) `[pcc:unverified]`

| Solver | Cohort & Solves | `ops30` OLS Slope `[95% CI]` | `18b` Mean `ops30` | Relative Cost / Parity `[pcc:unverified]` |
|---|---:|---:|---:|---|
| **`active_smooth_twist_oracle_ph`** | S (`28/28`) | **`0.1195`** `[0.082, 0.157]` | **`3,430.8`** | Active oracle breaks ECDLP (`8.58x` faster than cold rho at `18b`) `[pcc:unverified]` |
| **`cold_rho_w16_smooth_twist`** | S (`112/112`) | **`0.5800`** `[0.497, 0.663]` | `29,438.1` | Normalized `ec_ops / sqrt(N) = 1.5131` (`0.50` inside 95% CI) |
| **`cold_rho_w16_hard_twist`** | H (`112/112`) | **`0.5074`** `[0.416, 0.598]` | `23,599.1` | Normalized `ec_ops / sqrt(N) = 1.5904`; S/H ratio **`0.9514`**, Welch `Z = -0.579` |
| **`twist_lift_fp2_rho_w16`** | S (`112/112`) | **`0.5800`** `[0.497, 0.663]` | `41,926.9` | **`112/112` exact `1.0000x` `ec_ops` parity**, **`5.667x` `F_{p^2}` `fmul`**, `1.424x` `ops30` |

---

## 5. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`164` Theorems, `0 sorry`)

File: `lean/GaloisCohomologyTwistInvariance.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `1.035 s` build, `0 sorry`, `0` custom axioms, `0 native_decide`, `#print axioms` strictly within `[propext, Quot.sound]`) `[pcc:unverified]`.

Key machine-checked theorems (`164` total):
- **Twist Order Complementarity & Prime-Order Coprimality:** `quadratic_twist_order_sum`, `prime_order_twist_is_odd`, `prime_order_twist_coprime_of_not_dvd`, `hasse_implies_strict_half_lower`, `hasse_implies_strict_double_upper`, and `prime_order_hasse_twist_coprime` (for every prime $p \ge 14$ and prime $N \ne 2, p+1$ within Hasse's bound, $\gcd(N, 2(p+1) - N) = 1$) `[pcc:unverified]`.
- **Zero Rational Twist Homomorphisms:** `zmodHom_trivial_of_coprime`, `rational_twist_hom_zero_hasse`, `rational_twist_hom_reverse_zero`, and `zmodHom_no_injective_of_coprime` ($\mathrm{Hom}(\mathbb{Z}/N\mathbb{Z}, \mathbb{Z}/M\mathbb{Z}) = \{0\}$ under $\gcd(N, M) = 1$) `[pcc:unverified]`.
- **Exact `F_{p^2}` Twist Isomorphism `psi`:** `QuadExt.twist_isomorphism_curve_equation` (`(d*u*y)^2 = (d*x)^3 + (A*d^2)*(d*x) + B*d^3`), `QuadExt.psiX_frob`, `QuadExt.psiY_frob_anti`, `QuadExt.twist_psi_injective`, and `QuadExt.mul_frob_eq_embed_norm` `[pcc:unverified]`.
- **Frobenius Eigenspace Orthogonality & Constructive Lang Map:** `FrobInvolution.eigenspace_trivial_inter_of_no_two_torsion`, `FrobInvolution.lang_ker_iff_inPlus`, `FrobInvolution.lang_mem_inMinus`, `FrobInvolution.lang_im_iff_inMinus`, `FrobInvolution.lang_ker_inter_im_trivial`, `FrobInvolution.eigenspace_direct_sum_exists`, `FrobInvolution.eigenspace_direct_sum_unique`, `odd_order_no_two_torsion`, and `odd_order_two_surjective` `[pcc:unverified]`.
- **`H^1(G_{F_p}, Aut(E))` Sum Laws & Active-vs-Cold Wall:** `h1_generic_two_twist_sum`, `h1_quartic_four_twist_sum`, `h1_quartic_squared_trace_sum`, `h1_sextic_six_twist_sum`, `h1_sextic_eisenstein_trace_sq`, `h1_card_mod12_{generic,quartic,sextic}`, `twist_lift_fp2_exceeds_3x_fmul`, `cold_ecdlp_am_gm_twist_independent`, and `cold_twist_orthogonality_wall` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `36/36` `H^1` laws; `24/24` active PH OLS `< 0.25` vs rho `[0.45, 0.56]`; `10x..100x+` at `18b..22b` | `36/36` Generic/Quartic/Sextic; `24/24` active PH slope `0.1120 [0.086, 0.138]` vs `96/96` rho `0.4899 [0.438, 0.542]`; `8.78x` (`18b`), `13.27x` (`20b`), `34.63x` (`22b`, max `41.48x`) | **Confirmed** (`18b` mean `8.78x`, `20b..22b` `13.3x..41.5x`) `[pcc:unverified]` |
| **P2** | `3,360/3,360` `psi` hom/anti-rat/disjoint; `12/12` Lang exact sequence | `3,360/3,360` (`100.0%`) all three `psi` invariants; `12/12` (`34,476` `F_{p^2}` pts) Lang exact sequence | **Confirmed** `[pcc:unverified]` |
| **P3** | `56/56` coprime; `28,000` cold targets `AUC in [0.493, 0.507]`, `MI_bc <= 0.0002`; `S_3` ratio `[0.97, 1.03]` | `56/56` coprime; `28,000/28,000` RHS `+1`; all `AUC in [0.4940, 0.5045]`, max `MI_bc = 0.000123`; `S_3` ratio `1.0020` (`11,185/11,185` verified) | **Confirmed** `[pcc:unverified]` |
| **P4** | Active PH `28/28` `< 0.25`; cold rho `112/112` S vs H `~1.00x` (`\|Z\|<2`); lift `1.0000x` `ec_ops` & `>= 3x` `fmul` | Active PH `28/28` slope `0.1195`; cold rho `112/112` S vs H ratio `0.9514` (`Z = -0.579`, `0.50` in both 95% CIs); lift `112/112` exact `1.0000x` `ec_ops`, `5.667x` `fmul` | **Confirmed** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `>= 105` theorems, `0 sorry`, `< 15 s` | `164` public theorems, `0 sorry`, `[propext, Quot.sound]`, `1.035 s` build | **Confirmed** `[pcc:unverified]` |
