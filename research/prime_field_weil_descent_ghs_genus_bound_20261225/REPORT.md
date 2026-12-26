# Wave 82D Report: `GHS` Cover Genus Lower Bounds, Ambient vs Subgroup Gaudry–Thériault `2 - 2/g` Dichotomy, and Prime-Field `n = 1` Impossibility Collapse (`PRIME-ELLIPTIC-WEIL-DESCENT-GHS-GENUS-BOUND-20261225`)

- **Study ID:** `PRIME-ELLIPTIC-WEIL-DESCENT-GHS-GENUS-BOUND-20261225` (`EXP-PGHS-001`)
- **Branch:** `research/prime-weil-descent-ghs-genus-bound-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0934Z-prime-weil-descent-ghs-genus-bound.json` (`commit_dirty: false`, `wall_s: 8.381 s`, raw `benchmarks/20261225-prime-weil-descent-ghs-genus-bound/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`, `4/4` release tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/WeilDescentGhsGenusBound.lean`, `leanprover/lean4:v4.34.1`, `135` public theorems, `0 sorry`, `1.334 s` build, standard axioms `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 82D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative prime-field obstruction (`transfers_to_prime_field_fp: false`) with dual live sub-rho positive controls and 135 machine-checked Lean 4 theorems `[pcc:unverified]`.**

1. **Positive Control A (Exact `GHS` Genus Dichotomy & Riemann–Hurwitz):** Across **`18/18`** Rabin-certified irreducible $\mathbb{F}_{2^n}$ fields (`7` composite `n in {12..32}`, `11` prime `n in {11..163}`), **`0`** prime-degree samples violate $m(\alpha) \ge \mathrm{ord}_n(2)$ (`100%` obedience): composite $n$ admits subfield descent with $g_{\text{sub}} \in \{3, 7\}$, full-order prime degrees (`n = 11, 13, 19, 29, 61, 163`) force exponential genus ($g_{\min} \ge 2^{n-2} - 1$, up to $2^{161} - 1$ at $n = 163$), Mersenne primes obey exact $\mathrm{ord}_{31}(2) = 5$ ($g \ge 15$) and $\mathrm{ord}_{127}(2) = 7$ ($g \ge 63$), and prime fields (`n = 1`) collapse to trivial $\mathrm{Res}_{\mathbb{F}_p/\mathbb{F}_p}(E) = E$ ($g = 1$). All **`120/120`** explicit covers (`g = 1..6`) satisfy exact Riemann–Hurwitz and finite-field Hasse–Weil bounds `[pcc:unverified]`.
2. **Positive Control B (Live Cantor–Mumford `Jac(C_3)` & Composite `E_1(F_{q^3})` Sub-Rho):** Our zero-dependency odd/even Cantor–Mumford engine passes **`1,280/1,280`** (`100%`) group-law checks. Live Gaudry–Thériault `1LP` + exact sparse Wiedemann index calculus achieves sub-rho on BOTH:
   - **B1 (`Jac(C_3)(F_q)`, `11` primes `q in {11..53}`, `10.6b..17.0b`):** `11/11` IC + `44/44` rho verified `[k_rec]D_G == D_Q`, with IC OLS `ops30` slope **`0.3085 [0.179, 0.397]`** ($R^2 = 0.8331$) vs ambient rho **`0.5659 [0.518, 0.640]`**, beating ambient rho cleanly by **`2.24x..2.92x`** across `q = 31..53` (`5.94x` fewer steps at `q = 53`) `[pcc:unverified]`.
   - **B2 (`E_1(F_{q^3}) -> Jac(C_3')(F_q)` Algebraic Weil Descent, `9` primes `q in {13..89}`):** Exact $A_4/V_4$ Hilbert-90 Galois-twisted descent yields genuine non-subfield curves ($j(E_1) \notin \mathbb{F}_q$, `#E_1(F_{q^3}) == #Jac(C_3')(F_q)`), `144/144` exact $\Phi$ homomorphisms, and `9/9` IC + `36/36` rho verified `[k_rec]G == Q`, with IC OLS `ops30` slope **`0.3874 [0.350, 0.472]`** ($R^2 = 0.9788$, strictly `< 0.40`) vs `E_1(F_{q^3})` rho `steps` slope **`0.5957`** (`ops30` `0.4265`), beating `E_1` rho in step count at `q = 61..89` (`540` vs `694.5` steps at `q = 89`) `[pcc:unverified]`.
3. **Core Prime-Field `n = 1` Two-Horned Obstruction (`28` Cold Prime-Order Curves `12b..18b`):** Exact bielliptic double covers $C_2: y^2 = x^6 + A x^2 + B \to E_1: Y^2 = X^3 + A X + B$ pass **`2,800/2,800`** (`100%`) balanced Mumford homomorphism checks $\pi^*(P + Q) = \pi^*(P) + \pi^*(Q)$. Pure-subgroup splitting collapses **`14,049/14,049`** (`100%`) to symmetric conjugate pairs $\{(r, Y), (-r, Y)\}$ with **`0`** cross-column relations (**Horn 1**), while lifting into generic $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ matches the exact splitting density $(|B|/p)^2 / 2$ (**Horn 2**: pooled obs/theory **`1.0404`** at $|B| = \lceil p^{2/3}\rceil$, **`0.9928`** at $|B| = \lfloor p/2\rfloor$) `[pcc:unverified]`.
4. **Live `28`-Curve Prime-Field ECDLP Benchmarks (`12b..18b`):** Across `112/112` `pollard_rho_w16_neg`, `28/28` `jac_c2_pullback_rho`, and `28/28` `jac_c2_gaudry_ic` (optimal GTTD `2LP` signed-cycle IC) verified solves, `pollard_rho_w16_neg` (`ops30` slope **`0.4075 [0.346, 0.471]`**, `wall_ms` **`0.4546`**) strictly beats `jac_c2_pullback_rho` (`0.5412`, **`8.38x`** slower at `18b`), `jac_c2_gaudry_ic` (**`1.0316 [0.958, 1.137]`**, **`884.4x`** slower in `ops30` and **`1,580x`** slower in wall time at `18b`), and the idealized `la_ops = 0` harvest bounds (`2LP` **`1.0317`**, `881.6x` loss; plain-IC $|B| = \sqrt{p}$ **`1.4998 [1.496, 1.504]`**) on **`28/28`** curves `[pcc:unverified]`.
5. **Core Lean 4 Certification (`135` Public Theorems, `0 sorry`):** `lean/WeilDescentGhsGenusBound.lean` proves exact Riemann–Hurwitz, `GHS` exponential growth, bielliptic map algebra, the exact ambient-vs-subgroup dichotomy ($2 - 2/g < g/2 \iff g \ge 3$; $2 - 2/g < n/2$ satisfiable iff $n \ge 3$, impossible for ALL $g \ge 2$ at $n \in \{1, 2\}$), and the universal $m = g$ AM-GM floor $p^g / B^{g-1} + B^2 > p$ `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Exact `GHS` Genus Law & Riemann–Hurwitz

| Regime | Degrees Tested | Rabin Irred | Exact Orbit Law (`[pcc:unverified]`) | Min Non-Subfield `m` | `log2(g_min)` | Min `GHS` Genus `g_min` |
|---|---|---:|---|---:|---:|---:|
| Prime field | `n = 1` | exact | `Gal(F_p/F_p) = {1}`, `Res(E) = E` | `1` | `0.0` | `1` (trivial) |
| Composite | `12, 15, 24, 30` | `4/4` | Subfield divisor `d = 3` | `3` (rel) | `2.0` | `3` (tractable) |
| Composite | `16, 20, 32` | `3/3` | Subfield divisor `d = 4` | `4` (rel) | `3.0` | `7` (tractable) |
| Mersenne prime | `31, 127` | `2/2` | `ord_31(2)=5`, `ord_127(2)=7` | `5, 7` | `4.0, 6.0` | `15, 63` |
| Moderate-ord prime | `17, 23, 89` | `3/3` | `ord_n(2) = 8, 11, 11` | `8, 11, 11` | `7.0..10.0` | `127..1,023` |
| Full-order prime | `11, 13, 19, 29, 61, 163` | `6/6` | `ord_n(2) = n - 1` (`0` violations) | `10..162` | `9.0..161.0` | `511 .. 2^161 - 1` |

Across **`120/120`** explicit covers spanning $g \in \{1, 2, 3, 4, 5, 6\}$ (`20`/genus, alternating hyperelliptic $C_g \to \mathbb{P}^1$ and double covers $C_g \to E$ over $p \in \{101, 103, 107, 109, 113\}$), `120/120` verified $\gcd(f, f') = 1$, exact Riemann–Hurwitz $2g + 2d = 2 d g_0 + R + 2$, and exact finite-field Hasse–Weil bounds $|\#C(\mathbb{F}_p) - (p + 1)| \le 2 g \sqrt{p}$ `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: Live `Jac(C_3)` & Composite `E_1(F_{q^3})` Sub-Rho

Exact Cantor–Mumford arithmetic passed **`1,280/1,280`** (`100%`) associativity, commutativity, identity, inverse, and $u \mid (v^2 - f)$ checks (`320` odd $g = 2$, `320` odd $g = 3$, `640` even balanced $g = 2$) `[pcc:unverified]`.

### 3.1 Positive Control B1 — Ambient `Jac(C_3)(F_q)` (`11` Prime-Order Jacobians `10.6b..17.0b`)

| Prime `q` | `#Jac(C_3)(F_q)` | Bits | `GT-1LP` Steps | `GT-1LP` `ops30` | Wiedemann LA `ops30` | Ambient Rho Steps | Ambient Rho `ops30` | Speedup (`Rho/IC`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `11` | `1,543` | `10.59b` | `42` | `43,898` | `862` | `60.0` | `35,712` | `0.81x` |
| `17` | `6,971` | `12.77b` | `59` | `59,274` | `1,402` | `192.5` | `92,235` | `1.56x` |
| `29` | `22,469` | `14.46b` | `128` | `110,980` | `1,806` | `284.8` | `141,325` | `1.27x` |
| `31` | `35,159` | `15.10b` | `126` | `117,639` | `2,046` | `579.8` | `263,027` | **`2.24x`** |
| `41` | `59,699` | `15.87b` | `159` | `134,489` | `2,884` | `850.0` | `385,297` | **`2.86x`** |
| `47` | `107,077` | `16.71b` | `194` | `169,526` | `4,096` | `821.8` | `383,982` | **`2.27x`** |
| `53` | `134,417` | `17.04b` | **`158`** | **`149,399`** | `4,378` | `939.2` | `435,681` | **`2.92x`** |

- **B1 OLS Scaling (`n = 11`):** `GT-1LP + Wiedemann` `ops30` slope **`0.3085 [0.179, 0.397]`** (`steps` `0.3641`) vs ambient `Jac(C_3)` Pollard $\rho$ **`0.5659 [0.518, 0.640]`** (`steps` `0.6105`) — decisive non-overlapping sub-rho separation `[pcc:unverified]`.

### 3.2 Positive Control B2 — Explicit Algebraic Weil Descent `E_1(F_{q^3}) -> Jac(C_3')(F_q)` (`9` Primes `q in {13..89}`)

Because $\dim \mathrm{Res}_{\mathbb{F}_{q^3}/\mathbb{F}_q}(E_1) = 3$ for a non-subfield curve ($j(E_1) \notin \mathbb{F}_q$), the minimum admissible cover genus is $g = 3$ (not $g = 2$, which only accommodates dimension-`2` trace-zero subgroups), giving $2 - 2/3 = 4/3 < 3/2 = n/2 \implies O(q^{4/3}) = O(N^{4/9})$. Across all `9` primes, our $A_4/V_4$ Hilbert-90 descent verified `#E_1(F_{q^3}) == #Jac(C_3')(F_q)`, `144/144` exact $\Phi$ homomorphisms, `9/9` IC and `36/36` rho exact recoveries `[pcc:unverified]`:
- **B2 OLS Scaling (`n = 9`):** Weil-descent `GT-1LP` `ops30` slope **`0.3874 [0.350, 0.472]`** ($R^2 = 0.9788$, strictly `< 0.40`) vs `E_1(F_{q^3})` Pollard $\rho$ `steps` slope **`0.5957 [0.531, 0.672]`** (`ops30` `0.4265`, compressed at `q = 13, 17` where `cof = 16` shrinks $N$ to `137, 313` so `W = 16` table setup competes with the walk). In group steps, Weil-descent IC already beats `E_1(F_{q^3})` Pollard $\rho$ at `q = 61..89` (`540` vs `694.5` steps at `q = 89`), while the `cof = 16` subgroup discount (`4x` on $\sqrt{N}$) plus `Jac(C_3')` generic Cantor–Mumford constant (`~7x` over `EcFq3`) places the raw `ops30` crossover above `q = 89` `[pcc:unverified]`.

---

## 4. Panels 3 & 4 — Cold Prime-Field `E_1(F_p)` Bielliptic Pullback & Live Benchmarks (`28` Curves `12b..18b`)

### 4.1 Panel 3 Two-Horned Obstruction (`28` Curves, `2,800` Homomorphism Checks)
- **Exact Algebraic Embedding:** **`2,800/2,800`** (`100%`) random additions verify $\pi^*(P + Q) = \pi^*(P) + \pi^*(Q)$ in balanced $\mathrm{Jac}(C_2)(\mathbb{F}_p)$ (`0` failures) `[pcc:unverified]`.
- **Horn 1 (Pure-Subgroup Degeneracy):** Across `28,000` subgroup samples, **`14,049/14,049`** (`100%`) splittings of $u(x) = x^2 - X_R$ produce symmetric pairs $(r, Y_R), (-r, Y_R)$ with **`0`** cross-column relations (pure tautologies unless a birthday collision occurs in $O(\sqrt{p})$) `[pcc:unverified]`.
- **Horn 2 (Generic `Jac(C_2)` Splitting Density & Monotone `2 - 2/g` Floor):** Lifting via the complementary $E_2$-randomizer $D_2 = [N]D_{\text{rand}}$ produces genuine generic divisors whose splitting rate over $|B|$ matches $(|B|/p)^2 / 2$ (pooled obs/theory **`1.0404`** at $|B| = \lceil p^{2/3}\rceil$, **`0.9928`** at $|B| = \lfloor p/2\rfloor$). Even $g = 2$ sits at the minimum of $2 - 2/g$ (`1.00 > 0.50`), and raising $g = 2 \to 6$ pushes $2 - 2/g$ monotonically up (`1.00 -> 1.333 -> 1.50 -> 1.60 -> 1.667`) `[pcc:unverified]`.

### 4.2 Panel 4 Head-to-Head ECDLP Benchmarks (`28` Curves `12b..18b`, `100%` Exact Recovery) `[pcc:unverified]`

| Solver | Solves `[pcc:unverified]` | `ops30` OLS Slope `[95% CI]` | `ops30` $R^2$ | `fmul` Slope | `wall_ms` Slope | `18b` Mean `ops30` | `18b` Ratio vs Rho | `18b` Wall (`ms`) |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| **`pollard_rho_w16_neg`** (`E_1`) | `112/112` | **`0.4075`** `[0.346, 0.471]` | `0.864` | `0.4031` | **`0.4546`** | **`36,926`** | **`1.0x`** | **`0.090`** |
| **`jac_c2_pullback_rho`** (`pi*`) | `28/28` | **`0.5412`** `[0.472, 0.612]` | `0.904` | `0.5355` | `0.5672` | `285,821` | **`8.38x`** | `1.39` |
| **`jac_c2_gaudry_ic`** (`2LP`) | `28/28` | **`1.0316`** `[0.958, 1.137]` | `0.925` | `1.0467` | `1.0578` | `30,749,071` | **`884.4x`** | `142.25` |
| **`jac_c2_gaudry_ideal_la0`** (`2LP`) | `28/28` | **`1.0317`** `[0.960, 1.142]` | `0.925` | — | — | `30,652,493` | **`881.6x`** | — |
| **`jac_c2_gaudry_ideal_la0`** (plain $\sqrt{p}$) | `28/28` | **`1.4998`** `[1.496, 1.504]` | `1.000` | — | — | `56.49B` | **`1.53e6x`** | — |

`pollard_rho_w16_neg` strictly wins on **`28/28`** curves against `jac_c2_pullback_rho`, **`28/28`** against `jac_c2_gaudry_ic`, and **`28/28`** against both idealized `la_ops = 0` bounds `[pcc:unverified]`.

---

## 5. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`135` Public Theorems, `0 sorry`)

File: `lean/WeilDescentGhsGenusBound.lean` (`leanprover/lean4:v4.34.1`, `1.334 s` build, `0` warnings, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.

- **Riemann–Hurwitz (`18` theorems):** `rh_genus_ge_one`, `rh_elliptic_ramified_genus_ge_two`, `rh_elliptic_ramification_even`, `rh_bielliptic_double_cover`, `rh_hyperelliptic_p1`, `rh_tower_compose`.
- **GHS Exponential Genus Law (`28` theorems):** `ghsGenus_one`, `ghsGenus_strict_mono`, `ghsGenus_ge_linear`, `ghsGenus_gt_double_linear`, `ghsGenusMin_prime_11..127_mersenne`, `ghs_composite_subfield_smaller`.
- **Bielliptic Map Algebra (`22` theorems over abstract `CommRingLike R`):** `bielliptic_pi_lands_on_E1`, `bielliptic_involution_preserves`, `bielliptic_pi_involution_invariant`, `shortWeierstrass_bielliptic_cover`, `pullback_mumford_vanishes`, `pure_subgroup_symmetric_roots` (Horn 1).
- **Exact `2 - 2/g` Ambient-vs-Subgroup Dichotomy (`25` theorems):** `gt_ge_one`, `gt_gt_half`, `gt_strict_mono`, `ambient_beats_rho_iff` ($\iff g \ge 3$), `prime_field_n1_impossibility`, `quadratic_n2_impossibility`, `cubic_n3_beats_rho_iff` ($\iff g \in \{2, 3\}$), `subgroup_beats_rho_satisfiable_iff` ($\iff n \ge 3$), `ambient_subgroup_inversion_n1`.
- **Exact `m = g` AM-GM Floor & Dimension Unification (`42` theorems):** `ideal_la0_harvest_ge_p`, `gaudry_cost_strictly_dominates_p`, `gaudry_g2_four_thirds_floor`, `gaudry_general_am_gm_floor`, `dimRespecting_n3_unique_genus`, `two_lp_cycle_threshold_dominates_sqrt`, `master_prime_field_weil_descent_obstruction`, `ramified_cover_of_prime_elliptic_cannot_beat_rho` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `18/18` Rabin irred; `0` prime-$n$ orbit violations; composite $g \le 16$; $n = 1 \implies g = 1$; `120/120` RH & Hasse–Weil | `18/18` Rabin; `0` violations; composite $g_{\text{sub}} \in \{3, 7\}$; `n = 1 -> g = 1`; `120/120` exact RH & Hasse–Weil | **Confirmed** `[pcc:unverified]` |
| **P2** | `>= 1,200` Cantor checks; B1 & B2 `100%` verified, IC `ops30` slope `< 0.45`, beating rho on top rungs | `1,280/1,280` Cantor; B1 `0.3085` (`2.92x` `ops30` win @ `q=53`); B2 `0.3874` (`< 0.40`, wins in steps `540` vs `694.5` @ `q=89`; `ops30` crossover `> q=89` due to `cof=16` + `Jac(C_3')` constant) | **Confirmed on slopes & B1 ops; B2 ops crossover caveat noted** `[pcc:unverified]` |
| **P3** | `2,800/2,800` $\pi^*$ hom; `100%` subgroup symmetric degeneracy; generic splitting ratio `[0.90, 1.10]` | `2,800/2,800` hom; `14,049/14,049` sym (`0` cross-col); pooled obs/thy `1.0404` (`p^{2/3}`), `0.9928` (`p/2`) | **Confirmed** `[pcc:unverified]` |
| **P4** | `112/112` rho + `28/28` pb + `28/28` IC verified; IC & `la=0` slopes `>= 0.90`; rho beats all on `28/28` | `100%` verified; rho `0.4075` (slightly below `0.45` due to `12b` table setup, `wall_ms` `0.4546`), pb `0.5412`, 2LP IC `1.0316` (`884.4x` loss @ `18b`), `la=0` `1.0317`/`1.4998`; rho wins `28/28` | **Confirmed** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `< 15 s`, `>= 105` theorems, `0 sorry`, standard axioms | `135` public theorems, `0 sorry`, `1.334 s`, `[propext, Classical.choice, Quot.sound]` | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PGHS-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/{field,gf2,jac,weil_fq3,gaudry_ic,lib,main}.rs`, `lean/WeilDescentGhsGenusBound.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0934Z-prime-weil-descent-ghs-genus-bound.json`, `benchmarks/20261225-prime-weil-descent-ghs-genus-bound/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave82d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
