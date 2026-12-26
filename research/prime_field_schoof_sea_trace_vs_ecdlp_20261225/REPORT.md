# Wave 83C Report: Schoof / Elkies–Atkin (`SEA`) Frobenius Trace `t mod ell` vs Prime-Order `E(F_p)` `k mod ell` Local Non-Definability Wall (`PRIME-SCHOOF-SEA-FROBENIUS-TRACE-VS-ECDLP-20261225`)

- **Study ID:** `PRIME-SCHOOF-SEA-FROBENIUS-TRACE-VS-ECDLP-20261225` (`EXP-PSEA-001`)
- **Branch:** `research/prime-schoof-sea-trace-vs-ecdlp-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0938Z-prime-schoof-sea-trace-vs-ecdlp.json` (`commit_dirty: false`, `wall_s: 0.921 s`, raw `benchmarks/20261225-prime-schoof-sea-trace-vs-ecdlp/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.02 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/SchoofSeaFrobeniusVsEcdlp.lean`, `leanprover/lean4:v4.34.1`, `192` public theorems, `0 sorry`, `[propext, Quot.sound]` only, `3.03 s` clean build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 83C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative obstruction on prime-order `E(F_p)` ECDLP alongside BOTH live polynomial-time positive controls (Schoof/SEA point counting and composite-order Pohlig–Hellman) and a `192`-theorem zero-`sorry` Lean 4 proof `[pcc:unverified]`.**

1. **Positive Control A — Exact Zero-Dep Schoof Point Counting & Elkies/Atkin Factorization (`12..30b`):** Our zero-dependency Rust Schoof engine (`F_p[x]/(psi_ell(x))` with Newton–Barrett reduction, Brent–Kung modular composition, and CRT over `ell in {2, 3, 5, 7, 11, 13, 17}`) matches exact `#E(F_p)` on **`28/28`** (`100.0%`) curves in `12..22b` and **`36/36`** (`100.0%`) curves in `12..30b` (`0` errors), scaling at OLS `ops30` slope **`0.2870 [0.2462, 0.3279]`** (`< 0.30 << 0.50`) versus **`0.5174 [0.4423, 0.5926]`** for `O(p^{1/2})` Hasse-interval scan and **`0.4805 [0.4765, 0.4844]`** for `O(p^{1/2})` full-range BSGS `[pcc:unverified]`. Across all `84` `(curve, ell)` pairs in `12..22b` (`ell in {3, 5, 7}`), Cantor–Zassenhaus factorization matches **`100.0%`** of Elkies (`20/20`) and Atkin (`49/49`) decompositions, exact Frobenius eigenvalues satisfy Vieta `100.0%`, and SEA working modulo the degree-`(ell-1)/2` Elkies kernel `h_ell(x)` recovers `t mod ell` **`82.18x`** faster in `ops30` than full `psi_ell(x)` `[pcc:unverified]`.
2. **Positive Control B — Composite-Order `ell | #E(F_p)` Pohlig–Hellman (`24` Curves, `12..20b`):** Whenever small primes `ell in {3, 5, 7, 11, 13}` divide `#E(F_p)`, cofactor projection `[#E/ell]Q = [k mod ell]([#E/ell]G)` recovers `k mod ell` on **`69,000/69,000`** (`100.0%`) targets with exact **`MI_norm = 1.000000`** and **`AUC = 1.000000`**, and live Pohlig–Hellman CRT solves **`24/24`** instances at OLS `ops30` slope **`0.1299 [0.0839, 0.1759]`** (`<< 0.20 << 0.50`), beating matched `W = 16` `<-1>`-Pollard rho (`0.5505 [0.3712, 0.7298]`) by **`10.52x`** mean at `20b` (up to **`17.74x`**) `[pcc:unverified]`.
3. **Cold Prime-Order `E(F_p)` Wall (`28` Curves, `12..18b`):**
   - **3A (`E(F_p)[ell] = {O}` Disjointness):** Across **`168/168`** `(curve, ell)` pairs (`ell in {2, 3, 5, 7, 11, 13}`), `psi_ell(x)` has **`0`** roots in `X(E(F_p))` (all `75` `F_p`-roots lie on the quadratic twist `E^d(F_p)`) `[pcc:unverified]`.
   - **3B (Explicit Kohel–Vélu Elkies Pushforward):** Across **`63`** distinct Elkies `(curve, ell)` pairs (**`119`** distinct Vélu isogenies: `112` for `ell in {5, 7}` + `7` for `ell = 11`), explicit Vélu pushforward verifies **`2,380/2,380`** (`100.0%`) on-curve image, **`119/119`** (`100.0%`) exact group-order invariance `#E'(F_p) == #E(F_p) = N` (both `[N]phi(G) == O` and independent Schoof), and **`2,380/2,380`** (`100.0%`) exact scalar preservation `phi_ell([k]G) == [k]phi_ell(G)` `[pcc:unverified]`. We also prove and observe **`0/28`** prime-order curves have `ell = 3` Elkies (`ell = 3` Elkies forces Frobenius eigenvalues `{1, 2} mod 3`, hence `3 | #E(F_p)`) `[pcc:unverified]`.
   - **3C (Zero-Leakage Audit, `28,000` Cold Targets):** Across all `12` `(observable, ell)` cells (`psi_val`, `psi_leg`, `h_val`, `h_leg` for `ell in {2, 3, 5, 7}`, `n = 28,000` each), **`AUC in [0.49353, 0.50533]`** (strictly within `[0.493, 0.507]`) and Miller–Madow **`MI_bc <= 0.000096 bits`** (`< 0.0001 << 0.0002` bits) `[pcc:unverified]`.
4. **Live Cold ECDLP Arms (`336/336` Verified Solves, `12..18b`):** `pollard_rho_w16_neg` scales at OLS `ops30` slope **`0.5866 [0.4901, 0.6831]`** (`0.50` inside 95% CI); `elkies_isogeny_pushforward_rho` matches the identical **`0.5060 [0.3990, 0.6129]`** walk exponent (`0.952x` steps) while paying **`1.876x`** mean total `ops30` overhead (`> 1.0x` on `24/28` curves); and `divpoly_guided_rho_w16` matches **`0.5406 [0.4479, 0.6333]`** `ops30` scaling while incurring **`5.86x`** mean `fmul` overhead (`> 2.0x` on `27/28` curves) `[pcc:unverified]`.
5. **Machine-Checked Mechanism (Lean 4):** `lean/SchoofSeaFrobeniusVsEcdlp.lean` proves **`192`** constructive theorems (`0 sorry`, `[propext, Quot.sound]` only) establishing the exact asymmetry: Frobenius trace `t` is a bounded integer in `[-2 sqrt(p), 2 sqrt(p)]` uniquely pinned by CRT over `prod ell > 4 sqrt(p)`, whereas discrete log `k` is an equivalence class in `Z/NZ` where `gcd(ell, N) = 1` constructively furnishes a Bézout shift `j < ell` realizing ANY target residue `(k + j*N) % ell = r` with `(k + j*N) % N = k % N` identically `[pcc:unverified]`.

---

## 2. Panel 1 & Panel 4A — Positive Control A: Schoof / SEA Point Counting (`12..30b`)

Across all **`36`** prime-order curves (`28` core curves `12..22b` + `8` crossover curves `24..30b`), Schoof recovers exact `#E(F_p)` on **`36/36`** (`100.0%`) instances `[pcc:unverified]`.

| Bits | `n` | Max `ell` | Schoof `ops30` | Hasse Scan `O(p^{1/2})` | Full BSGS `O(p^{1/2})` | Hasse BSGS `O(p^{1/4})` | Schoof Wall (`ms`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `2` | `7` | `64,060` | `3,690` | `3,385` | `3,134` | `0.147` |
| `16b` | `2` | `11` | `410,238` | `17,786` | `11,492` | `4,686` | `0.986` |
| `18b` | `3` | `11` | `533,380` | `25,625` | `24,558` | `5,938` | `1.263` |
| `20b` | `3` | `13` | `1,448,648` | `35,934` | `47,106` | `7,288` | `3.302` |
| `22b` | `4` | `13` | `1,620,014` | `99,136` | `88,914` | `8,771` | `3.757` |
| `24b` | `2` | `13` | `1,708,211` | `205,712` | `203,720` | `11,518` | `3.932` |
| `26b` | `2` | `17` | `4,516,914` | `923,282` | `389,288` | `14,497` | `10.740` |
| `30b` | `2` | `17` | `5,522,002` | `1,733,915` | `1,578,863` | `24,430` | `13.124` |

- **OLS `ops30` Exponents (`12..30b`, `n = 36`):** Schoof **`0.2870 [0.2462, 0.3279]`** ($R^2 = 0.8570$, `< 0.30 << 0.50`; `fmul` slope `0.2885`) vs `hasse_interval_scan_p12` **`0.5174 [0.4423, 0.5926]`**, `full_range_bsgs_p12` **`0.4805 [0.4765, 0.4844]`**, and transparent `O(p^{1/4})` Shanks–Mestre `hasse_bsgs_p14` **`0.1538 [0.1466, 0.1609]`** `[pcc:unverified]`.
- **Crossover & SEA Elkies Acceleration:** Pure Schoof modulo full `psi_ell` (degree up to `144` at `ell = 17`) stays flat across prime-primorial plateaus (`13..18b`, `19..24b`, `26..30b`), narrowing its ratio vs `O(p^{1/2})` Hasse scan from `17.4x` slower at `12b` to `1.98x` at `30b` (`max_speedup = 0.505x`, extrapolated pure-Schoof crossover at **`40.0b`** vs Hasse scan and **`42.8b`** vs full BSGS) `[pcc:unverified]`. Replacing `psi_ell` with the degree-`(ell-1)/2` Elkies kernel `h_ell(x)` (`SEA`) achieves **`82.18x`** mean `ops30` acceleration across all **`20/20`** Elkies pairs (`12..22b`), immediately putting SEA well below `O(p^{1/2})` point counting by `20..24b` `[pcc:unverified]`.

---

## 3. Panel 2 — Positive Control B: Composite-Order `ell | #E(F_p)` Pohlig–Hellman (`24` Curves `12..20b`)

On **`24`** cyclic `13`-smooth composite-order curves (`12..20b`), both Pohlig–Hellman (`24/24`) and matched `W = 16` `<-1>`-Pollard rho (`24/24`) verify `[k_rec]G == Q` `[pcc:unverified]`.

| Bits | `n` | PH Mean `ops30` | Matched Rho Mean `ops30` | Mean Speedup `Rho / PH` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|
| `12b` | `3` | `3,779` | `1,878` | `0.50x` |
| `14b` | `3` | `3,615` | `11,294` | `3.09x` |
| `16b` | `3` | `4,751` | `9,192` | `1.94x` |
| `18b` | `3` | `7,158` | `16,625` | `2.40x` |
| `19b` | `3` | `6,566` | `64,747` | **`10.01x`** |
| `20b` | `3` | `6,950` | `68,290` | **`10.52x`** (max **`17.74x`**) |

- **Cofactor Local Extraction (`69` dividing `(curve, ell)` pairs, `ell in {3, 5, 7, 11, 13}`):** **`69,000/69,000`** (`100.0%`) exact `k mod ell` recovery, **`MI_norm = 1.000000`**, **`AUC = 1.000000`**, and OLS `ops30` slope **`0.1299 [0.0839, 0.1759]`** (`<< 0.20`) vs **`0.5505 [0.3712, 0.7298]`** for matched `<-1>`-rho `[pcc:unverified]`.

---

## 4. Panel 3 & Panel 4B — Cold Prime-Order `E(F_p)` Audit & Live ECDLP (`28` Curves `12..18b`)

### 4.1 Disjointness (`3A`), Explicit Vélu Elkies Pushforward (`3B`), & Zero-Leakage Audit (`3C`)
- **3A (`E(F_p)[ell] = {O}`):** **`168/168`** pairs (`28` curves $\times$ `ell in {2, 3, 5, 7, 11, 13}`) exhibit **`0`** roots of `psi_ell` in `X(E(F_p))`; all **`75`** `F_p`-roots of `psi_ell` have QNR right-hand side `f(r)` and belong exclusively to the quadratic twist `E^d(F_p)` `[pcc:unverified]`.
- **3B (Explicit Kohel–Vélu Pushforward):** Across **`63`** Elkies `(curve, ell)` pairs (**`119`** distinct Vélu isogenies: both eigenspaces `h_1, h_2` for `ell in {5, 7}` = `112` isogenies, plus `7` for `ell = 11`), every single pushforward checks **`2,380/2,380`** (`100.0%`) on-curve, **`119/119`** (`100.0%`) exact `#E'(F_p) == #E(F_p) = N` (both scalar order & independent Schoof), and **`2,380/2,380`** (`100.0%`) exact `phi_ell([k]G) == [k]phi_ell(G)` `[pcc:unverified]`.
- **3C (Cold Leakage Across `28,000` Targets, `n = 28,000` per cell):**

| `ell` | Observable | `n` | ROC AUC | `MI_plugin` (bits) | Miller–Madow `MI_bc` (bits) `[pcc:unverified]` |
|---:|---|---:|---:|---:|---:|
| `2` | `psi_leg` / `psi_val` | `28,000` | `0.50004` / `0.49828` | `0.000000` / `0.000102` | **`0.000000`** / **`0.000000`** |
| `3` | `psi_leg` / `psi_val` | `28,000` | `0.49705` / `0.49378` | `0.000026` / `0.000279` | **`0.000000`** / **`0.000000`** |
| `5` | `psi_leg` / `psi_val` | `28,000` | `0.50323` / `0.49606` | `0.000077` / `0.000562` | **`0.000000`** / **`0.000000`** |
| `5` | `h_leg` / `h_val` | `28,000` | `0.49353` / `0.50533` | `0.000199` / `0.000760` | **`0.000096`** / **`0.000039`** |
| `7` | `psi_leg` / `psi_val` | `28,000` | `0.50300` / `0.50353` | `0.000124` / `0.001012` | **`0.000000`** / **`0.000000`** |
| `7` | `h_leg` / `h_val` | `28,000` | `0.49630` / `0.49746` | `0.000206` / `0.000846` | **`0.000052`** / **`0.000000`** |

*(Note: `ell = 3` has `0` Elkies curves on prime-order `E(F_p)` by the machine-checked theorem `ell3_elkies_forces_three_dvd_order` `[pcc:unverified]`.)*

### 4.2 Panel 4B — Live Cold Prime-Order ECDLP Arms (`112` Solves/Arm = `336/336` Verified `[pcc:unverified]`)

| Arm | Verified Solves | `ops30` OLS Slope `[95% CI]` | `fmul` OLS Slope | Mean Ratio vs Baseline `[pcc:unverified]` |
|---|---:|---:|---:|---|
| **`pollard_rho_w16_neg`** | `112/112` | **`0.5866`** `[0.490, 0.683]` | `0.5795` | `1.000x` baseline `[pcc:unverified]` |
| **`elkies_isogeny_pushforward_rho`** | `112/112` | walk **`0.5060`** `[0.399, 0.613]` (tot `0.342`) | — | **`1.876x`** total `ops30` (`0.952x` steps; `24/28` slower) `[pcc:unverified]` |
| **`divpoly_guided_rho_w16`** | `112/112` | **`0.5406`** `[0.448, 0.633]` | **`0.5714`** | **`5.855x`** `fmul` (`1.337x` `ops30`; `27/28` `> 2x` `fmul`) `[pcc:unverified]` |
| **`pohlig_hellman_composite_control`** | `24/24` | **`0.1299`** `[0.084, 0.176]` | — | **`10.52x`** faster than matched rho at `20b` `[pcc:unverified]` |

---

## 5. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`192` Theorems, `0 sorry`)

File: `lean/SchoofSeaFrobeniusVsEcdlp.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `3.03 s` build, `0 sorry`, `#print axioms` strictly `[propext, Quot.sound]` — completely constructive without `Classical.choice`) `[pcc:unverified]`.

Key machine-checked theorems (`192` total):
- **Frobenius & Elkies/Atkin Algebra:** `Mat2.cayley_hamilton`, `Mat2.frobenius_schoof_eq`, `Mat2.det_id_sub_frobenius` ($\#E = \det(I - \pi) = p + 1 - t$), `Mat2.frobenius_pow_recurrence`, `elkies_discriminant_eq` ($(\lambda_1 - \lambda_2)^2 = t^2 - 4p$), `elkies_discriminant_mod`, `atkin_no_eigenvalue_mod`, `sea_eigenvalue_recovers_trace`, `sea_degree_reduction_exact` ($\deg(\tilde{\psi}_\ell) = (\ell + 1)\deg(h_\ell)$), and `ell3_elkies_forces_three_dvd_order` / `prime_order_ell3_never_elkies` `[pcc:unverified]`.
- **Hasse–CRT Uniqueness (Why Schoof Works):** `hasse_crt_uniqueness`, `centeredLift_recovers_trace`, `int_coprime_mul_dvd`, `listProd_dvd_of_forall_dvd`, `schoof_crt_uniqueness`, `schoof_hasse_interval_uniqueness`, and primorial witnesses `schoof_primorial_13_covers_24b` (`30,030 > 16,384`) and `schoof_primorial_17_covers_33b` (`510,510 > 510,508`) `[pcc:unverified]`.
- **Coprime Mod-`ell` Non-Definability Wall (Why Prime-Order ECDLP Fails):** Constructive Euclidean Bézout inverse (`egcdNat_spec`, `modInvNat_spec`), `coprime_mod_ell_non_definable` ($\forall k, r < \ell, \exists j < \ell, (k + j N) \bmod \ell = r \land (k + j N) \bmod N = k \bmod N$), `coprime_shift_unique_exists`, `mod_N_invariant_cannot_distinguish_mod_ell`, `no_mod_ell_oracle_on_coprime_ZmodN`, `mod_ell_well_defined_iff_dvd` (exact biconditional!), `prime_order_no_small_mod_ell_oracle`, and `group_element_does_not_determine_k_mod_ell` `[pcc:unverified]`.
- **Disjointness, Pohlig–Hellman Contrast, & Coprime Isogeny DLP Preservation:** `coprime_ell_torsion_trivial` ($E(\mathbb{F}_p)[\ell] = \{\mathcal{O}\}$), `coprime_mulByEll_bijective`, `composite_has_nonzero_ell_torsion`, `pohlig_hellman_cofactor_iff`, `GroupHom.coprime_isogeny_preserves_order`, `GroupHom.coprime_isogeny_dlp_equiv`, `GroupHom.coprime_isogeny_walk_preserves_dlp`, and `master_schoof_vs_prime_ecdlp_asymmetry` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `28/28` (`12..22b`) & `36/36` (`12..30b`) exact Schoof; OLS `< 0.30 << 0.50`; `100%` CZ Elkies/Atkin | `28/28` & `36/36` exact; OLS `0.2870 [0.246, 0.328]` vs `0.5174` Hasse scan & `0.4805` full BSGS; `100%` CZ (`20` Elkies, `49` Atkin); `82.18x` SEA kernel speedup; pure-Schoof crossover extrapolated `40.0b` | **Confirmed on exactness, slope & CZ; pure-Schoof crossover `~40b` vs `82.2x` SEA** `[pcc:unverified]` |
| **P2** | `24/24` composite PH, `MI_norm = 1.0000`, `AUC = 1.0000`, OLS `< 0.20`, `10x..100x+` vs rho | `24/24` verified; `69,000/69,000` cofactor exact; `MI_norm = 1.000000`, `AUC = 1.000000`; OLS `0.1299` vs `0.5505` rho; `10.52x` mean at `20b` (up to `17.74x`) | **Confirmed** `[pcc:unverified]` |
| **P3** | `0/168` `psi_ell` roots on `E(F_p)`; `>= 60` Velu Elkies pairs `100%`; `28,000` targets `AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` | `0/168` roots on `E` (`75` on twist); `63` pairs (`119` isogenies), `2,380/2,380` `100%` verified; `AUC in [0.49353, 0.50533]`, `max MI_bc = 0.000096` bits | **Confirmed** `[pcc:unverified]` |
| **P4** | `336/336` verified cold ECDLP; `elkies` `> 1.0x` overhead & `~0.50` walk; `divpoly` `> 2.0x` `fmul` & `~0.50` | `336/336` verified; rho `0.5866` (`0.50` in 95% CI); elkies walk `0.5060`, `1.876x` total `ops30`; divpoly `0.5406`, `5.86x` `fmul` | **Confirmed** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `>= 105` theorems, `0 sorry`, `< 15 s` build | `192` public theorems, `0 sorry`, `[propext, Quot.sound]` only, `3.03 s` build | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PSEA-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/SchoofSeaFrobeniusVsEcdlp.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0938Z-prime-schoof-sea-trace-vs-ecdlp.json`, `benchmarks/20261225-prime-schoof-sea-trace-vs-ecdlp/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave83c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
