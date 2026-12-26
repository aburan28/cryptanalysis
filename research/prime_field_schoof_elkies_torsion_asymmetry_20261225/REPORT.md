# Wave 68D Report: Prime-Field Schoof–Elkies `ell`-Torsion Point-Counting vs Prime-Order ECDLP `k mod ell` Asymmetry (`PRIME-SCHOOF-ELKIES-TORSION-ASYMMETRY-20261225`)

- **Study ID:** `PRIME-SCHOOF-ELKIES-TORSION-ASYMMETRY-20261225` (`EXP-PSET-001`)
- **Branch:** `research/prime-schoof-elkies-torsion-asymmetry-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0400Z-prime-schoof-elkies-torsion-asymmetry.json` (`commit_dirty: false`, `wall_s: 3.654 s`, raw `benchmarks/20261225-prime-schoof-elkies-torsion-asymmetry/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.16 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/SchoofElkiesTorsionAsymmetry.lean`, `leanprover/lean4:v4.34.1`, `125` constructive proved theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build` in `9.08 s`) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 68D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed sharp structural asymmetry: polynomial-time Schoof–Elkies $\ell$-torsion machinery recovers $t_E \bmod \ell$ and exact $\#E(\mathbb{F}_p)$ with `100.0%` certainty (`24/24` curves, `120/120` Elkies–Atkin splitting checks) and recovers $k \bmod \ell$ with `100.0%` certainty on composite $\ell \mid \#E$ controls (`160/160`), yet leaks `0` bits of $k \bmod \ell$ on prime-order $E(\mathbb{F}_p)$ ECDLP (`1,968/1,968` rigid unique roots, `24,576`-point null `mean MI = 0.000160` bits, `max |Z| = 1.899`) `[pcc:unverified]`.**

1. **Panel 1A — Live Schoof & Elkies–Atkin Positive Control (`24` prime-order curves `12..20b`, $\ell \in \{2, 3, 5, 7, 11, 13\}$):** Our zero-dependency Rust polynomial engine over $R_\ell = \mathbb{F}_p[x]/(\tilde\psi_\ell(x))$ recovers exact $t_E \bmod \ell$ and exact CRT group order `#E(F_p) = p + 1 - t_E` ($\prod \ell = 30{,}030 > 4\sqrt{p}$) on **`24/24` (`100.0%`)** curves, and confirms **`120/120` (`100.0%`)** exact agreement with the Elkies–Atkin splitting criterion across all `24 x 5` `(curve, odd ell)` pairs (`40` split Elkies with `2` distinct degree-$(\ell-1)/2$ eigenfactors, `19` ramified Elkies with degree-$(\ell-1)/2$ eigenfactor, `61` Atkin inert with `0` factors of degree $(\ell-1)/2$) `[pcc:unverified]`.
2. **Panel 1B — Live Composite $\ell \mid \#E$ Pohlig–Hellman Control (`16` cyclic curves `14..20b`, $15{,}015 \mid \#E$):** On all `16` composite curves across $\ell \in \{3, 5, 7, 11, 13\}$, $O(\sqrt{\ell})$ Pohlig–Hellman recovers exact `k mod ell` on **`160/160` (`100.0%`)** targets, AND the $\ell$-division polynomial root count $\deg\gcd(x^p - x, \phi_\ell(x) - x(Q)\tilde\psi_\ell(x)^2)$ equals **`ell`** on **`80/80` (`100.0%`)** targets with $k \equiv 0 \pmod \ell$ and **`0`** on **`80/80` (`100.0%`)** targets with $k \not\equiv 0 \pmod \ell$ `[pcc:unverified]`.
3. **Panel 2 — Prime-Order Preimage Rigidity & Elkies Blindness (`24` curves `12..20b`):** When $\gcd(N, \ell) = 1$, **`1,968/1,968` (`100.0%`)** targets spanning every residue class $k \bmod \ell \in \{0, \dots, \ell - 1\}$ yield **exact root count `1`** equal to $x([\ell^{-1} \bmod N]Q)$, annihilating the composite $\ell$-divisibility detector; across **`24,576`** prime-order points (`1,024`/curve) and `6` observables derived from $\psi_\ell(x(Q))$, Elkies eigenfactors $f_\ell(x(Q))$, Legendre symbols, and $x([\ell]Q) - x(Q)$, all `36` `(observable, ell)` cells match uniform randomness (`mean MI = 0.000160` bits, `max MI = 0.000441` bits, `max |Z_prop| = 1.899 < 2.0`, `max |Z_chi2| = 1.905`, `max |AUC - 0.500| = 0.00856`) `[pcc:unverified]`.
4. **Panel 3 — Polylog Schoof vs $\Omega(\sqrt{N})$ Pollard $\rho$ & Lean 4 Obstruction:** Live Schoof point-counting scales flatly in $\log_2(N)$ with OLS `ops30` slope **`0.1291 [0.0328, 0.2254]`** (`wall_ms` slope **`0.0786 [-0.0314, 0.1886]`**) against matched cold $W = 16$ Pollard $\rho$ (**`64/64` verified**, `768 B` RAM, `ops30` slope **`0.4591 [0.3765, 0.5417]`**, `wall_ms` slope **`0.5215 [0.4416, 0.6014]`**, **`5.39 sigma`** separation in `ops30`). `lean/SchoofElkiesTorsionAsymmetry.lean` proves **`125`** constructive theorems (`0 sorry`) certifying `Hom(Z/NZ, Z/ell Z) = 0`, `k + N` residue non-invariance, unique $\ell$-division preimage rigidity, the bidirectional Elkies discriminant criterion, and Schoof CRT trace uniqueness `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls: Live Schoof–Elkies & Composite Pohlig–Hellman

### 2.1 Control 1A: Zero-Dep Schoof Point-Counting & Elkies–Atkin Splitting (`24` Prime-Order Curves)

Across all `24` prime-order curves (`12..20b`, representative rows below), evaluating Frobenius $\pi(x, y) = (x^p, F(x)^{(p-1)/2} y)$ inside $R_\ell = \mathbb{F}_p[x]/(\tilde\psi_\ell(x))$ for $\ell \in \{2, 3, 5, 7, 11, 13\}$ recovered exact `t_E` and `#E(F_p)` on **`24/24` (`100.0%`)** curves and exact Elkies–Atkin splitting on **`120/120` (`100.0%`)** `(curve, odd ell)` pairs (`40` split Elkies $\chi = +1$, `19` ramified Elkies $\chi = 0$, `61` Atkin inert $\chi = -1$) `[pcc:unverified]`.

| Curve | Bits | Prime `p` | Exact `#E(F_p)` | Exact `t_E` | Schoof `t_E` | `t_E mod {2,3,5,7,11,13}` | Elkies/Atkin Match | Schoof `ops30` `[pcc:unverified]` | Wall (`ms`) |
|---:|---:|---:|---:|---:|---:|---|---|---:|---:|
| `0` | `12b` | `3,079` | `3,109` | `-29` | `-29` | `(1,1,1,6,4,10)` | `5/5` (`2` split, `2` ram, `1` Atk) | `2,845,865` | `7.46` |
| `6` | `14b` | `9,151` | `9,277` | `-125` | `-125` | `(1,1,0,1,7,5)` | `5/5` (`3` split, `2` ram, `0` Atk) | `5,163,861` | `14.31` |
| `12` | `16b` | `33,469` | `33,289` | `+181` | `+181` | `(1,1,1,6,5,12)` | `5/5` (`1` split, `3` ram, `1` Atk) | `3,211,090` | `6.45` |
| `18` | `18b` | `181,253` | `180,679` | `+575` | `+575` | `(1,2,0,1,3,3)` | `5/5` (`0` split, `1` ram, `4` Atk) | `3,038,228` | `11.26` |
| `23` | `20b` | `601,333` | `600,833` | `+501` | `+501` | `(1,0,1,4,6,7)` | `5/5` (`2` split, `0` ram, `3` Atk) | `7,878,040` | `14.24` |

### 2.2 Control 1B: Composite-Order $\ell \mid \#E$ Pohlig–Hellman & $\ell$-Division Detector (`16` Curves, `160/160`)

Across `16` cyclic composite curves (`14..20b`, $15{,}015 = 3 \cdot 5 \cdot 7 \cdot 11 \cdot 13 \mid \#E$, e.g. `14b` `#E = 15,015`, `16b` `#E = 60,060`, `18b` `#E = 165,165`, `20b` `#E = 585,585`), testing `2` targets per `(curve, ell)` (`160` targets total) confirms `[pcc:unverified]`:
- **`160/160` (`100.0%`)** exact `k mod ell` recovery via $O(\sqrt{\ell})$ Pohlig–Hellman on `[#E/ell]Q = [k mod ell]([#E/ell]G)` `[pcc:unverified]`.
- **`80/80` (`100.0%`)** targets with $k \equiv 0 \pmod \ell$ produce **exact $\ell$ $\mathbb{F}_p$-roots** of $\phi_\ell(x) - x(Q)\tilde\psi_\ell(x)^2 = 0$ `[pcc:unverified]`.
- **`80/80` (`100.0%`)** targets with $k \not\equiv 0 \pmod \ell$ produce **exact `0` $\mathbb{F}_p$-roots**, giving a deterministic `100.0%` $k \equiv 0 \pmod \ell$ detector whenever $\ell \mid \#E$ `[pcc:unverified]`.

---

## 3. Panel 2 — Prime-Order `E(F_p)` Preimage Rigidity & Elkies Statistical Blindness

### 3.1 Panel 2A: Unique $\ell$-Division Preimage Rigidity (`1,968/1,968`)

On cold prime-order $E(\mathbb{F}_p)$ (`24` curves, $\gcd(N, \ell) = 1$), testing `2` targets per residue class $k \bmod \ell \in \{0, \dots, \ell - 1\}$ across all `6` primes confirms complete collapse of the $\ell$-divisibility detector `[pcc:unverified]`:

| Torsion Prime `ell` | Degree of `P_{ell,Q}` | Residue Classes Covered | Targets Tested | Exact `1` `F_p`-Root `[pcc:unverified]` | Exact `x([ell^-1 mod N]Q)` Match |
|---:|---:|---:|---:|---:|---:|
| `2` | `4` | `2` (`0..1`) | `96` | **`96 / 96` (`100.0%`)** | **`96 / 96` (`100.0%`)** |
| `3` | `9` | `3` (`0..2`) | `144` | **`144 / 144` (`100.0%`)** | **`144 / 144` (`100.0%`)** |
| `5` | `25` | `5` (`0..4`) | `240` | **`240 / 240` (`100.0%`)** | **`240 / 240` (`100.0%`)** |
| `7` | `49` | `7` (`0..6`) | `336` | **`336 / 336` (`100.0%`)** | **`336 / 336` (`100.0%`)** |
| `11` | `121` | `11` (`0..10`) | `528` | **`528 / 528` (`100.0%`)** | **`528 / 528` (`100.0%`)** |
| `13` | `169` | `13` (`0..12`) | `624` | **`624 / 624` (`100.0%`)** | **`624 / 624` (`100.0%`)** |
| **Total** | `4..169` | `41` | **`1,968`** | **`1,968 / 1,968` (`100.0%`)** | **`1,968 / 1,968` (`100.0%`)** |

### 3.2 Panel 2B: Elkies Eigenfactor & $\psi_\ell$ Statistical Blindness (`24,576` Points, `6` Observables)

Across `24,576` prime-order points (`1,024` points per curve $\times$ `24` curves) and all `36` `(observable, ell)` cells (`6` observables $\times$ `6` primes), every observable is statistically indistinguishable from independent noise relative to $k \bmod \ell$ `[pcc:unverified]`:

| Observable | Mean MI (`bits`) `[pcc:unverified]` | Max `|Z_prop|` (across `6` primes) | Mean ROC `AUC` (`k=0` vs `k!=0`) | Verdict |
|---|---:|---:|---:|---|
| `psi_legendre` (`(psi_ell(x(Q)) | p)`) | `0.000139` | `1.7570` | `0.49943` | Null (`0.000` bits) `[pcc:unverified]` |
| `psi_lsb` (`psi_ell(x(Q)) & 1`) | `0.000124` | `1.1765` | `0.49943` | Null (`0.000` bits) `[pcc:unverified]` |
| `elkies_f_legendre` (`(f_ell(x(Q)) | p)`) | `0.000195` | `1.8274` | `0.49931` | Null (`0.000` bits) `[pcc:unverified]` |
| `elkies_f_lsb` (`f_ell(x(Q)) & 1`) | `0.000199` | `1.3523` | `0.49931` | Null (`0.000` bits) `[pcc:unverified]` |
| `mul_diff_legendre` (`(x([ell]Q)-x(Q) | p)`) | `0.000196` | `1.8990` | `0.49978` | Null (`0.000` bits) `[pcc:unverified]` |
| `mul_diff_lsb` (`(x([ell]Q)-x(Q)) & 1`) | `0.000110` | `1.4874` | `0.49978` | Null (`0.000` bits) `[pcc:unverified]` |

- **Pooled 36-cell summary:** `mean_MI = 0.000160` bits (`max_MI = 0.000441` bits, matching the theoretical finite-sample null bias $(\ell - 1)/(2 n \ln 2)$), `max |Z_prop| = 1.8990` (`< 2.0`, far below Bonferroni `3.20`), `max |Z_chi2| = 1.9049`, and `max |AUC - 0.500| = 0.00856` `[pcc:unverified]`.
- **Elkies-only subset ($\chi_\ell \in \{0, +1\}$, explicit degree-$(\ell-1)/2$ eigenfactors $f_\ell(x)$):** `8,192..13,312` points per odd prime $\ell \in \{3, 5, 7, 11, 13\}$ yield `max |Z_prop| = 1.7871`, `max MI = 0.000573` bits, and `AUC in [0.4897, 0.5124]` (`max |AUC - 0.500| = 0.0124`) `[pcc:unverified]`.

---

## 4. Panel 3 — Polylog Schoof Point-Counting vs $\Omega(\sqrt{N})$ Cold Pollard $\rho$

Across the `24` prime-order curves (`12..20b`), live Schoof point-counting (`median` of `3` runs per curve) and matched cold Teske $W = 16$ Pollard $\rho$ (`64/64` verified `[k_rec]G == Q`, `768 B` constant working RAM) separate cleanly in log-log OLS scaling against $\log_2(N)$ `[pcc:unverified]`:

| Method | Metric | OLS Slope vs `log2(N)` `[95% CI]` `[pcc:unverified]` | $R^2$ | Asymptotic Regime |
|---|---|---:|---:|---|
| **Schoof `#E(F_p)` (`ell <= 13`)** | `ops30` | **`0.1291`** `[0.0328, 0.2254]` | `0.2600` | Polylogarithmic $O(\log^4 p)$ (flat in $\log_2 N$) `[pcc:unverified]` |
| **Schoof `#E(F_p)` (`ell <= 13`)** | `fmul` | **`0.1300`** `[0.0335, 0.2264]` | `0.2620` | Polylogarithmic (variance from early `t` exit) `[pcc:unverified]` |
| **Schoof `#E(F_p)` (`ell <= 13`)** | `wall_ms` | **`0.0786`** `[-0.0314, 0.1886]` | `0.0907` | Flat/polylog wall time (`6.4..14.3 ms` across `12..20b`) `[pcc:unverified]` |
| **Cold Pollard $\rho$ ($W = 16$, `64/64`)** | `ops30` | **`0.4591`** `[0.3765, 0.5417]` | `0.8579` | Exponential $\Theta(N^{1/2})$ (`0.50` inside `95%` CI) `[pcc:unverified]` |
| **Cold Pollard $\rho$ ($W = 16$, `64/64`)** | `fmul` | **`0.4591`** `[0.3765, 0.5417]` | `0.8579` | Exponential $\Theta(N^{1/2})$ `[pcc:unverified]` |
| **Cold Pollard $\rho$ ($W = 16$, `64/64`)** | `wall_ms` | **`0.5215`** `[0.4416, 0.6014]` | `0.8928` | Exponential $\Theta(N^{1/2})$ (`0.50` inside `95%` CI) `[pcc:unverified]` |

- **Slope Separation:** `5.39 sigma` on `ops30` (`6.76 sigma` on `wall_ms`), with projected `ops30` crossover at `38.7b` where polynomial-time Schoof point-counting becomes strictly cheaper than a single $\Omega(\sqrt{N})$ ECDLP solve while providing zero sub-rho leverage on $k$ `[pcc:unverified]`.

---

## 5. Formal Verification — Zero-Dependency Core Lean 4 (`125` Theorems, `0 sorry`)

File: `lean/SchoofElkiesTorsionAsymmetry.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0` warnings, `0 sorry`, `#print axioms` verified strictly within `[propext, Quot.sound]`, clean `lake build` in `9.08 s`) `[pcc:unverified]`.

Key machine-checked theorems (`125` total):
- **Hom-Vanishing & Pohlig–Hellman Contrast:** `hom_vanishing_coprime` ($\gcd(N, \ell) = 1 \implies \forall f : \mathbb{Z}/N\mathbb{Z} \to \mathbb{Z}/\ell\mathbb{Z},\; f(x) \equiv 0 \pmod \ell$), `hom_cannot_distinguish_coprime`, `hom_composition_vanishes_coprime`, contrasted with `pohligHellmanHom`, `pohligHellmanHom_surjective`, and `hom_dichotomy_nontrivial_iff` ($\ell \mid N \implies \exists f$ nontrivial) `[pcc:unverified]`.
- **`k + N` Residue Non-Invariance & Full-Residue Realization:** `k_plus_N_residue_non_invariance` ($(k + N) \bmod \ell \ne k \bmod \ell$ while $(k + N) \bmod N = k \bmod N$), `all_ell_residues_realized_by_same_point` ($\forall r < \ell, \exists m < \ell,\; (k + mN) \bmod N = k \bmod N \land (k + mN) \bmod \ell = r$), `no_group_function_computes_mod_ell`, `no_group_function_detects_zero_mod_ell`, and `group_mod_ell_well_defined_iff_dvd` (exact iff: $k \bmod \ell$ is well-defined on $\mathbb{Z}/N\mathbb{Z}$ iff $\ell \mid N$) `[pcc:unverified]`.
- **Unique $\ell$-Division Preimage Rigidity:** `mulByEll_unique_preimage`, `detector_collapses_on_prime_order`, contrasted with `composite_detector_iff_zero_mod_ell`, `composite_ell_distinct_preimages`, and `composite_vs_prime_detector_separation` `[pcc:unverified]`.
- **Elkies Discriminant Splitting & Schoof CRT Reconstruction:** `completing_the_square`, `elkies_iff_disc_qr` ($\exists \lambda, \ell \mid (\lambda^2 - t\lambda + p) \iff \exists s, \ell \mid (s^2 - (t^2 - 4p))$), `elkies_eigenvalues_distinct`, `atkin_nonresidue_no_eigenvalue`, `schoof_crt_trace_unique`, `schoofPrimes_prod` (`30030`), `schoofPrimes_unique_for_25bit`, and the unified synthesis theorem `schoof_elkies_torsion_asymmetry_synthesis` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24/24` exact Schoof `#E(F_p)` and `120/120` exact Elkies–Atkin splitting | `24/24` (`100.0%`) Schoof exact; `120/120` (`100.0%`) Elkies–Atkin exact | **Confirmed** `[pcc:unverified]` |
| **P2** | `160/160` composite PH exact; `80/80` `ell` roots (`k=0`), `80/80` `0` roots (`k!=0`) | `160/160` (`100.0%`) PH exact; `80/80` exact `ell` roots; `80/80` exact `0` roots | **Confirmed** `[pcc:unverified]` |
| **P3** | `1,968/1,968` prime-order targets have `1` root equal to `x([ell^-1 mod N]Q)` | `1,968/1,968` (`100.0%`) exact root count `1` and exact `x([ell^-1 mod N]Q)` match | **Confirmed** `[pcc:unverified]` |
| **P4** | `24,576` pts, `mean MI < 0.0005`, `|AUC - 0.500| < 0.015`, Bonferroni-null `|Z|` | `mean MI = 0.000160`, `max |Z_prop| = 1.899`, `max |AUC - 0.500| = 0.00856` | **Confirmed** `[pcc:unverified]` |
| **P5** | Schoof `ops30` slope `[0.02, 0.16]` vs Pollard $\rho$ (`64/64`) `[0.44, 0.56]` | Schoof `0.1291` (`wall_ms` `0.0786`) vs Rho `0.4591` (`wall_ms` `0.5215`), `64/64` verified | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 65` theorems, `0 sorry`, `< 15 s`, standard axioms | `125` theorems, `0 sorry`, `9.08 s`, `[propext, Quot.sound]` only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PSET-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/SchoofElkiesTorsionAsymmetry.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0400Z-prime-schoof-elkies-torsion-asymmetry.json`, `benchmarks/20261225-prime-schoof-elkies-torsion-asymmetry/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave68d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
