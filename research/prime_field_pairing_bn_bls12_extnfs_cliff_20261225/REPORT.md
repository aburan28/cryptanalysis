# Wave 74A Report: Prime-Field Pairing Curves (`k = 2, 3, 4, 6`, `BN` & `BLS12` `k = 12`), Live Miller-Loop MOV Transfer, & The Exact `exTNFS` vs Pollard Rho Embedding-Degree Cliff (`PRIME-PAIRING-BN-BLS12-EXTNFS-CLIFF-20261225`) [pcc:unverified]

- **Study ID:** `PRIME-PAIRING-BN-BLS12-EXTNFS-CLIFF-20261225` (`EXP-PPBC-001`)
- **Bench Record:** `20261226T0555Z-prime-pairing-bn-bls12-extnfs-cliff` (`commit_dirty: false`, `wall_s: 0.27 s`, `commit: 1defbb6d52`) [pcc:unverified]
- **Raw Evidence:** `benchmarks/20261225-prime-pairing-bn-bls12-extnfs-cliff/results.json` (`34,605 B`, SHA-256 `d149ab76637d1de06219fdd3cdfce4b825f97947465bffa6b61e6bdf73c44f54`) [pcc:unverified]
- **Visual Summary:** `REPORT.svg`, `REPORT.pdf` (generated from `results.json` via `render_visuals.py`)
- **Lean 4 Formalization:** `lean/PairingBnBls12ExtnfsCliff.lean` (`leanprover/lean4:v4.34.1`, `96` constructive proved theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, fresh `lake build` `7.354 s`) [pcc:unverified]

---

## Executive Summary

Explicit pairing-friendly prime-field elliptic curves—`k = 2` supersingular (`y^2 = x^3 + x`, `p == 3 mod 4`), `k = 3, 4, 6` MNT curves (`MNT3`, `MNT4`, `MNT6`), and **`k = 12` Barreto–Naehrig (`BN`) & `BLS12`** curves—admit a polynomial-time **Miller-loop reduced Tate pairing** `e_r: E(F_p)[r] x E(F_{p^k})[r] -> mu_r \subset F_{p^k}^*`, transferring prime-field `E(F_p)` ECDLP into `F_{p^k}^*` where subexponential `L_{p^k}[1/3]` (`exTNFS` / `SexTNFS`) beats `O(sqrt(r))` Pollard rho whenever `k` lies below the **exact critical embedding-degree cliff `k_crit(log_2 p)`** [pcc:unverified]. Across three live zero-dep Rust panels (`0.268 s` wall time) and `96` zero-`sorry` core Lean 4 theorems, this study establishes [pcc:unverified]:

1. **Panel 1 — Positive Controls: Live Zero-Dep Miller-Loop Tate Pairings & Live MOV DLP Transfer Across `k in {2, 3, 4, 6}` (`10..20b`):**
   - Exact zero-dep tower fields (`F_{p^2}, F_{p^3}, F_{p^4}, F_{p^6}`) and exact Miller's algorithm (`#![forbid(unsafe_code)]`) across `16` explicit pairing-friendly curves (`4` each for `k = 2` supersingular, `k = 3` MNT3, `k = 4` MNT4, `k = 6` MNT6) certify **`16 / 16` (`100.0%`)** exact embedding degree `ord_r(p) == k`, **`16 / 16` (`100.0%`)** non-degenerate `r`-th roots of unity (`e_r(P, Q) != 1`, `e_r(P, Q)^r == 1`), and **`3,200 / 3,200` (`100.0%`)** exact bilinearity `e_r([a]P, [b]Q) == e_r(P, Q)^{(a*b) mod r}` [pcc:unverified].
   - **Live MOV DLP Recovery:** Across `64` cold ECDLP instances (`4` per curve), live Miller-loop transfer into `mu_r \subset F_{p^k}^*` and finite-field DLP solving—using **live zero-dep `Z[i]` Gaussian-integer `F_{p^2}^*` index calculus** for all `16 / 16` `k = 2` instances (`14..20b`) and exact `mu_r \subset F_{p^k}^*` BSGS for all `48 / 48` `k in {3, 4, 6}` instances—recovers **`64 / 64` (`100.0%`)** exact `[k_rec] P == Q_tgt` and `g_mu^{k_rec} == h_mu` [pcc:unverified].
2. **Panel 2 — Explicit `BN(u)` & `BLS12(u)` `k = 12` Families (`20..60b`) & The Exact `exTNFS` vs Pollard Rho Cliff `k_crit(log_2 p)`:**
   - All **`12 / 12` (`100.0%`)** concrete `BN(u)` curves (`21..60b`, `rho = 1.0000`) and all **`12 / 12` (`100.0%`)** concrete `BLS12(u)` curves (`30..60b`, `rho = 1.428..1.461 -> 1.50`) certify explicit `y^2 = x^3 + b` generators `[r(u)] G == O` and **`24 / 24` (`100.0%`) exact `k == 12`**: `r(u) | Phi_{12}(p(u))`, `p(u)^{12} == 1 mod r(u)`, and **`0 / 120`** proper-divisor hits across `d in {1, 2, 3, 4, 6}` [pcc:unverified].
   - Exact Kim–Barbulescu `exTNFS` (`c = (48/9)^{1/3}`) and Special `SexTNFS` (`c = (32/9)^{1/3}`) vs Pollard rho cliff evaluation pinpoints **`k_crit(256) = 12.45`** (`exTNFS`) and **`17.20`** (`SexTNFS`) vs **`9.91`** for classic pre-2016 NFS (`c = (64/9)^{1/3}`): at `256b`, `k <= 6` collapses security (`42.4..93.9b` `exTNFS` / `37.0..82.0b` `SexTNFS`), **`BN254` (`k = 12, p = r = 254b`) drops below `127b` Pollard rho to `125.6b` (`exTNFS`) / `109.8b` (`SexTNFS`)**, while **`BLS12-381` (`p = 381b, r = 255b, k = 12`) restores Pollard-rho dominance (`148.9b` `exTNFS` / `130.0b` `SexTNFS > 127.5b` rho)** and **`k >= 24` restores rho dominance at `256b` (`168.3b` / `147.0b > 128b`)** [pcc:unverified].
3. **Panel 3 — Cold Generic Prime-Order `E(F_p)` Embedding-Degree Tail Audit (`256` Curves `14..24b`) & Cold `W = 16` Pollard Rho Baseline:**
   - Across `256` random cold prime-order `E(F_p)` curves (`14..24b`, exact `N - 1` factorization and `k = ord_N(p)`), **`0 / 256` (`0.0%`)** hit `k <= 12` and **`0 / 256` (`0.0%`, including `0 / 192` at `>= 18b`)** hit `k <= 24` (`min k = 128`), with empirical **median `k / (N - 1) = 0.5000`** (`mean = 0.5533`) and **OLS `log_2(k)` vs `log_2(N)` slope `1.0355 +/- 0.0316`** (`k = Theta(N)`), certifying `100.0%` immunity to MOV/Frey–Rück/`exTNFS` [pcc:unverified].
   - Paired with **`64 / 64` (`100.0%`)** verified cold `W = 16` Montgomery-batch Pollard rho solves across `14..24b` (`alpha_rho = 0.4798 +/- 0.0322` `group_ops`, `0.4755 +/- 0.0320` `ops30`, mean `S = 1.6121`, `512 B` `O(1)` walk RAM, `0` restarts) [pcc:unverified].
4. **Panel 4 — Zero-Dep Core Lean 4 Formalization (`96` Theorems, `0 sorry`):**
   - `lean/PairingBnBls12ExtnfsCliff.lean` builds cleanly from scratch in `7.354 s` under `leanprover/lean4:v4.34.1` with `96` constructive proved theorems, `0 sorry`, and standard axioms only [pcc:unverified].

---

## 1. Panel 1: Live Zero-Dep Miller-Loop Tate Pairings & Live MOV DLP Transfer (`k in {2, 3, 4, 6}`)

All values tagged `[pcc:unverified]` (`16` curves, `200` bilinearity pairs per curve = `3,200`, `4` cold MOV targets per curve = `64`):

| `k` | Family | `b` | Prime `p` | Subgroup `r` | Trace `t` | Exact `k` & Non-Deg | Bilinearity | MOV Recovery | Solver in `F_{p^k}^*` | Mean Ops / Wall (`us`) |
|---:|:---|---:|---:|---:|---:|:---:|---:|---:|:---|---:|
| 2 | `supersingular_k2` | 14 | `13,963` | `3,491` | 0 | `yes` | `200 / 200` | `4 / 4` | `zi_index_calculus_fp2` | `385.5` / `37.4` |
| 2 | `supersingular_k2` | 16 | `62,563` | `15,641` | 0 | `yes` | `200 / 200` | `4 / 4` | `zi_index_calculus_fp2` | `497.5` / `59.8` |
| 2 | `supersingular_k2` | 18 | `227,827` | `56,957` | 0 | `yes` | `200 / 200` | `4 / 4` | `zi_index_calculus_fp2` | `831.0` / `106.0` |
| 2 | `supersingular_k2` | 20 | `632,971` | `158,243` | 0 | `yes` | `200 / 200` | `4 / 4` | `zi_index_calculus_fp2` | `1,183.0` / `158.3` |
| 3 | `mnt3_k3` | 10 | `587` | `547` | 41 | `yes` | `200 / 200` | `4 / 4` | `bsgs_fp3` | `35.5` / `6.6` |
| 3 | `mnt3_k3` | 12 | `2,351` | `2,269` | 83 | `yes` | `200 / 200` | `4 / 4` | `bsgs_fp3` | `59.0` / `2.8` |
| 3 | `mnt3_k3` | 14 | `10,091` | `10,267` | -175 | `yes` | `200 / 200` | `4 / 4` | `bsgs_fp3` | `153.2` / `6.7` |
| 3 | `mnt3_k3` | 16 | `55,487` | `55,897` | -409 | `yes` | `200 / 200` | `4 / 4` | `bsgs_fp3` | `390.5` / `14.7` |
| 4 | `mnt4_k4` | 10 | `601` | `577` | 25 | `yes` | `200 / 200` | `4 / 4` | `bsgs_fp4` | `38.2` / `3.5` |
| 4 | `mnt4_k4` | 12 | `2,971` | `2,917` | 55 | `yes` | `200 / 200` | `4 / 4` | `bsgs_fp4` | `79.5` / `6.4` |
| 4 | `mnt4_k4` | 14 | `12,211` | `12,101` | 111 | `yes` | `200 / 200` | `4 / 4` | `bsgs_fp4` | `170.5` / `10.9` |
| 4 | `mnt4_k4` | 16 | `42,643` | `42,437` | 207 | `yes` | `200 / 200` | `4 / 4` | `bsgs_fp4` | `337.5` / `23.4` |
| 6 | `mnt6_k6` | 10 | `577` | `601` | -23 | `yes` | `200 / 200` | `4 / 4` | `bsgs_fp6` | `35.0` / `7.0` |
| 6 | `mnt6_k6` | 12 | `2,917` | `2,971` | -53 | `yes` | `200 / 200` | `4 / 4` | `bsgs_fp6` | `89.2` / `13.9` |
| 6 | `mnt6_k6` | 14 | `12,101` | `12,211` | -109 | `yes` | `200 / 200` | `4 / 4` | `bsgs_fp6` | `159.2` / `21.5` |
| 6 | `mnt6_k6` | 16 | `41,617` | `41,413` | 205 | `yes` | `200 / 200` | `4 / 4` | `bsgs_fp6` | `342.0` / `47.8` |
| **Total** | **`4` families** | — | **`16` primes** | — | — | **`16 / 16`** | **`3,200 / 3,200`** | **`64 / 64`** | **`16/16` live `Z[i]` IC** | **`100.0%` exact** |

---

## 2. Panel 2: Explicit `BN(u)` & `BLS12(u)` `k = 12` Families & Exact `exTNFS` vs Pollard Rho Cliff

### 2.1 Concrete Prime-Field `BN(u)` & `BLS12(u)` Curves (`20..60b`, `24 / 24` Exact `k == 12`)

All values tagged `[pcc:unverified]` (`12 / 12` `BN(u)` + `12 / 12` `BLS12(u)` verify `r | Phi_{12}(p)`, `p^{12} == 1 mod r`, `0 / 120` hits across proper divisors `d in {1, 2, 3, 4, 6}`, and `[r]G == O` on `y^2 = x^3 + b`):

| Family | `p` Bits | `r` Bits | Parameter `u` | Prime `p(u)` | Subgroup Prime `r(u)` | Cofactor `h` | `y^2 = x^3 + b` | `rho = log_2 p / log_2 r` | Exact `k == 12` |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `BN` | 21 | 21 | `-15` | `1,706,311` | `1,704,961` | 1 | `b = 3` | `1.0001` | `yes (0/5 div)` |
| `BN` | 28 | 28 | `-52` | `258,220,873` | `258,204,649` | 1 | `b = 10` | `1.0000` | `yes (0/5 div)` |
| `BN` | 40 | 40 | `-412` | `1,034,755,347,673` | `1,034,754,329,209` | 1 | `b = 10` | `1.0000` | `yes (0/5 div)` |
| `BN` | 48 | 48 | `-1,546` | `205,522,594,821,829` | `205,522,580,481,133` | 1 | `b = 2` | `1.0000` | `yes (0/5 div)` |
| `BN` | 56 | 56 | `-6,201` | `53,220,554,098,563,619` | `53,220,553,867,849,213` | 1 | `b = 17` | `1.0000` | `yes (0/5 div)` |
| `BN` | 60 | 60 | `12,411` | `854,209,892,054,356,363` | `854,209,891,130,158,837` | 1 | `b = 29` | `1.0000` | `yes (0/5 div)` |
| `BLS12` | 30 | 21 | `-38` | `1,056,432,313` | `2,083,693` | `507` | `b = 4` | `1.4281` | `yes (0/5 div)` |
| `BLS12` | 39 | 27 | `100` | `326,667,333,367` | `99,990,001` | `3,267` | `b = 2` | `1.4393` | `yes (0/5 div)` |
| `BLS12` | 46 | 32 | `229` | `47,652,104,678,677` | `2,750,006,041` | `17,328` | `b = 1` | `1.4491` | `yes (0/5 div)` |
| `BLS12` | 52 | 36 | `-437` | `2,332,117,565,215,927` | `36,468,967,993` | `63,948` | `b = 1` | `1.4550` | `yes (0/5 div)` |
| `BLS12` | 56 | 38 | `718` | `45,542,198,423,959,957` | `265,764,479,053` | `171,363` | `b = 4` | `1.4581` | `yes (0/5 div)` |
| `BLS12` | 60 | 41 | `1,195` | `969,077,958,827,667,607` | `2,039,253,972,601` | `475,212` | `b = 1` | `1.4612` | `yes (0/5 div)` |

(All `24 / 24` curves are persisted in `results.json` with `100.0%` exact `k == 12` and `0 / 120` proper-divisor hits [pcc:unverified].)

### 2.2 Exact Kim–Barbulescu `exTNFS` / `SexTNFS` vs Pollard Rho Critical Cliff `k_crit(log_2 p)`

All values tagged `[pcc:unverified]` (`log_2 L_{p^k}[1/3, c] = (c / ln 2) * (ln Q)^{1/3} * (ln ln Q)^{2/3}`, `Q = p^k`):

| `log_2 p` | Pollard Rho (`0.5 b`) | `k_crit` Classic NFS (`(64/9)^{1/3}`) | `k_crit` Kim–Barbulescu `exTNFS` (`(48/9)^{1/3}`) | `k_crit` Special `SexTNFS` (`(32/9)^{1/3}`) | `exTNFS` at `k = 6` | `exTNFS` at `k = 12` | `exTNFS` at `k = 24` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | `32.0b` | `1.80` | `2.20` | `2.92` | `51.0b` | `69.5b` | `93.9b` |
| 128 | `64.0b` | `4.01` | `4.97` | `6.76` | `69.5b` | `93.9b` | `126.1b` |
| 192 | `96.0b` | `6.74` | `8.42` | `11.56` | `83.0b` | `111.6b` | `149.3b` |
| **256** | **`128.0b`** | **`9.91`** | **`12.45`** | **`17.20`** | **`93.9b`** | **`126.1b`** | **`168.3b`** |
| 384 | `192.0b` | `17.46` | `22.05` | `30.69` | `111.6b` | `149.3b` | `198.8b` |
| 512 | `256.0b` | `26.46` | `33.52` | `46.87` | `126.1b` | `168.3b` | `223.5b` |

### 2.3 Named Curve Security Margin Audit (`256b` Regime)

All values tagged `[pcc:unverified]`:

| Curve / Family | `log_2 p` / `log_2 r` | `k` | Pollard Rho | Classic NFS | Kim–Barbulescu `exTNFS` | Special `SexTNFS` | Dominating Attack |
|:---|---:|---:|---:|---:|---:|---:|:---|
| **`k <= 6` at `256b`** | `256` / `256` | `1..6` | `128.0b` | `46.7..103.4b` | **`42.4..93.9b`** | **`37.0..82.0b`** | **Catastrophic `exTNFS` collapse** |
| **`BN254` (`rho = 1.00`)** | `254` / `254` | `12` | `127.0b` | `138.3b` | **`125.6b`** | **`109.8b`** | **`exTNFS` / `SexTNFS` beats rho (`< 128b`)** |
| **`BLS12-381` (`rho = 1.49`)** | `381` / `255` | `12` | `127.5b` | `163.8b` | `148.9b` | `130.0b` | **Pollard rho wins (`>= 127.5b`)** |
| **`BLS24-256` (`rho = 1.00`)** | `256` / `256` | `24` | `128.0b` | `185.2b` | `168.3b` | `147.0b` | **Pollard rho wins (`128.0b`)** |
| **Generic `256b` (`secp256k1`/`P-256`)** | `256` / `256` | `~ 2^{255}` | `128.0b` | `1.94e28 b` | `1.76e28 b` | `1.54e28 b` | **Pollard rho (`k >> k_crit` by `~ 2^{251}x`)** |

---

## 3. Panel 3: Cold Generic Prime-Order `E(F_p)` Tail Audit (`256` Curves) & Cold `W = 16` Pollard Rho Baseline

All values tagged `[pcc:unverified]` (`32` independent cold prime-order curves + `8` cold `W = 16` Pollard rho solves per bit size):

| `b` | Curves | `k <= 12` Hits | `k <= 24` Hits | Min `k` | Median `k` | Max `k` | Median `k / (N-1)` | Rho Checks | Rho Mean `gops` | Rho Mean `ops30` | Rho Mean `S` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 14 | 32 | `0` | `0` | `128` | `7,820` | `15,936` | `0.5000` | `8 / 8` | `142.8` | `1,159.5` | `1.274` |
| 16 | 32 | `0` | `0` | `841` | `22,010` | `61,780` | `0.5000` | `8 / 8` | `380.8` | `3,043.5` | `1.797` |
| 18 | 32 | `0` | `0` | `2,110` | `86,106` | `247,432` | `0.5000` | `8 / 8` | `750.8` | `5,947.5` | `1.795` |
| 19 | 32 | `0` | `0` | `12,956` | `155,144` | `522,082` | `0.5000` | `8 / 8` | `1,069.4` | `8,453.6` | `1.657` |
| 20 | 32 | `0` | `0` | `5,626` | `234,932` | `1,044,138` | `0.3333` | `8 / 8` | `1,667.4` | `13,162.9` | `1.876` |
| 21 | 32 | `0` | `0` | `7,171` | `993,608` | `2,038,830` | `0.5000` | `8 / 8` | `2,485.4` | `19,604.6` | `2.037` |
| 22 | 32 | `0` | `0` | `85,401` | `1,906,493` | `4,035,400` | `0.5000` | `8 / 8` | `1,759.9` | `13,888.9` | `0.996` |
| 24 | 32 | `0` | `0` | `267,185` | `7,570,593` | `16,774,642` | `0.5000` | `8 / 8` | `5,085.4` | `40,089.4` | `1.465` |
| **Total** | **`256`** | **`0 / 256`** | **`0 / 256`** | **`128`** | — | **`16,774,642`** | **`0.5000`** | **`64 / 64`** | — | — | **`1.612`** |

- **Exact Embedding-Degree Tail Scaling:** OLS `d log_2(k) / d log_2(N) = 1.0355 +/- 0.0316` (`R^2 = 0.8089`), confirming `k = Theta(N)` (`0 / 256` curves with `k <= 12`, `0 / 192` curves at `>= 18b` with `k <= 24`) [pcc:unverified].
- **Cold `W = 16` Pollard Rho Baseline:** `64 / 64` (`100.0%`) exact `[k_rec] G == Q` verification, `alpha_rho = 0.4798 +/- 0.0322` (`group_ops`) and `0.4755 +/- 0.0320` (`ops30`), `512 B` `O(1)` walk RAM, `0` restarts [pcc:unverified].

---

## 4. Panel 4: Zero-Dep Core Lean 4 Formalization (`96` Theorems, `0 sorry`)

File: [`lean/PairingBnBls12ExtnfsCliff.lean`](lean/PairingBnBls12ExtnfsCliff.lean) (`leanprover/lean4:v4.34.1`, fresh `lake build` `7.354 s`, `96` proved theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) [pcc:unverified]:
- **Section 0 (Cyclotomic Factorization Chain):** `poly_x2_sub_one_factor`..`poly_x12_sub_one_factor`, `phi2_dvd_x2_sub_one`..`phi12_dvd_x12_sub_one`, `sub_dvd_phi12_sub`, `phi12_dvd_of_congr`.
- **Section 1 (Barreto–Naehrig `BN` `k = 12`):** `bn_order_identity`, `bn_phi12_six_u_sq_factor`, `bn_k12_phi12_divisibility` (`forall u : Int, rBN u | Phi_12(pBN u)`), `bn_k12_p12_sub_one_divisibility`, `bn_cm_discriminant_neg3` (`4 pBN - tBN^2 = 3 yBN^2`), `bn_r_pos`, `bn_p_pos`, `bn_k1_not_div`, `bn_k2_not_div`, `bn_witness_u1`.
- **Section 2 (`BLS12` `k = 12`):** `bls12_cofactor_identity`, `bls12_order_identity`, `bls12_order_divisibility`, `bls12_k12_phi12_divisibility`, `bls12_k12_p12_sub_one_divisibility`, `bls12_k12_general_u` (`forall u, 3 | (u - 1) -> ...`), `bls12_cm_discriminant_neg3` (`4 pBLS - tBLS^2 = 3 yBLS^2`), `bls12_r_pos`, `bls12_k1_k2_not_div`, `bls12_witness_v4`.
- **Section 3 (Supersingular `k = 2` & MNT `k = 3, 4, 6`):** `ss_k2_phi2_div`, `ss_k2_p2_sub_one_div`, `mnt3_order_identity`, `mnt3_phi3_factor`, `mnt3_k3_p3_sub_one_divisibility`, `mnt4_order_identity`, `mnt4_phi4_factor`, `mnt4_twist_fp2_divisibility`, `mnt6_order_identity`, `mnt6_phi6_factor`, `mnt6_twist_fp3_divisibility`.
- **Section 4 (MOV Bilinearity DLP Transfer & Equivalence):** `pairing_smul_left`, `pairing_smul_right`, `pairing_bilinearity`, `pairing_order_divides_left`, `mov_dlp_forward`, `gpow_injective_of_exact_order`, `mov_dlp_exact_equivalence`, `mov_ddh_decision_identity`, `tate_final_exp_lands_in_mu_r`.
- **Section 5 (Embedding-Degree Lower Bound & Cyclotomic Coprime Non-Transfer):** `coprime_hom_vanishing`, `coprime_of_prime_not_dvd`, `embedding_degree_lower_bound_coprime`, `cyclotomic_coprime_no_mov_transfer`, `no_mov_transfer_up_to_k12`, `no_mov_transfer_up_to_k24`, `pairing_embedding_exists_of_dvd`, `bn254_vs_bls12_381_extension_bits`, `generic_curve_astronomically_beyond_kcrit`, `wave74a_master_pairing_vs_generic_separation`.

---

## 5. Preregistered Prediction Scorecard

All verdicts tagged `[pcc:unverified]`:

| ID | Preregistered Target | Measured Result | Verdict |
|:---|:---|:---|:---|
| **P1.1** | `16/16` exact `k` & non-degenerate; `3,200/3,200` (`100.0%`) bilinearity | `16/16` exact `k` & non-deg; `3,200/3,200` (`100.0%`) bilinearity | **PASS** |
| **P1.2** | `64/64` (`100.0%`) live MOV recovery (`16/16` live `k = 2` `Z[i]` IC) | `64/64` (`100.0%`) exact (`16/16` live `k = 2` `Z[i]` IC) [pcc:unverified] | **PASS** |
| **P2.1** | `24/24` (`100.0%`) concrete `BN` & `BLS12` exact `k == 12`, `0/120` proper-div hits | `12/12` `BN` + `12/12` `BLS12` exact `k == 12`, `0/120` proper-div hits | **PASS** |
| **P2.2** | `k_crit(256) in [12.0, 13.0]` `exTNFS` & `[16.5, 18.0]` `SexTNFS`; `BN254 < rho < BLS12-381` | `12.45` `exTNFS`, `17.20` `SexTNFS`; `BN254` `125.6b/109.8b < 127b`, `BLS12-381` `148.9b/130.0b > 127.5b` | **PASS** |
| **P3.1** | `0/256` `k <= 12`, `0/192` (`>= 18b`) `k <= 24`, med `k/(N-1) in [0.25, 0.75]`, slope `[0.90, 1.10]` | `0/256` `k <= 12`, `0/256` `k <= 24` (`min k = 128`), med `0.5000`, slope `1.0355` | **PASS** |
| **P3.2** | `64/64` cold `W = 16` Pollard rho solves, `alpha_rho in [0.43, 0.57]`, RAM `<= 1 KiB` | `64/64` exact, `alpha_rho = 0.4798` (`gops`) / `0.4755` (`ops30`), `512 B` RAM [pcc:unverified] | **PASS** |
| **P4.1** | Lean 4 `v4.34.1` `< 15 s`, `>= 65` theorems, `0 sorry`, standard axioms | `7.354 s`, **`96` theorems**, `0 sorry`, standard axioms only | **PASS** |
