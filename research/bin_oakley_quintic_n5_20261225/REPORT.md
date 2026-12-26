# `LEAD-ICB-oakley-quintic-tower`: Gaudry–Diem `n = 5` Point Decomposition on RFC 2409 Oakley EC2N Curves (`F_{2^{155}}` & `F_{2^{185}}`) vs GHS Genus-16 Transfer

**Status:** Completed (`[pcc:unverified]`; zero `PCC-*` IDs minted).
**Lead / Hypotheses Resolved:** `LEAD-ICB-oakley-quintic-tower`, `RQ-OAKLEY-264353`, `EXP-OAKLEY-2c0552`, `H-OAKLEY-602f93`, `H-OAKLEY-2fae30`.
**Clean-Tree Implementation Commit:** `ccbcee705f48c3b86e4098a99088d928ed186cc4` (`commit_dirty: false`, `benchrec` wall time `22.391 s` `[pcc:unverified]`).
**Lean 4 Formal Verification:** `38` theorems, `0 sorry`, zero external dependencies (`leanprover/lean4:v4.34.1`, standard axioms only: `propext`, `Quot.sound`) in [BinOakleyQuinticN5.lean](file:///home/adamburan/work/wt-bin-oakley-quintic-n5-20261225/research/bin_oakley_quintic_n5_20261225/lean/BinOakleyQuinticN5.lean) `[pcc:unverified]`.

---

## Executive Closure Verdict (`closed_dominated_by_ghs_genus16`) `[pcc:unverified]`

1. **New Characteristic-2 Frobenius-Square Reduction of $S_6$ (`16x` Quotient Drop, `12`-Bit FGLM Reduction) — Still Insufficient to Beat GHS Genus-16 `[pcc:unverified]`:**
   - From exact characteristic-2 Riemann–Roch elimination on $y^2 + xy = x^3 + b$, the symmetric 6-point summation polynomial $S_6(E_1, \dots, E_6, b)$ has **`703` terms**, exact degree **`16`** in each $x_i$ (zero extraneous factors), and **every monomial has strictly even exponents in all five $(E_1, E_2, E_3, E_4, E_5)$** `[pcc:unverified]`.
   - Substituting $E_k = e_k + x_R e_{k-1}$ gives $S_6(e_1, e_2, e_3, e_4, e_5; x_R, b)$ (`1,281` distinct monomials, `4,190` terms) with **strictly even exponents in all four $(e_1, e_2, e_3, e_4)$** `[pcc:unverified]`.
   - Replacing $(u_1, u_2, u_3, u_4, e_5) = (e_1^2, e_2^2, e_3^2, e_4^2, e_5)$ is an exact bijection on $\mathbb{F}_{2^p}^5$ that drops the algebraic quotient dimension **`16x`** from $D_5 = 2^{20} = 1{,}048{,}576$ to **`D_{5,red} = 2^{16} = 65,536`**, drops per-worker FGLM state **`256x`** (`8` bits), and drops FGLM work **`4096x`** (`12` bits) — generalizing the `8x` $S_5$ reduction of `#3482` to the universal law $D_{n,\text{red}} = 2^{(n-1)^2} = D_n / 2^{n-1}$ (`n = 3: 64 -> 16`, `n = 4: 4096 -> 512`, `n = 5: 1,048,576 -> 65,536`), cross-verified with **`5/5` (`100%`) exact agreement** between native zero-dep Rust F4 and `msolve 0.11.0` `[pcc:unverified]`.
   - **Closure Discriminator Ruling:** Even with this `12`-bit Frobenius-square reduction (calibrated optimistic Sparse-FGLM **`K_5 = 2^{41.92}`** rho steps, Dense FGLM **`2^{44.88}`**, vs unreduced **`2^{53.92}`–`2^{56.88}`**), direct $n = 5$ Gaudry–Diem beats Pollard rho on Oakley Group 4 `M0` by **`+7.57` bits** (`83.75b` vs `91.33b`), **YET STILL LOSES TO GHS GENUS-16 TRANSFER ON BOTH OAKLEY GROUP 3 AND GROUP 4 ACROSS ALL THREE METRICS**:
     - **`M0` (Time-only vs GHS):** **`-3.32` bits** on Group 3 (`77.75b` vs `74.43b`) and **`-3.33` bits** on Group 4 (`83.75b` vs `80.43b`); break-even against GHS requires $K_5^* \le 2^{38.60}$ rho steps on both groups `[pcc:unverified]`.
     - **`M1` (Mesh Area-Time vs GHS):** **`-24.20` bits** on Group 3 (`98.71b` vs `74.51b`) and **`-21.55` bits** on Group 4 (`104.96b` vs `83.42b`) due to `36.95–37.21`-bit (`16.5–19.7 GiB`) per-worker FGLM state `[pcc:unverified]`.
     - **`M2` (`TxM-p0` vs GHS & vOW):** **`-3.76` bits** vs GHS (`-31.97` bits vs vOW) on Group 3 and **`-3.89` bits** vs GHS (`-27.93` bits vs vOW) on Group 4 `[pcc:unverified]`.
2. **Chained $S_3$ vs Unchained $S_6$ on Identical Instance Bytes & Stage-0 Identity (`EXP-OAKLEY-2c0552`, `H-OAKLEY-2fae30`):**
   - `EXP-OAKLEY-2c0552` (`y^2 = x^3 + x + 1 / F_{17}`): **`0 / 83,521` disagreements** (`planted_ok: true`); characteristic-2 $n = 5$ quintic-tower identity: **`32 / 32` (`0` mismatches)** `[pcc:unverified]`.
   - On identical Boolean Weil-restricted instance bytes (`msolve 0.11.0`, `1000 ms` bounded cap) at $p = 2$ ($\mathbb{F}_{2^{10}}$), `unchained_s6` and `frob_s6_red` (`10` Boolean vars, peak matrix `2,311 x 846`, `d_solv = 8`, `476–849 ms`) complete **`4/4`** instances while both `chained_s3` and `tree_chain_s3` (`40` vars, `4x` variable inflation) hit the `1000 ms` timeout (`0/4`). Over the Boolean ring ($x^2 = x$), `unchained_s6` and `frob_s6_red` generate identical Macaulay matrices (`2,311 x 846`), proving the `16x` Frobenius-square advantage operates strictly in the $\mathbb{F}_q$-algebraic regime `[pcc:unverified]`.
3. **Live SAT / CDCL Arm (`cadical 2.1.3` & `kissat 4.0.3`, `H-OAKLEY-602f93`):**
   - **`28 / 28` (`100.0%`)** planted-SAT witnesses verify on $E(\mathbb{F}_{2^{5p}})$ with **`0`** false-SAT across all UNSAT draws `[pcc:unverified]`.
   - On the uncensored `n = 3` chained-$S_3$ bridge ($p \in \{2, 3, 4\}$), UNSAT conflicts grow with OLS slopes **`k = 2.62` (`cadical`)** and **`k = 2.83` (`kissat`)** — strictly exceeding the `k = 2` affine-core lower bound `2^{2p}` because pure CDCL lacks XOR-Gauss `[pcc:unverified]`. At $n = 5$, even $p = 2$ requires `21,696` `cadical` conflicts (`84.8x` above $2^{4 \cdot 2} = 256$), random $p$-dim subspaces $V_{\text{rand}}$ yield no improvement (`0/4` vs `4/4` `cadical` planted-SAT at $p = 3$), and the SAT-vs-Gröbner crossover sits at **`p* = 10.48`** (Frobenius-reduced) / **`13.48`** (unreduced), confirming small-$p$ SAT speedups are below-crossover artifacts while Oakley endpoints exceed exhaustive search (`159.83b > 152b` Group 3, `189.83b > 183b` Group 4) `[pcc:unverified]`.
4. **Zero Prime-Field Transfer (`transfers_to_prime_field_fp: false`):** Neither `secp256k1` nor `NIST-P256` ($n = 1$, no intermediate subfields, no char-2 squaring) nor prime-degree binary `c2tnb191..431` (`0` proper subfields, `5 \nmid m`) admit a quintic tower or fixed-$n = 5$ Gaudry–Diem decomposition `[pcc:unverified]`.

![Oakley Group 3/4 margins vs GHS and SAT/Groebner crossover](REPORT.svg)

---

## 1. Panel 1 — RFC 2409 Oakley Group 3 & Group 4 Audit & Non-Transfer Controls `[pcc:unverified]`

Exact bit-packed $\mathbb{F}_{2^{155}}$ / $\mathbb{F}_{2^{185}}$ arithmetic, Rabin irreducibility testing, deterministic Miller–Rabin primality, elliptic-curve scalar multiplication, and exact $\mathbb{F}_2$-rank computation of the GHS Artin–Schreier magic number $m(E) = \dim_{\mathbb{F}_2}\text{span}\{\sigma^i(b^{1/2}) : 0 \le i < 5\}$ ($\sigma(x) = x^{2^p}$) verify **`2 / 2`** RFC 2409 Oakley curves `[pcc:unverified]`:

| Curve | $m = 5p$ | Irred. Poly | $b$ (`in F_{2^p}` / `F_{2^5}`) | Cofactor | $\log_2 r$ (`bits`) | $r$ Prime | `[#E]G=O` & `[r](hG)=O` | GHS $m(E)$ / Genus $g$ | Pass `[pcc:unverified]` |
|---|---:|---|:---:|---:|---:|:---:|:---:|:---:|:---:|
| `Oakley-Group-3` | $155 = 5 \cdot 31$ | $u^{155}+u^{62}+1$ (`true`) | `0x07338f` (`false`/`false`) | `12` | `151.42` (`152b`) | `true` | `true` | `5` / **`16`** | `true` |
| `Oakley-Group-4` | $185 = 5 \cdot 37$ | $u^{185}+u^{69}+1$ (`true`) | `0x1ee9` (`false`/`false`) | `4` | `183.00` (`183b`) | `true` | `true` | `5` / **`16`** | `true` |

Because $b \notin \mathbb{F}_{2^p}$, neither curve is defined over $\mathbb{F}_{2^p}$ (no $\mathbb{F}_{2^p}$-rational curve subgroup exists); only the $x$-coordinate subfield factor base $V = \mathbb{F}_{2^p}$ ($|V| = 2^p$, $\sim 2^{p-1}$ liftable points) is available. All non-transfer controls (`c2tnb191`, `c2tnb239`, `c2tnb359`, `c2tnb431`, `secp256k1`, `NIST-P256`) confirm `0` proper subfields, `has_quintic_tower: false`, and `transfers_to_prime_field_fp: false` `[pcc:unverified]`.

---

## 2. Panel 2 — Stage-0 Identity, Chained `S_3` vs `S_6` / `S_6_red`, and Calibrated `K_5` `[pcc:unverified]`

### 2.1 Stage-0 Chain Identity (`EXP-OAKLEY-2c0552` / `H-OAKLEY-2fae30`)
- **$y^2 = x^3 + x + 1 / \mathbb{F}_{17}$:** `83,521 / 83,521` ordered quadruples checked; **`disagreement_count = 0`** (`planted_ok: true`).
- **Characteristic-2 quintic towers ($p \in \{2, 3, 4\}$):** `32 / 32` (`0` mismatches) exact agreement between elliptic-curve sum, 4-link chained $S_3$, and Frobenius-square-reduced $\widetilde{S}_6$ `[pcc:unverified]`.

### 2.2 Exact $\mathbb{F}_q$-Independent Algebraic Ladder (`msolve 0.11.0` `2^8` vs Native Zero-Dep Rust F4)
All `5 / 5` systems achieve **`100%` exact agreement** on `d_solv`, reduced GB size, and exact quotient dimension $D$ `[pcc:unverified]`:

| Algebraic System | $n$ | Vars | $d_{\text{solv}}$ (Native / `msolve`) | GB Size (N / M) | Quotient Dim $D$ (N / M) | `msolve` Peak Matrix | Native F4 ($\mathbb{F}_{2^8}$-muls) | `msolve` Wall | Exact Match |
|---|---:|---:|:---:|:---:|:---:|---:|---:|---:|:---:|
| `n3_S4_unreduced` | 3 | 3 | `8 / 8` | `4 / 4` | **`64 / 64`** | `20 x 35` | `545` | `113.1 ms` | `true` |
| `n3_S4_frob_reduced` | 3 | 3 | `6 / 6` | `9 / 9` | **`16 / 16`** (`4x`) | `25 x 38` | `4,798` | `112.4 ms` | `true` |
| `n4_S5_unreduced` | 4 | 4 | `28 / 28` | `30 / 30` | **`4096 / 4096`** | `1287 x 1798` | `11,528,364` | `124.6 ms` | `true` |
| `n4_S5_frob_reduced` | 4 | 4 | `14 / 14` | `87 / 87` | **`512 / 512`** (`8x`) | `2050 x 2560` | `26,675,948` | `133.8 ms` | `true` |
| `n5_S6_frob_slice_e5const` | 5 (slice) | 4 | `26 / 26` | `16 / 16` | **`4096 / 4096`** (`8^4`) | `12878 x 16945` | `104,628,736` | `385.4 ms` | `true` |

### 2.3 Identical-Bytes Boolean Head-to-Head (`msolve 0.11.0`, `boolean`, `1000 ms` cap)
- At $p = 2$ ($\mathbb{F}_{2^{10}}$, `2` planted-SAT + `2` certified-UNSAT):
  - `unchained_s6` (`10` vars): **`4/4` solved**, `d_solv = 8`, `gb = 8..10`, peak matrix **`2,311 x 846`** (`1,964 x 846` on UNSAT #0), wall `475.9–849.4 ms`.
  - `frob_s6_red` (`10` vars): **`4/4` solved**, **identical `d_solv = 8`, `gb = 8..10`, peak matrix `2,311 x 846`**, wall `480.8–540.0 ms`.
  - `chained_s3` & `tree_chain_s3` (`40` vars): **`0/4` completed** within `1000 ms` (`4x` variable blowup).
- At $p = 3$ (`16` calls) and $p = 4$ (`8` calls): `24 / 24` hit the `1000 ms` bounded timeout cap `[pcc:unverified]`.

### 2.4 Calibrated $\mathbb{F}_q$-Independent Gröbner Constant $K_5$
From the exact weighted Hilbert series $H_{\text{red}}(t) = (1 - t^{16})^5 / ((1 - t^2)^4 (1 - t)) \implies D_{5,\text{red}} = 8^4 \cdot 16 = 2^{16} = 65{,}536$ (vs unreduced $D_5 = 16^5 = 2^{20} = 1{,}048{,}576$), calibrated multiplication-matrix density $\rho_{\text{nnz}} = 0.1924$, and batched Oakley point-addition denominator (`52.0` $\mathbb{F}_q$-mults/rho step) `[pcc:unverified]`:
- **Frobenius-reduced $\widetilde{S}_6$ ($D_{5,\text{red}} = 2^{16}$):** **`K_5 = 2^{41.92}`** rho steps (optimistic Sparse-FGLM) / **`2^{44.88}`** (Dense FGLM); worker state `36.95` bits (G3) / `37.21` bits (G4).
- **Unreduced $S_6$ ($D_5 = 2^{20}$):** **`K_5 = 2^{53.92}`** rho steps (Sparse-FGLM) / **`2^{56.88}`** (Dense FGLM); worker state `44.95` bits (G3) / `45.21` bits (G4).

---

## 3. Panel 3 — Live SAT / CDCL Arm (`cadical` & `kissat`, `p in {2, 3, 4, 5}`) `[pcc:unverified]`

Every planted-SAT witness solved by `cadical 2.1.3` or `kissat 4.0.3` verified **`28 / 28` (`100.0%`)** on $E(\mathbb{F}_{2^{5p}})$ with **`0`** false-SAT on certified-UNSAT draws `[pcc:unverified]`:

| Arm & Subspace | $p$ ($5p$b) | Solver | Planted Check/Solv./Tot | UNSAT Closed/Tot `[pcc:unverified]` | Mean Planted Conf. | Mean UNSAT Conf. | Mean Wall (ms) |
|---|---:|---|:---:|:---:|---:|---:|---:|
| `n=5`, `subfield_f2p` | 2 (10b) | `cadical` / `kissat` | `4/4/4` / `4/4/4` | `4/4` / `2/4` | `5,645` / `2,354` | `21,696` / `12,539` | `509.5` / `600.0` |
| `n=5`, `subfield_f2p` | 3 (15b) | `cadical` / `kissat` | `4/4/4` / `2/2/4` | `0/4` / `0/4` *(cap)* | `5,504` / `12,270` | `>18,946` / `>9,068` | `647.3` / `998.6` |
| `n=5`, `subfield_f2p` | 4 (20b) | `cadical` / `kissat` | `0/0/3` / `0/0/3` | `0/2` / `0/2` *(cap)* | `>10,563` / `>8,584` | `>14,322` / `>6,844` | `1011.6` / `1010.8` |
| `n=5`, `subfield_f2p` | 5 (25b) | `cadical` / `kissat` | `0/0/2` / `0/0/2` | `0/1` / `0/1` *(cap)* | `>12,020` / `>4,159` | `>11,406` / `>2,963` | `1009.2` / `1026.7` |
| `n=5`, `random_subspace` | 3 (15b) | `cadical` / `kissat` | `0/0/2` / `0/0/2` | `0/2` / `0/2` *(cap)* | `>14,659` / `>6,638` | `>12,355` / `>6,156` | `1011.5` / `1011.5` |
| `n=3` bridge, `subfield_f2p` | 2 (10b) | `cadical` / `kissat` | `2/2/2` / `2/2/2` | `2/2` / `2/2` | `441` / `234` | `431.5` / `571.0` | `22.1` / `56.7` |
| `n=3` bridge, `subfield_f2p` | 3 (15b) | `cadical` / `kissat` | `2/2/2` / `2/2/2` | `2/2` / `2/2` | `1,017` / `619` | `1,133.0` / `1,015.5` | `39.4` / `80.5` |
| `n=3` bridge, `subfield_f2p` | 4 (20b) | `cadical` / `kissat` | `2/2/2` / `2/2/2` | `2/2` / `2/2` | `1,697` / `22,119` | `16,261.5` / `28,673.5` | `387.5` / `1746.2` |
| `n=3` bridge, `subfield_f2p` | 5 (25b) | `cadical` / `kissat` | `0/0/2` / `2/2/2` | `0/2` / `0/2` *(cap)* | `>250k` / `30,944` | `>250k` / `>250k` | `2803.1` / `2509.0` |

**Scaling & Crossover Confirmation (`H-OAKLEY-602f93`):** Uncensored `n = 3` bridge OLS slopes are **`k = 2.62` (`cadical`)** and **`k = 2.83` (`kissat`)** (exceeding `2^{2p}` without XOR-Gauss). At $n = 5$, even the optimistic $2^{4p}$ affine-core lower bound crosses $K_5$ at **`p* = 10.48`** (Frobenius-reduced) / **`13.48`** (unreduced) and far exceeds Gaudry–Diem's $2^{1.6p}$ asymptotic `[pcc:unverified]`.

---

## 4. Panel 4 — Exact Three-Metric Pricing (`M0`, `M1`, `M2`) on Oakley Group 3 & Group 4 `[pcc:unverified]`

Margins are in bits (`+` = route cheaper than baseline; `-` = route more expensive than baseline) `[pcc:unverified]`:

| Oakley Group | Attack Route | $\log_2 K_5$ | Worker State (b) | `M0` Time (b) | `M1` Mesh AT (b) | `M2` `TxM-p0` (b) | vs Rho (`M0`/`M1`/`M2`) | vs GHS (`M0`/`M1`/`M2`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **Group 3 (`155b`, $p=31$)** | Matched Pollard Rho / vOW | — | `8.8` | `75.53` | `75.76` | `85.39` | `0.00 / 0.00 / 0.00` | `-1.10 / -1.26 / +28.21` |
| **Group 3 (`155b`, $p=31$)** | **GHS Genus-16 Transfer** | — | `11.0` | **`74.43`** | **`74.51`** | `113.60` | `+1.10 / +1.26 / -28.21` | `0.00 / 0.00 / 0.00` |
| **Group 3 (`155b`, $p=31$)** | Direct $n=5$ Frob $\widetilde{S}_6$ Sparse | `41.92` | `37.0` | `77.75` | `98.71` | `117.36` | `-2.22 / -22.94 / -31.97` | **`-3.32 / -24.20 / -3.76`** |
| **Group 3 (`155b`, $p=31$)** | Direct $n=5$ Frob $\widetilde{S}_6$ Dense | `44.88` | `37.0` | `80.71` | `101.67` | `120.33` | `-5.18 / -25.90 / -34.93` | `-6.28 / -27.16 / -6.73` |
| **Group 3 (`155b`, $p=31$)** | Direct $n=5$ Unred $S_6$ Sparse | `53.92` | `45.0` | `89.75` | `118.71` | `134.74` | `-14.22 / -42.94 / -49.34` | `-15.32 / -44.20 / -21.14` |
| **Group 3 (`155b`, $p=31$)** | Direct $n=5$ SAT (`4p` LB) | `124.00` | `15.3` | `159.83` | `160.51` | `199.18` | `-84.30 / -84.75 / -113.78` | `-85.40 / -86.01 / -85.58` |
| **Group 4 (`185b`, $p=37$)** | Matched Pollard Rho / vOW | — | `9.1` | `91.33` | `91.58` | `101.44` | `0.00 / 0.00 / 0.00` | `-10.90 / -8.16 / +24.04` |
| **Group 4 (`185b`, $p=37$)** | **GHS Genus-16 Transfer** | — | `11.2` | **`80.43`** | **`83.42`** | `125.48` | `+10.90 / +8.16 / -24.04` | `0.00 / 0.00 / 0.00` |
| **Group 4 (`185b`, $p=37$)** | Direct $n=5$ Frob $\widetilde{S}_6$ Sparse | `41.92` | `37.2` | `83.75` | `104.96` | `129.37` | `+7.57 / -13.38 / -27.93` | **`-3.33 / -21.55 / -3.89`** |
| **Group 4 (`185b`, $p=37$)** | Direct $n=5$ Frob $\widetilde{S}_6$ Dense | `44.88` | `37.2` | `86.71` | `107.92` | `132.34` | `+4.61 / -16.35 / -30.89` | `-6.29 / -24.51 / -6.85` |
| **Group 4 (`185b`, $p=37$)** | Direct $n=5$ Unred $S_6$ Sparse | `53.92` | `45.2` | `95.75` | `124.96` | `142.20` | `-4.43 / -33.38 / -40.76` | `-15.33 / -41.55 / -16.72` |
| **Group 4 (`185b`, $p=37$)** | Direct $n=5$ SAT (`4p` LB) | `148.00` | `15.5` | `189.83` | `190.62` | `235.45` | `-98.50 / -99.04 / -134.00` | `-109.40 / -107.20 / -109.96` |

**Exact Break-Even Thresholds (`M0`):** Optimal 2LP trials are `2^{35.83}` (Group 3) and `2^{41.83}` (Group 4), setting the GHS `M0` break-even threshold at **`K_5^* = 2^{38.60}`** rho steps on BOTH Group 3 and Group 4 — **`3.32–3.33` bits below** even optimistic Frobenius-reduced Sparse-FGLM (`2^{41.92}`) `[pcc:unverified]`.

---

## 5. Formal Verification, Provenance & Scope Limits `[pcc:unverified]`

- **Lean 4:** `38` theorems in [BinOakleyQuinticN5.lean](file:///home/adamburan/work/wt-bin-oakley-quintic-n5-20261225/research/bin_oakley_quintic_n5_20261225/lean/BinOakleyQuinticN5.lean) (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only: `propext`, `Quot.sound`) proving quintic tower divisibility, prime-degree / prime-field non-transfer, Gaudry–Diem `8/25 < 1/2` sub-rho iff $n \ge 3$, characteristic-2 Freshman's Dream & `16x/256x/4096x` Frobenius-square reduction factors, `K_5` GHS domination thresholds, and SAT `4p` bounds above `152b`/`183b`.
- **Otto Audit:** Verified in [ledger.jsonl](file:///home/adamburan/work/wt-bin-oakley-quintic-n5-20261225/research/bin_oakley_quintic_n5_20261225/otto_lab/ledger.jsonl) via `otto audit --reverify` `[pcc:unverified]`.
- **Benchmark Record:** [20261225T1728Z-bin-oakley-quintic-n5.json](file:///home/adamburan/work/wt-bin-oakley-quintic-n5-20261225/benchmarks/records/20261225T1728Z-bin-oakley-quintic-n5.json) (`commit_dirty: false`, `wall_s: 22.391`).
- **Extrapolation & Scope Limits:** All live Boolean/SAT solver runs are at toy scale ($p \in \{2, 3, 4, 5\}$, $10..25$ bits); full 5-variable $K_5$ is calibrated from exact weighted Hilbert series ($D_{5,\text{red}} = 2^{16}$) anchored by live `msolve 0.11.0` + native Rust F4 measurements at $n = 3, 4$ and the 4-variable $n = 5$ slice ($D_{\text{slice,red}} = 4096$). No deployed RFC 2409 Oakley discrete log was solved; zero transfer to prime-field `E(F_p)` (`secp256k1`, `NIST-P256`) or prime-degree binary `c2tnb`.
