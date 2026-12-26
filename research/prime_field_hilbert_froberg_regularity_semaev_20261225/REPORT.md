# Wave 64B Report: Prime-Field `E(F_p)` Semaev Ideals — Exact Hilbert Functions `HF(d)`, Koszul / Fröberg Semi-Regularity & Castelnuovo–Mumford Regularity Barrier (`PRIME-HILBERT-FROBERG-REGULARITY-SEMAEV-20261225`)

- **Study ID:** `PRIME-HILBERT-FROBERG-REGULARITY-SEMAEV-20261225` (`EXP-PHFR-001`)
- **Branch:** `research/prime-hilbert-froberg-regularity-semaev-20261225` (based on `e02d4cd259`)
- **Bench Record:** `benchmarks/records/20261226T0229Z-prime-hilbert-froberg-regularity-semaev.json` (`commit: cd7f9ef2ef`, `commit_dirty: false`, `wall_s: 7.18 s`, raw `benchmarks/20261225-prime-hilbert-froberg-regularity-semaev/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `native/src/main.rs`, `6/6` release unit tests in `0.03 s`, `0` clippy warnings) + live `msolve 0.11.0` F4 + zero-dependency core Lean 4 (`lean/HilbertFrobergSemaev.lean`, `leanprover/lean4:v4.34.1`, `89` theorems, `0 sorry`, `1.87 s` clean `lake build`, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, count, or conclusion below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 64B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed algebraic regularity barrier on prime-field `E(F_p)` Semaev ideals `I_2` (`S_3`) and `I_3` (`S_4`, raw and `S_3`-symmetrized), with `100.0%` calibrated positive controls and `89` machine-checked Lean 4 theorems `[pcc:unverified]`.**

1. **Panel 1 — Positive Controls (`100.0%` Calibrated):**
   - **Control 1A (Koszul Complete Intersection):** Exact incremental $\mathbb{F}_p$ Macaulay-matrix rank matches the closed-form Koszul series $((1 - t^D)/(1 - t))^m$ on **`98/98`** degrees (`0` discrepancy across `m in {2, 3}`, `D in {3, 4, 5, 6}`) with exact quotient dimension $D^m$ on **`8/8`** pairs `[pcc:unverified]`.
   - **Control 1B (Non-Semi-Regular Reducible & Degenerate Controls):** Across **`24/24`** instances (`D in {6, 8, 10}`), replacing `S_3` by an identical bi-degree `(2, 2)` zero-divisor $G_{\text{zd}} = (x_1 - b_1) H_{1,2}$ drops exact Macaulay rank strictly below generic at $d = D + 3$ (`-1` syzygy rank drop, quotient dim `D` vs `0`, nontrivial `msolve` GB size `2` vs `[1]`, **`24/24`**); completely split $G_{\text{split}}$ collapses F4 from `D + 1` rounds to **`1` single round (`24/24`)**; and cancelling $(x_1 - b_1)$ to degree-3 $H_{1,2}$ or univariate divisor $G_{\text{univ}}$ drops BOTH `HF(d)` strictly below the `(4, D, D)` Fröberg series AND `msolve` solving degree `d_solv` strictly below `D + 2` (`d_solv = D + 1` for $H_{1,2}$, `d_solv = D` with `16.8x..20.3x` fewer cells for $G_{\text{univ}}$, **`24/24`**) `[pcc:unverified]`.
2. **Panel 2 — Prime-Field `S_3` (`m = 2`, `24` Prime-Order Curves, `120` `(curve, D)` Pairs):** Prime-field $I_2 = \langle S_3(x_1, x_2, x_Q), P_{\mathcal{B}}(x_1), P_{\mathcal{B}}(x_2) \rangle$ displays **`120/120` (`100.0%`) exact degree-by-degree `HF(d)` parity** with matched generic bi-degree `(2, 2)` polynomials `G22` on UNSAT instances, matches the theoretical Fröberg series `[(1 - t^4)(1 - t^D)^2 / (1 - t)^2]_+` identically up to $d_{\text{reg}}^{\text{Fröb}} = D + 1$ (`120/120`), shows exact positive quotient dimension `>= 2` (`mean 2.000..2.083`) on SAT instances (`120/120`), and forces live `msolve 0.11.0` F4 **`d_solv == D + 2` (`1.000 * |B| + 2`)** on **`120/120`** UNSAT and **`120/120`** SAT instances with bit-for-bit identical peak F4 matrix dimensions `(2D + 9) x (6D - 9)` (`12 D^2 + 36 D - 81` cells, OLS log-log cell exponent **`1.9075 [1.903, 1.912]`**, $R^2 = 0.999829$) `[pcc:unverified]`.
3. **Panel 3 — Prime-Field `S_4` (`m = 3`) Raw vs `S_3`-Symmetrized + MITM/Rho Baseline:** Raw `S_4` (`125` terms, multidegree `(4, 4, 4)`, total degree `12`) matches generic `G444` bit-for-bit in live `msolve` F4 across **`24/24`** instances (`d_solv = 12, 12, 13` for `D = 3, 4, 5`). `S_3`-symmetrization $I_3^{\text{sym}}$ reduces $S_4$ to `35` terms of degree `4` and compresses distinct triples by **exact `3! = 6.000x`** (live `msolve` quotient dimensions of $J_{\mathcal{B}}^{\text{sym}}$ equal $\binom{D}{3} = 1, 4, 10, 20, 35, 56$ on **`6/6`** sizes), yet remainder polynomials $R_0, R_1, R_2$ retain degree `D - 2`, forcing **`d_solv(I_3^{sym}) = D - 1` (`5, 6, 7` for `D = 6, 7, 8`, `24/24`)** — linear $\Omega(|\mathcal{B}|)$ growth. By contrast, exact `MITM/BSGS` (`64/64`, slope **`0.4971 [0.467, 0.527]`**) and `O(1)`-RAM `W = 16` Pollard $\rho$ (`64/64`, slope **`0.5224 [0.387, 0.658]`**, **`608 B`** RAM) solve `12..18b` ECDLP at $\Theta(\sqrt{N})$, whereas a single balanced Macaulay matrix already requires $\Omega(N / m!)$ columns (OLS slopes **`0.9856`** for `m = 2`, **`0.9174`** for `m = 3`) `[pcc:unverified]`.
4. **Panel 4 — Constructive Lean 4 Formalization (`89` Theorems, `0 sorry`):** `lean/HilbertFrobergSemaev.lean` proves the exact Koszul total quotient dimension $\sum_{d=0}^{mD} HF(m, D, d) = D^m$, the exact $m = 2$ Fröberg regularity index $d_{\text{reg}} = D + 1$, the unconditional generator-entry solving-degree floor $d_{\text{solv}} \ge |\mathcal{B}|$ (and $|\mathcal{B}| - 2$ after $S_3$-symmetrization), the Macaulay monomial-basis lower bound $m! \binom{m + d}{m} \ge (d + 1)^m \ge d^m$, and strict super-Pollard-$\rho$ separation $\binom{m + d_{\text{solv}}}{m} > K \sqrt{N}$ once $N > (m! K)^2$ `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls: Exact Koszul Series & Non-Semi-Regular Detection

### 2.1 Control 1A: Complete-Intersection Koszul Hilbert Series (`98/98` Exact Matches)
For $J_{\mathcal{B}} = \langle P_{\mathcal{B}}(x_1), \dots, P_{\mathcal{B}}(x_m) \rangle$ over $\mathbb{F}_{65521}$, live incremental $\mathbb{F}_p$ Macaulay-matrix rank reproduces $((1 - t^D)/(1 - t))^m$ with **`0`** discrepancies across all `8` pairs (`98/98` degrees) `[pcc:unverified]`:

| `m` | `D` | Degrees `0..m*D` | Exact Matches | Expected `D^m` | Measured `V_{<= mD}` | Sample `HF(d)` (`[pcc:unverified]`) |
|---:|---:|---:|---:|---:|---:|---|
| `2` | `3` | `7` | `7/7` | `9` | `9` | `[1, 2, 3, 2, 1, 0, 0]` |
| `2` | `4` | `9` | `9/9` | `16` | `16` | `[1, 2, 3, 4, 3, 2, 1, 0, 0]` |
| `2` | `5` | `11` | `11/11` | `25` | `25` | `[1, 2, 3, 4, 5, 4, 3, 2, 1, 0, 0]` |
| `2` | `6` | `13` | `13/13` | `36` | `36` | `[1, 2, 3, 4, 5, 6, 5, 4, 3, 2, 1, 0, 0]` |
| `3` | `3` | `10` | `10/10` | `27` | `27` | `[1, 3, 6, 7, 6, 3, 1, 0, 0, 0]` |
| `3` | `4` | `13` | `13/13` | `64` | `64` | `[1, 3, 6, 10, 12, 12, 10, 6, 3, 1, 0, 0, 0]` |
| `3` | `5` | `16` | `16/16` | `125` | `125` | `[1, 3, 6, 10, 15, 18, 19, 18, 15, 10, 6, 3, 1, 0, 0, 0]` |
| `3` | `6` | `19` | `19/19` | `216` | `216` | `[1, 3, 6, 10, 15, 21, 25, 27, 27, 25, 21, 15, 10, 6, 3, 1, 0, 0, 0]` |

### 2.2 Control 1B: Reducible Zero-Divisor, Split, & Factor-Cancelled Controls (`24/24` Detected)
By Fröberg's theorem for $m = 2$, the semi-regularity series $[(1 - t^4)(1 - t^D)^2/(1 - t)^2]_+$ is the sharp **lower bound** on `HF(d)` (upper bound on Macaulay rank) for fixed degrees `(4, D, D)`. Across all `24` instances (`8` each at `D in {6, 8, 10}`, `0` `msolve` timeouts), our instrumentation detects every non-semi-regular departure with `100.0%` sensitivity `[pcc:unverified]`:

| `D` | Generic `G_22` (`rank@D+3`, `d_solv`, `rounds`, `cells`) | Zero-Divisor `G_zd` (`rank@D+3`, `quot_dim`, `|GB|`) | Split `G_split` (`rounds`, `zred`) | Factor-Cancelled `H_{1,2}` (`d_solv`, `< Fröb`) | Univariate `G_univ` (`d_solv`, `cells`) `[pcc:unverified]` |
|---:|---|---|---|---|---|
| `6` | `41`, `d=8`, `7` rds, `567` | **`40` (`-1`), dim `6`, `|GB|=2`** | **`1` rd, `2` zred** | **`d=7` (`D+1`), `True`** | **`d=6` (`D`), `28` (`20.3x` smaller)** |
| `8` | `56`, `d=10`, `9` rds, `975` | **`55` (`-1`), dim `8`, `|GB|=2`** | **`1` rd, `2` zred** | **`d=9` (`D+1`), `True`** | **`d=8` (`D`), `54` (`18.1x` smaller)** |
| `10` | `75`, `d=12`, `11` rds, `1,479` | **`74` (`-1`), dim `10`, `|GB|=2`** | **`1` rd, `2` zred** | **`d=11` (`D+1`), `True`** | **`d=10` (`D`), `88` (`16.8x` smaller)** |

---

## 3. Panel 2 — Prime-Field `E(F_p)` `S_3` (`m = 2`, `24` Prime-Order Curves, `120` Instances)

Across all `24` non-anomalous prime-order curves (`4` curves each at `12, 13, 14, 15, 16, 18` bits) and all `5` factor-base sizes `D in {4, 6, 8, 10, 12}` (`480` live `msolve 0.11.0` F4 calls, `0` timeouts), `S_3` exhibits zero algebraic weakness relative to generic bi-degree `(2, 2)` systems `[pcc:unverified]`:

| `D = |B|` | Fröberg `d_reg` | `S_3` `d_solv` (`min..max`, SAT & UNSAT) | Peak F4 Matrix (`S_3 == G_22`) | `S_3` / `G_22` Cells | Dense `G_4` Cells | `S_3` Wall (`ms`) | `S_3` SAT Mean Quot Dim `[pcc:unverified]` |
|---:|---:|---:|---|---:|---:|---:|---:|
| `4` | `5` | **`6..6`** (`D+2`) | `17 x 15` | `255.0` | `264.0` | `40.22` | `2.000` |
| `6` | `7` | **`8..8`** (`D+2`) | `21 x 27` | `567.0` | `475.0` | `37.93` | `2.083` |
| `8` | `9` | **`10..10`** (`D+2`) | `25 x 39` | `975.0` | `765.0` | `38.84` | `2.083` |
| `10` | `11` | **`12..12`** (`D+2`) | `29 x 51` | `1,479.0` | `1,980.0` | `39.57` | `2.083` |
| `12` | `13` | **`14..14`** (`D+2`) | `33 x 63` | `2,079.0` | `4,277.0` | `41.31` | `2.083` |

- **Exact Parity & Closed-Form Scaling:** `S3_UNSAT` matches `G22` bit-for-bit across all degrees `d = 0..2D+2` on **`120/120`** instances and matches `[(1 - t^4)(1 - t^D)^2/(1 - t)^2]_+` identically through $d_{\text{reg}}^{\text{Fröb}} = D + 1$ (`120/120`). Because the leading monomial of $S_3$ is $x_1^2 x_2^2$, the first S-pair $\operatorname{lcm}(x_1^2 x_2^2, x_1^D) = x_1^D x_2^2$ enters at exact degree **`D + 2`** (`1.000 * |B| + 2`), producing exact peak F4 dimensions `(2D + 9) x (6D - 9)` = `12 D^2 + 36 D - 81` cells (OLS log-log slope **`1.9075 [1.903, 1.912]`**, $R^2 = 0.999829$; dense `G_4` scales at **`2.4772 [2.351, 2.603]`**) `[pcc:unverified]`.
- **SAT Quotient Dimension:** On `116/120` SAT instances, `S3_SAT` is indistinguishable from `S3_UNSAT` through $d = 2D$ and diverges only at $d = 2D + 1, 2D + 2$ to quotient dimension `+2` (the symmetric pair $\{(x(P_0), x(P_1)), (x(P_1), x(P_0))\}$); on `4/120` `12b` instances a second distinct factor-base pair collides on $x_Q$, raising quotient dimension to `4` (mean `2.083` for `D >= 6`), yet `msolve` `d_solv` stays locked at `D + 2` on all `120/120` SAT runs `[pcc:unverified]`.

---

## 4. Panel 3 — Prime-Field `S_4` (`m = 3`) Raw vs `S_3`-Symmetrized & MITM/Pollard-$\rho$ Baseline

### 4.1 Panel 3A: Raw `S_4` vs `G444` and `S_3`-Symmetrized `I_3^{sym}` (`8` Curves, `0` Timeouts)

| `D` | Raw `S_4` (`d_solv`, peak mat, cells; `== G444` `24/24`) | `deg(R_j)` | Ordered Distinct $D(D-1)(D-2)$ | Live `msolve` $\dim(R/J_{\mathcal{B}}^{\text{sym}})$ | Compression | `I_3^{sym}` `d_solv` | `I_3^{sym}` Peak Cells (`[pcc:unverified]`) |
|---:|---|---:|---:|---:|---:|---:|---:|
| `3` | `d=12`, `99 x 125`, `12,375` | `1` | `6` | **`1`** ($\binom{3}{3}$) | `6.000x` | `4` | `1,225` |
| `4` | `d=12`, `62 x 125`, `7,750` | `2` | `24` | **`4`** ($\binom{4}{3}$) | `6.000x` | `4` | `1,120` |
| `5` | `d=13`, `115 x 160`, `18,400` | `3` | `60` | **`10`** ($\binom{5}{3}$) | `6.000x` | `4` | `783` |
| `6` | — | `4` | `120` | **`20`** ($\binom{6}{3}$) | `6.000x` | **`5`** (`D-1`) | `1,421` |
| `7` | — | `5` | `210` | **`35`** ($\binom{7}{3}$) | `6.000x` | **`6`** (`D-1`) | `2,368` |
| `8` | — | `6` | `336` | **`56`** ($\binom{8}{3}$) | `6.000x` | **`7`** (`D-1`) | `3,795` |

Rewriting $S_4$ (`125` terms, deg `12`) into elementary symmetric variables $(e_1, e_2, e_3)$ shrinks it to `35` terms of total degree `4` and achieves the exact `3! = 6.000x` quotient-ring compression (`6/6` exact live `msolve` matches to $\binom{D}{3}$). However, dividing $P_{\mathcal{B}}(X)$ modulo $X^3 - e_1 X^2 + e_2 X - e_3$ yields three remainder polynomials $R_0, R_1, R_2$ of **exact degree `D - 2`**, so once $D \ge 6$ live `msolve` F4 resumes linear growth **`d_solv(I_3^{sym}) = D - 1` (`5, 6, 7` on `24/24` instances)** `[pcc:unverified]`.

### 4.2 Panel 3B: Exact MITM/BSGS & Matched `W = 16` Pollard $\rho$ (`64/64` Checked Solves on `12..18b`) `[pcc:unverified]`

| Method / Lower Bound | Solves Checked | OLS Log-Log Slope `[95% CI]` | $R^2$ | `18b` (`N = 211,859`) Cost | Peak RAM `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|
| **`MITM / BSGS`** | **`64/64`** | **`0.4971`** `[0.467, 0.527]` | `0.9888` | `705.0` ops (`0.088 ms`) | `14.4 KiB` |
| **`Pollard rho (W = 16)`** | **`64/64`** | **`0.5224`** `[0.387, 0.658]` | `0.8284` | `958.0` ops (`0.181 ms`) | **`608 B`** (`O(1)`) |
| **`S_3` Balanced Macaulay Cols** ($\binom{2 + \lceil N^{1/2}\rceil}{2}$) | Floor | **`0.9856`** `[0.983, 0.988]` | `1.0000` | **`106,953` cols** (`111.6x` rho ops) | $\Omega(N)$ |
| **`S_4` Balanced Macaulay Cols** ($\binom{3 + \lceil N^{1/3}\rceil}{3}$) | Floor | **`0.9174`** `[0.899, 0.935]` | `0.9988` | **`39,711` cols** (`41.5x` rho ops) | $\Omega(N)$ |

---

## 5. Panel 4 — Constructive Lean 4 Formalization (`89` Theorems, `0 sorry`)

File: `lean/HilbertFrobergSemaev.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `1.87 s` clean `lake build`, `0 sorry`, `#print axioms` verified within `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`.

- **Koszul Complete-Intersection Hilbert Series & Quotient Dimension:** `koszulHF_total_dim` ($\sum_{d=0}^{mD} HF(m, D, d) = D^m$ for all $m, D$), `koszulHF_eq_unconstrained_below_D` ($d < D \implies HF(m+1, D, d) = \binom{d + m}{m}$), `koszulHF_m2_lt_D`, `koszulHF_m2_mid`, `koszulHF_m2_palindrome`, `koszulHF_top_deg_eq_one`, and `koszulHF_eq_zero_of_gt` (exact Castelnuovo–Mumford regularity $m(D-1)$) `[pcc:unverified]`.
- **Exact `m = 2` Fröberg Regularity & `S_3`-Symmetrization Constant Bound:** `frobergM2_d_reg_exact` ($d_{\text{reg}} = D + 1$ for all $D \ge 4$), `s3_sym_compression_exact` ($6 \binom{D}{3} = D(D-1)(D-2)$), `s3_sym_cannot_break_cubic` ($D \ge 6 \implies D^3 \le 24 \binom{D}{3}$) `[pcc:unverified]`.
- **Unconditional Generator-Entry Floor (`d_solv >= |B|`):** `factor_base_multipliers_zero_below_D`, `macaulay_collapses_to_hypersurface_below_D`, `no_unsat_cert_below_D`, `semaev_d_solv_ge_D` ($D \le d_{\text{solv}}$ for any UNSAT or univariate elimination polynomial), and `semaev_sym_d_solv_ge_D_sub_2` ($D - 2 \le d_{\text{solv}}$ for $I_3^{\text{sym}}$) `[pcc:unverified]`.
- **Macaulay Column & Relation-Balance Barrier:** `fact_mul_choose_add`, `macaulay_cols_fact_lower_bound` ($d^m \le m! \binom{m + d}{m}$), `relation_balance_macaulay_cols_ge_N_div_fact` ($N \le m! \binom{m + d_{\text{solv}}}{m}$ whenever $|B|^m \ge N$), `macaulay_cols_strictly_exceeds_pollard_rho` ($K \sqrt{N} < \binom{m + d_{\text{solv}}}{m}$ whenever $N > (m! K)^2$), and `wave64b_master_obstruction` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | Control 1A: `0` discrepancy across `m in {2,3}`, `D in {3..6}`, exact `D^m` | `98/98` exact degree matches, `8/8` exact `D^m` quotient dims | **Confirmed** `[pcc:unverified]` |
| **P2** | Control 1B: `24/24` detection on `G_zd`, `G_split`, `H_{1,2}`, and `G_univ` | `24/24` on all 4 sub-controls, `0` timeouts (`|GB|=2` on `G_zd` over `F_65521` where `H_{1,2}` has no `B x B` root) | **Confirmed** `[pcc:unverified]` |
| **P3** | Panel 2: `120/120` `S_3 == G_22` HF parity, Fröberg to `D+1`, `d_solv == D+2`, `(2D+9)x(6D-9)` | `120/120` exact HF parity, `120/120` Fröberg, `120/120` SAT positive dim, `120/120` `d_solv == D+2` & matrix parity, slope `1.9075` | **Confirmed** `[pcc:unverified]` |
| **P4** | Panel 3A: `24/24` raw `S_4 == G444`, exact `6.000x` sym compression, `d_solv >= D-1` for `D in {6,7,8}` | `24/24` raw parity, `6/6` exact $\binom{D}{3}$ dims (`6.000x`), `24/24` `d_solv == D-1` (`5, 6, 7`) | **Confirmed** `[pcc:unverified]` |
| **P5** | Panel 3B: `64/64` MITM & `W=16` rho (`< 2 KiB`), slopes `[0.45, 0.56]` vs Macaulay `Omega(N)` | `64/64` MITM (`0.4971`) & `64/64` rho (`0.5224`, `608 B`) vs Macaulay `0.9856` (`m=2`) / `0.9174` (`m=3`) | **Confirmed** `[pcc:unverified]` |
| **P6** | Panel 4: Core Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, `< 15 s`, standard axioms | `89` theorems, `0 sorry`, `1.87 s` clean build, `[propext, Classical.choice, Quot.sound]` | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PHFR-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/HilbertFrobergSemaev.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0229Z-prime-hilbert-froberg-regularity-semaev.json`, `benchmarks/20261225-prime-hilbert-froberg-regularity-semaev/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave64b.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
