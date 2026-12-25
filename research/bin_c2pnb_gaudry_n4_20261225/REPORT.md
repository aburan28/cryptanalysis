# `LEAD-ICB-composite-degree-c2pnb`: Composite-Degree ANSI X9.62 `c2pnb176..368` Gaudry–Diem `n = 4` `pi_16` Orbit-Base C1 Toy Ladder vs `c2tnb` Primitive-Prime Null

**Status:** Completed (`[pcc:unverified]`; zero `PCC-*` IDs minted).
**Lead / Hypotheses Resolved:** `LEAD-ICB-composite-degree-c2pnb`, `H-BINSTD-307b43`, `H-BINSTD-e241a8`, `EV-BINSTD-f541ea`, `EV-BINSTD-91ea96`.
**Clean-Tree Implementation Commit:** `38ccb659bd58e75c9b9890e76de685c39a3476d2` (`commit_dirty: false`, `benchrec` wall time `6.969 s` `[pcc:unverified]`).
**Lean 4 Formal Verification:** `32` theorems, `0 sorry`, zero external dependencies (`leanprover/lean4:v4.34.1`, standard axioms only) in [BinC2pnbGaudryN4.lean](file:///home/adamburan/work/wt-bin-c2pnb-gaudry-n4-20261225/research/bin_c2pnb_gaudry_n4_20261225/lean/BinC2pnbGaudryN4.lean) `[pcc:unverified]`.

---

## Executive Verdict on the Binary Decision Gate `[pcc:unverified]`

1. **The `c_trial <= 2^{27}` Decision Gate PASSES via Characteristic-2 Frobenius-Square Reduction (`D = 4096 -> D_red = 512`), whereas Unreduced `S_5` Fails It (`> 2^{27}`):**
   - From first principles over characteristic 2 ($y^2 + xy = x^3 + a x^2 + b$), the exact symmetric summation polynomial $S_5(e_1, e_2, e_3, e_4; x_R, b)$ has `100` monomials of max total degree `8`, and **every monomial has even exponent in $(e_1, e_2, e_3)$** `[pcc:unverified]`.
   - Substituting $(u_1, u_2, u_3, e_4) = (e_1^2, e_2^2, e_3^2, e_4)$ is an exact bijection on $\mathbb{F}_Q$-rational solutions in characteristic 2 that drops the DRL Gröbner solving degree from `d_solv = 26` to **`d_solv = 14`**, drops the exact quotient dimension `8x` from `D = 4096 = 2^{12}` to **`D_red = 512 = 2^9`**, drops per-worker FGLM state memory `64x` (`6` bits) from `D^2 = 2^{24}` to **`D_red^2 = 2^{18}`** $\mathbb{F}_Q$-elements, and drops dense FGLM cost `512x` (`9` bits) — cross-verified with `100%` exact agreement between our native zero-dependency Rust F4 solver and `msolve 0.11.0` `[pcc:unverified]`.
   - Extrapolated to `c2pnb304w1` ($\log_2 Q = 76$) using the measured batched rho-step denominator (`49.00` $\mathbb{F}_Q$-mults/rho step) and the measured asymptotic root-finding slope (`262,209.19` $\mathbb{F}_Q$-mults/bit vs theoretical $512^2 = 262{,}144$):
     - **Frobenius-square-reduced $\widetilde{S}_5$ (`D_red = 512`), Sparse-FGLM:** **`c_trial = 2^{22.54}`** (`95%` bootstrap CI `[22.53, 22.55]`), **`4.46` bits below `2^{27}`** `[pcc:unverified]`.
     - **Frobenius-square-reduced $\widetilde{S}_5$ (`D_red = 512`), Dense FGLM:** **`c_trial = 2^{23.51}`** (`95%` CI `[23.51, 23.51]`), **`3.49` bits below `2^{27}`** `[pcc:unverified]`.
     - **Frobenius-square-reduced $\widetilde{S}_5$ (`D_red = 512`), Conservative XOR / eigen-step charge (`2x` work, `45` $\mathbb{F}_Q$/rho):** **`c_trial = 2^{23.66}`**, **`3.34` bits below `2^{27}`** `[pcc:unverified]`.
     - **Unreduced $S_5$ (`D = 4096`):** **`2^{28.11}`** (sparse-FGLM) and **`2^{32.39}`** (dense FGLM) — both **`> 2^{27}`** `[pcc:unverified]`.
2. **Exact Three-Metric Ruling on `c2pnb176..368` (Frobenius-Reduced `D_red = 512`):**
   - **`M0` (Time-only vs matched $|\langle \pi_{16}, -1 \rangle|$-rho):** C1 beats rho on **all 5/5 curves** by **`+5.32` to `+30.32` bits** (sparse-FGLM) and **`+4.75` to `+29.76` bits** (conservative XOR) `[pcc:unverified]`.
   - **`M1` (Mesh Area-Time `mesh-a`):** The mesh area-time win stays **ALIVE** and expands to **3 curves**: `c2pnb272w1` (**`+4.50` bits**), `c2pnb304w1` (**`+6.01` bits**, dense **`+5.35` bits**), and `c2pnb368w1` (**`+4.15` bits**); even under `mesh-b` (charging the full 2LP graph store), `c2pnb272w1` holds **`+1.33` bits** `[pcc:unverified]`.
   - **`M2` (Program `T x Mem` vs vOW `6nW` at `p = 0`, `TxM-b-best`, and `MM-1`):** C1 **REMAINS DOMINATED ON ALL 5/5 CURVES** across every regime: worst-case best `TxM-a-p0` margin is **`-29.54` bits** (`-29.54` to `-39.73` bits), `MM1-a` max margin is **`-4.05` bits** (`-4.05` to `-13.19` bits), and `TxM-b-best` (charging the 2LP graph store) loses on all 5 curves (`-1.32` to `-12.44` bits) `[pcc:unverified]`.
3. **Zero Transfer to Prime-Degree Binary (`c2tnb`) or Prime-Field `E(F_p)` (`transfers_to_prime_field_fp: false`):**
   - All prime-degree binary curves (`p in {19, 23, 29, 31, 37}` and deployed `c2tnb` primes `{191, 239, 359, 431}`) have **`0` proper intermediate subfields** and **`0` fixed-$n = 4$ towers**, collapsing Weil descent to full-extension boolean systems of size $p$ over $\mathbb{F}_2$ (`H-BINSTD-e241a8`) `[pcc:unverified]`.
   - Over prime fields `E(F_p)` (`secp256k1`, `NIST-P256`), extension degree $n = 1$, Frobenius is trivial ($\text{ord}(\pi_p) = 1$), and characteristic-2 square-variable reduction does not exist (`transfers_to_prime_field_fp: false`) `[pcc:unverified]`.

![c_trial scaling and three-metric margins](REPORT.svg)

---

## 1. Arm A — Structural Precondition & Subfield-Base Emptiness (`H-BINSTD-307b43`) `[pcc:unverified]`

Exact arbitrary-precision Weil trace recursion in Rust (`5/5` pass) reproduces every ANSI X9.62 `c2pnb` prime subgroup order $r = \#E(\mathbb{F}_{2^{16k}})/h$ and confirms $h = \#E(\mathbb{F}_{2^{16}}) = 2^{16} + 1 - t$ with $\gcd(h, r) = 1$, forcing $G \cap E(\mathbb{F}_{2^{16}}) = \{\mathcal{O}\}$ (pure subfield factor base structurally empty in $G$) `[pcc:unverified]`:

| Curve | $m = 16k$ | $k$ | $t$ | $h = \#E(\mathbb{F}_{2^{16}})$ | $\log_2 r$ | $\|\langle \pi_{16}, -1\rangle\|$ | Matched Rho (bits) | $|\Delta|$ vs Frozen | $\text{ord}_k(2^{16})$ | $\phi$-Factors ($2^f$ Subspaces) | $\gcd(h, r) = 1$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `c2pnb176v1` | 176 | 11 | 147 | 65390 | 160.0032 | 22 | 78.0976 | 0.0024 | 5 | 3 (8) | `true` |
| `c2pnb208w1` | 208 | 13 | 441 | 65096 | 192.0097 | 26 | 93.9804 | 0.0004 | 3 | 5 (32) | `true` |
| `c2pnb272w1` | 272 | 17 | 251 | 65286 | 256.0055 | 34 | 125.7848 | 0.0048 | 1 | 17 (131072) | `true` |
| `c2pnb304w1` | 304 | 19 | 467 | 65070 | 288.0103 | 38 | 141.7069 | 0.0031 | 9 | 3 (8) | `true` |
| `c2pnb368w1` | 368 | 23 | 145 | 65392 | 352.0032 | 46 | 173.5656 | 0.0045 | 11 | 3 (8) | `true` |

**Toy Subfield-Base Control ($k = 5$, $E/\mathbb{F}_{2^4}: y^2 + xy = x^3 + 9$ over $\mathbb{F}_{2^{20}}$):** `0 / 64` nontrivial targets in prime-order $G$ hit $E(\mathbb{F}_{2^4})$, whereas `11 / 11` nontrivial cofactor targets decompose inside $E(\mathbb{F}_{2^4})$ (`toy_subfield_control_pass: true`) `[pcc:unverified]`.

---

## 2. Arm B — C1 Toy Ladder (`k in {5, 7, 9, 11, 13}`), `msolve 0.11.0` Cross-Check & End-to-End DLP Solves `[pcc:unverified]`

### 2.1 `msolve 0.11.0` Exact Cross-Verification (Irreducible Quartic $\mathbb{F}_{2^{32}} = \mathbb{F}_{2^8}[t]/(t^4 + t^3 + t + \text{0x07})$)

| System | `msolve` $d_{\text{solv}}$ | Native $d_{\text{solv}}$ | `msolve` GB Size | Native GB Size | `msolve` $D$ | Native $D$ | `msolve` Peak Matrix | Exact Match |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
| Unreduced $S_5(e_1,e_2,e_3,e_4)$ | 26 | 26 | 16 | 16 | 4096 | 4096 | `1451 x 1961` | `true` |
| Frobenius-Reduced $\widetilde{S}_5(u_1,u_2,u_3,e_4)$ | 14 | 14 | 85 | 85 | 512 | 512 | `2050 x 2560` | `true` |

### 2.2 Live C1 Toy Ladder Measurements (`E / F_{2^4}` lifted to `F_{2^{4k}}`)

Every rung uses a verified ordinary curve $E/\mathbb{F}_{2^4}$ with $\text{Tr}_{\mathbb{F}_{2^4}/\mathbb{F}_2}(b) = 1$ (guaranteeing $\sim Q/2$ liftable $x$-values in $\mathbb{F}_{2^k}$) and a prime-order subgroup $G$ coprime to the cofactor. Batched Montgomery rho step measures `49.00` $\mathbb{F}_Q$-mults across all five rungs (within `c1_model.py`'s `[45, 54]` band) `[pcc:unverified]`:

| $k$ (bits) | $|FB_x|$ ($N$ orb.) | Planted Checked `[pcc:unverified]` | $d_{\text{solv}} / D_{\text{red}}$ | $\text{nnz}(M_{u_3})$ | F4 ($\mathbb{F}_Q$) | MatBuild ($\mathbb{F}_Q$) | Sparse-FGLM ($\mathbb{F}_Q$) | RootFind ($\mathbb{F}_Q$) | $\log_2 c_{\text{trial}}$ (Sparse / Dense) | MITM $p_{\text{dec}}$ (Parity) |
|---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 (20b) | 15 (3) | 4/4 | 14 / 512 | 48,691 | 27.1M | 190.4M | 50.5M | 2.5k | `22.38` / `23.46` | `0.0720` (`8/8`) |
| 7 (28b) | 63 (9) | 4/4 | 14 / 512 | 50,061 | 27.8M | 198.6M | 51.9M | 17.9k | `22.44` / `23.46` | `0.0744` (`8/8`) |
| 9 (36b) | 255 (29) | 4/4 | 14 / 512 | 50,331 | 28.2M | 201.3M | 52.2M | 263.6k | `22.46` / `23.46` | *(sub-FB 32/255)* |
| 11 (44b) | 1023 (93) | 3/3 | 14 / 512 | 50,410 | 28.6M | 202.0M | 52.3M | 787.3k | `22.46` / `23.46` | — |
| 13 (52b) | 4096 (316) | 3/3 | 14 / 512 | 50,430 | 28.7M | 202.4M | 52.3M | 1,312.5k | `22.47` / `23.46` | — |

**Key Observations `[pcc:unverified]`:**
- **Exact Scaling Law:** F4 + multiplication-matrix build + sparse-FGLM is flat in $k$ (`278.4M` $\mathbb{F}_Q$-mults), while Cantor–Zassenhaus root-finding adds **`262,209.19` $\mathbb{F}_Q$-mults per bit** of $\log_2 Q$ for $k \ge 9$ ($2^k \ge 512$), matching the theoretical $D_{\text{red}}^2 = 512^2 = 262{,}144$ to `0.025%`.
- **Halving-Coset Yield Enrichment:** At full-FB $k = 5, 7$, `empirical_p_dec` is `0.0720` / `0.0744` (vs naive `1/24 = 0.0417`) because every $x \in \mathbb{F}_{2^k}$ satisfies $\text{Tr}_{\mathbb{F}_{2^{4k}}/\mathbb{F}_2}(x) = 4 \text{Tr}(x) = 0$, placing all factor-base points inside the index-2 subgroup $2E(\mathbb{F}_{2^{4k}})$ (`2x` density in $G$; conservative `p_dec = 1/24` is retained in Arm D).
- **2LP Percolation (H2):** Synthetic random-graph calibration gives $\kappa = 2.37, 2.49, 1.83, 1.53$ at $N = 93, 315, 10^4, 10^5$, approaching $\kappa \to 1$ as $s/N \to 0$.
- **End-to-End Synthetic DLP Verification (`6/6 = 100%`):** All 3 seeds at $k = 5$ ($r = 87{,}421$, `3` orbit columns, `10` relations) and all 3 seeds at $k = 7$ ($r = 22{,}366{,}891$, `9` orbit columns, `16` relations) recovered exact $d_{\text{rec}}$ with $d_{\text{rec}} \cdot G = Q$, matching $|\langle \pi_4, -1 \rangle|$-quotiented Pollard rho (`26..79` steps at $k=5$, `947..1560` steps at $k=7$).

### 2.3 Extrapolated `c_trial` at Deployed `c2pnb176..368` (`log2` Rho Steps, `95%` Bootstrap CIs) `[pcc:unverified]`

| Curve | $\log_2 Q$ | Frob $D=512$ Sparse (`95%` CI) | Frob $D=512$ Dense (`95%` CI) | Frob $D=512$ Cons. XOR | Unred $D=4096$ Sparse | Unred $D=4096$ Dense |
|---|---:|---:|---:|---:|---:|---:|
| `c2pnb176v1` | 44 | `22.50` `[22.49, 22.51]` | `23.49` `[23.49, 23.49]` | `23.62` | `28.05` | `32.39` |
| `c2pnb208w1` | 52 | `22.51` `[22.50, 22.52]` | `23.49` `[23.49, 23.49]` | `23.63` | `28.07` | `32.39` |
| `c2pnb272w1` | 68 | `22.53` `[22.52, 22.54]` | `23.50` `[23.50, 23.50]` | `23.65` | `28.10` | `32.39` |
| `c2pnb304w1` | 76 | `22.54` `[22.53, 22.55]` | `23.51` `[23.51, 23.51]` | `23.66` | `28.11` | `32.39` |
| `c2pnb368w1` | 92 | `22.56` `[22.55, 22.57]` | `23.52` `[23.52, 23.52]` | `23.68` | `28.14` | `32.39` |

---

## 3. Arm C — `c2tnb` Primitive-Prime Null Ladder (`H-BINSTD-e241a8`) & Prime-Field Non-Transfer `[pcc:unverified]`

- **Toy & Deployed Prime-Degree Binary Nulls:** Across $p \in \{19, 23, 29, 31, 37\}$ and deployed ANSI `c2tnb` primes $\{191, 239, 359, 431\}$, every curve has `0` proper intermediate subfields ($1 < d < p$) and `0` fixed-$n = 4$ Gaudry–Diem towers (`p % 4 != 0`), forcing full-extension boolean Weil descent with $p$ equations over $\mathbb{F}_2$ (`s4_boolean_vars_m3` growing linearly from `21` to `432`) `[pcc:unverified]`.
- **HOLD-N Primitive-Prime Separation:** Exact multiplicative order computation separates primitive primes $p \in \{19, 29, 37\}$ ($\text{ord}_p(2) = p - 1, f = 2$) from non-primitive primes $p = 23$ ($f = 3$) and $p = 31$ ($\text{ord}_{31}(2) = 5, f = 7$), confirming `H-BINSTD-e241a8`'s disqualification of $p = 31$ as a trivial-lattice null `[pcc:unverified]`.
- **Prime-Field Non-Transfer (`transfers_to_prime_field_fp: false`):** Both `secp256k1` and `NIST-P256` have extension degree $n = 1$, `0` proper subfields, trivial Frobenius order `1`, and no characteristic-2 square-variable reduction (`transfers_gaudry_n4: false`) `[pcc:unverified]`.

---

## 4. Arm D — Certified Three-Metric Cost Table for `c2pnb176..368` `[pcc:unverified]`

All `c1_model.py` T0 program baselines reproduce to `max |diff| = 0.0350 <= 0.05` bit (`arm_d_t0_repro_pass: true`). Margins are in bits (`+` = C1 cheaper than baseline) `[pcc:unverified]`:

| Curve | Regime | $\log_2 c_{\text{trial}}$ | `M0` Time | `M1` Mesh-a | `M1` Mesh-b | `M2` TxM-a-p0 | `M2` TxM-a-best | `M2` TxM-b-best | `M2` MM1-a |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `c2pnb176v1` | Frob `D=512` Sparse | 22.50 | `+5.32` | `-3.56` | `-3.56` | `-29.54` | `-8.09` | `-8.09` | `-4.05` |
| `c2pnb176v1` | Frob `D=512` ConsXOR | 23.62 | `+4.75` | `-4.19` | `-4.19` | `-30.39` | `-8.66` | `-8.66` | `-4.79` |
| `c2pnb176v1` | Unred `D=4096` Dense | 32.39 | `+0.17` | `-12.68` | `-12.68` | `-37.20` | `-19.25` | `-19.25` | `-13.32` |
| `c2pnb208w1` | Frob `D=512` Sparse | 22.51 | `+9.57` | `-0.84` | `-0.84` | `-31.10` | `-3.85` | `-3.85` | `-4.58` |
| `c2pnb208w1` | Frob `D=512` ConsXOR | 23.63 | `+9.00` | `-1.47` | `-1.47` | `-31.95` | `-4.41` | `-4.41` | `-5.42` |
| `c2pnb208w1` | Unred `D=4096` Dense | 32.39 | `+4.58` | `-9.70` | `-9.70` | `-38.59` | `-14.83` | `-14.83` | `-12.37` |
| `c2pnb272w1` | Frob `D=512` Sparse | 22.53 | `+17.92` | **`+4.50`** | **`+1.33`** | `-34.45` | `+3.89` | `-1.32` | `-7.90` |
| `c2pnb272w1` | Frob `D=512` ConsXOR | 23.65 | `+17.36` | **`+3.86`** | **`+0.71`** | `-35.30` | `+3.23` | `-1.88` | `-8.75` |
| `c2pnb272w1` | Unred `D=4096` Dense | 32.39 | `+12.99` | `-4.27` | `-4.76` | `-41.87` | `-6.49` | `-7.34` | `-15.32` |
| `c2pnb304w1` | Frob `D=512` Sparse | 22.54 | `+22.07` | **`+6.01`** | `-0.32` | `-36.18` | `+3.76` | `-4.98` | `-9.64` |
| `c2pnb304w1` | Frob `D=512` ConsXOR | 23.66 | `+21.51` | **`+5.24`** | `-0.94` | `-37.03` | `+2.92` | `-5.54` | `-10.49` |
| `c2pnb304w1` | Unred `D=4096` Dense | 32.39 | `+17.14` | `-1.91` | `-5.81` | `-43.59` | `-4.12` | `-9.94` | `-17.05` |
| `c2pnb368w1` | Frob `D=512` Sparse | 22.56 | `+30.32` | **`+4.15`** | `-3.68` | `-39.73` | `+0.27` | `-12.44` | `-13.19` |
| `c2pnb368w1` | Frob `D=512` ConsXOR | 23.68 | `+29.76` | **`+3.35`** | `-4.31` | `-40.57` | `-0.57` | `-13.01` | `-14.04` |
| `c2pnb368w1` | Unred `D=4096` Dense | 32.39 | `+25.40` | `-2.89` | `-9.16` | `-47.12` | `-7.12` | `-17.38` | `-20.58` |

**Mesh-a Break-Even Thresholds:** At $D_{\text{red}} = 512$, the `mesh-a` break-even $c_{\text{trial}}$ moves up to `2^{31.22}` (`c2pnb304w1`) and `2^{28.36}` (`c2pnb368w1`), giving `> 4.5` bits of safety margin over our measured Frobenius-reduced `c_trial = 2^{22.54}` (`2^{23.66}` conservative XOR) `[pcc:unverified]`.

---

## 5. Formal Verification & Provenance `[pcc:unverified]`

- **Lean 4:** `32` theorems in [BinC2pnbGaudryN4.lean](file:///home/adamburan/work/wt-bin-c2pnb-gaudry-n4-20261225/research/bin_c2pnb_gaudry_n4_20261225/lean/BinC2pnbGaudryN4.lean) (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only: `propext`, `Quot.sound`) covering subfield tower divisibility, prime non-divisibility by `4`, coprime subgroup exclusion (`G ∩ E(F_q) = {O}`), `|<pi_q, -1>| = 2k`, exact `8x/64x/512x` Frobenius-square reduction factors, Gaudry–Diem sub-rho iff $n \ge 3$, AM-GM balance, and three-metric (`M0/M1/M2`) inequalities.
- **Otto Audit:** Verified in [ledger.jsonl](file:///home/adamburan/work/wt-bin-c2pnb-gaudry-n4-20261225/research/bin_c2pnb_gaudry_n4_20261225/otto_lab/ledger.jsonl) via `otto audit --reverify` `[pcc:unverified]`.
- **Benchmark Record:** [20261225T1649Z-bin-c2pnb-gaudry-n4.json](file:///home/adamburan/work/wt-bin-c2pnb-gaudry-n4-20261225/benchmarks/records/20261225T1649Z-bin-c2pnb-gaudry-n4.json) (`commit_dirty: false`, `wall_s: 6.969`).
- **Scope Limits:** All empirical measurements are at toy scale ($20..52$ bits) extrapolated to `c2pnb176..368` via the exact affine $\log_2 Q$ scaling law; no deployed curve DLP was run; zero transfer to prime-degree binary (`c2tnb`) or prime-field `E(F_p)` curves.
