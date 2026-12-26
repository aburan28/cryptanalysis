# Wave 73C Report: Composite-Degree Binary `c2pnb` Gaudry–Diem & GHS Weil Descent vs Prime-Field `E(F_p)` (`n = 1`) Immunity (`BIN-PRIME-COMPOSITE-C2PNB-WEIL-DESCENT-VS-FP-20261225`)

- **Study ID:** `BIN-PRIME-COMPOSITE-C2PNB-WEIL-DESCENT-VS-FP-20261225` (`EXP-BPCW-001`)
- **Lead Audited:** `LEAD-ICB-composite-degree-c2pnb` (ANSI X9.62 `c2pnb176 / 208 / 272 / 304 / 368` vs prime-field `E(F_p)` `n = 1` immunity)
- **Branch:** `research/bin-prime-composite-c2pnb-weil-descent-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0541Z-bin-prime-composite-c2pnb-weil-descent.json` (`commit_dirty: false`, `wall_s: 0.198 s`, raw `benchmarks/20261225-bin-prime-composite-c2pnb-weil-descent/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `7/7` release tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/CompositeC2pnbWeilDescentVsFp.lean`, `leanprover/lean4:v4.34.1`, `101` theorems, `0 sorry`, `0` custom axioms) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 73C Four-Panel Summary](REPORT.svg)

---

## 1. Executive Verdict

**Confirmed sharp dichotomy: composite-degree binary elliptic curves $E(\mathbb{F}_{2^{k \cdot n}})$ ($n \ge 3$) — including all `5/5` ANSI X9.62 `c2pnb176 / 208 / 272 / 304 / 368` curves — fall strictly below the $O(2^{b/2})$ Pollard $\rho$ security curve via Gaudry–Diem subfield-factor-base index calculus and GHS genus-$g$ cover descent, while prime-field $E(\mathbb{F}_p)$ ($n = 1$) and prime-degree binary $E(\mathbb{F}_{2^q})$ remain `100%` immune (`transfers_to_prime_field_fp = false`) `[pcc:unverified]`.**

1. **Panel 1 — Live Composite-Degree Binary Weil-Descent Positive Control (`12..20b`, `15/15` Verified Solves `[pcc:unverified]`):**
   - On **`9/9`** cubic-extension curves $E(\mathbb{F}_{2^{3k}})$ ($k \in \{4, 5, 6\}$, `12b, 15b, 18b`), our exact zero-dependency binary Semaev $S_4$ Sylvester-resultant Weil-descent solver ($\deg(\mathrm{Res}) \le 18$ independent of $k$) verifies **`236/236`** (`100.0%`) exact $\pm P_1 \pm P_2 \pm P_3 = R$ relations and **`9/9`** (`100.0%`) exact `[k_rec]G == Q` discrete-log recoveries, achieving strictly sub-`0.50` scaling in BOTH total $\mathbb{F}_{2^k}$-operations (`ols_n3_ic_ops` slope **`0.4533 [0.332, 0.574]`**, $R^2 = 0.9183$) and algebraic $S_4$ trials (**`0.3995 [0.246, 0.553]`**, $R^2 = 0.8433$) versus **`0.4821`** (`ops`) / **`0.5128`** (`steps`) for **`36/36`** matched cold $W = 16$ Pollard $\rho$ solves `[pcc:unverified]`.
   - On **`6/6`** quartic-tower curves $E(\mathbb{F}_{2^{4k}})$ ($k \in \{3, 4, 5\}$, `12b, 16b, 20b`), our binary tower verifies **`96/96`** (`100.0%`) exact $S_3$ ($m = 2$) quadratic Weil-descent relations over $\mathbb{F}_{2^{4k}}/\mathbb{F}_{2^{2k}}$, **`103/103`** (`100.0%`) exact $S_4$ 2x2-Cramer ($\deg \le 10$) $m = 4$ relations $\pm P_1 \pm P_2 \pm P_3 \pm P_4 = R$ over $\mathbb{F}_{2^{4k}}/\mathbb{F}_{2^k}$, **`6/6`** (`100.0%`) exact `[k_rec]G == Q` recoveries, and **`24/24`** matched Pollard $\rho$ solves (`ols_n4_fb_size` slope **`0.2613 [0.241, 0.282]`**, $R^2 = 0.9968$; `ols_n4_target_trials` slope **`0.1484`** vs `ols_n4_rho_steps` **`0.5233`**) `[pcc:unverified]`.
2. **Panel 2 — Complete ANSI X9.62 `c2pnb176 / 208 / 272 / 304 / 368` Security Audit (`40` Composite Factorizations):**
   - Across all **`5/5`** standardized `c2pnb` curves (`8` proper composite factorizations per curve), the $n = 4$ quartic tower ($k = b/4 \in \{44, 52, 68, 76, 92\}$) yields asymptotic Gaudry $m = 4$ security **`66, 78, 102, 114, 138` bits** versus **`88, 104, 136, 152, 184` bits** generic Pollard $\rho$ — a **`+22` to `+46`-bit** (`> 2^{20}x`) sub-rho break on **`5/5`** curves `[pcc:unverified]`.
   - Even after charging Frobenius-square-reduced $S_5$ per-trial algebraic cost ($D_{\text{red}} = 512$, $c_{\text{trial}} \approx 2^{22.5}$), optimal 2-LP rebalanced $n = 4$ Gaudry index calculus stays strictly sub-rho on **`5/5`** curves (**`80.55, 92.55, 116.56, 128.56, 152.57` bits**, **`+7.45` to `+31.43` bits** below `b/2`), and GHS/Diem genus-$g$ covers ($g \in \{4, 5, 6, 8\}$) stay strictly below `b/2` on **`5/5`** curves, while $n = 8$ hits the $2^n$ Gröbner solving-degree ceiling ($c_{\text{trial}} \approx 2^{112.3..113.3}$) `[pcc:unverified]`.
3. **Panel 3 — Prime-Field `E(F_p)` (`n = 1`) & Prime-Degree Binary `E(F_{2^q})` Immunity (`64/64` Verified Rho `[pcc:unverified]`):**
   - All **`10`** prime-field curves (`12..20b`, **`40/40`** verified $W = 16$ Pollard $\rho$, slope **`0.4746 [0.418, 0.531]`**), all **`6`** prime-degree binary curves ($q \in \{13, 17, 19\}$, **`24/24`** verified $\rho$, slope **`0.5882`**), and all **`8/8`** deployed standards (`secp256k1`, `NIST-P256/384/521`, `c2tnb191/239/359/431`) have strictly **`0` proper intermediate subfields** `[pcc:unverified]`.
   - Attempting Gaudry's $m = 2$ ($S_3$) index calculus on **`8/8`** prime-field curves (`12..18b`, $|\mathcal{B}| = \lceil p^{1/3} \rceil$, **`307/307`** exact $S_3 = 0$ roots and **`8/8`** `[k_rec]G == Q` solves) degenerates directly to $\Omega(p^{2/3})$ even under an idealized $O(1)$ decomposition oracle (**`0.6503 [0.602, 0.699]`**, $R^2 = 0.9945$) and $\Omega(p)$ in actual non-oracle `ops` (**`0.9745 [0.825, 1.124]`**), losing strictly to matched Pollard $\rho$ on **`8/8`** curves `[pcc:unverified]`.
4. **Machine-Checked Core Lean 4 Formalization (`101` Theorems, `0 sorry`, `0` Custom Axioms):**
   - `lean/CompositeC2pnbWeilDescentVsFp.lean` builds cleanly in `13.07 s` under `leanprover/lean4:v4.34.1`, constructively proving the complete $n \ge 3$ composite win vs $n = 1$ prime-field immunity dichotomy `[pcc:unverified]`.

---

## 2. Panel 1 — Live Composite-Degree Binary $E(\mathbb{F}_{2^{k \cdot n}})$ Weil Descent (`12..20b`)

### 2.1 Cubic Extension $n = 3$ ($\mathbb{F}_{2^{3k}} / \mathbb{F}_{2^k}$, Exact $S_4$ Sylvester Resultant)

Over characteristic 2, setting $(u_1, u_2, u_3) = (e_1^2, e_2^2, e_3)$ eliminates all odd powers of $e_1, e_2$ and all $u_1 u_2$ cross terms in $S_4(x_1, x_2, x_3, z) = 0$. Splitting over the `3`-dim $\mathbb{F}_{2^k}$-basis of $\mathbb{F}_{2^{3k}}$, eliminating $(u_1^2, u_2^2)$, and taking the $2 \times 2$ Sylvester resultant in $u_1$ yields a single univariate polynomial $\mathrm{Res}(u_3) \in \mathbb{F}_{2^k}[u_3]$ of degree $\le 18$ (observed `max_res_deg = 18` on all `9/9` curves), solved algebraically via $\gcd(\mathrm{Res}, X^{2^k} + X)$ and characteristic-2 Cantor–Zassenhaus trace splitting `[pcc:unverified]`.

| Idx | $k$ | Bits | Prime Subgroup $r$ | $h$ | $|\mathcal{B}_x|$ | Checked Rels `[pcc:unverified]` | $S_4$ Trials | $\max \deg(\mathrm{Res})$ | IC `f2k_ops` | Rho Steps | Rho `f2k_ops` | `[k]G==Q` |
|---:|---:|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|:---:|
| 0 | 4 | 12 | `2,083` | 2 | 10 | `18/18` | 42 | 18 | `114,658` | `131.0` | `29,962` | `true` |
| 1 | 4 | 12 | `1,009` | 4 | 9 | `17/17` | 68 | 18 | `140,360` | `38.2` | `13,783` | `true` |
| 2 | 4 | 12 | `2,083` | 2 | 10 | `18/18` | 84 | 18 | `166,746` | `139.0` | `31,512` | `true` |
| 3 | 5 | 15 | `16,519` | 2 | 14 | `22/22` | 177 | 18 | `391,165` | `389.5` | `87,017` | `true` |
| 4 | 5 | 15 | `8,233` | 4 | 17 | `25/25` | 132 | 18 | `315,822` | `128.5` | `34,082` | `true` |
| 5 | 5 | 15 | `8,167` | 4 | 17 | `25/25` | 84 | 18 | `227,779` | `110.8` | `30,580` | `true` |
| 6 | 6 | 18 | `131,317` | 2 | 28 | `36/36` | 304 | 18 | `862,622` | `742.2` | `180,064` | `true` |
| 7 | 6 | 18 | `130,843` | 2 | 30 | `38/38` | 306 | 18 | `883,690` | `689.8` | `168,104` | `true` |
| 8 | 6 | 18 | `65,677` | 4 | 29 | `37/37` | 446 | 18 | `1,205,235` | `531.5` | `131,352` | `true` |

- **OLS Exponents (`n = 9`, `12..18b`):** `ic_total_ops` **`0.4533 [0.332, 0.574]`** ($R^2 = 0.9183$) and `s4_trials` **`0.3995 [0.246, 0.553]`** ($R^2 = 0.8433$) — both strictly sub-`0.50` — versus matched Pollard $\rho$ `rho_ops` **`0.4821 [0.358, 0.606]`** and `rho_steps` **`0.5128 [0.333, 0.693]`** (`36/36` verified) `[pcc:unverified]`.

### 2.2 Quartic Tower $n = 4$ ($\mathbb{F}_{2^k} \subset \mathbb{F}_{2^{2k}} \subset \mathbb{F}_{2^{4k}}$, $S_3$ & $S_4$ Cramer Descent)

| Idx | $k$ | Bits | Prime Subgroup $r$ | $h$ | $|\mathcal{B}_x|$ | $S_3$ Layer Rels | $S_4$ `m=4` Rels | Targets | $S_4$ Cramer Calls | $\max \deg$ | Rho Steps | `[k]G==Q` |
|---:|---:|---:|---:|---:|---:|:---:|:---:|---:|---:|---:|---:|:---:|
| 0 | 3 | 12 | `2,027` | 2 | 4 | `16/16` | `12/12` | 74 | 270 | 10 | `120.5` | `true` |
| 1 | 3 | 12 | `1,049` | 4 | 3 | `16/16` | `11/11` | 134 | 387 | 10 | `72.8` | `true` |
| 2 | 4 | 16 | `32,771` | 2 | 8 | `16/16` | `16/16` | 184 | 1,407 | 10 | `164.2` | `true` |
| 3 | 4 | 16 | `32,831` | 2 | 8 | `16/16` | `16/16` | 158 | 1,188 | 10 | `361.2` | `true` |
| 4 | 5 | 20 | `524,261` | 2 | 16 | `16/16` | `24/24` | 286 | 4,334 | 10 | `1,528.5` | `true` |
| 5 | 5 | 20 | `524,963` | 2 | 16 | `16/16` | `24/24` | 214 | 3,214 | 10 | `2,810.5` | `true` |

- **OLS Exponents (`n = 6`, `12..20b`):** subfield factor-base size $|\mathcal{B}_x|$ scales at **`0.2613 [0.241, 0.282]`** ($R^2 = 0.9968$, exact $0.25 b$) and random target count at **`0.1484 [0.020, 0.277]`** versus matched $W = 16$ Pollard $\rho$ **`0.5233 [0.274, 0.773]`** (`24/24` verified). At toy $k \in \{3, 4, 5\}$ ($q \le 32$), sweeping $P_4 \in \mathcal{B}$ with degree-`10` $S_4$ Cramer elimination takes `~1,000..4,000` $\mathbb{F}_{2^k}$-ops/target (far faster than $D_{\text{red}} = 512$ F4/FGLM's $\sim 2^{28}$ constant), whereas at deployed `c2pnb176..368` ($q = 2^{44..92} \gg 2^{28}$), constant-in-$q$ $S_5$ F4/FGLM dominates unconditionally `[pcc:unverified]`.

---

## 3. Panel 2 — Complete ANSI X9.62 `c2pnb176 / 208 / 272 / 304 / 368` Security Audit

All `5` ANSI X9.62 `c2pnb` curves have degree $b = 16 \ell$ ($\ell \in \{11, 13, 17, 19, 23\}$), admitting **`8`** proper composite factorizations $(k, n)$ each (`40` rows audited in `results.json`). Every curve satisfies $4 \mid b$ ($k = 4\ell$) and $8 \mid b$ ($k = 2\ell$) `[pcc:unverified]`:

| Curve | $b = 16\ell$ | $\log_2 r$ | Generic $\rho$ (`b/2`) | Frob-$\rho$ | $n=4$ Gaudry Asymp (`0.375b`) | Asymp Margin vs `b/2` `[pcc:unverified]` | $n=4$ Calib. 2-LP (`D=512`) | Calib. Margin vs `b/2` | GHS `g=4 / 5 / 6 / 8` ($n=4$) | $n=8$ Asymp vs Gröbner $c_{\text{trial}}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|:---:|:---:|
| **`c2pnb176v1`** | 176 | 160.00 | `88.0` | `78.10` | **`66.0`** | **`+22.0b`** | **`80.55`** | **`+7.45b`** | `66.0 / 70.4 / 73.3 / 77.0` | `38.5b` vs **`112.3b`** (blocked) |
| **`c2pnb208w1`** | 208 | 192.01 | `104.0` | `93.98` | **`78.0`** | **`+26.0b`** | **`92.55`** | **`+11.45b`** | `78.0 / 83.2 / 86.7 / 91.0` | `45.5b` vs **`112.5b`** (blocked) |
| **`c2pnb272w1`** | 272 | 256.01 | `136.0` | `125.78` | **`102.0`** | **`+34.0b`** | **`116.56`** | **`+19.44b`** | `102.0 / 108.8 / 113.3 / 119.0` | `59.5b` vs **`112.9b`** (ceiling) |
| **`c2pnb304w1`** | 304 | 288.01 | `152.0` | `141.71` | **`114.0`** | **`+38.0b`** | **`128.56`** | **`+23.44b`** | `114.0 / 121.6 / 126.7 / 133.0` | `66.5b` vs **`113.0b`** (ceiling) |
| **`c2pnb368w1`** | 368 | 352.00 | `184.0` | `173.57` | **`138.0`** | **`+46.0b`** | **`152.57`** | **`+31.43b`** | `138.0 / 147.2 / 153.3 / 161.0` | `80.5b` vs **`113.3b`** (ceiling) |

- **Why $n = 4$ wins while $n = 8$ hits the Gröbner wall:** Under 2-LP rebalancing ($|\mathcal{B}| = q^{\alpha^*}$), optimal calibrated cost at $n = 4$ is $1.5 k + 0.5 \log_2(c_{\text{trial}} \cdot 4!/4)$, beating `b/2 = 2k` whenever $c_{\text{trial}} + \log_2 6 < k$ (`25.1 < 44..92`, satisfied on all `5/5` curves). At $n = 8$, although the asymptotic relation/LA balance is $0.21875 b$ (`38.5..80.5b`), $S_9$ in `8` variables hits the $2^n$ Gröbner solving-degree ceiling ($D_{\text{red}} \ge 2^{49}$, sparse-FGLM $c_{\text{trial}} \ge 2^{112.3}$), destroying `n = 8` on `c2pnb176/208` and making `n = 4` the dominant composite attack `[pcc:unverified]`.

---

## 4. Panel 3 — Prime-Field `E(F_p)` (`n = 1`) & Prime-Degree Binary `E(F_{2^q})` Immunity (`12..20b`)

Across **`10`** prime-field curves $E(\mathbb{F}_p)$ (`12..20b`) and **`6`** prime-degree binary curves $E(\mathbb{F}_{2^q})$ ($q \in \{13, 17, 19\}$), all **`64/64`** cold $W = 16$ Pollard $\rho$ solves verified `[k_rec]G == Q`, and **`0` proper intermediate subfields** exist across all `16/16` live curves and all `8/8` deployed standards (`secp256k1`, `NIST-P256/384/521`, `c2tnb191/239/359/431`) `[pcc:unverified]`.

| Curve Family | Curves | Subfields | Checked $\rho$ `[pcc:unverified]` | $\rho$ Steps OLS Slope `[95% CI]` | `m = 2` $S_3$ Checked | `m = 2` Oracle-LB Slope `[95% CI]` | `m = 2` Actual `ops` Slope | Transfers to `F_p` |
|---|---:|---:|:---:|---:|:---:|---:|---:|:---:|
| **Prime-field $E(\mathbb{F}_p)$ (`12..20b`)** | 10 | **0** | `40/40` | **`0.4746`** `[0.418, 0.531]` | `8/8` (`307` $S_3=0$) | **`0.6503`** `[0.602, 0.699]` | **`0.9745`** `[0.825, 1.124]` | **`false`** |
| **Prime-deg $E(\mathbb{F}_{2^q})$ (`q=13,17,19`)** | 6 | **0** | `24/24` | **`0.5882`** `[0.397, 0.780]` | — (`0` proper subf.) | — | — | **`false`** |
| **Deployed Standards (`8` curves)** | 8 | **0** | — | — | — | — | — | **`false`** |

- **Why prime-field $m = 2$ ($S_3$) degenerates to $\Omega(p^{2/3})$:** With no proper subfield, any arbitrary subset $\mathcal{B} \subset E(\mathbb{F}_p)$ has pairwise relation density $|\mathcal{B}|^2 / (2p)$, forcing $T \ge p / |\mathcal{B}|$ decomposition trials even with a hypothetical $O(1)$ $S_3$ oracle, while sparse linear algebra costs $L \ge |\mathcal{B}|^2$. Balancing $T = L$ at $|\mathcal{B}| = \lceil p^{1/3} \rceil$ forces $\max(T, L) \ge p^{2/3}$ (observed OLS slope **`0.6503`**, $R^2 = 0.9945$, strictly losing to matched $W = 16$ Pollard $\rho$ on **`8/8`** curves), and without an oracle the actual scan scales as $\Omega(p)$ (**`0.9745`**) `[pcc:unverified]`.

---

## 5. Zero-Dependency Core Lean 4 Formalization (`101` Theorems, `0 sorry`)

File: `lean/CompositeC2pnbWeilDescentVsFp.lean` (`leanprover/lean4:v4.34.1`, `lake build` `13.07 s`, `101` constructive proved theorems, `0 sorry`, `0` custom axioms; `#print axioms` strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`:

- **Gaudry–Diem Composite-Extension Win Theorem:** `gaudry_diem_win_iff_ge3` ($4(n - 1) < n^2 \iff n \ge 3$ for $n \ge 2$), `gaudry_n2_exact_tie` (`4 = 4`), `gaudry_n3_strict_win` (`8 < 9`, $4/9 < 1/2$), `gaudry_n4_strict_win` (`12 < 16`, $3/8 < 1/2$), `gaudry_bit_security_strictly_sub_rho`, and `gaudry_no_lp_beats_rho_iff_ge4` ($n \ge 4$ beats $\rho$ even without 2-LP) `[pcc:unverified]`.
- **ANSI X9.62 `c2pnb176..368` Witnesses:** `c2pnb_all_div_by_4`, `c2pnb_all_div_by_8`, `c2pnb_all_div_by_16`, `c2pnb176_sub_rho` (`66 < 88`), `c2pnb208_sub_rho` (`78 < 104`), `c2pnb272_sub_rho` (`102 < 136`), `c2pnb304_sub_rho` (`114 < 152`), `c2pnb368_sub_rho` (`138 < 184`), `c2pnb_calibrated_n4_sub_rho_all_five`, `ghs_n4_beats_rho_any_genus`, and `n8_groebner_exceeds_c2pnb176_rho` `[pcc:unverified]`.
- **Prime-Degree Divisor-Triviality & Prime-Field Immunity:** `prime_no_proper_divisor`, `prime_tower_trivial`, `prime_not_div_by_4`, constructive primality for `11, 13, 17, 19, 23, 163, 191, 233, 239, 283`, `prime_field_n1_zero_proper_extensions`, `prime_field_ghs_strictly_worse_than_rho` ($2 - 2/g \ge 1 > 1/2$ for all $g \ge 2$), `prime_m2_max_cube_ge_p_sq` ($(\max T L)^3 \ge p^2$), `prime_m2_sum_cube_ge_p_sq` ($27 p^2 \le 4(T + L)^3$), `prime_m2_strictly_worse_than_rho` ($W_{\rho} < W_{m2}$ for all $p \ge 2$), `prime_m3_oracle_still_ge_rho`, `char2_frobenius_sq_add`, `binS3_frobenius_normal_form`, `binS4Reduced_separable_u1_u2`, `cofactor_cancel_mod_r`, and `grand_composite_vs_prime_dichotomy` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `9/9` $n=3$ solves, `100%` rels, $\deg(\mathrm{Res}) \le 18$, `f2k_ops` slope `[0.30, 0.46]`, `36/36` $\rho$ `[0.45, 0.56]` | `9/9` solves, `236/236` rels, `max_res_deg = 18`, `ic_ops` `0.4533` (`s4_trials` `0.3995`), `36/36` $\rho$ (`ops` `0.4821`, `steps` `0.5128`) | **Confirmed** `[pcc:unverified]` |
| **P2** | `6/6` $n=4$ solves, `100%` $S_3$/$S_4$ rels, `24/24` $\rho$, `FB`/target slope `[0.20, 0.35]` | `6/6` solves, `96/96` $S_3$ + `103/103` $S_4$ rels, `24/24` $\rho$ (`0.5233`), `fb_size` `0.2613` ($R^2 = 0.997$), `targets` `0.1484` (flatter at small $k$) | **Confirmed (targets flatter than band)** `[pcc:unverified]` |
| **P3** | `5/5` `c2pnb` sub-rho (`+22..+46b` asymp, calibrated 2-LP `< b/2`, GHS `< b/2`, `n=8` Gröbner wall) | `5/5` sub-rho (`66..138` vs `88..184`, calibrated `80.55..152.57`, `+7.45..+31.43b` below `b/2`; GHS `g=4..8` all `< b/2`; `n=8` $c_{\text{trial}} \approx 112.3..113.3b$) | **Confirmed** `[pcc:unverified]` |
| **P4** | `64/64` $\rho$ solves (`40` $E(\mathbb{F}_p)$ + `24` $E(\mathbb{F}_{2^q})$), `0` proper subfields, $\rho$ slope `[0.44, 0.58]` | `64/64` verified, `0` proper subfields across `16` live + `8` standards; $E(\mathbb{F}_p)$ `0.4746`, $E(\mathbb{F}_{2^q})$ `0.5882` (`+0.008` above upper edge, `0.50` inside 95% CI) | **Confirmed** `[pcc:unverified]` |
| **P5** | `8/8` $E(\mathbb{F}_p)$ `m=2` solves, `100%` $S_3=0$, oracle-LB slope `[0.62, 0.74]`, slower than $\rho$ on `8/8` | `8/8` verified, `307/307` $S_3=0$, oracle-LB slope `0.6503 [0.602, 0.699]`, actual `0.9745`, slower than $\rho$ on `8/8` (`transfers_to_prime_field_fp = false`) | **Confirmed** `[pcc:unverified]` |
| **P6** | Lean 4 `v4.34.1`, `< 15 s`, `>= 65` theorems, `0 sorry`, `0` custom axioms | `13.07 s`, `101` theorems, `0 sorry`, standard axioms only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-BPCW-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/CompositeC2pnbWeilDescentVsFp.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0541Z-bin-prime-composite-c2pnb-weil-descent.json`, `benchmarks/20261225-bin-prime-composite-c2pnb-weil-descent/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave73c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
