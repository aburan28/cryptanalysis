# Wave 93B Report: Wiener Continued-Fraction Convergents, Thue–Dirichlet Rational-Ratio Search, and the `Omega(sqrt(N))` Farey-Volume Wall on Cold Prime-Field `E(F_p)`

- **Study ID:** `PRIME-WIENER-CONTINUED-FRACTION-THUE-DIRICHLET-RATIO-EC-20261225`
- **Expspec ID:** `EXP-PCON-001`
- **Branch:** `research/prime-wiener-cf-thue-dirichlet-ratio-20261225`
- **Benchmark Record:** `benchmarks/records/20261226T1236Z-prime-wiener-cf-thue-dirichlet-ratio.json` (`commit_dirty: false`, `wall_s = 0.136 s`, `results.json` SHA-256 `a33877fe2fb81a367953a57f250c3b6247e8e0e8e959dd5c962c3bdcf12419c4`) `[pcc:unverified]`
- **Visual Summary:** [REPORT.svg](REPORT.svg) and [REPORT.pdf](REPORT.pdf)
- **Lean 4 Formalization:** `lean/WienerCfThueDirichletRatioEcWall.lean` (`227` public constructive theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms `[propext, Quot.sound]` only, `lake build` `3.145 s`) `[pcc:unverified]`

## Executive Summary

We tested whether Legendre's continued-fraction (`CF`) convergent theorem (which breaks small-private-exponent RSA in $O(\log M)$ via Wiener's attack) or Thue–Dirichlet rational-ratio search (`[b]Q == +/- [a]G`, guaranteed to exist for every scalar $k \in (\mathbb{Z}/N\mathbb{Z})^*$ with $|a|, b \le \lfloor \sqrt{N} \rfloor$) can beat $\Theta(\sqrt{N})$ on cold prime-order $E(\mathbb{F}_p)$ `[pcc:unverified]`. Across two live positive controls, a `28,000`-key cold prime-field audit, a five-arm live benchmark, and a `227`-theorem zero-dependency core Lean 4 formalization, every pre-registered prediction (`P1`–`P6`) was confirmed `[pcc:unverified]`:

1. **Positive Control A (Wiener `O(log M)` CF RSA Attack & Cliff):** On `24/24` (`100.0%`) balanced RSA moduli `24b..60b` ($q < p < 2q$) with $d < \frac{1}{3} M^{1/4}$, exact integer Euclidean CF expansion of $e / M$ recovered `(d, p, q)` in a mean of `6.92` CF steps (OLS slope `0.0302`, 95% CI `[0.0171, 0.0433]`, vs odd trial factoring slope `0.4991`), beating trial factoring by **`47,861,112x`** mean (`51,657,117x` max) at `60b`. On the exact same `24` moduli with $d > M^{0.35}$, raw CF convergents recovered **`0/24` (`0.0%`)** `[pcc:unverified]`.
2. **Positive Control B (Small-Rational-Key `E(F_p)` `O(N^{1/4})` Collapse):** On `24` prime-order curves `12b..22b` (`96` faulty keys with $1 \le |a|, b \le \lfloor N^{1/4} \rfloor$), coordinate-only rational-ratio BSGS (`[b]Q == +/- [a]G`) verified **`96/96` (`100.0%`)** exact recoveries at OLS slope **`0.2593`** (95% CI `[0.2429, 0.2758]`), beating matched live `W = 16` negation Pollard rho (`96/96` verified, OLS slope `0.5786`) by **`164.93x`** mean (`414.06x` max) at `22b` `[pcc:unverified]`.
3. **Cold Prime-Field `E(F_p)` CF Audit & Thue–Dirichlet Farey Wall:** Across `28` cold prime-order curves `12b..18b` (`28,000` cold keys):
   - CF convergents ($d_i \le \lfloor \sqrt{N} \rfloor$) of $x(Q)/p$, $y(Q)/p$, and $x(Q)/x(G)$ recovered **`0/28`** primary cold targets, yielded `49` random coincidences across `443,641` tested convergents vs `74.17` expected under uniform $1/N$ null, and leaked zero bits from CF partial-quotient statistics (`AUC` in `[0.4967, 0.5024]`, `MI_bc` in `[0.000000, 0.000322]` bits) `[pcc:unverified]`.
   - Exact 2D Gauss reduction verified **`28,000/28,000` (`100.0%`)** obey $a^* \equiv k b^* \pmod N$, $|a^*| b^* \le N$, and $\max(|a^*|, b^*) \le \lfloor \sqrt{N} \rfloor$, with normalized radius $\max(|a^*|, b^*)/\sqrt{N}$ tightly concentrated at mean **`0.6079`**, median **`0.6387`** (analytic $\pi/\sqrt{24} = 0.6413$), and `B_50` OLS slope **`0.4961`** (95% CI `[0.4909, 0.5014]`, `R^2 = 0.9993`) `[pcc:unverified]`.
   - The fraction of cold keys inside the $N^{1/4}$ Farey box collapsed exactly as $\frac{12}{\pi^2} N^{-1/2} = O(N^{-1/2})$: from `2.075%` at `12b` (theory `2.212%`) down to **`0.275%`** at `18b` (`11/4,000`, theory **`0.276%`**) `[pcc:unverified]`.
4. **Live 5-Arm Benchmark:** Cold `W = 16` negation Pollard rho verified **`112/112` (`100.0%`)** solves (`28` curves $\times$ `4` seeds, OLS slope **`0.4916`**, 95% CI `[0.3872, 0.5960]`, $O(1)$ RAM), while `cold_ec_cf_x_over_p_probe` solved **`0/28`** and `cold_ec_rational_bsgs_n14_probe` solved **`0/28`** cold curves `[pcc:unverified]`.
5. **Machine-Checked Formalization:** `lean/WienerCfThueDirichletRatioEcWall.lean` certifies all algebraic and counting walls in `227` constructive core Lean 4 theorems (`0 sorry`, `[propext, Quot.sound]` only), including the concrete `secp256k1` bound $2 \cdot (2^{64})^2 = 2^{129} = 2^{-127} \cdot 2^{256}$ and mandatory `50%`-coverage work $2B \ge 2^{128}$ `[pcc:unverified]`.

## Panel 1: Live Wiener `O(log M)` Continued-Fraction RSA Control & Cliff

Every balanced RSA modulus $M = p q$ ($q < p < 2q$) was tested on both a Wiener-vulnerable exponent $d < \frac{1}{3} M^{1/4}$ and a cliff exponent $d_{\text{cliff}} \in [M^{0.37}, M^{0.45}]$, with live odd trial factoring verified exact on all `10/10` moduli `24b..40b` (`wall_ms = 1.771 ms`) `[pcc:unverified]`:

| Metric | Value `[pcc:unverified]` | Pre-Registered Gate (`P1`) | Status |
|---|---:|---|---|
| Small-$d$ (`d < M^{1/4}/3`) recoveries | `24/24` (`100.0%`) | `24/24` | PASS |
| Cliff control (`d > M^{0.35}`) recoveries | `0/24` (`0.0%`) | `0/24` | PASS |
| Live odd trial-div exact parity (`24b..40b`) | `10/10` (`100.0%`) | `10/10` | PASS |
| Mean Wiener CF steps (`24b..60b`) | `6.9167` | $O(\log M)$ | PASS |
| Wiener CF steps OLS slope (95% CI) | `0.0302` (`[0.0171, 0.0433]`) | `< 0.10 << 0.50` | PASS |
| Odd trial-div steps OLS slope (95% CI) | `0.4991` (`[0.4973, 0.5010]`) | `~0.50` | PASS |
| `60b` mean / max speedup (`TD / CF`) `[pcc:unverified]` | `47,861,112x` / `51,657,117x` | `> 100,000x` | PASS |

The mechanism is explicit: RSA publishes $e = d^{-1} \bmod \varphi(M)$ in the clear as an integer satisfying $|e/M - c/d| < 1/(2 d^2)$, so Legendre's theorem guarantees $c/d$ appears among the $O(\log M)$ convergents of $e/M$, after which Vieta's quadratic $X^2 - (M + 1 - \varphi)X + M = 0$ factors $M$ algebraically `[pcc:unverified]`.

## Panel 2: Live Coordinate-Only Small-Rational-Key `E(F_p)` Control (`12b..22b`)

On `24` ordinary prime-order curves (`12b..22b`, `4` targets/curve = `96` targets) with faulty keys $k \equiv a b^{-1} \pmod N$ ($1 \le |a|, b \le \lfloor N^{1/4} \rfloor$), coordinate-only rational-ratio BSGS (`[b]Q == +/- [a]G`) achieved exact $O(N^{1/4})$ scaling (`wall_ms = 45.379 ms`) `[pcc:unverified]`:

| Bits | Targets | Mean $B = \lfloor N^{1/4} \rfloor$ | Rat-BSGS Verified | Mean Rat-BSGS Ops | `W=16` Neg Rho Verified | Mean Rho Ops | Mean Speedup (`Rho / BSGS`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12` | `16` | `7.00` | `16/16` | `11.75` | `16/16` | `153.94` | `13.10x` |
| `14` | `16` | `10.75` | `16/16` | `15.12` | `16/16` | `286.56` | `18.95x` |
| `16` | `16` | `14.50` | `16/16` | `21.81` | `16/16` | `583.81` | `26.76x` |
| `18` | `16` | `19.50` | `16/16` | `30.56` | `16/16` | `1,386.25` | `45.36x` |
| `20` | `16` | `28.25` | `16/16` | `44.62` | `16/16` | `2,571.94` | `57.63x` |
| `22` | `16` | `43.75` | `16/16` | `68.38` | `16/16` | `11,276.81` | `164.93x` |

Across all `96` targets, rational-ratio BSGS achieved OLS slope **`0.2593`** (95% CI `[0.2429, 0.2758]`, `R^2 = 0.9107`) versus **`0.5786`** (95% CI `[0.5119, 0.6454]`) for matched `W = 16` negation Pollard rho, peaking at **`414.06x`** on individual `22b` targets `[pcc:unverified]`. This confirms our coordinate-only solver genuinely breaks $\sqrt{N}$ whenever a key lies in the $N^{1/4}$ Farey box `[pcc:unverified]`.

## Panel 3: Cold Prime-Field `E(F_p)` CF Audit & Thue–Dirichlet Farey Wall (`28,000` Keys)

### 3A. Continued-Fraction Coordinate Audit (`x(Q)/p`, `y(Q)/p`, `x(Q)/x(G)`)
- **Primary curve recoveries:** `0/28` (`0.0%`) `[pcc:unverified]`.
- **Full `28,000`-key convergent audit:** `443,641` convergents ($d_i \le \lfloor \sqrt{N} \rfloor$) tested across the three coordinate ratios produced `49` random coincidences vs `74.17` expected under the uniform $1/N$ null (`0.66x` null, zero enrichment) `[pcc:unverified]`.
- **Partial-quotient leakage audit (`x(Q)/p`):** Mean CF length `8.9779`, mean Khinchin geometric mean `5.4220`. Predicting $k \ge N/2$ and parity `k & 1` yielded white-noise ROC-AUC (`len` half `0.4972` / parity `0.4967`; `max_a` half `0.4995` / parity `0.5024`; `khinchin` half `0.5009` / parity `0.5022`) and near-zero bias-corrected mutual information (`MI_bc`: `0.000322`, `0.000000`, `0.000062`, `0.000000` bits — all strictly `<= 0.0005` bits) `[pcc:unverified]`.

### 3B & 3C. Exact Thue–Dirichlet Minimal Rational Distribution & `Omega(sqrt(N))` Cost Law
Exact 2D Gauss reduction + exhaustive local lattice search on $L_k = \mathbb{Z}(N, 0) + \mathbb{Z}(k, 1)$ verified **`28,000/28,000` (`100.0%`)** exact congruence $a^* \equiv k b^* \pmod N$, **`28,000/28,000` (`100.0%`)** Thue product bound $|a^*| b^* \le N$, and **`28,000/28,000` (`100.0%`)** radius bound $\max(|a^*|, b^*) \le \lfloor \sqrt{N} \rfloor$ (`wall_ms = 66.265 ms`) `[pcc:unverified]`:

| Bits | Keys | Mean $\sqrt{N}$ | Mean $r/\sqrt{N}$ | Median $B_{50}/\sqrt{N}$ | P90 $B_{90}/\sqrt{N}$ | $N^{1/4}$-Box Hits | Empirical Rate | Analytic $\frac{12}{\pi^2\sqrt{N}}$ `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `12` | `4,000` | `54.97` | `0.6124` | `0.6451` | `0.8810` | `83` | `2.075%` | `2.212%` |
| `13` | `4,000` | `76.89` | `0.6055` | `0.6400` | `0.8772` | `78` | `1.950%` | `1.581%` |
| `14` | `4,000` | `118.20` | `0.6092` | `0.6406` | `0.8818` | `38` | `0.950%` | `1.029%` |
| `15` | `4,000` | `162.36` | `0.6056` | `0.6372` | `0.8813` | `30` | `0.750%` | `0.749%` |
| `16` | `4,000` | `213.69` | `0.6080` | `0.6367` | `0.8786` | `22` | `0.550%` | `0.569%` |
| `17` | `4,000` | `301.76` | `0.6054` | `0.6313` | `0.8769` | `14` | `0.350%` | `0.403%` |
| `18` | `4,000` | `440.56` | `0.6093` | `0.6415` | `0.8802` | `11` | `0.275%` | `0.276%` |

Globally across `28,000` cold keys: mean normalized radius `0.6079`, median `0.6387` (matching exact analytic $\pi / \sqrt{24} = 0.6413$), 90th percentile `0.8793`. Fitting $B_{50}(N)$ and $B_{90}(N)$ against $N$ yields OLS slopes **`0.4961`** (`95% CI [0.4909, 0.5014]`, `R^2 = 0.9993`) and **`0.4983`** (`95% CI [0.4958, 0.5008]`, `R^2 = 0.9998`), confirming that covering `>= 50%` of cold keys via `[b]Q == +/- [a]G` requires $B \ge \sqrt{N/4} = \Omega(\sqrt{N})$ — identical in asymptotic complexity to standard BSGS `[pcc:unverified]`.

## Panel 4: End-to-End 5-Arm Live Benchmarks

| Arm | Corpus | Verified Solved | Scaling (OLS Slope / 95% CI) | Complexity / Role `[pcc:unverified]` |
|---|---|---:|---|---|
| `wiener_rsa_cf_ologn_control` | `24` RSA `24b..60b` | `24/24` (`100.0%`) | `0.0302` `[0.0171, 0.0433]` | $O(\log M)$ pos. control (`0/24` cliff) |
| `small_rational_ec_bsgs_n14_control` | `24` EC `12b..22b` (`96` keys) | `96/96` (`100.0%`) | `0.2593` `[0.2429, 0.2758]` | $O(N^{1/4})$ pos. control (`164.9x` vs rho at `22b`) |
| `cold_ec_pollard_rho_w16_neg` | `28` cold EC `12b..18b` (`4` seeds) | `112/112` (`100.0%`) | `0.4916` `[0.3872, 0.5960]` | $\Theta(\sqrt{N})$ cold baseline, $O(1)$ RAM |
| `cold_ec_cf_x_over_p_probe` | `28` cold EC `12b..18b` | `0/28` (`0.0%`) | `362` convs tested | Closed: coordinates hide $k$ |
| `cold_ec_rational_bsgs_n14_probe` | `28` cold EC `12b..18b` | `0/28` (`0.0%`) | `710` group ops total | Closed: Farey density $O(N^{-1/2})$ |

## Panel 5: Zero-Dependency Core Lean 4 Formalization (`227` Constructive Theorems)

`lean/WienerCfThueDirichletRatioEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `3.145 s` with zero external dependencies, **`227`** public constructive `theorem` declarations, `0 sorry`, `0 axiom`, `0 native_decide`, and standard axioms `[propext, Quot.sound]` only (including a fully constructive structural binary square root `csqrt` avoiding `Classical.choice`) `[pcc:unverified]`:
- **CF Convergent Algebra & `O(log M)` Bound:** `cfMatDet_eval` ($p_n q_{n-1} - p_{n-1} q_n = (-1)^n$), `cfMatEval_coprime_cur` ($\gcd(p_n, q_n) = 1$), `cfDenPair_ge_fib` ($q_n \ge \mathrm{Fib}(n+1)$), `cf_length_logarithmic_bound` ($q_n < 2^k \implies \mathrm{len} < 2k$).
- **Wiener RSA Algebra:** `wiener_end_to_end_factor_recovery`, `vieta_quadratic_int`, `vieta_discriminant_nat`, and cleared-denominator Legendre closeness `wiener_legendre_closeness` ($2d(cM - ed) < M$).
- **Rational-Ratio EC & Thue–Dirichlet Farey Wall:** `rational_ratio_pos_recovery`, `rational_ratio_neg_recovery`, `rational_bsgs_ops_lt_sqrt`, `thue_pigeonhole_grid_gt_N`, `farey_collision_free_injective`, `farey_half_coverage_omega_sqrt` ($N \le 2 \cdot 2B^2 \implies \sqrt{N} \le 2B$), `farey_n14_box_le_2sqrtN`, and `master_wiener_thue_dirichlet_ec_dichotomy`.
- **Concrete Cryptographic Bounds:** `secp256k1_n14_farey_box` ($2 \cdot (2^{64})^2 = 2^{129}$), `secp256k1_n14_div_ratio` ($2^{256}/2^{129} = 2^{127}$, missing $> 1 - 2^{-127}$ of all keys), `secp256k1_bsgs_work_ge_2_128` (`50%` coverage forces $2B \ge 2^{128}$), plus matching exact bounds for `P-384` ($2^{384}$), `128`-bit, `18b`, and `22b` tiers `[pcc:unverified]`.

## Conclusion

Wiener's $O(\log M)$ continued-fraction break relies on RSA publishing $e = d^{-1} \bmod \varphi(M)$ as an explicit integer rational approximation to $c M / d$, while coordinate-only rational-ratio BSGS (`[b]Q == +/- [a]G`) breaks $E(\mathbb{F}_p)$ in $O(N^{1/4})$ strictly on faulty keys lying inside the tiny $2 N^{1/2}$-element Farey box `[pcc:unverified]`. On cold prime-order $E(\mathbb{F}_p)$, affine coordinates $(x(Q), y(Q))$ leak zero CF structure (`0/28` recoveries, `AUC ~ 0.50`, `MI_bc <= 0.00032` bits), and exact Thue–Dirichlet Farey-box counting locks rational-ratio search to $\Omega(\sqrt{N})$ (`B_50 = 0.6387 sqrt(N)`, OLS slope `0.4961`, `secp256k1` `N^{1/4}` miss fraction $> 1 - 2^{-127}$), closing this avenue `[pcc:unverified]`.
