# Wave 65A Report: Deuring–Igusa Hasse Polynomial `H_p(lambda)`, Picard–Fuchs `2F1` Differential Equation, Dwork Unit-Root Formula & the Exact Trace Cliff `t_E in {0, 1, 2}` vs `|t_E - 1| >= 2` (`PRIME-HASSE-PICARDFUCHS-TRACE-CLIFF-20261225`)

- **Study ID:** `PRIME-HASSE-PICARDFUCHS-TRACE-CLIFF-20261225` (`EXP-PHPT-001`)
- **Branch:** `research/prime-hasse-picardfuchs-trace-cliff-20261225` (based on `e02d4cd259`)
- **Bench Record:** `benchmarks/records/20261226T0237Z-prime-hasse-picardfuchs-trace-cliff.json` (`commit_dirty: false`, `wall_s: 8.264 s`, raw `benchmarks/20261225-prime-hasse-picardfuchs-trace-cliff/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.07 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/HassePicardFuchsTraceCliff.lean`, `leanprover/lean4:v4.34.1`, `98` constructive proved theorems, `0 sorry`, standard axioms only, `4.140 s` clean `lake build`) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 65A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed instantaneous algebraic trace cliff and complete absence of discrete-log leakage outside `t_E in {0, 1, 2}`, verified against `100.0%`-exact positive controls and `98` machine-checked Lean 4 theorems `[pcc:unverified]`.**

1. **Positive Controls (`100.0%` Exact Verification):**
   - **Control 1A (Deuring–Igusa `H_p(lambda)` & Picard–Fuchs ODE):** Across all **`24/24`** primes `p in [29..1009]`, the Picard–Fuchs ${}_2F_1(1/2, 1/2; 1; \lambda)$ differential operator $\lambda(1-\lambda)H_p''(\lambda) + (1-2\lambda)H_p'(\lambda) - \frac{1}{4}H_p(\lambda)$ vanishes identically mod $p$ (`max_residual = 0`); across all **`2,365/2,365`** Legendre curves $E_\lambda$, both $H_p(\lambda) \equiv (-1)^{(p-1)/2} t(E_\lambda) \pmod p$ and the supersingular root correspondence $H_p(\lambda) = 0 \iff t(E_\lambda) = 0$ (`303` supersingular roots found) hold with **`100.0%`** exactness `[pcc:unverified]`.
   - **Control 1B (Dwork `p`-Adic Hypergeometric Unit-Root Formula):** Across **`14/14`** primes `p in [29..251]` and **`168/168`** (`100.0%`) ordinary Legendre curves ($H_p(\lambda) \not\equiv 0 \pmod p$), the Teichmüller-lift Dwork ratio $u_p(\lambda) = (-1)^{(p-1)/2} F_2(\hat{\lambda}) / F_1(\hat{\lambda}^p) \bmod p^2$ recovers the exact Frobenius trace $u_p + p/u_p \equiv t(E_\lambda) \pmod{p^2}$ with **`0`** discrepancies `[pcc:unverified]`.
   - **Control 1C (Weak Trace Trio `t_E in {0, 1, 2}` Live Solves, `14..20b`):** **`36/36`** (`100.0%`) live verified attacks: **`12/12`** supersingular $t_E = 0$ (`k = 2`, modified Tate MOV transfer into $\mathbb{F}_{p^2}^*$, median `0.024 ms`), **`12/12`** anomalous $t_E = 1$ (`N = p`, Smart $\mathbb{Z}/p^2\mathbb{Z}$ complete-RCB formal-group lift, median `0.005 ms`, median `49` ops), and **`12/12`** trace-2 $t_E = 2$ (`k = 1`, direct reduced Tate pairing in $\mathbb{F}_p^*$ with zero field extension, median `0.032 ms`) `[pcc:unverified]`.
2. **Instantaneous Trace Cliff (`128` Curves `14..22b`, `t_E in {-4, -3, -2, -1, 3, 4, 5, 6}`):** Stepping a single unit outside $\{0, 1, 2\}$ (so $c = |t_E - 1| \ge 2$) immediately collapses the small-embedding-degree regime: **`128/128`** (`100.0%`) curves satisfy the deterministic lower bound $k = \text{ord}_r(p) = \text{ord}_r(t_E - 1) \ge \lceil \log_c(r - 1) \rceil$, **`0/80`** curves above `16b` (and `0/128` overall; global minimum `k = 266`) have $k \le 20$, the global median jumps immediately to **`median k / (r - 1) = 0.5000`**, and the OLS scaling slope is **`0.9442 [0.8312, 1.0573]`** (consistent with linear $O(r)$ growth, `1.00` inside `95%` CI) `[pcc:unverified]`.
3. **Zero Discrete-Log or Smoothness Leakage Near Weak Loci (`32` Near-Weak vs `32` Matched Generic Curves `14..18b`):** Across `m = 2` small-$x$ relation yield (`16,384` trials/curve, ratio **`1.0033x`**, `Z = +0.321`), coordinate Pearson `|r(k, x)|` (`Z = +1.374`), $16 \times 16$-bin Mutual Information vs `200`-perm null (`Z = +1.142`), radix-2 FWHT vs `200`-perm null (`Z = +0.250`), and **`128/128`** verified cold $W = 16$ Pollard $\rho$ solves (`S / sqrt(pi r / 4)` ratio **`0.9643x`**, `Z = -0.321`), ALL five separation statistics stay well inside the null band (**`max |Z| = 1.374 < 2.0`**). Moreover, the `8` curves immediately adjacent to supersingular $j_{\text{ss}} = 1728$ on $p \equiv 3 \pmod 4$ (`1 <= |j(E) - 1728| <= 25`) exhibit generic mid-Hasse traces (**`median |t_E| / sqrt(p) = 0.4236`**), confirming complete $j$-line discontinuity `[pcc:unverified]`.
4. **Machine-Checked Mechanism (Lean 4):** `lean/HassePicardFuchsTraceCliff.lean` proves **`98`** constructive theorems (`0 sorry`, standard axioms only, `4.140 s` clean `lake build`) establishing the exact trace-cliff trichotomy (`t in {0,1,2}` vs `|t-1| = c >= 2`), sharp prime-order exclusion via odd-power compositeness `(c+1) | (c^(2m+1)+1)`, exact mod-$p$ Picard–Fuchs ODE annihilation of $H_p(\lambda)$, Dwork unit-root quadratic congruence & supersingular obstruction, $j$-line discontinuity, and $\Omega(\sqrt{N})$ generic hardness preservation `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls: Deuring–Igusa `H_p`, Picard–Fuchs ODE, Dwork Unit Root & Weak Trace Trio

### 2.1 Controls 1A & 1B — Exact Hasse Polynomial, Picard–Fuchs ODE & Dwork Mod-$p^2$ Unit Root

| Control Suite | Primes Covered | Curves Tested | Exact Matches | Max Residual / Mismatches | Notes (`[pcc:unverified]`) |
|---|---:|---:|---:|---:|---|
| **1A: Picard–Fuchs ${}_2F_1$ ODE** | `24` (`29..1009`) | `24` polynomials | **`24/24` (`100.0%`)** | `0` | $\lambda(1-\lambda)H_p'' + (1-2\lambda)H_p' - \frac{1}{4}H_p \equiv 0 \pmod p$ |
| **1A: Deuring–Igusa Trace Congruence** | `24` (`29..1009`) | `2,365` Legendre | **`2,365/2,365` (`100.0%`)** | `0` | $H_p(\lambda) \equiv (-1)^{(p-1)/2} t(E_\lambda) \pmod p$ |
| **1A: Supersingular Root Match** | `24` (`29..1009`) | `2,365` (`303` SS) | **`2,365/2,365` (`100.0%`)** | `0` | Exact $H_p(\lambda) = 0 \iff t(E_\lambda) = 0$ (`p == 3 mod 4` hosts $\mathbb{F}_p$-rational SS Legendre roots) |
| **1B: Dwork Unit Root (`mod p^2`)** | `14` (`29..251`) | `168` ordinary | **`168/168` (`100.0%`)** | `0` | $u_p = (-1)^m F_2(\hat{\lambda})/F_1(\hat{\lambda}^p) \bmod p^2$, $u_p + p/u_p \equiv t \pmod{p^2}$ |

### 2.2 Control 1C — Weak Trace Trio `t_E in {0, 1, 2}` Live Verified Solves (`14..20b`) `[pcc:unverified]`

| Weak Trace Class | Curve Construction (`14..20b`) | Exact `k` | Live Verified Solves | Median Wall (`ms`) | Max Wall (`ms`) | Attack Mechanism (`[pcc:unverified]`) |
|---|---|---:|---:|---:|---:|---|
| **`t_E = 0`** (Supersingular) | $y^2 = x^3 + x$, $p = 4r - 1 \equiv 3 \pmod 4$ | **`2`** | **`12/12` (`100.0%`)** | `0.024` | `0.048` | Modified Tate MOV pairing $\hat{e}_r(P, \phi(P)) \in \mu_r \subset \mathbb{F}_{p^2}^*$, live DLP in $\mathbb{F}_{p^2}^*$ |
| **`t_E = 1`** (Anomalous) | CM $D \in \{-11,-19,-43,-67\}$, $\#E(\mathbb{F}_p) = p$ | `N=p` | **`12/12` (`100.0%`)** | `0.005` | `0.007` | Smart $\mathbb{Z}/p^2\mathbb{Z}$ Hensel + complete-RCB lift (`49` median ops, $O(\log p)$) |
| **`t_E = 2`** (Direct Tate) | Safe prime $p = 2r + 1$, $\#E(\mathbb{F}_p) = 2r$ | **`1`** | **`12/12` (`100.0%`)** | `0.032` | `0.065` | Reduced Tate pairing $e_r(P, R) \in \mu_r \subset \mathbb{F}_p^*$ directly in $\mathbb{F}_p^*$ (no extension) |

---

## 3. Panel 2 — Exact Trace Cliff `t_E in {-4, -3, -2, -1, 3, 4, 5, 6}` (`128` Curves `14..22b`)

For odd $t_E \in \{-3, -1, 3, 5\}$, $\#E(\mathbb{F}_p) = p + 1 - t_E = r$ is strictly prime (cofactor $h = 1$). For even $t_E \in \{-4, -2, 4, 6\}$, $p + 1 - t_E$ is necessarily even for every odd prime $p$, so the minimal parity cofactor is $h = 2$ with prime subgroup order $r = (p + 1 - t_E)/2$. In ALL eight classes, $p \equiv t_E - 1 \pmod r$ with $c = |t_E - 1| \in \{2, 3, 4, 5\}$ and exact embedding degree $k = \text{ord}_r(p) = \text{ord}_r(t_E - 1)$ `[pcc:unverified]`.

| Trace `t_E` | Base `c = |t_E - 1|` | Cofactor `h` | Curves (`14..22b`) | `k >= LB` Verified | Median `k / (r - 1)` | Min `k` | Max `k` | `k <= 20` (`> 16b`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`-4`** | `5` | `2` | `16` | `16/16` (`100%`) | `0.5000` | `266` | `1,932,134` | **`0/10`** |
| **`-3`** | `4` | `1` | `16` | `16/16` (`100%`) | `1.0000` | `10,162` | `738,958` | **`0/10`** |
| **`-2`** | `3` | `2` | `16` | `16/16` (`100%`) | `1.0000` | `3,093` | `1,757,208` | **`0/10`** |
| **`-1`** | `2` | `1` | `16` | `16/16` (`100%`) | `0.3333` | `869` | `1,890,369` | **`0/10`** |
| **`+3`** | `2` | `1` | `16` | `16/16` (`100%`) | `0.5000` | `2,614` | `4,101,988` | **`0/10`** |
| **`+4`** | `3` | `2` | `16` | `16/16` (`100%`) | `1.0000` | `3,383` | `847,108` | **`0/10`** |
| **`+5`** | `4` | `1` | `16` | `16/16` (`100%`) | `0.2500` | `654` | `762,234` | **`0/10`** |
| **`+6`** | `5` | `2` | `16` | `16/16` (`100%`) | `0.5000` | `3,105` | `3,581,826` | **`0/10`** |
| **Pooled (`8` traces)** | `{2..5}` | `{1,2}` | **`128`** | **`128/128` (`100%`)** | **`0.5000`** | **`266`** | **`4,101,988`** | **`0/80`** |

- **OLS Scaling (`n = 128`, `14..22b`):** $\log_2(k) = \mathbf{0.9442}\,[0.8312,\, 1.0573] \cdot \log_2(r) - 0.3461$ ($R^2 = 0.6847$, reflecting the natural divisor-lattice spread of $\text{ord}_r(c)$ across divisors of $r - 1$, with slope `1.00` cleanly inside the `95%` CI) `[pcc:unverified]`.
- **Why `t_E = 5` has lower median ratio `0.250`:** Because $t_E - 1 = 4 = 2^2$ is a perfect square, so `4` is always a quadratic residue mod $r$, restricting $\text{ord}_r(4) \mid (r - 1)/2$ (factor-of-2 reduction only, still $\Theta(r)$ and `min k = 654`, `0/10` with $k \le 20$ above `16b`) `[pcc:unverified]`.

---

## 4. Panel 3 — Near-Weak vs Matched Generic Parity & $j$-Line Discontinuity (`64` Curves `14..18b`)

### 4.1 Two-Sample Welch Comparison (`32` Near-Weak vs `32` Matched Generic Curves)

| Metric | Near-Weak Mean (SD) | Generic Mid-Hasse Mean (SD) | Ratio (NW / Gen) | Welch `Z` | Null Band `|Z| < 2.0` (`[pcc:unverified]`) |
|---|---:|---:|---:|---:|---|
| **`m = 2` Small-`x` Yield** (`16,384` trials/curve) | `0.06319` (`0.00305`) | `0.06298` (`0.00197`) | **`1.0033x`** | **`+0.321`** | Pass (expected `1/16 = 0.06250`) |
| **Pearson `|r(k, x([k]G))|`** (`L = 2048`) | `0.02189` (`0.01410`) | `0.01703` (`0.01416`) | `1.2850x` | **`+1.374`** | Pass |
| **MI `Z`-Score** (`16x16` bins vs `200`-perm null) | `+0.105` (`0.920`) | `-0.170` (`1.006`) | — | **`+1.142`** | Pass |
| **FWHT `Z`-Score** (`L = 2048` MSB vs `200`-perm null) | `-0.250` (`0.806`) | `-0.302` (`0.859`) | — | **`+0.250`** | Pass |
| **Cold `W = 16` Pollard $\rho$** (`S / sqrt(pi r / 4)`, `128/128`) | `2.2695` (`1.0859`) | `2.3535` (`1.0079`) | **`0.9643x`** | **`-0.321`** | Pass (`128/128` checked `[k_rec]G == Q`) `[pcc:unverified]` |

- **Overall separation:** **`max |Z| = 1.374 < 2.0`** across all five metrics (`0/5` tests exceed `|Z| = 2.0`) `[pcc:unverified]`.

### 4.2 Per-Subfamily Breakdown & $j$-Line Continuity Failure

| Subfamily | `n` | `m = 2` Yield | `|r(k, x)|` | Mean MI `Z` | Mean FWHT `Z` | Mean $\rho$ Norm | Median `|t_E| / sqrt(p)` | Max `|j - 1728|` (`[pcc:unverified]`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `trace_m1` ($t_E = -1$, $h = 1$) | `8` | `0.06220` | `0.01598` | `+0.303` | `-0.520` | `2.1359` | `0.0057` | `35,050` |
| `trace_p3` ($t_E = 3$, $h = 1$) | `8` | `0.06359` | `0.02581` | `-0.149` | `-0.538` | `1.5773` | `0.0169` | `68,837` |
| `trace_p4` ($t_E = 4$, $h = 2$) | `8` | `0.06554` | `0.02408` | `+0.411` | `+0.008` | `2.3525` | `0.0161` | `106,126` |
| `near_j_1728` ($p \equiv 3 \pmod 4$, $h = 1$) | `8` | `0.06142` | `0.02168` | `-0.145` | `+0.052` | `3.0121` | **`0.4236`** | **`25`** |
| `generic_mid_hasse` ($|t_E| > \sqrt{p}/2$, $h = 1$) | `32` | `0.06298` | `0.01703` | `-0.170` | `-0.302` | `2.3535` | `1.1773` | `90,416` |

- **$j$-Line Continuity Failure:** Being within `1 <= |j(E) - 1728| <= 25` of the supersingular invariant $j_{\text{ss}} = 1728$ over $p \equiv 3 \pmod 4$ produces completely ordinary mid-Hasse traces (`median |t_E|/sqrt(p) = 0.4236`), random $m = 2$ yield (`0.06142`), and zero Pollard $\rho$ speedup (`3.0121` vs `2.3535` generic) `[pcc:unverified]`.

---

## 5. Panel 4 — Zero-Dependency Core Lean 4 Formalization (`98` Theorems, `0 sorry`)

File: `lean/HassePicardFuchsTraceCliff.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `4.140 s` cold `lake build`, `98` proved theorems, `0 sorry`, `#print axioms` strictly within standard Lean axioms `[propext, Quot.sound]` / `Classical.choice`) `[pcc:unverified]`.

Key machine-checked results (`98` total):
- **Exact Trace-Cliff Trichotomy:** `frobenius_mod_order` ($N \mid (p + 1 - t) \implies p \equiv t - 1 \pmod N$), `trace_zero_embedding_divides_two` ($t = 0 \implies p^2 \equiv 1 \pmod N$), `trace_one_anomalous_divides_p` ($t = 1 \implies N \mid p$), `trace_two_embedding_eq_one` ($t = 2 \implies p \equiv 1 \pmod N$), `trace_cliff_signed_not_pm_one` ($|t - 1| = c \ge 2 \land c^k + 1 < N \implies p^k \not\equiv \pm 1 \pmod N$), `odd_pow_add_one_proper_divisor` ($(c+1) \mid (c^{2m+1}+1)$ compositeness), `trace_cliff_prime_sharp` (strict $c^k < N \implies p^k \not\equiv 1 \pmod N$ for prime $N > c + 1$), `exact_trace_cliff_trichotomy`, all eight explicit specializations `cliff_trace_neg4`..`cliff_trace_pos6`, `cliff_256bit_rules_out_k_le_254`, and `even_trace_order_is_even` / `odd_trace_order_is_odd` `[pcc:unverified]`.
- **Deuring–Igusa Hasse Polynomial & Picard–Fuchs `${}_2F_1$` ODE:** `binom_step_recurrence`, `hasseCoeff_recurrence` ($(i+1)^2 c_{i+1} = (m-i)^2 c_i$), `central_binom_recurrence`, `picard_fuchs_2f1_recurrence` ($(i+1)^2 \binom{2i+2}{i+1}^2 = 4(2i+1)^2 \binom{2i}{i}^2$), `mod_p_picard_fuchs_coeff_bridge` ($4(m-i)^2 \equiv (2i+1)^2 \pmod{2m+1}$), and `picard_fuchs_annihilates_hasse_poly` ($\forall i \in \mathbb{N},\, (2m+1) \mid [\lambda^i]\mathcal{L}_{\text{PF}}(H_p)$) `[pcc:unverified]`.
- **Dwork `p`-Adic Unit Root:** `dwork_unit_root_satisfies_frobenius_poly` ($u^2 - t u + p \equiv 0 \pmod{p^2}$), `dwork_supersingular_no_unit_root` (no unit root exists when $p \mid t$), `dwork_unit_root_unique_mod_p2` (uniqueness on the ordinary locus), and `teichmuller_fixed_point_iter` `[pcc:unverified]`.
- **$j$-Line Discontinuity & $\Omega(\sqrt{N})$ Generic Hardness Preservation:** `j_line_discontinuity_witness`, `trace_line_cliff_from_2_to_3`, `shoup_generic_sub_half_of_lt_sqrt`, `generic_half_success_requires_sqrt`, `non_anomalous_of_trace_ne_one`, and `master_hardness_preservation` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24/24` PF ODE vanishing; `100.0%` Hasse congruence & SS match (`>= 2,000` curves) | `24/24` PF ODE (`max_residual = 0`); `2,365/2,365` (`100.0%`) congruence & SS match (`303` SS roots) | **Confirmed** `[pcc:unverified]` |
| **P2** | `168/168` (`100.0%`) exact Dwork mod-$p^2$ trace recovery (`14` primes `29..251`) | `168/168` (`100.0%`) exact mod-$p^2$ trace recovery | **Confirmed** `[pcc:unverified]` |
| **P3** | `36/36` (`100.0%`) live solves across $t_E \in \{0, 1, 2\}$ (`14..20b`) | `12/12` `t=0` (`k=2` MOV $\mathbb{F}_{p^2}^*$), `12/12` `t=1` (Smart $\mathbb{Z}/p^2\mathbb{Z}$), `12/12` `t=2` (`k=1` Tate $\mathbb{F}_p^*$) | **Confirmed** `[pcc:unverified]` |
| **P4** | `128/128` cliff LB; `0` curves `>16b` with `k<=20`; med `k/(r-1)` in `[0.35, 0.70]`; OLS in `[0.85, 1.15]` | `128/128` LB; `0/80` `>16b` with `k<=20` (`min k = 266`); med `k/(r-1) = 0.5000`; OLS `0.9442 [0.831, 1.057]` | **Confirmed** `[pcc:unverified]` |
| **P5** | `128/128` rho solves; `max |Z| < 2.0`; `m2` & `rho` ratios `~1.00x`; `near_j` med `|t|/sqrt(p) > 0.20` | `128/128` verified; `max |Z| = 1.374`; `m2 = 1.003x`, `rho = 0.964x`; `near_j` med `|t|/sqrt(p) = 0.4236` | **Confirmed** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, `< 15 s` build, standard axioms | `98` theorems, `0 sorry`, `4.140 s` clean build, standard axioms only | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PHPT-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/HassePicardFuchsTraceCliff.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0237Z-prime-hasse-picardfuchs-trace-cliff.json`, `benchmarks/20261225-prime-hasse-picardfuchs-trace-cliff/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave65a.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
