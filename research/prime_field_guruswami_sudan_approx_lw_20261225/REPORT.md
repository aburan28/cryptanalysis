# Wave 62D Report: Prime-Field `E(F_p)` Guruswami–Sudan Multiplicity-`s` List-Decoding & Approximate Lange–Winterhof (`tau^2 N`) Partial-Agreement Barrier (`PRIME-GURUSWAMI-SUDAN-APPROX-LW-20261225`)

- **Study ID:** `PRIME-GURUSWAMI-SUDAN-APPROX-LW-20261225` (`EXP-PGSA-001`)
- **Branch:** `research/prime-guruswami-sudan-approx-lw-20261225` (based on `b940448038`)
- **Bench Record:** `benchmarks/records/20261226T0153Z-prime-guruswami-sudan-approx-lw.json` (`commit_dirty: false`, `wall_s: 3.325 s`, raw `benchmarks/20261225-prime-guruswami-sudan-approx-lw/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release tests in `0.03 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/GuruswamiSudanApproxLw.lean`, `leanprover/lean4:v4.34.1`, `105` constructive proved theorems, `0 sorry`, `2.80 s` `lake build`, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 62D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative barrier on prime-order `E(F_p)` partial-agreement list-decoding with `100.0%` live polynomial and rational Guruswami–Sudan positive controls and a `105`-theorem constructive Lean 4 proof `[pcc:unverified]`.**

1. **Positive Control 1A (Noisy Reed–Solomon List-Decoding at `66.7%–75.0%` Corruption):** Our exact $\mathbb{F}_p$ multiplicity-$s$ ($s \in \{2, 3\}$) Hasse-derivative Guruswami–Sudan interpolator + Roth–Ruckenstein / Cantor–Zassenhaus factor extractor recovers **`48/48` (`100.0%`)** planted degree-$d$ ($d \in \{2, 3, 4\}$) polynomials over `14..20b` primes with **`0`** Hasse-derivative residuals, including `8/8` at **`75.0%`** corruption (`n=48, d=2, s=3, t=12`, less than half the `25.0` unique-decoding threshold), whereas Berlekamp–Welch unique decoding recovers **`0/48` (`0.0%`)** `[pcc:unverified]`.
2. **Positive Control 1B (Noisy Small-$k$ Lattès Rational List-Decoding at `60.0%` Corruption):** Across **`16`** prime-order curves (`14..20b`) and $k \in \{2, 3\}$, our exact multiplicity-$2$ bidegree-$(\Delta_X, \ell)$ rational Guruswami–Sudan decoder + Roth–Ruckenstein power-series Padé reconstruction recovers exact $L_k(x) = u(x)/v(x)$ and exact $k = \sqrt{\deg u}$ on **`32/32` (`100.0%`)** instances under **`60.0%`** adversarial noise (`0` Hasse residual) `[pcc:unverified]`.
3. **Cold Prime-Order `E(F_p)` List-Decoding Audit (`24` Curves `12..18b`):** Running the identical engine across **`4`** cold channels and `(s, d) in {1, 2, 3} x {2, 4, 8}` (`864` EC + `864` matched random-permutation null solves) extracts **`0`** Johnson-bound factors ($t > \sqrt{d \cdot n}$) and **`0`** linear-in-$Y$ factors across all `24` curves and all `4` channels, with candidate agreement completely indistinguishable from null (`max |pooled Z_tau| = 0.174 << 2.0`). Notably, our $Q(x_0, Y)$ root-count diagnostic detects `Z_Q = +4.279` (`1.597` vs `1.111`) specifically on the `shift_relation` channel `(x([i]P), x(Q + [i]P))`—reproducing the exact `+0.50` theoretical shift from the public degree-$(2, 2)$ irreducible Semaev addition-law factor $S_3(X, Y, x(Q)) \mid Q(X, Y)$, which depends solely on public $x(Q)$ and leaks zero secret information `[pcc:unverified]`.
4. **Approximate Lange–Winterhof `tau^2 N` Audit & Constructive Lean 4 Barrier:** Across **`24`** prime-order curves (`8..12b`) and $d \in \{1, 2, 4, 8, 16, 32\}$, **`4,608/4,608` (`100.0%`)** exact full-curve agreement counts satisfy $|A(f)| \le \sqrt{2 d N} + 1$ (`max_ratio_to_ceiling = 0.378`) and both the exact Cauchy–Schwarz shift-overlap identity and pigeonhole lower bound, while mean extra agreement is **`0.9503`** (std `0.9878`), matching the pseudorandom `Poisson(~0.95)` floor. Matched $W = 16$ Pollard $\rho$ verifies **`64/64` (`100.0%`)** solves across `16` curves (`12..18b`) at OLS `ops30` slope **`0.4742 [0.3271, 0.6214]`** (`768 B` RAM). Our **`105`**-theorem Lean 4 formalization proves that combining Approximate Lange–Winterhof ($\tau^2 \le D d / N$) with the Johnson list-decoding threshold ($\tau^2 n > d$) cancels $d$ identically and forces **$n > N / D = \Omega(N)$**—strictly worse than $O(\sqrt{N})$ Pollard $\rho$ `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls: Polynomial & Rational Guruswami–Sudan List-Decoding

### 2.1 Control 1A — Noisy Reed–Solomon Polynomials (`66.7%–75.0%` Corruption)

| Block | `n` | `d` | `s` | `t` | Corruption | Unique Threshold | Weighted `D` | GS Exact `[pcc:unverified]` | BW Unique `[pcc:unverified]` | Max Hasse Res. | Mean Wall (`ms`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `n24_d2_s3_t8` | `24` | `2` | `3` | `8` | `66.67%` | `13.0` | `23` | `8/8` | `0/8` | `0` | `1.085` |
| `n32_d2_s2_t10` | `32` | `2` | `2` | `10` | `68.75%` | `17.0` | `18` | `8/8` | `0/8` | `0` | `0.419` |
| `n32_d2_s3_t9` | `32` | `2` | `3` | `9` | `71.88%` | `17.0` | `26` | `8/8` | `0/8` | `0` | `2.264` |
| `n48_d2_s3_t12` | `48` | `2` | `3` | `12` | `75.00%` | `25.0` | `32` | `8/8` | `0/8` | `0` | `7.171` |
| `n48_d3_s3_t14` | `48` | `3` | `3` | `14` | `70.83%` | `25.5` | `40` | `8/8` | `0/8` | `0` | `7.350` |
| `n48_d4_s3_t16` | `48` | `4` | `3` | `16` | `66.67%` | `26.0` | `46` | `8/8` | `0/8` | `0` | `7.101` |
| **Total** | — | — | — | — | `66.7–75.0%` | — | — | **`48/48`** | **`0/48`** | **`0`** | `204.9 ms` total |

### 2.2 Control 1B — Noisy Rational Small-$k$ Lattès Maps (`60.0%` Adversarial Corruption)

Across `16` prime-order curves (`14..20b`, $p \in [9649, 938117]$), multiplicity-$2$ rectangular bidegree-$(\Delta_X, \ell)$ Guruswami–Sudan interpolation + Roth–Ruckenstein power-series Padé reconstruction achieves **`100.0%`** exact recovery of both $L_2(x)$ and $L_3(x)$ `[pcc:unverified]`:

| Lattès Scalar `k` | Rational Degrees `(deg u, deg v)` | `(n, t)` | Corruption | Box `(\Delta_X, \ell)` | Exact `L_k(x)` & `k = sqrt(deg u)` `[pcc:unverified]` | Max Hasse Res. | Mean Wall (`ms`) |
|---:|---|---|---:|---|---:|---:|---:|
| `k = 2` | `(4, 3)` | `(80, 32)` | `60.00%` | `(30, 7)` (`s t = 64 > 58`) | **`16/16`** (`100.0%`) | `0` | `4.91` |
| `k = 3` | `(9, 8)` | `(150, 60)` | `60.00%` | `(64, 6)` (`s t = 120 > 118`) | **`16/16`** (`100.0%`) | `0` | `28.94` |

---

## 3. Panel 2 — Cold Prime-Order `E(F_p)` Guruswami–Sudan List-Decoding Audit (`24` Curves `12..18b`)

Each of the `4` channels was audited over `24` prime-order curves (`12..18b`) and `9` parameter settings `(s, d) in {1, 2, 3} x {2, 4, 8}` (`216` EC + `216` matched random-permutation null runs per channel = `1,728` total exact GS interpolations, `0` max Hasse residual) `[pcc:unverified]`:

| Cold Channel | GS Runs (EC / Null) | EC Johnson Hits | Null Johnson Hits | Linear Factors Extracted | EC Mean `tau_max` | Null Mean `tau_max` | `Z_tau` `[pcc:unverified]` | EC Mean `Q(x_0, Y)` Roots | Null Mean `Q(x_0, Y)` Roots | `Z_Q` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `lattes_transfer` `(x([i]P), x([i]Q))` | `216 / 216` | **`0`** | `0` | `0 / 0` | `0.1586` | `0.1593` | `-0.116` | `1.009` | `1.042` | `-0.338` |
| `shift_relation` `(x([i]P), x(Q+[i]P))` | `216 / 216` | **`0`** | `0` | `0 / 0` | `0.1578` | `0.1578` | `0.000` | `1.597` | `1.111` | `+4.279` *(public $S_3$)* |
| `scalar_to_coord` `(i, x([i]P))` | `216 / 216` | **`0`** | `0` | `0 / 0` | `0.1586` | `0.1574` | `+0.174` | `1.634` | `1.495` | `+1.315` |
| `coord_to_dlog` `(x([i]P), min(i, N-i))` | `216 / 216` | **`0`** | `0` | `0 / 0` | `0.1574` | `0.1578` | `-0.057` | `1.060` | `0.954` | `+1.073` |

- **Zero Partial-Agreement Polynomial Relations:** Across all `864` cold EC runs, **`0`** linear-in-$Y$ factors divide $Q(X, Y)$ and **`0`** candidates cross the Johnson threshold $t > \sqrt{d \cdot n}$. Candidate agreement `tau_max` is indistinguishable from random permutations on all `4` channels (`max |Z_tau| = 0.174 << 2.0`) `[pcc:unverified]`.
- **Algebraic Interpretation of `shift_relation` `Z_Q = +4.279`:** Every pair `(x([i]P), x(Q + [i]P))` satisfies the public degree-$(2, 2)$ Semaev summation polynomial $S_3(X, Y, x(Q)) = 0$. Whenever the $(1, d)$-weighted degree bound accommodates $S_3(X, Y, x(Q))^s$, that public quadratic-in-$Y$ polynomial enters the interpolation nullspace and contributes `2` roots $x(Q \pm P_0) \in \mathbb{F}_p$ with probability `~1/2` (whenever $x_0 \in x(E(\mathbb{F}_p))$), predicting an exact `+0.50` excess in `Q(x_0, Y)` roots (`1.111 + 0.50 = 1.611`, observed `1.597`). Because $S_3$ is irreducible of degree `2` in $Y$ and depends only on public $x(Q)$, it yields `0` linear factors and zero information about $k = \text{dlog}_P(Q)$ `[pcc:unverified]`.

---

## 4. Panel 3 — Empirical Verification of the Approximate Lange–Winterhof `tau^2 N` Bound & Matched Pollard $\rho$

Across **`24`** prime-order curves (`8..12b`, $N < p$), `6` degrees $d \in \{1, 2, 4, 8, 16, 32\}$, and `32` exact Lagrange interpolants per `(curve, degree)` (`4,608` total polynomials evaluated over ALL $N - 1$ points) `[pcc:unverified]`:

| Degree `d` | Trials | LW Ceiling Satisfied | CS Identity & Pigeonhole | Mean `|A(f)|` | Max `|A(f)|` | Mean Extra `|A(f)|-(d+1)` | Random-Oracle Expected Extra | Mean Ceiling `sqrt(2 d N)+1` | Max Ratio to Ceiling | Mean Max Shift Overlap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | `768` | `768/768` | `768/768` | `2.962` | `9` | `0.962` | `0.960` | `47.42` | `0.349` | `1.021` |
| `2` | `768` | `768/768` | `768/768` | `3.965` | `10` | `0.965` | `0.956` | `66.65` | `0.275` | `1.042` |
| `4` | `768` | `768/768` | `768/768` | `5.956` | `11` | `0.956` | `0.948` | `93.85` | `0.270` | `1.206` |
| `8` | `768` | `768/768` | `768/768` | `10.016` | `14` | `1.016` | `0.933` | `132.31` | `0.257` | `1.862` |
| `16` | `768` | `768/768` | `768/768` | `17.965` | `23` | `0.965` | `0.901` | `186.69` | `0.289` | `3.203` |
| `32` | `768` | `768/768` | `768/768` | `33.839` | `38` | `0.839` | `0.838` | `263.61` | `0.378` | `6.380` |

- **Two-Sided Confirmation:** Every single polynomial (`4,608/4,608`, `100.0%`) stays strictly below the deterministic Approximate Lange–Winterhof ceiling (`max_ratio_to_ceiling = 0.378`) and verifies both the exact Cauchy–Schwarz sum identity $\sum_{a=1}^{N-1} |S \cap (S-a)| = |S|(|S|-1)$ and the pigeonhole lower bound. Moreover, empirical extra agreement (`0.9503`, std `0.9878`) tracks the exact random-oracle `Poisson` floor (`0.960` at $d=1$ down to `0.838` at $d=32$)—confirming prime-order $E(\mathbb{F}_p)$ behaves pseudorandomly orders of magnitude below even the $\sqrt{2 d N}$ deterministic ceiling `[pcc:unverified]`.
- **Matched $W = 16$ Pollard $\rho$ Baseline:** Across `16` prime-order curves (`12..18b`) $\times$ `4` targets/curve, Teske $W = 16$ Pollard $\rho$ verifies **`64/64` (`100.0%`)** exact `[k_rec]G == Q` solves with OLS `ops30` scaling exponent **`0.4742 [0.3271, 0.6214]`** (`0.50` inside 95% CI) and constant **`768 B`** working memory `[pcc:unverified]`.

---

## 5. Panel 4 — Constructive Lean 4 Formalization (`105` Theorems, `0 sorry`)

File: `lean/GuruswamiSudanApproxLw.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` in `2.80 s`, **`105`** theorems, **`0 sorry`**, `#print axioms` strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.

Key machine-checked theorems:
1. **Multiplicity-$s$ Guruswami–Sudan Vanishing & Factor Extraction:** `coprime_lin_pow_of_ne`, `coprime_dvd_mul`, `mult_vanish_prod_dvd`, `isMonicDeg_multProd`, `guruswami_sudan_mult_vanishing` ($\deg P \le d < s \cdot t$ and vanishing to multiplicity $\ge s$ at $t$ distinct points $\implies P = 0$), `degLe_evalY_of_weightedDegLe`, `guruswami_sudan_evalY_zero`, and `guruswami_sudan_factor_extraction` (`(biDivRemYSub K f Q).2 = pZero K`, proving $(Y - f(X)) \mid Q(X, Y)$) `[pcc:unverified]`.
2. **Cauchy–Schwarz Shift-Overlap Identity & Pigeonhole on $\mathbb{Z}/N\mathbb{Z}$:** `mod_shift_unique`, `sum_range_shift_indicator`, `sum_shift_overlap_eq_sq` ($\sum_{a=0}^{N-1}|S \cap (S-a)| = |S|^2$), `sum_nonzero_shift_overlap_eq` ($\sum_{a=1}^{N-1}|S \cap (S-a)| = |S|(|S|-1)$), `exists_mem_mul_ge_sum`, `exists_nonzero_shift_overlap_ge`, and `exists_nonzero_shift_overlap_div_ge` `[pcc:unverified]`.
3. **Approximate Lange–Winterhof $\tau^2 N$ Bound & Johnson-Radius Cancellation Barrier:** `degLe_clearedRationalEval`, `approx_lange_winterhof_exact` ($|S|(|S|-1) \le (N-1) D_{\text{eff}} d$), `approx_lw_pred_sq_le`, `approx_lw_agreement_le_sqrt_plus_one` ($|S| \le \sqrt{D_{\text{eff}} d N} + 1$), `approx_lw_tau_sq_n_lower_bound`, `const_agreement_forces_linear_deg`, `sublinear_deg_forces_vanishing_agreement`, `approx_lw_alpha_scaling_decay`, `gs_johnson_cancellation_exact` (combining $\tau^2 \le D_{\text{eff}} d / N$ with $\tau^2 n > d$ cancels $d$ identically to prove $N < D_{\text{eff}} n$), and `list_decoding_strictly_worse_than_rho` ($4 \sqrt{N} < n$ for $N \ge 16 D_{\text{eff}}^2$) `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | Control 1A: `48/48` GS recovery (`0/48` BW), `0` Hasse residual | `48/48` GS (`100.0%`), `0/48` BW (`0.0%`), `0` Hasse residual (`204.9 ms`) | **Confirmed** `[pcc:unverified]` |
| **P2** | Control 1B: `32/32` exact small-$k$ Lattès recovery at `60.0%` noise | `32/32` (`100.0%`, `16/16` $k=2$, `16/16` $k=3$), `0` Hasse residual (`593.6 ms`) | **Confirmed** `[pcc:unverified]` |
| **P3** | Panel 2: `0` Johnson hits across `24` curves & `4` channels, `max |Z| < 2.0` | `0/864` EC Johnson hits, `max |Z_tau| = 0.174 < 2.0`; bonus `Z_Q = +4.279` on `shift_relation` explained by public quadratic $S_3(X,Y,x(Q))$ (`0` linear factors, `max |Z_Q| = 1.315` on other 3 channels) | **Confirmed on all polynomial & Johnson gates; public $S_3$ quadratic effect diagnosed** `[pcc:unverified]` |
| **P4** | Panel 3: `4,608/4,608` LW + CS satisfaction, extra in `[0.75, 1.25]`, `64/64` rho (`slope [0.44, 0.58]`, `< 2 KiB`) | `4,608/4,608` (`100.0%`), mean extra `0.9503` (std `0.9878`), `64/64` rho verified, slope `0.4742 [0.327, 0.621]`, `768 B` RAM | **Confirmed** `[pcc:unverified]` |
| **P5** | Panel 4: Core Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, `< 15 s`, standard axioms | `105` theorems, `0 sorry`, `2.80 s` `lake build`, `[propext, Classical.choice, Quot.sound]` | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PGSA-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/GuruswamiSudanApproxLw.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0153Z-prime-guruswami-sudan-approx-lw.json`, `benchmarks/20261225-prime-guruswami-sudan-approx-lw/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave62d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
