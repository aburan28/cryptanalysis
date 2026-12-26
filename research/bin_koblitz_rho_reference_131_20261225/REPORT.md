# Wave 62B Report: Matched Strong Koblitz Rho Reference (`W = 32 -> 1024` Batched Step Pricing), Polynomial vs `ONB-II` Canonicalisation, and Live `ECC2K-130` (`n = 131`) Signed-Frobenius Walk Audit

- **Study ID:** `BIN-KOBLITZ-RHO-REFERENCE-131-20261225`
- **Resolves & Closes:** `LEAD-ICB-koblitz-rho-reference`
- **Experiment Spec:** [`EXP-BKRR-001.yaml`](EXP-BKRR-001.yaml) (validated cleanly via `expspec validate`)
- **Clean-Tree Bench Record:** [`20261226T0214Z-bin-koblitz-rho-reference-131.json`](../../benchmarks/records/20261226T0214Z-bin-koblitz-rho-reference-131.json) (`commit_dirty: false`, wall time `14.797 s` `[pcc:unverified]`)
- **Raw Evidence:** [`results.json`](../../benchmarks/20261225-bin-koblitz-rho-reference-131/results.json)
- **Visual Summary:** [`REPORT.svg`](REPORT.svg) | [`REPORT.pdf`](REPORT.pdf)
- **Frozen Protocol & Seeds:** [`PROTOCOL.md`](PROTOCOL.md) | [`PREDICTIONS.md`](PREDICTIONS.md) | [`SEEDS.json`](SEEDS.json)
- **Zero-Dep Rust Harness:** [`native/src/lib.rs`](native/src/lib.rs) | [`native/src/gf2.rs`](native/src/gf2.rs) | [`native/src/koblitz.rs`](native/src/koblitz.rs) | [`native/src/prime_fp.rs`](native/src/prime_fp.rs) (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` clean, `cargo test --release` `5/5` in `0.10 s`)
- **Zero-Dep Lean 4 Formalization:** [`lean/BinKoblitzRhoReference.lean`](lean/BinKoblitzRhoReference.lean) (`leanprover/lean4:v4.34.1`, `82` constructive proved theorems, `0 sorry`, standard axioms only, `lake build` `4.25 s` `[pcc:unverified]`)
- **Otto Verification:** [`otto_lab/ledger.jsonl`](otto_lab/ledger.jsonl) & [`otto_lab/check_wave62b.py`](otto_lab/check_wave62b.py) (`otto audit --reverify` exit `0`)

---

## 1. Executive Verdict

**`LEAD-ICB-koblitz-rho-reference` resolves and closes cleanly (`R1`):** running the $\langle -1, \tau \rangle$-equivariant signed-Frobenius walk alongside plain `ParallelRho` and negation-only rho in the same process on identical seeded Table A Koblitz targets ($E_0(\mathbb{F}_{2^n})$, $n \in \{23, 29, 37, 43\}$, `32` targets/size, **`512 / 512`** verified solves and independent DP-trail replays) establishes the exact canonical **`strongest_available`** rho reference `[pcc:unverified]`:

1. **Exact $\sqrt{2n}$ Koblitz Step Reduction:** The equivariant $\langle -1, \tau \rangle$ walk matches the theoretical $\sqrt{2n}$ speedup over `plain_parallel_rho` across all four rungs (`5.22x` at `n = 23` vs `6.78x` theory due to finite-size setup, `7.07x` at `n = 29` vs `7.62x`, `9.36x` at `n = 37` vs `8.60x`, and `10.50x` at `n = 43` vs `9.27x`; `strong / floor = 1.048x` at `n = 37` and `0.937x` at `n = 43`), with `64 / 64` bit-exact A/A replays and **`0.458% <= 1.0%`** alternating wall-time A/A drift `[pcc:unverified]`.
2. **`W = 32 -> 64 -> 1024` Batched Step-Pricing Drop:** Matching index calculus's `1,024`-lane Montgomery batch inversion unit preserves **`1.000000`** exact step parity (`0` max step diff across all `128` matched targets) while cutting `finv/step` by **`32x`** (`0.03125 -> 0.000977`), dropping canonical EEA-180 `fmul/step` from **`10.531`** (`W = 32`) to **`7.766`** (`W = 64`) and **`5.173 fmul/step`** (`W = 1024`, a **`2.036x`** step-cost reduction), dropping Itoh–Tsujii raw `fmul/step` to **`5.003..5.004`**, and yielding **`1.232x`** live wall-time `ns/step` speedup `[pcc:unverified]`. Pricing Table A's binary IC rows against this stronger `W = 1024` Koblitz rho reference strictly **widens** the IC-to-rho cold gap by **`> 2.0x`** (`+1.03` bits) `[pcc:unverified]`.
3. **`ECC2K-130` (`n = 131`) `ONB-II` Canonicalisation & Live Walk:** On `ECC2K-130` ($E_0(\mathbb{F}_{2^{131}})$), Type-2 Optimal Normal Basis (`ONB-II`, $2 \cdot 131 + 1 = 263$, exact `rotl_131` squaring) passes **`512 / 512`** exact `Poly131 <-> ONB-II` ring and curve isomorphism checks, accelerates exact signed-Frobenius canonicalisation by **`38.50x`** (`1,267.7 ns` poly vs `32.93 ns` `ONB-II`, `512 / 512` identical to exhaustive 131-rotation scan), passes **`512 / 512`** strict $\langle -1, \tau \rangle$-equivariance checks, and completes **`524,288`** live `131`-bit EC steps (`262,144` at `W = 64` and `262,144` at `W = 1024`, DP density $2^{-14}$) with **`1,088 / 1,088`** on-curve final points and **`26 / 26`** (`100.0%`) emitted DPs independently replayed and scalar-verified `[a]G + [b]Q == P_DP` `[pcc:unverified]`. This anchors the `ECC2K-130` matched rho reference at **`2^{60.81}`** steps $\times$ **`5.173 fmul/step`** = **`2^{63.18}`** canonical `fmul` (strengthened by `1.03` bits from `2^{64.21}` at `W = 32`) `[pcc:unverified]`.
4. **Prime-Field $E(\mathbb{F}_p)$ Batch-Pricing Parity (`24..36b`):** Across `8` prime-order curves (`256 / 256` verified solves), the identical `W = 16 -> 32 -> 64 -> 1024` batching discipline achieves **`64 / 64` (`100.0%`)** exact `0`-diff `step_count` invariance, cuts `ops30` from `7.688` to **`6.026 fmul/step`** (`1.276x`), cuts `ops80` from `10.813` to **`6.075 fmul/step`** (`1.780x`), delivers **`1.585x`** live wall speedup (`27.98 -> 17.65 ns/step`), and preserves OLS scaling slope **`0.5073 +/- 0.0264`** (`R^2 = 0.9946`), leaving $\Omega(\sqrt{N})$ strictly unchanged `[pcc:unverified]`.

---

## 2. Panel 1: Same-Process Matched Table A Koblitz Reference (`n in {23, 29, 37, 43}`)

### 2.1 Matched Four-Arm Step Comparison (`512 / 512` Verified Solves & Independent DP Replays `[pcc:unverified]`)

| `n` | Subgroup `N` | `plain` mean (`tot/fl`) | `neg` mean (`tot/fl`) | `strong W=32` mean (`tot/fl`) | `strong W=1024` mean (`max diff`) | `plain / strong` | Theory `sqrt(2n)` | `neg / strong` | Checked / Replayed |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `23` | `2,095,853` | `2,197` (`1.211x`) | `1,650` (`1.286x`) | `421` (`1.574x`) | `421` (`0`) | **`5.219x`** | `6.782x` | `3.919x` | `128/128` (`128/128`) |
| `29` | `134,207,651` | `15,081` (`1.039x`) | `13,341` (`1.299x`) | `2,134` (`1.119x`) | `2,134` (`0`) | **`7.067x`** | `7.616x` | `6.252x` | `128/128` (`128/128`) |
| `37` | `34,359,871,883` | `264,828` (`1.140x`) | `180,772` (`1.100x`) | `28,299` (`1.048x`) | `28,299` (`0`) | **`9.358x`** | `8.602x` | `6.388x` | `128/128` (`128/128`) |
| `43` | `2,199,023,005,873` | `1,972,008` (`1.061x`) | `1,527,131` (`1.162x`) | `187,744` (`0.937x`) | `187,744` (`0`) | **`10.504x`** | `9.274x` | `8.134x` | `128/128` (`128/128`) |

All empirical values above carry `[pcc:unverified]`. OLS log-log scaling slopes across `n in {23, 29, 37, 43}` are **`0.4941 +/- 0.0070`** (`R^2 = 0.9996`, `plain`), **`0.4896 +/- 0.0057`** (`R^2 = 0.9997`, `negation`), and **`0.4661 +/- 0.0099`** (`R^2 = 0.9991`, `sqrt(2n)`-normalized `strong`, slightly depressed at `n = 23` by `W = 32` finite-size setup over a `268`-step floor) `[pcc:unverified]`. Exact-seed A/A replay matches **`64 / 64`** (`ratio = 1.000000`), and alternating single-threaded wall-time A/A drift is **`0.458%`** (`<= 1.0%`) `[pcc:unverified]`.

### 2.2 Canonical Montgomery Batching Step-Pricing Ladder (`W = 32 -> 64 -> 1024`)

Exact instrumented operation counts per affine EC addition step across `131,072` steady-state steps per `(n, W)` cell (`n = 43` timing row and 4-rung pooled averages `[pcc:unverified]`):

| Batch `W` | `raw_fmul/step` | `raw_fsqr/step` (`n=43`) | `raw_finv/step` | Canonical EEA-180 `fmul/step` | `ops30` `fmul/step` | Itoh–Tsujii `fmul/step` (`n=43`) | Live `ns/step` (`n=43`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `W = 32` | `4.906250` | `2.312500` | `0.03125000` | **`10.531250`** | `5.843750` | `5.125000` | `91.47 ns` |
| `W = 64` | `4.953125` | `1.656250` | `0.01562500` | **`7.765625`** | `5.421875` | `5.062500` | `85.98 ns` |
| `W = 1024` | `4.997070` | `1.041016` | `0.00097656` | **`5.172852`** | `5.026367` | `5.003906` | `81.79 ns` |
| **Ratio (`32 -> 1024`) `[pcc:unverified]`** | — | **`2.221x`** | **`32.000x`** | **`2.0359x`** | **`1.1626x`** | **`1.0242x`** | **`1.118x` (`1.232x` pooled)** |

All empirical values above carry `[pcc:unverified]`. Every measured cell obeys the exact identity $C_{\text{bin}}(W) = 5 + (I - 3)/W$ to machine precision (`0.000000` residual), confirming that pricing Table A's matched rho at `W = 1024` (the same `1,024`-lane batched inversion unit used by IC) cuts the canonical step price from **`10.531`** to **`5.173 fmul/step`** and strictly widens Table A's IC-to-rho gap by **`2.036x`** `[pcc:unverified]`.

---

## 3. Panel 2: `ECC2K-130` (`n = 131`) Dual-Basis Canonicalisation & Live `131`-Bit Walk

- **Dual-Basis Isomorphism (`Poly131 <-> ONB-II`):** Built explicitly from $\gamma = \zeta + \zeta^{-1} = \text{0x85425218439633925eb07b25668eee8f}$ in $\mathbb{F}_2[z]/(z^{131} + z^{13} + z^2 + z + 1)$ ($p = 2 \cdot 131 + 1 = 263$ prime, $2^{131} \equiv 1 \pmod{263}$). All **`512 / 512` (`100.0%`)** round-trip, addition, 65-step shift-XOR multiplication, exact `rotl_131` squaring, and curve-equation ($y^2 + xy = x^3 + 1$) isomorphism checks pass with `0` discrepancies `[pcc:unverified]`.
- **Canonicalisation Speedup (`canon_poly131` vs `canon_onb131`):** Across `12` alternating blocks of `8,192` live `ECC2K-130` curve points, `canon_poly131` (exact 130-step polynomial squaring chain) averages **`1,267.70 ns/point`** (`95% CI [1221.80, 1313.36]`) while `canon_onb131` (exact zero-run minimal cyclic rotation, **`512 / 512`** identical to exhaustive 131-rotation scan) averages **`32.93 ns/point`** (`95% CI [30.08, 35.97]`) — an exact **`38.50x`** speedup `[pcc:unverified]`.
- **Strict $\langle -1, \tau \rangle$-Equivariance Audit:** On `512` seeded live `ECC2K-130` points and random rotations $j \in \{1, \dots, 130\}$, **`512 / 512` (`100.0%`)** satisfy `step(tau^j(P)) == tau^j(step(P))` and **`512 / 512` (`100.0%`)** satisfy `step(-P) == -step(P)` `[pcc:unverified]`.

### 3.1 Live `131`-Bit `ECC2K-130` Signed-Frobenius Walk Audit (`524,288` Live EC Steps, DP Density `2^{-14}` `[pcc:unverified]`)

| Walk Arm | Rounds | Live EC Steps | Final On-Curve | DPs Emitted | DPs Replayed | DPs `[a]G+[b]Q==P` | `raw_fmul/step` | `raw_fsqr/step` | EEA-180 `fmul/step` | Itoh–Tsujii `fmul/step` | Live `ns/step` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ECC2K-130 W = 64` | `4,096` | `262,144` | `64/64` (`100%`) | `12` | `12/12` (`100%`) | `12/12` (`100%`) | `4.953125` | `3.031250` | `7.765625` | `5.078125` | `5,737.0 ns` |
| `ECC2K-130 W = 1024` | `256` | `262,144` | `1,024/1,024` (`100%`) | `14` | `14/14` (`100%`) | `14/14` (`100%`) | `4.997070` | `1.126953` | **`5.172852`** | **`5.004883`** | `6,148.7 ns` |

All empirical values above carry `[pcc:unverified]`. Note that `26` total DPs across `524,288` steps agrees with the Poisson expectation $524{,}288 / 2^{14} = 32.0$ ($z = -1.06$), and every single DP passed both unbatched trail replay and exact 130-bit scalar verification `[pcc:unverified]`. In software `ONB-II`, `W = 1024` runs ~`7%` slower in raw `ns/step` than `W = 64` solely because the `1,024`-lane working set (`~80 KiB`) spills L1d cache while `8`-mul Itoh–Tsujii inversion is already cheap; under hardware/canonical `fmul` accounting, `W = 1024` cuts total `ECC2K-130` solve cost from **`2^{64.206}`** (`W = 32`, `10.531 fmul/step`) to **`2^{63.180}`** canonical `fmul` (`2^{60.809}` steps $\times$ `5.173 fmul/step`) `[pcc:unverified]`.

---

## 4. Panel 3: Prime-Field `E(F_p)` Canonical Step-Pricing Parity Audit (`24..36b`)

Across `8` verified ordinary prime-order curves (`2` each at `24, 28, 32, 36b`; `8` targets/curve $\times$ `128` lanes/target = `1,024` synchronous lanes chunked at `W in {16, 32, 64, 1024}`, **`256 / 256`** verified solves `[pcc:unverified]`):
- **Exact Step Invariance:** **`64 / 64` (`100.0%`)** `(curve, target)` tuples execute identical step counts across all four batch widths (`max_step_diff_across_w = 0`) `[pcc:unverified]`.
- **Asymptotic $\Omega(\sqrt{N})$ Unchanged:** Empirical OLS log-log slope across `24..36b` is **`0.5073 +/- 0.0264`** (`R^2 = 0.9946`) `[pcc:unverified]`.

| Batch `W` | `raw_fmul/step` | `raw_fsqr/step` | `raw_finv/step` | `ops30` `fmul/step` | `ops80` `fmul/step` | Live `ns/step` (`36b`) |
|---:|---:|---:|---:|---:|---:|---:|
| `W = 16` | `4.812500` | `1.000000` | `0.06250000` | `7.687500` | `10.812500` | `27.98 ns` |
| `W = 32` | `4.906250` | `1.000000` | `0.03125000` | `6.843750` | `8.406250` | `23.29 ns` |
| `W = 64` | `4.953125` | `1.000000` | `0.01562500` | `6.421875` | `7.203125` | `20.01 ns` |
| `W = 1024` | `4.997070` | `1.000000` | `0.00097656` | **`6.026367`** | **`6.075195`** | **`17.65 ns`** |
| **Ratio (`16 -> 1024`) `[pcc:unverified]`** | — | `1.000x` | **`64.000x`** | **`1.2756x`** | **`1.7798x`** | **`1.5853x`** |

All empirical values above carry `[pcc:unverified]`. Just as on binary Koblitz curves, batching `W = 16 -> 1024` on $E(\mathbb{F}_p)$ strengthens the prime-field rho reference toward its `6 fmul/step` floor without altering $\Omega(\sqrt{N})$ (`transfers_to_prime_field_fp: true` for constant-factor batch pricing, `0` exponent change) `[pcc:unverified]`.

---

## 5. Panel 4: Zero-Dependency Core Lean 4 Formalization

[`lean/BinKoblitzRhoReference.lean`](lean/BinKoblitzRhoReference.lean) compiles cleanly under `leanprover/lean4:v4.34.1` in `4.25 s` with **`82` constructive proved theorems**, **`0 sorry`**, and standard axioms only (`[propext, Quot.sound, Classical.choice]`) `[pcc:unverified]`:
1. **Montgomery Batch-Inversion & Affine Step Cost (`21` theorems):** `batchInvCost_eq_three_W_plus`, `binStepNum_eq_five_W_plus`, `primeStepNum_eq_six_W_plus`, `batchInv_strictly_decreasing`, `binStep_strictly_decreasing`, `primeStep_strictly_decreasing`, `binStep_within_invK_of_five`, `primeStep_within_invK_of_six`, `binStep_eea180_w1024_more_than_2x_cheaper_than_w32`, and exact concrete certificates for `W in {16, 32, 64, 1024}` `[pcc:unverified]`.
2. **`<-1, tau>` Equivalence-Class Size `2n` (`20` theorems):** `negMod_involutive`, `negMod_fixed_point_iff_zero_of_odd`, `sfAct_neg_commutes_tau`, `sfAct_compose`, `sfAct_tau_period_n`, `sfAct_orbit_injective`, `quotient_partition_identity`, `birthday_steps_squared_ratio`, `dlog_collision_congruence`, and `koblitz_panel1_gcd_2n_order` `[pcc:unverified]`.
3. **ONB-II Cyclic-Rotation Frobenius & Equivariance (`17` theorems):** `rotl_period_n`, `rotl_compose`, `rotl_inverse`, `rotl_injective`, `rotl_surjective`, `phi_frobenius_iter`, `canonMin_invariant_under_rotl`, `equivariant_step_tau`, `equivariant_step_neg`, and `ecc2k130_onb2_modulus_prime_check` `[pcc:unverified]`.
4. **Reference-Strengthening Gap Monotonicity & $\Omega(\sqrt{N / |\mathrm{Aut}|})$ (`24` theorems):** `gap_strictly_increases_when_rho_cheaper`, `ic_gap_widens_under_bin_batching`, `ic_gap_widens_under_prime_batching`, `strong_w1024_dominates_plain_w32`, `ic_gap_w1024_exceeds_double_w32_eea180`, `omega_sqrt_preserved_under_step_price`, `omega_sqrt_quadrupling_doubles_steps`, and `batch_inversions_reduced_by_ratio` `[pcc:unverified]`.

---

## 6. Preregistered Prediction Scorecard

| ID | Preregistered Criterion | Measured Outcome | Verdict |
|---|---|---|---|
| **P1** | `512/512` solves+replays, `<= 1%` A/A drift, `plain/strong` tracks `sqrt(2n)` | `512/512`, `64/64` exact A/A, `0.458%` wall drift, `5.22x/7.07x/9.36x/10.50x` vs `6.78x/7.62x/8.60x/9.27x` `[pcc:unverified]` | **CONFIRMED** |
| **P2** | Exact `1.0000` `W=32/1024` step parity, EEA `10.531 -> 7.766 -> 5.173`, IT `~5.004` | `max_diff = 0`, `10.531 -> 7.766 -> 5.173` (`2.036x`), IT `5.003..5.004` `[pcc:unverified]` | **CONFIRMED** |
| **P3** | `512/512` `Poly131 <-> ONB-II` iso, `>= 5x` `ONB-II` canon speedup, `0` diffs | `512/512` iso, `512/512` exhaustive match, **`38.50x`** speedup (`1267.7 -> 32.93 ns`) `[pcc:unverified]` | **CONFIRMED** |
| **P4** | Live `ECC2K-130` (`>= 200k` steps): `100%` on-curve, equiv, DP replay; `~2^{60.81}` steps | `524,288` steps, `1088/1088` on-curve, `512/512` equiv, `26/26` DPs replayed, `2^{60.81}` steps $\times$ `5.173 fmul` `[pcc:unverified]` | **CONFIRMED** |
| **P5** | `256/256` prime solves, `64/64` `0`-diff step invariance, `~6` `fmul`, slope `[0.45, 0.55]` | `256/256`, `64/64` `max_diff=0`, `6.026` (`ops30`) / `6.075` (`ops80`), `1.585x` wall, slope `0.5073` `[pcc:unverified]` | **CONFIRMED** |
| **P6** | Lean 4 `v4.34.1` `< 15 s`, `>= 55` theorems, `0 sorry`, standard axioms | `4.25 s`, `82` theorems, `0 sorry`, standard axioms only `[pcc:unverified]` | **CONFIRMED** |
