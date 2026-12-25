# Report: LANGE-WINTERHOF-INTERP-BOUND-20261223 (`LEAD-EXO-lange-winterhof-interpolation` & `LEAD-EXO-low-degree-algebraic-query-bound`)

**Verdict:** `LANGE-WINTERHOF-AND-LOWDEG-QUERY-BARRIERS-CONFIRMED` — resolves `LEAD-EXO-lange-winterhof-interpolation` as a theorem-backed and empirically saturated obstruction (`closed_known` / `closed_obstructed`, toy scope) and completes `LEAD-EXO-low-degree-algebraic-query-bound`'s `2^20..2^22` single-point and adaptive 4-tuple empirical audit (`toy`, `heuristic`, `model-bound`, `novelty-unverified`) [pcc:unverified]. Across `48` ordinary prime-order curves (`10b..16b`, `288` curve-subset cells), `100.0%` (`288/288`) of ECDL univariate `x([k]P) -> k`, bivariate odd component `g_1(x)`, and ECDH square `x([k]P) -> x([k^2]P)` interpolants saturate the Lange–Winterhof bound `deg >= floor((M - 2s - 1)/4)` and in fact hit exact full degree `|S| - 1` (`min d_min/(|S|-1) = 1.000000`) with dense monomial sparsity (`min t_min/|S| = 0.9887`, `median = 1.000000`), matching `rand_perm_null` while `288/288` planted degree-`4` controls recover exact degree `4` [pcc:unverified]. Across `924` exhaustive ordinary prime-order coordinate tests up to `22b` (`D in {1, 2, 3, 4, 6, 8}`, single-point and adaptive 4-tuple `((a_i + b_i k)P)` excluding negation symmetry), `0/924` exceed the Bonferroni-adjusted Weil envelope `5.0 * D / sqrt(N)` (`max rho_Weil = 4.7031`, `max |z| = 3.3256`) while `24/24` planted cofactor-2 Kummer and degree-`D` mask controls trigger `141.1..1,669.4 sigma` bias [pcc:unverified]. Cold Lagrange interpolation scales as `N^{1.997}` (`159,864x` worse than `W=16` batched Pollard `rho` and `1.68e6x` worse than `bsgs_plain` at `18b`) [pcc:unverified].

## 1. Governance, Formal Lean 4 Proofs & Instrument Validity

- **3-Commit Protocol & Verification:** Commit 1 (`69858db721`) froze `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `experiment.yaml`, and `docs/ACTIVE.md` with zero post-freeze edits; Commit 2 (`ffa98bbe0f`) landed `#![forbid(unsafe_code)]` zero-dependency Rust (`native/`, `5/5` release tests, `0` clippy warnings) and zero-dependency core Lean 4 (`lean/LangeWinterhofInterpBound.lean`, `leanprover/lean4:v4.34.1`, `32` proved theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only); Commit 3 records clean-tree `benchrec.py` measurements (`24.594 s` wall clock, `64` threads, `results/measurements.json`, `sha256: ac495792...01da5`), Otto ledger (`18` entries, `otto audit --reverify` exit `0`), and `REPORT.{md,svg,pdf}` [pcc:unverified].
- **Exact Literature Scope Recorded (`LEAD-EXO-lange-winterhof-interpolation`):** Lange & Winterhof (COCOON 2002, LNCS 2387, pp. 137–143) prove that any polynomial over `F_p` interpolating the elliptic discrete logarithm on a subset of size `M - s` has degree `>= Omega((M - 2s)/4)` via rational duplication `x([2]P) = P_2(x)/Q_2(x)` (`deg P_2 <= 4, deg Q_2 <= 3`) and `>= Omega((M - 2s)/2)` via additive shift, while Lange & Winterhof (AAECC 2003, LNCS 2643, pp. 51–60, doi `10.1007/3-540-44828-4_7`) extend the degree lower bound to the ECDH map `x([k]P) -> x([k^2]P)` (`deg >= Omega(|Z|/16)`). Both theorems close low-degree and sparse polynomial representations of ECDL/ECDH as an unconditional algebraic barrier, with no exploitable partial-subset escape (`O(N/(s+1))` remains `Omega(N)` for any constant-fraction subset) [pcc:unverified].

![Panel 1 degree saturation, Panel 2 Weil ratios, and Panel 3 cold ops30 scaling](REPORT.svg)

## 2. Panel 1: Exact Subset-Interpolation Degree & Sparsity Audit (`10b..16b`, `48` Curves) [pcc:unverified]

All `288/288` (`100.0%`) planted degree-`4` controls recovered exact `d_min == 4` and `t_min <= 5`, and all `288/288` bivariate even parts recovered exact constant `g_0(x) = N/2 mod p` (`deg = 0`, `sparsity = 1`) [pcc:unverified]. Every single ordinary ECDL univariate, bivariate `g_1(x)`, and ECDH square subset (`288/288` each) saturated the Lange–Winterhof lower bound and matched the `|S| - 1` full-degree ceiling and dense monomial support of `rand_perm_null` (`min d_min/(|S|-1) = 1.000000`, `min t_min/|S| = 0.988688`) [pcc:unverified]:

| Rung | Omission `s` | Med `|S|` | LW LB `(M-2s-1)/4` | Med `d_min` ECDL | Med `d_min` `g_1` | Med `d_min` ECDH | Med `d_min` Rand | Med Sparsity ECDL / `g_1` / ECDH / Rand | Planted `d=4` |
|---|---|---:|---:|---:|---:|---:|---:|---|---:|
| `10b` | `s=0` | `439.0` | `109.0` | `438.0` | `438.0` | `438.0` | `438.0` | `0.999 / 0.998 / 1.000 / 1.000` | `12/12` |
| `10b` | `s=M/10` | `395.5` | `87.0` | `394.5` | `394.5` | `394.5` | `394.5` | `1.000 / 0.998 / 0.999 / 0.999` | `12/12` |
| `12b` | `s=0` | `1,631.5` | `407.5` | `1,630.5` | `1,630.5` | `1,630.5` | `1,630.5` | `1.000 / 1.000 / 1.000 / 0.999` | `12/12` |
| `12b` | `s=M/10` | `1,468.5` | `325.5` | `1,467.5` | `1,467.5` | `1,467.5` | `1,467.5` | `1.000 / 1.000 / 1.000 / 1.000` | `12/12` |
| `14b` | `s=0` | `6,832.0` | `1,707.5` | `6,831.0` | `6,831.0` | `6,831.0` | `6,831.0` | `1.000 / 1.000 / 1.000 / 1.000` | `12/12` |
| `14b` | `s=M/10` | `6,149.5` | `1,366.5` | `6,148.5` | `6,148.5` | `6,148.5` | `6,148.5` | `1.000 / 1.000 / 1.000 / 1.000` | `12/12` |
| `16b` | `s=0` | `25,707.0` | `6,426.0` | `25,706.0` | `25,706.0` | `25,706.0` | `25,706.0` | `1.000 / 1.000 / 1.000 / 1.000` | `12/12` |
| `16b` | `s=M/10` | `23,136.5` | `5,140.5` | `23,135.5` | `23,135.5` | `23,135.5` | `23,135.5` | `1.000 / 1.000 / 1.000 / 1.000` | `12/12` |

Intermediate omissions `s in {1, 2, 4, 8}` (`192` additional cells) likewise show `100.0%` full-degree `|S| - 1` saturation and `>= 0.997` median sparsity across all rungs `10b..16b` [pcc:unverified].

## 3. Panel 2: Exhaustive Adaptive Degree-`D` Coordinate-Test Bias Audit (`16b..22b`) [pcc:unverified]

Across `22` ordinary prime-order curves (`16b, 18b, 20b, 22b`, full-group exhaustive sums with zero Monte Carlo variance), `0 / 924` tests exceeded the Bonferroni-adjusted Weil envelope `5.0 * D / sqrt(N)`, while `24 / 24` (`100.0%`) planted cofactor-2 Kummer 2-descent (`(x([k]P_2) - e_1)` vs `(-1)^k`) and quadratic-residue polynomial-mask controls exceeded `141 sigma` (`rho_Weil >= 24.94`) [pcc:unverified]:

| Rung | `D=1` Max `rho_W` (`|z|`) | `D=2` Max `rho_W` | `D=3` Max `rho_W` | `D=4` Max `rho_W` | `D=6` Max `rho_W` | `D=8` Max `rho_W` | Ordinary `> 5.0` | PosCtrl Min `z` / Max `z` (Cofactor-2 `D=1`) |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `16b` | `4.703` (`3.33`) | `1.490` | `0.938` | `0.915` | `0.497` | `0.275` | `0 / 252` | `141.1 sigma / 194.9 sigma` (`bias=1.0000`) |
| `18b` | `3.752` (`2.65`) | `1.612` | `1.222` | `0.777` | `0.527` | `0.310` | `0 / 252` | `357.0 sigma / 401.7 sigma` (`bias=1.0000`) |
| `20b` | `2.982` (`2.11`) | `1.221` | `1.244` | `0.720` | `0.419` | `0.393` | `0 / 252` | `671.8 sigma / 882.7 sigma` (`bias=1.0000`) |
| `22b` | `3.766` (`2.66`) | `1.877` | `1.234` | `0.631` | `0.566` | `0.421` | `0 / 168` | `1,332.8 sigma / 1,669.4 sigma` (`bias=1.0000`) |

By family (`132` tests each across `16b..22b`): single-point families (`single_leg_half`, `single_leg_lsb`, `single_thresh_lsb`, `single_leg_qrk`) remained within `max rho_Weil in [2.70, 4.70]` (`max |z| <= 3.33`), and all three adaptive 4-tuple `((a_i + b_i k)P)` families (`tuple4_leg_mean`, `tuple4_leg_lsb`, `tuple4_thresh_lsb`, `396` tests) stayed strictly tighter (`max rho_Weil <= 2.17`, `max |z| <= 2.98`) [pcc:unverified].

## 4. Panel 3: Cold Interpolation vs BSGS & `W = 16` Batched Pollard `rho` (`12b..18b`) [pcc:unverified]

All `32 / 32` instances across all `5` arms (`160 / 160` solves) passed exact external verification (`[k_rec]P == Q` for ECDL arms and `f_ecdh(x(Q)) == x([k*]Q)` for ECDH, `0` wrong answers) [pcc:unverified]:

| Rung (`Med N`) | `ecdl_bivariate_interp` `ops30` (`ms`) | `ecdh_square_interp` `ops30` (`ms`) | `bsgs_plain` `ops30` (`ms`) | `rho_w16` `ops30` (`ms`) | `ecdl_interp / rho_w16` (`ops30 / ms`) |
|---|---:|---:|---:|---:|---:|
| `12b` (`2,688`) | `1.835M` (`10.46`) | `1.830M` (`4.81`) | `2,073` (`0.008`) | `32,478` (`0.059`) | `56.5x / 177x` |
| `14b` (`10,496`) | `27.664M` (`118.29`) | `27.643M` (`110.96`) | `2,649` (`0.014`) | `39,136` (`0.078`) | `706.9x / 1,517x` |
| `16b` (`51,074`) | `652.771M` (`2,815.2`) | `652.669M` (`2,396.8`) | `3,896` (`0.022`) | `52,212` (`0.118`) | `12,502x / 23,857x` |
| `18b` (`212,212`) | `11.269B` (`19,280.0`) | `11.269B` (`19,467.8`) | `6,714` (`0.040`) | `70,492` (`0.186`) | `159,864x / 103,656x` |

- **OLS `ops30` Scaling Exponents (`2,000`-resample bootstrap 95% CI):** `ecdl_bivariate_interp_solver` `alpha = 1.9967 [1.9931, 2.0002]` (`R^2 = 0.999999`), `ecdh_square_interp_solver` `alpha = 1.9974 [1.9941, 2.0007]` (`R^2 = 0.999999`) — confirming exact `Omega(N^2)` Lagrange/Newton scaling (and even hypothetical `O~(N)` FFT interpolation still scales as `>> sqrt(N)` per Lean Theorem 32) [pcc:unverified]. Pooled `rho_w16 / rho_aa` A/A ratio is `1.0018 [0.9745, 1.0305]` (`CI` contains `1.00`) [pcc:unverified].
- **Transparent Pre-Asymptotic Deviation Note on `P3`:** Over `12b..18b` (`sqrt(N) ~ 52..460`), cold `ops30` slopes for `bsgs_plain` (`0.2665 [0.2255, 0.3116]`) and `rho_w16` (`0.1781 [0.1578, 0.1994]`) sit below the asymptotic `0.50` predicted in `P3` because cold `W=16` setup (`32` scalar multiplications = `~30k ops30` at `I=30`) dominates the short `< 500`-step walk at `12b..18b`; this makes `rho_w16` and `bsgs_plain` even faster relative to `Omega(N^2)` interpolation (`1.60e5x` and `1.68e6x` separation at `18b`) [pcc:unverified].

## 5. Core Zero-Dep Lean 4 Formalization & Scope Limits

`lean/LangeWinterhofInterpBound.lean` proves `32` zero-dependency theorems (`0 sorry`, `lake build` clean, standard axioms only): abstract field integral-domain & polynomial evaluation algebra (Thms 1–7), Horner synthetic division, Remainder Theorem, and exact root-counting `roots_card_le_deg` over any field `K` (Thms 8–11), master rational-shift cleared-polynomial degree bound `deg <= max(a, b+1) * deg f`, omission-hit counting, Lange–Winterhof duplication-shift `4 * deg f >= M - 2s - 1`, and ECDH square-map `16 * deg f >= |Z|` bounds (Thms 12–20), additive-shift `(2,1)` & `(2,2)` bounds plus telescoping non-vanishing under `gcd(N, p) = 1` (Thms 21–24), bivariate normal-form reduction `g_0(x) + y g_1(x)` modulo `y^2 - C(x)`, uniqueness, symmetric constant `2 g_0 = N`, and norm degree bound (Thms 25–28), and adaptive `r`-tuple degree-`D` composition degree, `T = Omega(sqrt(N)/D)` GGM+algebraic query lower bound, and quadratic/linear interpolation dominance over Pollard `rho` (Thms 29–32) [pcc:unverified].

**Limits & Closure:** Empirical panels cover `10b..22b` prime-order curves and the implemented single-point/4-tuple polynomial families and solvers; combined with the formal Lean 4 theorems, this closes `LEAD-EXO-lange-winterhof-interpolation` as `closed_known` / `closed_obstructed` and resolves `LEAD-EXO-low-degree-algebraic-query-bound`'s `2^20..2^22` + adaptive-tuple audit with zero above-Weil escapes [pcc:unverified].
