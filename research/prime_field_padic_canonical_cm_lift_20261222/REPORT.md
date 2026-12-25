# PADIC-CANONICAL-CM-LIFT-20261222: `p`-adic Canonical Lifts & Small-`|D|` CM Hilbert `Q`-Lifts on Ordinary `E(F_p)`

**Experiment ID:** `PADIC-CANONICAL-CM-LIFT-20261222` (`EXP-PRIMEIC-PADICCMLIFT-001`)
**Branch:** `research/prime-padic-canonical-cm-lift-20261222`
**Measured Commit (clean tree):** `739b9841f094799027051f05e35e8485af8c0209` (`commit_dirty: false`)
**YAML Experiment Spec:** `research/prime_field_padic_canonical_cm_lift_20261222/experiment.yaml` (`schema: crypto.experiment/v1`)
**Benchrec Record:** `benchmarks/records/20261222T2355Z-prime-padic-canonical-cm-lift.json`

> **Provenance notice:** Every empirical number, ratio, slope, z-score, timing, and experimental finding in this report carries `[pcc:unverified]`. Zero `PCC-*` claim IDs are minted. Algebraic identities and torsor/height bounds are proved in zero-dependency core Lean 4 (`lean/PadicCmLift.lean`, `leanprover/lean4:v4.34.1`, `14` theorems, `0 sorry`).

## 1. Executive Summary

Earlier PR `#3272` (`CHAR0-XEDNI-HEIGHT-20261222`) showed that generic `3D` LLL congruence lifts of random prime-field curves suffer `O(p^{2/3})` coefficient height growth `[pcc:unverified]`. Here we tested **two genuinely structured non-random algebraic lifts** where endomorphism structure is preserved (`End(E_lift) == End(E)`):

1. **Part 1 — Serre-Tate `p`-adic Canonical Lift `E^can / (Z / p^3 Z)` & Blind Eigenlift Distinguisher (`p in {101, 257, 509, 1009}`):**
   - Positive controls passed `100%` `[pcc:unverified]`: planted coherent cyclic eigenlifts `(G_star, [x] G_star)` recovered `1600/1600` (`100.0%`) exact secrets mod `p^2` `[pcc:unverified]`; canonical `n`-torsion projections `P_tilde^can = [((p^2)^{-1} mod n) * p^2] P_tilde` vanished identically under the formal-group logarithm (`psi == 0 mod p^2` on `1600/1600` trials `[pcc:unverified]`); anomalous `n = p` Smart/Satoh blind coordinate lifts recovered `1600/1600` (`100.0%`) secrets `[pcc:unverified]` while `[p] P_tilde == O (mod p^2)` vanished `1600/1600` (`100.0%`) on `E_anom^can` `[pcc:unverified]`; and exhaustive torsor shifts at `p = 101` verified `101/101` residue bijection on `8/8` curves `[pcc:unverified]`.
   - Across `32,768` non-trivial blind trials (`x in [2, n - 2]`, `16` pooled `(p, rule)` cells `[pcc:unverified]`), **none** of the four blind coordinate-only canonical lift rules (`y_hensel`, `x_teichmuller`, `phi2_isogeny`, `min_padic_val`) leaked discrete-log information above the uniform `1 / p` `E^can[p](Z / p^2 Z)` torsor baseline: pooled Binomial `z`-scores stayed within `[-1.8049, +1.4920]` sigma (`max_pooled_sigma = 1.4920 <= 3.0` `[pcc:unverified]`), `0/16` cells triggered `F1` `[pcc:unverified]`, and permutation-corrected mutual information excess decayed to `<= 0.0029` bits at `p = 1009` (`max_abs_delta_mi_bits = 0.0701` bits at `p = 101` `[pcc:unverified]`).

2. **Part 2 — Small-`|D|` CM Hilbert-Class Canonical `Q`-Lift (`|D| in {7, 8, 11, 19, 43}`, `16–22` Bits):**
   - Using fixed class-number-`1` CM `Q`-models `E_D / Q` (`j in {-3375, 8000, -32768, -884736, -884736000}`), curve coefficient bit-height stayed **strictly constant (`slope = 0.000000` vs `log2 p` `[pcc:unverified]`)** at `5.81–19.24` bits across `16–22` bits `[pcc:unverified]`, completely eliminating generic LLL curve-height growth.
   - However, exact `E_D(Q)` rational multiples `[k] P_0` exhibited quadratic Néron-Tate naive height growth (`h(x([4] P_0)) = 4.97` to `63.46`, `canonical_h_hat_ln = 0.4248` to `3.8572` `[pcc:unverified]`), causing fixed `E_D(Q)` rational-box (`|u| <= 64, 1 <= v <= 4`) smoothness on `E_D(F_p)[n]` to decay at log-log slope **`-0.9995`** (`Theta(p^{-1})` `[pcc:unverified]`).
   - Both `cm_qlift_dlp` and matched `W = 16` `cyclefree_pollard_rho` verified `320/320` (`100.0%`) cold blind `[x]G == Q` solves `[pcc:unverified]` in `0.6973 s` total wall time `[pcc:unverified]`. At `20–22` bits, `cm_qlift_dlp` exceeded `cyclefree_pollard_rho` in **every** cell: `ops30` ratio ranged from `1.3210x` (`D = 7`, `20`-bit, cofactor `4` `[pcc:unverified]`) to **`3.8018x`** (`D = 43`, `22`-bit `[pcc:unverified]`), and wall-time ratio ranged from `1.4118x` to **`4.0415x`** `[pcc:unverified]` (`0/20` cells triggered `F2` `[pcc:unverified]`).

3. **Falsifier Verdict:** **`OBSTRUCTION_CONFIRMED`** (`falsifier_fired = false`, `falsifier_f1_fired = false`, `falsifier_f2_fired = false` `[pcc:unverified]`).

## 2. Part 1: `p`-adic Canonical Lift (`E^can / (Z / p^3 Z)`) & Torsor Distinguisher

### 2.1 Algebraic Mechanism & Methodological Notes
For ordinary prime-order `E / F_p` (`n = #E(F_p)` prime, `n != p`), `E^can(Z / p^3 Z) ~= (Z / n Z) (+) (Z / p^2 Z)`. Multiplying any lift `P_tilde` by `n` projects onto the formal group `E_1(p Z / p^3 Z)`, where `log_F(X : Y : Z) = -X / Y (mod p^3)` is exact (zero cubic term on short Weierstrass; quintic correction `O(p^5)`), giving the exact homomorphism `psi(P_tilde) = (1/p) log_F([n] P_tilde) in Z / p^2 Z`.
- **Canonical projection `0/0` barrier:** The unique `n`-torsion Frobenius eigenlift `P_tilde^can = [((p^2)^{-1} mod n) * p^2] P_tilde` IS computable in polynomial time, and satisfies `[x] G_tilde^can == Q_tilde^can (mod p^3)`, **but lies in `ker(psi)`** (`psi(G_tilde^can) = psi(Q_tilde^can) = 0`), yielding zero formal-group signal (`1600/1600` verified `[pcc:unverified]`).
- **Torsor invariance & `Hom(Z/nZ, Z/pZ) = 0`:** Across the `p` lifts `Q_tilde_k = Q_tilde_0 + k * T` (`T = (-p : 1 : 0)`), `psi(Q_tilde_k) == psi(Q_tilde_0) + k * n (mod p)`. When `n = p` (anomalous), `k * n == 0 (mod p)` so `psi` is lift-invariant (`1600/1600` Smart recovery `[pcc:unverified]`). When `n != p` are distinct primes, `n in (Z / p Z)^x` bijects the `p` lifts uniformly onto `Z / p Z`, and `Hom(Z / n Z, Z / p Z) = 0` forbids any base-independent coordinate section from acting homomorphically.
- **Documented implementation details:** (i) At `p = 509 == 4 (mod 5)`, prime order `n = p + 1 - t != 0 (mod 5)` implies `t != 0 (mod 5)` so `t^2 - 4p == t^2 - 1 in {0, 3} (mod 5)` never splits at `ell = 5`; the crater-cycle Newton lifter automatically uses the next split modular polynomial `Phi_7` at `p = 509` and `Phi_5` at `p in {101, 257, 1009}`. (ii) Blind trials sample non-trivial ECDLP secrets `x in [2, n - 2]`, excluding the degenerate `Q == G` (`x = 1`) identity where `f(Q) / f(G) == 1` holds trivially for any deterministic function `f`.

### 2.2 Pooled Blind Coordinate-Only Lift Results (`Stream A + Stream A'`)

| `p` | Blind Rule | `N_valid` | Hits `C` | Obs Rate | `1 / p` | `z_A` | `z_A'` | Pooled `sigma` | `Delta MI` (bits) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 101 | `y_hensel` | 2041 `[pcc:unverified]` | 22 `[pcc:unverified]` | 0.010779 `[pcc:unverified]` | 0.009901 | -0.9800 `[pcc:unverified]` | +1.5460 `[pcc:unverified]` | +0.4006 `[pcc:unverified]` | +0.070092 `[pcc:unverified]` |
| 101 | `x_teichmuller` | 2022 `[pcc:unverified]` | 24 `[pcc:unverified]` | 0.011869 `[pcc:unverified]` | 0.009901 | +2.2077 `[pcc:unverified]` | -0.9481 `[pcc:unverified]` | +0.8940 `[pcc:unverified]` | +0.033014 `[pcc:unverified]` |
| 101 | `phi2_isogeny` | 2021 `[pcc:unverified]` | 24 `[pcc:unverified]` | 0.011875 `[pcc:unverified]` | 0.009901 | +1.9027 `[pcc:unverified]` | -0.6356 `[pcc:unverified]` | +0.8964 `[pcc:unverified]` | +0.052338 `[pcc:unverified]` |
| 101 | `min_padic_val` | 2024 `[pcc:unverified]` | 12 `[pcc:unverified]` | 0.005929 `[pcc:unverified]` | 0.009901 | -1.2737 `[pcc:unverified]` | -1.2788 `[pcc:unverified]` | -1.8049 `[pcc:unverified]` | +0.019521 `[pcc:unverified]` |
| 257 | `y_hensel` | 2040 `[pcc:unverified]` | 8 `[pcc:unverified]` | 0.003922 `[pcc:unverified]` | 0.003891 | +0.5186 `[pcc:unverified]` | -0.4873 `[pcc:unverified]` | +0.0221 `[pcc:unverified]` | +0.012135 `[pcc:unverified]` |
| 257 | `x_teichmuller` | 2047 `[pcc:unverified]` | 5 `[pcc:unverified]` | 0.002443 `[pcc:unverified]` | 0.003891 | -1.4968 `[pcc:unverified]` | +0.0078 `[pcc:unverified]` | -1.0526 `[pcc:unverified]` | +0.021864 `[pcc:unverified]` |
| 257 | `phi2_isogeny` | 2045 `[pcc:unverified]` | 7 `[pcc:unverified]` | 0.003423 `[pcc:unverified]` | 0.003891 | +0.0117 `[pcc:unverified]` | -0.4924 `[pcc:unverified]` | -0.3400 `[pcc:unverified]` | +0.002565 `[pcc:unverified]` |
| 257 | `min_padic_val` | 2030 `[pcc:unverified]` | 7 `[pcc:unverified]` | 0.003448 `[pcc:unverified]` | 0.003891 | -0.4752 `[pcc:unverified]` | +0.0216 `[pcc:unverified]` | -0.3204 `[pcc:unverified]` | +0.011581 `[pcc:unverified]` |
| 509 | `y_hensel` | 2047 `[pcc:unverified]` | 3 `[pcc:unverified]` | 0.001466 `[pcc:unverified]` | 0.001965 | +0.6974 `[pcc:unverified]` | -1.4191 `[pcc:unverified]` | -0.5099 `[pcc:unverified]` | +0.003908 `[pcc:unverified]` |
| 509 | `x_teichmuller` | 2042 `[pcc:unverified]` | 4 `[pcc:unverified]` | 0.001959 `[pcc:unverified]` | 0.001965 | -0.7109 `[pcc:unverified]` | +0.7026 `[pcc:unverified]` | -0.0059 `[pcc:unverified]` | +0.002938 `[pcc:unverified]` |
| 509 | `phi2_isogeny` | 2043 `[pcc:unverified]` | 7 `[pcc:unverified]` | 0.003426 `[pcc:unverified]` | 0.001965 | -0.7120 `[pcc:unverified]` | +2.8229 `[pcc:unverified]` | +1.4920 `[pcc:unverified]` | +0.001958 `[pcc:unverified]` |
| 509 | `min_padic_val` | 2047 `[pcc:unverified]` | 6 `[pcc:unverified]` | 0.002931 `[pcc:unverified]` | 0.001965 | +2.8146 `[pcc:unverified]` | -1.4191 `[pcc:unverified]` | +0.9875 `[pcc:unverified]` | +0.000977 `[pcc:unverified]` |
| 1009 | `y_hensel` | 2044 `[pcc:unverified]` | 2 `[pcc:unverified]` | 0.000978 `[pcc:unverified]` | 0.000991 | -1.0064 `[pcc:unverified]` | +0.9798 `[pcc:unverified]` | -0.0181 `[pcc:unverified]` | +0.001957 `[pcc:unverified]` |
| 1009 | `x_teichmuller` | 2047 `[pcc:unverified]` | 0 `[pcc:unverified]` | 0.000000 `[pcc:unverified]` | 0.000991 | -1.0074 `[pcc:unverified]` | -1.0079 `[pcc:unverified]` | -1.4250 `[pcc:unverified]` | +0.000977 `[pcc:unverified]` |
| 1009 | `phi2_isogeny` | 2046 `[pcc:unverified]` | 2 `[pcc:unverified]` | 0.000978 `[pcc:unverified]` | 0.000991 | +0.9784 `[pcc:unverified]` | -1.0069 `[pcc:unverified]` | -0.0195 `[pcc:unverified]` | +0.002933 `[pcc:unverified]` |
| 1009 | `min_padic_val` | 2046 `[pcc:unverified]` | 2 `[pcc:unverified]` | 0.000978 `[pcc:unverified]` | 0.000991 | -1.0079 `[pcc:unverified]` | +0.9813 `[pcc:unverified]` | -0.0195 `[pcc:unverified]` | +0.000000 `[pcc:unverified]` |

## 3. Part 2: Small-`|D|` CM Hilbert-Class Canonical `Q`-Lift vs `cyclefree_pollard_rho`

### 3.1 `O(1)` Curve Height vs Quadratic `E_D(Q)` Point-Height Growth

| `|D|` | `j(E_D)` | Fixed `E_D / Q` | Curve Bits | Min Cof | `h(x(P_0))` | `h(x([2]P_0))` | `h(x([3]P_0))` | `h(x([4]P_0))` | `h_hat_x(P_0)` |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 7 | -3375 | `y^2 = x^3 - 35x + 98` | 6.61 `[pcc:unverified]` | 4 | 0.000 `[pcc:unverified]` | 0.693 `[pcc:unverified]` | 5.263 `[pcc:unverified]` | 4.970 `[pcc:unverified]` | 0.4248 `[pcc:unverified]` |
| 8 | 8000 | `y^2 = x^3 - 30x + 56` | 5.81 `[pcc:unverified]` | 2 | 1.609 `[pcc:unverified]` | 4.174 `[pcc:unverified]` | 8.885 `[pcc:unverified]` | 16.825 `[pcc:unverified]` | 1.0552 `[pcc:unverified]` |
| 11 | -32768 | `y^2 = x^3 - 264x + 1694` | 10.73 `[pcc:unverified]` | 1 | 2.398 `[pcc:unverified]` | 1.946 `[pcc:unverified]` | 8.303 `[pcc:unverified]` | 17.007 `[pcc:unverified]` | 1.0148 `[pcc:unverified]` |
| 19 | -884736 | `y^2 = x^3 - 152x + 722` | 9.50 `[pcc:unverified]` | 1 | 1.946 `[pcc:unverified]` | 3.434 `[pcc:unverified]` | 10.196 `[pcc:unverified]` | 16.950 `[pcc:unverified]` | 1.0611 `[pcc:unverified]` |
| 43 | -884736000 | `y^2 = x^3 - 13760x + 621264` | 19.24 `[pcc:unverified]` | 1 | 3.714 `[pcc:unverified]` | 17.361 `[pcc:unverified]` | 37.122 `[pcc:unverified]` | 63.459 `[pcc:unverified]` | 3.8572 `[pcc:unverified]` |

### 3.2 Cold Blind DLP `ops30` & Wall Time Across `16–22` Bits (`16/16` Verified `[x]G == Q` per Cell `[pcc:unverified]`)

| `|D|` | Bits | `p` | `n` | `Q`-Box Smooth | Req `sqrt(n)` `h` | `cm_qlift` `ops30` | `rho` `ops30` | `ops30` Ratio | `cm` Wall (us) | `rho` Wall (us) | Wall Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 16 | 37489 | 9277 | 2.16e-4 `[pcc:unverified]` | 985 `[pcc:unverified]` | 57110 `[pcc:unverified]` | 59973 `[pcc:unverified]` | 0.952x `[pcc:unverified]` | 140.5 `[pcc:unverified]` | 149.3 `[pcc:unverified]` | 0.942x `[pcc:unverified]` |
| 7 | 18 | 151573 | 37699 | 5.31e-5 `[pcc:unverified]` | 4003 `[pcc:unverified]` | 72355 `[pcc:unverified]` | 71204 `[pcc:unverified]` | 1.016x `[pcc:unverified]` | 204.7 `[pcc:unverified]` | 191.7 `[pcc:unverified]` | 1.067x `[pcc:unverified]` |
| 7 | 20 | 600877 | 150607 | 1.33e-5 `[pcc:unverified]` | 15993 `[pcc:unverified]` | 110879 `[pcc:unverified]` | 83933 `[pcc:unverified]` | 1.321x `[pcc:unverified]` | 344.0 `[pcc:unverified]` | 243.7 `[pcc:unverified]` | 1.412x `[pcc:unverified]` |
| 7 | 22 | 2381101 | 596047 | 3.36e-6 `[pcc:unverified]` | 63294 `[pcc:unverified]` | 200139 `[pcc:unverified]` | 100673 `[pcc:unverified]` | 1.988x `[pcc:unverified]` | 685.6 `[pcc:unverified]` | 325.2 `[pcc:unverified]` | 2.108x `[pcc:unverified]` |
| 8 | 16 | 41227 | 20411 | 0.00 `[pcc:unverified]` | 5384 `[pcc:unverified]` | 61813 `[pcc:unverified]` | 65559 `[pcc:unverified]` | 0.943x `[pcc:unverified]` | 162.3 `[pcc:unverified]` | 163.7 `[pcc:unverified]` | 0.992x `[pcc:unverified]` |
| 8 | 18 | 218107 | 108587 | 0.00 `[pcc:unverified]` | 28645 `[pcc:unverified]` | 100845 `[pcc:unverified]` | 80211 `[pcc:unverified]` | 1.257x `[pcc:unverified]` | 292.9 `[pcc:unverified]` | 218.5 `[pcc:unverified]` | 1.340x `[pcc:unverified]` |
| 8 | 20 | 537307 | 269387 | 0.00 `[pcc:unverified]` | 71063 `[pcc:unverified]` | 140094 `[pcc:unverified]` | 90095 `[pcc:unverified]` | 1.555x `[pcc:unverified]` | 431.3 `[pcc:unverified]` | 259.2 `[pcc:unverified]` | 1.664x `[pcc:unverified]` |
| 8 | 22 | 2181547 | 1092251 | 0.00 `[pcc:unverified]` | 288129 `[pcc:unverified]` | 280591 `[pcc:unverified]` | 103795 `[pcc:unverified]` | 2.703x `[pcc:unverified]` | 913.0 `[pcc:unverified]` | 316.5 `[pcc:unverified]` | 2.884x `[pcc:unverified]` |
| 11 | 16 | 63277 | 63781 | 3.14e-5 `[pcc:unverified]` | 16181 `[pcc:unverified]` | 84129 `[pcc:unverified]` | 76008 `[pcc:unverified]` | 1.107x `[pcc:unverified]` | 230.2 `[pcc:unverified]` | 194.7 `[pcc:unverified]` | 1.182x `[pcc:unverified]` |
| 11 | 18 | 131431 | 132157 | 1.51e-5 `[pcc:unverified]` | 33528 `[pcc:unverified]` | 105914 `[pcc:unverified]` | 82164 `[pcc:unverified]` | 1.289x `[pcc:unverified]` | 312.8 `[pcc:unverified]` | 220.3 `[pcc:unverified]` | 1.420x `[pcc:unverified]` |
| 11 | 20 | 709831 | 711517 | 2.81e-6 `[pcc:unverified]` | 180508 `[pcc:unverified]` | 219151 `[pcc:unverified]` | 98849 `[pcc:unverified]` | 2.217x `[pcc:unverified]` | 694.6 `[pcc:unverified]` | 281.1 `[pcc:unverified]` | 2.471x `[pcc:unverified]` |
| 11 | 22 | 2444557 | 2441431 | 8.19e-7 `[pcc:unverified]` | 619378 `[pcc:unverified]` | 385159 `[pcc:unverified]` | 116744 `[pcc:unverified]` | 3.299x `[pcc:unverified]` | 1308.6 `[pcc:unverified]` | 366.8 `[pcc:unverified]` | 3.568x `[pcc:unverified]` |
| 19 | 16 | 33247 | 33601 | 5.95e-5 `[pcc:unverified]` | 8914 `[pcc:unverified]` | 68738 `[pcc:unverified]` | 69969 `[pcc:unverified]` | 0.982x `[pcc:unverified]` | 179.6 `[pcc:unverified]` | 169.2 `[pcc:unverified]` | 1.062x `[pcc:unverified]` |
| 19 | 18 | 191791 | 192667 | 1.04e-5 `[pcc:unverified]` | 51111 `[pcc:unverified]` | 117398 `[pcc:unverified]` | 84602 `[pcc:unverified]` | 1.388x `[pcc:unverified]` | 338.4 `[pcc:unverified]` | 226.8 `[pcc:unverified]` | 1.492x `[pcc:unverified]` |
| 19 | 20 | 679843 | 681493 | 2.93e-6 `[pcc:unverified]` | 180786 `[pcc:unverified]` | 204591 `[pcc:unverified]` | 99163 `[pcc:unverified]` | 2.063x `[pcc:unverified]` | 645.7 `[pcc:unverified]` | 284.6 `[pcc:unverified]` | 2.269x `[pcc:unverified]` |
| 19 | 22 | 2376607 | 2379691 | 8.40e-7 `[pcc:unverified]` | 631284 `[pcc:unverified]` | 392874 `[pcc:unverified]` | 113784 `[pcc:unverified]` | 3.453x `[pcc:unverified]` | 1328.2 `[pcc:unverified]` | 356.2 `[pcc:unverified]` | 3.729x `[pcc:unverified]` |
| 43 | 16 | 33403 | 33769 | 0.00 `[pcc:unverified]` | 32564 `[pcc:unverified]` | 68765 `[pcc:unverified]` | 71231 `[pcc:unverified]` | 0.965x `[pcc:unverified]` | 182.0 `[pcc:unverified]` | 177.2 `[pcc:unverified]` | 1.027x `[pcc:unverified]` |
| 43 | 18 | 183709 | 184567 | 0.00 `[pcc:unverified]` | 177979 `[pcc:unverified]` | 119245 `[pcc:unverified]` | 84240 `[pcc:unverified]` | 1.416x `[pcc:unverified]` | 340.1 `[pcc:unverified]` | 224.8 `[pcc:unverified]` | 1.513x `[pcc:unverified]` |
| 43 | 20 | 584557 | 586087 | 0.00 `[pcc:unverified]` | 565167 `[pcc:unverified]` | 192517 `[pcc:unverified]` | 99372 `[pcc:unverified]` | 1.937x `[pcc:unverified]` | 593.8 `[pcc:unverified]` | 285.3 `[pcc:unverified]` | 2.081x `[pcc:unverified]` |
| 43 | 22 | 2824177 | 2820817 | 0.00 `[pcc:unverified]` | 2720130 `[pcc:unverified]` | 465664 `[pcc:unverified]` | 122484 `[pcc:unverified]` | 3.802x `[pcc:unverified]` | 1591.1 `[pcc:unverified]` | 393.7 `[pcc:unverified]` | 4.042x `[pcc:unverified]` |

## 4. Formal Lean 4 Verification (`lean/PadicCmLift.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, zero Mathlib, `0 sorry`, standard `[propext]` / `[propext, Quot.sound]` axioms only) proves `14` theorems (`3` modular lemmas + `11` main theorems) `[pcc:unverified]`:
- `torsor_psi_surjective`, `torsor_psi_injective`, `torsor_ratio_surjective`, `torsor_ratio_injective`: when `psi(T)` and `psi(G)` are units mod `p` (`n != p`), `((psi_0 + k * psi_T) * psi_G^{-1}) mod p` is an exact bijection from `{0, ..., p-1}` onto `{0, ..., p-1}`, forcing uniform `1 / p` collision probability across the `p`-torsion torsor.
- `anomalous_psi_invariant` & `planted_coherent_lift_recovers`: formalizes `n = p` lift invariance (`psi_T % p = 0`) vs planted cyclic recovery mod `p^2`.
- `no_nonzero_hom_coprime_orders`: `u * n + v * p = 1` and `(n * c) % p = 0` imply `(k * c) % p = 0` (`Hom(Z/nZ, Z/pZ) = 0`).
- `cm_models_j_invariant_and_o1_height`, `cm_d8_even_trace_obstruction`, `cm_d7_even_trace_and_full_2torsion`, `cm_canonical_height_quadratic_barrier`: certifies `O(1)` curve heights (`< 2^20`), exact Hilbert `j`-invariants, structural `2 | (p + 1 - t)` cofactors on `D in {7, 8}`, and quadratic canonical point-height growth `M^2 * h_0`.

## 5. Conclusions

1. **Serre-Tate `p`-adic canonical lifting (`End(E^can) == End(E)`) does not leak discrete logs from blind coordinates:** the unique canonical eigenlift `P_tilde^can` vanishes identically in the formal group (`psi = 0`), while every coordinate-only section into `E^can(Z / p^3 Z)` is randomized across `Z / p Z` by `E^can[p]` torsor invariance (`max_pooled_sigma = 1.4920` `[pcc:unverified]`).
2. **Eliminating curve-height blowup via small-`|D|` CM Hilbert `Q`-lifts (`slope = 0.000` `[pcc:unverified]`) does not escape quadratic point-height growth:** `E_D(Q)` point heights grow as `k^2 * h_hat(P_0)`, collapsing `Q`-box smoothness as `p^{-0.9995}` `[pcc:unverified]` and leaving cold blind `cm_qlift_dlp` `1.32x–3.80x` slower in `ops30` (`1.41x–4.04x` slower in wall time) than `O(1)`-memory `cyclefree_pollard_rho` across `20–22` bits `[pcc:unverified]`.
