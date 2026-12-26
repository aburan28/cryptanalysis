# Bilinear Riemann-Roch Section F4 Wall & Exact p-adic Height / Coleman / Cartier Audit (`BILINEAR-SECTION-AND-PADIC-COHOMOLOGY-20261221`)

> **Executive Verdict — Pre-registered Falsifier NOT Triggered (`falsifier_fired = false`) [pcc:unverified]:** Across `480` paired `msolve 0.11.0` (`-v 2 -t 1`) Gröbner basis runs (`m in {3, 4}`, `B in {7, 13, 19, 25}`) and `20` prime-order ordinary non-anomalous curves `E / F_p` (`6,554` group points lifted to `Z / p^8 Z` and `Z / p^15 Z`, plus a Smart anomalous `N = p = 257` positive control), all five remaining records from Mythos `PR #3183` (`IDEA-20261109-b43920`, `LEAD-ICP-shared-coefficient-membership`, `IDEA-20261109-65e19e`, `IDEA-20261109-e2592b`, and `IDEA-20261109-0b50ea`) close as **refuted dead ends** for sub-exponential prime-field ECDLP [pcc:unverified]. Neither keeping `L((m+1)O)` Riemann-Roch section coefficients unexpanded (`bilinear_section`) nor sharing the Mumford norm divisor circuit (`shared_norm_circuit`) lowers the `msolve` F4 log-column growth slope in `B` (`+79.84%` and `+5.57%` on `m = 3`; `+29.56%` for `shared_norm_circuit` on `m = 4` vs `det_semaev`) [pcc:unverified]. On all `20 / 20` ordinary curves (`N != p`), canonical `p`-adic heights vanish identically on `N`-torsion lifts (`6,554 / 6,554` equal `0 mod p^5`, `0.0000` bits of discrete-log signal), Kedlaya–Monsky–Washnitzer Coleman integrals satisfy `int_O^{tilde(P)} (x dx / y) = -2 c_nat(tilde(P)) (mod p^4)` (`320 / 320`), and the `F_p` third-kind Cartier defect satisfies `delta(P) = -N · c_nat(P) (mod p)` (`6,554 / 6,554`) with maximal odd Lagrange interpolation degree `N - 2` on `20 / 20` curves (whereas the Smart anomalous `N = p = 257` control collapses to `deg = 1` and recovers `256 / 256` DLPs) [pcc:unverified].

---

## 1. Scientific Scope & Closed Records

This preregistered study (`PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json` frozen in Commit 1 `5a10aef035`) executes an exact standalone zero-dependency Rust + Lean 4 + Otto audit closing five prime-field records from Mythos `PR #3183` [pcc:unverified]:

| Record ID | Proposed Mechanism | Primary Measured Outcome | Status |
| :--- | :--- | :--- | :--- |
| `IDEA-20261109-b43920` | Keep `L((m+1)O)` section coefficients `c_j` as explicit bilinear unknowns (`c_0 + c_1 x_i + c_2 y_i + ... = 0`) instead of expanding `det M_m = S_m` [pcc:unverified] | Inflates variable count from `m` to `3m`, exploding `m = 3` F4 `d ln(C_max)/dB` slope from `0.1481` to `0.2663` (`+79.84%`) and hitting `3 GiB / 20s` at `m = 3, B >= 19` (`776k` peak cols) and `m = 4, B >= 13` [pcc:unverified] | **CLOSED / REFUTED** [pcc:unverified] |
| `LEAD-ICP-shared-coefficient-membership` | Share Mumford norm circuit `A(X)^2 - B(X)^2 f(X) = (X - x_R) U(X)` in symmetric coordinates `e_1..e_m` with `(X^B - 1) mod U(X) = 0` [pcc:unverified] | Divides out fixed `S_m` permutation symmetry (`2.34x`–`17.92x` smaller matrices at `B = 7`), but `D_wall = B + 1` (`slope = 1.0000`) and `d ln(C_max)/dB` is `+5.57%` (`m = 3`) and `+29.56%` (`m = 4`) above `det_semaev` [pcc:unverified] | **CLOSED / REFUTED** [pcc:unverified] |
| `IDEA-20261109-65e19e` | Quasi-quadratic `p`-adic height / Ward elliptic divisibility sequence (EDS) periodicity ratio `b_R` on Hensel torsion lifts mod `p^7` [pcc:unverified] | `Lambda(tilde(Q)) = 0 (mod p^5)` on `6,554 / 6,554` canonical lifts (`0.0000` bits); Ward EDS discrepancy equals `log_p(psi_k)` (`640 / 640`), with `F_p` Lagrange degree `N - 3` on `20 / 20` curves [pcc:unverified] | **CLOSED / REFUTED** [pcc:unverified] |
| `IDEA-20261109-e2592b` | Greenberg `E^nat(Z_p)` torsion cocycle `c_nat(P)` vs formal Coleman integral `int_O^{tilde(P)} (x dx / y)` [pcc:unverified] | `int_O^{tilde(P)} (x dx / y) = -2 c_nat(tilde(P)) (mod p^4)` on `320 / 320` lifts; computable in `O(log N)` ops from `P` alone; `F_p` interpolation degree `N - 2` on `20 / 20` curves [pcc:unverified] | **CLOSED / REFUTED** [pcc:unverified] |
| `IDEA-20261109-0b50ea` | Algebraic third-kind Cartier defect `C(omega_P) - omega_P = delta(P) dx / (2 y)` over `F_p` [pcc:unverified] | `delta(P) = -N · c_nat(P) (mod p)` on `6,554 / 6,554` curve points; `deg = N - 2` and `MI < 99%` permutation null on `20 / 20` ordinary curves vs `deg = 1` on Smart anomalous `N = p` control [pcc:unverified] | **CLOSED / REFUTED** [pcc:unverified] |

---

## 2. Part A — Bilinear Riemann-Roch Section & Shared Mumford-Norm F4 Wall

### 2.1 Algebraic Equivalence & Degenerate-Branch Elimination

On a short Weierstrass curve `E : y^2 = f(x) = x^3 + a x + b` over `F_p` (`p = 1 mod B`, `p >= 103`, prime `#E(F_p) = N`), `(X^B - 1) mod U(X) = 0` in `shared_norm_circuit` forces the `m` roots of `U(X) = X^m + e_1 X^{m-1} + ... + e_m` to be **pairwise-distinct** elements of `mu_B` because `X^B - 1` is separable over `F_p` [pcc:unverified]. By contrast, raw `x_i^B - 1 = 0` in `bilinear_section` would otherwise admit duplicate-point (`(x_1, y_1) = (x_2, y_2)`) rank-deficient subspaces where `m` linear conditions fail to pin the `(m+1)`-dimensional space `L((m+1)O)` without imposing contact derivatives [pcc:unverified]. Coupling `det_semaev` and `bilinear_section` with the zero-extra-variable pairwise cyclotomic quotient `Phi_B(x_i, x_j) = sum_{r=0}^{B-1} x_i^r x_j^{B-1-r} = 0` (`1 <= i < j <= m`) enforces exact distinct-`mu_B` domain parity across all three arms [pcc:unverified]:

- **Algebraic witness & `msolve` oracle agreement:** `240 / 240` planted decomposable witnesses (`80` targets × `3` arms) evaluate identically to `0 mod p` on every equation of all three polynomial systems, `334 / 334` (`100.0%`) completed `msolve 0.11.0` (`-v 2 -t 1`, `20s / 3 GiB` cap) runs agree with the independent curve subset-sum oracle, and `60 / 60` targets where all three arms finish exhibit `100.0%` three-way SAT/UNSAT unanimity [pcc:unverified].

### 2.2 Measured `msolve 0.11.0` F4 Scaling Across `m in {3, 4}` and `B in {7, 13, 19, 25}`

| Cell `(m, B)` | Calibration `(p, b, N)` | Arm | `(n_vars, n_eqs)` | Done / 20 | SAT / UNSAT | Mean `D_wall` | Mean F4 `C_max` | Peak F4 `C_max` | Median Wall |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `(3, 7)` | `(211, 77, 199)` | `det_semaev` | `(3, 7)` | `20 / 20` | `10 / 10` | `24.80` | `372.0` | `372` | `35.5 ms` [pcc:unverified] |
| `(3, 7)` | `(211, 77, 199)` | `bilinear_section` | `(9, 13)` | `20 / 20` | `10 / 10` | `10.00` | `5,583.9` | `5,584` | `81.3 ms` [pcc:unverified] |
| `(3, 7)` | `(211, 77, 199)` | `shared_norm_circuit` | `(6, 8)` | `20 / 20` | `10 / 10` | `8.00` | `159.0` | `159` | `30.8 ms` [pcc:unverified] |
| `(3, 13)` | `(157, 35, 179)` | `det_semaev` | `(3, 7)` | `20 / 20` | `10 / 10` | `21.00` | `1,367.2` | `1,368` | `65.8 ms` [pcc:unverified] |
| `(3, 13)` | `(157, 35, 179)` | `bilinear_section` | `(9, 13)` | `20 / 20` | `10 / 10` | `13.00` | `81,111.6` | `140,993` | `1,754.4 ms` [pcc:unverified] |
| `(3, 13)` | `(157, 35, 179)` | `shared_norm_circuit` | `(6, 8)` | `20 / 20` | `10 / 10` | `14.00` | `589.0` | `589` | `40.8 ms` [pcc:unverified] |
| `(3, 19)` | `(191, 15, 179)` | `det_semaev` | `(3, 7)` | `20 / 20` | `10 / 10` | `27.00` | `3,040.8` | `3,043` | `177.1 ms` [pcc:unverified] |
| `(3, 19)` | `(191, 15, 179)` | `bilinear_section` | `(9, 13)` | `0 / 20` (cap) | `—` | `18.00` (cap) | `373,848.3` | `375,002` | `20,036.0 ms` [pcc:unverified] |
| `(3, 19)` | `(191, 15, 179)` | `shared_norm_circuit` | `(6, 8)` | `20 / 20` | `10 / 10` | `20.00` | `1,406.0` | `1,406` | `50.8 ms` [pcc:unverified] |
| `(3, 25)` | `(151, 100, 163)` | `det_semaev` | `(3, 7)` | `20 / 20` | `10 / 10` | `33.00` | `5,509.0` | `5,509` | `561.4 ms` [pcc:unverified] |
| `(3, 25)` | `(151, 100, 163)` | `bilinear_section` | `(9, 13)` | `0 / 20` (cap) | `—` | `24.00` (cap) | `690,147.8` | `776,305` | `20,047.2 ms` [pcc:unverified] |
| `(3, 25)` | `(151, 100, 163)` | `shared_norm_circuit` | `(6, 8)` | `20 / 20` | `10 / 10` | `26.00` | `2,712.0` | `2,712` | `81.1 ms` [pcc:unverified] |
| `(4, 7)` | `(211, 77, 199)` | `det_semaev` | `(4, 11)` | `20 / 20` | `10 / 10` | `32.00` | `8,944.0` | `8,946` | `87.2 ms` [pcc:unverified] |
| `(4, 7)` | `(211, 77, 199)` | `bilinear_section` | `(12, 19)` | `20 / 20` | `10 / 10` | `10.00` | `49,376.7` | `49,377` | `4,613.8 ms` [pcc:unverified] |
| `(4, 7)` | `(211, 77, 199)` | `shared_norm_circuit` | `(8, 10)` | `20 / 20` | `10 / 10` | `8.00` | `499.0` | `499` | `66.7 ms` [pcc:unverified] |
| `(4, 13)` | `(157, 35, 179)` | `det_semaev` | `(4, 11)` | `20 / 20` | `10 / 10` | `34.00` | `42,549.2` | `42,610` | `3,773.4 ms` [pcc:unverified] |
| `(4, 13)` | `(157, 35, 179)` | `bilinear_section` | `(12, 19)` | `0 / 20` (cap) | `—` | `13.00` (cap) | `360,267.3` | `668,765` | `20,059.6 ms` [pcc:unverified] |
| `(4, 13)` | `(157, 35, 179)` | `shared_norm_circuit` | `(8, 10)` | `20 / 20` | `10 / 10` | `14.00` | `3,714.2` | `3,718` | `233.4 ms` [pcc:unverified] |
| `(4, 19)` | `(191, 15, 179)` | `det_semaev` | `(4, 11)` | `0 / 20` (cap) | `—` | `42.00` (cap) | `114,897.1` | `117,271` | `20,077.0 ms` [pcc:unverified] |
| `(4, 19)` | `(191, 15, 179)` | `bilinear_section` | `(12, 19)` | `0 / 20` (cap) | `—` | `15.55` (cap) | `460,092.8` | `516,936` | `20,082.8 ms` [pcc:unverified] |
| `(4, 19)` | `(191, 15, 179)` | `shared_norm_circuit` | `(8, 10)` | `20 / 20` | `10 / 10` | `20.00` | `12,448.9` | `12,519` | `2,008.3 ms` [pcc:unverified] |
| `(4, 25)` | `(151, 100, 163)` | `det_semaev` | `(4, 11)` | `0 / 20` (cap) | `—` | `48.00` (cap) | `204,190.3` | `220,210` | `20,043.0 ms` [pcc:unverified] |
| `(4, 25)` | `(151, 100, 163)` | `bilinear_section` | `(12, 19)` | `0 / 20` (cap) | `—` | `15.30` (cap) | `428,133.2` | `516,936` | `20,109.7 ms` [pcc:unverified] |
| `(4, 25)` | `(151, 100, 163)` | `shared_norm_circuit` | `(8, 10)` | `14 / 20` | `6 / 8` | `26.00` | `29,470.7` | `29,494` | `16,568.8 ms` [pcc:unverified] |

**Structural Mechanism of the Part A Wall [pcc:unverified]:**
1. **Unexpanded bilinear sections (`IDEA-20261109-b43920`) blow up Macaulay dimension [pcc:unverified]:** Keeping `c_j` and `y_i` explicit lowers input polynomial degree from `2^{m-1}` (`8` or `32`) to `3` (plus `B` for `x_i^B - 1`), yet triples the ambient ring dimension from `m` to `3m` (`9` variables at `m = 3`, `12` at `m = 4`), causing `binom(n_vars + D, D)` to explode (`5,584 -> 81,112 -> 373,848 -> 690,148` mean columns on `m = 3`, OLS log-column slope `0.266318/B` vs `0.148085/B` for `det_semaev`, `+79.84%`) [pcc:unverified].
2. **Shared Mumford norm (`LEAD-ICP-shared-coefficient-membership`) quotients `S_m` symmetry only [pcc:unverified]:** Working in `(e_1..e_m, c_0..c_{m-1})` quotiented by `S_m` reduces absolute column counts by a fixed `m`-dependent constant (`2.03x`–`2.34x` on `m = 3`, `11.4x`–`17.9x` on `m = 4`), but the `m` remainder equations of `(X^B - 1) mod U(X) = 0` have weighted degree `B` (`O(B - m + 1)` ordinary degree in `e_1`), forcing `D_wall = B + 1` identically across all eight cells (`8, 14, 20, 26`, slope `1.000000/B`) and OLS log-column slopes `0.156330/B` (`m = 3`, `+5.57%` vs `det_semaev`) and `0.224085/B` (`m = 4`, `+29.56%` vs `det_semaev`) [pcc:unverified]. For context, matched 32-partition negation-map Pollard rho on the same calibration curves requires `45.75..56.69` mean group operations (`134.50..165.81` `F_p` multiplications) per discrete log [pcc:unverified].

---

## 3. Part B — Zero-Sage Exact `p`-adic Height, Coleman Integral & Cartier Defect Audit

Across `20` prime-order ordinary non-anomalous curves `E / F_p` (`10` generic `y^2 = x^3 + 3 x + b`, `p in [257, 311]`, `N in [239, 281]`; `10` special `j = 0` `y^2 = x^3 + b`, `p in [283, 571]`, `N in [277, 541]`, all satisfying `N != p`), our standalone Rust arithmetic over `Z / p^8 Z` (`u128`, complete Renes–Costello–Batina projective law) and `Z / p^15 Z` (`U256`, Kedlaya–Monsky–Washnitzer Frobenius lift) established four exact cohomological results [pcc:unverified]:

1. **Canonical `p`-adic Height Vanishing & Ward EDS Obstruction (`IDEA-20261109-65e19e`) [pcc:unverified]:**
   - Every non-identity point `Q in E(F_p)` admits a unique Hensel canonical `N`-torsion lift `tilde(Q) = Q_0 - [N^{-1} mod p^8]([N] Q_0) in E(Z / p^8 Z)` satisfying `[N] tilde(Q) = O (mod p^8)` [pcc:unverified].
   - On `640 / 640` (`100.0%`) tested `(P_0, k)` pairs across the `20` curves, the quadratic formal-group `p`-adic height `Lambda(R_0) = (log_{E_hat}([N] R_0) / N)^2` satisfies exact quadratic scaling `Lambda([k] P_0) = k^2 · Lambda(P_0) (mod p^5)`, and on `6,554 / 6,554` (`100.0%`) canonical torsion lifts `Lambda(tilde(Q)) = 0 (mod p^5)` identically, carrying **`0.0000` bits** of discrete-log signal [pcc:unverified].
   - On arbitrary non-canonical lifts `Q_0`, `Lambda(Q_0)` equals `Lambda(Q_0 - tilde(Q))`, computable in `O(log N)` coordinate operations from `Q` alone without secret `k`, and its mod-`p` residue has exact even Lagrange degree `N - 3` on `20 / 20` curves [pcc:unverified].
   - Evaluating Ward's EDS ratio `b_R^2 = -psi_{N+1}(tilde(R)) / psi_{N-1}(tilde(R))` and quasi-height `lambda_EDS(tilde(R)) = -log_p(b_R^2) / (4 N)` confirms on `640 / 640` (`100.0%`) pairs the exact division-polynomial discrepancy `lambda_EDS([k] tilde(P)) - k^2 · lambda_EDS(tilde(P)) = log_p(psi_k(tilde(P))) (mod p^5)`, whose mod-`p` residue likewise has maximal even degree `N - 3` on `20 / 20` curves [pcc:unverified].
2. **`E^nat(Z_p)` Torsion Coordinate vs Kedlaya–Coleman Integral (`IDEA-20261109-e2592b`) [pcc:unverified]:**
   - On `20 / 20` curves, the `2 × 2` Kedlaya–Monsky–Washnitzer Frobenius matrix `F` on `{dx / (2y), x dx / (2y)}` satisfies `Tr(F) = p + 1 - N (mod p^4)` and `det(F) = p (mod p^4)` [pcc:unverified].
   - On `320 / 320` (`100.0%`) evaluated torsion lifts (`16` scalars per curve), `int_O^{tilde(P)} dx / (2y) = 0 (mod p^4)` and **`int_O^{tilde(P)} (x dx / y) = -2 · c_nat(tilde(P)) (mod p^4)`**, confirming exact algebraic redundancy between Coleman integration of `x dx / y` and the `O(log N)` coordinate cocycle `c_nat(P) = (log_{E_hat}([N] P_0) / p) mod p^7` [pcc:unverified]. Over `F_p`, `k -> c_nat([k]G) mod p` achieves maximal odd Lagrange degree `N - 2` on `20 / 20` curves [pcc:unverified].
3. **`F_p` Third-Kind Cartier Defect (`IDEA-20261109-0b50ea`) vs Anomalous `N = p` Control [pcc:unverified]:**
   - Across all `6,554 / 6,554` (`100.0%`) non-identity points of the `20` ordinary curves, the exact `F_p` Cartier defect `C(omega_P) - omega_P = delta(P) dx / (2y)` satisfies **`delta(P) = -N · c_nat(P) (mod p)`** identically [pcc:unverified].
   - On `20 / 20` ordinary curves (`N != p`), `k -> delta([k]G)` has exact Lagrange interpolation degree **`N - 2`** (`deg / N in [0.987448, 0.996303]`, strictly `>= N - 3`), and empirical mutual information `I(K; delta([K]G))` (`0.0450..0.1610` bits) lies strictly below the 99th-percentile permutation null (`0.1048..0.2662` bits) on `20 / 20` curves [pcc:unverified].
   - Conversely, on the **Smart anomalous positive control** (`p = N = 257`, `y^2 = x^3 + x + 99`), `k -> delta([k]G)` collapses to linear **`deg = 1`** over `F_{257}`, recovering `256 / 256` (`100.0%`) discrete logarithms in `O(1)` inversions [pcc:unverified].

| Family (`10` curves each) | `p` Range | `#E = N` Range | `Lambda(tilde(Q)) = 0` | Coleman `= -2 c_nat` | `delta = -N c_nat` | `deg(Lambda_0), deg(EDS)` | `deg(c_nat), deg(delta)` | `MI < p99` Null |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Generic (`a = 3`, `N != p`) | `257..311` | `239..281` | `2,630 / 2,630` | `160 / 160` | `2,630 / 2,630` | `N - 3` (`10 / 10`) | `N - 2` (`10 / 10`) | `10 / 10` (`<= 0.1511b`) [pcc:unverified] |
| Special `j = 0` (`a = 0`, `N != p`) | `283..571` | `277..541` | `3,924 / 3,924` | `160 / 160` | `3,924 / 3,924` | `N - 3` (`10 / 10`) | `N - 2` (`10 / 10`) | `10 / 10` (`<= 0.1610b`) [pcc:unverified] |
| Smart Anomalous (`N = p` control) | `257` | `257` | N/A (`gcd(N,p)=p`) | N/A (`N = p`) | `256` pts (`deg = 1`) | — | **`deg = 1`** (`256/256` DLP) | Positive control (`8.00b`) [pcc:unverified] |

---

## 4. Machine-Checked Lean 4 Proofs & Otto Audit Reproducibility

1. **Zero-Dependency Core Lean 4 Package (`lean/BilinearSection.lean`, `leanprover/lean4:v4.34.1`) [pcc:unverified]:** Compiles cleanly under `lake build` with `0` `sorry`, `0` warnings, and standard axioms only (`propext`, `Classical.choice`, `Quot.sound`) across `37` theorems, machine-checking [pcc:unverified]:
   - `monic_section_implies_det_eq_zero` and `bilinear_section_implies_mumford_norm`: for `m = 3` (`L(4O)` basis `{1, x, y, x^2}`), any monic section `(c_0, c_1, c_2, 1)` vanishing at `(x_1, y_1), (x_2, y_2), (x_3, y_3), (x_R, -y_R)` on `y^2 = x^3 + a x + b` with pairwise-distinct abscissae satisfies `det M_section = 0` and `(c_0 + c_1 X + X^2)^2 - c_2^2 (X^3 + a X + b) = (X - x_1)(X - x_2)(X - x_3)(X - x_R)` over every integral domain [pcc:unverified].
   - `cyclotomic_quotient_telescope`: `(x - y) · Phi_B(x, y) = x^B - y^B` [pcc:unverified].
   - `canonical_torsion_height_vanishes` and `noncanonical_lift_shift_only`: every `Z / p^n Z`-valued quadratic map `Lambda(k • P) = k^2 Lambda(P) (mod p^n)` vanishes identically mod `p^n` on all `N`-torsion elements when `gcd(N, p) = 1`, and on shifted lifts `tilde(Q) + Delta` depends solely on `Lambda(Delta)` [pcc:unverified].
2. **Otto Hash-Chained Lab (`otto_lab/ledger.jsonl`) & Benchmark Record (`benchmarks/records/20261221T2139Z-prime-bilinear-section-padic.json`) [pcc:unverified]:**
   - `otto audit --reverify` passes with exit code `0` (`50` entries, head `sha256:089f3948d6b3b653f57e43cd048a4e1b51ddd6225eee55313b67f66a5a50f978`), settling both preregistered hypotheses (`d69b37620505` Part A and `d460822b20b1` Part B) as `refuted`, accepting both `V0-certificate` (`lake build` + `37` axiom checks) and `V1-lean` (`canonical_torsion_height_vanishes`) formal proof claims, and distilling the settled `dead_end` and `theorem` facts [pcc:unverified].
