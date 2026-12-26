# Frozen Protocol: BILINEAR-SECTION-AND-PADIC-COHOMOLOGY-20261221

- **Study ID:** `BILINEAR-SECTION-AND-PADIC-COHOMOLOGY-20261221`
- **Branch:** `research/prime-bilinear-section-padic-20261221`
- **Directory:** `research/prime_field_bilinear_section_padic_20261221/`
- **Frozen before implementation/measurement:** Commit 1 freezes `PROTOCOL.md`, `PREDICTIONS.md`, and `SEEDS.json` prior to writing any Rust or Lean 4 source code. None of these three files may be edited after Commit 1.
- **Records examined:** `IDEA-20261109-b43920`, `LEAD-ICP-shared-coefficient-membership`, `IDEA-20261109-65e19e`, `IDEA-20261109-e2592b`, and `IDEA-20261109-0b50ea`.
- **PCC & Scope Standing:** Public synthetic toy prime-field curves only. Because this study audits algebraic solver presentations and proves/measures that candidate `p`-adic and Cartier coordinate invariants carry zero sub-rho discrete-logarithm signal on non-anomalous curves, zero `PCC-*` ledger IDs are minted and every empirical statement in prose is tagged `[pcc:unverified]`.

## 1. Scientific Questions

### Part A — Bilinear Riemann-Roch Section & Shared-Coefficient Norm F4 Wall (`IDEA-20261109-b43920` + `LEAD-ICP-shared-coefficient-membership`)
1. **`IDEA-20261109-b43920` (`bilinear_section`):** Does keeping the `L((m+1)O)` Riemann-Roch section coefficients as explicit unknowns (avoiding expansion of Semaev's determinant/resultant `S_{m+1}`) move the `msolve 0.11.0` F4 wall degree `D_wall` by more than `1` degree in the downward direction or reduce the log-column growth slope across `B` by more than `15%` relative to determinant Semaev?
2. **`LEAD-ICP-shared-coefficient-membership` (`shared_norm_circuit`):** Does sharing the Mumford-norm divisor polynomial `U(X) = X^m + u_{m-1} X^{m-1} + ... + u_0` via `N_s(X) = (X - x_R) U(X)` coupled with quotient-ring `\mu_B` root membership `(X^B - 1) mod U(X) = 0` reduce the F4 log-column growth slope by more than `15%` or push `D_wall` below linear growth in `B` across `B in {7, 13, 19, 25}`?

### Part B — Zero-Sage Exact `p`-adic Height, `E^nat(Z_p)` Coleman Coordinate, and Cartier Defect Audit (`IDEA-20261109-65e19e` + `IDEA-20261109-e2592b` + `IDEA-20261109-0b50ea`)
All three previously Sage-blocked leads reduce to exact finite-ring arithmetic over `Z / p^8 Z` and `F_p` (`p >= 257 > 8`, so all power-series denominators `1..8` and Kedlaya reduction steps within `p^8` retain exact precision mod `p^4..p^6`):
1. **`IDEA-20261109-65e19e` (Ward EDS periodicity ratio & canonical `p`-adic height):** On the unique canonical `N`-torsion Hensel lift `tilde(P) in E(Z / p^8 Z)` (`[N] tilde(P) = O mod p^8`), evaluate the Ward elliptic divisibility sequence periodicity ratio `b_R^2 = -psi_{N+1}(tilde(R)) / psi_{N-1}(tilde(R))` and local Neron quasi-quadratic function `lambda_EDS(tilde(R)) = -log_p(b_R^2) / (4 N) mod p^6`, alongside the true quadratic `p`-adic height `Lambda(R_0) = (log_{E_hat}([N] R_0) / N)^2 mod p^6`. Verify exact quadratic scaling `Lambda([k] P_0) = k^2 Lambda(P_0) mod p^5`, exact quasi-quadratic discrepancy `lambda_EDS([k] tilde(P)) - k^2 lambda_EDS(tilde(P)) = log_p(psi_k(tilde(P))) mod p^5`, identical vanishing `Lambda(tilde(Q)) = 0 mod p^5` on `100%` of canonical `N`-torsion lifts, and zero discrete-log signal (`O(log N)` computability from public `Q` alone).
2. **`IDEA-20261109-e2592b` (`E^nat(Z_p)` torsion coordinate `c_nat` vs formal Coleman integral of `x dx / y`):** Compute `c_nat(P)` via the `E^nat(Z / p^8 Z)` addition-slope `1`-cocycle on `[N] tilde(P) = O`, and independently compute the formal Coleman integral `int_O^{tilde(P)} (x dx / y) mod p^4` via Kedlaya-Monsky-Washnitzer Frobenius reduction on `H^1_dR(E) = span(dx / (2y), x dx / (2y))`. Test `int_O^{tilde(P)} (x dx / y) == -2 c_nat(tilde(P)) mod p^4`, verify `O(log N)` coordinate-only computability from `P` alone, and measure exact univariate Lagrange interpolation degree of `k -> c_nat([k]G) mod p` over `F_p`.
3. **`IDEA-20261109-0b50ea` (Algebraic third-kind Cartier defect `delta([k]G)`):** Evaluate the exact `F_p` Cartier operator `C(g dx) = (-d^{p-1} g / dx^{p-1})^{1/p} dx` on the third-kind differential `omega_P = ((y + y_P) / (x - x_P)) dx / (2 y)` to extract `C(omega_P) - omega_P = delta(P) (dx / (2 y))` across all `k in 1..N-1` on all `20` curves. Test the exact relation `delta(P) == -N c_nat(P) mod p` and measure the exact Lagrange interpolation degree of `k -> delta([k]G)` over `F_p` against the Smart anomalous positive control (`N = p`).

## 2. Deterministic Instance Selection & Pairing

### Part A Grid (`8` cells, `20` paired targets per cell = `160` target instances, `480` primary `msolve` runs)
- **Parameters:** `m in {3, 4}`, `B in {7, 13, 19, 25}`.
- **Deterministic calibration prime & curve per `B`:** Scan primes `p >= 103` with `p == 1 (mod B)` in ascending order; for each `p`, scan `b in 1..p-1` in ascending order and pick the first `(p, b)` such that `E : y^2 = x^3 + 3 x + b` over `F_p` satisfies:
  1. Non-zero discriminant `4 * 3^3 + 27 * b^2 != 0 (mod p)` and `j(E) not in {0, 1728}`;
  2. Prime group order `N = #E(F_p) != p` (hence odd, so no `F_p`-rational `2`-torsion exists and the quadratic twist `#E^-(F_p) = 2(p + 1) - N` is also odd);
  3. At least `6` distinct abscissae `x in mu_B = {z in F_p^* : z^B = 1}` satisfy `x^3 + 3 x + b` being a non-zero quadratic residue in `F_p^*`;
  4. Both the set of distinct-abscissa decomposable targets `{P_1 + ... + P_m : P_i in E(F_p), x(P_i) in mu_B pairwise distinct, R != O, x(R) not in mu_B}` and its complement `{R in E(F_p) \ {O} : x(R) not in mu_B and R has no distinct-abscissa mu_B m-decomposition}` have cardinality `>= 10`.
- **Target panel per `(m, B)` cell:** `10` planted decomposable SAT targets (stream `part_a_sat_targets`, sampled without replacement from valid decompositions) and `10` uniform non-decomposable UNSAT targets (stream `part_a_unsat_targets`, sampled without replacement from oracle-certified non-decomposable points `R != O` with `x_R not in mu_B`). All three arms receive the exact same `20` target points `R = (x_R, y_R)` per cell.
- **Exact algebraic equivalence across arms (handling duplicate-point / tangent branches):**
  - Because `X^B - 1` is squarefree over `F_p`, quotient-ring membership `(X^B - 1) mod U(X) = 0` in `shared_norm_circuit` accepts iff `U(X)` splits into `m` pairwise-distinct roots in `mu_B`.
  - Without pairwise distinctness, `bilinear_section` admits spurious duplicate-point solutions (`x_1 = x_2, y_1 = y_2`) on arbitrary UNSAT targets because `s(x_1, y_1) = 0` and `s(x_2, y_2) = 0` collapse to one equation instead of imposing tangency.
  - On `x_i^B - 1 = 0, x_j^B - 1 = 0` (`p == 1 mod B`), the zero-extra-variable cyclotomic quotient `Phi_B(x_i, x_j) = sum_{k=0}^{B-1} x_i^k x_j^{B-1-k} = 0` (degree `B - 1 < B`) vanishes iff `x_i != x_j`. Including `Phi_B(x_i, x_j) = 0` (`1 <= i < j <= m`) in `det_semaev` and `bilinear_section` makes all three arms (`det_semaev`, `bilinear_section`, `shared_norm_circuit`) define the exact same `F_p`-rational squarefree `mu_B` decomposition locus (since `#E^-(F_p)` is odd and `x_R not in mu_B` rule out twist-pair and twist-triple solutions for `m in {3, 4}`).
- **Exact `msolve` invocation:** `msolve -v 2 -t 1 -f <in.ms> -o <out.ms>`, parsing per-step F4 matrix dimensions and degree (`D_wall` = max F4 step degree; `C_max` = max F4 matrix column count; UNSAT iff output is `[-1]:`).

### Part B Curve Panel (`20` ordinary non-anomalous curves + `1` Smart anomalous positive control)
- **`10` Generic Curves (`j not in {0, 1728}`):** Scan primes `p in [257, 2099]` ascending; for each `p`, pick the smallest `b in 1..p-1` such that `E : y^2 = x^3 + 3 x + b` is non-singular with `j(E) not in {0, 1728}` and prime order `N = #E(F_p) < p` (`a_p = p + 1 - N >= 2`, ensuring `gcd(N, p) = 1` and injective embedding `{1, ..., N - 1} -> F_p` for full-domain Lagrange interpolation over `F_p[T]`). Take the first `10` distinct primes yielding such a curve.
- **`10` Special `j = 0` Curves (`a = 0`):** Scan primes `p in [257, 2099]` with `p == 1 (mod 3)` ascending; for each `p`, pick the smallest `b in 1..p-1` such that `E : y^2 = x^3 + b` has prime order `N = #E(F_p) < p`. Take the first `10` distinct primes yielding such a curve.
- **Smart Anomalous Positive Control (`N = p`):** Smallest prime `p >= 257` and lexicographically smallest `(a, b) in (1..p-1) x (1..p-1)` such that `E : y^2 = x^3 + a x + b` has `#E(F_p) = p`. Verify that `k -> delta([k]G)` and Smart's `p`-adic formal logarithm have exact Lagrange interpolation degree `1` over `F_p` and recover `100%` of discrete logarithms `k in 1..p-1`.
- **Canonical generator `G`:** Smallest `x_G in 0..p-1` on `E(F_p)` with `y_G in 1..(p-1)/2`.

## 3. Controls & Cost Accounting

1. **Positive Controls:**
   - Part A: `80` planted decomposable SAT instances (`10` per cell) checked by independent `E(F_p)` subset-sum witness check `[pcc:unverified]`.
   - Part B: Smart anomalous `N = p` curve where `delta([k]G) = k * delta(G) mod p` achieves interpolation degree `1` and `100%` DLP recovery `[pcc:unverified]`.
2. **Negative & Power Controls:**
   - Part A: `80` oracle-certified non-decomposable UNSAT instances (`10` per cell).
   - Part B: Permutation-null mutual information control (`64` scalar permutations per curve, quantized `8 x 8` bin empirical mutual information `I(k; f(Q))` in bits) and coordinate-only versus scalar-chain evaluation parity check.
3. **A/A Controls:** Disjoint-seed replicate runs (`aa_control_seeds`) registered in the Otto lab (`otto_lab/`) verifying instrument stability within noise bounds.
4. **Matched Rho Context Anchor:** Same-binary 32-partition negation-map Pollard rho (`16` seeded targets per Part A calibration curve), recording group additions and `F_p` multiplications per solved DLP for scale context only.

## 4. Pre-registered Falsifier & Decision Rule

- **Falsifier (fires a live lead if satisfied):**
  1. Either `bilinear_section` or `shared_norm_circuit` reduces the `msolve` F4 log-column growth slope `d ln(C_max) / d B` across `B in {7, 13, 19, 25}` by `> 15%` relative to `det_semaev` (or exhibits sub-linear `D_wall` growth in `B`), **OR**
  2. On any of the `20` ordinary non-anomalous curves (`N != p`), any of `Lambda([k]G)` (or `lambda_EDS([k]G)` / non-canonical `Lambda(Q_0)`), `c_nat([k]G) mod p`, or `delta([k]G)` exhibits non-trivial low-degree univariate interpolation over `F_p` (`deg < N / 2`) or secret-`k` mutual information exceeding the `99%` permutation-null envelope.
- **Closure Criterion:** If neither (1) nor (2) holds while all positive, negative, A/A, and algebraic equivalence checks pass (`100%` SAT/UNSAT parity across all `3` `msolve` arms and all exact `p`-adic/Cartier identities checked `[pcc:unverified]`), all `5` live records (`IDEA-20261109-b43920`, `LEAD-ICP-shared-coefficient-membership`, `IDEA-20261109-65e19e`, `IDEA-20261109-e2592b`, and `IDEA-20261109-0b50ea`) close negative/obstructed on the tested toy regime `[pcc:unverified]`.
