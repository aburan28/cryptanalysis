# Protocol: Wave 58C — High-Power Prime-Order Weak-Class Instrument Calibration & Non-Saturated QTT Detect-or-Blind Table (`PRIME-WEAKCLASS-INSTRUMENT-CALIBRATION-20261225`)

- **Study ID:** `PRIME-WEAKCLASS-INSTRUMENT-CALIBRATION-20261225`
- **Experiment ID:** `EXP-PWIC-001`
- **Date Frozen:** `2026-12-25`
- **Seed Manifest:** `research/prime_field_weakclass_instrument_calibration_20261225/SEEDS.json` (immutable after Commit 1)
- **Target Lead:** `LEAD-EXO-weak-class-instrument-calibration` (direct closure of remaining clauses: prime-order matched `r = N` high-power `48`-curve/class matrix across all 4 natural weak classes, non-saturated QTT/MPS SVD rank at larger `p`, and `m = 2` sumset yield calibration)

## 1. Scientific Objective

The prior `20261214` calibration (`PRIME-FIELD-WEAK-CLASS-INSTRUMENTS-20261214`, PR #2883) left `LEAD-EXO-weak-class-instrument-calibration` open because its curves were not restricted to strictly prime order, creating a subgroup-order (`r`) confounding artefact on anomalous curves, and it did not include prime-order MNT (`k in {3, 4, 6}`), `j = 0` `zeta_3`-stable factor-base symmetry isolation, non-saturated QTT/MPS rank, or `m = 2` sumset yield at high power [pcc:unverified].

This study resolves and closes every remaining clause of `LEAD-EXO-weak-class-instrument-calibration` via a strictly prime-order (`#E(F_p) = N` prime, completely eliminating any subgroup-order `r` artefact!) `192`-curve panel (`48` curves per class across `4` matched natural classes, plus `48` matched A/A null curves = `240` prime-order curves total) spanning `12..16b` (`p in (2^{11}, 2^{16})`), measured across **6 instruments** (4 coordinate/spectral/algebraic-rank/sumset instruments I1–I4 and 2 explicit algebraic-geometry ECDLP detectors I5–I6), backed by a zero-dependency Lean 4 (`v4.34.1`) formalization (`>= 55` theorems, `0 sorry`) [pcc:unverified].

## 2. Strictly Prime-Order 4-Class Curve Panel (`192` Curves + `48` A/A Null)

Every curve `E: y^2 = x^3 + a x + b` over `F_p` is deterministically generated from `SEEDS.json` with exact prime order `N = #E(F_p)` verified by full `O(p)` Legendre summation and primality certification (`0` cofactor curves, `r == N` on `100%` of curves). All four classes and the A/A reference share the exact same bit-length schedule `[12b: 8, 13b: 10, 14b: 10, 15b: 10, 16b: 10]` = `48` curves/class [pcc:unverified]:

1. **Class A (Anomalous, `#E(F_p) = p`, `t_E = 1`, `j != 0, 1728`):** `48` distinct prime-order anomalous curves across `12..16b`, Smart–Satoh–Araki–Semaev solvable in `O(1)` `p`-adic arithmetic.
2. **Class B (Small-Embedding-Degree MNT / Pairing-Friendly, `k = ord_N(p) in {3, 4, 6}`, `j != 0, 1728`):** `48` strictly prime-order curves (`16` with `k = 3`, `16` with `k = 4`, `16` with `k = 6`, all with distinct `(p, j)` pairs) verified by exact `ord_N(p) in {3, 4, 6}` and live Miller/Tate pairing transfer into `F_{p^k}^*`.
3. **Class C (`j = 0` CM, `y^2 = x^3 + b`, `p == 1 mod 3`, `ord_N(p) > 20`):** `48` strictly prime-order curves possessing the exact order-3 CM automorphism `phi(x, y) = (beta * x, y)` (`beta^3 == 1 mod p`, `beta != 1`, `phi(P) = [lambda]P` with `lambda^2 + lambda + 1 == 0 mod N`). Evaluated under **BOTH** a `zeta_3`-stable factor base `B_zeta = union of 3-orbits {x, beta*x, beta^2*x}` **AND** a matched random/interval factor base (`B_rand`, `B_int`) of identical cardinality to isolate pure factor-base automorphism symmetry.
4. **Class D (Ordinary Generic Prime-Order Reference, `j != 0, 1728`, `t_E != 1`, `ord_N(p) > 20`):** `48` matched prime-order generic curves.
5. **Class D_AA (A/A Null Calibration):** `48` independent ordinary generic prime-order curves (`j != 0, 1728`, `t_E != 1`, `ord_N(p) > 20`) matched on the exact same `[8, 10, 10, 10, 10]` bit schedule to verify zero false-positive calibration (`p > 0.01` across all A/A tests).

## 3. Six-Instrument Detect-or-Blind Protocol

### 3.1 Instrument I1 — Non-Saturated QTT / Tensor-Train Middle-Bond SVD Effective Rank & Entanglement Entropy
- For every curve, form the balanced `{-1, +1}` discrete-log coordinate indicator tensor `f(k) = +1` if `x([k+1]G) < p/2` else `-1` of length `2^L` for:
  - `L = 10` (`2^{10} = 1024`, middle-cut `32 x 32` matrix, max bond dim `chi_max = 32`) on all `240` curves (`12..16b`, strictly zero wrap since `N > 2048 > 1024`);
  - `L = 12` (`2^{12} = 4096`, middle-cut `64 x 64` matrix, max bond dim `chi_max = 64`) on all `200` curves with `b in {13, 14, 15, 16}` (`40` curves/class, strictly zero wrap since `N > 4096`).
- Compute the **exact full middle-cut SVD** via symmetric Jacobi eigendecomposition of `A^T A` (no truncation, Frobenius energy error `< 1e-10`), extracting:
  - von Neumann entanglement entropy `S_vN = - sum p_i ln p_i` (`p_i = sigma_i^2 / sum sigma_j^2`),
  - effective rank `r_eff = exp(S_vN)`,
  - stable rank `r_stable = (sum sigma_i^2) / sigma_1^2`,
  - top-4 energy fraction `E_4 = sum_{i=1}^4 p_i`.
- **Non-Saturation Positive Controls & Null:** Compare every class against (a) a matched-balance random permutation null `random_perm_null` (`4` replicates/curve), (b) exact rank-`1` periodic control (`f(k) = (+1 if k % 4 < 2 else -1)`), and (c) synthetic rank-`<= 4` structured indicator control (`chi <= 4`), proving `r_eff <= 4.0` (`E_4 == 1.0`) vs non-saturated random null `r_eff ~ 39 / 64` (`> 100 sigma` separation) [pcc:unverified].

### 3.2 Instrument I2 — Character-Sum Maximum `max_{a != 0} |C_E(a)| / sqrt(p)` vs Negation-Symmetric Null
- For every curve, construct a balanced factor base `B` of exact cardinality `M = 3 * floor((N - 1) / 12)` (`~ p/4` distinct `x`-coordinates, `2M ~ N/2` curve points; for Class C we evaluate BOTH `B_zeta`, a union of `M/3` complete `3`-orbits `{x, beta*x, beta^2*x}`, AND matched `B_int` / `B_rand` of the exact same size `M`).
- Compute the exact full `N`-point discrete-log character sum `C_E(a) = sum_{P in E, x(P) in B} e_N(a * dlog_G(P))` for all `a in {1, ..., N - 1}` via exact Bluestein chirp-Z FFT in `f64` (cross-checked against direct `O(N)` evaluation on `8` frequencies per curve; invalidation gate: max error `>= 1e-6`).
- Extract `M_max = max_{a != 0} |C_E(a)| / sqrt(p)`, standardized `Z`-score against `4` matched negation-symmetric random factor-base replicates per curve, and exact `zeta_3` spectral correlation `corr_3(C_E) = <C_E(a), C_E(lambda * a)> / ||C_E||^2` on Class C.
- Run high-power `48`-vs-`48` Welch `t`-test, Mann–Whitney `U` (two-sided AUC), and `5,000`-replicate two-sided permutation test for Classes A, B, C (`B_int`), C (`B_zeta`), and `D_AA` against Class D, and report exact `80%`-power Minimum Detectable Effect (`MDE`) [pcc:unverified].

### 3.3 Instrument I3 — Low-Degree Polynomial Evaluation Rank with Relation-Free Multipliers
- For every curve and a random secret scalar `k in [3, N - 3]` (`Q = [k]P`), generate `R = 25` Sidon (relation-free: all `m_i`, `+-m_i`, and pairwise sums `m_i + m_j` distinct mod `N`) multipliers `m_1, ..., m_{25}`.
- Form the exact `25 x 21` `F_p` evaluation matrix of all `21` bivariate monomials `x([m_i]P)^r * x([m_i]Q)^s` (`0 <= r + s <= 5`) and compute its exact rank over `F_p` via exact modular Gaussian elimination.
- **Planted Algebraic Controls:** Verify exact rank drop on (a) `k = 2` doubling map (`rank <= 18 / 21`, deficit `>= 3`, `100%` of curves), (b) planted quadratic algebraic relation `u = c_0 + c_1 x + c_2 x^2 mod p` (`rank <= 11 / 21`, deficit `>= 10`, `100%` of curves), and (c) Class C CM endomorphism scalar `k = lambda` (`rank == 6 / 21`, deficit `15`, `100%` of Class C curves) [pcc:unverified].

### 3.4 Instrument I4 — `m = 2` `x`-Keyed Sumset / Decomposition Yield vs Matched Random Factor Base (`48` Curves/Class)
- For every curve, choose factor-base size `M = 3 * round(sqrt(p) / 3)` (`|B_pts| = 2M ~ 2 sqrt(p)`, the exact `m = 2` index-calculus / Semaev regime).
- Compare:
  - `B_x`: smallest-`x` interval factor base of size `M` (Classes A, B, C, D, `D_AA`);
  - `B_zeta`: `zeta_3`-stable union of `M/3` complete `3`-orbits `{x, beta*x, beta^2*x}` (Class C);
  - `B_rand`: `4` matched uniform random factor bases of size `M` per curve.
- Compute exact integer `m = 2` decomposition multiplicities `r_{B+B}(q) = #{(k_1, k_2) in K_B^2 : k_1 + k_2 == q mod N}` for every `q in Z/NZ`, extracting:
  - `cov_ratio = |B_pts + B_pts| / E[|B_rand + B_rand|]` (random-target sumset coverage ratio),
  - `Y_self_ratio = Y_self(B) / E[Y_self(B_rand)]` where `Y_self(B) = #{(P_1, P_2) in B_pts^2 : P_1 + P_2 in B_pts}` (`3`-relation / self-decomposition yield),
  - `Y_self_nontrivial_ratio`: exact `Y_self(B_zeta)` after subtracting the `4 * M` trivial horizontal-line identities `P + phi(P) + phi^2(P) = O` (`1 + lambda + lambda^2 == 0 mod N`),
  - `orbit_equivariance_rate`: exact fraction of targets `q in Z/NZ` satisfying `r_{B+B}(lambda * q) == r_{B+B}(q)` [pcc:unverified].

### 3.5 Instrument I5 — Explicit Smart `p`-Adic Lift Detector (`Class A` Anomalous)
- Runs on all `240` curves (`192` natural + `48` `D_AA`): lifts `(E, P, Q)` to `Z / p^2 Z`, computes `[p - 1] P_tilde` and `[p - 1] Q_tilde` in exact affine `Z / p^2 Z`, checks formal-group kernel membership `[p] P == O mod p`, extracts `psi(P) = ((x_1 - x_0)/p) * (y_1 - y_0)^{-1} mod p`, recovers `k_rec = psi(Q) * psi(P)^{-1} mod p`, and certifies `[k_rec] P == Q` on `E(F_p)`.
- Expected: `48/48` (`100.0%`) live verified ECDLP recoveries on Class A, `0/144` (`0.0%`) false positives on Classes B, C, D (`0/192` including `D_AA`) [pcc:unverified].

### 3.6 Instrument I6 — Explicit MOV / Frey–Rück Miller–Tate Pairing Detector (`Class B`, `k in {3, 4, 6}`)
- Runs on all `240` curves: checks exact `k = ord_N(p) <= 6` (with `gcd(N, p) == 1`); on positive detections, constructs irreducible `F_{p^k}`, samples `R in E(F_{p^k}) \ E(F_p)`, executes exact Miller's algorithm + final exponentiation `(p^k - 1)/N` in `F_{p^k}^*` to obtain `g = e_N(P, R)` and `h = e_N(Q, R)`, verifies `g != 1`, `g^N == 1`, exact bilinearity `h == g^{k_secret}`, and runs live BSGS in `<g> subset F_{p^k}^*` to certify `[k_rec] P == Q`.
- Expected: `48/48` (`100.0%`) verified live pairing transfers & ECDLP recoveries on Class B, `0/144` (`0.0%`) false positives on Classes A, C, D (`0/192` including `D_AA`) [pcc:unverified].

## 4. Panel 4 — Core Lean 4 Formalization (`lean/WeakClassInstrumentCalibration.lean`)

- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 55` constructive proved theorems, `0 sorry`, standard axioms only (`propext`, `Classical.choice`, `Quot.sound`), `lake build < 15 s`.
- Four formal sections: (1) Hasse-interval compatibility & coordinate-statistic blindness principle; (2) `zeta_3`-orbit (`j = 0`) character-sum invariance, `m = 2` sumset equivariance, `+4|B|` trivial `3`-relation excess, and `Omega(sqrt(N))` preservation; (3) non-saturated SVD / QTT effective-rank separation of full-support vs `chi <= 4` structured indicators; (4) Smart `p`-adic homomorphism soundness and MOV Tate pairing bilinearity & cyclotomic congruences (`k in {3, 4, 6}`) [pcc:unverified].

## 5. Invalidation & Hygiene Rules

- `SEEDS.json` is frozen at Commit 1 and never modified thereafter.
- Any curve failing exact `O(p)` prime-order verification, any Bluestein vs direct DFT mismatch `>= 1e-6`, any QTT SVD Frobenius energy error `>= 1e-9`, any failed positive control (I1 rank-`<= 4`, I3 `k = 2` / quadratic / `k = lambda`, I5 `48/48` Smart, I6 `48/48` MOV Tate), or any failed A/A null calibration (`p < 0.005` on multiple instruments) invalidates the study.
- Every empirical number/ratio/exponent/finding carries `[pcc:unverified]`; zero `PCC-*` IDs are minted.
