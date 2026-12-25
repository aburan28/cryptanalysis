# Pre-registered Predictions: TOWER-EXTNFS-CALIBRATION-20261225

Date: 2026-12-25
Status: **FROZEN** before implementation, Lean formalization, and measurement.

All statements below are pre-experimental hypotheses (not measured claims).

1. **Panel 1A — Exact `H-PAIR-62e9cc` / `EXP-PAIR-513c28` Coprime Splits & Certified `F_{121}` DLP:**
   - Both independent ordered-pair enumerators will return the exact count tuple `(0, 0, 2, 0, 2)` for `n in {4, 5, 6, 8, 12}` (checksum pairs `n=6: [(2,3),(3,2)]`, `n=12: [(3,4),(4,3)]`; prime null `n=5 -> 0`; prime-power nulls `n=4, 8 -> 0`), contrasting with uniform-composite counts `(1, 0, 2, 2, 4)`.
   - All coprime tower splits across `p in {5, 7, 11}` and `n in {6, 12}` will pass `100%` exact isomorphism, Frobenius order-`n`, and norm-descent checks, while prime-power tower lifts `4 = 2 * 2` and `8 = 2 * 4` will exhibit explicit base-field polynomial splitting over `F_{p^2}`.
   - Over `F_{121} = F_{11}[z]/(z^2 + 1)`, `z^2 + 1` will be certified irreducible, the lexicographically first order-`120` generator `g` will be found, and BOTH BSGS and exact degree-1 index calculus (over `{z + c}` + CRT mod `8, 3, 5`) will agree identically on `s` satisfying `g^s == 2` (verified by two independent power routines) and exact integer equality `s = 12 * t` (`(g^{12})^t == 2`, `s in 0..119`, `t in 0..9`), with `119 / 119` (`100%`) full-group index-calculus recovery and `5 / 5` subgroup order-`5` verification.

2. **Panel 1B — Toy `GF(p^6)` and `GF(p^{12})` Tower-NFS Calibration (`p in {5, 7, 11}`):**
   - Exact resultant-norm enumeration across all five polynomial selection families (Conjugation, JLSV1, GJL, Sarkar–Singh, SexTNFS) will verify `100%` of algebraic norm-divisibility checks and demonstrate empirically that Conjugation/SexTNFS yield smaller maximum norm bit-lengths and higher `B`-smoothness relation rates than generic GJL/JLSV1 at the same sieve box radius, tracking Dickman-`rho` trends within finite-size toy corrections.

3. **Panel 2 — Published-Record Retrodiction & Memory-Charged exTNFS Cost Engine:**
   - Exact Dickman-`rho` ODE quadrature will match reference values (`rho(1)=1`, `rho(2)=1-ln 2`, `rho(3)`, `rho(4)`) to `< 1e-8` relative error.
   - Using a single fixed architectural constant (`cycles_per_op = 16.0`), the 3-phase cost engine will retrodict all `6` published anchors (`GF(p^6)` 422b, `GF(p^6)` 521b, `GF(p^2)` 595b, `GF(p^3)` 593b, `GF(p^{12})` 588b, and Barbulescu–Duquesne `BN254 = 99.69b`) within `|Delta_bits| <= 5.0` bits, admitting downstream deployment-scale recosting.
   - Across `BN254`, `BLS12-381`, `BW6-761`, and `MNT6-753` (all passing exact `BigUint` `p^k == 1 (mod r)` and `Phi_k(p) == 0 (mod r)` verification):
     * `BN254` under `M0 (Ops-only)` SexTNFS will sit near `~100–106` bits (well below cold `126.8b` Pollard rho), while `BLS12-381` under `M0` SexTNFS will sit near `~122–128` bits (close to cold `127.4b` Pollard rho).
     * Charging sparse-LA / sieve RAM under `M1 (Mesh, M^{1/2} * T)` and `M2 (AT, M * T)` will strictly increase effective security bits (`+15` to `+35+` bits under `M1`, `+30` to `+70+` bits under `M2`) with peak sparse-matrix RAM ranging from hundreds of GiB to multi-PiB (`> 1 TiB` for `BLS12-381`), making memory charging the single largest sensitivity lever in the `RQ-PAIR-f2e31f` Sensitivity Table (larger than polynomial-selection tail `10th–90th` percentile spread of `~2–6` bits or Galois `k = 12` LA speedups).
     * Non-pairing controls `secp256k1` and `P-256` will verify `p^k != 1 (mod r)` for all `1 <= k <= 1024`, confirming `inapplicable_non_pairing` status.
   - `FALSIFIER-TOWER-EXTNFS-CALIBRATION` will **NOT** trigger (`falsifier_triggered = false`).

4. **Panel 3 — Core Lean 4 Formalization (`lean/TowerExtnfsCalibration.lean`):**
   - `lake build` on `leanprover/lean4:v4.34.1` will succeed with `>= 26` kernel-checked theorems, `0 sorry`, zero external dependencies, and standard axioms only.
