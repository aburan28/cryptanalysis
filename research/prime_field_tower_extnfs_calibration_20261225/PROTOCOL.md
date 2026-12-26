# Protocol: TOWER-EXTNFS-CALIBRATION-20261225

Date: 2026-12-25
Branch: `research/prime-tower-extnfs-calibration-20261225`
Directory: `research/prime_field_tower_extnfs_calibration_20261225/`
Atlas Lead: `LEAD-TRF-pairing-target-field-recost` (`open_next_step`, `RQ-PAIR-f2e31f`, `H-PAIR-62e9cc`, `EXP-PAIR-513c28`, `GOAL-PAIR-001`)
Complements: `cryptanalysis#3350` (`research/prime_field_pairing_recost_k36_20261222/`, zero duplication)
Status: **FROZEN** before implementation, Lean formalization, and measurement.

## 1. Scientific Question & Scope

For pairing-friendly elliptic curves `E(F_p)` of small embedding degree `k` (`r | Phi_k(p) | p^k - 1`), the MOV/Frey–Rück pairing transfers ECDLP in `E(F_p)[r]` into the finite-field discrete logarithm problem (DLP) in the cyclotomic torus `T_k(F_p) subset F_{p^k}^*`. The widely quoted security labels (`~100` bits for `BN254`, `~126–128` bits for `BLS12-381`, `~128+` bits for `BW6-761` / `MNT6-753`) originate from memory-free Extended Tower Number Field Sieve (exTNFS / SexTNFS) cost models (Kim–Barbulescu CRYPTO 2016 `KN-LIT-3743`, Sarkar–Singh `KN-LIT-2061`, Barbulescu–Duquesne J. Cryptol. 2019 `KN-LIT-30605a`).

This study executes the exact unrun `next_action` of `LEAD-TRF-pairing-target-field-recost` (`H-PAIR-62e9cc` / `EXP-PAIR-513c28` + `RQ-PAIR-f2e31f` / `GOAL-PAIR-001`) without duplicating `#3350`'s Tate-transfer index-calculus toy study, across three coupled panels:

1. **Panel 1 — Certified Coprime Tower-Field Splits (`H-PAIR-62e9cc`), Certified `F_{121}` Discrete Logarithm, and Toy `GF(p^6)` / `GF(p^{12})` Tower-NFS Calibration:**
   - **Panel 1A (`H-PAIR-62e9cc` / `EXP-PAIR-513c28` exact contract):** Dual-enumerator ordered coprime split census on `n in {4, 5, 6, 8, 12}` under `eta >= 2, kappa >= 2, eta * kappa = n, gcd(eta, kappa) = 1`; explicit tower-field isomorphism, irreducibility, Frobenius, and norm certification across `n in {4, 5, 6, 8, 12}` and `p in {5, 7, 11}` (including algebraic demonstration that prime-power splits `4 = 2 * 2`, `8 = 2 * 4` fail irreducibility preservation over `F_{p^eta}`); and a complete, independently certified discrete logarithm in `F_{121} = F_{11}[z]/(z^2 + 1)` (`|F_{121}^*| = 120 = 2^3 * 3 * 5`) solved via BOTH BSGS and exact degree-1 index calculus + CRT over `{8, 3, 5}`, verifying `g^s == 2`, `s = 12 * t` as integers (`s in 0..119`, `t in 0..9`), subgroup order `r = 5`, and `119 / 119` full-group recovery.
   - **Panel 1B (Toy `GF(p^6)` and `GF(p^{12})` Tower-NFS Norm-Smoothness & Polynomial Selection):** Construct explicit polynomial pairs `(h(t), f_0(x), f_1(x))` over `Z[t]/(h(t))[x]` across coprime splits `6 = 2 * 3, 3 * 2` and `12 = 3 * 4, 4 * 3` for `p in {5, 7, 11}` using Kim–Barbulescu Conjugation, Joux–Lercier (JLSV1), Generalized Joux–Lercier (GJL), Sarkar–Singh (SS), and Special-exTNFS (SexTNFS). Enumerate tower-ring elements `a(t) + b(t)x`, compute exact resultant norms `N_0, N_1` in exact integer arithmetic, verify algebraic norm-divisibility invariants, and compare empirical `B`-smoothness yield against exact Dickman-`rho` predictions.
2. **Panel 2 — Published Record Retrodiction & Memory-Charged exTNFS Cost Engine (`BN254`, `BLS12-381`, `BW6-761`, `MNT6-753`, plus `secp256k1` / `P-256` Controls):**
   - **Transparent Cost Engine:** Implement a zero-dependency Rust Dickman-`rho` (exact delay-ODE quadrature verified to `< 1e-9`) 3-phase exTNFS cost engine pricing (i) lattice-sieve relation collection, (ii) Block Wiedemann sparse linear algebra over `Z/rZ` (word-width `ceil(log2(r)/64)` explicitly charged), and (iii) Schirokauer-map + special-Q individual logarithm descent, reporting **every cost as an `(operations, peak_RAM_TiB)` pair** under three explicit machine models:
     * `M0 (Ops-only / RAM-free)`: `C_ops = T_sieve + T_LA + T_desc`
     * `M1 (Mesh / RAM-latency M^{1/2} * T)`: `C_mesh = sum_i T_i * sqrt(M_i_words)` (2D wire-delay model)
     * `M2 (Area-Time / Bandwidth M * T)`: `C_AT = sum_i T_i * M_i_words`
   - **Published-Record Retrodiction Gate (`6` published anchors):** Retrodict `GF(p^6)` 422-bit (Grémy–Guillevic–Morain–Thomé 2017), `GF(p^6)` 521-bit (De Micheli–Gaudry–Pierrot 2020/2021 `KN-LIT-4634`), `GF(p^2)` 595-bit (Barbulescu–Gaudry–Guillevic–Morain 2015), `GF(p^3)` 593-bit (Guillevic–Morain–Thomé 2016), `GF(p^{12})` 588-bit exTNFS benchmark, and Barbulescu–Duquesne (2019 `KN-LIT-30605a`) `BN254 = 99.69` bits using a single fixed architectural constant (`cycles_per_op = 16.0`). Admissibility gate: every anchor must retrodict within `|Delta_bits| <= 5.0` bits (with signed residuals reported transparently).
   - **Polynomial-Selection Tail Sweep & Sensitivity Table (`RQ-PAIR-f2e31f` / `GOAL-PAIR-001`):** Execute `64`-candidate deterministic polynomial-selection ensembles per curve × method on exact verified parameters of `BN254`, `BLS12-381`, `BW6-761`, and `MNT6-753`, reporting median, `10th`, and `90th` percentile security bits and peak RAM (TiB) alongside cold `E(F_p)` Pollard rho (`0.5 * log2(r)`). Certify via exact `BigUint` arithmetic that non-pairing prime-order curves `secp256k1` and `P-256` satisfy `p^k != 1 (mod r)` for all `1 <= k <= 1024` (embedding degree `k ~ r`), making MOV/exTNFS completely inapplicable. Rank all modelling choices (memory model, polynomial family, selection tail, Galois automorphism acceleration `k in {1, 6, 12}` per `KN-LIT-7643`, filtering/descent assumptions) by bit swing in the Sensitivity Table.
3. **Panel 3 — Zero-Dependency Core Lean 4 Formalization (`lean/TowerExtnfsCalibration.lean`):**
   - Machine-checked formalization (`leanprover/lean4:v4.34.1`, `>= 26` theorems, `0 sorry`, standard axioms only) covering: (a) exact coprime tower split census `(0, 0, 2, 0, 2)`, degree product, and cyclotomic factorizations `Phi_6(x) | x^6 - 1` and `Phi_{12}(x) | x^{12} - 1` (proving `T_{12}(F_p)` order divides `p^4 - p^2 + 1`); (b) exact `F_{121}^*` factorization `120 = 2^3 * 3 * 5`, non-squareness of `10 mod 11`, subgroup relation `s = 12 * t`, and CRT soundness over `8, 3, 5`; (c) exact exTNFS cubed-constant ordering (`32 < 48 < 64 < 96`), memory-charging dominance (`M * T` and `sqrt(M) * T` bit penalties), and embedding-degree MOV/exTNFS inapplicability for generic prime curves (`k >= r / 2`).

## 2. Claim-Tier Ceiling & Scope Discipline

- **Cost-model, calibration, and formal-proof claims only:** Per `RQ-PAIR-f2e31f` and `H-PAIR-62e9cc`, no deployment-scale discrete logarithm is attempted or claimed, and no deployed curve is declared "broken" or "safe". Every deployed target-field estimate is stated strictly as an `(operations, peak_RAM_TiB)` pair conditional on explicitly named modelling choices and gated on published-record retrodiction.
- **No transfer to non-pairing ECDLP:** Nothing in this study alters ECDLP complexity on non-pairing prime-order curves (`secp256k1`, `P-256`, `Curve25519`), where `k ~ r` renders MOV/exTNFS inapplicable.
- **Zero `PCC-*` claims minted:** All empirical measurements carry `[pcc:unverified]` markers.

## 3. Pre-registered Numeric Falsifier (`FALSIFIER-TOWER-EXTNFS-CALIBRATION`)

The study's hypotheses are **falsified** (`falsifier_triggered = true`) if **any** of the following occurs:
1. **`H-PAIR-62e9cc` split or `F_{121}` failure:** Ordered coprime split counts on `[4, 5, 6, 8, 12]` differ from `(0, 0, 2, 0, 2)`, the two independent enumerators disagree, `z^2 + 1` fails irreducibility over `F_{11}`, BSGS and index-calculus disagree on `g^s = 2`, the independent power checker rejects `g^s == 2`, `s != 12 * t` as integers, or fewer than `119 / 119` non-trivial `F_{121}^*` targets verify `g^x == h`.
2. **Tower-isomorphism or toy norm-invariant failure:** Any coprime split in `n in {6, 12}` fails exact field isomorphism / Frobenius / norm certification, or any non-coprime split `(2, 2)` / `(2, 4)` erroneously preserves irreducibility of a base-field quadratic.
3. **Published-record retrodiction failure:** The un-tuned Dickman-`rho` cost model (`cycles_per_op = 16.0`) fails to retrodict any of the `6` published anchors within `|Delta_bits| <= 5.0` bits (in which case downstream `BLS12-381`/`BN254` bit estimates are flagged uncalibrated per `LEAD-TRF-pairing-target-field-recost`).
4. **Memory-model or non-pairing control failure:** Under `M1 (Mesh)` or `M2 (AT)` any curve has lower cost than `M0 (Ops-only)`, any pairing curve fails exact `BigUint` `p^k == 1 (mod r)` and `Phi_k(p) == 0 (mod r)` certification, or either non-pairing control (`secp256k1`, `P-256`) yields `p^k == 1 (mod r)` for any `1 <= k <= 1024`.
5. **Lean 4 failure:** `lean/TowerExtnfsCalibration.lean` has `< 26` theorems, any `sorry`, or any non-standard axiom.

## 4. Runtime & Verification Gates

- Zero-dependency `#![forbid(unsafe_code)]` Rust (`cargo test --release`, `cargo clippy --all-targets -- -D warnings` with `0` warnings; bounded loops; total execution `< 35 s`, hard cap `< 40 s`).
- Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` exit `0`, `0 sorry`, standard axioms only).
- Clean-tree `tools/benchrec.py`, `/home/adamburan/work/otto/bin/otto audit --reverify` (exit `0`) + `lint-prose`, `REPORT.{md,svg,pdf}` (`< 64 KiB` each), and `tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).
