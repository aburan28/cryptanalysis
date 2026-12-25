# Pre-Registered Predictions (`S3-BATCH-ROOT-VS-MITM-20261222`)

Frozen before any measurement on branch `research/prime-s3-batch-root-vs-mitm-20261222` `[pcc:unverified]`.

- **P1 (correctness):** All 4 arms achieve `100%` verified `[x]G == Q` across Stream A and Stream A' at `p in {16, 18, 20}` bits (96/96 cold solves) `[pcc:unverified]`.
- **P2 (`s3_mitm_join` dominates `s3_ec_add_hash` and `s3_semaev_quad`):** At `p = 20` bits, `s3_mitm_join` has strictly lower median cold total `ns/solve` AND strictly lower median `ops30` than both `s3_ec_add_hash` and `s3_semaev_quad` on both Stream A and Stream A' `[pcc:unverified]`.
- **P3 (`s3_ec_add_hash` beats `s3_semaev_quad`):** Direct Montgomery-batched EC addition avoids per-pair Euler residuosity exponentiation and Tonelli–Shanks square roots, so `s3_ec_add_hash` has lower median `ops30` and lower median `ns/solve` than `s3_semaev_quad` at `p = 20` bits `[pcc:unverified]`.
- **P4 (`cyclefree_pollard_rho` dominates all `S_3` arms):** At `p = 20` bits, `cyclefree_pollard_rho` (`W=16`) achieves strictly lower median `ns/solve` and strictly lower median `ops30` than all three `S_3` arms by more than `10x` on both streams `[pcc:unverified]`.
- **P5 (Lean 4 proof):** `lean/S3Vieta.lean` builds cleanly under `leanprover/lean4:v4.34.1` with `0 sorry` and standard axioms only `[pcc:unverified]`.

## Falsifier

`s3_semaev_quad` or `s3_ec_add_hash` beats `s3_mitm_join` in cold total `ns/solve` AND `ops30` at `p = 20` bits OR any `S_3` arm beats `cyclefree_pollard_rho` at `p = 20` bits with `100%` `[x]G == Q`.
