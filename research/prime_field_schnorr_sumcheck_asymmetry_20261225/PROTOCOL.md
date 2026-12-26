# Protocol: Wave 83B — Interactive-Proof & Zero-Knowledge Verification Asymmetry on Prime-Field `E(F_p)` (`PRIME-SCHNORR-SUMCHECK-INTERACTIVE-PROOF-ASYMMETRY-20261225`)

- **Study ID:** `PRIME-SCHNORR-SUMCHECK-INTERACTIVE-PROOF-ASYMMETRY-20261225`
- **Experiment ID:** `EXP-PSSI-001`
- **Date Frozen:** `2026-12-26`
- **Seed Manifest:** `research/prime_field_schnorr_sumcheck_asymmetry_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Scientific Objective

This study investigates the **Interactive-Proof & Zero-Knowledge Verification Asymmetry** on prime-order short-Weierstrass elliptic curves `E(F_p)`: why interactive proof systems over `E(F_p)` can verify discrete-logarithm knowledge in `O(1)` (`Schnorr`) or fold `n`-dimensional witness relations in `O(log n)` (`Bulletproofs IPA`) and extract secrets in `O(1)` via rewinding or polynomial-time biased-nonce lattices (`HNP`), yet yield **zero Shannon information (`0.000 bits`)** and **zero sub-rho speedup** on a cold public key `Q = [k]G` without a live rewound prover or leaky nonce [pcc:unverified].

The study executes five independent experimental and formal panels:

1. **Panel 1 — Positive Control A (Exact Schnorr Sigma Protocol, `O(1)` Rewinding Extraction, Nonce-Reuse Extraction, & Live Biased-Nonce `HNP` LLL/Babai Sub-Rho Recovery):**
   Verifies `1,000/1,000` honest Schnorr proofs (`O(1)`), `1,000/1,000` exact `O(1)` special-soundness rewinding extractions, `1,000/1,000` exact `O(1)` nonce-reuse extractions across `28` prime-order curves (`12b..18b`), and live biased-nonce `HNP` LLL/Babai recovery (`l = 6` MSB zero bits, `m = 10` signatures, `max_swaps = 20,000`) across `12b..18b` (`112` solves) plus a `20b..24b` showcase (`20` solves), demonstrating `OLS < 0.20 << 0.50` and `10x..100x+` speedup over matched `W = 16` `<-1>`-rho at `18b..24b` [pcc:unverified].
2. **Panel 2 — Positive Control B (Exact Recursive `O(log n)` Bulletproofs `IPA` & Exact LFKN Multilinear Sumcheck over `F_p`):**
   - Exact zero-dep Bulletproofs Inner-Product Argument (`IPA`) over `E(F_p)` for `n in {4, 8, 16, 32}` (`12` instances per `n` -> `48` instances): verifies `100%` honest acceptance, `O(log n)` round compression, `O(1)` final check, and `100%` (`24/24`) recursive tree-rewinding witness recovery for `n in {4, 8}` [pcc:unverified].
   - Exact zero-dep LFKN Multilinear Sumcheck over `F_p` (`v in {4, 6, 8, 10}`, degree `d = 2` quadratic multilinear product): verifies `200/200` honest-prover acceptance, `0/200` cheating-prover acceptance, and `O(v)` vs `O(2^v)` exponential prover/verifier asymmetry [pcc:unverified].
3. **Panel 3 — Core Cold Prime-Field `E(F_p)` Audit (`HVZK` Simulator Indistinguishability, Zero-Transcript Mutual Information, & Folding-Without-Witness Wall):**
   - **3A (`14,000` real vs `14,000` secret-free simulated transcripts across `28` curves `12b..18b`):** Verifies `100%` (`14,000/14,000`) simulator validity `[s]G == R + [c]Q`, indistinguishability `AUC in [0.49, 0.51]`, and Miller–Madow bias-corrected mutual information `MI_bc ~ 0.000 bits` vs calibrated leaky-nonce control (`l = 6` MSB zero bits, `AUC ~ 1.0`, `MI_bc >> 0.5 bits`) [pcc:unverified].
   - **3B (`2,800` Bulletproofs folding challenges across `28` curves):** Verifies `100%` (`2,800/2,800`) exact scalar-homomorphism invariance `[u^{-1}]G + [u]Q == [(u^{-1} + u*k) mod N]G` and confirms uniform `Q_fold` distribution (`chi^2/df ~ 1.0`, zero smoothing, zero rank gain) [pcc:unverified].
4. **Panel 4 — End-to-End Live ECDLP Benchmarks (`28` Cold Prime-Order `E(F_p)` Curves `12b..18b`, `100%` Verified `[k_rec]G == Q`):**
   Head-to-head comparison on identical seeded instances (`4` seeds/curve -> `112` solves per arm on `12b..18b`, plus `20` showcase solves on `20b..24b` for HNP vs rho):
   - `hnp_biased_nonce_lll_control` (leaky-nonce positive control, `OLS < 0.20 << 0.50`),
   - `pollard_rho_w16_neg` (cold `W = 16` `<-1>`-rho incumbent, `OLS ~ 0.50`),
   - `schnorr_sim_collision_rho` (colliding simulated Schnorr commitments `R_1 == +/- R_2` with `c_1 != +/- c_2`, `OLS ~ 0.50`, strict `> 1.0x` overhead vs `pollard_rho_w16_neg`),
   - `bulletproof_folded_rho` (`4`-round Bulletproofs random challenge folding before rho over a folded commitment pair, `OLS ~ 0.50`, strict `> 1.0x` overhead vs `pollard_rho_w16_neg`).
   Reports exact OLS log-log exponents with `1,000`-resample bootstrap `95%` CIs, exact `fmul_eq`, wall time, and curve win rates (`pollard_rho_w16_neg` wins `28/28` curves against every cold interactive-proof arm) [pcc:unverified].
5. **Panel 5 — Core Lean 4 Formalization (`lean/SchnorrSumcheckAsymmetry.lean`):**
   Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 105` public theorems, `0 sorry`, standard axioms only, `< 15 s` build) certifying Schnorr completeness, 2-transcript special-soundness extraction and uniqueness, constructive HVZK transcript bijection on `Fin N`, Bulletproofs inner-product folding identity and scalar-homomorphism bijection, Sumcheck round telescoping and exponential gap (`v < 2^v`), and the Non-Rewinding Transcript Underdetermination Theorem (`m` equations in `m + 1` unknowns admitting an exact solution for every candidate `k'`) [pcc:unverified].

## 2. Curve Ensemble & Deterministic Construction

All curves are deterministically generated from `SEEDS.json` (`splitmix64-v1`) over prime fields `F_p`:
- **Core Ensemble (`28` curves):** `4` prime-order curves per bit size `b in {12, 13, 14, 15, 16, 17, 18}` (`p in (2^{b-1}, 2^b)`, exact prime group order `N = #E(F_p)` verified by exact point counting and Miller–Rabin primality, generator `G` of exact order `N`).
- **HNP Showcase Ensemble (`5` curves):** `1` prime-order curve per bit size `b in {20, 21, 22, 23, 24}` (`N` prime, verified via baby-step giant-step Hasse-interval order determination and exact order check `[N]G == O`), used to benchmark `hnp_biased_nonce_lll_control` against `pollard_rho_w16_neg` in the `10x..100x+` speedup regime [pcc:unverified].

## 3. Exact Cost Accounting

- Every field multiplication and squaring over `F_p` is counted as `1 fmul_eq`; every field inversion over `F_p` is counted as `10 fmul_eq` (standard projective/affine equivalence charge).
- Every LLL/Babai scalar arithmetic operation in the HNP control is charged explicitly (`1 fmul_eq` per scalar mul/div/dot step) alongside the `m = 10` Schnorr signature evaluations.
- Every live ECDLP solve across Panels 1 and 4 must pass exact elliptic-curve verification `[k_rec]G == Q` and `k_rec == k_true`.

## 4. Invalidation & Hygiene Rules

- `SEEDS.json` is frozen at Commit 1 and never modified thereafter.
- Any failed honest Schnorr/IPA/Sumcheck proof, any accepted cheating Sumcheck proof, any failed `[k_rec]G == Q` verification, any LLL non-termination beyond `max_swaps = 20,000`, or any `sorry` / non-standard axiom in Lean 4 invalidates the study.
- Every empirical number, ratio, exponent, and finding in `.md`, YAML, and PR prose carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
