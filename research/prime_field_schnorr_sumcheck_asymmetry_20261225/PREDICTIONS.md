# Preregistered Predictions: `PRIME-SCHNORR-SUMCHECK-INTERACTIVE-PROOF-ASYMMETRY-20261225`

Frozen in Commit 1 prior to running any experiment or generating any empirical output. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Positive Control A (Schnorr Sigma, Rewinding, Nonce Reuse, & Biased-Nonce HNP)

- **P1.1 (Exact Schnorr Completeness & `O(1)` Extraction):** Across `28` prime-order `E(F_p)` curves (`12b..18b`), `1,000/1,000` honest Schnorr proofs pass verification (`O(1)` ops), `1,000/1,000` special-soundness rewinding extractions recover exact `k` (`[k_rec]G == Q`), and `1,000/1,000` nonce-reuse extractions recover exact `k` (`[k_rec]G == Q`) [pcc:unverified].
- **P1.2 (Live Biased-Nonce `HNP` LLL/Babai Sub-Rho Recovery):** With `l = 6` MSB zero bits and `m = 10` signatures (`max_swaps = 20,000`), `hnp_biased_nonce_lll_control` achieves `100%` verified `[k_rec]G == Q` recovery on `112/112` core `12b..18b` instances and `20/20` showcase `20b..24b` instances, with log-log OLS exponent `< 0.20` (far below `0.50`) and `>= 10x` speedup over matched `W = 16` `<-1>`-rho at `20b..24b` [pcc:unverified].

## Panel 2 — Positive Control B (Bulletproofs IPA & LFKN Multilinear Sumcheck)

- **P2.1 (Bulletproofs IPA Folding & Tree Rewinding):** Across `n in {4, 8, 16, 32}` (`48` instances total), `48/48` (`100%`) honest IPA proofs verify with exact `log_2(n)` compression rounds and `O(1)` final check, and `24/24` (`100%`) recursive tree-rewinding extractions for `n in {4, 8}` recover the exact original witness vectors `(a, b)` [pcc:unverified].
- **P2.2 (LFKN Multilinear Sumcheck):** Across `v in {4, 6, 8, 10}` (`d = 2` quadratic multilinear product), `200/200` honest proofs pass verification and `0/200` cheating proofs pass, demonstrating exponential `O(2^v) / O(v)` prover-to-verifier work asymmetry (`>= 100x` at `v = 10`) [pcc:unverified].

## Panel 3 — Core Cold `E(F_p)` Audit (HVZK Indistinguishability, Zero MI, & Folding Wall)

- **P3.1 (`HVZK` Simulator Indistinguishability & Zero Shannon Leakage):** Across `28` curves (`14,000` real vs `14,000` secret-free simulated transcripts), `14,000/14,000` (`100%`) simulated transcripts pass `[s]G == R + [c]Q`, real-vs-simulated distinguisher `AUC in [0.49, 0.51]`, and Miller–Madow bias-corrected mutual information `MI_bc < 0.01 bits` (`~0.000 bits`), whereas the calibrated `l = 6` leaky-nonce control separates cleanly with `AUC >= 0.99` and `MI_bc >= 1.5 bits` [pcc:unverified].
- **P3.2 (Bulletproofs Folding Scalar-Homomorphism Invariance):** Across `2,800` random folding challenges (`100`/curve across `28` curves), `2,800/2,800` (`100%`) verify `[u^{-1}]G + [u]Q == [(u^{-1} + u*k) mod N]G`, and the folded key distribution remains uniform (`chi^2/df in [0.4, 2.0]`, zero rank gain or smoothing) [pcc:unverified].

## Panel 4 — End-to-End Live ECDLP Benchmarks (`28` Curves `12b..18b`)

- **P4.1 (Zero Sub-Rho Speedup for Cold Interactive-Proof Variants):** Across `28` cold prime-order `E(F_p)` curves (`12b..18b`, `112` solves per arm, `100%` verified `[k_rec]G == Q`), `pollard_rho_w16_neg`, `schnorr_sim_collision_rho`, and `bulletproof_folded_rho` all exhibit `Omega(sqrt(N))` log-log OLS exponents in `[0.42, 0.58]`, while `pollard_rho_w16_neg` strictly beats both cold interactive-proof variants in `fmul_eq` and wall time on `28/28` curves (`> 1.0x` overhead for both variants), in sharp contrast to `hnp_biased_nonce_lll_control` (`OLS < 0.20`) [pcc:unverified].

## Panel 5 — Core Lean 4 Formalization

- **P5.1 (Zero-Dep Lean 4 Formalization):** `lean/SchnorrSumcheckAsymmetry.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 105` public theorems, `0 sorry`, zero external dependencies, no custom `axiom`, and no `native_decide` [pcc:unverified].
