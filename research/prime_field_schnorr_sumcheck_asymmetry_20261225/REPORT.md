# Wave 83B Report: Interactive-Proof & Zero-Knowledge Verification Asymmetry on Prime-Field `E(F_p)` (`PRIME-SCHNORR-SUMCHECK-INTERACTIVE-PROOF-ASYMMETRY-20261225`)

- **Study ID:** `PRIME-SCHNORR-SUMCHECK-INTERACTIVE-PROOF-ASYMMETRY-20261225` (`EXP-PSSI-001`)
- **Bench Record:** `20261226T0944Z-prime-schnorr-sumcheck-asymmetry-20261225` (`commit_dirty: false`, `wall_s: 1.969 s`, `commit: e237a02a22`) [pcc:unverified]
- **Raw Evidence:** `results/measurements.json` (SHA-256 `2bd2795eb9050d66355c2b3d7e7414544f580697184069467ad7d3f9fe020598`) [pcc:unverified]
- **Visual Summary:** `REPORT.svg`, `REPORT.pdf` (generated from `results/measurements.json` via `render_report.py`)
- **Lean 4 Formalization:** `lean/SchnorrSumcheckAsymmetry.lean` (`leanprover/lean4:v4.34.1`, `147` public theorems, `0 sorry`, zero external dependencies, `lake build` `3.92 s`, SHA-256 `ea93fe4a6abab67f35585b49f11d1ea3e9cdd804c3098b64e296897f71686c3c`) [pcc:unverified]
- **Verdict:** **Confirmed Verification-vs-Inversion Asymmetry (`falsifier_triggered: false`)** — interactive proof systems over `E(F_p)` verify discrete-log knowledge in `O(1)` (`Schnorr`), compress `n`-vectors in `O(log n)` (`Bulletproofs IPA`), verify `2^v`-sums in `O(v)` (`LFKN Sumcheck`), and extract `k` in `O(1)` via rewinding/nonce reuse or polynomial time (`OLS 0.0721`) under `6`-bit nonce leakage (`HNP`), yet cold non-rewinding transcripts emit **`0.00000 bits`** of Shannon mutual information and yield **zero sub-rho speedup** (`pollard_rho_w16_neg` beats all cold interactive-proof variants on **`28/28`** curves in both `fmul_eq` and wall time) [pcc:unverified].

---

## Executive Summary

1. **Panel 1 — Positive Control A (Schnorr Sigma Protocol, `O(1)` Rewinding/Reuse, & Biased-Nonce `HNP` LLL/Babai):**
   - Across `28` prime-order curves (`12b..18b`), **`1,000/1,000`** honest Schnorr proofs pass verification (`529.1` mean `fmul_eq`), **`1,000/1,000`** exact `O(1)` special-soundness rewinding extractions recover `k` identically (`[k_rec]G == Q`), and **`1,000/1,000`** `O(1)` nonce-reuse extractions recover `k` identically [pcc:unverified].
   - Under `l = 6` MSB zero-bit biased nonces (`m = 10` signatures, `max_swaps = 20,000`, `0` swap-cap hits), Kannan-LLL + Babai CVP recovers **`112/112`** core `12b..18b` targets (`OLS = 0.0721 [0.0612, 0.0850] << 0.50`) and **`20/20`** `20b..24b` showcase targets (`OLS = 0.0795 [-0.0278, 0.1994]`), beating matched `W = 16` `<-1>`-rho by **`14.92x..57.13x`** in `fmul_eq` (`11.17x..54.06x` wall time) at `20b..24b` [pcc:unverified].
2. **Panel 2 — Positive Control B (Bulletproofs `IPA` & LFKN Multilinear Sumcheck):**
   - Exact zero-dep Bulletproofs `IPA` over `E(F_p)` accepts **`48/48`** (`100%`) honest instances across `n in {4, 8, 16, 32}` (`log_2(n) in {2, 3, 4, 5}` halving rounds, `O(1)` `3`-MSM final check, `1.33x..5.33x` witness-to-proof compression) and recovers **`24/24`** (`100%`) exact witness vectors `(a, b)` via recursive `2`-ary tree rewinding for `n in {4, 8}` [pcc:unverified].
   - Exact LFKN Multilinear Sumcheck over `F_p` (`p = 2^31 - 1`, degree `d = 2`) accepts **`200/200`** honest proofs and rejects **`200/200`** cheating proofs (`0/200` accepted) across `v in {4, 6, 8, 10}`, expanding prover-to-verifier work asymmetry from **`8.86x`** (`v = 4`) to **`244.97x`** (`v = 10`, theory `2^10 / 10 = 102.4x`) [pcc:unverified].
3. **Panel 3 — Core Cold `E(F_p)` Audit (`HVZK` Indistinguishability, Zero `MI_bc`, & Folding Wall):**
   - Across `28` curves (`12b..18b`), **`14,000/14,000`** real transcripts and **`14,000/14,000`** secret-free simulated transcripts pass `[s]G == R + [c]Q`, with real-vs-simulated distinguisher `AUC = 0.4992` (`max |AUC - 0.50| = 0.0050` across `R_x, c, s`, and combined score) and bias-corrected mutual information **`MI_bc(s; c*k mod N) = 0.00000 bits`** (`MI_bc(s; k) = 0.00000 bits`, `MI_bc(R_x; k) = 0.00044 bits`) [pcc:unverified].
   - The calibrated `l = 6` leaky-nonce control (`14,000/14,000` valid) separates cleanly with **`MI_bc = 3.4578 bits`**, residual **`AUC = 0.9919`**, and key-free `m = 10` HNP shortest-vector **`AUC = 1.0000`** (`0.608` leaky vs `9.092` simulated ratio) [pcc:unverified].
   - Across **`2,800/2,800`** random Bulletproofs folding challenges `u`, `[u^{-1}]G + [u]Q == [(u^{-1} + u*k) mod N]G` holds identically while `k_fold` and `Q_fold.x` remain uniform (`chi^2/df = 0.579` and `0.891`, mean `min(k_fold, N - k_fold)/N = 0.2481`) [pcc:unverified].
4. **Panel 4 — Head-to-Head Live E2E ECDLP Benchmarks (`28` Curves `12b..18b`, `448/448` Exact `[k_rec]G == Q` `[pcc:unverified]`):**
   - All cold interactive-proof arms remain locked on the `Omega(sqrt(N))` wall: `pollard_rho_w16_neg` `OLS = 0.4897 [0.4164, 0.5577]`, `schnorr_sim_collision_rho` `OLS = 0.5087 [0.4260, 0.5815]` (`1.70x..1.95x`, mean `1.87x`), and `bulletproof_folded_rho` `OLS = 0.5462 [0.4505, 0.6502]` (`1.32x..5.25x`, mean `3.69x`), whereas `hnp_biased_nonce_lll_control` drops to `OLS = 0.0721 [0.0612, 0.0850]` [pcc:unverified].
   - Cold `pollard_rho_w16_neg` strictly beats both cold interactive-proof arms on **`28/28`** curves in `fmul_eq` and **`28/28`** curves in wall time [pcc:unverified].
5. **Panel 5 — Core Lean 4 Formalization (`147` Theorems, `0 sorry`):**
   - `lean/SchnorrSumcheckAsymmetry.lean` machine-checks Schnorr completeness, 2-transcript rewinding & nonce-reuse extraction, constructive `Fin N` HVZK bijection, general-length Bulletproofs inner-product folding identity & tree-rewinding inversion, degree-2 Sumcheck Schwartz–Zippel soundness & exponential gap `v < 2^v`, and the **Non-Rewinding Transcript Underdetermination Theorem** (`m` equations in `m + 1` unknowns admitting a unique consistent nonce vector for every candidate `k' in Fin N`) [pcc:unverified].

---

## 1. Panel 1: Schnorr Positive Controls & Live Biased-Nonce `HNP` Showcase (`20b..24b`)

All values tagged `[pcc:unverified]`:

| Showcase Curve | Bits | Prime Order `N` | HNP Pass | HNP `fmul_eq` | HNP Wall (`us`) | Max LLL Swaps | Rho `fmul_eq` | Rho Wall (`us`) | Rho/HNP `fmul` | Rho/HNP Wall |
|:---|---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|
| `E20b_hnp` | 20 | `573,247` | `4/4` | `4,217.8` | `41.6` | `246` | `62,940.5` | `464.6` | **`14.92x`** | `11.17x` |
| `E21b_hnp` | 21 | `1,940,269` | `4/4` | `5,532.8` | `52.4` | `352` | `105,650.8` | `833.9` | **`19.10x`** | `15.92x` |
| `E22b_hnp` | 22 | `2,355,557` | `4/4` | `5,374.2` | `45.6` | `335` | `144,268.8` | `1,108.0` | **`26.84x`** | `24.28x` |
| `E23b_hnp` | 23 | `4,998,547` | `4/4` | `5,394.5` | `45.6` | `310` | `308,211.2` | `2,465.7` | **`57.13x`** | `54.06x` |
| `E24b_hnp` | 24 | `8,887,661` | `4/4` | `5,303.8` | `55.3` | `309` | `296,217.8` | `2,522.0` | **`55.85x`** | `45.60x` |

- Core Schnorr controls (`28` curves, `12b..18b`): **`1,000/1,000`** honest verifications (`529.1` mean `fmul_eq`), **`1,000/1,000`** `O(1)` special-soundness rewinding extractions (`3` scalar ops), and **`1,000/1,000`** `O(1)` nonce-reuse extractions (`0` swap-cap hits across all `132` HNP LLL solves) [pcc:unverified].

---

## 2. Panel 2: Bulletproofs `O(log n)` IPA Folding & LFKN Multilinear Sumcheck

### 2.1 Bulletproofs Inner-Product Argument (`E(F_p)`, `48` Instances)

All values tagged `[pcc:unverified]`:

| Vector `n` | Rounds `log_2(n)` | Honest Pass | Witness Elems | Proof Elems | Compression | Final Check MSM | Tree-Rewind Recovery |
|---:|---:|:---:|---:|---:|---:|---:|:---:|
| `4` | `2` | `12/12` | `8` | `6` | `1.33x` | `3` (`O(1)`) | **`12/12`** |
| `8` | `3` | `12/12` | `16` | `8` | `2.00x` | `3` (`O(1)`) | **`12/12`** |
| `16` | `4` | `12/12` | `32` | `10` | `3.20x` | `3` (`O(1)`) | — |
| `32` | `5` | `12/12` | `64` | `12` | `5.33x` | `3` (`O(1)`) | — |

### 2.2 LFKN Multilinear Sumcheck (`F_p`, `p = 2^31 - 1`, `d = 2`, `400` Instances)

All values tagged `[pcc:unverified]`:

| Variables `v` | Domain `2^v` | Honest Accept | Cheating Accept | Mean Prover Ops | Mean Verifier Round Ops | Op Asymmetry | Theory `2^v / v` |
|---:|---:|:---:|:---:|---:|---:|---:|---:|
| `4` | `16` | `50/50` | `0/50` | `257.0` | `29.0` | **`8.86x`** | `4.00x` |
| `6` | `64` | `50/50` | `0/50` | `1,073.0` | `43.0` | **`24.95x`** | `10.67x` |
| `8` | `256` | `50/50` | `0/50` | `4,337.0` | `57.0` | **`76.09x`** | `32.00x` |
| `10` | `1,024` | `50/50` | `0/50` | `17,393.0` | `71.0` | **`244.97x`** | `102.40x` |

---

## 3. Panel 3: Cold `E(F_p)` HVZK Indistinguishability & Bulletproofs Folding Audit (`28` Curves)

All values tagged `[pcc:unverified]`:

| Audit Observable | Honest Cold `E(F_p)` | Calibrated Leaky-Nonce Control (`l = 6`) | Target / Interpretation |
|:---|---:|---:|:---|
| Transcript validity `[s]G == R + [c]Q` | `14,000/14,000` real, `14,000/14,000` sim | `14,000/14,000` valid | `100%` exact simulator parity |
| Real vs Sim `AUC` (`R_x / c / s / combined`) | `0.4970 / 0.5016 / 0.5050 / 0.4992` | `0.9919` (residual), **`1.0000`** (key-free HNP) | Inside `[0.49, 0.51]` vs `~1.0` control |
| Bias-corrected `MI_bc(s; c*k mod N)` | **`0.00000 bits`** | **`3.45784 bits`** | Zero Shannon leakage vs `>> 0.5b` |
| Bias-corrected `MI_bc(R_x; k)` / `MI_bc(s; k)` | `0.00044 bits` / `0.00000 bits` | — | Statistical independence of `(R, c, s)` and `k` |
| Key-free `m = 10` HNP short-vector ratio | `9.0922` (simulated) | `0.6082` (leaky) | `14.95x` lattice-norm separation |
| Bulletproofs folding exactness (`2,800` trials) | **`2,800/2,800`** (`100%`) | — | Exact `[u^{-1}]G + [u]Q == [u^{-1} + u k]G` |
| Folded key uniformity (`chi^2/df` `k_fold` / `Q_fold.x`) | `0.5790` / `0.8907` (mean dist `0.2481`) | — | Uniform over `E(F_p)`, zero rank gain |

---

## 4. Panel 4: Head-to-Head Live E2E ECDLP Benchmarks (`28` Curves `12b..18b`, `112` Solves/Arm)

All values tagged `[pcc:unverified]`:

| Arm | Exact Pass | OLS Slope (`fmul_eq`) | Bootstrap `95%` CI | `R^2` | Mean Ratio vs Rho | Rho Win Rate (`fmul` / Wall) |
|:---|:---:|---:|:---:|---:|---:|:---:|
| **`hnp_biased_nonce_lll_control`** | `112/112` | **`0.0721`** | `[0.0612, 0.0850]` | `0.854` | `0.20x` at `18b` (`5.1x` speedup `[pcc:unverified]`) | Positive control (`l = 6`) |
| **`pollard_rho_w16_neg`** (incumbent) | `112/112` | **`0.4897`** | `[0.4164, 0.5577]` | `0.849` | `1.00x` (baseline) | — |
| `schnorr_sim_collision_rho` | `112/112` | `0.5087` | `[0.4260, 0.5815]` | `0.845` | `1.87x` (`min 1.70x`) | **`28/28`** / **`28/28`** |
| `bulletproof_folded_rho` | `112/112` | `0.5462` | `[0.4505, 0.6502]` | `0.838` | `3.69x` (`min 1.32x`) | **`28/28`** / **`28/28`** |

### Per-Bit-Size Breakdown (`12b..18b`, `4` Curves x `4` Seeds = `16` Solves per Row `[pcc:unverified]`)

| Bits | `hnp_lll` `fmul_eq` (`us`) | `rho_w16_neg` `fmul_eq` (`us`) | `schnorr_sim_rho` `fmul_eq` (ratio) | `bp_folded_rho` `fmul_eq` (ratio) |
|---:|---:|---:|---:|---:|
| `12b` | `3,338.7` (`28.7`) | `2,330.4` (`12.0`) | `4,174.4` (`1.78x`) | `10,204.8` (`4.43x`) |
| `13b` | `3,333.4` (`27.4`) | `3,598.6` (`19.6`) | `6,619.8` (`1.83x`) | `7,335.7` (`2.15x`) |
| `14b` | `3,473.2` (`28.0`) | `4,824.3` (`26.9`) | `9,039.9` (`1.86x`) | `15,108.7` (`3.28x`) |
| `15b` | `3,706.4` (`29.5`) | `7,177.7` (`41.5`) | `13,616.2` (`1.89x`) | `17,161.4` (`2.70x`) |
| `16b` | `4,023.4` (`32.7`) | `7,139.9` (`43.2`) | `13,502.9` (`1.88x`) | `31,254.4` (`5.25x`) |
| `17b` | `4,120.6` (`33.2`) | `12,162.6` (`76.5`) | `23,427.7` (`1.92x`) | `56,898.6` (`4.76x`) |
| `18b` | `4,368.4` (`35.8`) | `22,233.2` (`144.2`) | `43,316.0` (`1.95x`) | `71,357.4` (`3.29x`) |

---

## 5. Panel 5: Zero-Dependency Core Lean 4 Formalization (`147` Theorems, `0 sorry`)

Compiled cleanly under `leanprover/lean4:v4.34.1` in `3.92 s` (`0 sorry`, `0` custom `axiom`, `0` `native_decide`) in `lean/SchnorrSumcheckAsymmetry.lean` [pcc:unverified]:

- **Section 1 (39 theorems):** Abstract `FieldLike`, `AbGroup`, and `ScalarAction` cancellation, distributivity, integral-domain property, and negation laws [pcc:unverified].
- **Section 2 (14 theorems):** `schnorr_honest_complete`, `schnorr_sim_always_verifies`, `schnorr_verify_unique_R`, `schnorr_verify_iff_eq_sim`, `schnorr_honest_eq_sim`, and transcript additive/scalar homomorphisms [pcc:unverified].
- **Section 3 (16 theorems):** `schnorr_special_soundness_extract`, `schnorr_special_soundness_unique`, `schnorr_group_rewinding_extract`, `schnorr_nonce_reuse_extract`, `schnorr_sim_collision_extract`, `schnorr_neg_collision_extract`, `schnorr_distinct_nonce_extract_error`, and exact `Int`/modular extraction [pcc:unverified].
- **Section 4 (16 theorems):** Constructive **HVZK Transcript Bijection Theorem** (`hvzk_inv_left`, `hvzk_inv_right`, `hvzk_fwd_bijective`, `hvzk_pair_bijective`, `hvzk_key_indistinguishability_bijection`, `hvzk_real_sim_exact_support_match`) proving identical uniform cardinalities and zero mutual information on `Fin N` [pcc:unverified].
- **Section 5 (20 theorems):** General-length **`bulletproof_ipa_folding_identity`**, `bulletproof_scalar_homomorphism`, `bulletproof_fold_scalar_bijective` (uniform key preservation), `bulletproof_fold_two_rounds_affine`, `bulletproof_fold_unfold_exact`, and `bulletproof_tree_rewind_extract_aR` / `aL` [pcc:unverified].
- **Section 6 (20 theorems):** Quadratic `evalQuad` algebra, degree-2 Schwartz–Zippel uniqueness (`quad_zero_of_three_roots`, `sumcheck_two_polys_agree_at_most_two`), cheating-prover discrepancy (`sumcheck_cheating_forces_poly_diff`), and exponential gap (`nat_lt_two_pow` `v < 2^v`, `nat_sq_lt_two_pow`, `sumcheck_v10_asymmetry_gt_100`, `ipa_proof_smaller_than_witness`) [pcc:unverified].
- **Section 7 (22 theorems):** **Non-Rewinding Transcript Underdetermination Theorem** (`non_rewinding_underdetermination_exists`, `non_rewinding_solution_bijection`, `non_rewinding_mod_zero_elimination`, `non_rewinding_group_underdetermination`) proving `m` distinct-nonce transcripts leave every candidate `k' in Fin N` identically consistent, alongside exact HNP bounded-nonce inequalities and cold-overhead strict monotonicity [pcc:unverified].

---

## 6. Mechanistic Conclusion

Interactive proof systems on prime-order `E(F_p)` separate **verification/folding** from **inversion** through one structural invariant: every honest transcript `(R, c, s)` introduces a fresh independent masking scalar `r` (or in Bulletproofs, an invertible affine key reparameterization `k |-> u^{-1} + u*k`), leaving `m` cold equations in `m + 1` unknowns (`Non-Rewinding Transcript Underdetermination`) and inducing a constructive bijection on `Fin N` (`HVZK Bijection`) with `0.00000 bits` of mutual information [pcc:unverified]. Fast extraction (`O(1)` rewinding/reuse or `OLS 0.0721` biased-nonce HNP) requires breaking that independence via a live rewindable prover or nonce-entropy leakage; on a cold public key `Q = [k]G`, simulating Schnorr collisions or applying Bulletproofs challenge folding merely adds constant-factor EC overhead (`1.87x` and `3.69x`) atop the unchanged `Omega(sqrt(N))` Pollard-rho floor (`28/28` curves won by `pollard_rho_w16_neg`) [pcc:unverified].
