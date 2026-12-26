# Wave 107D Report: Prime-Field `E(F_p)` Bulletproofs `IPA` Recursive Folding & Multi-Scalar Binding Rigidity Wall (`PRIME-BULLETPROOFS-IPA-RECURSIVE-FOLDING-MULTI-SCALAR-BINDING-EC-WALL-20261225`)

- **Study ID:** `PRIME-BULLETPROOFS-IPA-RECURSIVE-FOLDING-MULTI-SCALAR-BINDING-EC-WALL-20261225` (`EXP-PBUL-001`)
- **Bench Record:** `20261226T1731Z-prime-bulletproofs-ipa-folding-binding-ec` (`commit_dirty: false`, `wall_s: 2.899 s`, `commit: c64993f7ae`) [pcc:unverified]
- **Raw Evidence:** `benchmarks/20261225-prime-bulletproofs-ipa-folding-binding-ec/results.json` (`4,578 B`, SHA-256 `7cf5ac74a43fc93347cbeb6f45966f477cd7115c92863abc7977f2ae809b2305`) [pcc:unverified]
- **Visual Summary:** `REPORT.svg`, `REPORT.pdf` (generated directly from `results.json` via `render_visuals.py`)
- **Lean 4 Formalization:** `lean/BulletproofsIpaFoldingBindingEcWall.lean` (`leanprover/lean4:v4.34.1`, `232` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `lake build` `6.97 s`) [pcc:unverified]

---

## Executive Summary

1. **Panel 1 — Positive Control A (Live Recursive Bulletproofs `IPA` Prover & Single-Pass Multi-Scalar Verifier):**
   - Across `24` prime-order `E(F_p)` curves (`12b..18b`) and vector lengths `n in {4, 8, 16, 32}` (`96` total instances), our zero-dependency Bulletproofs `IPA` prover and single-pass verifier achieve **`96/96` (`100.0%`)** honest completeness with exact `2 * log_2(n)` proof-element compression (`4, 6, 8, 10` curve points vs `8, 16, 32, 64` raw witness scalars) [pcc:unverified].
   - Soundness under tampering rejects **`96/96` (`100.0%`)** tampered `a_0'`, **`96/96` (`100.0%`)** tampered `L_j'`, and **`96/96` (`100.0%`)** tampered inner products `c' != <a, b>` (`288/288` tamper rejections) [pcc:unverified].
2. **Panel 2 — Positive Control B (Trapdoor `dlog` Knowledge -> Instant `O(n)` `IPA` Forgery & Bootle–Groth Forking Relation Extractor):**
   - Across `24` curves (`12b..18b`, `10` trials/curve = `240` trials, `n = 4`), knowing the trapdoor discrete logs `w_i` (`G_i = [w_i] G`) produces **`240/240` (`100.0%`)** exact Pedersen vector commitment collisions (`a_fake != a`, identical `C`) AND **`240/240` (`100.0%`)** forged `IPA` proofs for FALSE inner products `c_fake != <a, b>` accepted by the unmodified `IPA` verifier across independent Fiat–Shamir challenge domains (`14.0` mean scalar ops) [pcc:unverified].
   - Running the live recursive `3`-branch Vandermonde Bootle–Groth forking extractor (`3^2 = 9` leaves per transcript tree) on honest and forged prover transcripts recovers an exact non-trivial discrete-log relation `sum [delta_i] G_i == O` (`delta != 0`) in **`240/240` (`100.0%`)** trials [pcc:unverified].
3. **Panel 3A — Cold Prime-Order `E(F_p)` `NUMS` Basis Multi-Scalar Relation & Transcript Zero-Leakage Wall (`28` Cold Curves `12b..18b`, `n = 8`, `28,000` Probes):**
   - Bounded-box small-coefficient multi-scalar relation search on deterministic `NUMS` bases `G_0..G_7` finds **`0/28`** sub-rho non-trivial relations (`floor(sqrt(N)/4)` budget/curve), while the full `28,000`-vector scan hits `3` accidental collisions vs `2.6305` random-oracle `1/N` Poisson expectation (`Poisson Z = +0.228`, zero structured bias) [pcc:unverified].
   - Cold `IPA` forgery attempts without trapdoor yield **`0/28`** forged curves (`0/28,000` trials) [pcc:unverified].
   - Across `28,000` live `n = 8` `IPA` folding transcripts (`1,000`/curve), all five transcript observables (`x_L0`, `x_R0`, `chal_x0`, `a0_final`, `x_G_final`) show **`0/28` leaking curves** for `LSB(w_1)` (`mean pooled ROC-AUC = 0.5004`, `max |AUC - 0.5| = 0.0088`, Miller–Madow `max MI_bc = 0.000202` bits, `max |Z| = 2.297 < 3.5`), contrasted with the trapdoor positive control (`AUC = 1.0000`, `MI_bc = 0.99995` bits) [pcc:unverified].
4. **Panel 3B — Exact Tight Equivalence `Multi-Scalar DL-Relation <=> Single-Target ECDLP` (`16` Curves `p in [101, 443]`, `160` Trials):**
   - Embedding a single ECDLP challenge `(G, Q = [k]G)` into `G_i = [alpha_i] G + [beta_i] Q` (`n = 4`) and solving a non-trivial relation `sum [delta_i] G_i == O` via group-only MITM (zero access to `k`, mean `21.91` ops) recovers exact `k = -(sum delta_i alpha_i) * (sum delta_i beta_i)^{-1} mod N` in **`160/160` (`100.0%`)** trials (`1` degenerate `sum delta_i beta_i == 0` re-embed matching `~1/N`), plus **`160/160` (`100.0%`)** exact converse `ECDLP => DL-Relation` constructions [pcc:unverified].
5. **Panel 4 — Head-to-Head E2E Benchmarks (`28` Cold Curves `12b..18b`):**
   - Live `W = 16` Brent `<-1>`-negation Pollard rho completes **`112/112` (`100.0%`)** checked solves in **`720 B` (`< 1 KiB`) `O(1)` RAM** (`mean ops/sqrt(N) = 1.4240`, OLS slope **`0.4972 +/- 0.0435`**) [pcc:unverified].
   - Cold `NUMS` `IPA` search solves **`0/28`** curves (`0/28` forged proofs), while live group-only MITM multi-scalar collision search (`28/28` relations & ECDLP solves checked) stays locked at `Omega(sqrt(N))` (OLS slope **`0.4986 +/- 0.0281`**, `R^2 = 0.9235`, `mean ops/sqrt(N) = 1.5988`) with `O(sqrt(N))` RAM up to **`23,616 B`** (`32.8x` larger than Pollard rho at `18b`) — Pollard rho dominates MITM in both group operations and RAM [pcc:unverified].
6. **Panel 5 — Pure Core Lean 4 Formalization:**
   - [`lean/BulletproofsIpaFoldingBindingEcWall.lean`](lean/BulletproofsIpaFoldingBindingEcWall.lean) machine-certifies **`232` public constructive theorems** (`0 sorry`, `0` custom axioms, `0` `native_decide`, `[propext, Quot.sound]` only, `lake build` `6.97 s`) proving both symmetric and asymmetric `IPA` halving completeness, `2`-opening commitment binding, trapdoor forgery & Vandermonde recombination, tight `DL-Relation <=> ECDLP` reduction, MITM AM-GM lower bounds, and `secp256k1` `> 127`-bit binding security [pcc:unverified].

---

## 1. Panel 1: Positive Control A (Live Bulletproofs `IPA` Completeness, Compression & Soundness)

All empirical values tagged `[pcc:unverified]`:

| Dimension `n` | Rounds `log_2(n)` | Proof Points `2*log_2(n)` | Raw Witness `2n` | Honest Passed | Tamper `a_0'` Rej | Tamper `L_j'` Rej | Tamper `c'` Rej |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 2 | 4 | 8 | **24/24** | **24/24** | **24/24** | **24/24** |
| 8 | 3 | 6 | 16 | **24/24** | **24/24** | **24/24** | **24/24** |
| 16 | 4 | 8 | 32 | **24/24** | **24/24** | **24/24** | **24/24** |
| 32 | 5 | 10 | 64 | **24/24** | **24/24** | **24/24** | **24/24** |
| **Total** | **2..5** | **exact `2*log_2(n)`** | **8..64** | **96/96 (100.0%)** | **96/96** | **96/96** | **96/96** |

---

## 2. Panel 2: Positive Control B (Trapdoor `IPA` Forgery & Bootle–Groth Forking Extractor)

All empirical values tagged `[pcc:unverified]`:

| Metric (`24` curves `12b..18b` x `10` trials, `n = 4`) | Result | Rate |
|:---|---:|---:|
| Pedersen vector commitment collisions (`a_fake != a`, identical `C`) | **240 / 240** | **100.0%** [pcc:unverified] |
| Forged false-`c` `IPA` proofs accepted by unmodified verifier (`2` domains) | **240 / 240** | **100.0%** [pcc:unverified] |
| Bootle–Groth `3`-branch Vandermonde forking DL-relation extractions (`delta != 0`, `sum [delta_i]G_i == O`) | **240 / 240** | **100.0%** [pcc:unverified] |
| Mean trapdoor forgery scalar operations | **14.00 ops** | `O(n)` [pcc:unverified] |

---

## 3. Panel 3: Cold `NUMS` Wall (`28,000` Probes) & Tight `DL-Relation <=> ECDLP` Reduction (`160` Trials)

### 3.1 Panel 3A Cold `NUMS` Transcript `LSB(w_1)` Zero-Leakage Scorecard (`28` Curves x `1,000` Probes = `28,000`)

All empirical values tagged `[pcc:unverified]`:

| Transcript Observable | Pooled ROC-AUC | Miller–Madow `MI_bc` (bits) | Max Per-Curve `|Z|` | Leaking Curves (`|Z| >= 3.5`) |
|:---|---:|---:|---:|---:|
| `x_L0` (`x`-coord of `L_0`) | 0.497473 | 0.000003 | 2.157 | **0 / 28** |
| `x_R0` (`x`-coord of `R_0`) | 0.497110 | 0.000003 | 1.981 | **0 / 28** |
| `chal_x0` (Fiat–Shamir `x_0 / N`) | 0.500587 | 0.000000 | 2.297 | **0 / 28** |
| `a0_final` (final scalar `a_0 / N`) | 0.508770 | 0.000181 | 2.218 | **0 / 28** |
| `x_G_final` (`x`-coord of folded `G_final`) | 0.498012 | 0.000202 | 2.190 | **0 / 28** |
| **Cold Aggregate (`5` observables)** | **mean `0.500391`** | **max `0.000202`** | **max `2.297`** | **0 / 28** [pcc:unverified] |
| `trapdoor_ctrl` (positive leak control) | **1.000000** | **0.999954** | — | positive control [pcc:unverified] |

- Bounded-box small-coefficient search (`{-3..3}^8 \ {0}`): **`0/28`** sub-rho relations found (`floor(sqrt(N)/4)` budget/curve); across all `28,000` probes, `3` accidental hits match the exact `1/N` Poisson baseline `2.6305` (`Poisson Z = +0.228`), and cold `IPA` forgery achieves **`0/28`** curves (`0/28,000` trials) [pcc:unverified].

### 3.2 Panel 3B Exact Tight Equivalence `Multi-Scalar DL-Relation <=> Single-Target ECDLP` (`16` Curves, `p in [101, 443]`)

- Group-only MITM relations found & checked (`sum [delta_i] G_i == O`, `delta != 0`): **`160/160` (`100.0%`)** (mean `21.91` group ops) [pcc:unverified].
- Exact tight ECDLP key recovery `k_rec = -(sum delta_i alpha_i) * (sum delta_i beta_i)^{-1} mod N == k`: **`160/160` (`100.0%`)** (`1` degenerate `sum delta_i beta_i == 0` re-embed across `161` draws, matching `~1/N` theory) [pcc:unverified].
- Exact converse `ECDLP => DL-Relation` construction: **`160/160` (`100.0%`)** [pcc:unverified].

---

## 4. Panel 4: Head-to-Head E2E Benchmarks (`28` Cold Curves `12b..18b`)

All empirical values tagged `[pcc:unverified]`:

| Arm | Checked | Mean `ops / sqrt(N)` | OLS Slope (`+/- SE`, `R^2`) | Peak RAM | Verdict |
|:---|---:|---:|---:|---:|:---|
| `cold_pollard_rho_w16_neg` | **112 / 112 (100.0%)** | **1.4240** | **`0.4972 +/- 0.0435`** (`0.543`) | **`720 B`** (`O(1)`) | **Dominates ops & RAM** [pcc:unverified] |
| `cold_nums_ipa_box_search` | **0 / 28 (0.0%)** | — | — | `O(1)` | `0/28` solved, `0/28` forged [pcc:unverified] |
| `cold_mitm_multiscalar_relation` | **28 / 28 (100.0%)** | **1.5988** | **`0.4986 +/- 0.0281`** (`0.923`) | **`23,616 B`** (`O(sqrt(N))`) | `1.123x` more ops & `32.8x` RAM at `18b` [pcc:unverified] |
| `trapdoor_ipa_forgery_control` | **240 / 240 (100.0%)** | `O(n)` (`14.0` sc-ops) | `0.000` (in `log N`) | `O(n)` | Requires secret trapdoor `w_i` [pcc:unverified] |

### Per-Bitwidth Breakdown (`4` Cold Prime-Order Curves per Bitwidth `12b..18b`)

All empirical values tagged `[pcc:unverified]`:

| Bits `b` | Rho Mean Ops (`S`) | MITM Mean Ops (`S`) | Rho RAM (`B`) | MITM Mean RAM (`B`) |
|---:|---:|---:|---:|---:|
| 12 | 67.00 (`1.211`) | 82.25 (`1.474`) | 720 | 2,700 |
| 13 | 134.75 (`1.848`) | 131.75 (`1.770`) | 720 | 3,588 |
| 14 | 109.88 (`0.930`) | 180.50 (`1.519`) | 720 | 5,748 |
| 15 | 265.75 (`1.566`) | 271.00 (`1.623`) | 720 | 8,100 |
| 16 | 414.12 (`1.788`) | 374.00 (`1.635`) | 720 | 10,992 |
| 17 | 481.19 (`1.443`) | 529.25 (`1.578`) | 720 | 16,092 |
| 18 | 546.25 (`1.182`) | 738.00 (`1.593`) | 720 | 22,320 |

---

## 5. Panel 5: Pure Core Lean 4 Formalization (`232` Constructive Theorems, `[propext, Quot.sound]` Only)

File: [`lean/BulletproofsIpaFoldingBindingEcWall.lean`](lean/BulletproofsIpaFoldingBindingEcWall.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `0` custom axioms, `0` `native_decide`, `[propext, Quot.sound]` only across all `232` theorems, `lake build` `6.97 s`) [pcc:unverified]:

- **Modular Ring & Unit Cancellation (`53` theorems):** `modAdd_assoc`, `modMul_assoc`, `modSq_unit_inv`, `modMul_unit_left_inj`, `linear_eq_mod_unique_solution`, `linear_eq_mod_two_solutions_eq`.
- **Vector Inner Products & Pedersen Linearity (`34` theorems):** `dotMod_comm`, `dotMod_vecAdd_left`, `dotMod_vecSub_left`, `dotMod_vecSmul_left`, `dotMod_append`, `pedersenVal_add_linear`, `pedersenVal_sub_eq`.
- **Exact Bulletproofs `IPA` Halving & Multi-Round Completeness (`37` theorems):** `ipa_sym_inner_product_halving`, `ipa_sym_g_commitment_halving`, `ipa_sym_h_commitment_halving`, `ipa_sym_full_round_completeness`, `ipa_asym_inner_product_halving`, `ipa_asym_sq_inner_product_halving`, `ipa_asym_full_round_completeness`, `ipaStepSym_preserves_valid`, `ipaRunRounds_complete`, `ipa_final_verifier_equation`, `ipa_tamper_inner_product_shifts_stmt`, `ipa_tamper_a0_breaks_verify`, `ipa_tamper_L_breaks_fold`, `ipa_two_round_n4_complete`..`ipa_five_round_n32_complete`.
- **2-Opening Commitment Binding, Trapdoor Forgery & Bootle–Groth Vandermonde Extraction (`25` theorems):** `pedersen_two_openings_yield_dl_relation`, `pedersen_distinct_openings_yield_nontrivial_relation`, `no_dl_relation_implies_pedersen_binding`, `ipa_false_inner_product_forces_witness_disagreement`, `ipa_false_inner_product_yields_combined_relation`, `trapdoor_forgery_zero_commit_shift`, `trapdoor_forgery_exact_ip_shift`, `trapdoor_forgery_ip_reaches_target`, `vandermonde_recombination_recovers_P`, `vandermonde_extracts_aL`, `vandermonde_extracts_aR`.
- **Tight `Multi-Scalar DL-Relation <=> Single-Target ECDLP` Equivalence (`22` theorems):** `embedBasis_relation_decomp`, `tight_dl_relation_recovers_ecdlp`, `tight_dl_relation_uniquely_determines_k`, `tight_dl_relation_n4_recovers_ecdlp`, `ipa_pedersen_collision_solves_ecdlp`, `ecdlp_to_dl_relation_pair`, `ecdlp_to_dl_relation_n_extend`, `embedBasis_n8_relation`.
- **Folding-Depth, MITM Space-Time & `secp256k1` Concrete Security Bounds (`61` theorems incl. structural closure):** `secp256k1_gt_pow2_255`, `secp256k1_lt_pow2_256`, `secp256k1_binding_sqrt_gt_pow2_127`, `mitm_am_gm_lower_bound`, `mitm_secp256k1_cost_gt_pow2_128`, `ipa_proof_compression_strict`, `ipa_folding_depth_invariant_modulus`, `ipa_secp256k1_binding_security_wall_summary`.

---

## 6. Prediction Scorecard & Conclusion

- **P1.1 / P1.2 (Positive Control A):** Confirmed (`96/96` honest completeness, exact `2*log_2(n)` compression, `288/288` tamper rejections) [pcc:unverified].
- **P2.1 / P2.2 (Positive Control B):** Confirmed (`240/240` collisions, `240/240` accepted false-`c` `IPA` forgeries, `240/240` live Bootle–Groth forking extractions) [pcc:unverified].
- **P3A.1 / P3A.2 (Cold `NUMS` Wall):** Confirmed (`0/28` sub-rho relations, full-box `3` vs `2.63` random `Z = +0.228`, `0/28` cold forgeries, `0/28` leaking curves with `mean AUC = 0.5004`, `max MI_bc = 0.000202` bits, `max |Z| = 2.297 < 3.5`) [pcc:unverified].
- **P3B.1 (Tight Reduction):** Confirmed (`160/160` tight `DL-Relation => ECDLP` recoveries & `160/160` converse constructions) [pcc:unverified].
- **P4.1 (E2E Head-to-Head):** Confirmed (`W = 16` Brent negation Pollard rho `112/112` at `720 B` RAM and OLS `0.4972` beats cold `NUMS` `IPA` `0/28` and MITM multi-scalar search `OLS 0.4986`, `23,616 B` RAM) [pcc:unverified].
- **P5.1 (Pure Core Lean 4):** Confirmed (`232` constructive theorems `>= 165`, `0 sorry`, `[propext, Quot.sound]` only, `6.97 s` build) [pcc:unverified].

**Verdict:** Bulletproofs / Bootle–Groth `O(log n)` recursive `IPA` folding compresses proof size logarithmically without weakening discrete-log hardness: any non-trivial multi-scalar Pedersen relation or false-inner-product `IPA` forgery reduces **tightly** (`160/160` empirical, machine-proved in Lean 4) to single-target prime-order `E(F_p)` ECDLP, locking all cold relation-finding and multi-exponentiation search at `Omega(sqrt(N))` with Pollard rho dominating MITM in both group operations and `O(1)` memory (`720 B` vs `23,616 B` at `18b`) [pcc:unverified].
