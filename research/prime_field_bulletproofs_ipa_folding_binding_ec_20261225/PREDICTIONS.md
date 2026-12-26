# Preregistered Predictions: `PRIME-BULLETPROOFS-IPA-RECURSIVE-FOLDING-MULTI-SCALAR-BINDING-EC-WALL-20261225`

Frozen in Commit 1 prior to executing any experiment. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Positive Control A (Live Recursive Bulletproofs `IPA` Prover & Verifier)

- **P1.1 (Honest Completeness & Compression):** Across all `24` prime-order curves (`12b..18b`) and `n in {4, 8, 16, 32}` (`96/96` instances), honest Bulletproofs `IPA` proofs verify `96/96` (`100.0%`) under the single-pass multi-scalar verifier with exact `2 * log_2(n)` proof-element compression (`4, 6, 8, 10` curve points) [pcc:unverified].
- **P1.2 (Soundness Under Tampering):** Across all `96/96` instances, tampering `a_0'`, `L_j'`, or claimed inner product `c' != <a, b>` is rejected `96/96` (`100.0%`) in each category (`288/288` tamper rejections) [pcc:unverified].

## Panel 2 — Positive Control B (Trapdoor `IPA` Forgery & Bootle–Groth Forking Relation Extractor)

- **P2.1 (Instant `O(n)` Collision & False-Inner-Product Forgery):** Across `24` curves (`12b..18b`, `10` trials/curve = `240/240` trials), trapdoor discrete-log knowledge `(w_i, v_i, u)` constructs `240/240` (`100.0%`) exact Pedersen vector commitment collisions (`a_fake != a`, same `C`) AND `240/240` (`100.0%`) forged `IPA` proofs for false inner products `c_fake != <a, b>` accepted by the unmodified `IPA` verifier [pcc:unverified].
- **P2.2 (Exact Bootle–Groth Forking Extraction):** Running the live `3`-branch recursive Vandermonde forking extractor on honest and forged prover transcripts recovers a non-trivial discrete-log relation `sum [delta_i] G_i == O` (`delta != 0`) in `240/240` (`100.0%`) trials [pcc:unverified].

## Panel 3A — Cold Prime-Order `E(F_p)` `NUMS` Basis Multi-Scalar Relation & Transcript Zero-Leakage Wall

- **P3A.1 (No Sub-Rho Relation Shortcut & Zero Forged Proofs):** Across `28` cold prime-order curves (`4`/bitwidth `12b..18b`, `n = 8`), bounded-box sub-rho relation search finds `0/28` non-trivial relations, full `28,000`-probe bounded-box scanning shows zero excess over the `1/N` random-oracle expectation (`|Z_poisson| < 3.0`), and cold `IPA` forgery attempts yield `0/28` curves (`0/28,000` forged proofs) [pcc:unverified].
- **P3A.2 (Zero `LSB(w_1)` Transcript Leakage):** Across `28,000` cold `n = 8` `IPA` transcripts (`1,000`/curve), all five transcript observables (`x(L_0)`, `x(R_0)`, `x_0`, `a_0`, `x(G_final)`) land at `AUC in [0.490, 0.510]`, Miller–Madow `MI_bc <= 0.0005` bits, and `0/28` leaking curves (`max |Z| < 3.5`), whereas the trapdoor positive control hits `AUC >= 0.99` and `MI_bc >= 0.90` bits [pcc:unverified].

## Panel 3B — Exact Tight Equivalence `Multi-Scalar DL-Relation <=> Single-Target ECDLP`

- **P3B.1 (Tight Embedding Recovery):** Across `16` prime-order curves (`p in [101, 443]`, `10` trials/curve = `160/160` trials), embedding `(G, Q = [k]G)` into `G_i = [alpha_i] G + [beta_i] Q` (`n = 4`) and finding a non-trivial relation `sum [delta_i] G_i == O` via group-only MITM (with zero access to `k`) recovers exact `k = -(sum delta_i alpha_i) * (sum delta_i beta_i)^{-1} mod N` in `160/160` (`100.0%`) trials (and exact converse `ECDLP => DL-Relation` in `160/160` trials) [pcc:unverified].

## Panel 4 — E2E Head-to-Head Benchmark

- **P4.1 (Pollard Rho Dominance Over Cold `IPA` & MITM Multi-Scalar Search):**
  - `cold_pollard_rho_w16_neg`: `112/112` (`100.0%`) checked solves across `28` cold curves (`12b..18b`), `O(1)` RAM (`< 1 KiB`), OLS slope in `[0.43, 0.57]` [pcc:unverified].
  - `cold_nums_ipa_box_search`: `0/28` cold curves solved (`0/28` forged `IPA` proofs) [pcc:unverified].
  - `cold_mitm_multiscalar_relation`: `28/28` checked relations and embedded ECDLP solves, OLS slope in `[0.43, 0.57]` (`Omega(sqrt(N))`) with `O(sqrt(N))` RAM (`>> 1 KiB` at `18b`), never beating Pollard rho asymptotically [pcc:unverified].

## Panel 5 — Pure Core Lean 4 Formalization

- **P5.1 (Constructive Lean 4 Formalization):** `lean/BulletproofsIpaFoldingBindingEcWall.lean` compiles under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 165` public constructive theorems, `0 sorry`, `0` custom axioms, `0` `native_decide`, and `[propext, Quot.sound]` only [pcc:unverified].
