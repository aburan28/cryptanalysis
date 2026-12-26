# Protocol: Wave 107D — Prime-Field `E(F_p)` Bulletproofs `IPA` Recursive Folding & Multi-Scalar Binding Rigidity Wall (`PRIME-BULLETPROOFS-IPA-RECURSIVE-FOLDING-MULTI-SCALAR-BINDING-EC-WALL-20261225`)

- **Study ID:** `PRIME-BULLETPROOFS-IPA-RECURSIVE-FOLDING-MULTI-SCALAR-BINDING-EC-WALL-20261225`
- **Experiment ID:** `EXP-PBUL-001`
- **Date Frozen:** `2026-12-26`
- **Seed Manifest:** `research/prime_field_bulletproofs_ipa_folding_binding_ec_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Scientific Objective

This study tests whether **Bulletproofs / Bootle–Groth Inner-Product Argument (`IPA`) recursive folding** (`O(log n)` halving `G' = [x^{-1}] G_L + [x] G_R`, `H' = [x] H_L + [x^{-1}] H_R`, `P' = [x^2] L + P + [x^{-2}] R`) or **multi-scalar Pedersen vector commitment relations** `sum_{i=1}^n [a_i] G_i = O` can create any relation-finding or multi-exponentiation shortcut below Pollard rho on cold prime-order `E(F_p)` — or whether `IPA` binding soundness reduces **tightly** to prime-order `E(F_p)` ECDLP / Discrete-Log Relation hardness [pcc:unverified].

We evaluate this question across five preregistered panels implemented in a single zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and a pure Core Lean 4 (`v4.34.1`, zero external dependencies) formalization (`lean/BulletproofsIpaFoldingBindingEcWall.lean`) [pcc:unverified].

## 2. Curve Ensembles

All curves are deterministically generated from `SEEDS.json` using `splitmix64-v1` with exact prime-order certification (`N = #E(F_p)` prime, cofactor `h = 1`, non-anomalous `N != p`, certified generator `G` of exact order `N`):

1. **Panel 1 & Panel 2 Ensemble (`24` prime-order curves, `12b..18b`):**
   - Bit schedule: `3` curves each at `12b, 13b, 14b, 18b` and `4` curves each at `15b, 16b, 17b` (`24` total).
2. **Panel 3A & Panel 4 Cold Ensemble (`28` cold prime-order curves, `12b..18b`):**
   - Bit schedule: `4` curves at each bitwidth `b in {12, 13, 14, 15, 16, 17, 18}` (`28` total).
   - Equipped with deterministic `NUMS` (nothing-up-my-sleeve) basis generators `G_0, ..., G_7`, `H_0, ..., H_7`, and `U` via domain-separated try-and-increment hash-to-curve without discrete-log trapdoors.
3. **Panel 3B Small-Prime Embedding Ensemble (`16` prime-order curves, `p in [101, 443]`):**
   - `16` distinct prime-order curves with prime field `p in [101, 443]` supporting live group-only MITM multi-scalar relation search with zero knowledge of the embedded secret `k`.

## 3. Panel Designs

### 3.1 Panel 1 — Positive Control A (Complete Live Recursive Bulletproofs `IPA` Prover & Verifier)

- Across `24` prime-order curves (`12b..18b`) and vector lengths `n in {4, 8, 16, 32}` (`96` instances):
  - Implement the exact zero-dep Bulletproofs `IPA` protocol:
    - Commitment `C = sum [a_i] G_i + sum [b_i] H_i`, claimed inner product `c = <a, b> mod N`, statement point `P = C + [c] U`.
    - `k = log_2(n)` recursive halving rounds emitting `(L_j, R_j)` with deterministic Fiat–Shamir challenges `x_j in F_N^*` bound to `(p, A, B, N, C, c, L_0..L_j, R_0..R_j)`, folding `a' = x_j a_L + x_j^{-1} a_R`, `b' = x_j^{-1} b_L + x_j b_R`, `G' = [x_j^{-1}] G_L + [x_j] G_R`, `H' = [x_j] H_L + [x_j^{-1}] H_R`, and `P' = [x_j^2] L_j + P + [x_j^{-2}] R_j`.
    - Exact single-pass multi-scalar verification equation:
      `P + sum_{j=0}^{k-1} ([x_j^2] L_j + [x_j^{-2}] R_j) == sum_{i=0}^{n-1} [a_0 s_i] G_i + sum_{i=0}^{n-1} [b_0 s_i^{-1}] H_i + [a_0 b_0] U`.
  - Verify **`96/96` (`100.0%`)** honest completeness (`Verify == true`), exact `2 * log_2(n)` proof-element compression (`4, 6, 8, 10` curve points for `n = 4, 8, 16, 32`), AND **`96/96` (`100.0%`)** rejection on tampered `a_0'`, `L_j'`, and claimed inner product `c' != <a, b>` (`288/288` total tamper checks rejected) [pcc:unverified].

### 3.2 Panel 2 — Positive Control B (Trapdoor `dlog` Knowledge -> Instant `O(n)` `IPA` Forgery & Exact Bootle–Groth Forking Relation Extractor)

- Across `24` curves (`12b..18b`, `10` trials/curve = `240` trials, `n = 4`):
  - Construct a trapdoor basis `G_i = [w_i] G`, `H_i = [v_i] G`, `U = [u] G` where the prover knows `(w_i, v_i, u)`.
  - **Collision & False-Inner-Product Forgery:** Given honest `(a, b)` opening `C = sum [a_i] G_i + sum [b_i] H_i` with `c = <a, b>`, choose `c_fake != c` and solve the `2 x 2` trapdoor system `delta_0 w_0 + delta_1 w_1 = 0`, `delta_0 b_0 + delta_1 b_1 = c_fake - c (mod N)` in `O(n)` to construct `a_fake != a` such that `sum [a_{fake,i}] G_i + sum [b_i] H_i == C` AND `<a_fake, b> == c_fake != <a, b>`.
  - Generate an `IPA` proof for `(C, c_fake)` and verify **`240/240` (`100.0%`)** Pedersen commitment collisions AND **`240/240` (`100.0%`)** forged `IPA` proofs accepted by the exact unmodified `IPA` verifier!
  - **Live Bootle–Groth Forking Relation Extractor:** Run the exact recursive `3`-branch Vandermonde forking extractor (`3^2 = 9` leaves per transcript tree) on both the honest and forged provers to extract two distinct openings `(a_hat, b_hat) != (a_hat', b_hat')` of the exact same `C`, and verify recovery of a non-trivial discrete-log relation `sum [delta_i] G_i == O` (`delta != 0`) in **`240/240` (`100.0%`)** trials [pcc:unverified].

### 3.3 Panel 3A — Cold Prime-Order `E(F_p)` `NUMS` Basis Multi-Scalar Relation & Transcript Zero-Leakage Wall (`28` Cold Curves `12b..18b`, `n = 8`, `28,000` Probes)

- On `28` cold prime-order `E(F_p)` curves (`4`/bitwidth `12b..18b`) with deterministic `NUMS` basis `G_0, ..., G_7`:
  1. **Bounded-Box Small-Coefficient Relation Search (`28,000` probes = `1,000` vectors/curve, plus sub-rho budget `floor(sqrt(N)/4)`):**
     - Evaluate structured low-weight and bounded-box coefficient vectors `a in {-3..3}^8 \ {0}` against `sum [a_i] G_i == O`.
     - Verify `0/28` sub-rho non-trivial relations found, and across the full `28,000`-probe scan verify observed hits match the random-oracle `1/N` Poisson baseline with zero structured relation excess (`0/28` curves exceeding the random-oracle wall) [pcc:unverified].
  2. **Cold `IPA` Forgery Attempts (`28,000` transcripts = `1,000`/curve):**
     - Attempt cold `IPA` forgery for false inner products `c' != <a, b>` without trapdoor knowledge; verify **`0/28`** forged `IPA` proofs (`0/28,000` trials) [pcc:unverified].
  3. **Transcript `LSB(w_1)` Zero-Leakage Audit (`28,000` transcripts = `1,000`/curve):**
     - Across `1,000` cold `n = 8` `IPA` folding transcripts `(L_j, R_j, x_j, a_0, b_0)` per curve with hidden random `w_1` (`G_1 = [w_1] G`), test five transcript observables (`x(L_0)`, `x(R_0)`, `x_0`, `a_0`, `x(G_final)`) for `LSB(w_1)` leakage via pooled ROC-AUC, Miller–Madow bias-corrected `MI_bc` (`8` bins), and per-curve `Z`-scores.
     - Verify **`0/28` leaking curves** (`mean ROC-AUC ~ 0.50`, `MI_bc <= 0.0005` bits, `max |Z| < 3.5`), contrasted against a calibrated known-trapdoor positive control (`AUC = 1.0000`, `MI_bc >= 0.99` bits) [pcc:unverified].

### 3.4 Panel 3B — Exact Tight Equivalence `Multi-Scalar DL-Relation <=> Single-Target ECDLP` (`16` Curves `p in [101, 443]`, `160` Trials)

- Across `16` prime-order curves (`p in [101, 443]`, `10` trials/curve = `160` trials):
  - Sample a single ECDLP target `(G, Q = [k] G)` and embed it into a randomized `n = 4` `IPA` basis `G_i = [alpha_i] G + [beta_i] Q` (`i = 0..3`).
  - Run a **group-only** meet-in-the-middle multi-scalar relation finder on `(G_0, G_1, G_2, G_3)` with ZERO access to `k` to find a non-trivial relation `sum [delta_i] G_i == O` (`delta != 0`).
  - Whenever `D = sum delta_i beta_i != 0 mod N` (recording exact `D == 0` degeneracy rate `<= 1/N`, re-embedding if degenerate), recover:
    `k_rec = -(sum delta_i alpha_i) * (sum delta_i beta_i)^{-1} mod N`.
  - Verify `k_rec == k` and `[k_rec] G == Q` in **`160/160` (`100.0%`)** trials, plus the converse (`ECDLP => DL-Relation`) in `160/160` trials [pcc:unverified].

### 3.5 Panel 4 — E2E Head-to-Head Benchmark (`28` Cold Curves `12b..18b`)

Compare four arms head-to-head on identical seeded cold curves (`100%` algebraic verification):
1. `cold_pollard_rho_w16_neg`: live `W = 16` negation-map Pollard rho (`4` targets/curve = `112` targets): `112/112` (`100.0%`) checked `[k_rec] G == Q`, `O(1)` RAM (`< 1 KiB`), OLS slope `~0.50` [pcc:unverified].
2. `cold_nums_ipa_box_search`: cold `NUMS` `IPA` bounded-box relation & forgery search: `0/28` cold curves solved (`0/28` forged `IPA` proofs) [pcc:unverified].
3. `cold_mitm_multiscalar_relation`: live group-only MITM multi-scalar collision search (`n = 4`) recovering exact non-trivial relations (`28/28` checked) + embedded ECDLP (`28/28` checked): matches `Omega(sqrt(N))` (OLS slope `~0.50`) with `O(sqrt(N))` RAM, never beating Pollard rho asymptotically [pcc:unverified].
4. `trapdoor_ipa_forgery_control`: Panel 2 trapdoor `IPA` forgery reference (`240/240` checked in `O(n)`, `OLS ~ 0.00` in `log N`) [pcc:unverified].

### 3.6 Panel 5 — Pure Core Lean 4 Formalization

- File: `research/prime_field_bulletproofs_ipa_folding_binding_ec_20261225/lean/BulletproofsIpaFoldingBindingEcWall.lean`
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies (NO Mathlib), `>= 165` public constructive theorems, `0 sorry`, `0` custom axioms, `0` `native_decide`, `[propext, Quot.sound]` only, `timeout 15 lake build`.
- Proves: exact `IPA` recursive halving identities (both symmetric `x/x^{-1}` and asymmetric `u = x^2`) and commitment folding completeness; exact 2-opening commitment binding & trapdoor forgery/Vandermonde extraction theorems; exact tight `Multi-Scalar DL-Relation <=> ECDLP` reduction theorems; and folding-depth, MITM space-time, & `secp256k1` (`N > 2^{255}`, `> 127`-bit binding security) theorems [pcc:unverified].

## 4. Invalidation & Hygiene Rules

- `SEEDS.json` is frozen in Commit 1 and never modified thereafter.
- Any failure of Panel 1 honest completeness (`< 96/96`) or tamper rejection (`< 96/96`), Panel 2 trapdoor forgery/extraction (`< 240/240`), Panel 3B tight reduction (`< 160/160`), or Panel 4 Pollard rho (`< 112/112`) invalidates the study.
- Every empirical number, ratio, exponent, or finding carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
