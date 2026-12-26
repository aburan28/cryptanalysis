# Protocol: Wave 98C — Howgrave-Graham–Joux (`HGJ`) Representation Technique vs Prime-Order `E(F_p)` Simple-Group Quotient Wall (`PRIME-HGJ-REPRESENTATION-TECHNIQUE-SUBSETSUM-QUOTIENT-EC-20261225`)

- **Study ID:** `PRIME-HGJ-REPRESENTATION-TECHNIQUE-SUBSETSUM-QUOTIENT-EC-20261225`
- **Experiment ID:** `EXP-PHGJ-001`
- **Branch:** `research/prime-hgj-representation-quotient-ec-20261225`
- **Seeds Manifest:** `research/prime_field_hgj_representation_quotient_ec_20261225/SEEDS.json` (frozen in Commit 1)
- **Hygiene Policy:** Zero `PCC-*` IDs minted; every quantitative claim, ratio, count, and exponent carries `[pcc:unverified]`.

## 1. Research Question

The Howgrave-Graham–Joux (`HGJ`, EUROCRYPT 2010) representation technique breaks the `O(2^{n/2})` Schroeppel–Shamir meet-in-the-middle barrier for random `n`-bit weight-`n/2` Subset-Sum (`sum e_i a_i = S mod 2^n`) down to `O(2^{0.337 n})` by exploiting `R = C(n/2, n/4)` overlapping binary representations `e = e_L + e_R` together with an exact `O(1)` Level-1 hash-join over the intermediate quotient `Z / 2^m Z` (`pi(u + v) = pi(u) + pi(v) mod 2^m`) `[pcc:unverified]`. Every cold weight-`w` scalar `k` on a prime-order elliptic curve `E(F_p)` also possesses `R = C(w, w/2)` exact overlapping binary representations `Q = [k_L]G +_E [k_R]G` `[pcc:unverified]`. This protocol isolates why `HGJ` achieves strictly sub-`2^{n/2}` complexity on `Z / 2^n Z` yet collapses back to `Omega(sqrt(N))` on prime-order `E(F_p)` `[pcc:unverified]`.

## 2. Five-Panel Experimental Architecture

### Panel 1 — Live `HGJ` vs Standard 2-List MITM & Schroeppel–Shamir (`Z / 2^n Z` Positive Control A)
- **Instances:** Random `n`-bit Subset-Sum mod `2^n` for `n in {12, 16, 20, 24}`, `16` independent instances per `n` (`64` total), each with uniform random weights `a_i in [0, 2^n)` and uniform random Hamming weight `w = n/2` target vector `e in {0, 1}^n` (`S = sum_{i} e_i a_i mod 2^n`) `[pcc:unverified]`.
- **Algorithms (identical exact operation accounting):**
  1. **Standard 2-List MITM:** Full `2^{n/2}` left table + right lookup (`O(2^{n/2})` time and RAM) `[pcc:unverified]`.
  2. **Schroeppel–Shamir 4-List MITM:** Four disjoint `n/4`-bit quarter lists (`2^{n/4}` entries each) joined across `r in [0, 2^{n/4})` via `mod 2^{n/4}` bucket hashing (`O(2^{n/2})` time, `O(2^{n/4})` peak RAM) `[pcc:unverified]`.
  3. **Live `HGJ` Representation Technique:** Split `e = e_L + e_R` with `e_L = e_1 + e_2`, `e_R = e_3 + e_4` over overlapping `n`-bit representations (`w_a = floor(n/8)`, `w_b = n/4 - w_a`), Level-1 exact `O(1)` hash-join on `(s_1 + s_2) mod 2^m == r` (`m = floor(log2(C(n/4, w_a) * C(n/4, w_b)))`), followed by streaming Level-2 exact match `mod 2^n` and disjointness/weight verification `[pcc:unverified]`.
- **Verification Gate:** `64/64` (`100.0%`) exact verified Subset-Sum solutions across all three solvers; `HGJ` achieves OLS work exponent `< 0.40 << 0.50` and cleanly beats standard `O(2^{n/2})` MITM at `n = 20` and `n = 24` `[pcc:unverified]`.

### Panel 2 — Exact `R = C(w, w/2)` Overlapping Representation Multiplicity on `E(F_p)` (Positive Control B)
- **Curves:** `24` cold prime-order curves `E(F_p)` spanning `12b..18b` (strictly prime `#E(F_p) = N`) `[pcc:unverified]`.
- **Protocol:** Sample `10` cold scalars `k in [1, N-1]` of even Hamming weight `w = 2 * floor(bits / 4)` (`w = 6` for `12b..15b`, `w = 8` for `16b..18b`) per curve and `10` overlapping binary splits `k = k_L + k_R` (`k_L & k_R == 0`, `popcount(k_L) = popcount(k_R) = w/2`) per scalar (`2,400` total sampled decompositions), plus exhaustive enumeration of all `R = C(w, w/2)` representations on `1` scalar per curve (`24` exhaustive audits) `[pcc:unverified]`.
- **Verification Gate:** `2,400/2,400` (`100.0%`) sampled decompositions and `24/24` exhaustive `C(w, w/2)` counts satisfy `[k_L]G +_E [k_R]G == Q` `[pcc:unverified]`.

### Panel 3 — Simple-Group Quotient Wall & Level-1 Hash-Join Collapse (`28` Cold Prime-Order Curves `12b..18b`)
- **Panel 3A (Zero Non-Trivial Quotient Homomorphism):** Across all `28` cold prime-order curves (`4` per bit-size `12b..18b`), certify `N = #E(F_p)` prime and exhaustively check `gcd(N, M') == 1` for every intermediate modulus `1 < M' < N`, establishing `Hom(E(F_p), Z/M'Z) = {0}` on `28/28` curves vs `100.0%` exact `2^m`-quotient survival on `Z/2^n Z` `[pcc:unverified]`.
- **Panel 3B (Level-1 Hash-Join Collapse across `28,000` Point Pairs & `t in {3, 4, 5, 6}`):** Sample `1,000` random non-identity pairs `(P_1, P_2)` per curve (`28,000` pairs total) and `28,000` matched `Z/2^n Z` pairs. Compare `(s_1 + s_2) mod 2^t` determinism (`100.0%`, `H = 0.000` bits, `MI_bc = t` bits) against `x(P_1 +_E P_2) mod 2^t` conditioned on `(x(P_1) + x(P_2)) mod 2^t` and on `(x(P_1) mod 2^t, x(P_2) mod 2^t)`: measure additive match rate (`~2^{-t}`), held-out split-half modal accuracy (`~2^{-t}`), conditional entropy (`~t` bits), and Miller–Madow bias-corrected `MI_bc` (`~0.000` bits) `[pcc:unverified]`.
- **Panel 3C (Live Cold `E(F_p)` `HGJ` Coordinate-Hash Probe Failure):** Execute a live `HGJ` Level-1 coordinate-hash join (`(x(P_1) + x(P_2)) mod 2^t == r`, `(x(P_3) + x(P_4)) mod 2^t == (x(Q) - r) mod 2^t`) with exact Level-2 EC point matching on all `28` cold curves (using `t = 6`, `M = 64`), measuring both Level-1 post-addition filter retention (`~2^{-t}`) and end-to-end cold recovery (`0/28` solves) `[pcc:unverified]`.

### Panel 4 — End-to-End Live Benchmarks
Compare five live arms under unified exact operation accounting:
1. `hgj_representation_subsetsum_subrho` (`64/64` verified Subset-Sum solves, `OLS < 0.40 << 0.50`) `[pcc:unverified]`.
2. `schroeppel_shamir_subsetsum_mitm` (`64/64` verified Subset-Sum solves, `OLS ~ 0.50` time, `OLS ~ 0.25` RAM) `[pcc:unverified]`.
3. `cold_ec_pollard_rho_w16_neg` (`28` curves × `4` seeds = `112/112` verified `[k_rec]G == Q` solves, `OLS ~ 0.50`, `O(1)` RAM) `[pcc:unverified]`.
4. `cold_ec_hgj_coord_hash_probe` (`0/28` cold curve solves due to Level-1 non-homomorphism starvation) `[pcc:unverified]`.
5. `cold_ec_hgj_bruteforce_l1_floor` (exact quadratic `L_1 * L_2 + L_3 * L_4 >= 2 * sqrt(N)` enumeration floor on `28/28` curves, `OLS ~ 0.50` with non-constant RAM) `[pcc:unverified]`.

### Panel 5 — Zero-Dependency Core Lean 4 Formalization
Formalize in `lean/HgjRepresentationQuotientEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `>= 120` public constructive theorems, `0 sorry`, `0 axiom`, `0 native_decide`, `#print axioms` restricted to `[propext, Quot.sound]`, `lake build < 15 s`):
1. Exact `Z/2^n Z` quotient homomorphism & Level-1 right-sum implication;
2. Exact overlapping binary representation multiplicity & central binomial bound `4^r <= (2r + 1) * C(2r, r)`;
3. Prime-order simple-group quotient wall (`IsPrime N` and `1 < M < N` implies every group homomorphism `Z/NZ -> Z/MZ` is identically zero);
4. Constructive AM-GM no-hash-join quadratic enumeration collapse (`(L1 * L2 + L3 * L4)^2 >= 4 * N`, i.e., `Omega(sqrt(N))`);
5. Independent Level-1 gate starvation factor `2^t` and `2^{256}` `secp256k1` quantitative certification `[pcc:unverified]`.

## 3. Invalidation & Censoring Rules
- Any Subset-Sum recovery mismatch (`sum e_i a_i != S mod 2^n` or `popcount(e) != n/2`) invalidates Panel 1.
- Any EC scalar decomposition mismatch (`[k_L]G +_E [k_R]G != Q`) invalidates Panel 2.
- Any Pollard $\rho$ solve failing exact `[k_rec]G == Q` verification invalidates Panel 4.
- Every binary execution is wrapped with `timeout 30` (and `cargo test --release` with `timeout 15`); any timeout is recorded censored and never silently dropped.
