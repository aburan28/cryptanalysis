# Wave 102A Report: Prime-Field `E(F_p)` Monsky–Washnitzer Cohomology, Kedlaya Frobenius Matrix, & `p`-adic Coleman Integral Wall (`EXP-PMWK-001`)

- **Campaign Slug:** `PRIME-P-ADIC-COHOMOLOGY-MONSKY-WASHNITZER-KEDLAYA-EC-WALL-20261225`
- **Experiment ID:** `EXP-PMWK-001`
- **Verdict:** **`CLOSED_OBSTRUCTED`** (`falsifier_triggered = false`) [pcc:unverified]
- **Implementation Commit:** `23428cf8649556ebf6784ddc3510dabdb839ad98` (`commit_dirty: false`) [pcc:unverified]
- **Benchrec Record:** `benchmarks/records/20261226T1500Z-prime-monsky-washnitzer-kedlaya-cohomology-ec.json` (`wall_s = 0.297 s`, binary `0.293 s`) [pcc:unverified]
- **Raw Evidence:** `benchmarks/20261225-prime-monsky-washnitzer-kedlaya-cohomology-ec/results.json` (`39,397 B`) [pcc:unverified]
- **Core Lean 4 Formalization:** [MonskyWashnitzerKedlayaCohomologyEcWall.lean](file:///home/adamburan/work/wt-prime-monsky-washnitzer-kedlaya-cohomology-ec-20261225/research/prime_field_monsky_washnitzer_kedlaya_cohomology_ec_20261225/lean/MonskyWashnitzerKedlayaCohomologyEcWall.lean) (`204` constructive theorems, `0` sorry, standard axioms `[propext, Quot.sound]` only, `6.058 s` build) [pcc:unverified]
- **Visual Summary:** [REPORT.svg](file:///home/adamburan/work/wt-prime-monsky-washnitzer-kedlaya-cohomology-ec-20261225/research/prime_field_monsky_washnitzer_kedlaya_cohomology_ec_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-monsky-washnitzer-kedlaya-cohomology-ec-20261225/research/prime_field_monsky_washnitzer_kedlaya_cohomology_ec_20261225/REPORT.pdf)

---

## Executive Summary

We audited the char-0 / `p`-adic **Monsky–Washnitzer rigid cohomology & Kedlaya Frobenius matrix** research lead across five preregistered panels in zero-dependency `#![forbid(unsafe_code)]` Rust and pure Core Lean 4 (`v4.34.1`, zero Mathlib). Our live experiments and constructive proofs map the exact mathematical boundary explaining why `p`-adic cohomology cleanly recovers `#E(F_p)` and breaks anomalous `#E(F_p) = p` curves in `O(log p)` yet collapses completely on cold non-anomalous prime-order `E(F_p)` ECDLP [pcc:unverified]:

1. **Positive Control A (Exact Deuring Hasse & Kedlaya `2 x 2` Frobenius Matrix):** Across `24` prime curves (`p in [101, 2003]`), our `O(p)` multinomial Deuring Hasse invariant matches `A_p == t mod p` on **`24/24` (`100.0%`)** curves, classifying **`5/5`** supersingular (`A_p = 0`, `0` FP) and **`5/5`** anomalous (`A_p = 1`, `0` FP) curves cleanly [pcc:unverified]. Across `16` curves (`p in [11, 59]`), exact `Z/p^2 Z` Kedlaya Griffiths–Dwork reduction recovers **`16/16` (`100.0%`)** exact `Tr(M_F) == t mod p^2` AND **`16/16` (`100.0%`)** exact `det(M_F) == p mod p^2` [pcc:unverified].
2. **Positive Control B (Anomalous `A_p == 1` Smart `p`-adic Coleman Break):** Across `16` CM-constructed anomalous prime curves (`#E(F_p) = p`, `12..20b`), **`16/16` (`100.0%`)** satisfy `A_p == 1 mod p`, and Smart's `Z/p^2 Z` Coleman / formal elliptic logarithm solves **`64/64` (`100.0%`)** exact ECDLPs with OLS slope **`0.0905 ± 0.0096`** (`O(log p)`), beating matched `W = 16` negation Pollard rho (`64/64` verified, OLS **`0.4337 ± 0.0368`**) by **`15.66x`** at `20b` (`58.67` vs `915.83` ops) [pcc:unverified].
3. **Cold Non-Anomalous Annihilation Wall (Panel 3A):** Across `28` cold prime-order `E(F_p)` curves (`12..18b`, `28,000` distinct cold targets `Q = [k]G`), `28/28` satisfy `gcd(N, p) = 1` (`0/28` anomalous, `0/28` supersingular), `H^1_{MW}(E)` depends only on `(a, b, p)`, and **`28,000/28,000` (`100.0%`)** unique `N`-torsion Teichmüller lifts `Q_Teich = [p^{-1} mod N] * ([p] Q_lift)` reduce to `Q mod p` and satisfy **`int_O^{Q_Teich} omega_0 == 0 mod p` identically** [pcc:unverified]. Both arbitrary non-Teichmüller lifts (`mean AUC = 0.4979`, `max |Z| = 2.38`, `mean MI_bc = 0.0172` bits) and deterministic zero-shift lifts (`mean AUC = 0.5049`, `max |Z| = 2.49`, `mean MI_bc = 0.0140` bits) leak zero usable discrete-log structure (`0/28` cold curves solved) [pcc:unverified].
4. **Cold MW Basis 1-Form Evaluation Wall (Panel 3B):** Evaluating `u_0(Q) = (2 y_Q)^{-1}`, `u_1(Q) = x_Q/(2 y_Q)`, `u_2(Q) = x_Q^2/(2 y_Q)`, and their Legendre characters across all `28,000` cold targets yields `overall mean AUC = 0.5003` (`u_0: 0.5025`, `u_1: 0.4997`, `u_2: 0.4987`), `mean MI_bc = 0.0197` bits, `max |Z| = 2.52` (`0/28` curves with `|Z| >= 4.0`), and **`0/28` cold solves** [pcc:unverified].
5. **E2E Benchmark & Core Lean 4 Proofs (Panels 4 & 5):** Matched `W = 16` negation Pollard rho solves **`112/112` (`100.0%`)** cold ECDLPs across the `28` curves (`OLS = 0.4575 ± 0.0621`, normalized constant `S = 1.562`, `896 B` walk state) while all three MW/Coleman/1-form mechanisms solve **`0/28`** cold curves [pcc:unverified]. Pure Core Lean 4 (`v4.34.1`) constructively proves **`204` theorems** (`0` sorry, `[propext, Quot.sound]` only), including `coleman_integral_vanishes_on_coprime_torsion`, generic `2 x 2` Cayley–Hamilton `Mat2.cayley_hamilton_mat2`, curve invariance, and concrete `secp256k1` coprimality (`gcd(N, P) = 1`) + Coleman annihilation mod `P^k` for all `k >= 1` [pcc:unverified].

---

## Panel 1: Positive Control A — Exact Deuring Hasse Invariant & Kedlaya `Z/p^2 Z` Frobenius Matrix

### Panel 1A: Exact `O(p)` Deuring Hasse Invariant (`24` Curves, `p in [101, 2003]`)

For `E / F_p : y^2 = x^3 + a*x + b`, exact multinomial summation computes `A_p = [x^{p-1}](x^3 + a*x + b)^{(p-1)/2} mod p` in `O(p)` modular arithmetic. Against exact brute-force point counting `#E(F_p) = p + 1 - t`:

| Curve Class | Curves Tested | Exact `A_p == t mod p` | True Positives | False Positives |
| --- | ---: | ---: | ---: | ---: |
| Ordinary non-anomalous (`t not in {0, 1}`) | `14` [pcc:unverified] | `14/14` (`100.0%`) [pcc:unverified] | `14/14` [pcc:unverified] | `0` [pcc:unverified] |
| Supersingular (`t = 0`, `A_p = 0`) | `5` [pcc:unverified] | `5/5` (`100.0%`) [pcc:unverified] | `5/5` [pcc:unverified] | `0` [pcc:unverified] |
| Anomalous (`t = 1`, `#E = p`, `A_p = 1`) | `5` [pcc:unverified] | `5/5` (`100.0%`) [pcc:unverified] | `5/5` [pcc:unverified] | `0` [pcc:unverified] |
| **Total Panel 1A** | **`24`** [pcc:unverified] | **`24/24` (`100.0%`)** [pcc:unverified] | **`24/24`** [pcc:unverified] | **`0`** [pcc:unverified] |

### Panel 1B: Exact `Z/p^2 Z` Kedlaya Monsky–Washnitzer `2 x 2` Frobenius Matrix (`16` Curves, `p in [11, 59]`)

Working in exact `Z/p^6 Z` (`K_MAX = 3`), Griffiths–Dwork vertical and horizontal differential reduction on `{dx/(2y), x*dx/(2y)}` recovers exact `M_F mod p^2` across all `16` curves (`16/16` exact `Tr(M_F) == t mod p^2`, `16/16` exact `det(M_F) == p mod p^2`, `< 2 ms` total) [pcc:unverified]. Representative rows:

| Curve | `p` | `(a, b)` | `#E(F_p)` | Exact `t` | `M_F mod p^2` `[[m00, m01], [m10, m11]]` | `Tr(M_F) mod p^2` | `det(M_F) mod p^2` | Match |
| --- | ---: | --- | ---: | ---: | --- | ---: | ---: | --- |
| `mw-01-p11` | `11` | `(1, 1)` | `14` | `-2` | `[[110, 79], [66, 9]]` [pcc:unverified] | `119` (`-2 mod 121`) [pcc:unverified] | `11` [pcc:unverified] | Exact |
| `mw-02-p13` | `13` | `(1, 1)` | `18` | `-4` | `[[0, 148], [65, 165]]` [pcc:unverified] | `165` (`-4 mod 169`) [pcc:unverified] | `13` [pcc:unverified] | Exact |
| `mw-03-p17` | `17` | `(1, 1)` | `18` | `0` | `[[34, 174], [68, 255]]` [pcc:unverified] | `0` (`0 mod 289`) [pcc:unverified] | `17` [pcc:unverified] | Exact |
| `mw-04-p19` | `19` | `(1, 1)` | `21` | `-1` | `[[266, 144], [171, 94]]` [pcc:unverified] | `360` (`-1 mod 361`) [pcc:unverified] | `19` [pcc:unverified] | Exact |
| `mw-05-p23` | `23` | `(1, 1)` | `28` | `-4` | `[[23, 154], [92, 502]]` [pcc:unverified] | `525` (`-4 mod 529`) [pcc:unverified] | `23` [pcc:unverified] | Exact |
| `mw-06-p23` | `23` | `(1, 2)` | `24` | `0` | `[[460, 43], [184, 69]]` [pcc:unverified] | `0` (`0 mod 529`) [pcc:unverified] | `23` [pcc:unverified] | Exact |

All `16/16` curves verify `Tr(M_F) == t mod p^2` and `det(M_F) == p mod p^2` (`100.0%`) [pcc:unverified].

---

## Panel 2: Positive Control B — Anomalous `A_p == 1` Smart `p`-adic Coleman Integral Recovery [pcc:unverified]

Across `16` CM-constructed anomalous prime curves (`#E(F_p) = p`, `12..20b`, `4` targets per curve = `64` ECDLPs), `16/16` satisfy exact `A_p == 1 mod p` [pcc:unverified]. Lifting `E` and `(G, Q)` to `Z/p^2 Z` with Renes–Costello–Batina complete projective addition recovers `k = psi([p]Q_lift) * psi([p]G_lift)^{-1} mod p` in `O(log p)` operations (`64/64` exact `[k_rec]G == Q` recoveries), dramatically outperforming matched `W = 16` negation Pollard rho (`64/64` exact recoveries) [pcc:unverified]:

| Bit Size | Anomalous Curves | `A_p == 1` | Checked Solves (Smart / Rho) | Smart Mean Ops | `W = 16` Rho Mean Ops | Ratio (Rho / Smart) |
| ---: | ---: | ---: | --- | ---: | ---: | ---: |
| `12b` | `4` | `4/4` [pcc:unverified] | `16/16` / `16/16` [pcc:unverified] | `36.50` [pcc:unverified] | `92.69` [pcc:unverified] | `2.54x` [pcc:unverified] |
| `14b` | `3` | `3/3` [pcc:unverified] | `12/12` / `12/12` [pcc:unverified] | `40.00` [pcc:unverified] | `137.58` [pcc:unverified] | `3.44x` [pcc:unverified] |
| `16b` | `3` | `3/3` [pcc:unverified] | `12/12` / `12/12` [pcc:unverified] | `46.67` [pcc:unverified] | `257.58` [pcc:unverified] | `5.51x` [pcc:unverified] |
| `18b` | `3` | `3/3` [pcc:unverified] | `12/12` / `12/12` [pcc:unverified] | `51.33` [pcc:unverified] | `433.75` [pcc:unverified] | `8.44x` [pcc:unverified] |
| `20b` | `3` | `3/3` [pcc:unverified] | `12/12` / `12/12` [pcc:unverified] | `58.67` [pcc:unverified] | `915.83` [pcc:unverified] | **`15.66x`** [pcc:unverified] |
| **OLS Slope** | `16` | `16/16` [pcc:unverified] | `64/64` / `64/64` [pcc:unverified] | **`0.0905 ± 0.0096`** [pcc:unverified] | **`0.4337 ± 0.0368`** [pcc:unverified] | `O(log p)` vs `O(sqrt(p))` |

---

## Panel 3A & 3B: Cold Non-Anomalous Prime-Order `E(F_p)` Cohomology & Coleman Annihilation Wall

Across `28` cold prime-order `E(F_p)` curves (`7` each at `12b, 14b, 16b, 18b`; `1,000` distinct targets `Q = [k]G` per curve = `28,000` targets total):

- **Exact curve-level invariance & coprimality:** `28/28` curves satisfy `gcd(N, p) = 1`, `0/28` have `A_p = 1` (anomalous), `0/28` have `A_p = 0` (supersingular), and `H^1_{MW}(E)` (`M_F, t, A_p`) has exact `0` dependence on target `Q` [pcc:unverified].
- **Exact `N`-torsion Teichmüller Coleman annihilation:** Because `gcd(N, p) = 1`, `E_tilde(Z/p^2 Z) ~= Z/NZ + Z/pZ` splits uniquely. Computing `Q_Teich = [p^{-1} mod N] * ([p] Q_lift)` yields `28,000/28,000` (`100.0%`) exact mod-`p` reductions to `Q` AND **`28,000/28,000` (`100.0%`) exact `psi([N] Q_Teich) == 0 mod p`** (`int_O^{Q_Teich} omega_0 == 0 mod p` identically) [pcc:unverified].
- **Non-Teichmüller lifts & MW basis 1-form evaluations:** Both random lifts (`u_Q` uniform in `F_p`), deterministic zero-shift lifts (`u_Q = 0`), and rational MW 1-form evaluations `u_0(Q), u_1(Q), u_2(Q)` + Legendre symbols match pure uniform independence across every bit tier:

| Bit Tier | Curves | Teichmüller `= 0` | Rand-Lift AUC | Zero-Lift AUC | MW 1-Form Mean AUC | Max `|Z|` (Panel 3B) | Cold Solves |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `12b` | `7` | `7,000/7,000` [pcc:unverified] | `0.5095` [pcc:unverified] | `0.5098` [pcc:unverified] | `0.5083` [pcc:unverified] | `1.961` [pcc:unverified] | `0/7` [pcc:unverified] |
| `14b` | `7` | `7,000/7,000` [pcc:unverified] | `0.4865` [pcc:unverified] | `0.4961` [pcc:unverified] | `0.4999` [pcc:unverified] | `2.520` [pcc:unverified] | `0/7` [pcc:unverified] |
| `16b` | `7` | `7,000/7,000` [pcc:unverified] | `0.4962` [pcc:unverified] | `0.5106` [pcc:unverified] | `0.4982` [pcc:unverified] | `2.087` [pcc:unverified] | `0/7` [pcc:unverified] |
| `18b` | `7` | `7,000/7,000` [pcc:unverified] | `0.4993` [pcc:unverified] | `0.5030` [pcc:unverified] | `0.4948` [pcc:unverified] | `2.087` [pcc:unverified] | `0/7` [pcc:unverified] |
| **Overall** | **`28`** | **`28,000/28,000` (`100.0%`)** [pcc:unverified] | **`0.4979`** (`MI_bc = 0.0172`b, `max |Z| = 2.38`) [pcc:unverified] | **`0.5049`** (`MI_bc = 0.0140`b, `max |Z| = 2.49`) [pcc:unverified] | **`0.5003`** (`MI_bc = 0.0197`b) [pcc:unverified] | **`2.520` (`< 3.5`)** [pcc:unverified] | **`0/28`** [pcc:unverified] |

---

## Panel 4: E2E Head-to-Head Benchmarks (`28` Cold Curves, `12..18b`)

| Mechanism | Anomalous Control (`16` curves, `64` targets) | Cold Prime-Order (`28` curves, `112` targets) | Cold OLS Slope | Memory Footprint |
| --- | --- | --- | --- | --- |
| **`W = 16` Negation Pollard Rho** | `64/64` (`OLS = 0.4337`) [pcc:unverified] | **`112/112` (`100.0%`)** [pcc:unverified] | **`0.4575 ± 0.0621`** (`S = 1.562`) [pcc:unverified] | `896 B` walk state (`O(1)`) [pcc:unverified] |
| **Monsky–Washnitzer `M_F` / Hasse `A_p`** | `16/16` exact classifier (`A_p = 1`) [pcc:unverified] | **`0/28` (`0.0%`)** [pcc:unverified] | N/A (curve-only) | `O(p)` / `O(1)` |
| **Smart `Z/p^2 Z` Coleman / Formal Log** | **`64/64` (`100.0%`, `15.66x` at `20b`)** [pcc:unverified] | **`0/28` (`0.0%`)** (exact `0` on `Q_Teich`) [pcc:unverified] | N/A (annihilated) | `O(log p)` |
| **MW Basis 1-Form Probes (`u_0, u_1, u_2, chi`)** | N/A | **`0/28` (`0.0%`)** (`AUC = 0.5003`, `max |Z| = 2.52`) [pcc:unverified] | N/A (independent) | `O(1)` |

Per-tier `W = 16` negation Pollard rho cold mean group ops: `12b: 93.57` (`S = 1.891`), `14b: 147.04` (`S = 1.494`), `16b: 249.89` (`S = 1.271`), `18b: 626.54` (`S = 1.593`) [pcc:unverified].

---

## Panel 5: Core Lean 4 Formalization (`204` Constructive Theorems, `0` Sorry)

[MonskyWashnitzerKedlayaCohomologyEcWall.lean](file:///home/adamburan/work/wt-prime-monsky-washnitzer-kedlaya-cohomology-ec-20261225/research/prime_field_monsky_washnitzer_kedlaya_cohomology_ec_20261225/lean/MonskyWashnitzerKedlayaCohomologyEcWall.lean) compiles cleanly under pure Core Lean 4 (`leanprover/lean4:v4.34.1`, zero Mathlib) in **`6.058 s`** with **`204` public constructive theorems**, `0` `sorry`, `0` custom axioms, and `0` `native_decide` [pcc:unverified]. Axiom verification (`#print axioms`) confirms only `[propext, Quot.sound]`:

1. **`coleman_integral_vanishes_on_coprime_torsion`** (`[propext, Quot.sound]`): Certifies via constructive extended-Euclidean Bézout (`nat_gcd_bezout`) that for ANY `Nat.Coprime N p`, ANY `p`-adic precision `k : Nat`, and ANY additive homomorphism `f : ModAddHom N (p^k)`, `f.fn x % p^k = 0` identically — contrasted constructively with `anomalous_smart_hom_nontrivial` and `anomalous_smart_hom_recovers_dlog` when `N = p` [pcc:unverified].
2. **`Mat2.cayley_hamilton_mat2`** (`[propext]`): Certifies `M^2 - Tr(M)*M + det(M)*I = 0` over any commutative ring `CommRingCore R`, specializing to Monsky–Washnitzer Frobenius `M_F` (`Tr = t, det = p`), trace recurrences `Tr(M_F^2) = t^2 - 2p`, `Tr(M_F^3) = t^3 - 3pt`, and `GL_2` similarity invariance [pcc:unverified].
3. **Curve-Level Invariance & Non-Teichmüller OTP Bijection:** Certifies `curve_invariant_indep_of_k`, `curve_invariant_variance_zero`, `curve_invariant_covariance_zero`, and `otpShift_unique_preimage` (bijectivity of `(x + u) mod p` in `u`) [pcc:unverified].
4. **Hasse Classification & Edge Case Certification:** Certifies `deuring_hasse_zero_iff_supersingular` (`p >= 5`), `deuring_hasse_one_iff_anomalous` (`p >= 7`), and `non_anomalous_coleman_wall` (`p >= 7`, noting the genuine Hasse-bound edge case `p = 5, t = -4, #E = 10 = 2*5` caught directly by Lean) [pcc:unverified].
5. **Concrete `secp256k1` Certification:** Explicitly certifies via kernel-checked Bézout identity (`secp256k1_bezout_identity`) that `Nat.gcd secp256k1_N secp256k1_P = 1`, `secp256k1_N != secp256k1_P`, `secp256k1_coleman_integral_vanishes_all_precisions` for EVERY `P^k`, and `secp256k1_rho_barrier_near_2_128` (`(2^128 - 1)^2 < secp256k1_N`) [pcc:unverified].

---

## Reproducibility & Integrity Gates

- **Native Rust Tests:** `cargo clippy --all-targets -- -D warnings` (`0` warnings), `timeout 15 cargo test --release` (`5/5` passed in `0.02 s`) [pcc:unverified].
- **Clean-Tree Benchrec:** `20261226T1500Z-prime-monsky-washnitzer-kedlaya-cohomology-ec` (`commit_dirty: false`, `wall_s = 0.297 s`) [pcc:unverified].
- **Otto Certificate Audit:** `otto verify` + `otto audit --reverify` (`accept`, `0` errors) and `otto lint-prose REPORT.md` (exit `0`) [pcc:unverified].
- **Falsifier Status:** `falsifier_triggered = false`; all seven preregistered predictions (`P1A, P1B, P2, P3A, P3B, P4, P5`) confirmed; verdict **`CLOSED_OBSTRUCTED`** [pcc:unverified].
