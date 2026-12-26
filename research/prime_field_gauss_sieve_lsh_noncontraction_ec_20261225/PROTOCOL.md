# Protocol: Prime-Field `E(F_p)` GaussSieve & LSH Triangle Non-Contraction Wall (`PRIME-GAUSS-SIEVE-LSH-TRIANGLE-NONCONTRACTION-EC-WALL-20261225`)

- **Experiment ID:** `EXP-PGSN-001`
- **Campaign:** Permanent prime-field `E(F_p)` ECDLP research campaign (Wave 105B)
- **Epistemic Status:** All preregistered counts, thresholds, slopes, and timing ceilings in this protocol are `[pcc:unverified]`. Zero `PCC-*` IDs are minted by this study.

## 1. Scientific Motivation & Structural Question

In lattice Shortest Vector Problem (`SVP`) cryptanalysis, **Micciancio–Voulgaris `GaussSieve`** and **Becker–Ducas–Gama–Laarhoven (`BDGL`) Spherical Locality-Sensitive Hashing (`LSH`)** break the naive quadratic pair-checking barrier (`2^{0.292 d}` vs `2^{0.5 d}`) `[pcc:unverified]`. Their engine is strictly geometric: Euclidean `R^d` obeys the **triangle inequality**, so bucketing nearby vectors (`||u - v||` small, or large cosine similarity `|<u, v>| / (||u|| ||v||)`) guarantees **strict norm contraction** `||u +/- v|| < max(||u||, ||v||)`. Repeated pairwise reductions cascade monotonically down to the shortest nonzero lattice vector.

The exact same norm-contraction cascade also breaks the discrete logarithm problem in the additive group `F_p^+`: partitioning `[0, p)` into `K` equal intervals guarantees that any two elements `x_i, x_j` in the same bucket satisfy `|x_i - x_j| < p / K` deterministically (`100.0%` contraction) `[pcc:unverified]`, collapsing the search domain by factor `K` per round and recovering `k` in `O(log_K p)` rounds.

On a cold prime-order elliptic curve `E(F_p): y^2 = x^3 + a x + b`, however, group subtraction of two points with close `x`-coordinates (`0 < |x_P - x_Q| < p / K`) evaluates the rational chord-slope map:
$$x(P - Q) = \left(\frac{y_P + y_Q}{x_P - x_Q}\right)^2 - x_P - x_Q \pmod p.$$
Equivalently,
$$(x_P - x_Q)^2 \bigl(x(P - Q) + x_P + x_Q\bigr) \equiv (y_P + y_Q)^2 \pmod p.$$
Whenever `|x_P - x_Q|` is tiny (the exact condition LSH bucketing selects for!), its modular inverse `(x_P - x_Q)^{-1} mod p` obeys `d * inv >= p + 1`, so `inv >= (p + 1) / d` **blows up across `F_p`**, completely destroying Euclidean contraction and scrambling `x(P - Q)` uniformly over `F_p`. Without norm contraction, near-collisions carry zero information about `k`, forcing LSH to collapse to `eps = 0` exact-match collision detection (`Omega(sqrt(N))` birthday / Pollard rho barrier).

This study tests and formally proves this dichotomy across **5 panels**.

## 2. Experimental Design (5 Panels)

All pseudorandom instances are generated deterministically from `SEEDS.json` via `splitmix64-v1`.

### Panel 1 — Positive Control A: Zero-Dep Rust Micciancio–Voulgaris `GaussSieve` & Angular LSH on Random `Z^d` Lattices
- **Instances:** `24` random full-rank integer lattices (`6` each at dimensions `d in {8, 10, 12, 14}`) `[pcc:unverified]`.
  - Each lattice is constructed from a random prime `q` of `3 d` bits (`det(L) = q` exact) in Goldstein–Mayer HNF (`B[0][0] = q`, `B[i][i] = 1`, `B[i][0] = r_i` uniform in `[1, q-1]`), scrambled by `24` random unimodular `SL_d(Z)` elementary row operations so the input basis is non-trivial while `det(L) = q` remains exact.
  - Because `d` is even, the exact Gaussian Heuristic is `GH(L) = q^{1/d} / (pi^{d/2} / (d/2)!)^{1/d}`.
- **Algorithms:**
  1. **Exact Micciancio–Voulgaris `GaussSieve`:** Klein discrete Gaussian sampler (built on Gram–Schmidt orthogonalization of an LLL-preprocessed/moderate basis with inflated sampling width `sigma` so sampled vectors start well above `GH(L)`), maintaining pairwise Gauss-reduced list `L` and re-reduction stack `S`. Every reduction step enforces strict integer squared-norm descent `||v +/- w||^2 < ||v||^2`.
  2. **Angular LSH-Bucketed `GaussSieve` (`SimHash`/`BDGL`-style):** `T = 4` independent random-hyperplane tables of `k_h = 6` bits each (probing both bucket `h_t(v)` and antipodal bucket `~h_t(v)` for signed reduction `v +/- w`), run on the exact same `24` lattices.
- **Verification & Metrics:**
  - Exact lattice membership (`(v_0 - sum_{i>=1} r_i v_i) mod q == 0`) on `100.0%` of output shortest vectors `[pcc:unverified]`.
  - Exact pairwise Gauss-reduced certificate (`||u +/- v||^2 >= max(||u||^2, ||v||^2)` for all `u != v` in final exact list `L`) `[pcc:unverified]`.
  - Monotonic norm-reduction count, initial-to-final norm ratio, `||v_min|| / GH(L) <= 1.15` on `24/24` lattices, and inner-product comparison reduction ratio `exact_comparisons / lsh_comparisons` `[pcc:unverified]`.

### Panel 2 — Positive Control B: Additive `F_p^+` `GaussSieve` Interval-Bucketing Contraction
- **Instances:** `24` primes `p` spanning `12..20b` (`3` primes each at `b in {12, 13, 14, 15, 16, 17, 18, 20}`) `[pcc:unverified]`.
- **Protocol:** Given `G in F_p^*`, secret `k in [1, p-1]`, target `Q = (k * G) mod p`:
  - Initialize a pool of `M = 48` random known-scalar states `(a_i, b_i, x_i)` with `x_i = (a_i * G + b_i * Q) mod p` in `[0, B_0)`, `B_0 = p`.
  - In round `r`, partition `[0, B_r)` into `K = 16` equal-width buckets of width `W_r = ceil(B_r / K)`.
  - For distinct pairs `(i, j)` landing in the same bucket with `x_i >= x_j`, form the difference `(a_i - a_j mod p, b_i - b_j mod p, x_i - x_j)`.
  - Verify `x_i - x_j < W_r` on every bucketed pair (`100.0%` deterministic contraction), halt immediately upon `x_i - x_j == 0` with `(b_i - b_j) mod p != 0`, recover `k_rec = -(a_i - a_j) * (b_i - b_j)^{-1} mod p`, and verify `k_rec == k` and `(k_rec * G) mod p == Q`.
  - Also run the matched `F_p^+` near-collision leakage positive control (`500` pairs per prime with `0 < |x_i - x_j| < p / 64`) to calibrate Panel 3B's statistical detector.
- **Metrics:** Exact solve rate (`24/24`), bucket contraction rate (`100.0%`), round count vs `ceil(log_16(p)) + 2`, and OLS log-log `ops` scaling slope vs `log2(p)` `[pcc:unverified]`.

### Panel 3A — Cold `E(F_p)` Chord-Pole Blowup & LSH-Bucket Non-Contraction Wall
- **Instances:** `28` cold prime-order elliptic curves `E(F_p): y^2 = x^3 + a x + b` spanning `12..18b` (`2` at `12b`, `4` at `13b`, `4` at `14b`, `4` at `15b`, `5` at `16b`, `5` at `17b`, `4` at `18b`), verified prime `p`, prime `#E(F_p) = N != p`, non-supersingular `t != 0`, exact generator order `N` `[pcc:unverified]`.
- **Part 3A.1 (`28,000` Tight-Bucket Pairs):**
  - On each curve, sample `1,000` distinct known-scalar point pairs `(P_i, P_j)` satisfying `0 < |x(P_i) - x(P_j)| < p / 64` (top `1.5625%` closest `x`-coordinates) plus `1,000` matched unbucketed random distinct pairs as the null control.
  - Verify `(x_P - x_Q)^2 * (x(P - Q) + x_P + x_Q) == (y_P + y_Q)^2 (mod p)` on all `28,000` pairs.
  - Compute `x(P_i - P_j) / p` (mean, std), symmetric norm `min(x(R), p - x(R)) / (p/2)`, fraction landing in `[0, p/64)` vs uniform `1/64 = 1.5625%`, normalized modular inverse `((x_P - x_Q)^{-1} mod p) / p`, and Welch `Z`-score vs unbucketed random pairs.
- **Part 3A.2 (Live Cold `E(F_p)` LSH-Bucketed `GaussSieve`):**
  - Run the matched `K = 16` interval-bucket `GaussSieve` (`M = 40` initial distinct-`x` points, `R = ceil(log_16(p)) + 2` rounds) minimizing symmetric `x`-norm `min(x(P), p - x(P))` via `P_i +/- P_j`. Record cold solves (`0/28`), norm stall ratio, and round-by-round contraction rate.

### Panel 3B — Cold `E(F_p)` Near-Collision Zero-Information Wall
- Using the exact `28,000` close-`x` pairs `(P_i, P_j)` (`0 < |x(P_i) - x(P_j)| < p / 64`, `P_i = [a_i]G + [b_i]Q`) from Panel 3A:
  - Compute the near-collision linear estimator `k^- = -(a_i - a_j)(b_i - b_j)^{-1} mod N` (whenever `b_i != b_j mod N`).
  - Evaluate per curve (`1,000` pairs/curve) and pooled (`28,000` pairs):
    1. ROC-`AUC` of closeness score `1 - |x(P_i) - x(P_j)| / (p/64)` for predicting `LSB(k^-) == LSB(k)`,
    2. `Z_lsb` of `LSB(k^-) == LSB(k)` hit rate vs `0.500` and `Z_prox` of modular proximity `dist_N(k^-, k) / (N/2)` vs `0.500`,
    3. Miller–Madow bias-corrected mutual information `MI_bc` (`4 x 4` bins between `|x(P_i) - x(P_j)|` quartile and `dist_N(k^-, k)` quartile, in bits).
  - Contrast directly against the calibrated Panel 2 `F_p^+` near-collision positive control (`24` primes).

### Panel 4 — E2E Head-to-Head Benchmarks
- Run `W = 16` negation-map cycle-free Pollard rho (`4` independent targets per curve across all `28` cold curves = `112` targets) `[pcc:unverified]`.
- Verify `112/112` exact `[k_rec]G == Q` solves, record group operations, wall time, working memory (`< 2 KiB`), and OLS log-log `ops` slope vs `log2(N)`.
- Compare head-to-head against Panel 2 (`F_p^+` `GaussSieve`, `24/24`), Panel 1 (`Z^d` `GaussSieve` + LSH, `24/24`), and Panel 3A (cold `E(F_p)` `GaussSieve`, `0/28`).

### Panel 5 — Pure Core Lean 4 Formalization
- Implement `lean/GaussSieveLshNonContractionEcWall.lean` under `leanprover/lean4:v4.34.1` with zero external dependencies (NO Mathlib), `>= 150` public constructive theorems, `0 sorry`, no `native_decide`, and standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`.

## 3. Verification, Reproducibility & Clean-Tree Hygiene
- Zero-dep Rust crate (`#![forbid(unsafe_code)]`) must pass `cargo clippy --all-targets -- -D warnings` with `0` warnings and `timeout 15 cargo test --release` in `< 2 s` `[pcc:unverified]`.
- Benchmark run must execute under `python3 tools/benchrec.py` on a clean git tree (`commit_dirty: false`) with wall time `< 20 s` (target `< 3 s`) `[pcc:unverified]`.
- Pinned Otto certificate verifier (`otto_lab/check_wave105b.py`) must pass `otto verify`, `otto audit --reverify` (exit `0`), and `otto lint-prose REPORT.md` (exit `0`).
- Vector visuals `REPORT.svg` and `REPORT.pdf` (`< 64 KiB` each) rendered directly from committed `results.json`.
- Delete `native/target/` and `lean/.lake/` before committing.
