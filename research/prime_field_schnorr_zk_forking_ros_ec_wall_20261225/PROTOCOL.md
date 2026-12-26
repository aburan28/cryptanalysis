# Experimental Protocol: `PRIME-ELLIPTIC-CURVE-PAIRING-FREE-ZERO-KNOWLEDGE-SCHNORR-FORK-20261225`

- **Experiment ID:** `EXP-PSCH-001`
- **Campaign Slug:** `PRIME-ELLIPTIC-CURVE-PAIRING-FREE-ZERO-KNOWLEDGE-SCHNORR-FORK-20261225`
- **Wave:** Wave 101D (Prime-Field `E(F_p)` ECDLP Research Campaign)
- **Date:** 2026-12-25
- **Branch:** `research/prime-schnorr-zk-forking-ros-ec-20261225`
- **Immutable Seed Manifest:** `SEEDS.json`

## 1. Scientific Question

In the Schnorr / BIP-340 zero-knowledge proof of knowledge of discrete logarithm (`R = [r]G`, challenge `c`, response `s = r + c*k mod N` with verification `[s]G == R + [c]Q`), three well-known attack modes break security when side conditions fail:
1. **Pointcheval–Stern Special Soundness (Forking Lemma):** Any two distinct challenges `c_1 != c_2 mod N` sharing the same nonce `r` (or satisfying a known affine recurrence `r_2 = a*r_1 + b mod N`) extract the secret key `k` in `O(1)` scalar arithmetic.
2. **Benhamouda–Lepoint–Loss–Orrù–Raykova `ROS` Concurrent Forgery (2021):** Across `ell = ceil(log2 N)` concurrently open signing sessions `R_0, ..., R_{ell-1}`, choosing binary-basis challenge pairs `c_{j, 1} - c_{j, 0} == 2^j mod N` forges a valid `(ell + 1)`-th signature `(R^*, c^*, s^*)` for any target hash `c^*` in `O(ell) = O(log2 N)` operations.
3. **Biased-Nonce Hidden Number Problem (`HNP` / `LLL`):** Leaking even `t = 4` most-significant bits (`r_i < N / 16`) across `d = 12` Schnorr signatures recovers `k` via Kannan-embedding `LLL` lattice reduction in polynomial time `O(log N)` reduction steps, decisively beating `O(sqrt(N))` Pollard rho.

Yet **Honest-Verifier Zero Knowledge (`HVZK`)** constructs exact valid transcripts `(R, c, s)` via `R = [s]G - [c]Q` **without knowing `k`**. This protocol methodically tests and formally certifies why neither passive unbiased Schnorr transcripts, `HVZK` self-simulation, nor oracle-free `ROS` linear combinations leak any bits of `k` or produce any sub-rho (`< O(sqrt(N))`) shortcut on cold single-target prime-order `E(F_p)`.

## 2. Deterministic Curve Generation & Verification Discipline

- All curves are short Weierstrass curves `E: y^2 = x^3 + a*x + b (mod p)` over prime `p > 3` with prime group order `N = #E(F_p)` (`N != p`, non-anomalous, non-supersingular, verified prime `p` and prime `N` by deterministic Miller–Rabin and exact Baby-Step Giant-Step / Schoof-free point counting for `12..22b`, plus exact verification `[N]G == O` and `G != O`).
- All PRNG draws are strictly derived from `SEEDS.json` (`splitmix64-v1`) with domain-separated streams per panel.
- Every claimed Schnorr signature `(R, c, s)` is independently verified via `[s]G == R + [c]Q` on `E(F_p)`.
- Every claimed discrete-log recovery `k_rec` is independently verified via `[k_rec]G == Q` on `E(F_p)`.

## 3. Five-Panel Experimental Architecture

### Panel 1 — Positive Control A: Live `O(1)` Pointcheval–Stern Forking Extraction & Live `O(b)` `ROS` Concurrent Forgery
- **Curves:** `24` prime-order curves across `b in {12, 14, 16, 18, 20, 22}` (`4` curves per bit width).
- **Nonce-Reuse & Affine-Nonce Extraction:** On each curve, run `100` nonce-reuse trials (`r_2 = r_1`, `c_1 != c_2`, `2,400` total) and `100` affine-nonce trials (`r_2 = a*r_1 + b mod N`, `c_2 != a*c_1 mod N`, `2,400` total). Verify `[s_i]G == R_i + [c_i]Q` and extract `k_rec` via `(s_1 - s_2)*(c_1 - c_2)^{-1} mod N` and `(s_2 - a*s_1 - b)*(c_2 - a*c_1)^{-1} mod N`. Record exact scalar op counts and OLS slope of `ln(ops)` vs `ln(N)`.
- **Live Concurrent `ROS` Forgery:** On each of the `24` curves, open `ell = ceil(log2 N)` concurrent signing sessions `R_j = [r_j]G`, commit `R^* = sum_{j=0}^{ell-1} R_j`, derive a fresh target challenge `c^* = H(R^*, m^*) mod N` distinct from all session challenges, construct binary-basis challenges `c_{j, 1} = (c_{j, 0} + 2^j) mod N`, decompose `delta = (c^* - sum c_{j, 0}) mod N = sum b_j * 2^j`, close each session `j` with `c_{j, b_j}` receiving `s_j`, and forge `s^* = sum s_j mod N`. Verify `[s^*]G == R^* + [c^*]Q`, `c^*` fresh, and measure operation scaling `OLS(ln ops vs ln N)`.

### Panel 2 — Positive Control B: Live Biased-Nonce Schnorr `LLL` / `HNP` Recovery
- **Curves:** `24` prime-order curves across `b in {14, 16, 18, 20, 22}` (`5, 5, 5, 5, 4` curves).
- **Biased-Nonce Oracle:** Generate `d = 12` valid Schnorr signatures with top `t = 4` MSBs zeroed (`0 <= r_i < floor(N / 16)`).
- **Kannan-Embedding `LLL` (`delta = 0.99`):** Build the centered `(d + 2) x (d + 2)` exact `i128` lattice basis with `M = 2^{t+1} = 32`, run zero-dependency FP-LLL (exact `i128` row operations + scaled `f64` Gram–Schmidt orthogonalization), scan reduced basis rows with `|v_{d+1}| == N` for `[k_rec]G == Q`, and compare both operation count and wall time against matched `W = 16` negation Pollard rho on the exact same `24` curves (`2` targets per curve = `48` matched solves).

### Panel 3A — Cold `E(F_p)` Perfect-`HVZK` Indistinguishability & Zero-Leakage Wall
- **Curves:** `28` cold prime-order curves across `b in {12, 14, 16, 18}` (`7` curves per bit width).
- **Transcript Generation:** On each curve, sample `1,000` independent cold key pairs `(k_i, Q_i = [k_i]G)`, generate `1,000` real unbiased Schnorr transcripts `(R_real, c_real, s_real)` using `k_i` (`28,000` total) and `1,000` `k`-free `HVZK`-simulated transcripts `(R_sim, c_sim, s_sim)` via `R_sim = [s_sim]G - [c_sim]Q_i` (`28,000` total). Verify `100.0%` pass `[s]G == R + [c]Q`.
- **Statistical Audits:**
  1. **Real vs `HVZK`-Sim Indistinguishability:** Compute two-sample Mann–Whitney `AUC` and standardized `|Z|` across all `4` transcript observables `(x(R), y(R), c, s)`. Gate: `|Z| > 3.5`.
  2. **Transcript-vs-`k` Zero-Leakage Audit:** Compute Mann–Whitney `AUC` (predicting `k >= N/2`), `|Z|`, and `8 x 8`-bin Miller–Madow bias-corrected mutual information `MI_bc` (in bits) between `(x(R_real), y(R_real), c_real, s_real)` and `k`. Gate: `|Z| > 4.0`.

### Panel 3B — Cold `E(F_p)` Passive Transcript / `ROS`-Without-Oracle / Unbiased-HNP Wall
- **Curves:** Same `28` cold curves (`12..18b`).
- **Three Cold Probes (zero oracle / unbiased nonces):**
  1. **Unbiased-Nonce `LLL`:** Run the exact Panel 2 Kannan-embedding `LLL` solver (`d = 12`) on `12` uniform-nonce (`r_i in [0, N-1]`) Schnorr signatures.
  2. **Passive Non-Repeating Transcript Algebra:** On `16` distinct-nonce unbiased Schnorr transcripts, evaluate all `C(16, 2) = 120` pairwise Pointcheval–Stern ratios `(s_i - s_j)*(c_i - c_j)^{-1} mod N` and `15` sequential affine probes `(s_{i+1} - s_i - 1)*(c_{i+1} - c_i)^{-1} mod N` against `[k_cand]G == Q`.
  3. **`HVZK`-Self-Simulated `ROS` Linear Combinations:** Without any signing oracle, generate `ell = ceil(log2 N)` `HVZK` transcripts, form their binary-basis sum `(R^*, c^*, s^*)`, check whether `c^*` matches an independent target hash `H(R^*, m^*)`, and evaluate pairwise/linear `k`-extraction attempts against `[k_cand]G == Q`.

### Panel 4 — E2E Head-to-Head Benchmarks
- On the `28` cold curves (`12..18b`), execute `W = 16` negation Pollard rho (`4` cold targets per curve = `112` solves, `O(1)` walk state = `16` affine points) and tabulate side-by-side against `O(1)` Pointcheval–Stern nonce-reuse, `O(b)` interactive `ROS` forgery, and `LLL` biased-nonce `HNP` on both control and cold regimes.

### Panel 5 — Core Lean 4 Formalization
- Implement `lean/SchnorrZeroKnowledgeForkingRosEcWall.lean` under `leanprover/lean4:v4.34.1` with zero external packages (NO Mathlib), `>= 150` public constructive theorems, `0 sorry`, no custom `axiom`, no `native_decide`, standard axioms `[propext, Quot.sound]` only, and `lake build < 15 s`.
- Certify: (i) exact Pointcheval–Stern special soundness and affine-nonce extraction; (ii) exact mutual-inverse `HVZK` bijection onto all `N^2` valid transcripts; (iii) non-repeating-nonce Pointcheval–Stern algebraic impossibility (`r_1 != r_2 => k_est != k`); (iv) exact `ROS` binary-basis forgery identity and oracle-dependence; (v) `HNP` Kannan-embedding short-vector identity; and (vi) concrete `secp256k1` / BIP-340 curve order, `HVZK` bijection over `Z / secp256k1_N Z`, and `2^{128}` Pollard rho cold barrier.

## 4. Reproducibility & Verification Gates
- Commit 1 freezes `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PSCH-001.yaml`, `experiment.yaml`, and `docs/ACTIVE.md` `[ ]`.
- Commit 2 adds the zero-dep `#![forbid(unsafe_code)]` Rust crate (`cargo clippy --all-targets -- -D warnings` clean, `timeout 15 cargo test --release` clean) and the Core Lean 4 package (`timeout 120 lake build` clean), with build directories purged before commit.
- Commit 3 runs `tools/benchrec.py` on a clean tree (`commit_dirty: false`, `wall_s < 20 s`), renders vector `REPORT.svg` and `REPORT.pdf` (`< 64 KiB` each), runs `otto verify`, `otto audit --reverify`, and `otto lint-prose REPORT.md`, updates `docs/ACTIVE.md` to `[x]`, and verifies `tools/prepush_research_gate.py --base origin/main` returns `STATUS: OK`.
