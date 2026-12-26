# Protocol: `PRIME-DINUR-SHAMIR-CUBE-HIGHER-ORDER-DIFF-EC-WALL-20261225` (`EXP-PCUB-001`)

**Wave:** 104C (Permanent Prime-Field `E(F_p)` Research Campaign)
**Experiment ID:** `EXP-PCUB-001`
**Study Directory:** `research/prime_field_dinur_shamir_cube_higher_order_diff_ec_20261225/`
**Branch:** `research/prime-dinur-shamir-cube-higher-order-diff-ec-20261225`
**Status:** Preregistered before implementation and execution.

## 1. Research Question

In symmetric and algebraic cryptanalysis, **Dinur–Shamir Cube Attacks** and **Knudsen–Wagner Higher-Order Differential / Zero-Sum Distinguishers** exploit low algebraic degree $d$ via the $r$-th finite difference
$$\Delta^r_{h_1,\dots,h_r} f(k) = \sum_{v \in \{0,1\}^r} (-1)^{r - |v|} f\!\left(k + \sum_{i=1}^r v_i h_i\right).$$
When $f$ has algebraic degree $d$, every $(d+1)$-th difference vanishes identically ($\Delta^{d+1} f \equiv 0$, yielding a zero-sum distinguisher), and every $(d-1)$-th difference collapses to a linear **superpoly** $\Delta^{d-1} f(k) = c_1 k + c_0$, recovering the secret $k$ in $O(2^d)$ evaluations independently of field size $p$ [pcc:unverified].

Crucially, on a **cold prime-order elliptic curve $E(\mathbb{F}_p)$** with public instance $(G, Q = [k]G)$, every shifted point
$$Q + \left[\sum_{i=1}^r v_i h_i\right]G = \left[k + \sum_{i=1}^r v_i h_i\right]G$$
is **directly computable without an oracle**! Why do cold $E(\mathbb{F}_p)$ Dinur–Shamir cube sums and higher-order finite differences (both over $\mathbb{F}_p$ and over $\mathbb{F}_2$ bit-XOR cubes) never vanish, never collapse to linear superpolys, and saturate maximal finite-difference degree $\deg_\Delta$ near $N - 1$, leaving the $\Omega(\sqrt{N})$ Pollard rho floor intact [pcc:unverified]?

## 2. Five-Panel Experimental Design

All deterministic seeds, prime/curve schedules, and parameters are frozen in `SEEDS.json` (`splitmix64-v1`, master seed `202612251043`).

### Panel 1: Positive Control A — Live Dinur–Shamir Cube Attack & Knudsen–Wagner Higher-Order Differential Key Recovery (`F_p` & `F_2`)
- **`F_p` Polynomial Suite (`48` secret-keyed polynomials):** `16` deterministic primes spanning `12..20b`, with `3` polynomials per prime cycling degrees $d \in \{2, 3, 4, 5\}$ (`12` polynomials per degree, `48` total) of the form $P(k) = \sum_{j=0}^d a_j k^j \bmod p$ with $a_d \not\equiv 0 \pmod p$.
  - **Knudsen–Wagner Zero-Sum Check:** Evaluate $\Delta^{d+1}_{h_1,\dots,h_{d+1}} P(k) \bmod p$ across `4` independent shift tuples per polynomial (`192` total checks) and verify exact `0 mod p` (`48/48` polynomials, `0` exceptions).
  - **Dinur–Shamir Superpoly Linear Key Recovery:** Reconstruct $c_0 = \Delta^{d-1} P(0)$ and $c_1 = \Delta^{d-1} P(1) - c_0 \equiv d! \cdot a_d \prod h_i \pmod p$, evaluate $S = \Delta^{d-1} P(k_{\text{secret}})$, solve $k_{\text{rec}} = (S - c_0) c_1^{-1} \bmod p$, and verify exact `k_rec == k_secret` (`48/48` = `100.0%`) with OLS slope of $\log_2(\text{evals})$ vs $\log_2(p)$ equal to `0.0000` (`<< 0.50`) [pcc:unverified].
- **`F_2` Boolean Cube Suite (`24` instances):** `12` degree-`3` and `12` degree-`4` Boolean polynomials $g(v, k)$ over $n = 16$-bit secret keys $k \in \mathbb{F}_2^{16}$ with dense lower-degree nonlinear noise.
  - Verify `24/24` (`100.0%`) exact affine superpoly extraction, $\mathbb{F}_2$ Gaussian key recovery `k_rec == k_secret`, and identically vanishing $(d+1)$-style max-degree zero-sums [pcc:unverified].

### Panel 2: Positive Control B — Live Quadratic & Cubic `F_p^+` Map Collapse vs Generic Birthday Walk
- **`24` primes (`12..20b`):** On each prime $p$, test secret-keyed quadratic maps $f(k) = (a k^2 + b k + c) \bmod p$ via `2`-evaluation $\Delta^1 f(k) = f(k+1) - f(k) = 2ak + (a+b) \bmod p$ and cubic maps $g(k) = (a k^3 + b k^2 + c k + d) \bmod p$ via `3`-evaluation $\Delta^2 g(k) = 6ak + (6a+2b) \bmod p$.
- Compare against a matched generic birthday-walk / random-collision baseline (`4` replicates per prime) on $\mathbb{F}_p$. Verify `24/24` (`100.0%`) exact recoveries for both quadratic (`2` evals, `OLS = 0.0000`) and cubic (`3` evals, `OLS = 0.0000`), achieving `> 100x` evaluation speedup over the birthday walk at `20b` [pcc:unverified].

### Panel 3A: Exact Exhaustive Cold $E(\mathbb{F}_p)$ Higher-Order Difference Degree Wall (`16` Curves, `p in [101, 509]`)
- Select `16` deterministic non-anomalous prime-order curves $E(\mathbb{F}_p)$ with $p \in [101, 509]$ and $N = \#E(\mathbb{F}_p) < p$ (ensuring $r! \not\equiv 0 \pmod p$ for all $r \le N - 2$, so Newton forward-difference degree equals exact $\mathbb{F}_p[X]$ interpolation degree).
- Compute the full Newton forward-difference table $\Delta^r x([k]G) \bmod p$ ($h = 1$):
  1. Check all orders $r \in \{1, \dots, 16\}$ across all interior affine indices $k = 1, \dots, N - 1 - r$: verify **`16/16` (`100.0%`)** curves have **zero identically vanishing differences** for all $r \le 16$, with pointwise zero rate $\approx 1/p$.
  2. Measure exact affine Newton degree $\deg_\Delta(x|_{1..N-1})$ (theoretical maximum $N - 3$ due to elliptic negation palindromicity $x([N-k]G) = x([k]G)$ on even length $N - 1$), affine $y$-degree $\deg_\Delta(y|_{1..N-1})$ (ceiling $N - 2$), and full-cyclic degree $\deg_\Delta(x|_{0..N-1})$ with $x(\mathcal{O})=0$ (ceiling $N - 1$), alongside matched random permutations of $\mathbb{F}_p$.
  3. Verify `deg_Delta(x|_{1..N-1}) >= N - 3` (`mean deg_Delta / (N - 2) ~ 0.995..1.000`, `OLS ~ 1.00`, `R^2 > 0.9999`) [pcc:unverified].

### Panel 3B: Cold $E(\mathbb{F}_p)$ Live Shifted-Point $Q + [\sum v_i h_i]G$ Dinur–Shamir Cube-Sum & Superpoly Independence Wall
- **`28` cold prime-order curves (`12..18b`, `4` per bit-size) $\times$ `1,000` cold targets $Q = [k]G$ = `28,000` cold targets.**
- For each target $Q$ and cube dimension $d \in \{1, 2, 3, 4, 5\}$, compute directly from $(G, Q)$ without using $k$:
  - $\mathbb{F}_p$ Dinur–Shamir cube sum: $S_d(Q) = \sum_{v \in \{0,1\}^d} (-1)^{d - |v|} x(Q + [\sum_{i=1}^d v_i h_i]G) \bmod p$.
  - $\mathbb{F}_2$ bit-XOR cube sum: $X_d(Q) = \bigoplus_{v \in \{0,1\}^d} (x(Q + [\sum_{i=1}^d v_i h_i]G) \mathbin{\&} 1)$.
- Audit across all `28` curves and `5` dimensions:
  - Vanishing rate (`F_p` zero rate $\approx 1/p$, `F_2` zero rate $\approx 0.50$, `0/28` curves vanish).
  - Linear superpoly key-recovery attempt (fit $S_d(Q) = c_1 k + c_0 \bmod p$ on calibration points and test on cold targets) -> `0/28` cold solves.
  - `LSB(k)` and `MSB(k)` ROC `AUC`, `F_2` XOR-cube parity agreement Z-scores, and 8×8 Miller–Madow bias-corrected mutual information `MI_bc` (`mean AUC ~ 0.50`, `MI_bc ~ 0.000` bits, `max |Z| < 3.5`) [pcc:unverified].

### Panel 4: End-to-End Head-to-Head Benchmarks
Compare live solver arms with exact verification rates, operation counts, memory, and OLS scaling slopes:
1. `dinur_shamir_fp_cube_control`: `48/48` (`100%`) verified (`12..20b`, $d \in \{2..5\}$, `OLS = 0.0000`).
2. `dinur_shamir_f2_cube_control`: `24/24` (`100%`) verified ($n = 16$, $d \in \{3, 4\}$).
3. `quadratic_cubic_delta_control`: `24/24` (`100%`) verified (`12..20b`, `2`/`3` evals, `OLS = 0.0000`, `> 100x` faster than birthday walk at `20b`).
4. `cold_ec_dinur_shamir_cube_probe`: `0/28` cold curves solved for $d \le 5$ (guaranteed zero-sum requires $d \ge \deg_\Delta \ge N - 3 \implies \Omega(2^{N-3})$ cube evaluations).
5. `cold_ec_pollard_rho_w16_neg`: `112/112` (`100%`) verified cold solves (`4` targets/curve across `28` curves `12..18b`, `OLS ~ 0.50`, $O(1)$ RAM) [pcc:unverified].

### Panel 5: Zero-Dependency Core Lean 4 Formalization (`lean/DinurShamirCubeHigherOrderDiffEcWall.lean`)
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies (NO Mathlib).
- Prove `>= 150` public constructive theorems with `0 sorry`, `0 admit`, `0 axiom`, `0 native_decide`, standard axioms `[propext, Quot.sound]` only, building in `< 15 s`:
  - Exact Newton finite-difference operator, linearity, shift commutation, and degree drop (`diff_poly_deg_drop` & `diff_vanishes_above_deg`), leading-term factorial $\Delta^d (c k^d) = c \cdot d!$, and linear superpoly recovery $\Delta^{d-1} P(k) = c_1 k + c_0$;
  - $\mathbb{F}_2$ Boolean XOR-cube operator, linearity, and zero-sum above ANF degree;
  - Exact cold-target shifted-cube computability $[k]G + [c]G = [k+c]G$;
  - Palindromic negation symmetry bound explaining $x([N-k]G) = x([k]G) \implies \Delta^{N-2} x([1]G) = 0$;
  - Exact converse degree lower bound (`vanishing_diff_implies_low_deg`): $\Delta^r f \equiv 0$ over $\mathbb{F}_p$ ($r < p$) forces $f$ to agree with a polynomial of degree $< r$, so maximal-degree $x([k]G)$ admits no vanishing cube of dimension $r < \deg_\Delta$ and forces $\ge 2^r$ evaluations;
  - Concrete `secp256k1` certification: guaranteed zero-sum cubes require $r \ge \deg_\Delta \gg 256 \implies 2^r \gg 2^{128}$ Pollard rho barrier [pcc:unverified].

## 3. Execution, Safety & Verification Gates
- Zero external Rust crates, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings.
- Mandatory timeouts: `timeout 15 cargo test --release` (`< 2 s`), `timeout 30 <binary>` (`< 3 s` native, `< 10 s` `benchrec`), `timeout 120 lake build` (`< 15 s`).
- Clean-tree `tools/benchrec.py` record (`commit_dirty: false`), Otto `verify` + `audit --reverify` exit `0`, `otto lint-prose REPORT.md` exit `0`, `REPORT.{md,svg,pdf}` `< 64 KiB` each, `tools/prepush_research_gate.py --base origin/main` = `STATUS: OK`.
- Zero `PCC-*` IDs minted; all empirical figures tagged `[pcc:unverified]`.
