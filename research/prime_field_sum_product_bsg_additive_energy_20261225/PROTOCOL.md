# Wave 92A Protocol: Prime-Field `E(F_p)` Bourgain–Katz–Tao Sum-Product Repulsion, Additive Energy & Balog–Szemerédi–Gowers (`BSG`) Core Wall (`PRIME-SUM-PRODUCT-BOURGAIN-KATZ-TAO-ADDITIVE-COMB-EC-20261225`)

- **Study ID:** `PRIME-SUM-PRODUCT-BOURGAIN-KATZ-TAO-ADDITIVE-COMB-EC-20261225`
- **Experiment ID:** `EXP-PBKT-001`
- **Branch:** `research/prime-sum-product-bsg-additive-energy-20261225`
- **Owner:** `antigravity-wave92a`
- **Status:** Preregistered (Commit 1)
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

---

## 1. Scientific Question & Motivation

Additive combinatorics — Freiman's theorem, the Balog–Szemerédi–Gowers (`BSG`) theorem, Plünnecke–Ruzsa doubling (`|A + A| <= K |A|`), and Bourgain–Katz–Tao (`BKT`) sum-product repulsion (`max(|A + A|, |A * A|) >= |A|^{1 + eps}` in `F_p`) — identifies structured subsets of finite abelian groups via elevated additive energy:
$$E_+(A) = \bigl|\{(a,b,c,d) \in A^4 : a + b = c + d\}\bigr| = \sum_{s} r_{A+A}(s)^2 = \sum_{d} r_{A-A}(d)^2,$$
small doubling constants $K(A) = |A + A| / |A| = O(1)$, or popular differences $r_{A-A}(d) \ge c|A|$.

By Cauchy–Schwarz, every finite subset $A$ satisfies the exact Energy–Doubling inequality:
$$|A|^4 \le |A + A| \cdot E_+(A) \iff K(A) \ge \frac{|A|^3}{E_+(A)}.$$
For a uniformly random subset $B \subset G$ of size $M$ in a prime-order cyclic group $G$ of order $N$, the additive energy sits at the trivial-plus-collision floor:
$$E_{\mathrm{rand}}(M, N) = 2M^2 - M + \frac{M^2 (M - 1)^2}{N},$$
and the sumset size obeys the birthday expectation:
$$|B + B|_{\mathrm{rand}} \approx N \left(1 - \exp\!\left(-\frac{M(M+1)}{2N}\right)\right).$$

**Core Research Question:** Do natural coordinate-defined elliptic-curve factor bases $B \subset E(\mathbb{F}_p)$ (small-$x$ windows, $13$-smooth $x$, Legendre-QR-filtered $x$, and low-Hamming-weight $x$) exhibit **any** excess elliptic-curve additive energy $E_E(B) \gg E_{\mathrm{rand}}(M, N)$, small EC doubling $K_E(B) = |B +_E B| / |B|$, or `BSG` popular-difference core $r_{B -_E B}(D) \ge M/4$ capable of powering a Freiman-structured index calculus on cold prime-order $E(\mathbb{F}_p)$ `[pcc:unverified]`?

---

## 2. Five-Panel Experimental Design

### Panel 1 — Exact Freiman AP & Bourgain–Katz–Tao Sum-Product Positive Control A (`20` Primes `10b..16b`, `M in {32, 64, 128}`)
On `20` deterministic prime-order curves $E(\mathbb{F}_p)$ spanning `10b..16b` (`3` primes per bit length `10b..15b`, `2` primes at `16b`, all with $p, N > 2 \cdot 128 = 256$ so no progression wraps around), evaluate for each $M \in \{32, 64, 128\}$ (`60` instances total):
1. **`F_p^+` Arithmetic Progression $A = \{1, 2, \dots, M\} \subset \mathbb{F}_p$:**
   - Exact $|A + A| = 2M - 1$ ($K_+ < 2.0$) and exact $E_+(A) = (2M^3 + M) / 3$ ($\approx 0.667 M^3$), while $|A \cdot A| / |A|$ expands sharply (confirming `BKT` sum-product repulsion) `[pcc:unverified]`.
2. **`F_p^*` Geometric Progression $G_{\mathrm{gp}} = \{g^1, g^2, \dots, g^M\} \subset \mathbb{F}_p^*$** ($g$ a verified primitive root mod $p$):
   - Exact $|G_{\mathrm{gp}} \cdot G_{\mathrm{gp}}| = 2M - 1$ ($K_* < 2.0$) and exact $E_*(G_{\mathrm{gp}}) = (2M^3 + M) / 3$, while $|G_{\mathrm{gp}} + G_{\mathrm{gp}}| / |G_{\mathrm{gp}}|$ expands toward $M/2$ (bounded by $p/M$ at small primes), confirming `BKT` repulsion `[pcc:unverified]`.
3. **Planted EC Arithmetic Progression $A_{\mathrm{AP}} = \{[j]G : 1 \le j \le M\} \subset E(\mathbb{F}_p)$:**
   - Exact EC doubling $|A_{\mathrm{AP}} +_E A_{\mathrm{AP}}| = 2M - 1$ ($K_E < 2.0$) and exact EC additive energy $E_E(A_{\mathrm{AP}}) = (2M^3 + M)/3$ (`> 10x..42x` above $2M^2$, specifically `> 20x` at $M=64$ and `> 40x` at $M=128$).
   - Extract the affine $x$-coordinate set $X(A_{\mathrm{AP}}) = \{x([j]G) : 1 \le j \le M\} \subset \mathbb{F}_p$ (distinct since $2M < N$) and measure BOTH $F_p$-sumset doubling $|X +_{\mathbb{F}_p} X|/|X|$ and $F_p$-product doubling $|X \cdot_{\mathbb{F}_p} X|/|X|$ plus $E_+(X)/E_{\mathrm{rand}}(M,p)$ and $E_*(X)/E_{\mathrm{rand}}(M,p-1)$, testing `100%` sum-product dissociation between $E(\mathbb{F}_p)$ group addition and $\mathbb{F}_p$ coordinate arithmetic `[pcc:unverified]`.

### Panel 2 — Planted `BSG` Popular-Difference Relation-Harvest Positive Control B (`24` Curves `12b..18b`)
On `24` prime-order curves spanning `12b..18b`:
- Construct an unlabeled shuffled factor base $B_{\mathrm{planted}} \subset E(\mathbb{F}_p)$ of size $M = 128$ consisting of a hidden `50%` EC arithmetic progression $A_{\mathrm{AP}} = \{P_0 + [j]G : 0 \le j < 64\}$ mixed with `64` uniformly random points in $E(\mathbb{F}_p) \setminus A_{\mathrm{AP}}$.
- Measure exact $E_E(B_{\mathrm{planted}}) / E_{\mathrm{rand}}(128, N)$ (predicted `> 5x` excess) and $\max_{D \ne \mathcal{O}} r_{B-B}(D)$ (predicted $\ge 63 \ge 32$).
- Run the live **Balog–Szemerédi–Gowers (`BSG`) popular-difference extractor** (computing exact difference histogram $r_{B-B}(D)$, thresholding $r_{B-B}(D) \ge \tau = M/4 = 32$, identifying maximally popular step $D^*$, chaining the dense `BSG` core $C \subset B$ of length $L \ge 64$, and solving a planted target $Q = [k]G$ with $k \in [1, W]$, $W = \lfloor \sqrt{N} \rfloor$, via strided core giant steps of length $L$).
- Verify `24/24` (`100.0%`) dense core extraction, exact `[k_rec]G == Q` recovery, and OLS `ops30` scaling slope `< 0.25` (both total and online) versus `~0.50` Pollard $\rho$ `[pcc:unverified]`.

### Panel 3 — Core Prime-Field Cold `E(F_p)` Coordinate-Window Energy, Doubling & `BSG` Wall (`28` Cold Prime-Order Curves `12b..18b`, `M in {64, 128, 256}`)
On `28` strictly ordinary, cold, prime-order curves (`4` curves per bit length `12b..18b`; $N \ne p$, $j \notin \{0, 1728\}$), construct `4` natural coordinate-defined factor bases taking canonical half-plane sign $y \le (p-1)/2$ (eliminating trivial $(P, -P)$ cancellation pairs):
1. `small_x`: smallest $M$ valid $x$-coordinates on $E(\mathbb{F}_p)$.
2. `smooth_13`: smallest $M$ valid $13$-smooth $x$-coordinates ($x = 2^{e_2} 3^{e_3} 5^{e_5} 7^{e_7} 11^{e_{11}} 13^{e_{13}} < p$; if fewer than `256` exist at `12b`, record exact `m_actual = |B|` and normalize against exact `E_rand(m_actual, N)`).
3. `qr_x`: smallest $M$ valid $x$-coordinates that are also quadratic residues mod $p$ ($\left(\frac{x}{p}\right) = +1$).
4. `low_hw`: smallest $M$ valid $x$-coordinates ordered by ascending Hamming weight $\mathrm{popcount}(x)$ then ascending $x$.

For every `(curve, base, M)` tuple (`28 * 4 * 3 = 336` factor bases):
- Compute exact pair-sum histogram $r_{B +_E B}(S)$ and pair-difference histogram $r_{B -_E B}(D)$ via shared-denominator Montgomery batch inversion.
- Compute exact $E_E(B) = \sum_S r_{B +_E B}(S)^2$, exact ratio $E_E(B) / E_{\mathrm{rand}}(|B|, N)$, exact doubling $K_E(B) = |B +_E B| / |B|$, birthday ratio $|B +_E B| / |B +_E B|_{\mathrm{rand}}$, exact Cauchy–Schwarz product $|B +_E B| \cdot E_E(B) / |B|^4$ (must be $\ge 1.000000$), and exact $\max_{D \ne \mathcal{O}} r_{B -_E B}(D)$ (checking `0/28` curves ever reach the `BSG` popular-difference threshold $\tau = |B|/4$) `[pcc:unverified]`.

### Panel 4 — End-to-End Live Benchmarks (`28` Cold Curves `12b..18b` + `24` Planted Controls)
Compare live under identical exact field-operation accounting (`ops30 = fmul + 30 * finv`, plus `wall_ms` and `peak_bytes`):
1. `planted_bsg_popular_diff_solver` (`24` Panel 2 curves, `24/24` verified, strictly sub-$\rho$ OLS slope `< 0.25`).
2. `cold_ec_pollard_rho_w16_neg` (`28` Panel 3 cold curves $\times$ `4` cold targets = `112/112` verified, $W = 16$ negation-map Pollard $\rho$ with Brent cycle detection, $O(\sqrt{N})$ slope `~0.50`, $O(1)$ RAM `< 2 KiB`).
3. `cold_ec_bsg_popular_diff_probe` (`28` cold curves, `small_x` $M = 128$ factor base, identical `BSG` extractor with $\tau = 32$ -> `0/28` cold solves).
4. `cold_ec_smooth_x_bsg_probe` (`28` cold curves, `smooth_13` $M = 128$ factor base, identical `BSG` extractor with $\tau = 32$ -> `0/28` cold solves).

### Panel 5 — Zero-Dependency Core Lean 4 Formalization (`>= 120` Public Theorems, `0 sorry`)
File: `lean/SumProductAdditiveCombBsgEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms `[propext, Quot.sound]` only):
- Exact finite Cauchy–Schwarz inequality $\left(\sum_{i < n} f(i)\right)^2 \le n \sum_{i < n} f(i)^2$ and Energy–Doubling Theorem $|A|^4 \le |A + A| \cdot E_+(A)$.
- Exact Arithmetic Progression formulas: $|AP_M + AP_M| = 2M - 1$ and $3 \cdot E_+(AP_M) = 2M^3 + M$.
- Exact trivial-energy lower bound $2M^2 - M \le E_+(A)$ and **Random-Energy Quadratic Expansion Wall**: $E_E(B) \le c M^2 \implies c |B +_E B| \ge M^2$ (so $K_E(B) \ge M / c = \Omega(M)$, ruling out $O(1)$ Freiman doubling and `BSG` dense cores).
- Popular-difference energy identities ($\sum_d r(d)^2 = E_+(A)$, $\max_d r(d) \ge E_+(A)/|A - A|$), generic $\Omega(\sqrt{N})$ square-root wall, and `2^256` secp256k1 arithmetic certification `[pcc:unverified]`.

---

## 3. Implementation, Timeout & Verification Gates

- **Zero-dep Rust crate (`native/`):** `#![forbid(unsafe_code)]`, empty `[dependencies]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings, `timeout 15 cargo test --release` `< 2 s`, `timeout 30 <binary>` `< 5 s` (strictly `< 20 s`).
- **Zero-dep Lean 4 (`lean/`):** `leanprover/lean4:v4.34.1`, `>= 120` public `theorem` declarations, `0 sorry`, `0` custom `axiom`, `0` `native_decide`, `lake build < 15 s`.
- **Clean-tree `benchrec.py` + Otto verification:** `commit_dirty: false`, `otto verify` + `otto audit --reverify` exit `0`, `otto lint-prose REPORT.md` exit `0`, `REPORT.{md,svg,pdf}` all `< 64 KiB`, `tools/prepush_research_gate.py --base origin/main` = `STATUS: OK`.
