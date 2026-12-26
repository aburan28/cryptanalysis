# Pre-Registered Protocol: Maurer–Wolf `CDH => DLP` Equivalence via Smooth-Order Auxiliary Curves `E_aux(F_N)`, Bilinear `k = 2` `DDH` Controls, and Coordinate-Only `CDH` Obstruction on Cold Prime-Order `E(F_p)` (`PRIME-MAURER-WOLF-CDH-AUX-CURVE-REDUCTION-20261225`)

- **Study ID:** `PRIME-MAURER-WOLF-CDH-AUX-CURVE-REDUCTION-20261225`
- **Spec ID:** `EXP-PMWC-001`
- **Wave:** Wave 78C
- **Branch:** `research/prime-maurer-wolf-cdh-aux-curve-20261225`
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; deterministic `splitmix64-v1` streams)
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Scientific Question

Maurer (1994) and Maurer–Wolf (1999) proved that in any cyclic prime-order group $G = \langle g \rangle$ of order $N$, a Computational Diffie–Hellman (`CDH`) oracle $\mathrm{cdh}([a]G, [b]G) = [ab \bmod N]G$ reduces the Discrete Logarithm Problem (`DLP`) to $O(\sum_i e_i (\sqrt{q_i} + \log N))$ `CDH` queries whenever an auxiliary elliptic curve $E_{\text{aux}}(\mathbb{F}_N)$ has smooth order $M = \prod_i q_i^{e_i}$ with $\max q_i \le B_{\text{smooth}}$ (guaranteed by Hasse–Lenstra smoothness bounds around $N$). Crucially, this equivalence runs **in both directions** (`CDH <=> DLP`): without an external `CDH` oracle, emulating implicit field multiplication inside the exponent of a cold prime-order elliptic curve $E(\mathbb{F}_p)$ requires solving `CDH`, which on cold high-embedding-degree curves cannot be approximated from affine coordinates $(x(P), y(P))$.

This preregistered study executes a 4-pillar scientific audit contrasting live positive controls (exact Maurer–Wolf implicit `E_aux(F_N)` reduction and `k = 2` supersingular bilinear Tate-pairing `DDH` distinction) against cold prime-order `E(F_p)` coordinate-only `DDH`/`CDH` obstructions and live end-to-end solver comparisons, paired with a zero-dependency core Lean 4 formalization.

## 2. Three-Panel Experimental Design

### Panel 1 — Live Positive Control A: Exact Live Maurer–Wolf `CDH => DLP` Reduction via Smooth-Order Auxiliary Curves `E_aux(F_N)` (`12b..22b` Core + `24b..26b` Extension)

- **Target Curves:** Construct `32` cold prime-order non-anomalous curves $E(\mathbb{F}_p)$ (`4` curves/bit across `12, 14, 16, 18, 20, 22b` = `24` core curves, plus `4` curves/bit at `24, 26b` = `8` scale-extension curves; $j \notin \{0, 1728\}$, $N \neq p$, embedding degree $k = \mathrm{ord}_N(p) > 20$).
- **Smooth Auxiliary Curve Construction $E_{\text{aux}} / \mathbb{F}_N$:** For each target curve, deterministically search short Weierstrass curves $E_{\text{aux}} : Y^2 = X^3 + a_{\text{aux}} X + b_{\text{aux}}$ over $\mathbb{F}_N$ for a **cyclic** curve of $B_{\text{smooth}}$-smooth order $M = \#E_{\text{aux}}(\mathbb{F}_N) = \prod q_i^{e_i}$ inside the Hasse interval $[N + 1 - 2\sqrt{N}, N + 1 + 2\sqrt{N}]$, verifying an explicit generator $P_{\text{gen}}$ of exact order $M$.
- **Exact Implicit-Representation Arithmetic on $E_{\text{aux}}(\mathbb{F}_N)$ inside the Exponent of $E(\mathbb{F}_p)$:**
  - Represent any secret $x \in \mathbb{F}_N$ strictly as $\mathrm{Impl}(x) = [x]G \in E(\mathbb{F}_p)$ with zero integer access to $x$.
  - Implement counted `CDH` oracle `cdh([a]G, [b]G) = [a*b mod N]G`, exact implicit $\mathbb{F}_N$-inversion `[x^{N-2}]G` via $O(\log N)$ square-and-multiply `CDH` calls, exact implicit Weierstrass affine chord/tangent addition (plus projective Jacobian Weierstrass doubling/addition for cofactor multiplication, normalized via exact implicit inversion), and exact product-tree Pohlig–Hellman + BSGS across all prime-power factors $q_i^{e_i}$ of $M$.
  - **Explicit Embedding of $Q = [k]G$ into $E_{\text{aux}}(\mathbb{F}_N)$:** Search small shifts $d = 0, 1, 2, \dots$ for $X = k + d$ such that $rhs = X^3 + a_{\text{aux}} X + b_{\text{aux}}$ is a quadratic residue mod $N$ via the exact `CDH` Euler-criterion test $\mathrm{Impl}(rhs^{(N-1)/2}) == +G$, then compute $\mathrm{Impl}(Y) = \mathrm{Impl}(\sqrt{rhs})$ via exact implicit Tonelli–Shanks (`cdh(Impl(Y), Impl(Y)) == Impl(rhs)` verified on every solve!).
  - Recover $t_{\text{aux}} \in [0, M)$ with $P_{\text{impl}} = [t_{\text{aux}}] P_{\text{gen}}$, evaluate explicit $R = [t_{\text{aux}}] P_{\text{gen}}$ on $E_{\text{aux}}(\mathbb{F}_N)$, set $k_{\text{rec}} = (x(R) - d) \bmod N$, and verify $[k_{\text{rec}}]G == Q$.
- **Benchmarking (`5` targets/curve = `120` core solves on `12..22b`, `160` total solves on `12..26b`):** Measure exact `CDH` oracle calls, exact implicit $E_{\text{aux}}$ group operations, and matched `W = 16` $\langle -1 \rangle$-quotient Pollard $\rho$ operations on identical targets, computing OLS log-log scaling exponents $\alpha_{\text{maurer}}$ vs $\alpha_{\rho}$ and speedup ratios across `20b..26b` `[pcc:unverified]`.

### Panel 2 — Live Positive Control B: `k = 2` Supersingular Bilinear `DDH` Oracle vs Cold Prime-Order `E(F_p)` `DDH` Indistinguishability (`12b..18b`)

1. **Supersingular `k = 2` Bilinear `DDH` Control (`12b..18b`):**
   - Construct `12` supersingular curves $E_{\text{ss}}(\mathbb{F}_p) : y^2 = x^3 + x$ (`3` curves/bit for `12, 14, 16, 18b`) with $p \equiv 3 \pmod 4$, prime subgroup order $N \mid (p+1)$, embedding degree $k = 2$, and distortion map $\psi(x, y) = (-x, i y) \in E_{\text{ss}}(\mathbb{F}_{p^2})$ where $\mathbb{F}_{p^2} = \mathbb{F}_p[i]/(i^2 + 1)$.
   - Implement the exact live Miller-loop reduced Tate pairing $\hat{e}(P, Q) = f_{N, P}(\psi(Q))^{(p^2 - 1)/N} \in \mu_N \subset \mathbb{F}_{p^2}^*$ and decide `2,400` balanced tuples (`200`/curve: `100` DDH `([a]G, [b]G, [ab]G)` + `100` random `([a]G, [b]G, [c]G)`) via $\hat{e}(A, B) == \hat{e}(C, G)$ in $O(\log N)$ operations `[pcc:unverified]`.
2. **Cold Prime-Order `E(F_p)` `DDH` Indistinguishability (`12b..18b`, `19,200` Balanced Tuples):**
   - Across `24` cold prime-order $E(\mathbb{F}_p)$ curves (`6` curves/bit for `12, 14, 16, 18b`, $k = \mathrm{ord}_N(p) > 20$), evaluate `800` balanced tuples/curve (`19,200` total: `9,600` DDH + `9,600` random) using **`6` coordinate-only `DDH` discriminators**:
     1. `weierstrass_x_cross_ratio`: $((x_A - x_C)(x_B - x_G) / ((x_A - x_G)(x_B - x_C)) \bmod p) / p$.
     2. `semaev_s3_residual`: $(S_3(x_A, x_B, x_C) \bmod p) / p$.
     3. `legendre_product`: quadratic-character composite score from $(x_A \mid p)(x_B \mid p)(x_C \mid p)$ and $((x_A x_B - x_C) \mid p)$.
     4. `x_add_minus_xc`: $((x(A + B) - x_C) \bmod p) / p$.
     5. `lowdeg_bilinear_corr`: $((x_A x_B - x_C x_G) \bmod p) / p$.
     6. `slope_product_residual`: $((\lambda(A, B) x_C - y_C) \bmod p) / p$.
   - Compute exact ROC-`AUC` (Mann–Whitney U), two-sample `|Z|`, and 8-bin Miller–Madow bias-corrected mutual information `MI_bc` `[pcc:unverified]`.

### Panel 3 — Core Cold Prime-Field `E(F_p)` Audit: Coordinate-Only `CDH` Non-Approximability & End-to-End Live Solver Comparison

1. **Part 3A — Implicit-Multiplication Coordinate Approximation Audit (`24` Cold Curves, `12b..18b`):**
   - Across all `24` cold prime-order curves (`12b..18b`), fit degree-$\le 3$ bivariate polynomials $R(x_A, x_B)$ (`10` monomials) via (i) exact `10 x 10` $\mathbb{F}_p$ Gaussian elimination interpolation (`10` training pairs -> `500` holdout pairs/curve = `12,000` holdout pairs) and (ii) real-valued linear least squares (`500` training pairs -> `500` holdout pairs/curve = `12,000` holdout pairs) predicting $x([ab]G)$ and $\mathrm{LSB}(x([ab]G))$.
   - Contrast against a matched **additive $(\mathbb{F}_p, +)$ positive control** where $\mathrm{cdh}(A, B) = g^{-1} A B \bmod p$ is an exact degree-2 bivariate polynomial (`12,000/12,000` exact holdout recovery, `AUC = 1.0000`) `[pcc:unverified]`.
2. **Part 3B — End-to-End Live Solver Comparison (`20` Cold Curves, `12b..20b`, `100` Shared Targets):**
   - On `20` cold prime-order curves (`4`/bit across `12, 14, 16, 18, 20b`, `5` targets/curve = `100` shared targets = `300` verified solves `[k_rec]G == Q`), benchmark:
     - `maurer_wolf_cdh_oracle` (free `CDH` oracle -> counted `CDH` calls, $\alpha_{\text{maurer}} < 0.25$),
     - `rho_neg_w16` (coordinate-only $W = 16$ $\langle -1 \rangle$-quotient Pollard $\rho$, $O(1)$ RAM, $\alpha_{\rho} \approx 0.50$),
     - `maurer_wolf_with_rho_emulated_cdh` (replacing EVERY `CDH` oracle call with live $W = 16$ $\langle -1 \rangle$-$\rho$ + scalar multiplication, counting every honest EC addition -> $\alpha_{\text{emul}} > 0.50$, strictly worse than direct $\langle -1 \rangle$-$\rho$ by the exact `CDH`-call overhead factor!) `[pcc:unverified]`.

## 3. Machine-Checked Formalization (Zero-Dep Core Lean 4 `v4.34.1`)

`lean/MaurerWolfCdhAuxCurve.lean` (zero external dependencies, `>= 80` constructive theorems, `0 sorry`, `0` custom axioms, `0` `native_decide`, `lake build < 15 s`) formalizes:
1. Exact modular ring, prime divisibility, Fermat inversion `[a^{N-2}]G = [a^{-1}]G`, Euler Legendre criterion `[a^{(N-1)/2}]G`, and implicit Tonelli–Shanks loop invariant.
2. Exact implicit-representation homomorphism on $E_{\text{aux}}(\mathbb{F}_N)$ Weierstrass RHS, affine chord/tangent addition, negation $x$-invariance, and shift-$d$ key recovery.
3. Exact smooth-order Pohlig–Hellman + BSGS complexity $O(\sum e_i (\sqrt{q_i} + \log N))$ and Turing equivalence `CDH <=> DLP` plus emulated-`CDH` overhead barrier.
4. Bilinear pairing `DDH` soundness/completeness and supersingular $k = 2$ distortion-map correctness.
5. Shoup (1997) GGM quadratic-polynomial (`deg <= 2` in $(1, a, b)$) root-count bound (`<= 2N` out of `N^2`) forcing $\Omega(\sqrt{N})$ queries for `CDH`, plus the additive $(\mathbb{F}_p, +)$ degree-2 escape.

## 4. Invalidation & Quality Gates
- Rust crate: zero external crates, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` (`0` warnings), `cargo test --release` `< 2 s`.
- Clean-tree `benchrec.py` run: `commit_dirty: false`, `wall_s < 20 s`.
- Otto audit: `otto audit --reverify` (`exit 0`, `status: accept`) and `otto lint-prose REPORT.md` (`exit 0`).
- Visuals: `REPORT.svg` and `REPORT.pdf`, both `< 64 KiB`.
- Prepush gate: `python3 tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).
