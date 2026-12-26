# Protocol: Real-Quadratic Function-Field Infrastructure & Continued-Fraction Expansion (`Y^2 = D_4(X)`) on Prime-Order `E(F_p)` (`PRIME-REAL-INFRASTRUCTURE-CF-20261225`)

- **Study ID:** `PRIME-REAL-INFRASTRUCTURE-CF-20261225` (`EXP-PRICF-001`)
- **Wave:** Wave 56A
- **Branch:** `research/prime-real-infrastructure-cf-20261225`
- **Status:** Frozen before implementation (`Commit 1`)
- **Seeds Manifest:** `research/prime_field_real_infrastructure_cf_20261225/SEEDS.json` (immutable after Commit 1)
- **Predictions:** `research/prime_field_real_infrastructure_cf_20261225/PREDICTIONS.md`
- **Experiment Spec:** `research/prime_field_real_infrastructure_cf_20261225/experiment.yaml`

---

## 1. Scientific Question & Mathematical Motivation

Every smooth elliptic curve $E / \mathbb{F}_p : y^2 = x^3 + A x + B$ ($p > 3$) with a non-2-torsion rational point $G = (x_G, y_G) \in E(\mathbb{F}_p)$ ($y_G \ne 0$) admits an exact birationally equivalent **real-quadratic quartic model**
$$C_4 : Y^2 = D_4(X), \qquad D_4(X) = X^4 - 6 x_G X^2 - 8 y_G X - (3 x_G^2 + 4 A) \in \mathbb{F}_p[X]$$
with **two distinct $\mathbb{F}_p$-rational points at infinity $\infty_+, \infty_-$**, induced by the explicit rational map
$$X = \frac{y + y_G}{x - x_G}, \qquad Y = 2 x + x_G - X^2,$$
with exact rational inverse
$$x = \frac{X^2 - x_G + Y}{2}, \qquad y = X(x - x_G) - y_G.$$
Under this birational isomorphism:
- $\mathcal{O} \mapsto \infty_+$ (branch $Y / X^2 \to +1$),
- $G = (x_G, y_G) \mapsto \infty_-$ (branch $Y / X^2 \to -1$),
- $-G = (x_G, -y_G) \mapsto \left(-\frac{3 x_G^2 + A}{2 y_G},\; 3 x_G - X^2\right)$,
- The hyperelliptic involution $\iota(X, Y) = (X, -Y)$ corresponds to $P \mapsto G - P$ on $E(\mathbb{F}_p)$,
- The fundamental degree-$0$ infinity divisor class $D_\infty = [\infty_- - \infty_+] \in \mathrm{Pic}^0(C_4) \cong E(\mathbb{F}_p)$ corresponds to $G$.

Because $C_4$ is a real-quadratic function field, $\sqrt{D_4(X)} \in \mathbb{F}_p((1/X))$ admits a periodic **Artin–Stein continued-fraction (CF) expansion** generating the Shanks–Stein–Scheidler real-quadratic **infrastructure** of reduced principal ideals $\mathfrak{a}_i = [Q_i(X), P_i(X)]$, partial quotients $a_i(X) \in \mathbb{F}_p[X]$, and fundamental regulator $R_{\text{CF}} = \deg(\varepsilon)$.

This study tests rigorously whether transferring prime-order $E(\mathbb{F}_p)$ ECDLP into its real-quadratic quartic CF infrastructure model yields **any** relation-harvesting (index-calculus splitting), regulator-compression ($R_{\text{CF}} < N$), partial-quotient statistical bias, or step-cost advantage over standard Weierstrass $W = 16$ Pollard $\rho$, and contrasts $g = 1$ directly against a **genus-$3$ real-quadratic hyperelliptic positive control** $Y^2 = D_8(X)$ running the identical Artin–Stein CF engine `[pcc:unverified]`.

---

## 2. Exact Algorithms & Invariants

### 2.1 Artin–Stein Continued-Fraction Engine (Generic Even-Degree $D(X)$)

For any monic square-free $D(X) \in \mathbb{F}_p[X]$ of degree $2g + 2$ ($p > 2$):
1. Compute the unique monic polynomial $S(X) = \lfloor \sqrt{D(X)} \rfloor$ of degree $g + 1$ satisfying $\deg(D - S^2) \le g$.
2. Initialize $Q_0 = 1$, $P_0 = 0$, $a_0 = S$, and for $i = 0, 1, 2, \dots$:
   - Compute Euclidean quotient and remainder $P_i + S = a_i Q_i + r_i$ with $\deg(r_i) < \deg(Q_i)$ (for $i = 0$, $a_0 = S$, $r_0 = 0$).
   - Update $P_{i+1} = S - r_i$ (equivalently $a_i Q_i - P_i$ for $i \ge 1$; $P_1 = S$).
   - Compute exact polynomial quotient $Q_{i+1}^{\text{raw}} = (D - P_{i+1}^2) / Q_i$ (asserting zero remainder!) and normalize $Q_{i+1} = \mathrm{monic}(Q_{i+1}^{\text{raw}})$.
   - Record $\deg(Q_{i+1}) \le g$ and $\deg(a_i) = (g + 1) - \deg(Q_i)$ (for $i \ge 1$).
3. A CF cycle closes at the least $\ell \ge 1$ where $\deg(Q_\ell) = 0$ ($Q_\ell = 1$), yielding exact regulator
   $$R_{\text{CF}} = \sum_{i=1}^{\ell} \deg(a_i).$$
   For $g = 1$ on prime-order $E(\mathbb{F}_p)$ with generator $G$, theory predicts $\ell = N - 1$, $\deg(Q_i) = 1$ and $\deg(a_i) = 1$ for $1 \le i \le N - 2$, $\deg(Q_{N-1}) = 0$ and $\deg(a_{N-1}) = 2$, hence $R_{\text{CF}} = (N - 2) \cdot 1 + 2 = N$ `[pcc:unverified]`.

### 2.2 Exact Real-Quadratic Infrastructure Arithmetic (`C_4`, $f$-Representations)

States in $C_4$ infrastructure are canonical Stein $f$-representations $(\mathfrak{a}, f) = ([Q, P], f)$ with $Q$ monic, $\deg Q \le 1$, $Q \mid (D_4 - P^2)$, $P = S - ((S - P) \bmod Q)$, and $0 \le f \le 1 - \deg Q$:
- $([1, S], 0)$ corresponds to $\mathcal{O} = [0]G$,
- $([1, S], 1)$ corresponds to $G = [1]G$,
- $([X - X_k, P_k], 0)$ corresponds to $[k]G$ for $2 \le k \le N - 1$.

All three operations use **pure $\mathbb{F}_p[X]$ ideal arithmetic** (never mapping back to Weierstrass during solving):
- **Baby step $\rho$ (`infra_baby_step`):** Exact Artin–Stein CF step advancing distance by $+1$.
- **Giant step / infrastructure addition (`infra_add`):** Exact Cantor ideal composition (extended GCD in $\mathbb{F}_p[X]$) followed by Stein real-quadratic adapted reduction $P_{\text{adapt}} = S - ((S - P_{\text{comp}}) \bmod Q_{\text{comp}})$, $Q' = \mathrm{monic}((D_4 - P_{\text{adapt}}^2) / Q_{\text{comp}})$, $P' = -P_{\text{adapt}} \pmod{Q'}$ and exact distance-adjustment baby step (`+1` or `+2` as dictated by $\deg(G)$ and $\deg(Q')$).
- **Negation (`infra_neg`):** Maps $([Q, P], 0) \mapsto \rho([Q, -P_{\text{adapt}}])$ (since $\iota(P) = G - P$, so $-P = \iota(P) - G$; equivalently exact inverse in $f$-representations).

### 2.3 Exact Cost Instrumentation

Every field operation inside the E2E solvers is counted identically across all three arms:
- `fmul`: $\mathbb{F}_p$ multiplications (including squarings),
- `finv`: $\mathbb{F}_p$ inversions (via extended Euclidean algorithm),
- `ops30`: standard prime-field cost model `fmul + 30 * finv`,
- `steps`: group / infrastructure steps (baby + giant steps for BSGS; walk steps + table precomp for $\rho$),
- `wall_us`: wall-clock microseconds per solve.

---

## 3. Experimental Panels

### Panel 1 — Exact Birational Quartic `Y^2 = D_4(X)` & CF Infrastructure Walk (`24` Prime-Order Curves, `10..18b`)

- **Curves:** `24` deterministic prime-order curves $E(\mathbb{F}_p)$ ($h = 1$, $|E(\mathbb{F}_p)| = N$ prime) generated from `SEEDS.json`:
  - `12` exhaustive-period curves across `10..14b` (`[10, 10, 11, 11, 12, 12, 12, 13, 13, 13, 14, 14]`),
  - `12` bounded-walk curves across `15..18b` (`[15, 15, 15, 16, 16, 16, 17, 17, 17, 18, 18, 18]`), mixing `generic` and `j = 0` prime-order curves.
- **Birational Verification:** `500` deterministic points per curve (`12,000` total checks) verifying $Y^2 \equiv D_4(X) \pmod p$ and exact forward/inverse round-trip recovery, including $\mathcal{O}, G, -G, 2G$ `[pcc:unverified]`.
- **CF Walk & Regulator Verification:**
  - Exhaustive full-period CF walk on all `12` `10..14b` curves (`~74,000` reduced ideals), verifying $R_{\text{CF}} = N$ and $\ell = N - 1$ exactly.
  - Bounded `5,000`-step CF walk on all `12` `15..18b` curves (`60,000` reduced ideals; `> 130,000` reduced ideals total across all `24` curves) plus exact giant-step order check confirming $\mathrm{ord}_{C_4}(D_\infty) = N$.
  - Record exact $\deg(Q_i)$ distribution, multi-factor splitting count (expected `0`), $\deg(a_i)$ distribution ($\Pr[\deg a_i = 1]$ vs $1 - 1/(N-1)$ and $1 - 1/p$), and `16`-bin chi-square uniformity of linear partial-quotient roots $-X_i \pmod p$ `[pcc:unverified]`.

### Panel 2 — Positive Control (`g = 3` Hyperelliptic `Y^2 = D_8(X)`) & Matched E2E Solves (`16` Prime-Order Curves, `12..18b`)

- **Panel 2A (`g = 3` Positive Control):**
  - `4` deterministic monic square-free degree-$8$ curves $Y^2 = D_8(X)$ per prime $p \in \{31, 61, 101, 251\}$ (`16` curves total), running `2,000` steps of the **identical** Artin–Stein CF engine per curve (`32,000` reduced ideals total).
  - Factor every reduced ideal polynomial $Q_i(X)$ completely over $\mathbb{F}_p$ (verifying roots $r_j \in \mathbb{F}_p$ and $P_i(r_j)^2 \equiv D_8(r_j) \pmod p$). Measure the complete $3$-linear-factor splitting rate (expected $\approx \frac{p(p-1)(p-2)}{6 p^3} \to 16.67\%$) and $\deg(a_i)$ distribution (`Pr[deg a_i = 1] -> 1 - 1/p`, `Pr[deg a_i >= 2] ~ 1/p`) `[pcc:unverified]`.
- **Panel 2B (Matched Scalar-Blind E2E Solves, `16` Curves `12..18b`, `8` Targets/Curve = `128` Solves/Arm, `384` Total Solves):**
  - Compare three scalar-blind solvers on identical `(curve, G, Q)` instances:
    1. `cf_infrastructure_bsgs`: Stein–Williams BSGS in $C_4$ real-quadratic infrastructure (exact CF baby steps + Cantor/Stein giant steps),
    2. `cf_infrastructure_rho`: $W = 16$ cycle-free Brent Pollard $\rho$ directly in $C_4$ real-quadratic infrastructure,
    3. `weierstrass_rho`: Matched $W = 16$ cycle-free Brent Pollard $\rho$ in affine Weierstrass $E(\mathbb{F}_p)$ using the exact same step multipliers $(a_r, b_r)$.
  - Independently verify `[k_rec]G == Q` on Weierstrass $E(\mathbb{F}_p)$ for every single solve (`384/384`).
  - Fit OLS log-log exponents of `ops30`, `fmul`, and `steps` vs $\log_2 N$ across `12..18b` (`expected ~0.50` across all three arms) and measure exact overhead ratios vs `weierstrass_rho` `[pcc:unverified]`.

### Panel 3 — Zero-Dependency Core Lean 4 Formalization (`lean/RealInfrastructureCfBarrier.lean`)

- Zero external dependencies under `leanprover/lean4:v4.34.1`, `0 sorry`, `0 axiom`, `0 native_decide`, standard Lean core axioms only (`#print axioms` checked), `lake build < 5 s` `[pcc:unverified]`.
- Formally certify `>= 35` theorems covering `[pcc:unverified]`:
  1. Polynomial degree additivity over integral domains/fields and the exact **`g = 1` degree-1 irreducibility theorem** (`deg(u) + deg(v) = 1 -> deg(u) = 0 \/ deg(v) = 0`), establishing why reduced ideals at $g = 1$ admit zero multi-factor smooth relations;
  2. Exact contrast at **`g >= 2`** (and explicit `g = 3` linear-factor product `(X - r_1)(X - r_2)(X - r_3)`): degree-$g$ polynomials admit nontrivial multi-factor splittings;
  3. Exact CF degree conservation (`deg(a_k) + deg(Q_k) = g + 1`), $g = 1$ partial-quotient dichotomy (`deg(a_k) in {1, 2}`), and exact period-regulator identity (`R = L + 1`);
  4. Exact birational quartic algebraic identity (`Y^2 = D_4(X)`), cardinality invariance (`|Pic^0(C_4)| = |E(F_p)| = N`), and prime-order regulator invariance (`N` prime, `ord(D) | N`, `ord(D) > 1` $\implies R = N$);
  5. Exact $\Omega(\sqrt{N})$ BSGS AM-GM covering floor (`4 * N <= (B + G)^2`), birthday collision pair bound, and step-cost overhead monotonicity (`c_infra >= c_weier -> c_infra * S >= c_weier * S`).

---

## 4. Guardrails, Hygiene & Runtime Budgets

- All Rust code: zero external dependencies (`Cargo.toml` empty `[dependencies]`), `#![forbid(unsafe_code)]`, strict bounded loop caps on all walks, `cargo clippy --all-targets -- -D warnings` with `0` warnings, `cargo test --release < 3 s`, full `benchrec` run `< 45 s` (target `< 20 s`).
- Public synthetic prime-order $E(\mathbb{F}_p)$ and $g = 3$ hyperelliptic curves only.
- Zero `PCC-*` IDs minted; every empirical count, ratio, exponent, or finding tagged `[pcc:unverified]`.
- Delete `native/target/` and `lean/.lake/` before Commit 3; keep `REPORT.svg` and `REPORT.pdf` strictly `< 64 KiB` each.
