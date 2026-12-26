# Protocol: Multivariate Howgrave–Graham / Coppersmith LLL Small-Root Solving of Prime-Field Semaev Polynomials (`PRIME-COPPERSMITH-SEMAEV-ROOTS-20261225`)

- **Study ID:** `PRIME-COPPERSMITH-SEMAEV-ROOTS-20261225`
- **Expspec ID:** `EXP-PCSR-001`
- **Branch:** `research/prime-coppersmith-semaev-roots-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

Decomposing a prime-field elliptic-curve target $Q = P_1 + P_2$ on $E(\mathbb{F}_p): y^2 = x^3 + A x + B$ with small coordinates $x(P_1), x(P_2) \in [1, X]$ ($X = p^\delta$) is equivalent to finding a small modular root of the third Semaev summation polynomial $S_3(x_1, x_2, x_Q) \equiv 0 \pmod{p}$. We ask three pre-registered questions:

- **Q1 (Live Bivariate Coppersmith / Howgrave–Graham LLL on $S_3^{\text{sym}}$ and $S_3^{\text{raw}}$):** Using exact zero-dependency `BigInt` LLL and modular Sylvester resultant + Cantor–Zassenhaus root extraction on $28\text{--}40$-bit prime-order curves $E(\mathbb{F}_p)$, does live Coppersmith small-root finding on the symmetric quadratic form $S_3^{\text{sym}}(e_1, e_2, x_Q) \equiv 0 \pmod{p}$ ($e_1 = x_1 + x_2 \le 2p^\delta$, $e_2 = x_1 x_2 \le p^{2\delta}$) and the raw bidegree-$(2,2)$ form $S_3^{\text{raw}}(x_1, x_2, x_Q) \equiv 0 \pmod{p}$ achieve `100%` positive-control recovery below their exact finite-$t$ Jochemsz–May bounds $\delta_{\text{HG}}(S_3^{\text{sym}}, t) = \frac{4t - 1}{24t + 12} \to \frac{1}{6}$ and $\delta_{\text{HG}}(S_3^{\text{raw}}, t) = \frac{4t - 2}{24t + 12} \to \frac{1}{6}$, and collapse sharply to `0%` above $\delta_{\text{HG}}$ (far below both the symmetric uniqueness ceiling $\delta_{\text{uniq}} = 1/3$ and the combinatorial sub-rho threshold $\delta_{\text{subrho}} = 1/2$) `[pcc:unverified]`?
- **Q2 (Higher-Arity $S_{m+1}^{\text{sym}}$ Bounds & End-to-End $p^{1-\delta}$ Collection vs. Pollard $\rho$):** Across arities $m \in \{2, 3, 4, 5\}$ ($S_3^{\text{sym}}, S_4^{\text{sym}}, S_5^{\text{sym}}, S_6^{\text{sym}}$), how does the exact Newton-polytope Coppersmith ceiling $\delta_{\text{HG}}(S_{m+1}^{\text{sym}}) = \frac{2}{m(m+1)2^{m-1}}$ compare to the uniqueness ceiling $\delta_{\text{uniq}} = \frac{2}{m(m+1)}$ and the sub-rho threshold $\delta_{\text{subrho}}(m) = \frac{1}{2(m-1)}$ (including live trivariate $S_4^{\text{sym}}$ construction and LLL testing at $t = 1$, $\dim = 35$), and what are the measured end-to-end scaling exponents on $14\text{--}20$-bit prime-order curves comparing $S_3^{\text{sym}}$ index calculus against matched $W = 16$ cycle-free Pollard $\rho$ `[pcc:unverified]`?
- **Q3 (Machine-Checked Structural Obstruction in Lean 4):** Can we prove the exact $S_3^{\text{sym}} = S_3^{\text{raw}}$ polynomial identity, exact finite-$t$ Howgrave–Graham shift-lattice formulas for both $S_3^{\text{sym}}$ and $S_3^{\text{raw}}$, the strict hierarchy $\delta_{\text{HG}}(S_{m+1}^{\text{sym}}) < \delta_{\text{uniq}}(S_{m+1}^{\text{sym}}) < \delta_{\text{subrho}}(m)$ for all $m \ge 2$, the unbalanced factor-base obstruction, and the universal $\alpha_{\text{IC}}(m) \ge 5/6 > 1/2$ sub-rho impossibility theorem in zero-dependency core Lean 4 (`v4.34.1`, `0 sorry`) `[pcc:unverified]`?

## 2. Panel 1: Live Bivariate Coppersmith / Howgrave–Graham LLL (`28..40b`)

### 2.1 Semaev Representations
For $E(\mathbb{F}_p): y^2 = x^3 + A x + B$ and affine target $Q = (x_Q, y_Q)$:
1. **Raw bidegree-$(2, 2)$ form:**
   $$S_3^{\text{raw}}(x_1, x_2, x_Q) = x_Q^2 (x_1 - x_2)^2 - 2 x_Q \big((x_1 + x_2)(x_1 x_2 + A) + 2B\big) + (x_1 x_2 - A)^2 - 4B(x_1 + x_2) \equiv 0 \pmod{p}$$
   with box bounds $|x_1|, |x_2| \le X = p^\delta$, monic leading monomial $x_1^2 x_2^2$, shift lattice $M_{\text{raw}}(t) = \{0, \dots, 2t\}^2$ of dimension $(2t + 1)^2$ ($t \in \{1, 2, 3\}$ giving $\dim \in \{9, 25, 49\}$), and exact finite-$t$ Howgrave–Graham bound $\delta_{\text{HG}}(S_3^{\text{raw}}, t) = \frac{4t - 2}{24t + 12} \to \frac{1}{6}$.
2. **Symmetric total-degree-$2$ form ($e_1 = x_1 + x_2$, $e_2 = x_1 x_2$):**
   $$S_3^{\text{sym}}(e_1, e_2, x_Q) = e_2^2 - 2 x_Q e_1 e_2 + x_Q^2 e_1^2 - (4 x_Q^2 + 2 A) e_2 - (2 A x_Q + 4 B) e_1 + (A^2 - 4 B x_Q) \equiv 0 \pmod{p}$$
   with bounds $|e_1| \le E_1 = 2X = \Theta(p^\delta)$, $|e_2| \le E_2 = X^2 = \Theta(p^{2\delta})$, monic leading monomial $e_2^2$, full total-degree-$2t$ simplex shift lattice $M_{\text{sym}}(t) = \{(i, j) : i + j \le 2t\}$ of dimension $(t + 1)(2t + 1)$ ($t \in \{2, 3, 4\}$ giving $\dim \in \{15, 28, 45\}$), and exact finite-$t$ Howgrave–Graham bound $\delta_{\text{HG}}(S_3^{\text{sym}}, t) = \frac{4t - 1}{24t + 12} \to \frac{1}{6}$.

### 2.2 Corpus, Sweep Schedule & Root Extraction
- **Curves (`12` synthetic prime-order curves):** `3` distinct prime-order curves $E(\mathbb{F}_p)$ (`2` generic, `1` `j = 0`) at each bit-length $b \in \{28, 32, 36, 40\}$ (`12` curves total), generated deterministically from `SEEDS.json`.
- **Planted Decompositions & $\delta$ Sweep:** For each curve and each $\delta \in \{0.08, 0.10, 0.115, 0.13, 0.145, 0.165, 0.20, 0.25, 0.34, 0.45\}$ (`10` levels spanning the positive-control regime, the exact $t = 2, 3, 4$ phase-transition thresholds `0.1167, 0.1310, 0.1389`, the asymptotic ceiling `0.1667`, the uniqueness ceiling `0.3333`, and the near-existence regime `0.45`):
  - Set $X = \max(5, \lfloor p^\delta \rfloor)$ (requiring distinct affine points $P_1, P_2$ with $x_1, x_2 \in [\max(1, X/2), X]$ so the planted root sits genuinely near the boundary of the box, not trivially at $x = 1, 2$!).
  - Compute $Q = P_1 + P_2$ on $E(\mathbb{F}_p)$ and verify $S_3^{\text{sym}}(e_1, e_2, x_Q) \equiv 0 \pmod{p}$ and $S_3^{\text{raw}}(x_1, x_2, x_Q) \equiv 0 \pmod{p}$.
  - Run `S_3^sym` Coppersmith LLL at $t \in \{2, 3, 4\}$ (`dim = 15, 28, 45`) on `2` planted targets per `(curve, delta)` (`24` targets per $\delta$ level for $t \in \{2, 3\}$, and `1` target per curve = `12` targets per $\delta$ level for $t = 4$ to keep total runtime `< 25 s`), and run `S_3^raw` Coppersmith LLL at $t \in \{1, 2, 3\}$ (`dim = 9, 25, 49`) on matched targets (`12` targets per $\delta$ level for $t \in \{1, 2\}$, `4` targets per $\delta$ level at `32..40b` for $t = 3$).
- **Exact Polynomial-Time Root Extraction (Zero Brute Force):**
  - Reduce the shift basis via exact `BigInt` LLL with scaled `f64` Gram–Schmidt and iterative size-reduction (hard bounded swap cap `MAX_LLL_SWAPS = 200_000`).
  - Extract the shortest reduced integer polynomials $h_0, h_1, h_2, h_3$ and test pairs $(h_a, h_b)$:
    - Record Howgrave–Graham norm ratio $\|h_0(E_1 e_1, E_2 e_2)\|_2 / (p^t / \sqrt{d})$ and count of reduced vectors vanishing identically over $\mathbb{Z}$ at the true root.
    - Compute the univariate resultant $R(u) = \text{Res}_v(h_a, h_b) \bmod q$ ($q = 2^{61} - 1$) via modular evaluation-interpolation, solve $R(u) \equiv 0 \pmod{q}$ via exact Cantor–Zassenhaus root finding, back-substitute to solve $h_a(u, v) \equiv 0 \pmod{q}$ via Cantor–Zassenhaus, filter $(u, v)$ into the box, verify exact zero over $\mathbb{Z}$, and (for `S_3^sym`) solve $T^2 - e_1 T + e_2 = 0$ via exact integer square root to recover $\{x_1, x_2\}$ and verify $P_1 \pm P_2 = \pm Q$ on $E(\mathbb{F}_p)$.

## 3. Panel 2: Higher-Arity $S_{m+1}^{\text{sym}}$ Bounds, Live $S_4^{\text{sym}}$ Audit & End-to-End $14\text{--}20\text{b}$ Solves

### 3.1 Exact Symbolic Newton-Polytope Coppersmith Audit (`m = 2, 3, 4, 5`)
- Compute exact arbitrary-precision rational finite-$t$ bounds $\delta_{\text{HG}}(S_{m+1}^{\text{sym}}, t)$ for $m \in \{2, 3, 4, 5\}$ ($D_m = 2^{m-1} \in \{2, 4, 8, 16\}$) and $t \in \{1, 2, 3, 4, 6, 10, 50\}$, comparing directly against:
  - Asymptotic Coppersmith ceiling $\delta_{\text{HG}}(m) = \frac{2}{m(m+1)2^{m-1}}$,
  - Information-theoretic uniqueness ceiling $\delta_{\text{uniq}}(m) = \frac{2}{m(m+1)}$,
  - Sub-rho threshold $\delta_{\text{subrho}}(m) = \frac{1}{2(m-1)}$,
  - Best Coppersmith-oracle end-to-end exponent $\alpha_{\text{IC}}(m) = 1 - (m-1)\delta_{\text{HG}}(m)$.
- **Live Trivariate $S_4^{\text{sym}}(e_1, e_2, e_3, x_Q)$ Construction & LLL Check:**
  - On `4` prime-order curves (`28, 32, 36, 40b`), construct the exact 35-monomial trivariate degree-4 polynomial $S_4^{\text{sym}}(e_1, e_2, e_3, x_Q) \bmod p$ via exact elimination of $z$ from $S_3(x_1, x_2, z)$ and $S_3(x_3, x_Q, z)$ and linear-system recovery over $\mathbb{F}_p$. Verify `35/35` nonzero monomials, monic leading term $e_3^4$, and exact vanishing on planted $Q = P_1 + P_2 + P_3$.
  - Run live `t = 1` (`dim = 35`) exact `BigInt` LLL on `S_4^sym` across $\delta \in \{0.04, 0.08, 0.15, 0.25\}$ (`16` instances) verifying `0%` recovery (consistent with $\delta_{\text{HG}}(S_4^{\text{sym}}, 1) = 1/210 \approx 0.00476$ and $\delta_{\text{HG}}(S_4^{\text{sym}}, \infty) = 1/24 \approx 0.04167 < 0.250$).

### 3.2 Matched End-to-End Synthetic Solves (`14..20b`)
- **Curves (`28` strictly prime-order curves):** `4` curves (`3` generic, `1` `j = 0`) at each bit-length $b \in \{14, 15, 16, 17, 18, 19, 20\}$, `2` deterministic scalar-blind targets per curve (`56` targets total).
- **Matched Baseline (`W = 16` Cycle-Free Pollard $\rho$):** Teske $W = 16$-adding walk with Brent cycle detection and deterministic restart on degenerate collisions; verify `[x_rec]P == Q` on `56/56` instances, recording group operations, $S_\rho = \text{ops}/\sqrt{N}$, wall time, and OLS $\log_2(\text{ops})$ vs. $b$ exponent.
- **End-to-End $S_3^{\text{sym}}$ Index Calculus (Idealized 1-Op Oracle Lower Bound + Live LLL Pricing):**
  - On the exact same `28` curves (`1` target per curve per $\delta$ level = `28` solves per $\delta$), run genuine end-to-end $m = 2$ factor-base relation collection ($B = \{P : 1 \le x(P) \le \lfloor p^\delta \rfloor, y \le (p-1)/2\}$), collecting $|B| + 3$ independent relations $[a_r]P + [b_r]Q = \pm P_i \pm P_j$, solving the exact modular linear system mod $N$ via Gaussian elimination, and verifying `[x_rec]P == Q` on `100%` of solves!
  - Evaluate $\delta \in \{0.25, 0.30, 0.3333\}$ across all `14..20b` (plus $\delta = 0.20$ at `14..18b`) using a generous **1-op idealized small-root oracle** (lower-bounding ANY possible Coppersmith or algebraic solver at radius $\delta$), AND measure live `S_3^sym` (`t = 2`) LLL cost per call on the same curves to compute both oracle-call OLS exponents ($\approx 1 - \delta$) and live-priced `ops30` / wall projections against Pollard $\rho$.

## 4. Panel 3: Zero-Dependency Lean 4 Formalization

File: `lean/CoppersmithSemaevRoots.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only (`#print axioms` checked `[pcc:unverified]`). Proves `>= 35` theorems establishing the exact $S_3^{\text{sym}} = S_3^{\text{raw}}$ polynomial identity, exact finite-$t$ Howgrave–Graham shift-lattice counts and bounds for $S_3^{\text{sym}}$ and $S_3^{\text{raw}}$, the general-$m$ uniqueness-vs-subrho and Coppersmith-vs-subrho obstructions, unbalanced factor-base bounds, and universal $\alpha_{\text{IC}}(m) \ge 5/6 > 1/2$ impossibility `[pcc:unverified]`.

## 5. Invalidating & Censoring Conditions
- Any failure of the `S_3^sym` positive control at $\delta = 0.08$ (`t = 2, 3, 4`) to recover `100%` of planted $(x_1, x_2)$ via LLL + resultant + Cantor–Zassenhaus invalidates Panel 1.
- Any recovered root that fails exact integer zero verification in $h_a, h_b$ or curve verification $P_1 \pm P_2 = \pm Q$ invalidates Panel 1.
- Any `S_4^sym` interpolation residual $\ne 0 \pmod{p}$ or non-monic $e_3^4$ invalidates Panel 2A.
- Any unverified E2E solve (`[x_rec]P != Q`) in Pollard $\rho$ or $S_3^{\text{sym}}$ index calculus invalidates Panel 2B.
- Any `sorry`, custom axiom, or build failure invalidates Panel 3.
