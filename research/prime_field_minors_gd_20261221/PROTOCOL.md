# Experiment Protocol: `MINORS-GUESS-AND-DETERMINE-20261221`

**Lead under test:** `LEAD-EXO-minors-guess-and-determine` (Mahalanobis-Mallick / Abdullah-Mahalanobis-Mallick Riemann-Roch zero-minor and guess-and-determine ECDLP attack).
**Branch:** `research/prime-minors-guess-determine-20261221`
**Directory:** `research/prime_field_minors_gd_20261221/`
**Status:** Frozen before any Rust or Lean 4 implementation or measurement.

## 1. Scientific Question

Given a prime-order short Weierstrass elliptic curve $E/\mathbb{F}_p: y^2 = x^3 + a x + b$ of prime order $r = \#E(\mathbb{F}_p)$, a generator $G \in E(\mathbb{F}_p)$, and a blind target $Q = [x_{\text{secret}}] G$:

The Riemann-Roch zero-minor reformulation encodes the group relation $\sum_{i=1}^n P_i = O$ (or target relation $\sum_{i=1}^{n-1} P_i + (-Q) = O$) as the vanishing determinant $\det M(P_1, \dots, P_n) = 0$ of the $n \times n$ evaluation matrix over $L(n O)$:
- For $n = 3$: basis $\{1, x, y\}$ (collinearity determinant).
- For $n = 4$: basis $\{1, x, y, x^2\}$ (quartic Riemann-Roch determinant).

Does searching for zero minors via (a) full $n \times n$ cofactor expansion/scan or (b) optimized guess-and-determine incremental $(n-1)$-minor cofactor inner-product updates achieve a sub-$\sqrt{r}$ scaling exponent or beat matched cycle-free distinguished-point Pollard rho in total charged $\mathbb{F}_p$ operations on prime-order $E(\mathbb{F}_p)$?

## 2. Test Grid

- **Primes (4 rungs):** $p \in \{16411, 65537, 262147, 1048583\}$ (14, 16, 18, 20 bits).
- **Curve selection:** For each prime $p$, deterministic scan starting from $(a, b) = (1, 1)$ selects the first smooth short Weierstrass curve $E: y^2 = x^3 + a x + b \pmod p$ with $4 a^3 + 27 b^2 \not\equiv 0 \pmod p$ whose group order $r = \#E(\mathbb{F}_p)$ is prime (computed by exact point counting via Legendre symbols), together with the first affine point $G$ (smallest $x \ge 0$, smallest $y$) of order $r$.
- **Relation arities:** $n \in \{3, 4\}$.
- **Targets:** $20$ blind targets $Q = [x_{\text{secret}}] G$ per prime rung with $x_{\text{secret}} \in [2, r - 2]$ drawn deterministically from `SEEDS.json`. Identical $(E, G, Q)$ instances are fed to all three arms.

## 3. Experimental Arms & Cost Model

All field arithmetic executes through a unified `CostField` instrumentation layer that charges every operation:
- `mul`: $\mathbb{F}_p$ multiplication = $1$ mul-equivalent.
- `sqr`: $\mathbb{F}_p$ squaring = $1$ mul-equivalent.
- `inv`: $\mathbb{F}_p$ inversion = $\lceil 1.5 \cdot \mathrm{bitlen}(p) \rceil$ mul-equivalents (primary total), while also recording raw `muls`, `invs`, `adds`, and sensitivity total (`inv = 1`).
- `add`: $\mathbb{F}_p$ addition/subtraction (logged separately; not added to `mul_eq` primary metric).

### Arm (a): `minors_cofactor_scan`
- Factor base $B$ of distinct-order known-log points $[k_j] G$ with distinct $x$-coordinates (excluding $\pm Q$), sized to target-hit threshold $|B_3| = \lceil \sqrt{2r} \rceil$ for $n=3$ and $|B_4| = \lceil (6r)^{1/3} \rceil$ for $n=4$ (enlarged deterministically in rounds if a target is not hit, charging all rounds).
- For each guessed $(n-1)$-tuple of factor-base points $(P_1, \dots, P_{n-1})$ and target last column $-Q$, forms the full $n \times n$ Riemann-Roch matrix $M$ over $L(n O)$ and computes the full cofactor expansion of $\det M$ through `CostField`.
- Also verifies on every zero-minor hit that $\sum_{i=1}^{n-1} P_i + (-Q) = O$ in $E(\mathbb{F}_p)$ and recovers $x_{\text{secret}} = \sum_{i=1}^{n-1} k_i \pmod r$.
- Also measures and charges a standalone factor-base relation-collection + Gaussian elimination mod $r$ check at $n = 3$ on the smallest rung to verify end-to-end linear-algebra cost charging.

### Arm (b): `minors_guess_determine_direct`
- Uses the identical factor base $B$ and $(n-1)$-tuple guess ordering as Arm (a), but precomputes the $(n-1)$-minor cofactor vector $(c_0, \dots, c_{n-1})$ for the fixed subset of columns once per $(n-2)$-prefix (for $n=3$, once per $P_1$; for $n=4$, once per $(P_1, P_2)$) and evaluates the $O(n)$ inner product $\sum_{j=0}^{n-1} c_j \phi_j(P_{\text{last}})$ against each candidate column.
- Verifies $100\%$ equivalence with direct $E(\mathbb{F}_p)$ group addition $\sum_{i=1}^n P_i = O$ (i.e., $S_n = 0$) and exact recovery of $x_{\text{secret}}$.

### Arm (c): `cyclefree_pollard_rho`
- Matched distinguished-point Pollard rho on the identical $(E, G, Q)$ instances.
- Uses an $r$-adding walk with $M_{\text{step}} = 32$ deterministic precomputed steps $S_i = [a_i] G + [b_i] Q$ and a stateless 1-step doubling escape rule whenever a step lands on a state that would induce a fruitless 2-cycle (verified `0` fruitless 2-cycles).
- Distinguished-point mask chosen per rung as $\lfloor \log_2(\sqrt{r}) / 2 \rfloor$ trailing zero bits of $x$.
- Charges every `CostField` multiplication, squaring, inversion, and addition in the walk and collision recovery.

## 4. Controls

1. **`planted_low_rank_control` (positive control):** On every prime rung and both $n \in \{3, 4\}$, plants $50$ valid zero-sum tuples $\sum_{i=1}^n P_i = O$ with distinct affine $x$-coordinates and confirms the zero-minor detector fires on $100\%$ of planted tuples ($0$ false negatives) and $0\%$ of non-zero-sum random tuples ($0$ false positives).
2. **A/A replicate control:** Re-runs the full $n = 3$ benchmark on the $14$-bit and $16$-bit rungs with a second independent target seed (`aa_seed`) and checks that charged-op geometric means agree within `0.15` in $\log_2$ ratio (scaling slope gap $\le 0.10$).

## 5. Statistics & Pre-Registered Falsifier

- For each arm (and each $n \in \{3, 4\}$ for the minor arms), fit the OLS scaling exponent $\hat{\alpha}$ of $\log_2(\text{median total charged } \mathbb{F}_p \text{ ops})$ against $\log_2(r)$ across the 4 prime rungs, with $95\%$ percentile bootstrap confidence intervals ($B_{\text{boot}} = 2000$ resamples of targets per rung).
- **Falsifier:** Either `minors_cofactor_scan` or `minors_guess_determine_direct` achieves an upper $95\%$ CI bound on its scaling exponent $< 0.50$ OR beats `cyclefree_pollard_rho` in total charged $\mathbb{F}_p$ operations on prime-order $E(\mathbb{F}_p)$ at $\ge 18$ bits.

## 6. Verification & Artifact Rules

- All Rust code lives in `research/prime_field_minors_gd_20261221/native/` (`#![forbid(unsafe_code)]`, zero external dependencies).
- All Lean 4 proofs live in `research/prime_field_minors_gd_20261221/lean/` (`leanprover/lean4:v4.34.1`, zero Mathlib, `0 sorry`, standard axioms only).
- Every empirical number, ratio, slope, count, or finding in `.md` files and PR text carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
