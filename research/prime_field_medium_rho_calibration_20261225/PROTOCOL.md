# Protocol: Prime-Field Toy-to-Medium-Tier Matched Rho Calibration (`PRIME-MEDIUM-RHO-CALIBRATION-20261225`)

- **Lead / Program Refs:** `LEAD-RHO-matched-rho-calibration`, `H-ECDLP-ff38dc`, `KR-RHO-cd0049`
- **Wave:** Antigravity Wave 55C (2026-12-25)
- **Frozen Seed Manifest:** `SEEDS.json` (immutable after Commit 1)
- **Scope:** Public synthetic ordinary prime-order elliptic curves $E(\mathbb{F}_p)$ ($h = 1$, $p \ne N$, $j \notin \{0, 1728\}$, $\operatorname{Aut}(E) = \{\pm 1\}$) at $12, 14, 20, 24, 28, 32, 36, 40, 44$ bits. No external or challenge curves are used.

## 1. Research Questions

1. **Q1 (Medium-Tier Calibration & `1.10x` Discriminator):** When `rho.plain`, `rho.negation` (with lookahead + deterministic `escape_full` fruitless-cycle handling), and `bsgs.negation` are measured with full operation accounting and replay certificates across the toy (`20, 24, 28b`) and medium (`32, 36, 40, 44b`) prime-order ladders, does medium-tier `rho.negation` converge within $\le 1.10\times$ of its theoretical floor $\sqrt{\pi N / 4}$ (`0.886227 * sqrt(N)`), or persist at $1.3\text{--}1.5\times$? `[pcc:unverified]`
2. **Q2 (Finite-Size Bias Law `H-ECDLP-ff38dc`):** Does the empirical toy-to-medium excess ratio $R(N) = \mathbb{E}[\text{ops}] / \text{floor}(N)$ follow the finite-size bias law $R(N) = 1 + c / N^{\beta}$ with $\beta \approx 0.4\text{--}0.5$ and recover the theoretical scaling slope $\alpha \approx 0.50$ and Rayleigh coefficient of variation $\mathrm{CV} = \sqrt{(4-\pi)/\pi} \approx 0.5227$ on the medium tier (`32..44b`), while reproducing toy-tier $\alpha < 0.45$? `[pcc:unverified]`
3. **Q3 (Spectral Gap & Teske `r`-Adding Constant):** On `12..14b` prime-order curves across $r \in \{4, 8, 16, 20, 32, 64\}$, how do the exact Cayley transition-matrix spectral gap $1 - |\lambda_2|$ and $L^1$ mixing time $t_{\mathrm{mix}}(1/4)$ determine the empirical Teske collision constant $c(r) = \mathbb{E}[\text{steps}] / \sqrt{\pi N / 2}$ and quantify the residual $r = 32$ walk overhead? `[pcc:unverified]`
4. **Q4 (Formal Certification):** Can the finite-size bias decomposition, local log-log slope depression ($\alpha_{\mathrm{local}} < 1/2$), negation-quotient floor ratio $\sqrt{2}$, Cayley walk doubly-stochastic uniform stationarity, and `bsgs.negation` exact coverage/step bounds be formally proved in zero-dependency core Lean 4 (`v4.34.1`) with $\ge 35$ theorems and `0 sorry`? `[pcc:unverified]`

## 2. Experimental Design

### Panel 1: Toy-to-Medium-Tier Prime-Order Ladder (`20..44b`)
- **Curves:** 28 verified ordinary prime-order $E(\mathbb{F}_p)$ curves (4 distinct curves per rung for $b \in \{20, 24, 28, 32, 36, 40, 44\}$), verified on startup via deterministic `u64` Miller-Rabin primality of $p$ and $N$, Hasse bound $|p + 1 - N| \le 2\sqrt{p}$, non-singularity, $j \notin \{0, 1728\}$, $p \ne N$, and $[N]G = \mathcal{O}$ with $G \ne \mathcal{O}$.
- **Run counts:** 48 runs/rung (4 curves $\times$ 12 targets) on `20, 24, 28, 32, 36b`; 32 runs (4 $\times$ 8) on `40b`; 24 runs (4 $\times$ 6) on `44b`. Total = 296 solves per method $\times$ 3 methods = **888 live verified ECDLP solves** (plus 48 A/A replay runs on `rho.negation` at `32b` and `36b`).
- **Methods & Exact Cost Accounting:**
  - **`rho.plain`:** $W = 64$ simultaneous batched-inversion walks (`u64` Montgomery arithmetic), $r = 32$-adding walk table $M_j = [u_j]G + [v_j]Q$, adaptive DP mask $d = \max(0, \lfloor b/2 \rfloor - 13)$ targeting $\sim 10^4$ DP entries and $< 0.9\%$ DP tail at medium sizes.
    - `setup_ops`: exact counted group ops to construct power tables $[2^k]G, [2^k]Q$, all $r = 32$ step points $M_j$, initial point $X_0$, stride $D$, and $W - 1 = 63$ lane starts $X_w = X_{w-1} + D$.
    - `walk_ops`: exact counted batched affine walk additions until a solvable DP collision occurs (plus any restart ops).
    - `total_ops = setup_ops + walk_ops`.
    - `aux_ops`: DP table hash insertions/lookups.
    - Floor: $\text{floor}_{\text{plain}}(N) = \sqrt{\pi N / 2}$.
  - **`rho.negation`:** Same $W = 64$, $r = 32$, $d = \max(0, \lfloor b/2 \rfloor - 13)$, operating on the negation quotient $E(\mathbb{F}_p)/\{\pm 1\}$ via unique canonical representative $y \le (p-1)/2$.
    - Deterministic lookahead 2-cycle avoidance (`idx(next) == idx` retries `(idx + 1) mod r` up to $r - 1$ times, bounded and state-deterministic).
    - Deterministic `escape_full`: 2-cycle/4-cycle ring buffer (`hist[4]`) + periodic Brent window (`RHO_WINDOW = 32`); on cycle detection, traverses up to $4 \cdot 32 = 128$ steps to locate the canonical hash-minimal cycle point $P_{\min}$ and jumps to canonicalized $[2]P_{\min}$. All escape ops are counted in `escape_ops` and included in `walk_ops` and `total_ops`.
    - `aux_ops`: DP table lookups/insertions + canonicalization & cycle-history checks (priced per Section 5a).
    - Floor: $\text{floor}_{\text{neg}}(N) = \sqrt{\pi N / 4}$.
  - **`bsgs.negation`:** Minimax negation-quotient baby-step giant-step with $M = \lceil \sqrt{N/2} \rceil$.
    - Baby phase: computes $j G$ for $j = 0, \dots, M$ ($M$ batched group additions), storing $(x(jG), j)$ in a flat open-addressed hash table so $\pm j G$ share one entry.
    - Giant phase: computes stride $S_g = (2M + 1) G$ and walks $Q - i S_g$ for $i = 0, 1, \dots, \lceil N / (2M + 1) \rceil$ in $W = 64$ batches until an $x$-match occurs, testing both $k = i(2M+1) \pm j \pmod N$.
    - `total_ops`: exact baby additions + stride construction + giant additions.
    - `aux_ops`: hash table inserts + probes ($1$ per baby/giant step).
    - Theoretical expected group ops: $\frac{3}{2}\sqrt{N/2} = 1.060660\,\sqrt{N}$; worst-case: $2\sqrt{N/2} = 1.414214\,\sqrt{N}$.
- **Section 5a GAE Band:** For every method and rung, report $\mathrm{GAE}(w) = \text{total\_ops} + w \cdot \text{aux\_ops}$ and $S(w) = \mathrm{GAE}(w) / \sqrt{N}$ across $w \in \{0, 0.1, 1\}$.
- **Verification & Replay Certificates:**
  1. Every single solve (`888/888`) is independently verified by `[k_rec]G == Q` (exact scalar multiplication).
  2. Every single `rho.plain` and `rho.negation` solve (`592/592`) emits an **independent DP-trail replay certificate**: starting from both colliding trails' recorded `trail_origin` points (verified as $[a_0]G + [b_0]Q$), an independent unbatched single-walk replayer replays $L_1$ and $L_2$ steps, confirming identical canonical DP landing, exact $(a, b)$ recovery, and identical discrete log $k_{\text{rec}}$.
  3. **A/A Control:** 48 `rho.negation` runs (`32b` and `36b`) are re-executed from scratch with identical seeds, requiring bit-exact parity (`ratio = 1.000000`, `0` step diffs).
- **Statistical Analysis:**
  - Per-rung and pooled toy (`20..28b`) vs medium (`32..44b`) mean, median, std, CV (`std / mean`, compared to Rayleigh `0.522723`), and 95% percentile bootstrap CIs (`2000` deterministic resamples).
  - OLS log-log scaling slopes $\alpha$ on toy (`20..28b`), medium (`32..44b`), and full (`20..44b`) ladders.
  - Nonlinear least-squares fit of $R(N) = 1 + c / N^{\beta}$ (`H-ECDLP-ff38dc`) on both `total_ops / floor(N)` and `walk_ops / floor(N)` (plus a 2-parameter offset check $R(N) = R_\infty + c / N^{\beta}$ to verify whether $R_\infty \le 1.10$).

### Panel 2: Exact `r`-Adding Walk Spectral Gap & Teske Constant (`12..14b`)
- **Curves:** 5 verified ordinary prime-order curves (`3` at `12b`, `2` at `14b`).
- **Parameters:** $r \in \{4, 8, 16, 20, 32, 64\}$ (30 `(curve, r)` cells) plus a degraded consecutive-step positive/negative control $S_{\text{bad}} = \{1, 2, 3, 4\} \cdot G$ ($r = 4$) on each curve.
- **Measurements per cell:**
  1. Exact sparse $N \times N$ Cayley transition matrix $P_r$ constructed directly on the curve points $E(\mathbb{F}_p)$; verify doubly-stochastic row & column sums $= 1$ to $< 10^{-14}$.
  2. Exact $|\lambda_2(P_r)|$ via BOTH (a) exact Fourier character spectrum $\max_{1 \le k < N} \left|\frac{1}{r}\sum_{j=0}^{r-1} e^{2\pi i k s_j / N}\right|$ AND (b) deflated sparse power iteration on the normal symmetric operator $P_r^T P_r$ (orthogonalized against the uniform stationary vector $u = \mathbf{1}/N$), cross-checked to $< 10^{-8}$.
  3. Exact $L^1$ total-variation mixing time $t_{\mathrm{mix}}(1/4) = \min\{t : \frac{1}{2}\|P_r^t \delta_0 - u\|_1 \le 1/4\}$ via sparse matrix-vector propagation.
  4. Empirical Teske collision factor $c(r) = \mathbb{E}[\text{steps}] / \sqrt{\pi N / 2}$ over `256` independent deterministic $r$-adding Pollard rho walks per cell (all `100%` verified `[k_rec]G == Q`).

### Panel 3: Zero-Dependency Core Lean 4 Formalization (`lean/PrimeMediumRhoCalibration.lean`)
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only, `lake build` $< 5\text{ s}$.
- $\ge 35$ machine-checked theorems covering finite-size bias decay, local slope depression $\alpha_{\mathrm{local}} < 1/2$, multiplicative-shortfall separation, negation-quotient involution & floor ratio $\sqrt{2}$, doubly-stochastic Cayley walk stationarity & normality, `bsgs.negation` coverage & exact $(3/2)\sqrt{N/2}$ expected bound, and Section 5a GAE monotonicity.

## 3. Invalidation & Censoring Rules
- Any curve failing startup primality, Hasse, non-singularity, ordinary $j \notin \{0, 1728\}$, or $[N]G = \mathcal{O}$ checks invalidates the run.
- Any single solve failing `[k_rec]G == Q` or any rho solve failing its independent DP-trail replay certificate invalidates the run.
- Any A/A control discrepancy (`ratio != 1.0` or nonzero step diff) invalidates the run.
- Any Panel 2 Fourier vs sparse power-iteration $|\lambda_2|$ discrepancy $> 10^{-7}$ or doubly-stochastic error $> 10^{-12}$ invalidates Panel 2.
- Bounded loop caps enforce termination; any censored run is recorded explicitly and never silently dropped.
