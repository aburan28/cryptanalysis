# PROTOCOL — COPPERSMITH-SEMAEV-AP-20261222

- **ID:** `COPPERSMITH-SEMAEV-AP-20261222`
- **Lead investigated:** `LEAD-ICP-coppersmith-smallroot-semaev`
- **Branch:** `research/prime-coppersmith-semaev-ap-20261222`
- **Status:** Frozen (Commit 1). Do not edit after Commit 1.

## 1. Research Question

Does **Howgrave-Graham / Coppersmith univariate small-root lattice reduction** applied to the third Semaev summation polynomial on a lattice-describable $x$-coordinate arithmetic progression (AP),

$$S_3(x_1, x_2, x_0 + t \cdot d) \equiv 0 \pmod p, \qquad |t| < X = \lfloor p^\beta \rfloor,$$

outperform both direct $S_3$ factor-base lookup (`s3_direct_lookup`) and cycle-free Pollard's rho (`cyclefree_pollard_rho`) on prime-field short Weierstrass curves $E/\mathbb{F}_p$ at $p \in \{16, 18, 20\}$ bits?

## 2. Prior Work Distinction

- Earlier PR `#3247` (`LATTICE-IC-LEMMA-T`) evaluated `newton_shift` and `gauss_lll_sv` without univariate Howgrave-Graham shift-polynomial lattices on $S_3$.
- Earlier PR `#3363` (`fb_scalar_ap`) tested $k$-scalar arithmetic progressions ($P_j = [k_0 + j \cdot d]G$) and documented additive-energy collapse in naive 2-sums.
- Here we test **coordinate** APs ($x_3 = x_0 + t \cdot d \bmod p$, $|t| < X = p^\beta$) paired with exact Howgrave-Graham shift-lattice LLL reduction and exact integer root extraction over $\mathbb{Z}$ for the quadratic ($d_f = 2$) polynomial $f(t) = S_3(x_1, x_2, x_0 + t \cdot d) \bmod p$.

## 3. Theoretical Bound

For a monic polynomial $f_{\mathrm{mon}}(t) \in \mathbb{Z}[t]$ of degree $d_f = 2$ modulo prime $p$, the Howgrave-Graham shift basis with shift order $m \ge 1$ and extra $t$-shifts $t_{\mathrm{shift}} \ge 0$ is:

- $g_{i,j}(t) = p^{m - i} t^j f_{\mathrm{mon}}(t)^i$ for $0 \le i < m$, $0 \le j < d_f$,
- $h_j(t) = t^j f_{\mathrm{mon}}(t)^m$ for $0 \le j < t_{\mathrm{shift}}$,

giving lattice dimension $n = d_f m + t_{\mathrm{shift}} = 2m + t_{\mathrm{shift}}$ and determinant $\det L = p^{d_f m(m+1)/2} X^{n(n-1)/2}$.

The asymptotic Coppersmith bound is:

$$\beta < \frac{1}{d_f} = \frac{1}{2}.$$

At finite $(m, t_{\mathrm{shift}})$, the determinant threshold is strictly below $1/2$:
- $(m=1, t_{\mathrm{shift}}=1, n=3)$: $\beta_{\max} = 1/3 \approx 0.3333$.
- $(m=2, t_{\mathrm{shift}}=1, n=5)$: $\beta_{\max} = 2/5 = 0.4000$.
- $(m=3, t_{\mathrm{shift}}=2, n=8)$: $\beta_{\max} = 3/7 \approx 0.4286$.

## 4. Experimental Design

### 4.1 Curves and Instances
Prime-field short Weierstrass curves $E: y^2 = x^3 + ax + b \pmod p$ of prime order $r$ (with $p$ at 16, 18, and 20 bits), generated deterministically from `SEEDS.json`:
- **Stream A** (primary blind stream) and **Stream A'** (independent replication stream with disjoint seed).
- Every solved discrete log $x$ MUST satisfy $[x]G = Q$ exactly (`100%` pass rate required).

### 4.2 Part I — Planted Small-Root Control & $\beta$-Sweep
On random valid $S_3(x_1, x_2, x_0 + t_0 d) \equiv 0 \pmod p$ instances with planted $|t_0| < X = \lfloor p^\beta \rfloor$:
- **Planted control:** $\beta = 0.25$ at $p \in \{16, 18, 20\}$ bits. Verify Howgrave-Graham LLL recovers the exact planted root $t_0$.
- **Exponent sweep:** $\beta \in \{0.25, 0.35, 0.40, 0.45, 0.50\}$ across lattice configurations $(m, t_{\mathrm{shift}}) \in \{(1, 1), (2, 1)\}$ (and $(3, 2)$ where budget permits).
- Measure: exact root recovery rate, Howgrave-Graham norm-condition pass rate ($\|h(t X)\|_2 < p^m / \sqrt{n}$), average LLL wall time (`ns/call`), and average `ops30` cost per call.

### 4.3 Part II — End-to-End Blind ECDLP Solve Benchmark
On identical blind instances `(E, G, Q)` in Stream A and Stream A' at $p \in \{16, 18, 20\}$ bits, compare three arms:
1. **`coppersmith_hg_s3`:** Construct an AP factor base $\mathcal{B} = \{P \in E(\mathbb{F}_p) : x(P) = x_0 + t \cdot d,\; |t| < X\}$ with known discrete logs (or planted target-neighborhood search with blind $Q$ randomized by $R = Q + [a]G$). For each randomized trial $(a, P_1)$, solve $S_3(x(P_1), x(R), x_0 + t d) \equiv 0 \pmod p$ via Howgrave-Graham LLL (`m=2, t_shift=1` at $\beta = 0.35$) and exact integer root extraction; verify $x_3 \in \mathcal{B}$ and recover $[k]G = Q$.
2. **`s3_direct_lookup`:** Identical randomized outer loop $(a, P_1)$ and identical AP factor base $\mathcal{B}$, using direct point subtraction $P_3 = R - P_1$ (equivalent to solving $S_3 = 0$ via direct EC group law / Tonelli-Shanks) and hash-table lookup on $x(P_3)$.
3. **`cyclefree_pollard_rho`:** Brent cycle-free Pollard's rho walk on `(E, G, Q)` with exact discrete-log verification.

Measure **cold `ops30`** (total counted field ops including setup + solve) and **wall-clock `ns/solve`** per solve across both streams.

## 5. Frozen Falsifier

> **`coppersmith_hg_s3` beats both `s3_direct_lookup` and `cyclefree_pollard_rho` in cold `ops30` AND wall-clock `ns/solve` at `p = 20` bits with `100%` `[x]G == Q`.**

If `coppersmith_hg_s3` fails to beat *either* baseline on *either* metric at $p = 20$ bits (or fails `100%` `[x]G == Q` verification), the falsifier verdict is **REFUTED (falsified)** for this protocol.

## 6. Formal Proof Requirement

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) proving Howgrave-Graham's norm lemma over $\mathbb{Z}$:
- If $h(t_0) \equiv 0 \pmod{p^m}$ and $|h(t_0)| < p^m$, then $h(t_0) = 0$ over $\mathbb{Z}$.
- Plus the univariate coefficient-bound corollary showing that $\sum_{k=0}^{d} |c_k| X^k < p^m$ and $|t_0| \le X$ imply $|h(t_0)| < p^m$, and hence $h(t_0) = 0$.
- `0 sorry`, standard Lean axioms only (`propext`, `Classical.choice`, `Quot.sound`).

## 7. Verification & Hygiene

- Zero-dependency Rust (`#![forbid(unsafe_code)]`), `cargo test --release`, `cargo clippy --all-targets -- -D warnings`.
- Closed `tools/benchrec.py` record under `benchmarks/records/`.
- Otto audit (`/home/adamburan/work/otto/bin/otto audit --reverify`, exit 0, `accept`) and `lint-prose`.
- `tools/prepush_research_gate.py` (`STATUS: OK`).
- Tag all empirical counts, ratios, exponents, and findings with `[pcc:unverified]`. Mint zero `PCC-*` IDs.
- Render `REPORT.{md,svg,pdf}` with SVG and PDF `< 64 KiB`.
- Remove `native/target/` and `lean/.lake/` after all checks pass.
