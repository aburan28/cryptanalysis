# Preregistered Protocol: Diophantine Approximation, Wiener Continued Fractions, and Rational-Scalar ECDLP on Prime-Order `E(F_p)`

**Study ID:** `PRIME-DIOPHANTINE-WIENER-RATIONAL-SCALAR-20261225` (Wave 70D)  
**Spec ID:** `EXP-PDWR-001`  
**Status:** Preregistered (Commit 1, frozen before implementation)  
**Tags:** `prime-field-ecdlp`, `diophantine-approximation`, `wiener-attack`, `continued-fractions`, `rational-scalar`, `dirichlet-pigeonhole`, `lean4`

---

## 1. Scientific Question

By **Dirichlet's Modular Approximation Theorem**, every secret scalar $k \in \{1, \dots, N - 1\}$ on a prime-order elliptic curve $E(\mathbb{F}_p)$ of order $N = \#E(\mathbb{F}_p)$ admits an exact modular rational representation
$$k \equiv a \cdot b^{-1} \pmod{N}, \qquad 1 \le b \le \lfloor\sqrt{N}\rfloor, \quad |a| \le \lfloor\sqrt{N}\rfloor, \quad \gcd(|a|, b) = 1.$$
Whenever a secret scalar happens to satisfy a **small-ratio** bound $|a|, b \le B \ll \sqrt{N}$ — in particular the Wiener-scale regime $B = \lfloor N^{1/4} \rfloor$ analogous to Wiener's small-$d$ RSA regime — the elliptic curve rational-scalar equation
$$[b]Q = [a]G \quad (\text{checked in } x\text{-coordinates as } x([b]Q) = x([a]G) \text{ covering } \pm a)$$
recovers $k$ in **$O(B) = O(N^{1/4})$** group operations and $O(N^{1/4})$ memory (strictly sub-rho!) via meet-in-the-middle search over $a, b \in [1, B]$.

This study tests whether continued-fraction / Diophantine approximation of observable elliptic-curve ratios ($x(Q)/p$, $y(Q)/p$, $(y(Q) \cdot x(Q)^{-1} \bmod p)/p$) or lattice-reduced rational-scalar search $[b]Q = [a]G$ can break the $\Omega(\sqrt{N})$ barrier on **cold** (uniformly random) prime-order $E(\mathbb{F}_p)$ instances, or whether:
1. The exact pigeonhole counting ceiling $|\{a b^{-1} \bmod N : 1 \le |a|, b \le B\}| \le 2 B^2 < (2 B + 1)^2$ locks cold rational-scalar search at $B = \Omega(\sqrt{N})$ (with cold Wiener-zone density $O(N^{-1/2})$), and
2. Continued-fraction convergents of observable affine ratios of $Q = [k]G$ have zero statistical correlation with $k/N$ beyond the uniform random-guess baseline $O(\log p / N)$.

---

## 2. Frozen Corpus, Seed Discipline, and Curve Hygiene

All PRNG streams are derived deterministically from immutable `SEEDS.json` (`splitmix64-v1`, master seed `202612257004`). Every prime-order curve $E: y^2 = x^3 + A x + B \pmod p$ generated in Panels 1B, 2, and 3 MUST satisfy:
- $p$ prime (verified via 12-base deterministic Miller–Rabin, exact for all $n < 2^{64}$),
- Smoothness / non-singularity: $\Delta = -16(4 A^3 + 27 B^2) \not\equiv 0 \pmod p$,
- Non-special $j$-invariant: $A \not\equiv 0 \pmod p$ and $B \not\equiv 0 \pmod p$ ($j(E) \notin \{0, 1728\}$),
- Prime group order $N = \#E(\mathbb{F}_p)$ verified constructively via Hasse-interval BSGS and Mestre's prime-order criterion ($P \neq \mathcal{O}$, $[N]P = \mathcal{O}$, $N$ prime, $|N - (p + 1)| \le 2\sqrt{p}$, $p > 37$),
- Non-anomalous: $N \neq p$.

Every ECDLP recovery across all panels MUST pass an independent algebraic verification check $[k_{\text{rec}}]G = Q$ (with $1 \le k_{\text{rec}} < N$) before being counted as solved.

---

## 3. Experimental Design (3 Panels)

### Panel 1 — Positive Controls: Live Wiener/Legendre CF Recovery & Live $O(N^{1/4})$ Small-Ratio Rational-Scalar $E(\mathbb{F}_p)$ ECDLP (`16..48b`)

- **Control 1A (Exact Wiener / Legendre Continued-Fraction Recovery, `20..48b`, `120` instances):**
  - Schedule: $b \in \{20, 24, 28, 32, 40, 48\}$ bits, `20` instances per bit-length (`120` total):
    - `60` **Legendre rational-approximation instances** (`10` per bit-length): prime $N$ of $b$ bits, coprime $(a, b_{\text{den}})$ with $1 \le b_{\text{den}} \le \lfloor N^{1/4}/2 \rfloor$, $1 \le a < b_{\text{den}}$, observable ratio $u / N$ with $u = \mathrm{round}(a N / b_{\text{den}})$ satisfying $|u/N - a/b_{\text{den}}| < 1 / (2 b_{\text{den}}^2)$. Expand exact Euclidean continued fraction of $u / N$ and verify exact convergent recovery $(p_j, q_j) = (a, b_{\text{den}})$.
    - `60` **Live small-$d$ RSA Wiener attack instances** (`10` per bit-length): balanced $b/2$-bit primes $p_{\text{rsa}} < q_{\text{rsa}} < 2 p_{\text{rsa}}$, $N_{\text{rsa}} = p_{\text{rsa}} q_{\text{rsa}}$, $\varphi = (p_{\text{rsa}}-1)(q_{\text{rsa}}-1)$, secret $d$ coprime to $\varphi$ with $3 \le d < \lfloor N_{\text{rsa}}^{1/4}/3 \rfloor$, public $e = d^{-1} \bmod \varphi$. Expand exact CF of $e / N_{\text{rsa}}$, test every convergent $(k_j, d_j)$ via exact quadratic root recovery of $(p_{\text{rsa}}, q_{\text{rsa}})$, and verify $p_{\text{rsa}} q_{\text{rsa}} = N_{\text{rsa}}$ and $e d_j \equiv 1 \pmod{\varphi}$.
  - Metrics: exact recovery rate (`120/120`), hitting convergent step index $j^*$, max step count to hit (`< 40` even at `48b`), wall time.

- **Control 1B (Live $O(N^{1/4})$ Rational-Scalar $E(\mathbb{F}_p)$ ECDLP on Planted $|a|, b \le N^{1/4}$ Targets, `16..32b`, `72` targets):**
  - Schedule: `18` prime-order curves (`2` per bit-length across `{16, 18, 20, 22, 24, 26, 28, 30, 32}`), `4` planted small-ratio targets per curve = `72` targets.
  - Planting: $B_{\text{plant}} = \lfloor N^{1/4} \rfloor$, sample coprime $a \in [-B_{\text{plant}}, B_{\text{plant}}] \setminus \{0\}$ and $b \in [1, B_{\text{plant}}]$, set $k = a b^{-1} \bmod N$ and $Q = [k]G$.
  - Solvers:
    1. `rational_mitm_small`: baby table `x([a]G) -> a` for $1 \le a \le B_{\text{plant}}$, scan `[b]Q` for $1 \le b \le B_{\text{plant}}$, check $\pm a b^{-1} \bmod N$, verify $[k_{\text{rec}}]G = Q$.
    2. `pollard_rho_w16_neg`: matched $O(1)$-RAM $W = 16$ $\langle -1 \rangle$-quotient Brent Pollard rho on the exact same `72` targets, verified $[k_{\text{rec}}]G = Q$.
  - Metrics: `100.0%` (`72/72`) verification for both solvers, OLS log-log `gops` slope vs $N$ (with 95% CI), per-bit-length speedup ratio `rho_gops / rational_mitm_gops` (specifically at `28..32b`).

### Panel 2 — Exact Dirichlet Minimal-Box Census $M(k)$ & Observable Continued-Fraction Zero-Correlation Audit (`16..28b`)

- **Corpus:** `24` prime-order curves across `{16, 18, 20, 22, 24, 26, 28}` bits (`[3, 3, 4, 4, 4, 3, 3]`, including `10` curves at `24..28b`).
- **Panel 2A (Exact Dirichlet Minimal-Box Distribution, `24,000` cold scalars, `1,000` per curve):**
  - For each uniformly sampled cold scalar $k \in \{1, \dots, N-1\}$, compute the **EXACT** minimum infinity-norm box radius
    $$M(k) = \min_{\substack{(a, b) \in \mathbb{Z}^2 \setminus \{(0,0)\} \\ k b \equiv a \pmod{N}}} \max(|a|, |b|)$$
    via 2D Gauss–Lagrange $L_2$ basis reduction on $L(N, k) = \langle (N, 0), (k, 1) \rangle$ followed by exact exhaustive $L_\infty$ minimization over $\{ \alpha u + \beta v : \alpha, \beta \in \{-2, -1, 0, 1, 2\} \setminus \{(0,0)\} \}$ (which is provably exact for every Gauss-reduced 2D basis and cross-checked against brute force in unit tests).
  - Verify `100.0%` (`24,000/24,000`) satisfy Dirichlet's bound $M(k) \le \lfloor \sqrt{N} \rfloor$.
  - Measure exact empirical CDF $\Pr[M(k) \le c \sqrt{N}]$ at $c \in \{0.05, 0.10, 0.25, 0.50, 0.75, 1.00\}$ and verify against both the exact counting ceiling $(2 \lfloor c\sqrt{N} \rfloor + 1)^2 / N$ and the sharp coprime injective law $\frac{12}{\pi^2} c^2$ (exact for $c < 1/\sqrt{2}$).
  - Measure empirical median $M(k) / \sqrt{N}$ and exact cold hit count in both the strict Wiener zone $M(k) \le \lfloor N^{1/4}/3 \rfloor$ and the loose $N^{1/4}$ box $M(k) \le \lfloor N^{1/4} \rfloor$ across `24..28b` (`10,000` scalars) and across all `24,000` scalars.

- **Panel 2B (Observable Continued-Fraction Audit, `12,000` cold targets $Q = [k]G$, `500` per curve):**
  - For each cold target $Q = [k]G$, expand exact Euclidean continued fractions for three observable affine ratios:
    1. `x_over_p`: $x(Q) / p$
    2. `y_over_p`: $y(Q) / p$
    3. `y_div_x_over_p`: $(y(Q) \cdot x(Q)^{-1} \bmod p) / p$ (when $x(Q) \neq 0$)
  - Evaluate EVERY convergent $(p_j, q_j)$ directly in the curve group via the continued-fraction point recurrence $U_j = [a_j] U_{j-1} + U_{j-2}$, testing $[q_j]Q = \pm [p_j]G$.
  - Compare observed hits $H$ against the exact unique-candidate null expectation $E = \sum_i C_{\text{unique}, i} / (N_i - 1)$ and exact Bernoulli-sum variance $V = \sum_i p_i(1 - p_i)$ via $Z = (H - E) / \sqrt{V}$ per observable channel and pooled.

### Panel 3 — Live Rational-Scalar `[b]Q = [a]G` Solver vs Classic BSGS & `O(1)`-RAM `W = 16` Pollard Rho on Cold Prime-Order `E(F_p)` (`14..22b`, `72` cold targets)

- **Corpus:** `18` prime-order curves (`2` per bit-length across `{14, 15, 16, 17, 18, 19, 20, 21, 22}`), `4` uniformly sampled cold targets per curve = `72` cold targets.
- **Solvers (all run on the exact same `72` cold targets, `216` total verified solves + `72` Wiener-box ablation probes):**
  1. `rational_bsgs_cold`: $B = \lceil \sqrt{N} \rceil$ (Dirichlet full-coverage box), open-addressed hash table `x([a]G) -> a` (`1 <= a <= B`), scan `[b]Q` (`1 <= b <= B`). Records exact `gops`, `table_entries`, `state_bytes`, wall time, and $[k_{\text{rec}}]G = Q$ verification.
  2. `classic_bsgs_neg`: negation-accelerated BSGS with $m = \lceil \sqrt{N/2} \rceil$, baby table `x([j]G) -> j` (`0 <= j <= m`), giant step $[2 m]G$, scan $Q - i [2m]G$. Records exact `gops`, `table_entries`, `state_bytes`, wall time, and verification.
  3. `pollard_rho_w16_neg`: $O(1)$-RAM $W = 16$ $\langle -1 \rangle$-quotient Brent Pollard rho (16 walk steps, strictly constant `state_bytes`, zero growing tables). Records exact `gops`, `table_entries` (`16`), `state_bytes`, wall time, restarts, and verification.
  4. `rational_mitm_wiener_ablation`: runs `rational_mitm` at Wiener box radius $B = \lfloor N^{1/4} \rfloor$ on the same `72` cold targets to measure cold failure rate when $B = O(N^{1/4})$.

---

## 4. Formal Verification (Core Lean 4 `v4.34.1`)

File: `lean/DiophantineWienerRationalScalar.lean` (zero external dependencies, `>= 65` constructive proved theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, `lake build < 15 s`), formalizing:
1. Euclidean continued-fraction recurrence & determinant invariant $p_n q_{n-1} - p_{n-1} q_n = (-1)^n$, coprimality, and exponential denominator growth;
2. Legendre's rational-approximation separation $|a/b - c/d| \ge 1/(bd)$, uniqueness under $|u/N - a/b| < 1/(2b^2)$, and Wiener's RSA algebraic identity;
3. Constructive finite Pigeonhole Principle and **Dirichlet's Modular Approximation Theorem** ($\exists 1 \le b \le \lfloor\sqrt{N}\rfloor, |a| \le \lfloor\sqrt{N}\rfloor$ with $k b \equiv a \pmod N$);
4. Exact rational-scalar MITM soundness ($[b]Q = \pm [a]G \wedge \gcd(b, N) = 1 \implies k \equiv \pm a b^{-1} \pmod N$) and full-coverage completeness at $B = \lfloor\sqrt{N}\rfloor$;
5. **Small-Box Counting Lower Bound**: at most $2 B^2$ distinct nonzero residues $a b^{-1} \bmod N$ have $1 \le |a|, b \le B$, so covering $\ge N/2$ cold scalars forces $4 B^2 \ge N \implies B \ge \sqrt{N}/2 = \Omega(\sqrt{N})$, while Wiener-scale boxes $B \le N^{1/4}$ cover $\le 2 / \sqrt{N} = O(N^{-1/2})$.

---

## 5. Quality Gates & Invalidating Conditions

- Clean-tree `benchrec` run (`commit_dirty: false`, `wall_s < 20 s`).
- Zero-dep Rust crate with `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` (0 warnings), `cargo test --release` (`< 2 s`).
- Otto certificate audit `/home/adamburan/work/otto/bin/otto audit --reverify` exits `0` with `status: accept`, and `otto lint-prose REPORT.md` exits `0`.
- `REPORT.svg` and `REPORT.pdf` vector visuals both `< 64 KiB`.
- `python3 tools/prepush_research_gate.py --base origin/main` returns `STATUS: OK`.
- Any unverified ECDLP solve (`[k_rec]G != Q`), any Dirichlet bound violation ($M(k) > \lfloor\sqrt{N}\rfloor$), or any Panel 1 positive-control failure invalidates the run.
