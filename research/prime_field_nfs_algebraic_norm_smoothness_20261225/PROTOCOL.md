# Wave 92D Protocol: Prime-Field Number Field Sieve (`NFS`) Algebraic Norm Smoothness & Schirokauer Obstruction vs Prime-Order `E(F_p)` (`PRIME-NUMBER-FIELD-SIEVE-ALGEBRAIC-NORM-SMOOTHNESS-VS-EC-20261225`)

- **Study ID:** `PRIME-NUMBER-FIELD-SIEVE-ALGEBRAIC-NORM-SMOOTHNESS-VS-EC-20261225`
- **Spec ID:** `EXP-PNFS-001`
- **Wave:** `92D`
- **Branch:** `research/prime-nfs-algebraic-norm-smoothness-20261225`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, Z-score, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Question

The Number Field Sieve (`NFS`) achieves subexponential $L_p[1/3]$ complexity on $\mathbb{F}_p^*$ via four interlocking algebraic engines:
1. Base-$m$ polynomial selection $f(x) = \sum_{i=0}^d c_i x^i \in \mathbb{Z}[x]$ with $f(m) \equiv 0 \pmod p$ and $|c_i| \le m \approx p^{1/d}$, inducing a genuine ring homomorphism $\phi: \mathbb{Z}[\alpha] \to \mathbb{F}_p$ ($\alpha \mapsto m$);
2. Simultaneous two-sided smoothness of the rational side $a - b m$ and the compressed algebraic norm $F(a, b) = b^d f(a/b) = N_{K/\mathbb{Q}}(a - b \alpha)$ (whose bit-length drops strictly below $\log_2 p$);
3. Exact $q$-stride ideal periodicity $F(a + k q, b) \equiv F(a, b) \pmod q$ enabling $O(1)$-amortized prime-ideal line sieving;
4. Additive Schirokauer obstruction maps $\lambda_\ell(u) = (u^\varepsilon - 1)/\ell \bmod \ell$ linearizing $\mathcal{O}_K^*$ units modulo the subgroup order $\ell = q$.

Why does this $L_p[1/3]$ algebraic-number-field engine fail completely on prime-field elliptic curves $E(\mathbb{F}_p)$ — even though $\operatorname{End}(E) \supseteq \mathbb{Z}[\pi]$ is an authentic quadratic number ring?

## 2. Five-Panel Experimental Design

All deterministic seeds, prime bit-lengths, curve parameters, and sample counts are frozen in `SEEDS.json` prior to implementation.

### Panel 1 — Live Two-Sided `NFS` & Schirokauer-Map `F_p^*` DLP Positive Control A (`18` Primes `14b..26b`)
- **Instances:** `18` deterministic primes spanning `14..26` bits (`[14, 14, 15, 16, 16, 17, 18, 18, 19, 20, 20, 21, 22, 22, 23, 24, 25, 26]`), each with a large prime subgroup order $q \mid (p - 1)$ ($p = 2 c q + 1$, small cofactor $c \le 12$) and generator $g \in \mathbb{F}_p^*$ of exact prime order $q$.
- **Polynomial Selection:** Monic base-$m$ quadratic $f(x) = x^2 + c_1 x + c_0 \in \mathbb{Z}[x]$ with $m \approx \lceil \sqrt{p} \rceil$, $f(m) = p \equiv 0 \pmod p$, $|c_i| \le m$, and squarefree fundamental real discriminant $\Delta = c_1^2 - 4 c_0 > 0$ ($\mathbb{Z}[\alpha] = \mathcal{O}_K$, maximal order, $q \nmid \Delta$).
- **Two-Sided Line Sieve:** For coprime $(a, b)$ ($\gcd(a, b) = 1$, $b \ge 1$), run an authentic two-sided $q$-stride line sieve harvesting simultaneous $B$-smooth rational sides $a - b m$ and $B$-smooth algebraic norms $F(a, b) = a^2 + c_1 a b + c_0 b^2$, splitting each algebraic prime into its exact first-degree ideal $(q_k, r_k)$ with $f(r_k) \equiv 0 \pmod{q_k}$ and $a \equiv b r_k \pmod{q_k}$.
- **Schirokauer Map Audit:** Compute exact $\lambda_q(a - b\alpha) = (s_0, s_1) \in (\mathbb{Z}/q\mathbb{Z})^2$ via exponentiation in $(\mathbb{Z}/q^2\mathbb{Z})[\alpha]/(f(\alpha))$ with $\varepsilon = q - 1$ (split) or $q^2 - 1$ (inert). Verify exact additivity $\lambda_q(u v) \equiv \lambda_q(u) + \lambda_q(v) \pmod q$ on `100` pairs per prime (`1,800` pairs total, `100.0%` target) and verify the norm-trace identity $2 s_0(u) - c_1 s_1(u) \equiv (N(u)^\varepsilon - 1)/q \pmod q$. Include the independent unit-obstruction coordinate $s_1(a - b\alpha) \bmod q$ in the mod-$q$ sparse linear algebra matrix.
- **Exact Sparse LA & Individual-Log Descent:** Solve the sparse mod-$q$ virtual-logarithm linear system via exact Markowitz sparse Gaussian elimination, recover target discrete logs $g^{x_{\text{rec}}} \equiv h \pmod p$ via smooth-randomization descent, and verify `18/18` exact solves against matched $\mathbb{F}_p^*$ $W = 16$ Pollard $\rho$.
- **Metrics:** Exact ops (`sieve + trial_div + sparse_la + descent`) vs matched $\mathbb{F}_p^*$ Pollard $\rho$ ops, OLS log-log scaling slopes with 95% CIs, wall times.

### Panel 2 — Degree-`d` Base-`m` Norm Compression & Ideal `q`-Stride Periodicity Control B (`24` Primes `20b..56b`)
- **Instances:** `24` deterministic primes spanning `20..56` bits.
- **Norm Compression:** For each prime $p$, construct monic base-$m$ polynomials $f_2(x)$ ($d = 2$, $m_2 = \lfloor p^{1/2} \rfloor$) and $f_3(x)$ ($d = 3$, $m_3 = \lfloor p^{1/3} \rfloor$) with $f_d(m_d) = p$ and $|c_i| \le m_d$. Across `200` coprime $(a, b)$ pairs per `(prime, d)`, measure $\log_2(|a - b m_d|)/\log_2 p$ and $\log_2(|F_d(a, b)|)/\log_2 p$, verifying both drop strictly below `1.0` (approaching `~0.50` for $d = 2$ and `~0.33..0.42` for $d = 3$).
- **Ideal `q`-Stride Periodicity:** Across all `24` primes, both degrees `d in {2, 3}`, `25` small primes $q \in [3, 101]$, and `50` random $(a, b, k)$ triples each (`60,000` checks total, `> 50,000`), verify `100.0%` exact $F_d(a + k q, b) \equiv F_d(a, b) \pmod q$ and `100.0%` ideal root-divisibility persistence $q \mid F_d(b r + k q, b)$ whenever $f_d(r) \equiv 0 \pmod q$.

### Panel 3 — Core Prime-Field Cold `E(F_p)` Triple `NFS` Obstruction (`28` Cold Prime-Order Curves `12b..18b`, `28,000` Targets)
- **Instances:** `28` cold ordinary prime-order elliptic curves $E: y^2 = x^3 + A x + B$ over $\mathbb{F}_p$ (`4` curves per bit-length $b \in \{12, 13, 14, 15, 16, 17, 18\}$, prime order $N = \#E(\mathbb{F}_p)$, trace $t = p + 1 - N \notin \{0, 1\}$, verified generator $G$).
- **Panel 3A (No Ring Homomorphism $\mathcal{O}_K \to E(\mathbb{F}_p)$ & Smoothness Closure Failure):**
  - Across `28,000` cold pairs $(P, Q)$ (`1,000` per curve), measure failure rates of $x(P + Q) = x(P) x(Q) \bmod p$ and $x(P + Q) = x(P) + x(Q) \bmod p$ (`> 99.9%` failure expected).
  - Across `28,000` genuine two-sided $B$-smooth `NFS` pairs $(a, b)$ (`1,000` per curve over each curve's prime $p$), map $x = (a - b m) \bmod p$ and rational prime factors $p_j$ onto $E(\mathbb{F}_p)$ and test valid EC group-law factorization $P_x = \pm \sum_j [e_j] P_{p_j}$; record exact valid count (expected `0 / 28,000`).
- **Panel 3B (Ideal `q`-Stride Sieve Collapse on $E(\mathbb{F}_p)$):**
  - Across `28` curves $\times$ `10` sieve primes $q \in \{3, 5, 7, 11, 13, 17, 19, 23, 29, 31\}$ $\times$ `20` conditioned starts ($q \mid x([a]G)$) $\times$ `10` stride steps $k = 1..10$ (`56,000` checks, `> 50,000`), measure divisibility persistence $q \mid x([a + k q]G)$ vs exact `1/q` random null and vs `100.0%` NFS ideal stride persistence (expected `> 100 sigma` collapse gap).
- **Panel 3C (Frobenius $\mathbb{Z}[\pi]$ Collapse on $E(\mathbb{F}_p)$):**
  - Across `28,000` cold triples $(a, b, P)$ (`1,000` per curve, $P \in E(\mathbb{F}_p)$, $\gcd(a, b) = 1$, $b \ge 1$), explicitly compute $\pi(P) = (x(P)^p, y(P)^p) \in E(\mathbb{F}_p)$, verify $\pi(P) = P$ and $(a - b\pi)(P) = [a - b]P$ (`28,000/28,000 = 100.0%`), and measure $\log_2(N_{\mathbb{Z}[\pi]/\mathbb{Z}}(a - b\pi)) / \log_2 p$ where $N(a - b\pi) = a^2 - t a b + p b^2$ (confirming `>= 1.0`, zero algebraic norm compression).

### Panel 4 — End-to-End Live Benchmarks (`28` Cold Prime-Order Curves `12b..18b` + `18` `F_p^*` `NFS` Controls)
Compare four live zero-dependency Rust solvers under identical accounting:
1. `fp_star_nfs_two_sided_subrho` (`18/18` verified `F_p^*` DLP solves, strictly sub-rho OLS `< 0.35 << 0.50` vs matched `fp_star_pollard_rho_w16`);
2. `cold_ec_pollard_rho_w16_neg` (`112/112` verified cold solves across `28` curves $\times$ `4` targets, $O(\sqrt{N})$, $O(1)$ RAM `< 2 KiB`);
3. `cold_ec_nfs_base_m_sieve_probe` (`28` cold curves, live base-$m$ two-sided NFS sieve + EC relation lift attempt; expected `0/28` solves);
4. `cold_ec_frobenius_norm_nfs_probe` (`28` cold curves, live $\mathbb{Z}[\pi]$ Frobenius-norm sieve + 2D relation attempt; expected `0/28` solves due to `100%` $\pi = \mathrm{id}$ collapse).

### Panel 5 — Zero-Dependency Core Lean 4 Formalization (`>= 120` Theorems, `0 sorry`)
File: `lean/NumberFieldSieveAlgebraicNormEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `>= 120` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, build `< 15 s`), formalizing base-$m$ polynomial homomorphisms ($d = 2, 3$), exact $q$-stride ideal periodicity, norm homogeneity, quadratic ring norm multiplicativity, the Schirokauer Additive Logarithm Theorem, the Frobenius $E(\mathbb{F}_p)$ Collapse Theorem and non-compression bound, generic $\Omega(\sqrt{N})$ AM-GM bounds, and `2^256` secp256k1 arithmetic certification.

## 3. Execution, Verification & Integrity Gates
- Zero external Rust crates (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings).
- Mandatory timeouts: `timeout 15 cargo test --release` (`< 2 s`) and `timeout 30 <binary>` (`< 5 s` target, `< 20 s` hard cap).
- Clean-tree `tools/benchrec.py` (`commit_dirty: false`), pinned Otto certificate verifier (`otto verify` + `otto audit --reverify` exit `0`), `otto lint-prose REPORT.md` exit `0`, `REPORT.{md,svg,pdf}` all `< 64 KiB`, `tools/prepush_research_gate.py --base origin/main` = `STATUS: OK`.
