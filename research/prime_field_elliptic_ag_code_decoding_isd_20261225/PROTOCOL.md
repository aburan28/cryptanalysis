# Protocol: Elliptic-Curve AG Goppa Codes $C_L(B, m \cdot O)$, Exact Abel–Jacobi Relation Equivalence, Decoding-Radius Wall, & Prange/Stern ISD vs Pollard Rho on Prime-Order $E(\mathbb{F}_p)$

- **Study ID:** `EXP-PEAG-001` (`PRIME-ELLIPTIC-AG-CODE-DECODING-RADIUS-ISD-VS-SEMAEV-20261225`, Wave 81A)
- **Frozen Date:** `2026-12-25`
- **Branch:** `research/prime-elliptic-ag-code-decoding-isd-20261225`
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1)

## 1. Scientific Question

On a prime-order elliptic curve $E(\mathbb{F}_p): y^2 = x^3 + A x + B$ ($p > 3$ prime, $N = \#E(\mathbb{F}_p)$ prime, $N \ne p$), every $w$-split ECDLP index-calculus relation $P_1 + \dots + P_w = Q$ over a factor base $B \subset E(\mathbb{F}_p) \setminus \{O\}$ is algebraically equivalent to a **minimum-weight codeword** of the elliptic Algebraic-Geometry (`AG`) Goppa evaluation code $C_L(B \cup \{-Q\}, (w + 1) \cdot O)$ (and, dually, to a weight-$(w + 1)$ zero-syndrome codeword in its dual AG code $C_L(B \cup \{-Q\}, (w + 1) \cdot O)^\perp$, monomially equivalent by elliptic Serre duality to $C_\Omega(B \cup \{-Q\}, (w + 1) \cdot O) \cong C_L(B \cup \{-Q\}, (n_{\text{ext}} - w - 1) \cdot O)$).

Because elliptic AG codes admit exact **polynomial-time $O(n^3)$ algebraic decoding** (Berlekamp–Welch / Skorobogatov–Vlăduţ error-locator decoding up to the unique-decoding radius $t_{\text{uniq}} = \lfloor (d - 1)/2 \rfloor$, and Guruswami–Sudan list decoding up to the Johnson radius $t_J = n - \sqrt{n(n - d)}$), a recurring cryptanalytic proposal asks whether algebraic AG decoding or generic Information-Set Decoding (`ISD`, Prange / Stern) on $C_L(B \cup \{-Q\}, (w + 1) \cdot O)$ can harvest $w$-split relations faster than Semaev summation polynomials or break the $O(\sqrt{p})$ Pollard-rho barrier.

This study audits the full pipeline end-to-end — with live polynomial-time AG decoding positive controls, exact $w \in \{2, 3\}$ Abel–Jacobi bijection checks, quantitative decoding-radius-wall audits, live verified Prange & Stern ISD vs $S_3$ IC vs cold $W = 16$ Pollard rho solves across `12b..18b`, and a zero-dependency Lean 4 (`v4.34.1`) formalization (`>= 80` constructive `0-sorry` theorems).

## 2. Exact Mathematical Construction

### 2.1 Elliptic AG Evaluation Code $C_L(B, k \cdot O)$
Let $B = \{P_1, \dots, P_n\} \subset E(\mathbb{F}_p) \setminus \{O\}$ be $n$ distinct affine points and $1 \le k < n$. On a genus-$1$ elliptic curve, Riemann–Roch gives $\dim_{\mathbb{F}_p} L(k \cdot O) = k$ for every $k \ge 1$ (with the single Weierstrass gap at pole order $1$). The canonical pole-ordered basis is
$$
\mathcal{B}_k = \{1, x, y, x^2, x y, x^3, x^2 y, \dots\} \subset \mathbb{F}_p[x, y]/(y^2 - x^3 - A x - B)
$$
of exact cardinality $k$: $1$ (pole $0$), $x^j$ for $1 \le j \le \lfloor k/2 \rfloor$ (pole $2j$), and $x^j y$ for $0 \le j \le \lfloor (k - 3)/2 \rfloor$ (pole $2j + 3$). The generator matrix $G \in \mathbb{F}_p^{k \times n}$ has entries $G_{r, i} = \phi_r(P_i)$, and the parity-check matrix $H \in \mathbb{F}_p^{(n - k) \times n}$ spans the right nullspace of $G$ ($H G^T = 0 \pmod p$). Because any nonzero $f \in L(k \cdot O)$ has at most $k$ zeros on $E(\mathbb{F}_p)$, every nonzero codeword $c = \operatorname{ev}_B(f)$ has Hamming weight $\operatorname{wt}(c) \ge n - k$. Combined with the Singleton bound $d \le n - k + 1$, $C_L(B, k \cdot O)$ is **near-MDS**: $d \in \{n - k, n - k + 1\}$, achieving $d = n - k$ if and only if some $k$-subset of $B$ sums to $O$ on $E(\mathbb{F}_p)$.

### 2.2 Polynomial-Time Berlekamp–Welch / Skorobogatov–Vlăduţ Elliptic AG Decoder
Given a received word $r = \operatorname{ev}_B(f) + e \in \mathbb{F}_p^n$ with $f \in L(k \cdot O)$ and error weight $t = \operatorname{wt}(e) \le t_{\text{uniq}} = \lfloor (n - k - 1)/2 \rfloor$:
1. Check syndrome $H r^T = 0$; if zero, interpolate $f$ directly from $r$.
2. For error-locator pole bound $t_E = t + 1$ (since $\dim L((t+1)\cdot O) = t + 1 > t$), solve the homogeneous $n \times (k + 2 t + 2)$ linear system over $\mathbb{F}_p$:
   $$
   E(P_i) \cdot r_i - N(P_i) = 0 \qquad (i = 1, \dots, n), \qquad E \in L(t_E \cdot O), \; N \in L((k + t_E) \cdot O).
   $$
3. Whenever $n - t > k + t_E$ (i.e., $2 t \le n - k - 2$), the discrepancy $h = N - E f \in L((k + t_E) \cdot O)$ vanishes at all $n - t > k + t_E$ error-free points, forcing $h \equiv 0$ identically. At the odd-distance boundary $2 t = n - k - 1$, $h \equiv 0$ holds with probability $1 - 1/N$ ($\sum_{B \setminus S} P \ne O$), and in the $1/N$ case of a $2$-dimensional kernel $\{(E_1, N_1), (E_2, N_2)\}$, testing the at most $n$ linear combinations vanishing at $P_{i_0}$ ($i_0 = 1, \dots, n$) deterministically extracts $(E, E f)$ in polynomial time.
4. Let $U = \{i : E(P_i) \ne 0\}$ ($|U| \ge n - t_E \ge k + 1$). Interpolating $f \in L(k \cdot O)$ on $\{(P_i, r_i) : i \in U\}$ uniquely recovers $f$ and the exact error vector $e = r - \operatorname{ev}_B(f)$ in $O(n^3)$ field operations.

### 2.3 Exact Abel–Jacobi Relation Equivalence & Dual Parity-Check Characterization
Set $S = B \cup \{-Q\}$ of length $n_{\text{ext}} = n + 1$ ($n = |B|$, $-Q \notin B$). For any $w \in \{2, 3\}$ and $w$-subset $\{P_1, \dots, P_w\} \subset B$:
- **Primal codeword equivalence:** $P_1 + \dots + P_w = Q \iff P_1 + \dots + P_w + (-Q) = O \iff \exists f \in L((w + 1) \cdot O) \setminus \{0\}$ vanishing on $T = \{P_1, \dots, P_w, -Q\} \iff \operatorname{ev}_S(f) \in C_L(S, (w + 1) \cdot O)$ has exact minimum Hamming weight $n_{\text{ext}} - (w + 1) = n - w$ (`n - 2` for $w = 2$; `n - 3` for $w = 3$).
- **Dual zero-syndrome equivalence:** Every $w$ columns of $G_{w+1} \in \mathbb{F}_p^{(w+1) \times n_{\text{ext}}}$ are linearly independent (by Riemann–Roch, $\deg((w+1)O - D_w) = 1 \implies \dim L((w+1)O - D_w) = 1$, so $d^\perp \ge w + 1$). A weight-$(w + 1)$ vector $e \in \mathbb{F}_p^{n_{\text{ext}}}$ supported on $T$ satisfies $G_{w+1} e^T = 0 \pmod p$ (i.e., zero syndrome in $C^\perp = C_L(S, (w + 1) \cdot O)^\perp$, monomially equivalent via residue weights to $C_L(S, (n_{\text{ext}} - w - 1) \cdot O)$) if and only if $\det(G_{w+1}|_T) = 0 \iff P_1 + \dots + P_w = Q$.

### 2.4 Decoding-Radius Wall & Prange/Stern ISD vs Cold Pollard Rho
In $C^\perp$, $d^\perp \in \{w + 1, w + 2\}$ gives unique-decoding radius $t_{\text{uniq}} = \lfloor (d^\perp - 1)/2 \rfloor \le \lfloor (w + 1)/2 \rfloor$ and Johnson list-decoding radius $t_J = n_{\text{ext}} - \sqrt{n_{\text{ext}}(n_{\text{ext}} - d^\perp)} < d^\perp$. Thus:
- Decoding from $r = 0$ faces $w + 1 \ge d^\perp > t_J > t_{\text{uniq}}$, so any bounded-distance decoder centered at $0$ outputs only the trivial codeword `0`.
- Target-syndrome decoding of $s = -G_{w+1} e_{-Q}$ on $B$ requires error weight $w$, which for every $w \ge 2$ and $n > w^2 / (w - 1)$ satisfies $w > t_J^{(B)} > t_{\text{uniq}}^{(B)}$.
- Falling back to **Prange ISD** (random $w$-column vanishing projection in $C_L(B \cup \{-R\}, (w + 1) \cdot O)$) or **Stern ISD** (splitting $B = B_1 \sqcup B_2$ and colliding projective syndromes $\sigma_R(P) = (y_P + y_R)/(x_P - x_R)$ in $C^\perp$) requires $\Omega(p / |B|)$ trials per relation. Balancing even a single relation against $O(|B|^2)$ sparse linear algebra yields $|B|^2 + p / |B| \ge 3 (p/2)^{2/3} \gg \sqrt{p}$, while full $|B|$-relation harvest scales as $\Theta(p)$.

## 3. Experimental Design (3 Rigorous Panels)

- **Panel 1 (Positive Control A — Elliptic AG Code Construction, Near-MDS Distance, & Polynomial-Time Berlekamp–Welch Decoding):** Across `8` prime-order curves (`12, 14, 16, 18b`), verify `100%` $H G^T = 0 \pmod p$ on `32` `[n, k]` codes, exact exhaustive minimum distance $d \in \{n - k, n - k + 1\}$ on `32` small codes, `1,000 / 1,000` (`100.0%`) exact Berlekamp–Welch error recovery for random errors $t \le \lfloor (n - k - 1)/2 \rfloor$, and $O(n^3)$ polynomial-time scaling across $n \in \{16, 24, 32, 48\}$.
- **Panel 2 (Positive Control B — Exact Abel–Jacobi Equivalence for $w \in \{2, 3\}$ & Dual Parity-Check Characterization):** Across `28` prime-order curves (`12..18b`, `4` per rung), verify `100.0%` bijective equivalence on `5,600` $w = 2$ pairs (exact weight $n - 2$ in $C_L(B \cup \{-Q\}, 3 \cdot O)$ and weight-$3$ zero-syndrome in $C^\perp$) and `5,600` $w = 3$ triples (exact weight $n - 3$ in $C_L(B \cup \{-Q\}, 4 \cdot O)$ and weight-$4$ zero-syndrome in $C^\perp$).
- **Panel 3 (Core Cold Prime-Field $E(\mathbb{F}_p)$ Audit — Decoding-Radius Wall & Live Prange/Stern ISD vs Cold Pollard Rho):**
  - **3A (Decoding-Radius Wall):** Across `28` curves $\times$ $w \in \{2, 3, 4\}$ $\times$ $n \in \{16, 32, 64\}$ (`252` instances), certify `100.0%` $w + 1 > t_J > t_{\text{uniq}}$ and $w > t_J^{(B)} > t_{\text{uniq}}^{(B)}$, plus live Berlekamp–Welch decoding returning `0 / 84` nonzero codewords at $r = 0$ and `0 / 84` target relations at $r = e_{-Q}$.
  - **3B (Live Verified End-to-End ECDLP Benchmarks, `28` cold prime-order curves `12..18b`):** Head-to-head `100%` verified (`[k_rec]G == Q`) solves in canonical `ops30 = muls + sqrs + 30 * invs` and wall microseconds for `pollard_rho_neg_w16` (+ A/A control `pollard_rho_neg_w16_aa`), `ag_prange_isd_ic`, `ag_stern_isd_ic`, `direct_s3_m2_ic` (plus $\Omega(p^{2/3})$ AM-GM floor), and per-curve `ag_bw_bounded_decoder_control`.

## 4. Formal Verification & Quality Gates

- **Rust (`native/`):** Zero dependencies, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` (`0` warnings), `cargo test --release < 2 s`.
- **Lean 4 (`lean/EllipticAgCodeDecodingIsd.lean`):** Zero dependencies, `leanprover/lean4:v4.34.1`, `>= 80` constructive proved theorems, `0 sorry`, standard axioms only, `lake build < 15 s`.
- **Execution & Audit:** Clean-tree `tools/benchrec.py` (`commit_dirty: false`, `wall_s < 20 s`), `otto audit --reverify` exit `0`, `otto lint-prose REPORT.md` exit `0`, `REPORT.{svg,pdf} < 64 KiB`, `tools/prepush_research_gate.py --base origin/main` `STATUS: OK`.
