# Protocol: Supersingular Isogeny Graphs, `CSIDH`, and Delfs–Galbraith `O(p^{1/4})` vs Ordinary Prime-Order `E(F_p)` ECDLP (`PRIME-ISOGENY-GRAPH-CSIDH-DELFS-GALBRAITH-VS-ECDLP-20261225`)

- **Study ID:** `PRIME-ISOGENY-GRAPH-CSIDH-DELFS-GALBRAITH-VS-ECDLP-20261225`
- **Expspec ID:** `EXP-PIGC-001`
- **Branch:** `research/prime-isogeny-graph-csidh-dg-vs-ecdlp-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only), synthetic prime fields only.

## 1. Core Scientific Question

Over the exact same prime field $\mathbb{F}_p$, two classical elliptic-curve isogeny problems — **$\mathbb{F}_p$-rational supersingular isogeny path-finding (Delfs–Galbraith)** and **`CSIDH` Abelian class-group vectorization (`[a] * E_0 == E_1`)** — are classically solved in **$O(p^{1/4})$** (strictly beating $O(p^{1/2})$), while **full $G_2(\mathbb{F}_{p^2})$ supersingular $2$-isogeny path-finding** and **ordinary prime-order $E(\mathbb{F}_p)$ ECDLP** both stay at **$O(p^{1/2})$**. We measure all three live zero-dependency solvers head-to-head over matched prime fields $\mathbb{F}_p$ and formally certify why the $O(p^{1/4})$ speedup is purely a state-space cardinality effect ($|V(\mathbb{F}_p)|, h(-4p) = \Theta(p^{1/2})$ vs $|V(G_2(\mathbb{F}_{p^2}))| \approx p/12 = \Theta(p)$ and $|E(\mathbb{F}_p)| = p + 1 - t = \Theta(p)$) with **zero** sub-$O(p^{1/2})$ transfer to ordinary prime-order $E(\mathbb{F}_p)$ ECDLP:

- **Q1 (Panel 1 — Complete $G_2(\mathbb{F}_{p^2})$ Ramanujan Graph & Live $O(p^{1/4})$ Delfs–Galbraith $\mathbb{F}_p$-Spine MITM, `10..15b`):** Over `18` deterministic primes $p \equiv 3 \pmod 4$ (`10..15b`, covering both $p \equiv 7 \pmod{12}$ and $p \equiv 11 \pmod{12}$), does our exact $\mathbb{F}_{p^2} = \mathbb{F}_p[i]/(i^2+1)$ + $\Phi_2(X, Y) = 0$ engine reproduce `100.0%` Eichler–Deuring vertex counts $|V(G_2)| = \lfloor p/12 \rfloor + \varepsilon_p$, `100.0%` exact Lanczos Ramanujan spectral gap $|\lambda_2| \le 2\sqrt{2} \approx 2.8284$, $|V(\mathbb{F}_p)| = \Theta(\sqrt{p})$ (OLS slope `~ 0.50`), and live verified path-finding scaling as $O(p^{1/4})$ (OLS slope `~ 0.25`) on the $\mathbb{F}_p$-spine versus $O(p^{1/2})$ (OLS slope `~ 0.50`) on full $G_2(\mathbb{F}_{p^2})$ `[pcc:unverified]`?
- **Q2 (Panel 2 — Live `CSIDH` $O(p^{1/4})$ Vectorization vs Ordinary Prime-Order $E(\mathbb{F}_p)$ Non-Action & Principal-Cycle Audit, `12..18b`):** Over `14` exact squarefree `CSIDH` primes $p = 4 \prod_{i=1}^k \ell_i - 1$ (`12..18b`), does exact zero-dependency Montgomery $x$-only Vélu evaluation achieve `100.0%` $\text{Cl}(\mathcal{O}_K)$ Abelian commutativity across `448` random exponent pairs and `224/224` verified $O(p^{1/4})$ MITM vectorizations (OLS slope `~ 0.25`), while over the exact same `14` primes ordinary prime-order $E(\mathbb{F}_p)$ curves satisfy $|E(\mathbb{F}_p)| = p + 1 - t = \Theta(p)$ (OLS slope `~ 1.00`) and every live closed $\mathbb{F}_p$-isogeny cycle $E \to E_1 \to \dots \to E$ collapses to a single scalar endomorphism $\psi(R) = [\lambda]R$ contributing `0` new independent rank $\bmod N$ `[pcc:unverified]`?
- **Q3 (Panel 3 — Unified 3-Problem Head-to-Head Over Matched Primes `10..20b`):** Over `16` matched primes $p \equiv 3 \pmod 4$ (`10..20b`, `128` verified solves per solver = `384` total), do (1) `F_p`-supersingular `CSIDH`/Delfs–Galbraith MITM (`O(p^{1/4})`), (2) full `G_2(F_{p^2})` `2`-isogeny MITM (`O(p^{1/2})`), and (3) cold ordinary prime-order `E(F_p)` `W = 16` Pollard $\rho$ (`O(1)` RAM, `O(p^{1/2})`) exhibit the exact $p^{1/4}$ separation (`ratio` OLS slope `~ +0.25`) that collapses completely to `O(1)` upon normalizing by $\sqrt{|X|}$ `[pcc:unverified]`?
- **Q4 (Machine-Checked Lean 4 Certification):** Can we prove `>= 65` constructive theorems (`0 sorry`, `0` custom axioms, `lake build < 15 s`) in zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) certifying exact Eichler–Deuring `p / 12` vertex-count bounds, Abelian free-transitive group-action MITM $O(\sqrt{|X|})$ cardinality laws ($|X| = h \sim \sqrt{p} \implies \sqrt{|X|} \sim p^{1/4}$ vs $|X| = N \sim p \implies \sqrt{|X|} \sim p^{1/2}$), Ramanujan $3$-regular mixing bound ($|\lambda_2|^2 \le 8$), exact closed-cycle endomorphism rank-invariance on prime-order $\langle G \rangle$ (`0` new $\bmod N$ rank), and the exact $p^{1/4}$ vs $p^{1/2}$ cardinality separation theorem `[pcc:unverified]`?

## 2. Panel 1: Complete Ramanujan Graph `G_2(F_{p^2})` & Live `O(p^{1/4})` Delfs–Galbraith `F_p`-Spine Path-Finding (`10..15b`)

### 2.1 Prime Corpus (`18` Primes, `10..15b`)
Deterministically selected via `SEEDS.json` (`panel1_prime_gen`) across bit-lengths `[10, 10, 10, 11, 11, 11, 12, 12, 12, 13, 13, 13, 14, 14, 14, 15, 15, 15]`. Every prime satisfies:
- $p \equiv 3 \pmod 8$ (hence $p \equiv 3 \pmod 4$, so $\mathbb{F}_{p^2} = \mathbb{F}_p[i]/(i^2+1)$ is an exact quadratic field extension, and $j = 1728 \bmod p$ is supersingular),
- Both $p \equiv 7 \pmod{12}$ ($\varepsilon_p = 1$) and $p \equiv 11 \pmod{12}$ ($\varepsilon_p = 2$) are represented,
- $(p + 1) / 4$ has at least `3` distinct small odd prime factors $\ell_i \le 53$ whose Montgomery Vélu action acts transitively on the $\mathbb{F}_p$-rational supersingular floor $\mathcal{E}ll_p(\mathbb{Z}[\sqrt{-p}])$ of size $h(-4p)$.

### 2.2 Graph Construction, Spectral Audit & Path-Finding Solvers
1. **Complete `G_2(F_{p^2})` Construction:**
   - Start BFS from $j = 1728 \bmod p \in \mathbb{F}_{p^2}$. At each vertex $j$, form the monic cubic $\Phi_2(j, Y) \in \mathbb{F}_{p^2}[Y]$ using the exact classical modular polynomial:
     $$\Phi_2(X, Y) = X^3 + Y^3 - X^2 Y^2 + 1488(X^2 Y + X Y^2) - 162000(X^2 + Y^2) + 40773375 X Y + 8748000000(X + Y) - 157464000000000.$$
   - Extract all `3` roots (with multiplicity) over $\mathbb{F}_{p^2}$ via exact derivative-GCD + deterministic Cantor–Zassenhaus splitting, verifying $\Phi_2(u, v) = 0$ on every directed edge and `deg(u) == 3` for every vertex.
   - Verify exact Eichler–Deuring vertex count $|V(G_2)| = \lfloor p/12 \rfloor + \varepsilon_p$ ($\varepsilon_p = 1$ if $p \equiv 7 \pmod{12}$; $\varepsilon_p = 2$ if $p \equiv 11 \pmod{12}$).
2. **Exact Ramanujan Spectral Gap via Reorthogonalized Lanczos:**
   - Form the exact symmetrized Brandt/Hecke operator $S = D^{1/2} A D^{-1/2}$ where $D_{jj} = 2 / |\text{Aut}(E_j)|$ ($1/3$ for $j = 0$, $1/2$ for $j = 1728$, $1$ otherwise). Because $A$ is self-adjoint for the $D$-weighted inner product, $S$ is exact real-symmetric with identical eigenvalues to $A$ and Perron eigenvector $v_1 = D^{1/2}\mathbf{1} / \|D^{1/2}\mathbf{1}\|$ ($\lambda_1 = 3$).
   - Run full-reorthogonalized Lanczos deflated orthogonal to $v_1$ (up to `120` iterations, tolerance `1e-9`) and solve the exact symmetric tridiagonal eigenproblem via implicit-shift QR to extract $\lambda_2 = \max_{i \ge 2} |\lambda_i|$. Verify $|\lambda_2| \le 2\sqrt{2} = 2.8284271247\dots$ on `18/18` primes.
3. **Exact $\mathbb{F}_p$-Spine Count:**
   - Count $|V(\mathbb{F}_p)| = |\{j \in V(G_2) : \text{Im}(j) = 0\}|$ and exact class number $h(-4p)$ via reduced binary quadratic forms. Fit OLS $\log_2 |V(\mathbb{F}_p)|$ vs $\log_2 p$ (expected slope `~ 0.50`).
4. **Live Path-Finding Comparison (`16` Pairs/Prime = `288` Verified Paths Each):**
   - **Full-Graph `G_2(F_{p^2})` MITM:** Bidirectional BFS over exact $\Phi_2$-edges in $G_2(\mathbb{F}_{p^2})$ between `16` random pairs $(j_0, j_1) \in V(G_2)^2$. Every recovered path $(v_0, \dots, v_L)$ is verified edge-by-edge via $\Phi_2(v_t, v_{t+1}) = 0$ in $\mathbb{F}_{p^2}$. Record exact `nodes_visited` (expected OLS slope `~ 0.50`).
   - **Delfs–Galbraith `F_p`-Spine MITM:** Between `16` random $\mathbb{F}_p$-rational pairs $(j_0, j_1) \in V(\mathbb{F}_p)^2$, step onto the Montgomery floor via `0` or `1` exact $\Phi_2$-edge if on the surface, then run live two-sided birthday MITM on the $\mathbb{F}_p$-rational floor (size $h(-4p) = \Theta(\sqrt{p})$) using $W = 16$ deterministic weight-`2` Montgomery Vélu $\ell_i$-isogeny steps until collision ($j(E_{A_L}) = j(E_{A_R})$). Reconstruct the full $\mathbb{F}_p$-rational isogeny chain from $j_0$ to $j_1$ and verify every single $\Phi_2$-edge and every single Montgomery Vélu step from scratch. Record exact `nodes_visited` (expected OLS slope `~ 0.25 << 0.50`).

## 3. Panel 2: Live `CSIDH` Class-Group Action & `O(p^{1/4})` Vectorization (`12..18b`) vs Ordinary `E(F_p)` Non-Action

### 3.1 Exact `CSIDH` Prime Corpus (`14` Primes, `12..18b`)
Deterministically sampled via `SEEDS.json` (`panel2_csidh_primes`) across bit-lengths `[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18]`. Every prime has exact squarefree `CSIDH` form $p = 4 \prod_{i=1}^k \ell_i - 1$ ($k \ge 3$ for `12..13b`, $k \ge 4$ for `14..18b`, distinct odd primes $\ell_i \le 53$).

### 3.2 Montgomery `x`-Only Vélu Action, Commutativity & `O(p^{1/4})` Vectorization
- Implement exact zero-dependency Montgomery $x$-only ladder (`xDBL`, `xADD`) and Costello–Hisil / CSIDH Proposition 8 Vélu $\ell_i$-isogeny evaluation on $E_A: y^2 = x^3 + A x^2 + x$:
  $$A' = \left(A - 6 \sum_{m=1}^{(\ell_i - 1)/2} \left(x_m - x_m^{-1}\right)\right) \cdot \left(\prod_{m=1}^{(\ell_i - 1)/2} x_m\right)^2 \pmod p,$$
  selecting kernel generator $Q = [(p+1)/\ell_i](x, 1)$ with $x^3 + A x^2 + x$ a square in $\mathbb{F}_p^*$ for $+1$ ($\mathfrak{l}_i = (\ell_i, \pi - 1)$) and a non-square for $-1$ ($\overline{\mathfrak{l}}_i = (\ell_i, \pi + 1)$), verifying exact $[\ell_i]Q = \mathcal{O}$.
- **Commutativity Check (`448` Random Pairs):** For `32` random exponent-vector pairs $(e_1, e_2)$ per prime, verify `[e_1] * ([e_2] * E_0) == [e_2] * ([e_1] * E_0)` and `[e_1 + e_2] * E_0 == [e_1] * ([e_2] * E_0)` and `[e_1] * ([-e_1] * E_0) == E_0` (`100.0%` exact Montgomery coefficient `A` identity).
- **Live `O(p^{1/4})` Vectorization (`224` Targets):** For `16` random targets $E_{\text{target}} = [e_{\text{secret}}] * E_0$ per prime, run live two-sided birthday MITM (`[e_1] * E_0 == [-e_2] * E_{\text{target}}`) with $W = 16$ weight-`2` steps until exact Montgomery collision $A_L = A_R$. Verify `[e_rec] * E_0 == E_target` from scratch on `224/224` targets. Fit OLS $\log_2(\text{steps})$ vs $\log_2 p$ (expected slope `~ 0.25`) and verify `steps / sqrt(h(-4p))` stays `O(1)`.

### 3.3 Non-Action & Principal-Cycle Audit on Ordinary Prime-Order `E(F_p)` (`14` Matched Curves)
Over the **exact same `14` primes** (`12..18b`), sample an ordinary prime-order elliptic curve $E/\mathbb{F}_p: y^2 = x^3 + a x + b$ ($N = |E(\mathbb{F}_p)| = p + 1 - t$ strictly prime, $t \ne 0$, admitting an $\mathbb{F}_p$-rational $\ell$-isogeny for $\ell \in \{3, 5, 7\}$):
- Verify $|E(\mathbb{F}_p)| = p + 1 - t = \Theta(p)$ (OLS slope `~ 1.00`, contrasting with $h(-4p) = \Theta(p^{1/2})$, slope `~ 0.50`).
- Construct a live, exact closed $\mathbb{F}_p$-rational $\ell$-isogeny cycle $\psi = \iota \circ \phi_{L-1} \circ \dots \circ \phi_0: E \to E_1 \to \dots \to E_L \xrightarrow{\sim} E$ using exact Kohel–Vélu formulas over $\mathbb{F}_p$ (zero extension-field square roots; verified curve equation + homomorphism at every hop!).
- Push generator $G$, target $Q = [k]G$, and `16` random points $R_m = [r_m]G \in E(\mathbb{F}_p)$ (`224` point checks + `14` targets) around the entire closed cycle $\psi$: extract exact $\lambda \in \mathbb{Z}/N\mathbb{Z}$ from $\psi(G) = [\lambda]G$ and verify `100.0%` scalar collapse $\psi(R_m) == [\lambda]R_m$, $\psi(Q) == [\lambda]Q$, and `0` new independent rank $\bmod N$ ($\det \begin{pmatrix} 1 & -k \\ \lambda & -\lambda k \end{pmatrix} \equiv 0 \pmod N$).

## 4. Panel 3: Unified 3-Problem Head-to-Head Over Matched Primes `F_p` (`10..20b`)

Over `16` matched `CSIDH`-compatible primes $p \equiv 3 \pmod 4$ spanning `10..20b` (`[10, 11, 12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 18, 19, 20]`), execute `8` verified solves per prime for ALL THREE live solvers (`128` verified solves each = `384` total):
1. **`F_p`-Supersingular `CSIDH` / Delfs–Galbraith MITM:** State space $|X_1| = h(-4p) = \Theta(p^{1/2})$, live verified `[e_rec] * E_0 == E_target`, expected OLS `steps` slope `~ 0.25`.
2. **Full `G_2(F_{p^2})` Supersingular `2`-Isogeny MITM (On-the-Fly Exact $\Phi_2$):** State space $|X_2| = \lfloor p/12 \rfloor + \varepsilon_p = \Theta(p)$, targets generated via `40`-step mixing walk from $j = 1728$, live bidirectional BFS over exact $\Phi_2(X, Y) = 0$ in $\mathbb{F}_{p^2}$ with `100.0%` verified $\Phi_2$-chain paths, expected OLS `nodes_visited` slope `~ 0.50`.
3. **Cold Ordinary Prime-Order `E(F_p)` `W = 16` Pollard $\rho$ (`O(1)` RAM):** State space $|X_3| = N = |E(\mathbb{F}_p)| = \Theta(p)$, Teske $W = 16$-adding walk with Brent cycle detection (`< 2 KiB` RAM), `100.0%` verified `[k_rec]G == Q`, expected OLS `steps` slope `~ 0.50`.

Fit OLS $\log_2(\text{steps})$ vs $\log_2 p$ with `95%` CIs for all three solvers, the pairwise separation ratios (`G_2 / CSIDH` and `Rho / CSIDH`, expected slope `~ +0.25`; `Rho / G_2`, expected slope `~ 0.00`), and the cardinality-normalized ratios `steps / sqrt(|X_i|)` (all expected flat `O(1)`, slope `~ 0.00`).

## 5. Lean 4 Formalization (`lean/IsogenyGraphCsidhDgVsEcdlp.lean`)
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 65` constructive proved theorems, `0 sorry`, `0` custom axioms, `lake build < 15 s`.
- Certifies: exact Eichler–Deuring `p / 12` vertex-count bounds and $\Theta(p)$ growth, Abelian free-transitive group-action MITM $O(\sqrt{|X|})$ balance and cardinality identity ($|X| \sim \sqrt{p} \implies \sqrt{|X|} \sim p^{1/4}$ vs $|X| \sim p \implies \sqrt{|X|} \sim p^{1/2}$), Ramanujan `3`-regular mixing bound ($|\lambda_2|^2 \le 8$, spectral gap $3 - 2\sqrt{2} > 0$), exact closed-cycle endomorphism rank-invariance on prime-order $\langle G \rangle$ (every cyclic group endomorphism is scalar multiplication $[\lambda]$ and contributes `0` new $\bmod N$ rank; $\det \equiv 0 \pmod N$), and the exact $p^{1/4}$ vs $p^{1/2}$ cardinality separation theorem!

## 6. Invalidating & Censoring Conditions
- Any Eichler–Deuring vertex-count mismatch, any `deg(v) != 3` vertex, any $\Phi_2(u, v) \ne 0$ edge, or any Ramanujan violation $|\lambda_2| > 2\sqrt{2} + 10^{-6}$ invalidates Panel 1.
- Any `CSIDH` commutativity failure, any vectorization failing `[e_rec] * E_0 == E_target`, or any ordinary cycle point failing curve membership, homomorphism, or $\psi(R) == [\lambda]R$ invalidates Panel 2.
- Any Panel 3 solve failing exact verification (`[e_rec]*E_0 == E_target`, exact $\Phi_2$-chain, or `[k_rec]G == Q`) invalidates Panel 3.
- Any `sorry`, custom axiom, or `native_decide` invalidates the Lean 4 formalization.
