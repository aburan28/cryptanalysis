# Protocol: Wave 48B — Prime-Field `E(F_p)` Elliptic Yang–Baxter / Baxter `T-Q` (`IDEA-102`), Forman Discrete Morse Collapsing (`IDEA-073`), and Garland HDX / Miller-Coboundary Expansion (`IDEA-164`)

- **Study ID:** `PRIME-YANG-BAXTER-MORSE-HDX-20261225`
- **Status:** Frozen prior to implementation and measurement (Commit 1).
- **Scope:** Public synthetic prime-order `E(F_p)` and Jacobi-intersection `E_k(F_p)[N]` curves (`7..18b`). Zero claims on real cryptographic targets (e.g., `ECCp-131`, `P-256`, `secp256k1`). All empirical numbers carry `[pcc:unverified]`.

## 1. Research Questions

1. **Q1 (Panel 1 — Elliptic Yang–Baxter `R(u)` & Baxter `T-Q`, `IDEA-102`):**
   On Jacobi-intersection elliptic curves $E_k(\mathbb{F}_p): s^2 + c^2 = 1,\; k^2 s^2 + d^2 = 1$ with $p \equiv 3 \pmod 4$ and prime-order subgroup $G = E_k(\mathbb{F}_p)[N]$ ($\#E_k(\mathbb{F}_p) = 8 N$, complete affine group law on $G$):
   - Does the exact $4 \times 4$ Baxter 8-vertex $R$-matrix
     $$a(u) = \mathrm{sn}(u+\eta),\; b(u) = \mathrm{sn}(u),\; c(u) = \mathrm{sn}(\eta),\; d(u) = k\,\mathrm{sn}(\eta)\,\mathrm{sn}(u)\,\mathrm{sn}(u+\eta)$$
     satisfy the exact Yang–Baxter equation $R_{12}(u-v)R_{13}(u)R_{23}(v) = R_{23}(v)R_{13}(u)R_{12}(u-v)$ across $\ge 1{,}000$ curve-point triples (`100%` exact $\mathbb{F}_p$ matrix equality) and exact transfer-matrix commutativity $[T(u), T(v)] = 0$ for spin-chain lengths $L \in \{2, 3, 4, 5\}$?
   - Does the exact Baxter $T$-$Q$ difference equation $\Lambda(u)\,Q(u) = a(u)^L\,Q(u - P) + b(u)^L\,Q(u + P)$ admit a unique (nullity 1) exact $\mathbb{F}_p$-eigenfunction $Q([m]P)$ that recovers $k$ on `100%` of small positive-control instances ($N \in \{13, 19, 29, 31\}$), while forcing minimal shift-$S_P$ Krylov subspace dimension $\Theta(N)$ ($\ge N - 1$) across `10..18b` (`N` up to `32,687`), losing $\ge \Omega(\sqrt{N})$ to matched `W = 16` cycle-free Pollard rho?

2. **Q2 (Panel 2 — Forman Discrete Morse Collapsing of `3`-Uniform Semaev Relation Complexes, `IDEA-073`):**
   On prime-order Weierstrass curves $E(\mathbb{F}_p)$ (`12b, 14b, 16b, 18b`) with $x$-distinct factor base $F$ ($|F| = B \approx 1.63\sqrt{N}$) plus target $Q$:
   - Does exact acyclic Forman discrete Morse collapsing of the `2`-dimensional `3`-point relation simplicial complex $K(F)$ preserve the exact Euler characteristic $c_0 - c_1 + c_2 = f_0 - f_1 + f_2$ and $\mathbb{Z}/N\mathbb{Z}$ homology Morse inequalities $c_k \ge \beta_k$, collapse $> 95\%$ of simplices on the planted triangulated chordal positive control $K_{\mathrm{chordal}}$ down to $O(1)$ critical cells, yet match the degree/density-matched random `3`-uniform hypergraph null $K_{\mathrm{rand}}$ (`|Z| < 2`) on $K(F)$?
   - Does Forman Morse collapsing yield any `GF(N)` relation-matrix rank preservation or end-to-end speedup over `2`-core `col_G`-pivot extraction or matched `W = 16` cycle-free Pollard rho? `[pcc:unverified]`

3. **Q3 (Panel 3 — Garland HDX Vertex-Link Expansion & Miller-Coboundary Operator, `IDEA-164`):**
   On the same `12..18b` prime-order curves $E(\mathbb{F}_p)$:
   - What is the exact maximum degree $\Delta(\mathrm{Lk}(v))$ and normalized second eigenvalue $\lambda_2(\mathrm{Lk}(v))$ of every vertex link $\mathrm{Lk}(v)$ in $K(F)$ relative to Garland's $\lambda_2(\mathrm{Lk}(v)) < 1/2$ local-to-global HDX condition?
   - Does the `1`-skeleton $K^{(1)}(F)$ exhibit any spectral gap or Cheeger conductance anomaly relative to the matched random `3`-hypergraph null $K_{\mathrm{rand}}^{(1)}$ (`|Z| < 2`) while our spectral detector cleanly flags a planted `2`-cluster non-expander positive control ($\lambda_2 > 0.90$)?
   - Does the exact Miller-line `1`-cochain $c_R(u, v) = \ell_{P_u, P_v}(R) \in \mathbb{F}_p^*$ satisfy exact collinearity invariance on `100%` of `3`-relations, exact $\delta^1 \circ \delta^0 = 0$ on discrete-log `1`-cocycles, and zero non-random rank collapse or cosystolic shortcut in the Miller-weighted `2`-coboundary operator $\delta^1_M$ (`|Z| < 2` vs random $\mathbb{F}_p^*$ weights)?

4. **Q4 (Panel 4 — Zero-Dependency Core Lean 4 Formalization):**
   Does `lean/YangBaxterMorseHdx.lean` compile cleanly under `leanprover/lean4:v4.34.1` with $\ge 30$ kernel-checked theorems, `0 sorry`, zero external dependencies, and standard axioms only, formalizing:
   - Yang–Baxter braid/transfer commutativity and cyclic shift-orbit periodicity $S^N = \mathrm{id}$ (irreducibility of $\Phi_N$ forcing $\dim \ge N - 1$ for non-constant functions when $\Phi_N$ is irreducible over $\mathbb{F}_p$),
   - Exact Forman discrete Morse pairing invariance $c_0 - c_1 + c_2 = f_0 - f_1 + f_2$, Morse inequalities $c_k \ge \beta_k$, and the relation-rank ceiling $\mathrm{rank}(\partial_2) \le f_2$,
   - Exact coboundary identity $\delta^1 \circ \delta^0 = 0$, triviality of exact principal-divisor / group-homomorphism `1`-cocycles in $H^2$, and the degree-2 link obstruction bound $\Delta(\mathrm{Lk}(v)) \le 2$ for $x$-distinct elliptic-curve `3`-relations?

## 2. Exact Experimental Arms & Controls

### Panel 1 (`IDEA-102`)
- **Curves:** 4 positive-control curves (`N in {13, 19, 29, 31}`) and 5 main-ladder curves (`10b..18b`, `N in {131, 509, 2039, 8167, 32687}`) frozen in `SEEDS.json`.
- **Exact algebraic checks:**
  1. `250` random curve-point triples `(u, v, eta)` per main curve (`1,250` total, plus `1,000` on positive controls = `2,250` triples) verifying exact $8 \times 8$ $\mathbb{F}_p$ equality $R_{12}(u-v)R_{13}(u)R_{23}(v) = R_{23}(v)R_{13}(u)R_{12}(u-v)$.
  2. `16` random pairs `(u, v)` per `(curve, L)` for `L in {2, 3, 4, 5}` verifying exact $2^L \times 2^L$ $\mathbb{F}_p$ commutativity $[T(u), T(v)] = 0$.
  3. Exact $L = 2$ Bell-sector Baxter $T$-$Q$ cyclic tridiagonal solve over $\mathbb{F}_p$ (`rank == N - 1`, `nullity == 1`, zero residual at all $N$ orbit points).
  4. Positive-control ECDLP recovery on `N in {13, 19, 29, 31}` (`70` planted targets $Q_{\mathrm{target}} = [k]P$) using the $N$-point $T$-$Q$ eigensystem $(\Lambda_0, \Lambda_1, \mathrm{sn})$.
  5. Exact minimal Krylov subspace dimension of $Q([m]P)$, $\Lambda_0([m]P)$, $\mathrm{sn}([m]P)$, and $\mathrm{Tr}(T_L([m]P))$ ($L \in \{2,3,4,5\}$): computed via exact Berlekamp–Massey over $\mathbb{F}_p$ for `N <= 2039` (`10b..14b` + all positive controls) and via certified $\Phi_N$-irreducibility ($\mathrm{ord}_N(p) = N - 1$) + exact orbit sum check for `16b, 18b` (`N = 8167, 32687`), cross-checked by exact BM parity on `12b, 14b`!
  6. Matched `W = 16` cycle-free Pollard rho (`24` trials per curve) on the identical subgroup $G = E_k(\mathbb{F}_p)[N]$ measuring exact group-op ratio $\mathrm{KrylovDim} / \mathrm{MeanRhoOps}$.

### Panel 2 (`IDEA-073`)
- **Curves:** 4 prime-order Weierstrass curves (`12b..18b`) frozen in `SEEDS.json`, each with $x$-distinct factor base $F$ of size $B \approx 1.63\sqrt{N}$ plus planted target $Q = [k^*]G$.
- **Three arms per curve:**
  1. `ec_semaev`: Exact `3`-point Semaev relation complex $K(F \cup \{Q\})$ enumerating all distinct unordered triples $\{i, j, k\}$ satisfying $P_i \pm P_j \pm P_k = \mathcal{O}$ in exact $O(B^2)$ hash-indexed pair sums.
  2. `random_3hypergraph_null`: `16` independent density-matched Erdős–Rényi random `3`-uniform hypergraphs $K_{\mathrm{rand}}$ on the exact same vertex count $f_0 = B+1$ and exact same triangle count $f_2$.
  3. `planted_chordal_ctrl`: Exact triangulated shellable fan/strip complex $K_{\mathrm{chordal}}$ on the exact same $(f_0, f_2)$ (positive control verifying that Forman Morse collapses $> 95\%$ of simplices down to $O(1)$ critical cells).
- **Measurements:**
  - Exact simplex counts $(f_0, f_1, f_2)$, Forman critical counts $(c_0, c_1, c_2)$, exact Euler invariance check $(c_0 - c_1 + c_2 == f_0 - f_1 + f_2)$, exact acyclicity verification of the Forman gradient vector field, collapse ratio $1 - |M(K)|/|K|$, exact $Z$-score vs `random_3hypergraph_null`.
  - Exact $\mathbb{Z}/N\mathbb{Z}$ homology Betti numbers $(\beta_0, \beta_1, \beta_2)$ and exact Morse inequality verification $c_k \ge \beta_k$ (`12b, 14b`).
  - Exact `GF(N)` group-relation matrix rank before reduction, after `2`-core `col_G`-pivot pruning, and after Forman free-edge deletion (demonstrating why free-edge deletion drops algebraic rank while `2`-core preserves exact ECDLP solvability), exact end-to-end scalar recovery `[k]G == Q` on `12b, 14b`, and end-to-end group-op cost vs matched `W = 16` cycle-free Pollard rho (`24` trials per curve).

### Panel 3 (`IDEA-164`)
- **Curves:** Same 4 prime-order Weierstrass curves (`12b..18b`) frozen in `SEEDS.json`.
- **Three spectral/coboundary arms per curve:**
  1. `ec_semaev`: Exact vertex-link graphs $\mathrm{Lk}(v)$ for every active vertex $v \in V(K(F))$ (checking $\Delta(\mathrm{Lk}(v)) \le 2$ and exact normalized $\lambda_2(\mathrm{Lk}(v))$ against Garland's `< 0.5` threshold), exact `1`-skeleton normalized second eigenvalue $\lambda_2(K^{(1)})$ and Fiedler Cheeger conductance $h_0(K^{(1)})$ via `160`-step orthogonalized power iteration.
  2. `random_3hypergraph_null`: `16` matched random `3`-hypergraphs computing $\Delta(\mathrm{Lk}(v))$, $\lambda_2(\mathrm{Lk}(v))$, $\lambda_2(K_{\mathrm{rand}}^{(1)})$, and $h_0(K_{\mathrm{rand}}^{(1)})$ for exact $Z$-scores.
  3. `planted_2cluster_ctrl`: Positive-control non-expander `3`-hypergraph on the same $(f_0, f_2)$ with `95%` intra-cluster and `5%` inter-cluster triangles across a balanced bipartition (verifying our spectral/Cheeger detector cleanly flags $\lambda_2 > 0.90$ and small $h_0 < 0.10$).
- **Exact Miller-function `1`-cochain & `2`-coboundary audit:**
  - Fix auxiliary base point $R \in E(\mathbb{F}_p) \setminus (F \cup -F \cup \{Q, -Q, \mathcal{O}\})$.
  - Evaluate exact Miller chord-line function $\ell_{\epsilon_u P_u, \epsilon_v P_v}(R) \in \mathbb{F}_p^*$ on every edge of every `3`-relation and verify `100%` exact collinearity invariance $\ell_{P_i, P_j}(R) = \ell_{P_j, P_k}(R) = \ell_{P_k, P_i}(R)$.
  - Verify `100%` exact $\delta^1(\delta^0 k) \equiv 0 \pmod N$ for the discrete-log `1`-cocycle $\omega(u, v) = k_u - k_v \pmod N$ across all `2`-simplices.
  - Assemble the exact `2`-coboundary matrix $\delta^1 : C^1(K, \mathbb{F}_p) \to C^2(K, \mathbb{F}_p)$ and its Miller-weighted counterpart $\delta^1_M$ (weighting edge incidences by exact Miller ratios $g_{P_u, P_v}(R) \in \mathbb{F}_p^*$), comparing exact $\mathbb{F}_p$-rank and cosystolic norm against `16` random $\mathbb{F}_p^*$-weighted nulls (`12b, 14b` exact rank; `12..18b` exact collinearity + cocycle checks).

## 3. Falsification Criteria & Stopping Rules

- **Falsifier (`FALSIFIER-SUB-RHO-SHORTCUT`):** Any one of the following triggers falsification of the generic-group obstruction hypothesis:
  1. **Panel 1 (`IDEA-102`):** On any main-ladder curve (`10..18b`), the exact Baxter $Q$-eigenfunction $Q([m]P)$ or transfer-matrix observable $\Lambda_0([m]P), \mathrm{Tr}(T_L([m]P))$ exhibits minimal shift-$S_P$ Krylov dimension $< 0.5 N$ or beats matched `W = 16` Pollard rho in total group/field operations.
  2. **Panel 2 (`IDEA-073`):** On any `12..18b` curve, Forman discrete Morse collapsing deviates from matched random `3`-hypergraphs by $|Z| \ge 3.0$ across $\ge 3/4$ curves with strictly improved `GF(N)` relation-matrix reduction, OR total end-to-end Morse-assisted index-calculus work beats matched `W = 16` Pollard rho at `16b` or `18b` `[pcc:unverified]`.
  3. **Panel 3 (`IDEA-164`):** Any prime-order curve satisfies Garland's HDX criterion $\max_v \lambda_2(\mathrm{Lk}(v)) < 0.5$, OR `1`-skeleton $\lambda_2(K^{(1)})$ / Cheeger conductance $h_0$ / Miller-weighted $\delta^1_M$ rank deviates from matched random null by $|Z| \ge 3.0$ across $\ge 3/4$ curves in a direction yielding a cosystolic or cluster shortcut.
- **Invalidation rules (any failure voids the run):**
  - Any Yang–Baxter mismatch (`!= 100%`), transfer-matrix non-commutativity, nonzero Baxter $T$-$Q$ residual, or missed positive-control $k$ recovery.
  - Any Forman Euler-characteristic mismatch, gradient cycle, Morse inequality violation, or planted-chordal collapse ratio $< 0.95$.
  - Any vertex with $\Delta(\mathrm{Lk}(v)) > 2$ on an $x$-distinct `3`-relation complex, any failed Miller collinearity or $\delta^1 \circ \delta^0 = 0$ check, or planted `2`-cluster positive control with $\lambda_2 \le 0.90$.
  - Any Lean `sorry`, non-standard axiom, Rust clippy warning, `benchrec` wall time $\ge 45\,\text{s}$, or `otto audit --reverify` failure.
