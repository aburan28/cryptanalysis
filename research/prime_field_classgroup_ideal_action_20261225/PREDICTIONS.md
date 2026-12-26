# Pre-Registered Predictions (`PRIME-CLASSGROUP-IDEAL-ACTION-20261225`)

Registered in Commit 1 prior to any Rust or Lean implementation or measurement. Every numerical claim or range is tagged `[pcc:unverified]`.

## Panel 1 — Positive Control: Live $L_\Delta(1/2)$ Index Calculus in $\mathrm{Cl}(\Delta)$ (`16..28b`)

- **P1.1 (Exact Group Laws & Certified Class Numbers):** All `16` fundamental discriminants (`16..28b`, $\Delta = -p$, $p \equiv 3 \pmod 4$) pass `100%` of Gauss composition identity, inverse, commutativity, associativity (`512/512` triples), and generator-order checks matching exhaustive reduced-form counts $h(\Delta)$ `[pcc:unverified]`.
- **P1.2 (100% Verified $\mathrm{Cl}(\Delta)$ Index-Calculus Solves):** All harvested $B$-smooth relations verify $\mathrm{reduce}(\prod \mathfrak{p}_\ell^{s_\ell v_\ell}) == (a, b, c)$ with `0` mismatches, all factor-base logarithms verify $G^{\log_G(\mathfrak{p}_j)} == \mathfrak{p}_j$, and `32/32` target DLPs $G^k = H$ verify exact recovery `[pcc:unverified]`.
- **P1.3 (Subexponential Scaling `< 0.50` vs Matched $\mathrm{Cl}(\Delta)$ Pollard $\rho$):** The OLS log-log scaling exponent of live $\mathrm{Cl}(\Delta)$ index-calculus total group operations vs $h(\Delta)$ across `16..28b` is strictly `< 0.50` (predicted in `[0.22, 0.45]`), strictly below matched $W = 16$ $\mathrm{Cl}(\Delta)$ Pollard $\rho$ (predicted in `[0.45, 0.55]`), with index calculus directly outperforming Pollard $\rho$ in group operations on the `24..28b` discriminants `[pcc:unverified]`.

## Panel 2 — Three $\mathrm{Cl}(\mathcal{O}) \leftrightarrow E(\mathbb{F}_p)$ Transfer Bridges

- **P2.1 (B1 — Complete Frobenius-Ideal Scalar Collapse):** Across all `32` prime-order curves (`12..20b`, both $v = 1$ and $v > 1$), `10,240/10,240` (`100.0%`) points satisfy $\pi(P) = P$, `40,960/40,960` (`100.0%`) $\mathbb{Z}[\pi]$ evaluations satisfy $(a + b\pi)(P) = [a + b \bmod N] P$ with `0` non-scalar deviations, and `100.0%` of non-maximal order generators $\omega = (\pi - r)/d$ ($d \mid v$) collapse to pure scalars `[(1-r)d^{-1} mod N]` `[pcc:unverified]`.
- **P2.2 (B2 — Exact Isogeny Equivariance & Zero Coordinate/Relation Excess):** Across all `24` prime-order curves (`12..18b`), `100.0%` of Kohel–Vélu $\ell$-isogeny walk steps ($\ell \in \{3, 5, 7, 11\}$) satisfy exact equivariance $Q_{\mathfrak{a}} == [k] P_{\mathfrak{a}}$ and exact dual-isogeny norm composition $\hat{\phi}_{\mathfrak{a}}(\phi_{\mathfrak{a}}(P)) == [\mathrm{N}(\mathfrak{a})] P$; binned mutual information $I(x(Q_{\mathfrak{a}}); k)$ stays within `|Z| < 3.0` of the matched permutation null across the orbit; transported factor bases yield exact ratio `1.000000` (`0` excess) on `3`-point relations `[pcc:unverified]`.
- **P2.3 (B2 — Class-Group Loop Eigenvalue $k$-Independence):** On `24/24` curves, non-backtracking BFS in $\mathrm{Ell}_{\mathcal{O}}(\mathbb{F}_p)$ finds a genuine nontrivial closed $\mathrm{Cl}(\mathcal{O})$-relation loop $\phi_{\text{loop}}: E \to E$, and across all `4` independent targets per curve (`96/96` evaluations), $\phi_{\text{loop}}(Q_r) == [c_{\text{loop}}] Q_r$ with the **exact same $k$-independent scalar** $c_{\text{loop}} \bmod N$ (`0.000000` bits leaked about $k$) `[pcc:unverified]`.
- **P2.4 (B3 — Smooth-Norm Search Hits $\Omega(N)$ / $\Omega(\sqrt{N})$ Barrier vs Pollard $\rho$):** Across `96/96` arbitrary `12..18b` ECDLP targets (`100%` verified across all three arms) and `24/24` planted smooth-$k$ sanity checks `[pcc:unverified]`:
  - `smooth_single_blind` exhibits OLS log-log slope in `[0.90, 1.10]` ($\Omega(N)$ barrier) and loses decisively to `pollard_rho_w16` on every bit length `[pcc:unverified]`.
  - `smooth_mitm` exhibits OLS log-log slope in `[0.45, 0.58]` ($\Omega(\sqrt{N})$ birthday floor), with step count $\ge 1.5\sqrt{N}$ and `ops30` strictly worse than `pollard_rho_w16` (slope in `[0.45, 0.56]`, `S_rho` in `[1.1, 1.9]`) across `12..18b` `[pcc:unverified]`.

## Panel 3 — Core Lean 4 Formalization

- **P3.1 (Clean Zero-Dep Certification):** `lean/ClassGroupIdealTransfer.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 5 s` with `>= 35` proved theorems, `0 sorry`, `0` custom axioms, `0 native_decide`, and standard axioms only (`[propext, Quot.sound]` or subset thereof) `[pcc:unverified]`.

## Falsification Criterion

The negative transfer hypothesis is **falsified** if ANY of the following occurs on verified, scalar-blind arbitrary prime-order $E(\mathbb{F}_p)$ instances `[pcc:unverified]`:
1. A non-scalar $\mathcal{O}$-action on $E(\mathbb{F}_p)$ is observed (`!= [a+b mod N]P`) in (B1).
2. A closed $\mathrm{Cl}(\mathcal{O})$-relation loop eigenvalue $c_{\text{loop}}$ varies with $k$, or `Ell_O(F_p)` coordinate-transfer MI exceeds permutation null by `|Z| >= 4.0` consistently across curves, or transported factor-base `3`-point relation yield exceeds `1.000000` in (B2).
3. Either smooth-norm principal-ideal solver (`smooth_single_blind` or `smooth_mitm`) achieves an OLS log-log scaling exponent strictly `< 0.45` (upper `95%` CI `< 0.45`) or beats matched $W = 16$ Pollard $\rho$ in `ops30` at `16..18b` in (B3) `[pcc:unverified]`.
