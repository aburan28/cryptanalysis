# Study Protocol: Frey–Lange Trace-Zero Varieties `G_3(E)` & `G_5(E)` vs Prime-Order `E(F_p)` Orthogonality (`PRIME-TRACE-ZERO-VARIETY-G3-G5-ORTHOGONALITY-20261225`)

- **Study ID:** `PRIME-TRACE-ZERO-VARIETY-G3-G5-ORTHOGONALITY-20261225`
- **Spec ID:** `EXP-PTZV-001`
- **Wave:** `Wave 73B`
- **Status:** Preregistered (frozen before implementation and measurement) `[pcc:unverified]`
- **Repository / Branch:** `isogeny-labs/cryptanalysis` / `research/prime-trace-zero-variety-g3-g5-orthogonality-20261225`

## 1. Scientific Question

For an ordinary elliptic curve $E / \mathbb{F}_p$ ($p > 5$) with prime order $N = \#E(\mathbb{F}_p) = p + 1 - t$ ($N > 5$), the **Frey–Lange trace-zero variety** over the degree-$n$ extension $\mathbb{F}_{p^n}$ ($n \in \{3, 5\}$) is the $(n - 1)$-dimensional Abelian subvariety
$$G_n(E) = \ker\!\left(\mathrm{Tr}_{\mathbb{F}_{p^n}/\mathbb{F}_p} : E(\mathbb{F}_{p^n}) \to E(\mathbb{F}_p)\right), \qquad \mathrm{Tr}_n(P) = \sum_{i=0}^{n-1} \phi^i(P),$$
where $\phi(x, y) = (x^p, y^p)$ is the $p$-power Frobenius endomorphism. On $G_n(E)$ ($\#G_n(E) \approx p^{n-1}$):
- For $n = 3$, $G_3(E)$ is a 2-dimensional Abelian variety of order $\approx p^2$ with compact coordinate representation and genuine Diem–Scholten / Gaudry $\mathbb{F}_p$-linear factor bases of size $\approx p$ yielding Semaev $S_3$ Weil-restriction relations `[pcc:unverified]`.
- For $n = 5$, $G_5(E)$ is a 4-dimensional Abelian variety of order $\approx p^4$ where Gaudry–Thomé–Thériault–Diem (GTTD) Weil-restriction index calculus achieves $\tilde{O}(p^{2 - 2/4}) = \tilde{O}(p^{3/2})$ (and plain Gaudry achieves $\tilde{O}(p^{8/5})$), strictly beating generic Pollard rho $O(p^2)$ on $G_5(E)$ `[pcc:unverified]`.

**Core Question:** Can base-changing a prime-order $E(\mathbb{F}_p)$ discrete logarithm instance $(G, Q = [k]G)$ into $E(\mathbb{F}_{p^3})$ or $E(\mathbb{F}_{p^5})$ transfer any discrete-logarithm signal onto $G_3(E)$ or $G_5(E)$ — OR exploit $G_3(E)$ / $G_5(E)$ trace-zero Weil-restriction relations to break the $O(p^{1/2})$ barrier on $E(\mathbb{F}_p)$ `[pcc:unverified]`?

## 2. Exact Mathematical Framework

Let $\alpha, \bar{\alpha}$ be the roots of the Frobenius characteristic polynomial $X^2 - t X + p = 0$, so $\alpha + \bar{\alpha} = t$, $\alpha\bar{\alpha} = p$, and $N = \#E(\mathbb{F}_p) = (1 - \alpha)(1 - \bar{\alpha}) = p + 1 - t$.

1. **Exact Trace-Zero Order Factorizations:**
   - For $n = 3$: $t_3 = t^3 - 3pt$, $\#E(\mathbb{F}_{p^3}) = p^3 + 1 - t_3 = N \cdot \#G_3(E)$, where
     $$\#G_3(E) = p^2 + pt - p + t^2 + t + 1.$$
   - For $n = 5$: $t_5 = t^5 - 5pt^3 + 5p^2 t$, $\#E(\mathbb{F}_{p^5}) = p^5 + 1 - t_5 = N \cdot \#G_5(E)$, where
     $$\#G_5(E) = p^4 + p^3 t - p^3 + p^2 t^2 - 2p^2 t + p^2 + p t^3 - 3p t^2 - 2p t - p + t^4 + t^3 + t^2 + t + 1.$$

2. **Universal Cyclotomic Congruence & Coprimality:**
   Substituting $t = p + 1 - N$ into $\#G_n(E)$ yields exact polynomial identities over $\mathbb{Z}$:
   $$\#G_3(E) = 3(p^2 + p + 1) + N(N - 3p - 3) \equiv 3\,\Phi_3(p) \pmod{N},$$
   $$\#G_5(E) \equiv 5\,\Phi_5(p) = 5(p^4 + p^3 + p^2 + p + 1) \pmod{N}.$$
   - In the special case $p \equiv 1 \pmod N$, $\Phi_n(p) \equiv n \pmod N$, giving $\#G_3(E) \equiv 9 \pmod N$ and $\#G_5(E) \equiv 25 \pmod N$.
   - For **every** prime $N > 5$, $\gcd(N, \#G_n(E)) = \gcd(N, \Phi_n(p))$: thus $\gcd(N, \#G_n(E)) = 1$ holds for every prime-order curve whose MOV embedding degree satisfies $k(E, N) \ne n$ (i.e. $N \nmid \Phi_n(p)$), forcing $\mathrm{Hom}_{\mathbb{Z}}(E(\mathbb{F}_p), G_n(E)) = \{0\}$ unconditionally.
   - **Even when $k(E, N) \in \{3, 5\}$** ($N \mid \Phi_n(p)$), the intersection $E(\mathbb{F}_p) \cap G_n(E) \subseteq E(\mathbb{F}_p)[n] = \{\mathcal{O}\}$ is STILL trivial, the trace-zero projection $\pi_{G_n}(P) = [n]P - \mathrm{Tr}_n(P)$ STILL annihilates $E(\mathbb{F}_p)$ identically, every Frobenius-equivariant homomorphism $\mathrm{Hom}_{\langle\phi\rangle}(E(\mathbb{F}_p), G_n(E)) = \{0\}$ STILL vanishes, and every mixed linear relation decouples orthogonally.

3. **Diem–Scholten Exact $\psi_3$ Parameterization of the $G_3(E)$ Linear Factor Base:**
   For $p \equiv 1 \pmod 3$ and $\mathbb{F}_{p^3} = \mathbb{F}_p[u]/(u^3 - c)$ ($c$ a cubic non-residue, $\zeta = c^{(p-1)/3}$), any point $P \in G_3(E) \setminus E(\mathbb{F}_p)$ satisfies $P + \phi(P) + \phi^2(P) = \mathcal{O}$ and therefore $S_3(x(P), x(P)^p, x(P)^{p^2}) = 0$. Restricting to the 2-dimensional $\mathbb{F}_p$-linear subspace $V = \{a_0 + a_1 u : a_0, a_1 \in \mathbb{F}_p\}$ ($a_2 = 0$) collapses the elementary symmetric polynomials of $(x, x^p, x^{p^2})$ to $e_1 = 3a_0$, $e_2 = 3a_0^2$, $e_3 = a_0^3 + c a_1^3 \in \mathbb{F}_p$, reducing $S_3(x, x^p, x^{p^2}) = 0$ to the exact closed-form cubic equation over $\mathbb{F}_p$:
   $$12 c a_0 a_1^3 = -(3 a_0^4 + 6 a a_0^2 + 12 b a_0 - a^2) = -\psi_3(a_0).$$
   This constructs the entire Diem–Scholten linear factor base $\mathcal{F}_{G_3} = \{P \in G_3(E) : x_2(P) = 0\}$ in exact $O(p)$ time and enables direct verification of genuine non-trivial $S_3$ Weil-restriction relations $P_1 + P_2 + P_3 = \mathcal{O}$ inside $G_3(E)$ `[pcc:unverified]`.

## 3. Experimental Design (3 Panels, Zero-Dep Rust + Zero-Dep Core Lean 4)

All curve selection, point sampling, target scalars, and walk parameters are driven solely by `SEEDS.json` via deterministic `splitmix64-v1` streams.

### Panel 1 — Positive Control: Exact `F_{p^3}` & `F_{p^5}` Construction, Trace Projection, & `G_3(E)` Diem–Scholten `S_3` Relations (`10..18b`)
- **Curves:** `12` prime-order curves (`10, 10, 12, 12, 14, 14, 15, 15, 16, 16, 18, 18` bits) with $p \equiv 1 \pmod{15}$ so $\mathbb{F}_{p^3} = \mathbb{F}_p[u]/(u^3 - c)$ and $\mathbb{F}_{p^5} = \mathbb{F}_p[w]/(w^5 - d)$ are exact binomial extensions.
- **Checks per curve:**
  1. Verify `#E(F_{p^3}) == #E(F_p) * #G_3(E)` and `#E(F_{p^5}) == #E(F_p) * #G_5(E)` in exact `u128`.
  2. Sample `250` random points $P \in E(\mathbb{F}_{p^3})$ (`3,000` total) and `100` random points $P \in E(\mathbb{F}_{p^5})$ (`1,200` total): verify $\mathrm{Tr}_n(P) \in E(\mathbb{F}_p)$, $[N]\mathrm{Tr}_n(P) = \mathcal{O}$, $Q = [n]P - \mathrm{Tr}_n(P)$ satisfies $\mathrm{Tr}_n(Q) = \mathcal{O}$, and $[\#G_n(E)]Q = \mathcal{O}$.
  3. Construct the exact $\psi_3$ Diem–Scholten factor base $\mathcal{F}_{G_3}$ (`x_2(P) = 0`), verify `100.0%` $\mathrm{Tr}_3(P) = \mathcal{O}$ membership, and scan pairs (capped at `100 x 600` per curve) to collect and verify genuine non-trivial `S_3` relations $P_1 + P_2 + P_3 = \mathcal{O}$ with $P_i \in \mathcal{F}_{G_3}$, distinct Frobenius orbits, $\mathrm{Tr}_3(P_i) = \mathcal{O}$, and $S_3(x_1, x_2, x_3) = 0$ in $\mathbb{F}_{p^3}$.
  4. Audit the exact `n = 5` Diem–Scholten / GTTD Weil-restriction balancing on $G_5(E)$: confirm GTTD exponent `1.50` ($\tilde{O}(p^{3/2})$) and plain Gaudry `1.60` ($\tilde{O}(p^{8/5})$) strictly beat $G_5(E)$ Pollard rho (`2.00`, $O(p^2)$) across all `12` curves while remaining strictly worse than native $E(\mathbb{F}_p)$ Pollard rho (`0.50`, $O(p^{1/2})$).

### Panel 2 — Exact Frobenius Eigenspace Orthogonality & Coprime `Hom`-Vanishing Audit (`24` Cold Prime-Order Curves `12..20b`)
- **Curves:** `24` cold prime-order curves (`3` each at `12, 13, 14, 15, 16, 17, 18, 20` bits; unrestricted $p \bmod 15$, supporting both binomial extensions $u^3 - c, w^5 - d$ and general irreducible trinomial extensions $u^3 - c_1 u - c_0, w^5 - d_1 w - d_0$ verified by Rabin's irreducibility test).
- **Checks per curve:**
  1. **Trace-Projection Annihilation:** Across `200` points in $E(\mathbb{F}_p) \subset E(\mathbb{F}_{p^3})$ (`4,800` total) and `100` points in $E(\mathbb{F}_p) \subset E(\mathbb{F}_{p^5})$ (`2,400` total), verify $\phi(P) = P$, $\mathrm{Tr}_n(P) = [n]P$, and $\pi_{G_n}(P) = [n]P - \mathrm{Tr}_n(P) = \mathcal{O}$.
  2. **Universal Cyclotomic Congruence & Coprimality:** Verify `#G_3(E) mod N == 3*Phi_3(p) mod N`, `#G_5(E) mod N == 5*Phi_5(p) mod N`, $\gcd(N, \#G_3(E)) = 1$, and $\gcd(N, \#G_5(E)) = 1$.
  3. **Base-Change Mixing Null:** Across `100` trials/curve (`2,400` total) of arity `4` mixed combinations $P_i' = [k_i]G + T_i$ ($T_i \in G_3(E)$): verify $\mathrm{Tr}_3([k]G + T) = [3k]G$, verify `0` pure-$G_3$ relations induce a non-trivial $E(\mathbb{F}_p)$ relation, and verify `100.0%` of full $E(\mathbb{F}_{p^3})$ relations decouple orthogonally into $\sum c_i [k_i]G = \mathcal{O}$ AND $\sum c_i T_i = \mathcal{O}$.

### Panel 3 — Live Cold Shootout: Native `E(F_p)` vs Base-Changed `E(F_p) \subset E(F_{p^3})` vs `G_3(E)` `W = 16` Pollard Rho
- **Part 3A (`16` cold curves `12..20b`, `4` targets/curve = `64` solves per arm, `128` verified solves):** Run matched deterministic `W = 16` Brent-cycle Pollard rho (`100%` `[k_rec]G == Q`) on native $E(\mathbb{F}_p)$ and on the exact same curves/targets/walks embedded in $E(\mathbb{F}_{p^3})$. Compare `group_ops`, exact `fp_muls`, `wall_ms`, and OLS scaling exponent $\alpha$ vs $\log_2 N$.
- **Part 3B (`10` curves `8..12b` primes where `#G_3(E)` has a prime subgroup $r_3 \ge 0.25\,\#G_3(E)$, `4` targets/curve = `40` verified solves):** Run live `W = 16` Pollard rho directly inside $G_3(E)$ (verifying $\mathrm{Tr}_3 = \mathcal{O}$ and `[k_rec]P_G3 == Q_G3` on `40/40` solves) and fit OLS scaling of `group_ops` vs $\log_2 p$ (expected $\approx 1.00$) and vs $\log_2 r_3$ (expected $\approx 0.50$).

### Formal Verification — Zero-Dependency Core Lean 4 (`lean/TraceZeroVarietyG3G5Orthogonality.lean`)
- Target: `>= 65` constructive theorems in `leanprover/lean4:v4.34.1`, `0 sorry`, `0` custom axioms, `0 native_decide`, `lake build < 15 s`.

## 4. Invalidation & Hygiene Rules
- Clean-tree `python3 tools/benchrec.py` (`commit_dirty: false`, `wall_s < 20 s`).
- `#![forbid(unsafe_code)]`, zero external Cargo dependencies, `cargo clippy --all-targets -- -D warnings` with `0` warnings, `cargo test --release < 2 s`.
- `/home/adamburan/work/otto/bin/otto audit --reverify` exit `0` (`status: accept`) and `otto lint-prose REPORT.md` exit `0`.
- `REPORT.svg` and `REPORT.pdf` strictly `< 64 KiB` each.
- Every empirical metric/ratio/exponent/finding tagged `[pcc:unverified]`; zero `PCC-*` IDs minted.
- Delete `native/target/` and `lean/.lake/` prior to Commit 3 and pass `python3 tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).
