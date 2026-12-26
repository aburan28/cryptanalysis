# Preregistered Predictions: `PRIME-PLANE-QUARTIC-DIEM-COVER-20261225` (`EXP-PPQD-001`)

All predictions below are preregistered prior to implementation and execution, and all numeric predictions carry `[pcc:unverified]`.

## Predictions

- **P1 (Exact Smooth Ciani Construction & 3-Quotient Pushforward Linearity) [pcc:unverified]:**
  Across all `24` smooth Ciani plane quartics (`10..15b`), `100%` pass exact $\overline{\mathbb{F}}_p$-smoothness ($c_1 c_2 c_3 \neq 0$, $\Delta_{12}\Delta_{13}\Delta_{23} \neq 0$, $\det(M) \neq 0$, zero singular $\mathbb{F}_p$-points), `100%` of $C_4(\mathbb{F}_p)$ points map onto valid short-Weierstrass points of $E_1, E_2, E_3$, and `100%` of `6,144` tested splitting secant lines (`18,432` quotient checks) satisfy exact canonical pushforward linearity $\pi_i(P_1) + \pi_i(P_2) + \pi_i(P_3) + \pi_i(P_4) = O_{E_i}$.

- **P2 (Live Diem $O(p^{4/3})$ Positive Control Beats $\mathrm{Jac}(C_4)$ Pollard Rho $O(p^{3/2})$) [pcc:unverified]:**
  On $C_4(\mathbb{F}_p)$ at $|B_C| = \lfloor 3.5 \, p^{2/3} \rfloor$ across `10..15b`, Diem secant-line cost per relation scales with OLS log-log slope in `[0.55, 0.80]` (theory `2/3 = 0.667`), total relation-collection lines scale with OLS slope in `[1.20, 1.48]` (theory `4/3 = 1.333`), sparse Wiedemann LA ops scale with OLS slope in `[1.20, 1.48]` (theory `4/3 = 1.333`), and the ratio `(Diem total ops) / (Jac(C_4) rho sqrt(pi/2 * #Jac))` strictly decreases with $p$ (negative OLS slope in `[-0.30, -0.05]`, theory `-1/6 = -0.167`).

- **P3 (Zero Secant-Line Enrichment Over Random Quadratic Collision & Exact Involution Degeneracy) [pcc:unverified]:**
  Across all `20` curves (`10..14b`) for BOTH `x_smallest` and `c4_preimage_dense` factor bases, the pooled enrichment ratio $\hat{q} / q_0$ against the null quadratic collision probability $q_0 = \frac{1}{2} (|B_C| / \#C_4(\mathbb{F}_p))^2$ lies in `[0.85, 1.15]` (zero systematic enrichment over random), `x_smallest` suffers $\approx 50\%$ $\pi_1$-liftability loss relative to `c4_preimage_dense`, and degenerate involution-pair lines occur at the exact combinatorial rate $M_E / \binom{2 M_E}{2} = \frac{1}{2 M_E - 1}$ with `100%` collapsing to trivial $0 = 0 \pmod{r_1}$ relations.

- **P4 (Live $E_1(\mathbb{F}_p)$ Ciani 4-Relation Solver Loses to Cold $W=16$ Pollard Rho by Power Law $\Omega(p^{5/6})$) [pcc:unverified]:**
  Across `48/48` verified cold `E_1(F_p)` DLP solves (`10..13b`, `100%` `[k_rec]G == Q`), the non-Semaev Ciani plane-quartic solver exhibits total-op OLS log-log slope in `[1.10, 1.50]` (theory `4/3 = 1.333`) and relation-search-only OLS slope $\ge 1.00$ (free-LA $\Omega(p)$ floor), whereas matched cold $W=16$ Pollard rho exhibits OLS slope in `[0.40, 0.65]` (theory `0.500`). The Diem-to-rho ops ratio exceeds `10x` at `10b` and grows monotonically with $p$ (positive ratio OLS slope $\ge 0.65$, theory `5/6 = 0.833`).

- **P5 (Exact Semaev $S_4 = 0$ Subvariety Inclusion & 3-Quotient Coprime Orthogonality) [pcc:unverified]:**
  Across `20` curves (`10..14b`), `100%` of non-degenerate Ciani secant-line $4$-relations vanish identically on Semaev's $4$-variable summation polynomial $S_4(x_1, x_2, x_3, x_4) \equiv 0 \pmod{p}$ (while $> 99\%$ of random non-relation $4$-tuples give $S_4 \not\equiv 0 \pmod{p}$). On `100%` of tested points and curves, $\pi_1(P) + \pi_1(\iota_2(P)) = O_{E_1}$ and $\pi_1(P) + \pi_1(\iota_3(P)) = O_{E_1}$, and appending $E_2, E_3$ relations yields strictly `0` additional rank modulo $r_1$.

- **P6 (Formal Core Lean 4 Obstruction Proof) [pcc:unverified]:**
  `lean/PlaneQuarticDiemCover.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with $\ge 65$ constructive proved theorems, `0 sorry`, and `0` custom axioms, formalizing genus $g=3$, Ciani smoothness and $3$-quotient identities, Bézout $4$-point pushforward linearity, coprime $3$-quotient orthogonality, AM-GM Diem $\Omega(p^{4/3})$ vs $\mathrm{Jac}(C_4)$ $O(p^{3/2})$ and $E_1$ $O(p^{1/2})$, the free-LA $\Omega(p)$ floor, and Semaev $S_4$ resultant inclusion.

## Falsification Criteria

The obstruction hypothesis is **falsified** if ANY of the following holds:
1. Any factor-base choice (`x_smallest` or `c4_preimage_dense`) produces a reproducible pooled splitting enrichment $> 2.0\times$ above $\frac{1}{2}(|B_C|/\#C_4)^2$ across $10..14\text{b}$ with $Z > 5$ and scaling slope $< 1.0$;
2. The live Ciani $4$-relation solver on $E_1(\mathbb{F}_p)$ achieves total-op or relation-search-op scaling slope $< 0.55$ or beats matched cold $W=16$ Pollard rho on `13b`;
3. Any non-degenerate Ciani secant-line $4$-relation fails $S_4(x_1, x_2, x_3, x_4) \equiv 0 \pmod{p}$ (violating subvariety inclusion), or any coprime $E_2/E_3$ relation contributes nonzero rank modulo $r_1$ to $E_1$.
