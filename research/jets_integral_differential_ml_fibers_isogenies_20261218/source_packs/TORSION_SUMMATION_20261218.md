## Read-only review

No files changed and no experiments run. Repository measurements below remain **[pcc:unverified]**.

### 1. What torsion changes in \(S_m\)

For \(P_1+\cdots+P_m=R\), the usual system is
\[
S_{m+1}(x_1,\ldots,x_m,x_R)=0,
\]
with degree \(2^{m-2}\) in each Weierstrass-\(x\) variable.

| Structure | Effect on variables/equations | Effect on packaging and rank |
|---|---|---|
| Permutation only | Replace \(x_1,\ldots,x_m\) by elementary symmetric \(e_1,\ldots,e_m\). This lowers total degree and removes the \(m-2\) partial-sum variables used in an \(S_3\)-chain. | Quotients unordered decompositions; does not itself reduce point logarithms beyond the chosen representatives. |
| One rational \(T\in E[2]\), with a degree-two even coordinate \(\varphi\) satisfying \(\varphi(P+T)=-\varphi(P)\) | FHJRV’s \(G_2=(\mathbb Z/2)^{m-1}\rtimes S_m\) acts by permutations and evenly many sign changes. Invariants can be chosen as \(s_i=e_i(z_1^2,\ldots,z_m^2)\), \(i<m\), together with \(e_m=\prod z_i\). | Translation orbits reduce the factor base; with negation folding, generic orbit size is four. |
| Full rational \(E[2]\), with compatible \(\varphi\) | Add evenly many inversions \(z_i\mapsto1/z_i\), giving FHJRV’s \(G_4\) and rational-function invariants. | Generic reduction is eightfold including negation, but denominators and exceptional/stabilized orbits need separate treatment. |
| Higher cyclic torsion | FHJRV gives the general \((\mathbb Z/\ell)^{m-1}\rtimes S_m\) symmetry when an equivariant \(\varphi\) exists; \(\ell\mid\deg\varphi\) is necessary. | Orbit size and invariant ring depend on the actual homography, not merely on the existence of \(T\). |

FHJRV’s degree-two, inversion-invariant case has per-variable degree \(2^{m-1}\), lowered to \(2^{m-2}\) in their special target case. Their odd-characteristic monomial counts illustrate the packaging gain: at \(n=3,4,5,6\), classical symmetric Semaev polynomials have \(5,36,940,\text{--}\) terms; one-2-torsion \(P_{\varphi,n}\) has \(5,13,182,4125\); full-2-torsion \(Q_{\varphi,n}\) has \(3,6,32,396\).

**Cofactor accounting.** Small torsion used for translation normally lies outside the large prime-order DLP subgroup. A relation becomes
\[
\sum_i P_i+\left(\sum_i k_i\right)T=R .
\]
If \(\operatorname{ord}(T)\) is coprime to the DLP order \(r\), the torsion term vanishes upon projection to the \(r\)-subgroup, so it adds no logarithm unknown. The full group order \(N=hr\), not just the advertised cofactor \(h\), determines whether rational torsion can exist; \(h>1\) still does not guarantee full rational \(E[2]\) or a particularly simple equivariant coordinate.

**Rank has two meanings:**

* **Relation-matrix rank:** an injective additive map on an exactly transported labelled base preserves indexed relations and rank.
* **Polynomial constraint/Jacobian rank or F4 solving degree:** no analogous preservation follows. Invariant quotients change ideal degree and presentation; rational maps introduce denominator and exceptional-fibre issues. FGHR’s ideal-degree division by \(\#D_m=m!2^{m-1}\), under their hypotheses, is not a general F4-runtime or constraint-rank theorem.

### 2. Transported equations versus genuinely different systems

Let \(\psi:E\to E'\) be separable, with \(x'\circ\psi=U(x)/V(x)^2\).

* **Transported relation content.** If \(\psi\) is injective on \(G=\langle P\rangle\), then \(\psi(Q)=k\psi(P)\) and mapped decompositions are identical. A sufficient standard condition is \(\gcd(\deg\psi,r)=1\); otherwise one must check \(\ker\psi\cap G\), rather than infer failure solely from the degree.
* **Pullback system.** Substituting \(z_i=U(x_i)/V(x_i)^2\) into \(S'_{m+1}\) and clearing denominators gives equations in source coordinates. These are transported equations, potentially with kernel/pole components.
* **Target-native system.** Solving \(S'_{m+1}(z_1,\ldots,z_m,x'(\psi R))\) directly is a genuinely different polynomial presentation, despite the relation bijection. Its monomial support, degrees, symmetry, and solver cost can differ; a degree-\(d\) isogeny is not an invertible polynomial change of variables.
* **Joint source-plus-target system.** The endpoint equations are redundant at the group level. In `research/cm_joint_s4_20261123/README.md`, they did not enlarge the factor base or relation supply; tested joint systems were slower, and a P-192 presentation signal was reproduced more strongly by an identity-wire control.

Torsion packaging must also be recomputed after transport:

* \(\gcd(\deg\psi,\ell)=1\) preserves the order of an \(\ell\)-torsion point.
* A kernel point of order dividing \(\deg\psi\) can be killed.
* Odd-degree isogenies preserve rational \(E[2]\) as a group; a 2-isogeny can destroy full rational \(E[2]\), or conversely lead to rational 4-torsion and a simpler FHJRV coordinate.
* \(\#E(\mathbb F_p)\) is invariant under \(\mathbb F_p\)-isogeny, so existence of *some* rational point of prime order \(\ell\mid N\) is invariant. Full level structure, selected kernels, square conditions, and the available equivariant coordinate are not.

### 3. PKM/Kummer towers are membership presentations, not target transport

Petit–Kosters–Messeng replace one high-degree condition \(L(x)=0\) by composed low-degree maps:

* **Raw tower:** \(mt\) tower variables, plus \(m-2\) partial sums for an \(S_3\)-chain when \(m\ge3\). There are \(m-1\) summation equations and \(mt\) membership equations.
* **Permutation-symmetrized degree-two tower in the local implementation:** \(mt\) variables \(E_k^{(j)}\), one \(\widetilde S_{m+1}\), and quadratic Graeffe/resultant level equations. The local `sym` construction is permutation symmetrization; it should not be conflated with FHJRV’s additional torsion quotient.
* **Kummer tower:** \(V=gH\), \(H\subset\mathbb F_p^\times\), with \(y_{j+1}=y_j^2\), \(y_t=1\). Availability depends on a smooth divisor of \(p-1\).
* **Auxiliary-isogeny tower:** \(V=x(R'+\langle Q\rangle)\) on an *unrelated auxiliary* \(E'\), with small Vélu maps. Availability depends on smooth auxiliary rational torsion and a rational kernel at every step, not on the target’s cofactor.

The local Vélu resultant presentation clears denominators and proves the unsaturated pole component empty for its degree-two equations (`suite/examples/pkm_tower_pilot.rs`, `velu_resultant_level`, lines 1837–1857).

Bounded local findings:

* Odd-degree isogeny levels gave constant-factor F4 gains at equal \(\log|V|\), not a changed growth rate; elimination returned to enumeration order (`research/pkm_aux_curve_odd_isogeny_20261123/README.md`).
* RR/sym presentations narrowed selected matrices without extending reachable \(N\); at \(m=2,N=16\), Kummer/Dickson rows were wider than raw while sampled isogeny rows were narrower (`research_notes/prime_field_relation_execution_20261210/baseline_inventory.md`, §§3 and “Scoped closures”).
* Recent source-native PKM winners screened in `lane7.md` had prime full rational groups; the composite-order comparisons were unmatched in cardinality or lost to source-generic arms. Thus transport has not isolated a source-native torsion/tower advantage.

### 4. Rational model availability

| Model | Rational requirement | Consequence |
|---|---|---|
| Montgomery | For \(y^2=x^3+ax+b\): \(\alpha^3+a\alpha+b=0\) and \(3\alpha^2+a=\beta^2\) over \(\mathbb F_p\). Always has rational 2-torsion and \(4\mid N\). | Full rational 2-torsion alone is insufficient on the current model, though a 2-isogenous twisted-Edwards model may exist. |
| Twisted Edwards | Birationally equivalent to exactly the Montgomery family; always has \((0,-1)\) of order two. Untwisted Edwards additionally requires rational 4-torsion. | Prime-order \(N\) excludes it. Local `p1_smoothness.../RESULTS.md` also proves odd \(N\) remains odd over \(\mathbb F_{p^2}\), so P-256 cannot acquire Edwards coordinates there. |
| Twisted Hessian | Over finite fields, equivalent to having a rational point of order 3; hence \(3\mid N\). A rational order-3 *subgroup* without a rational point is weaker and does not suffice. | Since \(N\) is isogeny-invariant, nonexistence propagates throughout the \(\mathbb F_p\)-isogeny class. |
| Hessian | Stronger than twisted Hessian when \(p\equiv1\pmod3\): Moody–Wu characterize it by two independent rational 3-torsion points. When \(p\equiv2\pmod3\), the Hessian and twisted-Hessian families coincide. | Do not use “twisted Hessian exists” to infer the larger full-3-torsion package. |

Concrete exclusions:

* **P-224, P-256, and secp256k1:** their standard prime group orders are \(1\bmod6\). Therefore no rational Montgomery, twisted-Edwards, or twisted-Hessian model exists anywhere in their respective \(\mathbb F_p\)-isogeny classes.
* **Curve25519:** Montgomery/twisted-Edwards models are available, but \(N=8r\equiv2\pmod3\), so no rational twisted-Hessian model exists on it or an \(\mathbb F_p\)-isogenous curve.
* The local Hessian comparison also separates coordinate covers: a Möbius degree-two coordinate \(s=(V+W)/U\) merely transports the Weierstrass-\(x\) setup, whereas raw \(u=U/W\) inflated \(S_3\) to multidegree \((9,9,9)\) and widened tested F4 matrices by \(4.70\times\) **[pcc:unverified]**.

### 5. Distinctions still untested

1. Relation/rank conservation does not determine whether source pullback, target-native, or torsion-invariant equations solve faster.
2. Lower ideal degree or fewer monomials does not establish lower F4 degree, higher independent-row yield, or lower end-to-end cost.
3. Isogeny invariance of \(N\) does not settle preservation of full \(E[2]\), rational 4-torsion, square hypotheses, or a particular invariant coordinate.
4. PKM tower availability on an auxiliary curve is independent of target cofactor; any comparison must separate membership packaging from target isogeny transport.
5. Local odd-degree, RR, Edwards, and transport measurements are small bounded diagnostics, not asymptotic rankings.
6. Extending the field can make models available, but preservation of the embedded factor base under negation/torsion actions remains a separate condition.

## Compact source pack

**Primary**

* Semaev, [*Summation Polynomials and the DLP on Elliptic Curves*](https://eprint.iacr.org/2004/031), 2004.
* Faugère–Gaudry–Huot–Renault, [*Using Symmetries in the Index Calculus for ECDLP*](https://doi.org/10.1007/s00145-013-9158-5), especially §§2–4: Edwards \(D_m\), invariant systems, ideal-degree bounds and regularity hypotheses.
* Faugère–Huot–Joux–Renault–Vitse, [*Symmetrized Summation Polynomials*](https://doi.org/10.1007/978-3-642-55220-5_3), Propositions 2, 3, 7, 8, 10 and Table 2.
* Petit–Kosters–Messeng, [*Algebraic Approaches for ECDLP over Prime Fields*](https://doi.org/10.1007/978-3-662-49387-8_1), §§3.1–3.4.
* Costello–Smith, [*Montgomery Curves and Their Arithmetic*](https://arxiv.org/abs/1703.01863), §§2.3–2.5.
* Bernstein–Birkner–Joye–Lange–Peters, [*Twisted Edwards Curves*](https://eprint.iacr.org/2008/522), §§2–3 and Theorem 5.1.
* Moody–Wu, [*Families of Elliptic Curves with Rational 3-Torsion*](https://doi.org/10.1515/jmc-2011-0013), Theorems 2.2, 3.2, 3.3, 3.6.
* Bernstein–Chuengsatiansup–Kohel–Lange, [*Twisted Hessian Curves*](https://cr.yp.to/newelliptic/hessian-20150804.pdf), §5.

**Local primary records**

* `research/cm_joint_s4_20261123/README.md` — transported relation/rank gate and identity-wire falsifier.
* `research/pkm_aux_curve_odd_isogeny_20261123/README.md` — odd-degree towers and elimination.
* `suite/examples/pkm_tower_pilot.rs` — exact raw/sym systems and auxiliary-torsion construction.
* `research/p1_smoothness_leads_20261125/RESULTS.md`, Track 2 — matched Edwards systems and extension obstruction.
* `research/prime_ecdlp_cuberoot_ic_20261209/REPORT.md`, §5 — P-256/Curve25519 model exclusions and Hessian degree inflation.
* `research_notes/prime_field_relation_execution_20261210/lane7.md` and `baseline_inventory.md` — bounded transport/PKM evidence and explicit gaps.
