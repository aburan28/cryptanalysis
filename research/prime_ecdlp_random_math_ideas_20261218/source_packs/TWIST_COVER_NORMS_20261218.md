# Quadratic twists, conorm/norm maps, covers, and class-level relations

**Targeted Mythos evidence review — literature and local-record cutoff: 2026-12-17**

## Scope and evidence status

This review asks whether quadratic-twist relation finding and conorm/norm maps to covers are exhausted for prime-field ECDLP. It covers conorm and norm on Picard/divisor class groups for finite covers, quadratic twists sharing x-coordinates, fiber-product and complementary factor bases, transfer of relations between a curve and its twist, and the distinction between set-level smoothness and class-level relations. It is not a proposal for new leads.

All repository-local experimental results quoted below remain `[pcc:unverified]`. The algebraic synthesis in this document is likewise an unverified assertion, not a PCC claim. The standard full-Jacobian complexity comparison is an upper bound for a known algorithm family, not a universal lower bound against every specialized attack.

## Executive verdict

The specific quadratic-twist/shared-x and conorm–norm mechanisms are exhausted as sources of a **new relation lattice** for an arbitrary prime-field target \(E/\mathbf F_p\). The local complementary-cover variants are also direct duplicates of work already tested in the repository.

| Mechanism | Assessment |
| --- | --- |
| Union of \(E\) and its quadratic twist on shared \(x\)-coordinates | Closed: the extra points belong to a different rational group; mixed decompositions reduce to ordinary \(E\)-relations plus a 2-torsion condition. |
| Fiber product \(E\times_{\mathbf P^1_x}E^{(\delta)}\) | Closed/degenerate: it splits geometrically into the graph of the twist isomorphism and its negative, not a new connected higher-genus cover. |
| Transfer of logarithms or relation unknowns between \(E(\mathbf F_p)\) and \(E^{(\delta)}(\mathbf F_p)\) | Closed: the isomorphism requires \(\mathbf F_{p^2}\); Frobenius trace and anti-trace kill the two sides separately. |
| Norm of a principal divisor from \(C\to E\) | No new relation type: it is an ordinary principal divisor on \(E\). |
| Complementary twisted covers, shifted stacks, and \((2,2)\) gluing | Duplicate local leads: tested in the 2026-12-12 study with zero rank gain and worse toy cost per independent relation. |
| Arbitrary covers as a possible way to find the same principal divisors more cheaply | Not universally excluded. The norm identity rules out new relation classes, not every possible algorithmic speedup. |
| Standard full-Jacobian index calculus on a same-prime-field genus-\(g\) cover | Unfavourable: ambient size approximately \(p^g\); Diem’s general fixed-genus bound is \(\widetilde O(p^{2-2/g})\ge \widetilde O(p)\). This is not a universal lower bound. |

---

## 1. Exact conorm/norm construction and its actual scope

### 1.1 Divisor and Picard maps

For a finite morphism \(\pi:C\to D\) of smooth projective curves, put \(d=\deg\pi\). Conorm (pullback) and norm (pushforward) are

\[
\pi^*(P)=\sum_{Q\in\pi^{-1}(P)}e_QQ,
\qquad
\pi_*(Q)=\pi(Q),
\]

extended linearly to divisors. They descend to \(\operatorname{Pic}^0\), with

\[
\pi^*(\operatorname{div} f)=\operatorname{div}(f\circ\pi),
\]

and the fundamental norm identity

\[
\boxed{
\pi_*(\operatorname{div} h)
=\operatorname{div}\!\left(N_{\mathbf F(C)/\mathbf F(D)}h\right).
}
\]

Their composition on the base Jacobian is scalar multiplication by the cover degree:

\[
\boxed{\pi_*\pi^*=[d]\quad\text{on }\operatorname{Pic}^0(D).}
\]

Thus, on an odd prime-order subgroup \(H\) with \(\gcd(d,\#H)=1\), conorm preserves the target subgroup and norm recovers it up to the invertible scalar \(d\). If the degree is not coprime to the subgroup order, an explicit kernel/image check is mandatory; existence of many cover relations does not by itself prove target recovery.

These definitions and the principal-divisor identities are given directly by [Frey–Kani, *Correspondences on Hyperelliptic Curves and Applications to the Discrete Logarithm*, §3](https://doi.org/10.1007/978-3-642-25261-7_1). The norm–conorm kernel calculation appears in [Gaudry–Hess–Smart, 2002, §3.6, especially Lemma 14](https://doi.org/10.1007/s00145-001-0011-x), and its generalization in [Hess, 2004, §§2 and 9](https://doi.org/10.1112/S146115700000108X).

### 1.2 What GHS does differently

The GHS construction starts with \(E/K\), a curve \(C/k\), and a cover \(C_K\to E\), then uses

\[
N_{K/k}\circ\operatorname{Con}_{K/k}:
\operatorname{Cl}^0(K(E))\longrightarrow \operatorname{Cl}^0(k(C)).
\]

Its advantage comes from a **nontrivial field tower** and a small-genus descended curve. Joux–Vitse state the subgroup-kernel condition and emphasize that useful cases have genus close to the extension degree; most large-genus cases lose to generic attacks. See [Joux–Vitse, EUROCRYPT 2012, §§1–3](https://doi.org/10.1007/978-3-642-29011-4_3), and [Diem, *The GHS Attack in Odd Characteristic*, 2003](https://portal.mardi4nfdi.de/wiki/Publication:4450525).

That mechanism does not exist over \(\mathbf F_p\), which has no proper subfield. A same-field cover \(\pi:C\to E\) instead gives only the scalar identity \(\pi_*\pi^*=[d]\) after returning to \(E\).

### 1.3 Relation-lattice consequence

Every cover relation pushed to \(E\) satisfies

\[
\pi_*(\operatorname{div} h)=\operatorname{div}(Nh),
\]

so it lies in the **ordinary principal-divisor relation space of \(E\)**. It cannot enlarge that relation lattice.

The correct general statement is **containment**, not necessarily strict containment: pullback followed by norm gives \([d]\), so on \(r\)-primary parts with \(\gcd(d,r)=1\), no separation follows from the norm identity alone.

This also means the identity by itself does **not** prove that a cover cannot find useful principal divisors faster than a direct method. That requires a separate cost and relation-supply analysis.

### 1.4 Ambient full-Jacobian cost

For a same-prime-field genus-\(g\) cover, the full rational Jacobian has size of order \(p^g\). Diem’s general fixed-genus class-group algorithm costs

\[
\widetilde O\!\left(p^{2-2/g}\right),
\]

which is at least \(\widetilde O(p)\) for \(g\ge2\), against \(O(p^{1/2})\) generic rho on the elliptic target. See [Diem, *On the Discrete Logarithm Problem in Class Groups of Curves*, Math. Comp. 80 (2011), 443–475](https://doi.org/10.1090/S0025-5718-2010-02281-1).

This rules out an advantage for the standard full-Jacobian route on ambient-size grounds. It does **not** prove that no specialized algorithm on a proper elliptic factor can ever help.

---

## 2. Quadratic twists sharing x-coordinates

### 2.1 The common-\(x\) partition

Let \(p>3\), \(f(x)=x^3+Ax+B\), and let \(\delta\) be a nonsquare. Use the common-\(x\) models

\[
E:y^2=f(x),
\qquad
E^{(\delta)}:\delta v^2=f(x).
\]

For a fixed \(x\in\mathbf F_p\):

- \(f(x)\) a nonzero square gives two points on \(E\);
- \(f(x)\) a nonsquare gives two points on \(E^{(\delta)}\);
- \(f(x)=0\) gives a shared 2-torsion point.

Hence the two Kummer sets cover the whole \(x\)-line, but they parameterize **different rational groups**, intersecting only over the shared 2-torsion.

### 2.2 Summation-polynomial twist blindness

For the usual standard model of the twist,

\[
Y^2=X^3+\delta^2AX+\delta^3B,
\]

put \(X_i=\delta x_i\). Semaev’s third polynomial obeys the exact scaling identity

\[
\boxed{
S_3^{(\delta^2A,\delta^3B)}(\delta x_1,\delta x_2,\delta x_3)
=\delta^4 S_3^{(A,B)}(x_1,x_2,x_3).
}
\]

The resultant recursion therefore gives the same common-\(x\) solution set in higher arity, up to nonzero scalar multiples and the usual sign/infinity degeneracies. See [Semaev, 2004, Theorem 1](https://eprint.iacr.org/2004/031).

Consequently, an \(x\)-tuple can admit signs giving a relation on \(E\) and signs giving a relation on the twist. This is only a **set-level correspondence**. It does not identify logarithms or supply a homomorphism between the two \(\mathbf F_p\)-rational groups.

### 2.3 Primary-source mixed-sign obstruction

Joux–Vitse explicitly analyze split summation-polynomial roots whose ordinates fail to lift. Those roots lie in the embedded quadratic-twist subgroup

\[
G'=\phi(E'(\mathbf F_{q^n}))\subset E(\mathbf F_{q^{2n}}),
\]

and a mixed decomposition forces the twist-side sum into

\[
E(\mathbf F_{q^n})\cap G'=E(\mathbf F_{q^n})[2].
\]

See [Joux–Vitse, *Elliptic Curve Discrete Logarithm Problem over Small Degree Extension Fields*, J. Cryptology 26 (2013), p. 124](https://doi.org/10.1007/s00145-011-9116-z).

Therefore:

- a mixed decomposition is not a new cross-curve relation;
- it collapses to an ordinary relation on \(E\) plus a decomposition of a 2-torsion point on the twist;
- when all curve-side points are confined to a large odd prime-order subgroup, the twist contribution must vanish.

Their “highly unlikely” remark concerns existence of the remaining 2-torsion decomposition; the group-intersection statement itself is exact.

### 2.4 Frobenius eigenspaces kill norm-based transfer

Over \(L=\mathbf F_{p^2}\), the twist isomorphism identifies the twist’s rational points with the anti-Frobenius subgroup:

\[
G'=\{R\in E(L):\operatorname{Frob}_p(R)=-R\}.
\]

Then

\[
(1+\operatorname{Frob}_p)G'=0,
\qquad
(1-\operatorname{Frob}_p)E(\mathbf F_p)=0.
\]

Thus trace kills the twist side and anti-trace kills the original rational side. The geometric twist isomorphism preserves logarithms only inside \(E(L)\); it does not map \(E(\mathbf F_p)\) into \(E^{(\delta)}(\mathbf F_p)\).

**There is no nontrivial norm/conorm transfer of the prime-order target between the two rational groups.**

---

## 3. Fiber products and complementary factor bases

### 3.1 The shared-\(x\) twist fiber product degenerates

Consider

\[
Z=E\times_{\mathbf P^1_x}E^{(\delta)}
\]

with equations

\[
y^2=f(x),
\qquad
\delta v^2=f(x).
\]

Away from \(f(x)=0\),

\[
\left(\frac yv\right)^2=\delta.
\]

So \(Z\) has no nonbranch \(\mathbf F_p\)-points. Geometrically, choosing \(\lambda^2=\delta\) gives \(v=\pm y/\lambda\), and normalization splits into

\[
\Gamma_+=\{(P,\phi(P))\},
\qquad
\Gamma_-=\{(P,-\phi(P))\},
\]

where \(\phi\) is the twist isomorphism over \(\mathbf F_{p^2}\).

Hence:

- there is no new connected higher-genus cover;
- each component merely recovers the geometric twist isomorphism;
- the full correspondence on \(\operatorname{Pic}^0(E)\) is
  \[
  \phi+(-\phi)=0.
  \]

A “complementary factor base” formed from the square and nonsquare halves of the same \(x\)-line therefore has complete set coverage but no mixed group law and no new fiber-product correspondence.

For contrast, Benjamin Smith’s construction uses a component \(R\) of a nontrivial fiber product and the correspondence \(\pi_{X*}\pi_H^*\) to construct an actual Jacobian isogeny; its twist remark concerns rationality of that isogeny, not combining curve/twist factor bases. See [Smith, 2009, §3, Proposition 4 and Remark 4](https://arxiv.org/abs/0806.2995).

### 3.2 The actual local bielliptic construction

The repository’s nondegenerate construction is

\[
C_t:y^2=f(u^2+t),
\qquad
\pi_t(u,y)=(u^2+t,y)\in E.
\]

Its complementary elliptic quotient can be written explicitly as

\[
z=uy,
\qquad X=u^2+t,
\qquad
\boxed{E_{2,t}:z^2=(X-t)f(X).}
\]

The quadratic-twisted companion is

\[
C_t^{(\eta)}:y^2=f(\eta u^2+t),
\qquad
\pi_{t,\eta}(u,y)=(\eta u^2+t,y).
\]

For a target abscissa \(X\):

- \(C_t\) lifts it iff \(X-t\) is square;
- \(C_t^{(\eta)}\) lifts it iff \((X-t)/\eta\) is square.

Taking \(\eta\) nonsquare gives complementary lift coverage, except at the ramified value \(X=t\). This exactly explains the repository’s reported 100% paired lift rate; it does not improve the class-level relation law.

For

\[
h=y-P_0(X)-uP_1(X),
\]

deck conjugation \(u\mapsto -u\) gives

\[
N_{C_t/E}(h)
=(y-P_0)^2-(X-t)P_1^2,
\]

and in the twisted model

\[
\eta N_{C_t^{(\eta)}/E}(h)
=\eta(y-P_0)^2-(X-t)P_1^2.
\]

Both are ordinary functions on \(E\), so their divisors are ordinary principal divisors on \(E\).

The genus-3 local variant behaves identically: on \(C_4:v^4=f(X)\) with \(Y=v^2\), a line \(v=\alpha X+\gamma\) projects to the perfect-square parabola

\[
Y=(\alpha X+\gamma)^2,
\]

again an ordinary principal-divisor relation on \(E\).

### 3.3 Complementary elliptic factors are explicit, but this does not reopen the route

Kuhn gave the classical split-Jacobian construction and complementary map in [Kuhn, 1988, §2](https://doi.org/10.1090/S0002-9947-1988-0936803-3).

The 2026 paper by Gallese–Lombardo–Naccarato–Zannier gives another explicit algorithm. Its Proposition 2.7 realizes the complement through the fiber of \(\pi_*\), Remark 2.11 identifies it with \(J/\pi^*E\), and §5.3 defines the Prym variety as the connected component of \(\ker\pi_*\). See [arXiv:2606.02429](https://arxiv.org/abs/2606.02429).

This improves computation of the complementary map; it does **not** remove the requirement that this complementary component vanish in a genuine class-level relation.

---

## 4. Set-level smoothness versus class-level relations

This is the decisive distinction.

For a support set \(S\subset C\), define

\[
\operatorname{Div}_S(C)
=\{D:\operatorname{Supp}(D)\subset S\}
\cong \mathbf Z^{|S|}.
\]

**Set-level smoothness** is merely \(D\in\operatorname{Div}_S(C)\).

The actual relation lattice is

\[
\boxed{
\Lambda_S=\ker\!\left(\mathbf Z^{|S|}\longrightarrow \operatorname{Cl}^0(C)\right).
}
\]

A coefficient vector is a relation only when its degree-zero divisor class vanishes—equivalently, the divisor is principal. This exact formulation appears in Hess’s relation-lattice framework and is restated clearly in [Derickx–Terao, 2026, §5](https://arxiv.org/abs/2602.17417).

On an elliptic curve, \(\operatorname{Pic}^0(E)\cong E\), so class vanishing is the familiar zero-sum law. On a higher-genus cover \(\pi:C\to E\):

\[
\pi_*D\text{ principal on }E
\]

is only the norm-zero condition. It is weaker than

\[
D=\operatorname{div}(h)\text{ on }C.
\]

Writing, up to isogeny,

\[
\operatorname{Jac}(C)\sim E\times P,
\qquad
P=\ker^0\pi_*,
\]

a class in the odd-order subgroup is zero iff **both** its \(E\)-projection and its complementary/Prym projection vanish. Thus an \(E\)-zero support generally leaves a nonzero class in \(P\); requiring an actual cover relation imposes the additional parasitic condition

\[
\boxed{\pi_P([D])=0.}
\]

This explains why complementary covers can restore target lift availability while severely reducing usable relation supply. It also explains the dual-projection accounting: two projected factor bases on disjoint unknown sets have the same incidence matrix, not extra rank per unknown; requiring joint preimages only thins the support.

---

## 5. Duplicate-lead warnings from the local repository

The main duplicate record is:

`research/prime_field_qq_prym_relations_20261212/REPORT.md`

particularly lines 13–15, 29–33, and 96–106.

It already covers:

1. **Single bielliptic \(C_t\) covers.**  
   Source `source:f9f01a817cfa22a0c5c46b2691b9bcc6`,  
   `crypto-autoresearcher:LEAD-ICP-prym-witness-relation-diversity.yaml`.  
   The report records witness multiplicity collapse and worse cost per independent relation.

2. **Complementary twists and translated/stacked covers.**  
   Source `source:c90985b8e16798808a7322043dd0c10b`,  
   `crypto-autoresearcher:IDEA-20261027-0bbc32.yaml`.  
   Complementary twists restore 100% target lift rate, and shifted stacks improve coverage, but deck-norm pushforward adds zero new rank.

3. **General norm-pushforward obstruction.**  
   Source `source:2a14bb2345bf3f0c0f1631051d10ab65`,  
   `crypto-autoresearcher:IDEA-20260902-a0ed78.yaml`.

4. **Frey–Kani \((2,2)\) self-gluing and dual projection.**  
   Sources `source:c41f9901ba78d281d79ba794c02eede5` and `source:8053600b66edcb83f308ab0f5ee108e2`.  
   The report records identical incidence matrices on disjoint unknowns and sparse joint preimages.

5. **Same-field higher-genus/Prym transfer.**  
   Source `source:53301a85dd7730cfd82045552a5579c1` and associated genus-3/gluing records.

The toy results are explicit: twisted pairs reached full lift coverage, while all single, twisted, and stacked covers had zero rank gain and cost \(2.82\times\)–\(5.29\times\) more field operations per independent relation. The complementary/Prym condition suppressed the audited natural relation supply by \(144.2\times\)–\(653.0\times\). These are small-prime, producer-local findings, **not independently verified general impossibility results**.

A second duplicate warning occurs in:

`research/math_leads_20261206/leads-v4.json`

which already states that twist blindness of \(S_m\) adds twist-side solutions but no relation on \(E\), and that norm-pushed cover relations remain ordinary principal divisors on \(E\).

---

## 6. Current-literature check through 2026-12-17

- **Gallese–Lombardo–Naccarato–Zannier 2026** makes complementary elliptic factors explicit but does not transfer target relations between \(E\) and its twist, and does not weaken the requirement that the complementary/Prym component vanish in a genuine cover relation.
- **Akshima et al., [ePrint 2026/3187](https://eprint.iacr.org/2026/3187)**, uses Boolean tensor networks for relation finding with randomly hashed factor bases. It does not use quadratic-twist covers or conorm/norm transfer and therefore does not reopen this mechanism.
- **Kaarelson’s 2026 v2 preprint** averages over the \(\mathbf F_p\)-isomorphic models
  \[
  E_u:y^2=x^3+u^4Ax+u^6B,
  \]
  not over the quadratic twist, and contains no conorm/Prym construction. Its mechanism does not alter the shared-\(x\) analysis.
- **Kung’s December 2026 technical report, [§4.8](https://rist.edu.rs/papers/ecdlp/)**, independently restates the support-versus-class distinction and factors correspondences through isogenous elliptic components. It is a working technical report, not independent peer-reviewed confirmation of the local experiments.

The targeted searches did not locate a primary result through the cutoff that:

1. transfers prime-order target relations between \(E(\mathbf F_p)\) and its quadratic twist;
2. obtains a nondegenerate connected cover from \(E\times_{\mathbf P^1_x}E^{(\delta)}\);
3. escapes the principal-divisor identity by using complementary twisted covers; or
4. turns split support on a cover into a class-level relation without killing the complementary/Prym component.

The standard ambient-cost comparison is supplied by Diem’s 2011 class-group paper cited above. It concerns the general fixed-genus full-Jacobian algorithm and must not be promoted to a universal lower bound.

---

## 7. Bottom line for Mythos

Mark as **duplicate/closed**:

- shared-\(x\) quadratic-twist factor bases;
- transferring relations or logarithms between \(E\) and its twist;
- \(E\times_{\mathbf P^1_x}E^{(\delta)}\) as a new cover;
- conorm/norm as a source of new relation classes on the same prime-field target;
- \(C_t\), \(C_t^{(\eta)}\), translated/twisted stacks, and the tested \((2,2)\)-gluing variants.

Retain only the narrow qualification that **a different cover could conceivably produce ordinary principal divisors more efficiently**. The norm identity does not exclude that algorithmic possibility, and the local toy experiments are not a general nonexistence proof.

## Sources checked and limitations

Primary sources checked include Semaev (2004), Gaudry–Hess–Smart (2002), Diem (2003 and 2011), Hess (2004 and the relation-lattice framework), Joux–Vitse (2012 and 2013), Frey–Kani (2012), Kuhn (1988), Smith (2009), Gallese et al. (2026), Derickx–Terao (2026), Akshima et al. (2026), Kaarelson v2 (2026), and Kung’s technical report (2026).

The local review covered the requested repository, especially:

- `research/prime_field_qq_prym_relations_20261212/REPORT.md`;
- `research/prime_field_qq_prym_relations_20261212/lean/PrimeQqPrymRelations.lean`;
- `research/math_leads_20261206/leads-v4.json`;
- `research/hyperiso-genus4-transfer/freykani.txt`;
- `research/hyperiso-genus4-transfer/theory_t4/src/smith.txt`;
- `research/igusa_cm_ecdlp_leads_20261207/research_notes/Igusa CM ECDLP experiments/covers_ic.md`;
- `crates/prime-field-auxiliary-ic/README.md`;
- `crates/gluing-pure-ic/src/universal_self_gluing_and_kuhn3_ic.rs`;
- `suite/src/highgenus/ghs_cover.rs`.

The shared research-KB CLI was unavailable, and the sibling lead-atlas YAML records were encrypted in the accessible checkout. The duplicate source IDs above are therefore those recorded in the local 2026-12-12 report, not independently re-read or reverified atlas entries.
