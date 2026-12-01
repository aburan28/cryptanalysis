# Weak transfers by isogeny walking: the index-calculus frontier for hyperelliptic Jacobians of genus 2–5

Draft, 2026-11-29. Working note with all computations and sources: `RESEARCH_NOTE.md`.
Tags: [P] proved here (proof given), [V] verified from the cited source in this project,
[C] computed here (scripts in this directory), [H] heuristic, [O] open.

## Abstract

For a hyperelliptic curve of genus g over F_q (g fixed, q → ∞) the best known index-calculus
exponent for the discrete logarithm in its Jacobian is 2 − 2/g. The only known way to beat it is
to transfer the problem by an isogeny onto the Jacobian of a non-hyperelliptic curve, where Diem's
plane-curve algorithm is governed by the degree d of a plane model and costs Õ(q^{2−2/(d−2)}).
We survey this "weak transfer" for g = 2, 3, 4, 5 and make five contributions.
(1) We determine the minimal plane-model degrees and hence the best exponents reachable by a
transfer (Proposition 3). (2) We compute exactly, as q → ∞, the probability that a random
hyperelliptic Jacobian admits an F_q-rational (2,…,2)-isogeny: 0.578, 0.644, 0.549, 0.477 for
g = 2, …, 5, with a mean of only 1–4 such isogenies (Proposition 5; the model reproduces Smith's
published genus-3 table). (3) We prove the *average-case* form of the density assumption underlying
the walk: over isogeny classes, the ratio of non-hyperelliptic Jacobians to ppavs is
(1/2)·q^{−c(g)}(1+o(1)) with c(g) = (g−2)(g−3)/2 (Torelli + a proved curve count q^{3g−3}(1+O(q^{−1/2}))
+ DiPippo–Howe + Howe), so only the *concentration* (no clustering of Jacobians into few classes)
remains heuristic — and we verify on complete LMFDB data that the ratio of means equals the mean
per-class density to within 0.01, with Poisson-level dispersion. (4) We implement the (2,…,2)-isogeny walk over finite fields: starts certified by the full set of quartic Riemann relations (0 violations in ~190 non-degenerate instances at every curve, prime and basis tested), steps validated against the direct theta series and against explicit lattice quotients, and a linear dictionary between theta characteristics and 2-torsion points under which all 2295 Lagrangians are isotropic and which is reproduced under a change of basis. An exact Schottky census of the (2,2,2,2)-quotients of hyperelliptic genus-4 Jacobians (four curves, primes 19, 31, 59) finds NO quotient that is a non-hyperelliptic Jacobian in characteristic zero. An earlier computation seemed to show a positive, q-independent number of such quotients; we trace that to three artefacts - a file race between concurrent runs that made all primes share one computation, a reversed composition order in the kernel bookkeeping (so that only 538 distinct kernels had been examined), and accidental zeros of the nonzero Schottky value modulo single primes, which occur for about 1/p of the kernels at each prime. Hence the (2,…,2)-graph does not over-represent Jacobians at the hyperelliptic start and the walk length of Theorem 6 keeps its original q^{c(g)}. A random walk over F₁₉ did reach hyperelliptic-pattern Jacobians from non-Jacobian states, with every codomain passing the relation checks. (5) We record the obstructions that rule the method out
for genus 2 (simplicity) and genus 5 (density), the disconnection of single-prime isogeny graphs
which forces the walk to use several primes, and the literature status of each assumption.
The genus-4 statement is conditional on the concentration assumption and on reachability; every
formula layer of the required machinery (Thomae input, the level-4 duplication, the Schottky–Igusa
test, the isogeny relation) is derived and validated numerically over ℂ in this project, and the
finite-field walk is implemented and certified (Section 6b).

## 1. Index calculus exponents

Throughout, q is an odd prime power, g ∈ {2,3,4,5} is fixed, and "exponent" means the α in
T = Õ(q^α), q → ∞. For a smooth curve C/F_q let Cl_0(C) be its degree-0 class group.

**Fact 1** ([V] Gaudry–Thomé–Thériault–Diem, Math. Comp. 76 (2007); rigorous form Diem,
arXiv:math/0606607). For fixed g ≥ 2 the DLP in cyclic class groups of genus-g curves given by a
plane model of bounded degree is solvable in expected time Õ(q^{2−2/g}).

**Fact 2** ([V] Diem, ANTS VII (2006), heuristic; Diem, J. Théorie des Nombres de Bordeaux 24
(2012), Theorems 2 and 4, proved). For fixed d ≥ 4 the DLP for curves given by a plane model of
degree d that has a line cutting out d distinct F_q-rational points (in particular every reflexive
model; characteristic ≠ 2) is solvable in Õ(q^{2−2/(d−2)}). Relations are the lines through pairs
of factor-base points; a line through two factor-base points splits over a factor base of size N
with probability ≈ N^{d−2}/((d−2)! q^{d−2}).

**Proposition 3** (minimal plane-model degree; [P] for hyperelliptic curves and the upper bounds,
[C] at g = 4). Let d_min(C) be the least degree of a birational plane model of C.
(a) If C is hyperelliptic of genus g ≥ 2 then d_min(C) = g + 2.
(b) If C is non-hyperelliptic then d_min(C) ≤ g + 1 for g ≥ 3, with equality for g ≥ 4 when C is
not trigonal of genus 5; for g = 3, d_min = 4.
(c) If C is trigonal of genus 5 then d_min(C) = 5.
Consequently the exponents reachable by Fact 2 are 2 − 2/g for hyperelliptic curves (no gain over
Fact 1) and 2 − 2/(g−1) for non-hyperelliptic ones: 1, 4/3, 3/2 for g = 3, 4, 5, and 4/3 for
trigonal genus 5.

*Proof.* A birational plane model of degree d is a net (2-dimensional linear system) of degree d
not composed with an involution. (a) Write F for a g¹₂-fibre of C, so K ∼ (g−1)F and L(kF) =
⟨1, x, …, x^k⟩, a composed system. Let D be effective with l(D) ≥ 3 and deg D ≤ g + 1. If D is
semireduced (no two conjugate points) of degree g+1, write u = Π(x − x_i), v the interpolation
polynomial; a function (b(x) y + a(x))/u(x) regular at infinity needs 2 deg b + (2g+1) ≤ 2 deg u,
i.e. deg b ≤ 0, and regularity at the g+1 conjugate points needs a ≡ b v (mod u); hence
L(D) = ⟨1, (y+v)/u⟩ has dimension 2. If D = kF + E with E semireduced of degree e ≥ 2 and
2k + e ≤ g + 1, Riemann–Roch gives l(kF+E) = 2k+e−g+1 + l((g−1−k−e)F + ι(E)) and induction on the
degree gives l ≤ 2. If D = kF + ι(P) then l(D) = l(kF) and L(D) = L(kF): the net is composed. A
general divisor of degree g+2 has l(D) = 3 with two basis functions involving y, so L(D) ∩ k(x) = k
and the net is not composed. For g = 3 this is Diem's statement that hyperelliptic curves need
degree ≥ 5. (b) |K − D_0| has degree 2g−2−(g−3) = g+1 and is special; for general (C, D_0) it is
birational ([V] Diem's ANTS slides; for g = 4 it is the projection of the canonical (2,3)-intersection
in P³ from a point, giving a plane quintic with δ = 2). (c) For a g¹₃-fibre T, |K − T| has degree 5
and l(K−T) = 1 + l(T) = 3; a composed net of odd degree would need a g¹₅, excluded by l(K−T) = 3. ∎

Computations ([C], `pm_fix.sage`, `instance_g4.sage`, `dbg2.sage`): a random (2,3)-intersection over
F_1009 projects from a rational point to an irreducible plane quintic with exactly two nodes
(genus 4); on a hyperelliptic genus-4 curve y² = f₉ over F_1009, L(P₁+…+P₆) has dimension 3 with two
basis functions involving y, while L(K − P) = ⟨1, x, x²⟩ is composed.

## 2. Weak transfers and their obstructions

A *weak transfer* is an F_q-rational isogeny φ: Jac(C) → Jac(C') with C' of smaller d_min; since
φ(Q) = [m]φ(P) whenever Q = [m]P, the DLP is preserved when its order is prime to deg φ. If φ can be
computed and evaluated in time q^{o(1)}, the exponent for C drops to that of C'.

**Proposition 4** (obstructions to one-step transfers).
(i) ([P]) If Jac(C) is simple then every variety isogenous to it is simple; in particular no
product of elliptic curves and no lower-genus Jacobian can be a target.
(ii) ([H], dimension count) For g ≥ 4 and a general hyperelliptic curve C of genus g, no quotient
Jac(C)/S with S ⊂ Jac(C)[2] maximal isotropic is a Jacobian. Indeed dim A_g = g(g+1)/2 exceeds
dim M_g = 3g−3, and for a fixed kernel type the family of such quotients over the hyperelliptic
locus (dimension 2g−1) meets M_g in expected codimension c(g) = (g−2)(g−3)/2 ≥ 1. This is Smith's
remark that his genus-3 method "probably will not work in higher genus" ([V], ECC 2007 slides).
(iii) ([V]) Nevertheless a special subfamily admits such an isogeny for every g: Frey–Kani,
LNCS 7053 (2012), exhibit a Hurwitz space parametrising hyperelliptic curves C of genus g with a
correspondence, computable in time polynomial in log q, to a genus-g curve D "that can be expected
to be non-hyperelliptic", inducing an isogeny with isotropic kernel in Jac(C)[2]. The density of this
subfamily is about q^{−1} for g = 4 and q^{−2} for g = 5 ([V], theory_t4 notes).

So for g = 4, 5 a transfer from a general curve must pass through ppavs that are not Jacobians.

## 3. Rational (2,…,2)-isogenies of a random hyperelliptic Jacobian

**Proposition 5** ([P] for the structure and the mean values; [C] for the probabilities).
Let C be a hyperelliptic curve of genus g over F_q with 2g+2 Weierstrass points, and let σ be the
Frobenius permutation of them (cycle type = factorisation type of the branch polynomial). An
isogeny Jac(C) → A with kernel S ⊂ Jac(C)[2] maximal isotropic is F_q-rational iff σ(S) = S.
Identify Jac(C)[2] with the even-weight subspace of F₂^{2g+1} (Weierstrass points other than a base
point), with Weil pairing the dot product; there are ∏_{i=1}^{g}(2^i+1) maximal isotropic subgroups
(15, 135, 2295, 75735 for g = 2, …, 5). As q → ∞ the cycle type of σ is that of a uniform random
permutation. Then:
(a) The expected number of σ-stable maximal isotropic subgroups equals the number of
S_{2g+2}-orbits on them (Burnside): 1, 2, 2, 3 for g = 2, …, 5 (1, 2, 3, 4 when σ fixes a point,
i.e. for odd-degree models). The expected number of σ-stable subgroups generated by differences of
Weierstrass points (Smith's tractable subgroups) is exactly 1 for every g.
(b) The probability that at least one F_q-rational (2,…,2)-isogeny exists is

| g | even model | odd model | mean # (even / odd) |
|---|---|---|---|
| 2 | 0.5778 | 0.4667 | 1 / 1 |
| 3 | 0.6444 | 0.5778 | 2 / 2 |
| 4 | 0.5486 | 0.5086 | 2 / 3 |
| 5 | 0.4767 | 0.4355 | 3 / 4 |

(c) For g = 3 the numbers of stable Weierstrass-pairing subgroups per factorisation type are
1, 1, 1, 1, 5, 3, … for the types (8), (6,2), (6,1,1), (4,2,1,1), (4,4), (4,2,2), …, reproducing
Smith's table.

*Proof.* (a) For σ uniform in S_n the expected number of fixed points of its action on a finite
S_n-set X is |X|·|Stab(x)|/n! summed over orbits, i.e. the number of orbits. The orbit counts were
obtained by enumerating all maximal isotropic subgroups and one permutation per cycle type
(`rational_kernels3.py`); for the Weierstrass-pairing subgroups the action is transitive. That the
factorisation type of a random polynomial tends to the uniform cycle type is classical. (b), (c)
by the same enumeration. ∎

Remarks. An irreducible branch polynomial does not prevent a rational isogeny (genus 2, 6-cycle:
the partition into opposite pairs is stable). About half of all curves admit a rational (2,…,2)-
isogeny but typically only one to four: a (2,…,2)-walk starts as a thin path, and for the other half
of the curves odd primes are needed.

## 4. Walking through non-Jacobians

**Heuristics.** (A1) *Density.* The isogeny class of a genus-g Jacobian contains q^{c(g)+o(1)} times
more ppavs than Jacobians of genus-g curves, with c(g) = (g−2)(g−3)/2: Jacobians are spread over
classes in proportion to class size. Equivalently — and this is the geometric form of the assumption —
the Hecke orbit of the ppav is equidistributed in A_g(F_q) with respect to the Jacobian locus, which
has codimension c(g) = dim A_g − dim M_g = g(g+1)/2 − (3g−3); the class has ~q^{g(g+1)/4} points, of
which ~q^{g(g+1)/4−c(g)} are expected to be Jacobians, giving both "many Jacobians per class" and
"density q^{−c(g)}". The known geometric obstruction to Hecke-orbit density is Chai–Oort centrality
(orbits of non-ordinary points are not dense); this is the structural reason single-prime isogeny
graphs disconnect and the walk needs several primes (A2). For ordinary classes the orbit meets the
open ordinary locus.

**What is proved and what is heuristic in (A1).** The *average* version is a theorem:

**Proposition 8** (A1 on average; [P], with full proofs and constant checks in the project notes).
Fix g ≥ 3 and let I_g(q) be the set of isogeny classes of g-dimensional abelian varieties over F_q,
J_c ≥ H_c the numbers of Jacobian (resp. hyperelliptic Jacobian) isomorphism classes in c, and
P_c the number of ppavs. Then Σ_c J_c = #C_g(q) = q^{3g−3}(1 + O_g(q^{−1/2})) (Torelli; the curve
count is proved here by Lang–Weil on M_g plus a twist/automorphism analysis — the twist constant is
m_g = 1 for g ≥ 3, parallel to Howe's ppav constant 2, and the two cancel), #I_g(q) =
v_g·(φ(q)/q)·q^{g(g+1)/4}(1+o(1)) [V, DiPippo–Howe], Σ_c P_c = 2q^{g(g+1)/2}(1+o(1)) [V, Howe 2022],
and hence
   Σ_c (J_c − H_c) / Σ_c P_c = (1/2)·q^{−c(g)}·(1 − 2q^{4−g}/(q²−1) + O_g(q^{−1}))
(the hyperelliptic subtraction by Nart's exact count). So the mean number of non-hyperelliptic
Jacobians per class is 0.044q³ (g=3), 0.024q⁴ (g=4), 0.015q^{9/2} (g=5) asymptotically, and the mean
density of non-hyperelliptic Jacobians among ppavs is (1/2)q^{−c(g)}. The data confirm every
constant: the all-Jacobian ratio of means is 0.45–0.54 in all seven complete LMFDB cells (theory:
exactly 1/2), the non-hyperelliptic ratio of means is 0.32–0.43·q^{−c(g)}, and — the key point — the
ratio of means equals the *mean of the per-class densities* within 0.01 in every cell with ≥ 179
classes, so there is no first-moment clustering.

The remaining heuristic content of (A1) is exactly the *concentration* statement: that an individual
class contains ≈ (1/2)q^{−c(g)}·P_c Jacobians. Made precise [P]: under the size-concentration of
classes (ΣJ² ≤ (1+o(1))ρ²μ²#I), the walk length is controlled by the Cauchy–Schwarz efficiency
e = (ΣJ)²/((ΣP)(ΣJ²/P)), and e → 1 iff no clustering beyond shot noise. Empirically the observed
dispersion of non-hyperelliptic Jacobians over classes is ψ = 0.68–1.18 (Poisson-proportional = 1;
two cells are *under*dispersed), the Herfindahl excess over the ppav baseline is consistent with
1/ΣJ shot noise, and classes containing no non-hyperelliptic Jacobian are systematically *small*
(mean P = 8.1 vs 20.8 at g = 4, q = 3) — proportional thinning, not concentration. So at q ≤ 5 the
walk length is ≈ 2.6·q^{c(g)} steps, ≈ 3q at genus 4.
(A2) *Reachability.* A random walk on the F_q-rational isogeny graph of isogenies whose degree
divides D = ∏_{ℓ∈S} ℓ^g samples the class roughly uniformly, where S is a set of primes whose
Frobenius-order ideals generate the class group together with the primes above the conductor. By
Costa–Dupuy–Marseglia–Roe–Vincent (arXiv:2601.20979, Thm 4.6(i)) that graph is connected [V];
heuristically S ⊂ {ℓ ≤ (log q)^{2+ε}}, so a step costs q^{o(1)}. Single primes do not suffice:
their Example (class 4.3.c_ab_af_ai over F_9, 1749 isomorphism classes) has a 2-isogeny graph with
35 components [V]; and the first systematic measurement (this project, complete enumeration of all
genus-2 curves over F_3 and F_5 with validated Richelot isogenies) quantifies the single-prime
deficit: the (2,2)-graph alone connects only 78% of the F_3 and 46% of the F_5 isogeny classes,
with connectivity dropping with class size (15% for classes of 4–8 curves) and worst-case 5
components; disconnection is mostly 2-torsion-forced (no rational kernel at all), and 85% of the
existing edges come from Frobenius-stable Lagrangians beyond the obvious rational splittings.
The same experiment independently validates the kernel-count model of Proposition 5: the mean
number of rational Lagrangians per curve is measured at 1.03 (F_3) and 1.01 (F_5) against the
predicted exactly 1, and P(≥1 rational kernel) at 0.594/0.579 against the exact 0.5778.
(A3) *Machinery.* Each step, the Jacobian test and, once a Jacobian is found, the reconstruction of
the curve and Diem's algorithm, cost Õ(q^{2−2/(g−1)}) in total, the first two q^{o(1)}. The formulas
exist ([V]): the 16 level-2 constants of a hyperelliptic Jacobian by Thomae's formula; the (2,…,2)-step
in level 2 as a Hadamard transform of the squares followed by a sign resolution (Dartois, J. Algebra
2025, Prop. 15 and Rem. 18); the genus-4 Schottky–Igusa form as a degree-16 polynomial in the 136 even
constants, obtained from the 16 by duplication; reconstruction by Hanselman–Pieper–Schiavone. The
level-2 null point of a hyperelliptic Jacobian over F_q is generically defined over F_{q²} or F_{q⁴},
so Frobenius bookkeeping is part of each step. Validation status (all numerical, over ℂ, this project):
the Schottky–Igusa evaluation is validated — it vanishes on a published genus-4 Jacobian period matrix
to the input's precision, vanishes on every block-diagonal (decomposable) period matrix tested, and is
nonzero on generic indecomposable ones; the 16 Thomae fourth powers of a hyperelliptic genus-4 Jacobian
match the period-matrix theta constants to 10⁻¹¹ (unique match; wrong-branch-point controls fail); and
exactly 10 of the 136 even constants vanish as Mumford–Poor predict. Two structural facts shape the rest
of the plan: the Jacobian test is vacuous at genus ≤ 3 (every ppav of dimension 2 or 3 is a Jacobian),
so no small-genus prototype exists; and the negative control must be an *indecomposable* non-Jacobian —
products of elliptic curves do NOT work, because the form vanishes on the closure of the Jacobian
locus ([V] Chua–Kummer–Sturmfels Thm 2.1), and products with the product polarization are Jacobians of
compact-type stable curves (confirmed numerically above). Constructible indecomposable non-Jacobians:
generic 4-dimensional Prym varieties of étale double covers of genus-5 curves (theta constants via the
Schottky–Jung proportionality), or the intermediate Jacobian of a cubic threefold. For the walk itself
this is favourable: decomposable ppavs also pass the test and split the DLP. The formula layer is now
complete and machine-validated over ℂ (this project): the 136 even constants needed for the form are a
fixed signed linear (Hadamard-type) transform of the *level-4 null point* — the identities
Θ[0;b/4](0|Ω/4) = Σ_α Θ[α/2;b/2](0|Ω) and Θ[α/2;b/2](0|Ω) = (1/16)Σ_β (−1)^{α·β}Θ[0;(b+2β)/4](0|Ω/4)
are derived from the series definitions and verified to 5·10⁻¹⁴ (with J evaluated from the level-4
null point alone reproducing the direct evaluation on a known Jacobian); there is *no* linear formula
at fixed period (tested and refuted), which is why the arithmetic must run at level 4 throughout, as
Cosset–Robert do for genus 2. Every formula layer is now derived and validated numerically over ℂ
(see Open problem 1 for the inventory and what remains).

**Theorem 6** (heuristic). Under (A1)–(A3) — where by Proposition 8 the average-case content of (A1)
is proved and only the concentration is assumed — the DLP in the Jacobian of any hyperelliptic curve of
genus g over F_q is solvable in time
   T(g) = Õ( q^{c(g)} + q^{2−2/(g−1)} ),  c(g) = (g−2)(g−3)/2.
This improves on direct index calculus Õ(q^{2−2/g}) if and only if g ∈ {3, 4}.

*Proof.* A walk that samples the class uniformly meets a Jacobian after q^{c(g)+o(1)} steps in
expectation; by (A2), (A3) these cost q^{o(1)} each. Among Jacobians the non-hyperelliptic ones have
density 1 − O(1/q) (the hyperelliptic locus has codimension g−2 in M_g). By Proposition 3 and Fact 2
the transferred instance costs Õ(q^{2−2/(g−1)}). The inequality c(g) < 2 − 2/(g−1) holds exactly for
g = 3 (0 < 1) and g = 4 (1 < 4/3); for g = 5, 3 > 3/2. ∎

| g | c(g) | walk | target | total | direct | gain |
|---|---|---|---|---|---|---|
| 3 | 0 | O(1) | q | q | q^{4/3} | q^{1/3} |
| 4 | 1 | q | q^{4/3} | **q^{4/3}** | q^{3/2} | q^{1/6} |
| 5 | 3 | q³ | q^{3/2} | q³ | q^{8/5} | none |

**Refinement (empirical, genus 4) - WITHDRAWN.** An earlier census suggested that the (2,…,2)-neighbourhood of a
hyperelliptic genus-4 Jacobian contains a q-independent positive number of non-hyperelliptic Jacobians. The
race-free, correctly labelled reruns (Section 6b) show that those hits were accidental zeros of the Schottky
form modulo single primes; no genuine non-hyperelliptic Jacobian quotient was found. Theorem 6 stands as stated.

## 5. Evidence

(a) *Class mixing* ([C]; LMFDB `av_fq_isog`, cells with verified curve lists only). Among isogeny
classes containing a hyperelliptic Jacobian, the fraction that also contain non-hyperelliptic ones is
0.407, 0.697, 0.796, 0.919 for genus 3 at q = 2, 3, 4, 5; 0.544, 0.841 for genus 4 at q = 2, 3;
0.608 for genus 5 at q = 2 (and 0.000 for genus 2 at every q ≤ 64, the sanity value). The mean number
of non-hyperelliptic Jacobians per such class is 1.3, 2.7, 8.7, 9.4 (g = 3, q = 2…5), 3.6, 10.8
(g = 4, q = 2, 3), 8.0 (g = 5, q = 2).
(a′) *Direct density test of (A1)* ([C], new). In the LMFDB cells where both the Jacobian count and the
ppav count of each class are populated, the density of non-hyperelliptic Jacobians among ppavs of a
class is 0.316, 0.320, 0.387 (g = 3; q = 2, 3, 5), 0.189, 0.143 (g = 4; q = 2, 3), 0.048 (g = 5; q = 2),
against the prediction q^{−c(g)} = 1, 1, 1, 0.500, 0.333, 0.125: the exponent of (A1) is supported
(no decay at g = 3 where c = 0; decay by the factor 0.76 from q = 2 to 3 at g = 4, predicted 0.67),
with a constant 0.32–0.43 uniform across genera. The populated subset is representative (Jacobian,
hyperelliptic and abelian-variety counts per class agree within a few percent between populated and
unpopulated classes). So the expected walk length is ≈ 3·q^{c(g)} steps. Caveat: q ≤ 5 and one point at g = 5.
(b) *Diem's statistic at d = 5* ([C]). On y³ = f₅ over
F_10039 the fraction of lines through pairs of factor-base points that split over the factor base is
0.03507 and 0.07218 for N = 6021 and 7527, against N³/(6q³) = 0.03596 and 0.07025. (c) *A concrete
target* ([C], Section 14 of the note): over F₃, H: y² = x⁹+2x⁸+2x⁶+x⁵+2x⁴+1 and the (2,3)-intersection
C: xy + t² = 0, −y³+y²z+xz²−z³+x²t−y²t−yzt = 0 have Jacobians with the same Weil polynomial
T⁸ − T⁵ − 2T⁴ − 3T³ + 81 (verified by point counting), and C has a birational plane quintic model
(one tacnode, δ = 2). (d) A random-model collision study at q = 5, 7 was inconclusive because random
models weight curves by 1/#Aut and can repeat isomorphism classes; its one robust signal (trigonal
genus-4 Jacobians collide with hyperelliptic ones at ~0.4× the hyperelliptic rate) is irrelevant to
the exponent, since at g = 4 no trigonality is needed (every non-hyperelliptic genus-4 curve has
d_min = 5; the trigonal distinction matters only at g = 5).
(e′) *Single-prime non-mixing measured* ([C], new): complete enumeration of all genus-2 curves
over F₃ and F₅ (matching LMFDB exactly) with validated Richelot isogenies — the (2,2)-graph
connects 78% (F₃) / 46% (F₅) of isogeny classes, worst case 5 components, connectivity falling
with class size; the same data validate Proposition 5's kernel counts (mean rational Lagrangians
1.03/1.01 vs exactly 1; P(≥1) 0.594/0.579 vs 0.5778).
(e) *Machinery validation over ℂ* ([C], new). The genus-4 Schottky–Igusa form, evaluated from the
Chua–Kummer–Sturmfels cosets, vanishes on a published genus-4 Jacobian period matrix to its 5-decimal
precision, vanishes on all block-diagonal (decomposable) period matrices tested — confirming that
products are in the closure of the Jacobian locus and cannot serve as negative controls — and is
nonzero on generic indecomposable period matrices. On a hyperelliptic genus-4 Jacobian exactly 10 of
the 136 even theta constants vanish (Mumford–Poor), and the 16 Thomae fourth powers
c·(−1)^{wt ε}/D_ε match the numerically computed theta constants of the same Jacobian up to one
common scale, uniquely, to 10⁻¹¹, while Thomae values from wrong branch points fail completely
(0/15 in 12/12 trials).
(f) *Corrected Schottky census of the (2,2,2,2)-graph at a hyperelliptic genus-4 start* ([C], new; Sec. 6b).
Four curves with rational Weierstrass points, primes 19, 31, 59, corrected word->kernel tracking, race-free
scripts. All ten runs complete (2295 kernels each): 509 hits in 22 950 (kernel, prime) pairs, with per-prime rates
3.1 % (q = 19), 2.6 % (q = 31), 1.4 % (q = 59) - about 0.6-0.8 over p. Every hit is a genuine level-4 null point
(exactly one 1024-pattern anchor coset, 0 violations in ~190 fresh relation instances) whose nonzero Schottky value
happens to be divisible by the chosen prime: an accidental zero. All multi-prime hits but one are refuted by a third
prime. The exception is one genuine quotient of curve 1 (a Richelot-type kernel, pairs [W1W5][W2W9][W3W4][W6W10][W7W8]):
J = 0 with 126 nonzero constants at q = 19, 31 AND 59, not the start (not proportional, not a 2-torsion translate) -
a genuinely different HYPERELLIPTIC Jacobian. No genuine non-hyperelliptic Jacobian quotient exists in the census.
This is the codimension count: for a fixed kernel type the condition is a hypersurface in the 9-dimensional
hyperelliptic moduli, so a generic curve has none (the Prym locus is dense in A_4, Debarre-Smith, so there is no
Prym obstruction in dimension 4 either). The one-step transfer from hyperelliptic genus-4 curves to
non-hyperelliptic Jacobians thus does not exist; the walk of Theorem 6, whose density assumption applies to
quotients of NON-Jacobian ppavs, is the only route to q^{4/3}. By contrast, the same
random walk (same seeds) reaches hyperelliptic Jacobians at steps 2 and 4 for all three primes, and the step-1
non-Jacobian ppav has the same four hyperelliptic Jacobian quotients at q = 31 and q = 59. So in genus 4 the
hyperelliptic locus is connected by two-step chains through non-Jacobian ppavs, while the direct (2,2,2,2)-quotients
of a hyperelliptic Jacobian are never Jacobians among the kernels examined - the opposite of genus 3, and consistent
with the ppav density (A1) without over-representation.

Nothing here tests (A2) beyond genus 2 at q ≤ 5 (the genus-4 mixing question is open).

## 6. Status per genus

| g | best known for a hyperelliptic Jacobian | non-hyperelliptic target | what is missing |
|---|---|---|---|
| 2 | q (√q on the split locus) | — | nothing below q is known or expected here |
| 3 | q on 18.57 % of curves (Smith); q^{4/3} otherwise | q (proved) | universality: a rational (2,2,2)-kernel exists for 64 %, but the transfer is only expected |
| 4 | q^{3/2} generic; q^{4/3} on a q^{−1} subfamily (Frey–Kani) | q^{4/3} (proved, Diem Thm 2, d = 5) | the walk (Theorem 6): formula layers validated over ℂ, finite-field walk implemented and certified (Sec. 6b); a ONE-STEP transfer does not exist (corrected census, Sec. 6b); (A1) proved on average, concentration heuristic; (A2) unproved |
| 5 | q^{8/5} generic; q^{3/2} on a q^{−2} subfamily | q^{3/2} (proved); q^{4/3} trigonal or Diem–Kochinke heuristic (unpublished) | no transfer beyond the subfamily |

## 6b. Implementation: the walk over a finite field, and what the census found

*Certified starts.* The 16 level-2 constants of a hyperelliptic Jacobian are transported to F_p by Thomae's
formula (θ_m/θ_{m₀} = ζ·(W_S/W_{S₀})^{1/4}, ζ ∈ μ₈, verified for all 126 pairs over ℂ). The complete z = 0
certificate is the set of quartic Riemann relations among the level-4 null-point coordinates (Cosset-Robert
eq. (3), with all characters) together with Igusa's form. Starts for four curves (integer branch points), the
primes 19, 31, 59 and an S-transformed basis all pass: 0 violations in ~190 non-degenerate instances, J = 0,
exactly 126 nonzero even constants (Mumford-Poor).

*Certified steps.* Arbitrary (2,2,2,2)-kernels are reached by structure changes on the lifted level-(2,2)
arrays (index permutations with μ₈ phases; validated against the direct series to 10⁻¹⁵), followed by the
duplication/(M) formulas; the sixteen anchor signs are resolved by the relations and form one coset of the
2¹⁰ quadratic sign patterns. Over ℂ the step was checked against the direct series at the isogenous period
matrix, and independently against EXPLICIT lattice quotients: for a word with modular matrix γ_w the quotient by
the explicit kernel {(Aᵀa; Bᵀa)} (columns of γ_wᵀ) is built without structure changes and its multiset of theta
constant magnitudes agrees with the pipeline to 10⁻¹⁵ (eight decisive words, mismatches 0.1-0.4 for the wrong
kernel candidate). This also fixed a bookkeeping error: the pipeline for a word quotients by the fold of the
Lagrangian action in reverse letter order, so the census must use reversed words.

*Dictionary and kernel types.* The map  c ↦ z_c = e_{S(c)} + e_{K₀}  (characteristic ↦ 2-torsion point; S(c) the
Thomae partition, K₀ the partition of the zero characteristic) is linear, consistent with the 126 pairs, and makes
all 2295 Lagrangians isotropic under e₂(x,y) = (−1)^{|x∩y|}; under τ ↦ −τ⁻¹ the rebuilt dictionary satisfies
N_S(c) = N₁(Sc) on all 256 characteristics. 2-Torsion points are pairs and 4-subsets of the 10 Weierstrass
points; exactly 945 kernels are Richelot-type (a perfect matching: 5 pairs, 10 four-sets) and 1350 have one
pair-element and 14 four-sets; no other type exists.

*The census.* With reversed words, race-free scripts and data assertions, the Schottky form is being evaluated on all
2295 quotients of each start (four curves; primes 19, 31, 59). Result for the first 600-700 kernels of every run: 151 hits
in 6300 (kernel, prime) pairs; per prime 3.3 % (q = 19), 2.8 % (q = 31), 1.5 % (q = 59) - roughly 0.6-0.9/p -
and NO kernel with J = 0 at two primes. The kernels with J = 0 DIFFER between primes - e.g. for curve 1 the kernels {T_02, T_13 T_11, T_13 T_01, T_23 T_01, Dshear13 T_33
T_00} are Jacobian at q = 31 and not at q = 59, where the same kernels give a clean valid state (one quadratic
coset of anchor patterns) with J ≠ 0 everywhere. Since J = 0 in characteristic zero would force J = 0 at every
prime, these zeros are accidental: the nonzero Schottky value is divisible by a prime above 31 but by none above
59. The rate (1.95 % overall, decreasing like 1/p) is of the order of the norm-divisibility heuristic.
In the full census no (2,2,2,2)-quotient of a hyperelliptic genus-4 Jacobian is a NON-hyperelliptic Jacobian in
characteristic zero, and exactly one (curve 1, Richelot-type) is a hyperelliptic Jacobian.

*Three corrections.* A first version of this census reported 10 and 24 "q-independent" Jacobian quotients and
was the basis of a claim that the transfer is a single isogeny. The errors were: (a) concurrent census scripts
shared one temporary definition file, so all primes ran the same computation (manufacturing q-independence and
duplicating one curve as "two curves"); (b) the word-to-kernel bookkeeping used the forward composition order,
so the "2295 kernels" were 538 distinct kernels with wrong names; (c) the hits themselves were the accidental
zeros above. All counts and consequences of that version are withdrawn; the two structural facts survive: the
2-adic field tower for long (2,…,2)-chains, and a prime-independent structural fact: the same random walk
(same seeds) reaches HYPERELLIPTIC Jacobians (J = 0, 126 nonzero constants, relation-certified codomains) at
steps 2 and 4 for q = 19, 31 and 59 alike, and the step-1 non-Jacobian ppav has the same four hyperelliptic
Jacobian quotients at q = 31 and q = 59 (about 8 % of its (2,2,2,2)-quotients). In genus 4 the hyperelliptic
locus is thus connected by two-step chains through non-Jacobian ppavs, while its direct (2,2,2,2)-quotients are
never Jacobians - the opposite of the genus-3 picture (Smith), and useless for the transfer.

## 7. Open problems

1. Implement the genus-4 walk at level 4 throughout and measure the hitting time for q = 16 … 256
   against q^{1+o(1)}. All formulas are now available and validated over ℂ (Thomae input; the
   quartering identities giving the 136 even constants as a signed linear transform of the level-4
   null point; Igusa's form; the vanishing/nonvanishing controls), and the core isogeny relation is
   validated as well — analytically the standard-kernel (2,…,2)-isogeny is period halving Ω ↦ Ω/2
   (doubled Riemann form), and Dartois' relation (Ha)χ² = (Hb²)χ between the level-2 null points of
   domain and codomain holds to 10⁻¹⁶ on random period matrices; and the starting point is fully
   explicit — Guàrdia's generalized Thomae (validated by multiset matching on two curves to
   10⁻⁹) gives all 126 nonzero even constants as θ⁴ = ±c·V(S)V(Sᶜ) for the 5+5 branch-point
   partitions, an exact rational function of the branch points, with only per-characteristic signs
   unresolved. The isogeny step is validated for ARBITRARY kernels: the exact Sp₈(Z)
   transformation rules for the theta constants are determined and checked to 10⁻¹², all 2295
   kernels are reached by structure changes of word length ≤ 10 from 14 generators, and the
   Hadamard step is verified end-to-end for several kernels (10⁻¹⁶), including the repaired
   second-kind-constant relation for the ⟨bᵢ/2⟩ kernel. The level-4 codomain step is solved and
   validated end-to-end (≤ 5·10⁻¹⁵): a closed, division-free composite with coefficients ±1/16 —
   a Landen-type relation V′[α,β′]² = Σ_ε (−1)^{β′·(α⊕ε)}a_ε a_{α⊕ε} plus a same-α addition
   relation making all within-block signs intrinsic — so the level-4 step adds no sign problem
   beyond the 16 level-2 anchor signs, and no kernel points, determinant factors or 8th roots of
   unity are needed. The sign-resolution constraints (the quartic Riemann relations at level 4,
   on the walk's own coordinates) are validated to 10⁻¹⁵. Remaining engineering: the sign
   solvers (finite computations), reconstruction, and Frobenius bookkeeping. Validation must use
   an indecomposable non-Jacobian control (a generic 4-dimensional Prym variety via Schottky–Jung,
   or a cubic-threefold intermediate Jacobian), since products of elliptic curves lie in the closure
   of the Jacobian locus and the form vanishes on them (confirmed numerically on all block shapes).
2. Prove the concentration part of (A1): by Proposition 8 the ratio of means is (1/2)q^{−c(g)}, and
   the Cauchy–Schwarz criterion of the notes reduces the walk length to the bound
   Σ_c J_c²/P_c ≤ (1+o(1))·(1/4)·Σ_c P_c·q^{−2c(g)} (no clustering beyond shot noise). The data at
   q ≤ 5 support it (dispersion ψ = 0.68–1.18, empty classes are small), but no counting theorem for
   genus-g Jacobians with given Weil polynomial exists for g ≥ 4. The small-q constant 0.32–0.43 vs
   the asymptotic 1/2 is unexplained.
3. Mixing time of the mixed-prime isogeny graph of an ordinary fourfold class. Baseline
   measured (genus 2, q = 3, 5): single-prime (2,2)-graphs leave 22%/54% of classes disconnected,
   worst case 5 components, disconnection mostly 2-torsion-forced; the genus-4, multi-prime case
   is entirely unmeasured.
4. Genus 5: is there any target cheaper than q^{8/5} reachable in time o(q^{8/5})?
5. Genus 3: make the transfer work for all curves (characteristic 2 is open).

## References (with status in this project)

- Gaudry, Thomé, Thériault, Diem, Math. Comp. 76 (2007) 475–492 [V via Diem's papers].
- Diem, ANTS VII (2006), LNCS 4076; slides `downloads/diem.pdf` [V]. Diem, arXiv:math/0606607 [V].
  Diem, JTNB 24 (2012), DOI 10.5802/jtnb.815 [V, abstract].
- Thériault, ASIACRYPT 2004: one large prime, exponent 2 − 4/(2g+1) [V].
- Smith, ECC 2007 slides [V]; J. Cryptology 22 (2009); LMS J. Comput. Math. 13 (2010).
- Frey–Kani, LNCS 7053 (2012) 1–19 [V, PDF].
- Diem–Kochinke, preprint 2013 (unpublished), genus-5 heuristic [V via theory_t4 notes].
- Shankar–Tsimerman, arXiv:1610.03552; Costa–Dupuy–Marseglia–Roe–Vincent, arXiv:2601.20979;
  DiPippo–Howe 1998 (class count v_g·(φ(q)/q)·q^{g(g+1)/4}); Howe 2022 (#ppavs ~ 2q^{g(g+1)/2});
  Nart, Adv. Math. 221 (2009) (exact hyperelliptic counts); Achter–Howe [V via theory_t2/t5 notes].
  The curve count #C_g(q) = q^{3g−3}(1+O(q^{−1/2})) (g ≥ 3) is proved in this project's notes
  (theory_t5/NOTES.md, Thm 1; appears to be folklore).
- Cosset–Robert, Math. Comp. 84 (2015); Dartois, arXiv:2407.15492 (J. Algebra 683, 2025) and Theta_dim4;
  Dartois–Maino–Pope–Robert (dimension 2); Chua–Kummer–Sturmfels, Math. Comp. 88 (2019); Grushevsky (2012); Hanselman–Pieper–Schiavone, arXiv:2402.03160; Lehavi, arXiv:1001.1237 [see theory_t1].
- LMFDB, `av_fq_isog` (public mirror snapshot of 2026-10-25) [C].
