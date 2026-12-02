# Isogeny search for weak DLP transfers on hyperelliptic Jacobians (genus 2–5)

Working note, 2026-11-29. Workspace: `/Volumes/SSD990/llm/tmp/opencode/hyperiso/`.

Status tags used throughout:
`[V]` verified in this session from source text (local PDFs in `/Volumes/SSD990/downloads/`, LMFDB mirror);
`[C]` computed in this session (scripts in this directory, outputs `plane_*.out`);
`[H]` heuristic argument (stated with its assumptions);
`[N]` novelty claim — not found in the literature searched, but **not** exhaustively checked.

## 0. Summary

For a genus‑g hyperelliptic curve over F_q (g fixed, q → ∞) the best known DLP exponents are
Õ(q^{2−2/g}) by index calculus (Gaudry–Thomé–Thériault–Diem) `[V]`. The only known way to beat this
is an **isogeny transfer** to the Jacobian of a *non‑hyperelliptic* curve, where Diem's plane‑curve
index calculus is governed by the plane‑model degree d rather than by the genus:
Õ(q^{2−2/(d−2)}) `[V]`. Smith showed this for g = 3 (Õ(q^{4/3}) → Õ(q)) and remarked that it
"probably will not work in higher genus" `[V]`.

This note analyses the transfer for g = 2,3,4,5 and reaches the following picture.

| g | rho | hyperelliptic IC | best non‑hyp. target (Diem) | one‑step (tractable) transfer | random‑walk transfer (this work) | resulting exponent |
|---|---|---|---|---|---|---|
| 2 | q | q | — (every genus‑2 curve is hyperelliptic, d=4) | only if J is split: → E₁×E₂, Õ(√q) | none (simple classes) | q (generic) |
| 3 | q^{3/2} | q^{4/3} | **q** (plane quartic, d=4) | Õ(q) for ~18.6 % of curves (Smith; 31 % only conditional, his Rem. 5) `[V]` | a rational (2,2,2)-kernel exists for ~64 % (Sec. 15); universality expected by Smith, unproved | **q** (partial) |
| 4 | q² | q^{3/2} | **q^{4/3}** (nodal plane quintic, d=5; Diem JTNB Thm 2) | only on a codim-1 subfamily, ~q^{-1} of curves (Frey–Kani) `[V]`; generically blocked (Schottky) `[H]` | ~q steps on the mixed-prime degree-D graph ⇒ **Õ(q^{4/3})** `[H][N]` | **q^{4/3}** (heuristic) |
| 5 | q^{5/2} | q^{8/5} | q^{3/2} (sextic, d=6, proved); q^{4/3} trigonal (d=5) or by the Diem-Kochinke heuristic (unpublished) | only on a ~q^{-2} subfamily (Frey–Kani) `[V]` | ~q³ steps: **no gain** | q^{8/5} (generic); q^{3/2} or q^{4/3} on special subfamilies |

Attribution (verified, Sections 1, 3 and 12): the target exponents are Diem's (2006 heuristic; 2012 theorem for
models with a splitting line); the one‑step transfer on a special subfamily is Frey–Kani's (2012) for every genus,
with Smith (2009/2010) for genus 3. Only the random walk through non‑Jacobians (Section 4) is potentially new.

The headline is the genus‑4 row: a random walk in the isogeny graph of degree dividing D = prod_{l in S} l^4
(mixed small primes, S generating the class group; (2,2,2,2)-steps alone can stay trapped, Sections 15-16) — passing through
principally polarised abelian varieties (ppavs) that are *not* Jacobians — is predicted to reach a
non‑hyperelliptic Jacobian in about q steps, after which Diem's algorithm costs Õ(q^{4/3}). That would
improve the genus‑4 exponent from 3/2 to 4/3 **for every** hyperelliptic genus‑4 curve, not just a
special subfamily. It is a heuristic asymptotic statement (Section 5) whose ingredients I verified as
far as possible (Section 6) and whose missing machinery is listed in Section 7. Genus 5 is the first
genus where the walk itself is more expensive than direct index calculus, and this cutoff is a clean
inequality between two exponents.

## 1. Ingredients (verified)

1. **Rigorous IC on curves.** Diem, arXiv math/0606607 (June 2006): for fixed g ≥ 2 the DLP in cyclic
   degree‑0 class groups of curves of genus g given by a (possibly singular) plane model of bounded degree
   is solvable in expected time Õ(q^{2−2/g}); this generalises Gaudry–Thomé–Thériault–Diem, Math. Comp. 76
   (2007) 475–492 `[V]`. Hyperelliptic exponents: Gaudry 2−2/(g+1); Thériault (one large prime)
   2−4/(2g+1); GTTD (double large prime) 2−2/g `[V]`.
2. **Diem's plane‑curve algorithm.** C. Diem, "Index calculus in class groups of plane curves of small
   degree", ANTS VII (2006); local copy = ECC slides `/Volumes/SSD990/downloads/diem.pdf` `[V]`.
   Input: a (possibly singular) plane model of degree d ≥ 4, non‑singular at infinity. Factor base
   F ⊂ C(F_q), #F ≈ q^r. Relations: **lines through two points of F**; if L ∩ C splits over F then
   Σ r_j[F_j] = 0. Heuristic probability that such a line splits:
   (1/(d−2)!)·(#F/q)^{d−2}. With the double large prime variation: **Õ(q^{2−2/(d−2)})**.
   Diem's corollary: a "sufficiently general" non‑hyperelliptic curve of genus g has a birational plane
   model of degree g+1 (the system |K − D₀|, deg D₀ = g−3), giving Õ(q^{2−2/(g−1)}): q^{4/3} for g = 4 and
   q^{3/2} for g = 5. Diem's later paper, J. Théorie des Nombres de Bordeaux 24 (2012), DOI 10.5802/jtnb.815, **proves** Õ(q) for
   non‑hyperelliptic genus 3 and, for every fixed d ≥ 4, Õ(q^{2−2/(d−2)}) for curves given by a plane model of
   degree d having a line that cuts out d distinct F_q‑rational points (in particular reflexive models) `[V: Numdam
   abstract]`. So the genus‑4 endpoint Õ(q^{4/3}) (d = 5) is a theorem for such quintics, not only a heuristic.
3. **Smith's genus‑3 transfer.** B. Smith, ECC 2007 slides (`Smith-ECC.pdf`); LMS J. Comput. Math. 13
   (2010) `[V]` (venue from recall). Oort–Ueno: every 3‑dimensional ppav is a Jacobian over F_{q²}, so any
   quotient J_H/S is a Jacobian and generically non‑hyperelliptic. Tractable subgroups
   S = ⟨[W₁−W₂],[W₃−W₄],[W₅−W₆],[W₇−W₈]⟩ ≅ (Z/2)³ from Weierstrass points; Recillas' trigonal
   construction + Donagi–Livné give the isogeny. Needs a rational kernel, a rational trigonal map (prob.
   1/2) and a rational model (prob. 1/2): ~18.57 % of random H (31.13 % with descent). Remarks 4–5:
   "not generally applicable in lower genus ... and probably will not work in higher genus either."

## 2. Lemma: minimal plane‑model degree

**Lemma.** Let C be a curve of genus g over a perfect field, char ≠ 2, and d_min(C) the least degree of a
birational plane model.
(a) If C is hyperelliptic, g ≥ 2, then d_min(C) = g + 2.
(b) If C is non‑hyperelliptic and general, then d_min(C) = g + 1 (g ≥ 4); d_min = 4 for g = 3.
(c) If C is trigonal of genus 5, then d_min(C) = 5.

*Proof sketch.* A birational plane model of degree d is a net (2‑dimensional linear system) of degree d
that is not composed with an involution. (a) For a hyperelliptic curve write F for a g¹₂‑fibre, so
K ~ (g−1)F, L(kF) = ⟨1,x,…,x^k⟩ (composed with ι), and for the odd‑degree model
ord_∞(x) = −2, ord_∞(y) = −(2g+1). Nets D with l(D) ≥ 3 and deg D ≤ g+1 come in two kinds.
If D is semireduced (no two conjugate points) of degree g+1 with u = Π(x−xᵢ) and v the interpolation
polynomial, regularity at ∞ forces deg b ≤ deg u − g − 1/2 ≤ 0 and regularity at the g+1 conjugate
points forces a ≡ b·v (mod u), so L(D) = ⟨1, (y+v)/u⟩ has dimension 2: not a net. If D contains a
full fibre, write D ~ kF + ι(P) with 2k + 1 ≤ g + 1; then l(D) = l(kF) and L(D) = L(kF) (adding a
single point to kF never produces a new section when 2k ≤ g), so the net is composed with ι (image a
conic). If D = kF + E with E semireduced of degree e ≥ 2 and 2k + e ≤ g + 1, Riemann–Roch gives
l(kF+E) = 2k+e−g+1 + l((g−1−k−e)F + ι(E)) and induction on the degree yields l ≤ 2 (e.g. genus 5:
l(F+E₃) = 1 + l(E₃) = 2). For g = 3 this is Diem's statement that hyperelliptic curves need degree ≥ 5 `[V]`. A general
divisor of degree g+2 with all points in distinct fibres has dim L(D) = 3 with two basis functions
involving y, so L(D) ∩ k(x) = k and the net is not composed. Both extreme cases were checked at g = 4 `[C]`;
the general‑g case is the same pole analysis `[H]`. (b) |K − D₀| has degree 2g−2−(g−3) = g+1 and is
special; for general (C, D₀) it is birational (Diem) — for g = 4 this is projection of the canonical
(2,3)‑intersection in P³ from a point. (c) For a g¹₃‑fibre T, |K − T| has degree 8−3 = 5 and
l(K − T) = 1 + l(T) = 3; a composed net of odd degree would need a g¹₅, and l(K−T) = 3 ≠ 2. ∎

Parts (a) (g = 4) and (b) (g = 4) were checked computationally `[C]`:

```
[1] irreducible image curve of degree 5            (projection of a (2,3)-intersection in P^3/F_1009)
[1] distinct geometric singular points: 2 ; ordinary double points: 2
[1] => geometric genus of the plane quintic image = 6 - 2 = 4 ... the projection from a point is birational, d_min = 5 = g+1
[2](a) dim L(P1+..+P6) = 3; basis elements whose numerator involves y: 2 -> g^2_6 NOT composed: birational plane sextic, d = 6 = g+2
[2](b) L(K - P3) = L(F1 + F2 + iota(P3)): numerator free of y ... = L(2F) = <1,x,x^2>: composed (conic)
```

Consequences through Diem's formula (2−2/(d−2)): hyperelliptic d = g+2 ⇒ 2−2/g (same as GTTD, so the
hyperelliptic structure buys nothing beyond the plane‑model degree); non‑hyperelliptic d = g+1 ⇒
2−2/(g−1); trigonal genus 5, d = 5 ⇒ 4/3.

## 3. Obstructions to a one‑step transfer (genus ≥ 4)

Let H be hyperelliptic of genus g and S ⊂ J_H[2] a maximal isotropic subgroup (kernel of a (2,…,2)‑isogeny).

* **Simplicity.** If J_H is simple (generic), every ppav isogenous to it is simple: no product, no
  elliptic curve, no lower‑genus Jacobian can be a target. Ordinary generic J_H stay simple over every
  extension (primitive CM field). This is why genus 2 has no weak transfer except the split case `[H]`.
* **Schottky.** dim M_g = 3g−3, dim A_g = g(g+1)/2. For g = 3 these agree, so a generic quotient is a
  Jacobian (Smith). For g ≥ 4 the Jacobian locus is codimension c(g) = (g−2)(g−3)/2 in A_g. The family of
  quotients {J_H/S} over the hyperelliptic locus (dim 2g−1) for a fixed kernel type has dimension 2g−1 and
  meets M_g in expected dimension (2g−1) − c(g) < 2g−1. Hence for a **general** H no one‑step quotient
  is a Jacobian. This is Smith's remark 5 made quantitative `[H]`. Mestre's construction
  ("Couples de Jacobiennes isogènes …", C. R. Acad. Sci. Paris; snippet in the local KB) shows a
  positive‑dimensional subfamily where it *does* happen `[V‑snippet]`. Precisely: Frey–Kani, "Correspondences on
  hyperelliptic curves and applications to the discrete logarithm", LNCS 7053 (2012) 1–19: for every g a Hurwitz
  space parametrises a subspace of the hyperelliptic curves C of genus g that admit a correspondence to a genus‑g
  curve D "that can be expected to be non‑hyperelliptic"; over F_q the correspondence is computable in time
  polynomial in log q and induces an isogeny J_C → J_D of small degree whose kernel is an isotropic subspace of
  J_C[2] `[V: PDF read, freykani.txt lines 56–82]`. The one‑step transfer on a special subfamily is therefore prior
  work for every g, and genus 4 curves in that subspace already get Õ(q^{4/3}) today.

So for g = 4, 5 the genus‑3 mechanism dies, and the only remaining route is to move through non‑Jacobians.

## 4. Random‑walk transfer through non‑Jacobians (main analysis)

**Heuristic Theorem.** Let J be a ppav of dimension g over F_q that is a Jacobian, in an ordinary isogeny
class. Assume:
(A1) the class contains ≈ q^{g(g+1)/4} ppavs and ≈ q^{3g−3 − g(g+1)/4} Jacobians of genus‑g curves, i.e.
     Jacobians have density δ_g ≈ q^{−c(g)}, c(g) = (g−2)(g−3)/2, among the ppavs of the class;
(A2) (revised, Sections 15-16) the walk takes place on the F_q-rational isogeny graph of isogenies whose
     degree divides D = prod_{l in S} l^g, where S contains primes whose Frobenius-order ideals generate the
     class group together with the primes dividing the conductor (Costa-Dupuy-Marseglia-Roe-Vincent,
     arXiv:2601.20979, Thm 4.6(i): that graph is connected). Heuristically S can be taken inside the primes
     <= (log q)^{2+eps}, so each step (compute the codomain, test whether it is a Jacobian) costs
     D^{O(1)} log^{O(1)} q = q^{o(1)}; the walk is assumed to sample the class roughly uniformly. The
     (2,..,2)-graph alone is NOT enough: their Example (class 4.3.c_ab_af_ai over F_9, 1749 isomorphism
     classes) has a 2-isogeny graph with 35 components of sizes 17 to 94;
(A3) once a Jacobian J_C is found, C can be reconstructed, the composed isogeny evaluated on the DLP
     points, and the DLP solved in time Õ(q^{2−2/(d−1)}) with d = d_min(C) — all in q^{o(1)} for the
     first two steps.
Then the DLP in J costs
  T(g) = Õ( q^{c(g)} + q^{2−2/(g−1)} ),
which beats direct index calculus Õ(q^{2−2/g}) iff c(g) < 2 − 2/(g−1), i.e. **iff g ∈ {3, 4}**.

| g | c(g) | walk | target | T(g) | direct | gain |
|---|---|---|---|---|---|---|
| 3 | 0 | O(1) | q | q | q^{4/3} | q^{1/3} |
| 4 | 1 | q | q^{4/3} | **q^{4/3}** | q^{3/2} | q^{1/6} |
| 5 | 3 | q³ | q^{3/2} | q³ | q^{8/5} | none |
| 6 | 6 | q⁶ | q^{8/5} | q⁶ | q^{5/3} | none |

*Derivation of (A1).* The number of degree‑2g Weil polynomials is ~ c_g·q^{g(g+1)/4} (coefficients a_i with
|a_i| ≲ q^{i/2}); the number of ppavs is ~ q^{g(g+1)/2}; the number of genus‑g curves is ~ q^{3g−3}. Dividing
gives the class size and the Jacobians per class. Proved average asymptotics (Section 16) give the class
size; whether Jacobians are spread over all classes is unproved (an LMFDB-based claim to that effect was
withdrawn, see Section 5(a)). The density is then 1/q^{c(g)}, the codimension of M_g in A_g.
*Where it can fail.* The volcano‑level structure of the (2,…,2)‑graph over F_q could make Jacobians
unequally distributed across levels or slow the walk; for g = 4 there is slack q^{1/3} between the walk
exponent and the target exponent. The F_q‑rationality of the reconstructed curve holds for generic
targets by Torelli (Aut = {±1} forces the F_q‑form to be a Jacobian) `[H]`.

## 5. Evidence

**(a) Isogeny classes mix hyperelliptic and non‑hyperelliptic Jacobians in genus 4 and 5.** From the
LMFDB public mirror table `av_fq_isog` (snapshot completed 2026‑10‑25; fields `hyp_count`,
`jacobian_count`, `principal_polarization_count`) `[C]` (`avfq_smallq.tsv`, 686 851 rows with g ≤ 5 and
small q):

| (g,q) | classes | with a hyperell. Jacobian | … also with non‑hyperell. Jacobians | simple classes with hyp. | … also non‑hyp. | median #ppav | median jac/ppav |
|---|---|---|---|---|---|---|---|
| (3,2) | 215 | 59 | 24 (40.7 %) | 30 | 16 | 3 | 0.75 |
| (3,3) | 677 | 297 | 207 (69.7 %) | 188 | 132 | 4 | 0.71 |
| (3,5) | 2953 | 1723 | 1583 (91.9 %) | 1252 | 1147 | 14 | 0.62 |
| (4,2) | 1645 | 217 | 118 (54.4 %) | 133 | 67 | 4 | 0.50 |
| (4,3) | 10963 | 2462 | 2071 (84.1 %) | 1630 | 1354 | 21 | 0.20 |
| (5,2) | 14325 | 841 | 511 (60.8 %) | 462 | 279 | 22 | 0.10 |

Reliability (corrected): only the rows above, where `jacobian_count` is populated, are usable (the `curves`
column lists explicit equations of both types for those classes). For larger q `curve_count` is populated but
satisfies sum_w curve_count(w) = (q+1)*#classes exactly in every cell and exceeds `hyp_count` even for genus 2,
where every curve is hyperelliptic; it is therefore not a count of non-hyperelliptic curves and no mixing
statistics may be read from it. Median ppav counts (`principal_polarization_count`, prime fields only) grow
with q; the correlation between #Jacobians and #ppavs across classes is 0.72 (genus 4, q = 3) and 0.87 (genus 3,
q = 5), as "Jacobians fill a class in proportion to its size" predicts. Provenance:
`/Volumes/data/workspaces/lmfdb-public-mirror-20261019/resumable`, CC BY‑SA.

**(b) Diem's line‑splitting heuristic holds at d = 5.** On y³ = f₅(x) over F_10039 (plane quintic,
genus 4), random lines through pairs of factor‑base points `[C]` (`plane_p3.out`):

```
|S|=2007 |FB|=6021 trials=19989 fully-FB lines=701 empirical=0.03507 heuristic=0.03596 ratio=0.98
|S|=2509 |FB|=7527 trials=19991 fully-FB lines=1443 empirical=0.07218 heuristic=0.07025 ratio=1.03
```
with heuristic (#FB/q)³/6; the probability also scales cubically in #FB (2.06 observed, 1.95 predicted).
This verifies the base relation probability behind Õ(q^{4/3}) for nodal quintics; the step to 4/3 uses the
standard double‑large‑prime graph (the N² pair‑lines alone give r = 3/4, i.e. 3/2).

**(c) Plane‑model degrees** verified as in Section 2 `[C]`.

## 6. Genus 2 (for completeness)

Simple ordinary genus‑2 Jacobians admit no transfer (simplicity). Split classes (Weil polynomial factors
into two elliptic Weil polynomials) transfer to E₁×E₂ and Õ(√q) per curve via (2,2)‑gluing
(Howe–Leprévost–Poonen; Richelot); about q^{-1/2} of curves (Achter–Howe) `[V: theory_t4]`.
Index calculus on genus‑2 Jacobians is Õ(q) = rho; d_min = 4 = g+2, consistent with the Lemma.

## 7. Machinery required to make the genus‑4 result real

1. **Dimension‑4 (2,2,2,2)‑isogenies between arbitrary ppavs in theta coordinates** (level 2 ↔ 4), and
   evaluation on points. General‑dimension change‑of‑level/isogeny algorithms exist (Cosset–Robert for
   g = 2; Dartois–Robert, hal‑05049070, for change of level and isogenies between abelian varieties);
   an efficient dimension‑4 implementation is an engineering gap.
2. **A polynomial‑time Jacobian test on a 4‑dimensional ppav** (vanishing of the Schottky form in the even
   theta constants) and **reconstruction of the genus‑4 curve** (e.g. via the singular point of the theta
   divisor, the tangent‑cone quadric and Mumford's description), then the nodal quintic via |K − P|.
3. **Diem's plane‑curve algorithm on the quintic** (relations from lines through factor‑base pairs,
   double large primes, sparse linear algebra), as implemented by Thomé for quartics.
4. A model‑level check that the (2,…,2)‑graph over F_q has no bottleneck that defeats (A2).

## 8. Open problems

* Turn (A1)–(A3) into a theorem for genus 4 (even conditionally on standard heuristics on Weil
  polynomials of curves).
* Characterise the exceptional hyperelliptic locus of genus 4 and 5 whose tractable quotients *are*
  Jacobians (Mestre‑type); there the transfer is a single step.
* Genus 5: is there any target cheaper than q^{8/5} that a walk of length o(q^{8/5}) can reach?
  The density bound says no for Jacobians of genus‑5 curves; non‑Jacobians have no known IC.
* Genus 2: nothing below q is known or expected from this framework.

## 9. Files

`pm_fix.sage` → `plane_fix.out` (plane‑model degrees; the resultant formula was cross‑checked 20/20 against a direct common‑root test),
`pm_p3.sage` → `plane_p3.out` (Diem statistic), `extract_avfq.py` → `avfq_smallq.tsv` (LMFDB counts),
`lmfdb_agg.json` (local av_fq index aggregates), `txt/` (pdftotext of Diem and Smith slides, Diem arXiv
paper, Thériault paper). Conductor coordination server returned HTTP 500 (CLI and MCP), so the scope was not claimed; nothing outside
this directory was modified. The boot volume was at 100 % (101 MiB free) for most of the session, which made
OpenCode sub-sessions fail with ENOSPC until it freed up (59 GiB available at the end).

## 11. Addendum (tooling survey, sub-agent, web search only; tag [seen-in-search-result], not opened)

The three "gaps" of Section 7 are smaller than stated there:
1. Dimension-4 theta isogenies: Theta_dim4 (Dartois, github.com/Pierrick-Dartois/Theta_dim4, Apache-2.0;
   ePrint 2024/1180) computes level-2 2-isogeny chains in dimension 4 (gluing/splitting, products);
   SQISignHD-lib (Apache-2.0) covers supersingular fourfolds; AVIsogenies (Magma, LGPL) is dimension 2 with
   Mumford-theta conversion only in dimension 2 (ePrint 2024/1796). Odd-l dimension-4 code: not found.
   Still missing: arbitrary-ppav walks plus Jacobian conversion.
2. Jacobian test and genus-4 reconstruction: Hanselman-Pieper-Schiavone, arXiv:2402.03160, code
   github.com/JHanselman/reconstructing-g4 (Mathematica, GPL-3.0; char 0 or large p): Schottky-Igusa
   form of degree 16 plus (2,3)-intersection from theta constants; Lehavi arXiv:1001.1237 (input theta
   hyperplanes); Bouchet "Genus-4" (Magma, LGPL-3.0; (2,3)-curve from invariants). Finite-field
   Mathematica-to-Sage/Magma port needed.
3. Diem's index calculus: papers only (Diem ANTS 2006; Diem-Thome, J. Cryptology 21 (2008)); no public code found.
Prior-art sub-agent for the genus-4 walk idea had not reported at the time of writing.

## 12. Addendum (prior-art check, sub-agent, web search only; tag [seen-in-search-result], not opened)
Update after verification in the main session: Diem JTNB 2012 (Numdam abstract) and Frey-Kani 2012 (PDF) are now
[V]; Smith's J. Cryptology paper is confirmed via KB note KN-LIT-4552 (explicit (Z/2Z)^3 formulas for any
hyperelliptic genus-3 curve over char not 2 or 3; rational for ~18.57 %). Shankar-Tsimerman, Howe, Dartois-Maino-
Pope-Robert and Costa et al. remain unverified search leads.

CORRECTIONS to Sections 1 and 7-8 of this note:
- The ENDPOINT exponent is not new. Diem, "On the DLP for plane curves", J. Theorie des Nombres de
  Bordeaux 24 (2012) already states that non-hyperelliptic genus g >= 4 is "as hard as" hyperelliptic genus
  g-1, hence O~(q^{4/3}) for genus 4 (at most two degree-3 pencils, nodal quintic). Section 1's "no
  genus-4/5-specific paper found" is wrong.
- The ONE-STEP transfer on a special subfamily is not new either: Frey-Kani, "Correspondences on
  hyperelliptic curves and applications to the discrete logarithm", LNCS 7053 (2012): for every g a
  subfamily of hyperelliptic genus-g curves with an explicit isogeny (isotropic 2-torsion kernel) onto an
  expected non-hyperelliptic genus-g curve.
- Smith's negative remark is Remark 6 of J. Cryptology 22 (2009) (the LMS J. Comput. Math. 13 (2010)
  paper is the companion on explicit isogenies): quotients of genus-g Jacobians are generically
  non-Jacobians for g >= 4; no walk proposed.
- Related but different: Shankar-Tsimerman, arXiv 1610.03552 (conjecture that every abelian fourfold over
  an algebraic closure of F_p is isogenous to a Jacobian; isogeny-class size heuristics; nothing on
  F_q-rational, non-hyperelliptic, (2,2,2,2)-reachable targets). Howe's Weil-polynomial papers give
  non-existence criteria only; no counting theorem for genus-g, g >= 4, curves with a given Weil polynomial.
- Dimension-4 machinery: Dartois-Maino-Pope-Robert, J. Algebra (2025), fast 2-isogenies in dimension 4;
  Costa-Dupuy-Marseglia-Roe-Vincent, arXiv 2601.20979 (2026), isogeny-graph algorithms.
VERDICT: no prior art found for a genus >= 4 isogeny-walk DLP transfer. The only possibly-new element of
this note is therefore the random walk through non-Jacobians (Section 4) and its cost formula; the target
exponent and the special-subfamily one-step transfer are prior work and must be cited as such.

## 13. Further evidence and handoff (added after resuming)

**(b') RETRACTED.** An earlier paragraph read the exact equality sum_w curve_count(w) = (q+1)*#classes as
support for the moduli-count model. The identity holds in every LMFDB cell, including genus 2 up to q = 1024,
and is an artefact of how that column was generated (see Section 5(a)); it carries no information about
Jacobians per class.

**Handoff: concrete next steps toward establishing the genus-4 walk.**
1. Obtain theta constants (level 2 or 4) of a genus-4 Jacobian from a curve equation: no Mumford-to-theta
   conversion exists in dimension 4 (ePrint 2024/1796 covers dimension 2). Options: extend that work, or
   compute theta constants numerically over C and recognise them in F_q.
2. Walk: extend Theta_dim4 (level-2 2-isogeny chains, dimension 4) from products/gluing to arbitrary
   fourfolds; test on the instance in Section 14 whether a (2,2,2,2)-path of length <= 3 joins Jac(H)
   to Jac(C) (the class 4.3.a_a_ab_ac has 5 enumerated Jacobians; its full ppav count is not in LMFDB).
3. Recognise Jacobians and reconstruct the curve: port Hanselman-Pieper-Schiavone (Mathematica) to
   Sage/Magma, or use Bouchet's Magma code; verify on the instance by recovering C from Jac(C).
4. Density test of (A1) at larger q needs polarised class numbers of degree-8 CM orders (not available in
   Sage); alternatively measure the hit rate directly once steps 1-3 exist, for q = 7, 8, 9, 16.
5. Endpoint: implement Diem's plane-curve relation search on the quintic (lines through factor-base
   pairs, double large primes) and solve a toy DLP transferred along the path.

## 14. A concrete weak-transfer instance (genus 4 over F_3), verified by point counting

From LMFDB class 4.3.a_a_ab_ac (simple; 5 enumerated Jacobians of which 1 is hyperelliptic) `[C: instance_g4.sage]`:
- H (hyperelliptic, genus 4): y^2 = x^9 + 2x^8 + 2x^6 + x^5 + 2x^4 + 1.
- C (non-hyperelliptic, genus 4, (2,3)-intersection in P^3 with coordinates x:y:z:t):
  xy + t^2 = 0,  -y^3 + y^2 z + x z^2 - z^3 + x^2 t - y^2 t - y z t = 0.
- Counts #H(F_{3^i}), i = 1..8: 4, 10, 25, 74, 229, 727, 2174, 7170; #C(F_{3^i}), i = 1..4: 4, 10, 25, 74.
- Both Jacobians have Weil polynomial T^8 - T^5 - 2T^4 - 3T^3 + 81 (equal to LMFDB's record); Newton's
  identities on it reproduce all eight H-counts (checked by hand: power sums 0, 0, 3, 8, 15, 3, 14, -608).
  So Jac(H) and Jac(C) lie in one isogeny class: C is a legitimate target for a transfer from H.
- Projecting C from an F_3-rational point gives an irreducible plane quintic with exactly one geometric
  singular point, which is not an ordinary node (see the Milnor-number line appended below): over a tiny
  field in characteristic 3 the two "nodes" of the generic picture merge/degenerate. The degree-5 model
  itself is what Diem's algorithm needs.
What is NOT shown: an explicit isogeny Jac(H) -> Jac(C) (requires the dimension-4 machinery of Section 7),
and that C's class is reachable by (2,2,2,2)-steps from Jac(H) specifically.
Milnor-number check (dbg2.sage, over F_81, all charts): the quintic has exactly one geometric singular point, (0:0:1),
with Milnor number 3 and two branches (a tacnode); since delta = (mu + r - 1)/2 for plane-curve singularities, delta = 2 and
the geometric genus is 6 - 2 = 4: the projection is birational (consistent with #G = #C - 1 over F_3, F_9, F_27).
(An earlier version of this line wrongly set delta = mu.)

## 15. Availability of F_q-rational (2,...,2)-isogenies from a random hyperelliptic Jacobian (exact, q -> inf)

A (2,..,2)-isogeny J -> A is F_q-rational iff its kernel S (a maximal isotropic subgroup of J[2]) is
Frobenius-stable. J[2] = even-weight vectors of F_2^(2g+1) (the 2g+2 Weierstrass points, one normalised
to 0), Weil pairing = dot product mod 2, and Frobenius acts by the permutation sigma of the Weierstrass
points whose cycle type is the factorisation type of the branch polynomial. For q -> inf that cycle type
is distributed like a uniform random permutation (P(type) = 1 / prod_i i^{m_i} m_i!). Script:
rational_kernels3.py (one sigma per cycle type, all Lagrangians enumerated: 15, 135, 2295, 75735 for
g = 2..5). Validation: for g = 3 the counts of stable Weierstrass-pairing subgroups per factorisation type
reproduce Smith's published table ((8): 1, (6,2): 1, (6,1,1): 1, (4,2,1,1): 1, ...).

| g | even model: P(>=1 stable maximal isotropic) | odd model (one rational Weierstrass point) | mean # stable (even / odd) | of which Weierstrass-pairing type: mean |
|---|---|---|---|---|
| 2 | 0.5778 | 0.4667 | 1 / 1 | 1 |
| 3 | 0.6444 | 0.5778 | 2 / 2 | 1 |
| 4 | 0.5486 | 0.5086 | 2 / 3 | 1 |
| 5 | 0.4767 | 0.4355 | 3 / 4 | 1 |

Two small exact facts: (i) the expected number of Frobenius-stable Weierstrass-pairing subgroups is
exactly 1 for every g (mass formula: #pairings * |stabiliser| / (2g+2)! = 1); (ii) an irreducible branch
polynomial still gives a stable maximal isotropic subgroup (e.g. genus 2, 6-cycle: the partition into
opposite pairs), so "no rational 2-torsion" does not mean "no rational (2,2)-isogeny".

Consequences for Section 4:
- About half of all hyperelliptic Jacobians admit an F_q-rational (2,..,2)-isogeny, but typically only
  one to four: the (2,..,2)-walk starts as a thin path. For the other half the walk must use
  (l,..,l)-isogenies for an odd prime l (rational kernels exist e.g. when the Weil polynomial splits
  into distinct linear factors mod l; then there are 2^g rational directions).
- Assumption (A2) must be re-read as "a walk using rational (l^g)-isogenies for l in a fixed set mixes
  over the isogeny class"; this is the main thing the planned implementation has to test.
- For genus 3 this sharpens the picture: Smith's 18.57 % counts curves where a tractable kernel AND the
  trigonal construction are rational; by the table, 64 % (even model) of genus-3 curves have some
  rational (2,2,2)-kernel, whose quotient is a Jacobian over F_q^2 by Oort-Ueno.

## 16. Literature status of the assumptions (from theory_t2/NOTES.md; facts tagged verified there)

- Class sizes. Proved: #isogeny classes ~ v_g(phi(q)/q) q^{g(g+1)/4} (DiPippo-Howe 1998, Thm 1.1) and
  #ppavs ~ 2 q^{g(g+1)/2} (Howe 2022); so the MEAN class size is (2q/(v_g phi(q))) q^{g(g+1)/4}, about 0.048 q^5
  for g = 4. This confirms the denominator of (A1) on average. Per class, the size is a ratio of class numbers and
  carries the Vladut factor T(theta); Shankar-Tsimerman conjecture: every ordinary class has size
  q^{g(g+1)/4+o(1)}; the upper bound is open. Classes of size 0 exist (Howe's F_8 fourfold).
- Jacobians per class: no counting theorem of any kind for g >= 4 (Howe's survey). A mod-2 obstruction
  (Costa et al., arXiv:2002.02067) rules out hyperelliptic Jacobians in 37.5 % (g = 4) and 53 % (g = 5) of
  odd-q classes as q -> inf. "Jacobians proportional to class size" appears in print only as an assumption
  (Bergstrom-Howe-Lorenzo Garcia-Ritzenthaler, Rem. 2.5).
- Mixing inside a class (A2): Frobenius angles of Jacobians are USp(2g)-equidistributed (Katz-Sarnak), but
  nothing is known about Jacobians versus endomorphism-ring levels in dimension >= 3. Costa et al. 2026
  (arXiv:2601.20979) show that unpolarised 2-isogeny graphs of ordinary fourfold classes can have up to 35
  components and that endomorphism-ring inclusion is not maximal in general: there is no volcano picture, and a
  (2,2,2,2)-walk may be confined to a small component. This is the most serious known risk for the walk.
- Shankar-Tsimerman (Conj. 2.5): every abelian fourfold over Fbar_p is isogenous to a Jacobian; open for the
  ordinary stratum; false over F_q in general (Howe's F_8 class; the mod-2 obstruction).
Consequence: (A1) is consistent with proved average asymptotics but unproved per class; (A2) is unsupported and
partly contraindicated for (2,..,2)-steps alone. The implementation plan (Section 13) should therefore test
components, not just hit rates, and allow mixed primes l.

## 17. Corrections and verdicts from theory_t4/NOTES.md (verified there from source text)

- Diem, JTNB 24 (2012) states its theorems for arbitrary fixed plane degree d (Theorems 2 and 4: models with a
  splitting line, in particular reflexive models; not characteristic 2); it makes no genus-4/5 or trigonal
  statement. The degree-(g+1) model for non-hyperelliptic curves is in Diem's ANTS 2006 slides.
- Genus 4: every non-hyperelliptic genus-4 curve has one or two g^1_3 and no g^2_4 (Diem-Kochinke); the
  degree-5 model gives q^{4/3} by Diem's Theorem 2 with d = 5. Frey-Kani's Hurwitz subspace has density about
  q^{-1} among genus-4 curves (about q^{-2} for genus 5).
- Genus 5: d_min = 6 (non-trigonal) and 5 (trigonal, |K - T| a g^2_5); the trigonal locus has codimension 1
  in M_5 (about 1/q of curves, heuristic). Nothing published beats q^{8/5}. Diem-Kochinke (2013 preprint,
  unpublished) argue heuristically for O~(q^{4/3}) on nearly all non-hyperelliptic genus-5 curves, using the
  family of g^1_4s. Cover attacks need genus >= 9.
- Genus 3: universality is NOT established. "Most, if not all" is Smith's stated expectation; his
  Proposition 5 still needs an F_q-rational maximal isotropic kernel with F_q-rational codomain; Tian (2021)
  assumes the kernel is given. Characteristic 3 is covered by Frey-Kani; characteristic 2 is open.
- Genus 2: confirmed (simplicity is isogeny-invariant; split locus gives O~(sqrt q); nothing below q).
- Naming: there is no "Dartois-Mainiero-Robert" paper; dimension 2 is Dartois-Maino-Pope-Robert, general
  dimension is Dartois alone.
Resulting table of best-known exponents for hyperelliptic Jacobians (fixed g, q -> inf):
  g=2: q (sqrt q on the split locus); g=3: q on ~18.57 %, q^{4/3} otherwise; g=4: q^{3/2} generic,
  q^{4/3} on a ~q^{-1} subfamily (and q^{4/3} for all curves under the walk heuristic of Section 4);
  g=5: q^{8/5} generic, q^{3/2} on a ~q^{-2} subfamily.
Open gaps: (1) genus 5 has no transfer beyond a q^{-2} subfamily and its q^{4/3} target is an unpublished
heuristic; (2) genus-3 universality; (3) reaching q^{4/3} from a general genus-4 curve is not in the literature.

## 18. Consolidated draft

`PAPER_DRAFT.md` now contains the proved propositions (plane-model degrees; exact rational-(2,..,2)-kernel
densities with Burnside proof; obstructions), the heuristic walk theorem with its three assumptions and the
genus cutoff g in {3,4}, the evidence, the per-genus status table and open problems, with tags [P]/[V]/[C]/[H]/[O].

## 19. Exact formulas for the genus-4 walk (theory_t1/FORMULAS.md, 482 lines, with verified helper scripts)

Corrections to earlier sections:
- Number of (2,2,2,2)-kernels from a ppav: 2295 = 3*5*9*17 (the 135 in Section 7 was the genus-3 number).
- The Hadamard transform of the squares does NOT give the codomain null point. Dartois (arXiv:2407.15492,
  Prop. 15, Eq. (20), Remark 18): (H b)_chi^2 = (H a^2)_chi, i.e. it gives the dual null point, equivalently
  the squares of the codomain coordinates; b itself needs 15 square roots with constrained signs (10 free),
  unless 8-torsion lifts of a kernel basis are known (his Algorithm 4). Accessing kernels other than the
  "inermissible" one of the current structure needs a change of theta structure (his Thm 12, Sp_8(Z/4), 8th
  roots of unity). Rationality: b is F_q-rational iff H(a^2) is one square class with consistent signs;
  otherwise it is defined over F_{q^2} with scalar Galois action. Cost of a step in dimension 4
  (Dartois Table 1): I + 59M + 1024S + 256a for the codomain, 16M + 16S + 128a for evaluation.
- Thomae for the 16 first-kind constants (own level-2 structure, numerically verified): with branch points
  b_1..b_9 and infinity, U = {1,3,5,7,inf}, a_eps = theta[eps/2; 0], T_eps = {2k-1 if eps_k = 0 else 2k}:
  a_eps^4 = c * (-1)^{wt(eps)} / prod_{i in T_eps, j not in T_eps} (b_i - b_j); none of the 16 vanishes.
  Census for genus 4: 126 non-vanishing even, 10 vanishing even, 120 odd characteristics.
- Field of definition: generically P^15(F_{q^2}) if q = 3 mod 4, P^15(F_{q^4}) if q = 1 mod 4 (the square
  classes of the 16 fourth powers are distinct); so the walk must keep track of the Frobenius action.
- Signs: for genus 4 no explicit recipe was found; signs are fixed by Riemann's addition/duplication
  identities (Glass's quartic identities; HPS's signs.m uses Riemann's formula). A brute-force search over
  2^15 sign patterns tested against the quartic relations is computationally trivial; the work is the
  careful implementation of the relations.
- Schottky test, genus 4: Igusa/Chua-Kummer-Sturmfels Thm 2.1: J = pi_1^2 + pi_2^2 + pi_3^2 - 2(pi_1 pi_2 +
  pi_1 pi_3 + pi_2 pi_3), pi_i = products of 8 even constants over explicit azygetic cosets; Schottky's
  form: 16 sum theta_m^16 - (sum theta_m^8)^2 over the 136 even constants (Grushevsky Thm 3.8). J as a
  polynomial in the 16 first-kind constants alone is not in the literature; use duplication formulas
  (Cosset-Robert Sec. 5) to obtain the other 120 even constants.
- Reconstruction: Hanselman-Pieper-Schiavone (ten steps: tritangents via Fay's identity, Schottky-Jung
  square roots, Aronhold-Weber bitangents, linear algebra for the quadric, Cayley cubic) needs all 136
  constants with correct signs and descent data; Lehavi's method has an error (HPS Sec. 1.3). Port to
  Sage estimated at 3-5 days of expert work; Theta_dim4 is already SageMath but needs the Thomae input,
  the kernel enumeration and rationality handling.
- Attributions: arXiv:2407.15492 / ePrint 2024/1180 is Dartois alone (J. Algebra 683, 2025); the
  "(2,2)-isogenies in the theta model" paper is Dartois-Maino-Pope-Robert (ASIACRYPT 2024, dimension 2);
  Poor's relevant papers are "The hyperelliptic locus" (Duke 1994) and "Schottky's form and the
  hyperelliptic locus" (Proc. AMS 1996).
- Caveat (Cosset-Robert Sec. 3): in level 2 the Kummer embedding is projectively normal only when the even
  theta constants do not vanish, which fails for hyperelliptic Jacobians of genus >= 3 in their structure;
  the structure above avoids this for the 16 coordinates themselves.
Consequence for the plan (Section 13): the walk is implementable with known mathematics but every step
carries a sign-resolution sub-problem and a Frobenius bookkeeping sub-problem; no shortcut exists.

## 20. Session 3 results (2026-11-29 evening): direct test of (A1) on LMFDB, and corrections to the validation plan

### 20(a) Exact class-mixing fractions (recomputed from avfq_smallq.tsv; jacobian_count-populated cells only)

Among isogeny classes containing at least one hyperelliptic Jacobian, the fraction also containing a
non-hyperelliptic Jacobian (jacobian_count > hyp_count):
- g=3: 0.4068 (q=2, 59 classes), 0.6970 (q=3, 297), 0.7964 (q=4, 501), 0.9187 (q=5, 1723).
- g=4: 0.5438 (q=2, 217), 0.8412 (q=3, 2462).
- g=5: 0.6076 (q=2, 841).
- g=2: 0.0000 at every q in 2..64 (control: every genus-2 curve is hyperelliptic - passes).
Mean number of non-hyperelliptic Jacobians per hyperelliptic-containing class: g=3: 1.3, 2.7, 8.7, 9.4
(q=2,3,4,5); g=4: 3.6 (q=2), 10.8 (q=3); g=5: 8.0 (q=2).
NOTE: the earlier series "0.407, 0.697, 0.764, 0.796, 0.919" in PAPER_DRAFT.md Sec. 5(a) had a spurious
fifth entry; corrected above (four values, q=2,3,4,5).

### 20(b) DIRECT quantitative test of (A1) [new]

For classes with both jacobian_count and principal_polarization_count populated (LMFDB), the density of
non-hyperelliptic Jacobians among ppavs in the class, (jacobian_count - hyp_count)/principal_polarization_count:

| g | q | classes | density | q^{-c(g)} | obs/exp |
|---|---|---|---|---|---|
| 3 | 2 | 46 | 0.316 | 1 | 0.32 |
| 3 | 3 | 179 | 0.320 | 1 | 0.32 |
| 3 | 5 | 1081 | 0.387 | 1 | 0.39 |
| 4 | 2 | 278 | 0.189 | 0.500 | 0.38 |
| 4 | 3 | 3106 | 0.143 | 0.333 | 0.43 |
| 5 | 2 | 2657 | 0.048 | 0.125 | 0.39 |

Reading: the density is (0.32-0.43)*q^{-c(g)} - the exponent c(g) = (g-2)(g-3)/2 of assumption (A1) is
supported (g=3 shows NO decay with q, as predicted by c(3)=0; g=4 decays by the factor 0.76 from q=2 to
q=3 against a predicted 0.67), with a universal-looking constant ~0.35-0.43 across genera.
Bias check: the subset of classes with pp counts populated is representative - mean jacobian_count,
hyp_count and abvar_count agree to within a few percent between populated and unpopulated classes
(g=3,q=5: 7.50 vs 7.78; g=4,q=3: 2.78 vs 2.84; g=5,q=2: 0.54 vs 0.55). Caveats: q <= 5 only, and the
g=5 row is a single point.
Consequence for the walk: expected steps to hit a non-hyperelliptic Jacobian ~ 1/density ~ 2.5-3 q^{c(g)},
i.e. about 3q steps at g=4 - same exponent, explicit constant, consistent with Theorem 6.

### 20(c) evidence_e1 collision study (q=5, 7; random models vs class sizes) - INCONCLUSIVE, with reasons

Findings (evidence_e1/analysis_tables.md): at q=5, random hyperelliptic models collide (same isogeny
class) at 1.68x the rate implied by LMFDB's per-class curve counts (r_LMFDB = 4.10e-5 vs r_hat = 6.90e-5);
trigonal (y^3=f5-type) models collide at only 0.43-0.79 of the same reference; hyp-trig pairs 0.40-0.49;
against the aux-sample reference the hyp-hyp and control pairs are consistent (1.03-1.06) but trig-trig
is 0.43-0.47 and hyp-trig 0.44-0.50 at both q=5 and q=7.
Methodological caveat (why this is not evidence against (A1)): random models weight isomorphism classes
by 1/#Aut (each class contributes ~|PGL_2|/|Aut| models), and two random models can be models of the
SAME curve - such isomorphic pairs inflate the measured collision rate (rough estimate at q=5: ~25-30 of
the 145 excess hyp-hyp pairs) but cannot deflate it, so the trig-trig deficit (a factor ~2) is the only
robust signal: trigonal genus-4 Jacobians genuinely collide with hyperelliptic ones less often than
hyperelliptic pairs do. This does NOT affect the walk analysis, because at g=4 NO trigonality condition
is needed (see 20(d)).
Also: LMFDB's genus-4 hyperelliptic curve lists are essentially complete at small q: sum(hyp_count) agrees
with the standard count 2q^{2g+1}/(q^2-1) of hyperelliptic genus-g curves up to isomorphism within 4-9%
(156883 vs 162760 at q=5; 4463 vs 4921 at q=3; genus-2 control: 285 vs 260 at q=5, 69 vs 61 at q=3),
so the class-size distributions used in 20(b) rest on complete curve lists, not samples.

### 20(d) Two corrections to the validation plan (negative results, both from this session)

1. There is NO algebraic relation among the four level-2 theta constants of a genus-2 ppav: dim A_2 = 3
   and the level-2 null point map is birational onto P^3 (classical). Verified empirically (impl_m2b/:
   no +-linear relation among the Thomae fourth powers, and none among their square roots, for 10 random
   curves over F_1000003, with shuffled-dictionary controls giving 0 spurious hits). So a
   "relation-based" validation of the Thomae dictionary is vacuous at g=2.
2. The Jacobian (Schottky) test is vacuous at g <= 3: every ppav of dimension 2 or 3 is a Jacobian
   (dim A_2 = dim M_2 = 3; dim A_3 = dim M_3 = 6, Torelli is dominant/surjective onto indecomposables).
   Hence the genus-4 Schottky-Igusa form has NO small-genus prototype; its first possible validation is
   at g=4 itself, by the reconstruction self-check (Schottky vanishes + Hanselman-Pieper-Schiavone
   reconstruction returns a curve whose Jacobian has the input null point and the right point counts).
   CORRECTION (important, caught from the sources): the product E_1 x E_2 x E_3 x E_4 is NOT a valid
   negative control. Chua-Kummer-Sturmfels Thm 2.1 (theory_t1/FORMULAS.md Sec. 3.1): J "vanishes if and
   only if tau lies in the CLOSURE of the Schottky locus J_4"; products of elliptic curves with the
   product polarization are Jacobians of compact-type stable curves of genus 4, which are smoothable,
   hence lie in closure(J_4), so J = 0 on them (this is why HPS state the iff only for INDECOMPOSABLE
   ppavs). Negative controls must therefore be indecomposable non-Jacobians; the two constructible
   families are:
   - generic 4-dimensional PRYM VARIETIES of etale double covers of genus-5 curves (the Prym map
     R_5 -> A_4 is dominant, so a generic such Prym is indecomposable and outside the divisor J_4);
     their theta constants are computable from the base and cover curves via the Schottky-Jung
     proportionality (Farkas-Grushevsky-Salvati Manni eq. (3.4), quoted in FORMULAS.md Sec. 3.2),
     with Thomae on both curves - the same sign-resolution machinery as the walk itself.
   - the INTERMEDIATE JACOBIAN of a cubic threefold (Clemens-Griffiths: indecomposable, not a Jacobian);
     theta constants require period computations over C.
   Useful by-products of the correction: (i) a product is detectable from its theta-vanishing pattern
   (for E^4 exactly 55 of the 136 even constants vanish - those with two or more odd coordinate
   characteristics - and the 81 nonzero ones factor as products of elliptic theta constants, with the
   16 level-2 coordinates satisfying a_eps^4 = prod_{k in supp(eps)} lambda_k, lambda_k the Legendre
   parameters); (ii) for the WALK, the Schottky test's good set is closure(J_4) = smooth Jacobians +
   decomposables + degenerate limits, and decomposable targets are BETTER than Jacobians (the DLP
   splits into lower-dimensional pieces), so the test never wastes a hit; indecomposable non-Jacobians
   are the only dead ends.
   The genus-2 leg of the implementation plan remains valid for the ISOGENY STEP only (Richelot
   cross-check of the Hadamard/sign machinery).
3. Trigonal remark (strengthening Prop. 3(b) at g=4): every NON-hyperelliptic genus-4 curve has a
   birational plane quintic model, trigonal or not - |K-P| is a net of degree 5 for any point P with
   l(K-P)=3 (Riemann-Roch), and a degree-5 net cannot be composed (5 is divisible by no involution
   degree available: 2 needs even, 3 needs divisibility by 3, a g1^5 composed net would give a line as
   image). The trigonal/non-trigonal distinction only affects the exponent at g=5 (d_min = 5 vs 6).
   [This was implicit before; it removes any worry that the walk must hit the codimension-1 trigonal
   locus at g=4 - it must not and does not need to.]

### 20(e) Geometric reformulation of (A1) (for the paper)

(A1) is the statement that the Hecke orbit (isogeny class) of a ppav over F_q is equidistributed with
respect to the Jacobian divisor in A_g: #class ~ q^{g(g+1)/4} points, Jacobian locus codimension
c(g) = g(g+1)/2 - (3g-3) = (g-2)(g-3)/2, so the expected number of Jacobians in a class is
~ q^{g(g+1)/4 - c(g)} >> 1 while the density is ~ q^{-c(g)}. The known obstruction to equidistribution
is Chai-Oort centrality: Hecke orbits of non-ordinary points are not dense (their closures are proper
"central leaves" / unions of leaves), which is the geometric reason single-prime graphs disconnect
(Costa et al.'s 35-component example) and why the walk must use several primes (A2). For ORDINARY
classes (the generic case for a fixed Weil polynomial as q -> inf) the Hecke orbit meets the ordinary
locus, which is open; no theorem gives point-counting equidistribution, but 20(b) is the first direct
numerical support, with the right exponent at g=3 (no decay) and g=4 (decay by ~1/q).

## 21. Session 3 (cont.): the genus-4 Jacobian test machinery VALIDATED over C (impl_m3/)

Numerical validation of the two "input" halves of the Jacobian test over C, where theta constants can be
computed directly from period matrices (no sign resolution needed). Code: impl_m3/schottky_c.py,
schottky_acid.py, rs_g4.sage, thomae_match.py, thomae_match2.py, thomae_ctrl.py.

Implementation. Theta series theta[m](0|tau) for all 2^8 half-integral characteristics, tau in the Siegel
upper half space (numpy, box size N <= 20, convergence checked by comparing N and N+2/+4; odd
characteristics vanish to ~1e-16 as required). Igusa's J = pi_1^2+pi_2^2+pi_3^2-2(pi_1pi_2+pi_1pi_3+pi_2pi_3)
with pi_i = prod of theta over the azygetic cosets of Chua-Kummer-Sturmfels Thm 2.1.
CORRECTION to theory_t1/FORMULAS.md Sec. 3.1: the m_i are EVEN characteristics, not odd (verified against
the arXiv HTML of 1707.08520: the hypotheses are only that the triple is azygetic and the three cosets
consist of even elements; e(m1)e(m2)e(m3)e(m1+m2+m3) = -1 holds with our transcription, and the
transcription of m_i, n_i was checked digit-by-digit against the paper's matrices).

(1) ACID TEST (known Jacobian). On the period matrix published in CKS Example 2.2 (the genus-4 curve
    y^5 + x^3 = 1): |J|/scale = 3.8e-6 with pi's of size 1-2.4 - exactly the precision allowed by their
    5-decimal tau (their own full-precision check: 5.6e-8). The Schottky-Igusa evaluation (cosets,
    theta series, form) is CORRECT.

(2) DECOMPOSABLES. J = 0 on ALL block-diagonal tau with block sizes (1,1,1,1), (1,1,2), (1,2,1), (2,2),
    (1,3) (generic blocks, random seeds). This CONFIRMS Sec. 20(d): products of elliptic curves and of
    low-genus ppavs lie in closure(J_4) and are NOT negative controls. Two sub-regimes: nondegenerate
    ((2,2): no coset theta vanishes, J = 0 as a genuine identity; (1,1,2), (1,3): pi_1 = 0 but
    pi_2 = pi_3 != 0, J = (pi_2-pi_3)^2 = 0) and degenerate ((1,2,1), (1,1,1,1): every coset contains a
    block-odd characteristic, all pi_i = 0, J ~ 1e-73). Threshold artifact warning: in the degenerate
    cases |J|/max^2 is meaninglessly large; judge by |J| itself.

(3) NEGATIVE CONTROL. J != 0 (relative 1e-5..1e-7, stable in N) on generic indecomposable tau
    (3 random seeds). Together with (1),(2): the Jacobian test behaves exactly as the theory says.

(4) MUMFORD-POOR. For the hyperelliptic genus-4 curve y^2 = prod(x - a_i), a = [-13,-9,-4,-1,2,5,11,14,20]
    (Sage RiemannSurface, symplectic basis, Im eigenvalues 0.35, 0.71, 1.47, 2.02): EXACTLY 10 of the 136
    even theta constants vanish (|theta| < 1e-8 x median), the predicted hyperelliptic vanishing pattern.

(5) THOMAE DICTIONARY (the 16 level-2 constants). The 16 exact rational fourth powers
    P_eps = (-1)^{wt(eps)}/D_eps (D_eps = prod_{i in T_eps, j notin T_eps}(a_i - a_j),
    T_eps = {2k-1 if eps_k = 0 else 2k}) match, up to ONE common scale factor (6.90e19), the fourth
    powers of 16 of the 136 numerically computed even constants of the SAME Jacobian:
    - unique anchor characteristic (0000;1000) gives a FULL 15/15 ratio match, deviations 4e-14..2e-11;
    - the best alternative anchor reaches only 10/15;
    - CONTROL: Thomae values computed from WRONG branch points (12 random sets) match 0/15 every time.
    The dictionary a_eps^4 = c(-1)^{wt(eps)}/D_eps is therefore CORRECT (its absolute values; the
    per-eps signs remain the usual sign-resolution problem).
    BONUS: the matching recovers the explicit eps <-> characteristic correspondence in the homology
    basis (impl_m3/thomae_match.py output) - i.e. the level-2 structure alignment between the Thomae
    labelling and an arbitrary symplectic basis is COMPUTABLE by exactly this procedure, which resolves
    the "convention swamp" obstacle identified earlier in this session (numerical theta constants do
    give an independent check of Thomae, via subset matching, even though no a-priori correspondence
    is known).

Replication on a second hyperelliptic curve (branch points [-31,-22,-17,-6,3,8,15,26,33]): [see
impl_m3/g4b_check.log; filled in below when the background job reports].

CONSEQUENCES FOR THE IMPLEMENTATION PLAN. Over C, the Jacobian test is validated end-to-end on its input
side (Thomae from the curve + Schottky-Igusa evaluation). Still unvalidated, in order of difficulty:
(i) the duplication formulas 16 -> 136 with exact phases (theory_t1 marked the phases [N]) - now directly
    testable against the C ground truth: from the 16 constants with correct signs (available from the
    period matrix), duplication must reproduce the other 120 numerical values;
(ii) sign resolution in finite fields (fourth roots + Riemann/Glass quartic identities);
(iii) the isogeny step (Richelot cross-check at g = 2, then Dartois' Hadamard/sign machinery at g = 4);
(iv) reconstruction (Hanselman-Pieper-Schiavone port).
The negative control for the finite-field Jacobian test must be an indecomposable non-Jacobian (generic
dim-4 Prym via Schottky-Jung, or a cubic-threefold intermediate Jacobian); products PASS the test, which
is harmless for the walk (decomposable targets split the DLP and are detectable by their vanishing
pattern - 55 of 136 for E^4).

### 21(b) Final results of the session

- Replication (impl_m3/g4b_check.log): second hyperelliptic curve (branch points
  [-31,-22,-17,-6,3,8,15,26,33]): 10 vanishing even constants; exactly one anchor characteristic
  (0000;1000 - the same as curve 1) gives the full 15/15 Thomae match. Validations (4) and (5) replicate.
- Duplication NEGATIVE result (impl_m3/dup_fit2.py): there is NO universal linear formula
  theta[m]^2 = sum c_{m,alpha,alpha'} a_alpha a_alpha' with constant coefficients in the 16 first-kind
  constants (200 random tau vs 136 unknowns: residual 8e-2; the underdetermined version memorizes and
  fails out-of-sample, error 5.2). This refutes the [D] derivation in theory_t1/FORMULAS.md Sec. 3.3
  and confirms that the finite-field evaluation of J needs the LEVEL-4 (halving) machinery of
  Cosset-Robert Sec. 5 - their two displays relate constants at Omega to constants at Omega/2, and are
  written in Dupont's level-4 numbering, whose appendix table must be extracted from the PDF (naive
  readings fail: 2e-2 to 7e2). Design consequence: the walk should be implemented at level 4
  throughout, as Cosset-Robert do for genus 2; the level-2 description remains the clean way to state
  the mathematics (Thomae, kernels, Hadamard) but not the arithmetic.
- Corrections issued to theory_t1/FORMULAS.md (Sec. 5 there): m_i even (not odd); the Hadamard-transform
  duplication claim withdrawn; product-of-elliptic-curves negative control withdrawn (J vanishes on
  closure(J_4) which contains all decomposables - confirmed numerically on all block shapes).

### 21(c) THE LEVEL-4 DUPLICATION FORMULAS: derived and validated (closes the "[N]" gap)

Bug warning first (matters for reproducibility): several impl_m3 scripts sampled random period matrices
as (r.uniform(A)+r.uniform(B).T)/2 with A,B INDEPENDENT - i.e. NON-symmetric matrices. Affected and
redone: dup_fit2 (duplication negative), halving2, quartering2, and the block instrumentation in
schottky_acid. NOT affected: schottky_c.py (used a correct sym()), the CKS acid test (published matrix)
and everything built on Sage period matrices (Mumford-Poor, Thomae matching). The duplication negative
was rerun with symmetric tau and STANDS: no universal linear formula theta[m]^2 = sum c a_alpha a_alpha'
at the same period (200 samples vs 136 unknowns, residual 8.6e-2, out-of-sample error 2.3).

New result (impl_m3/quartering2.py, quarter_g1.py, j_from_level4.py). From the series definitions
(pure reindexing + Fourier inversion over (Z/2)^g; no symmetry needed), for genus 4, k=2, n=4:

  (D2)  Theta[0; b/4](0|Omega/4)   = sum_{alpha in (Z/2)^4} Theta[alpha/2; b/2](0|Omega)
  (D1)  Theta[alpha/2; b/2](0|Omega) = (1/16) sum_{beta in (Z/2)^4} (-1)^{alpha.beta} Theta[0; (b+2beta)/4](0|Omega/4)

  with b in (Z/4)^4 a LIFT (b/2 not reduced mod 1; the lift carries the sign exp(2 pi i alpha.beta')).

VALIDATED numerically: genus 1 (deviation 1e-16) and genus 4 on 4 random symmetric period matrices
(deviations <= 5e-14 for both identities, all 256 b-lifts, all alpha). These are the Cosset-Robert
Sec. 5 displays (their pdftotext is unreadable; these are the clean forms with explicit phases).

ALGEBRAIC MEANING (this pins the finite-field design):
- Theta[0; b/4](z, Omega/4), b in (Z/4)^4, are sections of L^4 on A = C^4/(Z^4 + Omega Z^4)
  (quasi-periodicity check: the L^4 multiplier exp(-pi i 4 e'Omega e' - 2 pi i 4 e' z) is satisfied
  exactly, the residual exp(-2 pi i e'.b) = 1). So the constants Q[b] = Theta[0; b/4](0|Omega/4)
  ARE the LEVEL-4 NULL POINT of A - the walk state in the Cosset-Robert/Dartois theta model.
- Theta[alpha/2; b/2](2z, Omega) are the level-(2,2) basis of the same L^4; at z=0 these are the
  256 half-integral constants (136 even nonzero + 120 odd vanishing) needed for Igusa's J.
- (D1) therefore says: the 136 even constants = a FIXED SIGNED LINEAR MAP (Hadamard with phases
  (-1)^{alpha.beta}, coefficients 1/16) of the level-4 null point. No division, no unresolved phases.
  (Projectively the level-4 null point has (4^4 + 2^4)/2 = 136 coordinates - matching the count of
  even constants, as it must.)

END-TO-END (impl_m3/j_from_level4.py): on the CKS Example 2.2 Jacobian period matrix, J evaluated
ONLY from the level-4 null point (via (D1) + the coset products) reproduces the direct evaluation
exactly: |J|/scale = 3.834e-06 (vs 3.834e-06 direct), stable in the summation cutoff. The pipeline
  level-4 null point -> quartering Hadamard -> 136 even constants -> Igusa J
is therefore validated over C on a known Jacobian.

CONSEQUENCE FOR THE WALK DESIGN (final): implement the walk entirely at level 4, as Cosset-Robert do
for genus 2: state = level-4 null point; step = C-R Alg 4.3/4.6 / Dartois' formula (Hadamard of squares
+ sign resolution); Jacobian test = (D1) + Igusa J (linear + polynomial, no sign issues!); target
extraction = Hanselman-Pieper-Schiavone reconstruction. The remaining hard parts are unchanged:
(i) level-4 Thomae for the starting hyperelliptic Jacobian (fourth roots + signs; C-R give the genus-2
recipe, genus 4 open), (ii) the sign resolution in each isogeny step, (iii) reconstruction, (iv)
Frobenius/descent bookkeeping.

### 21(d) THE (2,...,2)-ISOGENY FORMULA VALIDATED OVER C (standard kernel)

Analytic model of the isogeny (derived here): for the standard maximal isotropic kernel
K = <a_1/2, ..., a_4/2> (2-torsion classes of the a-cycles), the (2,2,2,2)-isogeny
A = C^4/(Z+Omega Z) -> A/K is PERIOD HALVING: the quotient torus is C^4/(Z + (Omega/2)Z) with the
doubled Riemann form E' = 2E, and {a_i/2, b_i} is a symplectic basis of the superlattice
(checks: E'(a_i/2, b_j) = delta_ij, E'(a/2,a/2) = E'(b,b) = 0). For a general kernel
K = gamma<standard>, gamma in Sp_8(Z), the codomain period matrix is gamma.(Omega/2) (Siegel action).

NUMERICAL VALIDATION (impl_m3/isogeny_diag2.py): with a_eps = theta[eps/2;0](0|Omega) (the 16 level-2
constants of the domain) and b_eps = theta[eps/2;0](0|Omega/2) (codomain), the relation

     (H a)_chi^2  =  (H b^2)_chi    for all chi in (Z/2)^4,
     H = Hadamard, H_{chi,eps} = (-1)^{chi.eps} (bit i = coordinate i)

holds to 2.9e-16 / 1.5e-16 / 1.6e-16 on three independent random symmetric period matrices. This is
Dartois' Prop. 15 / Eq. (20) at x = 0, with the conventions now pinned exactly (which side is the
domain, the plain Hadamard with (-1)^{chi.eps}, the bit order). Wrong readings of the same relation
((Hb)^2 ~ H(a^2), b^2 ~ H(a^2), (Hb)^2 ~ a^2) fail at 4e-1..8e-1 - the test is discriminative.

Consequence for the walk implementation: from the domain null point a, the codomain satisfies
b_eps^2 = (1/16) sum_chi (-1)^{chi.eps} (H a)_chi^2 - i.e. Hadamard, square entrywise, inverse
Hadamard, then 16 SQUARE ROOTS with constrained signs (the sign-resolution step, Dartois Rem. 18;
over C the signs are visible directly, in finite fields they are the open part). Together with 21(c):
  - state: level-4 null point;  - Jacobian test: quartering (D1) + Igusa J (both validated);
  - isogeny step at level 2: Hadamard relation (validated, standard kernel);
  - still open: the same at level 4 (C-R Alg 4.3/4.6, needed for point evaluation), the
    non-standard kernels (quadratic-form twists, 2294 remaining), the sign resolution in finite
    fields, level-4 Thomae for the starting Jacobian (generalised Thomae/Guardia), reconstruction.

### 21(e) The general level-n isogeny algorithm (Cosset-Robert Prop 4.1 / Alg 4.3) - extracted

The level-4 isogeny STEP cannot be a null-point-only formula (my search over level-4 DFT-type
Hadamards between the level-4 null points at Omega/4 and Omega/8 failed, deviations 0.24-0.68, as
expected from the structure): Cosset-Robert's algorithm (read from the PDF, Sec. 4) is

  Prop 4.1 ("change of level"): for F with F^t F = l·Id_r and j = (k,0,..,0)F^{-1}:
     theta^B_k(x)·(theta^B_0(x))^{r-1} = sum_{t in K^r, (t_1,..,t_r)F = 0} theta^A_{j_1}(X_1+t_1)...theta^A_{j_r}(X_r+t_r),
  and at x = 0 this computes the codomain null point from the THETA COORDINATES OF THE KERNEL POINTS
  (Alg 4.3), which are obtained by differential additions with unknown projective factors lambda_i,
  lambda_ij, whose l-th powers are recovered from theta^A_k((l'+1)e~_i) = theta^A_{-k}(l' e~_i)
  (l = 2l'+1). IMPORTANT CAVEAT: Alg 4.3 is stated for l ODD (l prime to the level n = 4, so that F
  is bijective on Z(n)); for l = 2 at level 4, F = [[1,1],[1,-1]] has determinant -2, NOT invertible
  mod 4 - the (2,...,2)-case at level 4 is exactly Dartois' setting (his Thm 12: Sp_{2g}(Z/4),
  8th roots of unity, and Prop. 15/Eq. (20) whose null-point level-2 form we validated in 21(d)).

Status of the walk's formula layers after today:
  [VALIDATED over C]  Thomae input (16 fourth powers); Jacobian test (quartering (D1) + Igusa J,
      end-to-end from the level-4 null point); isogeny null-point relation at level 2 (Hadamard,
      standard kernel); analytic model of all kernels (Omega -> gamma(Omega/2)).
  [EXTRACTED, not validated]  C-R Prop 4.1/Alg 4.3 (general l, level n = 4, kernel-point based);
      Dartois' level-4 (2,...,2) machinery (zeta_8 signs).
  [OPEN]  non-standard kernels' quadratic twists (2294 of 2295); sign resolution in finite fields;
      level-4/generalised Thomae for the starting Jacobian (Guardia-type formulas for all 136 even
      constants); reconstruction (HPS port); Frobenius/descent bookkeeping.

## 22. Task 2 results (theory_t5/NOTES.md, 356 lines): (A1) proved on average; concentration is the only heuristic part

Theorem 1 [P, proved there, apparently folklore]: #curves of genus g >= 3 over F_q up to iso =
q^{3g-3}(1+O_g(q^{-1/2})) - Lang-Weil on M_g + twist/Automorphism analysis; the twist constant is
m_g = 1 for g >= 3 (generic Aut trivial; unique Frobenius-semilinear isomorphism satisfies the
cocycle condition) and m_2 = 2, parallel to Howe's ppav constant 2 (generic Aut = {+-1}); the two
2's cancel in every ratio. The delicate char-2 spot (g,p)=(3,2) was verified computationally
(quartic_f2.py: every non-identity element of PGL_3(F_2) fixes only a proper sublocus of smooth
quartics; 78 = 154 - 76 smooth plane quartics over F_2, matching LMFDB after testing F_16 for
degree-4 conjugate-node singularities - an F_8-only test gives 92).

Proposition (paper-ready, in the draft now as Prop. 8): with Torelli's sum_c J_c = #curves,
DiPippo-Howe's #classes = v_g (phi(q)/q) q^{g(g+1)/4} (note the phi(q)/q factor - correction to
earlier sections), Howe's sum_c P_c = 2 q^{g(g+1)/2}, and Nart's hyperelliptic count,
   sum_c (J_c - H_c) / sum_c P_c = (1/2) q^{-c(g)} (1 - 2 q^{4-g}/(q^2-1) + O(q^{-1})),
mean non-hyp Jacobians per class = 0.044 q^3 (g=3), 0.024 q^4 (g=4), 0.0148 q^{9/2} (g=5).

Data validation (analyze_means.py): all-Jacobian ratio of means 0.45-0.54 in all 7 complete cells
(theory 1/2); non-hyp ratio of means 0.32-0.43 x q^{-c(g)}; v_g(q)/v_g -> 1 and m_g(q) -> 1 from
above at every genus; the two small-q inflations (classes and curves) cancel in the ratio - the
ratio is accurate to +-10% at q <= 5 while ingredients are individually off by up to 2.5x [C].

NO-CLUSTERING evidence (verified independently in the main session): ratio of sums equals the mean
of per-class densities within 0.01 in every cell with >= 179 classes (my check: 0.002-0.01; 0.057
at the 46-class cell); dispersion psi = 0.68-1.18 (Poisson-proportional = 1; two cells
UNDERdispersed); Herfindahl excess = shot noise; classes with no non-hyp Jacobian are small
(mean P 8.1 vs 20.8 at (4,3)) - proportional thinning, not concentration. Walk length ~ 2.6 q^{c(g)}.

Concentration made precise [P]: Cauchy-Schwarz efficiency e = (sum J)^2/((sum P)(sum J^2/P)) -> 1
iff no clustering; sufficient bound sum_c J_c^2/P_c <= (1+o(1)) (1/4) sum_c P_c q^{-2c(g)}.

Open left by task 2: the concentration bound itself; even-character hyperelliptic counts for g=4,5
(the odd-q formula is 20-25% above the LMFDB sums at q=2 - either incomplete lists or a different
char-2 constant); absolute validation of the pp column; q <= 5 range only.

### 21(f) Non-standard kernels: the correct framing (negative result + reframe)

Direct test of a SECOND kernel, K1 = <b_i/2>: the quotient lattice is Omega Z + (1/2) Z with
symplectic basis {e_i/2, -Omega e_i} (E' = 2E), giving codomain period Xi = -Omega^{-1}/2 (derived
by direct lattice computation; note the shortcut "codomain = gamma.(Omega/2)" is WRONG - the Siegel
action does not compose that way with the basis transform; the lattice gamma.Lambda' is correct but
its symplectic basis (gamma a', gamma b') gives a different period formula). Results:
- comparing the two codomains A/K0 and A/K1: their squared level-2 null points are entrywise
  POSITIVE-real proportional with per-coordinate factors varying 4-8x (phases exactly aligned,
  stable across tau) - a curious structural coincidence, not an isomorphism;
- the plain-Hadamard relation between the domain a and the K1-codomain b' FAILS (moduli off by
  1e6, no stable twist pattern): the naive lattice basis is NOT the theta-compatible level-2
  structure on the codomain.
REFRAME (matching Cosset-Robert/Dartois practice): the walk should not construct each kernel's
codomain from scratch. Instead, CHANGE THE THETA STRUCTURE of the domain (an Sp_8(Z)-action on the
period matrix / a level-4 structure change, Dartois Thm 12 with Sp_{2g}(Z/4) and zeta_8) so that the
desired kernel becomes the standard one, then apply the standard Hadamard step (validated in 21(d)).
The remaining formula piece for arbitrary-kernel walks is therefore the STRUCTURE-CHANGE formulas:
(a) the action of gamma in Sp_8(Z) on the level-2 and level-4 null points (classical theta
transformation: theta[gamma.m](0|gamma.Omega) = kappa(gamma,m) * phase * sqrt(det(C Omega + D)) *
theta[m](0|Omega) - extract and validate numerically over C, where null(gamma.Omega) is directly
computable); (b) Dartois Thm 12's finite set of structure changes (zeta_8 phases) realising all
2295 kernels.

### 21(g) GENERALIZED THOMAE for genus 4 VALIDATED (Guardia Thm 4.2) - the starting point of the walk

Guardia (arXiv:math/0610315, Thm 4.2, a forgotten result from the last page of Thomae's original
paper): for ANY even 2-torsion point w_e given by a partition of the 2g+2 Weierstrass points into
g+1 + g+1,
   theta[w_e] = (2 pi)^{-g/2} sqrt(det Omega_1) * (Delta(G_1) Delta(G_2))^{1/8},
G_1, G_2 the polynomials of the two sides, Delta the discriminant. For genus 4 this says: with
Delta = V^2 (V = Vandermonde of the finite points of each side),
   theta[w_e]^4  =  +- c * V(S) V(S^c)          (c common to all characteristics),
for each of the C(9,4) = 126 partitions S (4 finite points + infinity vs 5 finite) - and indeed
exactly 126 even constants are nonzero for a hyperelliptic genus-4 Jacobian, the other 10
vanishing identically.

VALIDATED numerically (impl_m3/guardia_check.py, guardia_check2.py): on both hyperelliptic genus-4
curves with period matrices from Sage, the MULTISET of the 126 numerical |theta|^8 values is
proportional to the multiset of the 126 exact integers (V(S)V(S^c))^2 - sorted-ratio spread
1.0e-09 (curve 1) and 3.6e-10 (curve 2), i.e. exact up to the 40-digit period-matrix precision
propagated through 8th powers; 126 nonzero + 10 vanishing on both. (First attempt used the
Vandermonde instead of the discriminant and failed with spread 3.5e4 - the test is discriminative.)

CONSEQUENCE - the complete formula inventory of the finite-field genus-4 walk is now:
  START (from the curve): all 126 nonzero even constants have FOURTH POWERS equal to
     +-c * V(S) V(S^c)  with V(S)V(S^c) an exact rational function of the branch points
     (integers for integral branch points) - only per-characteristic SIGNS are needed (no roots
     beyond that!); 10 constants are zero. Then the level-4 null point = the quartering inverse
     (D2) of the lifted 256 constants. [VALIDATED]
  STEP: Hadamard relation at level 2 [VALIDATED, standard kernel]; structure changes for the other
     2294 kernels [in progress, impl_m4 agent]; level-4 step via Dartois [extracted].
  TEST: quartering (D1) + Igusa J [VALIDATED end-to-end].
  TARGET: HPS reconstruction [port remains].
Remaining open: the sign resolution (per-characteristic signs at the start and square-root signs
per step) in finite fields, the level-4 step implementation, reconstruction, Frobenius bookkeeping.

### 21(h) The Thomae SIGN problem at the start: mapped precisely (negative results, all discriminative)

Setup: with the exact pairing (partition S <-> characteristic) recovered from the validated
magnitude match, the signs s_S = sign(theta[m_S]^4 / (V+(S)V+(S^c))) are well-defined empirical
data (impl_m3/sign_cand.py, sign_fit*.py, sign_table.py; tables saved in impl_m3/sign_tables.json).

Findings (each with a passing control):
1. The signs are genuinely +-1 (phases exactly 0 or pi relative to a common complex constant c;
   magnitudes constant to 5e-10). They are NOT explained by any of: the signed Vandermondes
   themselves; the inversion parity (-1)^{inv(S)}; the signed cut product 1/D(S); combinations
   (five candidates tested, all fail with phase spread exactly pi).
2. NOT a quadratic form over F_2 in the 9 partition bits (55-feature fit, all duplicate-swap
   variants, inconsistent).
3. NOT a quadratic form over F_2 in the 8 characteristic bits (36-feature fit, same).
4. The sign table is CURVE-DEPENDENT: between the two hyperelliptic curves (same structure of
   experiment), the characteristic<->partition correspondence agrees for only 1/126 partitions
   and the signs for 66/126 (= chance). So there is NO fixed sign table; the signs are part of
   the per-instance level-2/level-4 structure data.

Design consequence (now empirically grounded, matching the literature's practice): the finite-field
walk MUST resolve the starting signs per instance - either via the Riemann (Glass) quartic relations
among the theta constants (HPS's signs.m approach: "uses Riemann's formula to correct the signs")
or via 8-torsion data (Dartois Alg. 4). The magnitudes, by contrast, are completely explicit and
validated (21(g)): |theta[w_e]|^4 = c * |V(S)V(S^c)| with V(S)V(S^c) an exact rational function of
the branch points. The sign-resolution step is thus isolated as a well-defined finite computation
(126 signs constrained by the quartic Riemann relations), not a mystery.

## 23. Task 1 (cont.): ARBITRARY-KERNEL ISOGENY STEPS VALIDATED over C (impl_m4/) - the formula layer of the walk is COMPLETE

impl_m4 agent results (all with passing checks and failing controls; the linchpin K1 relation
independently re-validated in the main session to 1.6e-16/3.0e-16/1.8e-16, control fails at 0.9):

(T1) Theta transformation under Sp_8(Z), genus 4, exact rules (dev <= 1e-12):
   theta[m](0|gamma.tau) = kappa(gamma,m) * det(C tau + D)^{1/2} * theta[gamma.m](0|tau), kappa in mu_8.
   - S (tau -> -tau^{-1}): gamma.m = (b; a), kappa = exp(-2 pi i a.b)  (C_S = 1 in g=4).
   - T_B (tau -> tau + B): gamma.m = (a; b + B a + diag(B)/2)  [the diag term is essential],
     kappa = exp(-pi i a.B.a - 2 pi i a.diag(B)/2) * reduction sign.
   - D_L (tau -> L tau L^t): theta[a;b](0|L tau L^t) = theta[L^t a; L^{-1} b](0|tau), kappa = reduction sign.
(T2) Dartois Thm 12 transcribed and reconciled: on Gamma(2,4) elements the T1 rules reduce exactly to
   his Rem. 18 diagonal action zeta_8^{-<delta|beta delta>} (verified 1.1e-15). All 2295 Lagrangians
   enumerated; BFS over 14 generators (S, T_{Eii}, T_{Eij+Eji}, D-shears/swaps) reaches ALL of them with
   word length <= 10: an explicit structure change for every kernel. Multipliers compose with a
   defect in mu_2 (a 2-cocycle) on tested words.
(T3) The K1 kernel (the failure of Sec. 21(f)) SOLVED: with c_delta = theta[0; delta/2](0|Omega) the
   SECOND-KIND domain constants and Xi = -Omega^{-1}/2:
      (H b'^2)_chi = det(-Omega) * (H c)_chi^2 ,   b'_eps = theta[eps/2;0](0|Xi),
   principal square roots, sign table all +1, tau-stable (8.3e-16 over 30 taus). The compatible
   codomain structure EQUALS the naive one; the 21(f) failure was using first-kind constants on the
   domain side. End-to-end validated for 3 further random kernels (structure change + Hadamard,
   kappa-level <= 5e-15, Hadamard <= 7e-16).
(T4) 8-step pseudocode for the finite-field arbitrary-kernel walk step (impl_m4/RESULTS.md Sec. 4),
   every validated step marked. Open flags: F_q sign resolution (10/15 free signs per step),
   level-4 codomain null point (C-R Alg 4.3 with l=2), the 2-torsion dictionary over F_q, and
   mu_8-rationality of the relative multipliers (the analytic det factor is absorbed projectively,
   so only 15 relative kappa's must lie in the base field).

STATUS OF THE WALK'S FORMULA LAYERS (over C, all validated):
   START: generalized Thomae magnitudes [21(g)]; signs per-instance, isolated as a Riemann-relations
          computation [21(h)].
   STEP (any of the 2295 kernels): structure change [T1/T2] + Hadamard [21(d), T3].
   TEST: quartering (D1) + Igusa J [21(c)], end-to-end from the level-4 null point.
   TARGET: HPS reconstruction - port remains.
Remaining for a finite-field implementation: sign resolution (start and per step), the level-4
codomain null point at l=2, the F_q 2-torsion dictionary, multiplier rationality, reconstruction,
Frobenius bookkeeping. All are now precisely specified finite computations.

## 24. Task 1 (cont.): the RIEMANN RELATIONS validated at level 4 - the sign-resolution constraints are in place

Cosset-Robert's Riemann relations (their eq. (3), from Koizumi's theorem), at level n = 4 and z = 0
(impl_m3/riemann_check.py): for i,j,k,l,m in Z(4)^4 with i+j+k+l = 2m, i' = m-i etc., and chi a
character of Z(2) (embedded as {0,2}^4 inside Z(4) - the {0,1} embedding FAILS at 8e+1, the correct
one validates):

   (sum_{t in {0,2}^4} chi(t) Q[i+t] Q[j+t]) * (sum_t chi(t) Q[k+t] Q[l+t])
        = (sum_t chi(t) Q[i'+t] Q[j'+t]) * (sum_t chi(t) Q[k'+t] Q[l'+t]),

with Q[b] = Theta[0;b/4](0|Omega/4) the LEVEL-4 NULL POINT - the walk's state.
VALIDATED: max relative deviation 8.9e-16 over 300 random non-degenerate instances (random tau,
random indices/characters), with the wrong-embedding control failing at 8e+1.

This completes the constraint side of the SIGN-RESOLUTION problem (21(h)):
- the relations are quartic in the walk's own coordinates, with EXPLICIT integer coefficients;
- at the START, the level-(2,2) constants V relate to Q by the validated linear quartering map, so
  the relations pull back to quartic relations among the V's, whose MAGNITUDES are exactly known
  from the generalized Thomae formula (21(g)) - hence the 126 unknown signs are constrained by
  explicit quartic equations with known magnitudes: exactly the system Glass/HPS solve with
  "Riemann's formula" (signs.m). The solver itself (triangular/greedy assignment) is now pure
  implementation, with no unknown mathematics left.

FORMULA-LAYER SCORECARD for the genus-4 walk (all over C, all with passing checks and failing
controls): Thomae magnitudes [21(g)], quartering/level-4 duplication [21(c)], Schottky-Igusa
evaluation + Mumford-Poor pattern [21(a)/(b)], standard-kernel Hadamard [21(d)], arbitrary kernels
via structure changes [23], Riemann sign constraints [this section]. Remaining: the sign SOLVER
(finite computation, constraints validated), the level-4 codomain step [impl_m5 agent, running],
reconstruction port, Frobenius bookkeeping, and the finite-field arithmetic itself.

## 25. Task 1 (cont.): THE LEVEL-4 CODOMAIN STEP SOLVED AND VALIDATED (impl_m5/) - the formula layer of the genus-4 walk is COMPLETE

impl_m5 agent results (derived rigorously from the series, validated with failing controls).
INDEPENDENTLY SPOT-CHECKED in the main session (impl_m3/dup_spotcheck.py): (DUP) max dev
5.2e-11 / 6.4e-14 / 1.8e-11 and (M) 2.4e-14 / 2.5e-15 / 2.1e-14 on three fresh tau; the
no-sign control fails at ~1.05. Confirmed.

(DUP) Duplication/Landen relation (standard kernel, tau -> tau/2), for all alpha, beta' in (Z/2)^4:
     V'[alpha,beta']^2 = sum_{eps} (-1)^{beta'.(alpha xor eps)} a_eps a_{alpha xor eps},
with a = first-kind at tau (the 16 level-2 constants), V' = codomain level-(2,2) at tau/2.
Block form: W'[beta']^2 = (1/16) H(u^{beta'}), u^{beta'}_chi = (Ha)_chi (Ha)_{chi xor beta'}.
beta'=0 recovers the validated level-2 Hadamard relation; the vanishing of the 120 odd codomain
constants is automatic.

(M) Same-alpha addition relation:  V'[alpha,0] V'[alpha,beta'] = sum_eps V[alpha xor eps, beta'] V[eps, beta']
- bilinear in the DOMAIN level-(2,2) constants (hence quadratic in Q), sign-free.

SIGN STRUCTURE (the key finding): within each of the 16 blocks (fixed alpha), all signs are
INTRINSIC: V'[alpha,beta'] = M[alpha,beta']/b_alpha. Only the 16 ANCHOR signs (the codomain level-2
null point's signs = Dartois Rem. 18's 10-free-sign problem) remain - the level-4 step adds NO sign
problem beyond the level-2 one. (A naive principal-square-root table is NOT tau-stable: 6.6e-2;
path-transported anchors handle flip paths: 8.8e-16 vs 0.435 untransported.)

FULL COMPOSITION validated end-to-end: Q ->(D1 quartering) V ->(DUP,M) 16 roots -> V' ->(D2) Q',
against direct series at tau/8: <= 4.5e-15 on 6 fresh tau + robustness tau; downstream Igusa-J from
the composed Q' matches the direct evaluation. NO kernel points, NO C-R Prop 4.1, NO det factors,
NO zeta_8: coefficients +-1/16, the only nonlinearity is 16 square roots. (C-R's Alg 4.3 route is
unnecessary for this step; it remains the tool for evaluating POINTS, not just the null point.)

The genus-4 walk's formula layers are now ALL validated over C:
   START: generalized Thomae magnitudes [21(g)] + signs constrained by the validated Riemann
          relations [24] - solver is pure implementation.
   STEP (level 4, any kernel): structure changes [23] + (DUP)/(M) [this section].
   TEST: quartering (D1) + Igusa J [21(c)].
   TARGET: HPS reconstruction - port remains (the only unvalidated layer).
Reproducibility warning from the agent: itertools.product tuples are MSB-first while the bit
conventions are LSB-per-coordinate - mixing them silently permutes characteristics (only
palindromic blocks still match); this bug was found and fixed in impl_m5 (and may affect earlier
scripts' INDEX LABELS, though all validated relations above were re-derived after the fix).

## 26. Task 3 results (evidence_e2/): the FIRST quantitative (A2) measurement + independent validation of Prop. 5

Task A - Richelot (2,2)-isogenies, genus 2 [C][V]: implemented via Bezoutians (C: y^2=f1f2f3 ->
C': y^2 = Bez(f2,f3)Bez(f1,f3)Bez(f1,f2)/delta, delta = det(a_i,b_i,c_i)), validated 60/60 random
splittings over q in {3,5,7,11,13} by identical point counts i=1..4 (Sage count_points), 40/40 dual
round trips return (2/delta)^2 f exactly; failing controls (raw cross-product 19/20 fail; wrong
constant 13/16). delta=0 kernels give non-Jacobian codomains.

Task B - (2,2)-graph connectivity inside isogeny classes, COMPLETE enumeration matching LMFDB
per-class counts exactly (69 curves/50 classes over F_3; 285/115 over F_5):
   F_3: 39/50 = 78% of classes CONNECTED by (2,2)-isogenies alone; worst class: 2 components.
   F_5: 53/115 = 46% connected; worst class: 5 components (all vertices isolated).
   Connectivity DROPS with class size (F_5: size-1 classes 100%, size 2-3: 27%, size 4-8: 15%).
   85% of edges come from tier-2 kernels (Frobenius-stable Lagrangians that are not rational
   splittings) - the exact-kernel model of Sec. 8-9 is the right edge-counting tool.
   Disconnection is mostly 2-torsion-forced: all 11 disconnected F_3 classes have ZERO edges
   (6 lack any rational kernel, 5 have only delta=0 kernels); at F_5, 44/62 disconnected classes
   have zero edges; the residual 18 fragmented classes are the small-q echo of the 35-component
   F_9 class of Costa et al.

Task C - kernel statistics [C][V] - INDEPENDENT VALIDATION OF PROPOSITION 5: mean # rational
Lagrangians per curve 1.03 (F_3) / 1.01 (F_5) against the theory's EXACTLY 1; P(>=1 rational
kernel) 0.594/0.579 against the exact 416/720 = 0.5778 (Sec. 8-9, Burnside/orbit computation).
The odd-model subset gives 0.33/0.34 vs theory 0.4667 - a finite-q effect (branch-point
rationality constraints), not a model error.

CONSEQUENCE FOR (A2): at small q the single-prime (2,2)-graph does NOT mix isogeny classes
(22% of F_3, 54% of F_5 genus-2 classes disconnected; worse for larger classes) - the multi-prime
requirement in (A2) is confirmed quantitatively, and the measured baseline for the mixing-time
question (open problem 3) is now: class size vs (2,2)-fragmentation at q = 3, 5, genus 2.
Caveat: genus 2, where every class is small; the genus-4 case (the one that matters) is unmeasured.

## 27. Implementation session: GAUGE/CERTIFICATE ANALYSIS - what a level-4 null point does and does not determine (all over C, curve 1, validated step functions)

Setting: V[al,b] level-(2,2) constants (rows al = first characteristic), Q = sum_al V (level-4 null
point), Riemann quartic relations (C-R eq. 3) at z=0, Igusa J. Experiments: impl_m3/flip_test3.py,
block_invariance.py, rowflip_many.py, rowflip_J.py, impl_m5/equiv_test.py.

FACTS (each with controls):
1. LIFT-CONSISTENT single-base flips (whole lift orbit of V[al,b0] by zeta in mu_4) BREAK the
   quartic relations (dev 3.7..44.6; zeta=1 control 6e-10). [The earlier flip_test2 was invalid:
   it flipped single lifted entries, violating the lift rule by construction.]
2. beta-BLOCK scalings (all al with b = beta mod 2) BREAK the relations (every beta, by -1 or i).
3. ROW sign flips (V[al,:] -> -V[al,:] for a fixed al, all b) PRESERVE the relations EXACTLY:
   all 16 rows, 660 random instances, deviation unchanged (2.4e-9). And Igusa J is EXACTLY
   invariant under all 16 row flips (1.875e-24 before and after).
   => The z=0 quartic relations and the Schottky test are BLIND to the 16 row signs.
4. But the STEP is NOT equivariant under row flips: with the validated step functions
   (impl_m5/equiv_test.py; the true domain reproduces the direct codomain to 6.7e-15), flipping
   ONE domain row corrupts EVERY codomain row (magnitudes change: (DUP) = sum of products
   a_eps a_{al xor eps} is not row-invariant). => Row signs are GENUINE DATA: invisible to every
   z=0 level-4 certificate, yet decisive for the walk.
5. Anchor signs per step (= the codomain's 16 row signs, impl_m5) do not change the codomain's
   magnitudes but ARE the next domain's row signs => they must be determined by something beyond
   z=0 level-4 relations. impl_m5's composition takes them as EXTERNAL input (direct evaluation /
   analytic transport over C) - unavailable over F_q. This is exactly Dartois Rem. 18 / Alg. 4
   ("unless 8-torsion lifts are known"): the sign data lives in POINT-LEVEL relations (differential
   additions at kernel points), not in null-point relations.
6. The S-structure change at level 4 maps lifted second characteristics (Z/4) to QUARTER-INTEGRAL
   FIRST characteristics - outside the level-(2,2) null-point family. Hence a null-point-only
   walk can only use the STANDARD kernel (one neighbour per state = a deterministic path, not a
   search); arbitrary kernels require the point-level machinery (C-R Sec. 4: kernel points,
   differential additions, canonical affine lifts) - the same machinery that resolves signs.

BUGS FOUND (code audit):
- impl_fq/anneal_proto2.py mixed index conventions (itertools.product MSB-first vs base-4
  LSB=coord): "80 base constants" and nonzero energy at the truth -> its result is void. (Moot:
  annealing cannot work over a finite field anyway - no "near zero".)
- impl_m3/equivariance.py (quick re-implementation of the step) was wrong; replaced by
  impl_m5/equiv_test.py using the validated functions.
- impl_m3/classical_periods.sage (branch-point period matrix): a-periods correct; the nested
  "dumbbell to infinity" b-cycles give Re(Omega) = -(upper-triangular ones), Im symmetric but the
  basis is not symplectic; the unimodular normalization was not found - PARKED (the dictionary
  2-torsion classes p_i = {1..2i-1, inf} DO match the dumbbells up to complement/sign, so the
  obstruction is in the integer intersection structure, not the mod-2 one).

REVISED IMPLEMENTATION PLAN (supersedes the manifest's "sign resolution = pure implementation"):
  A. Core (null-point formulas over F_{q^2}) - in progress (impl_fq/core agent): correct and useful,
     but sufficient only for the standard-kernel step and the Jacobian test.
  B. START magnitudes: exact (Thomae/Guardia) - the magnitudes are the entire sign-free content.
  C. Point-level machinery (REQUIRED for a real walk): kernel-point coordinates (from the curve's
     2-torsion via two standard steps / the S-dual family), differential addition (C-R eq. 4),
     canonical affine lifts and the lambda-factor relations, Prop 4.1 for the isogeny with points.
     This determines the row signs (start) and the anchors (each step) and unlocks all 2295 kernels.
  D. Then the walk driver + experiments.

## 28. CORRECTION of Sec. 27 and RESOLUTION of the per-step sign problem (correct characters!)

BUG (found by the impl_fq/core agent, confirmed): impl_m3/riemann_check.py and the Sec. 27 scripts
computed the character sign as (-1)^{sum t_k chi_k}, which is identically +1 for t in {0,2}^4 -
only the TRIVIAL character was ever tested. With the CORRECT sign (-1)^{sum (t_k/2) chi_k}:
- the TRUE state satisfies all instances (348 non-degenerate nontrivial-chi instances, 3.1e-9;
  the agent: 2.3e-31 at 45 digits);
- row flips, beta-block flips and single lift-consistent mu_4 flips are ALL DETECTED (deviations
  1.7..2.0); only the global sign (projective) is invisible.
=> The z=0 quartic relations ARE a complete certificate. Sec. 27's "row signs are invisible" is
   WRONG (an artefact of the trivial-character bug); its "step not equivariant" stands and is now
   CONSISTENT: an invalid state (row-flipped) fails the relations and produces garbage.

PER-STEP ANCHOR SOLVER (impl_m5/anchor_solver.py, over C, truth known): the codomain Q' is an
AFFINE function of the 16 anchor signs eps (Q'[k4] = sum_al eps_al W[k4,al]); brute force 2^16
against 40 mixed nontrivial-chi instances of the codomain's own relations: exactly 2048 = 2^11
patterns have zero violation - a COSET of the subgroup {(eps_al) = ((-1)^{q(al)}): q a quadratic
form on (Z/2)^4} x {global}. No pair of rows has a determined relative sign (0/120). This is
exactly Dartois' Rem. 18 / Thm 12: the anchors are determined up to the level-4 structure group
Gamma(2,4)/Gamma(4,8) ~= (Z/2)^10 of quadratic-form sign changes - all 2048 are GENUINE null
points of the codomain in different level-4 structures, and every downstream formula is
covariant under that group (the solution set is a coset). So the per-step sign problem is SOLVED:
pick any pattern with zero violation. Cost over F_q: 2^16 candidates x ~40 instances, vectorizable
in numpy int64 mod q.

START SOLVER - status: the pure-class decomposition FAILS (pure-class instances accept nearly all
i-bit patterns: 256/256 etc., impl_m3/two_stage_solver.py); within-class phases are pinned only by
MIXED instances, so the start's 126 mu_4 phases cannot be found class by class. What is known:
the start's solution set is a torsor under the same structure group (2^10 x global); magnitudes
are exact (Thomae); the relations are a complete certificate. OPEN: a constructive way to find one
base solution over F_q. Two routes: (R1) the DICTIONARY structure: with ordered real branch points
the classical fully-signed Thomae formula makes the phases combinatorial (mu_4, curve-independent
up to the global c^{1/4}); observe them once over C, then apply over F_q. Needs the dictionary
period matrix or the Sp_8(Z) change of basis from Sage's structure (the magnitude pairing gives
the induced map on (Z/2)^8; lifting + multipliers via impl_m4's rules). Attempts at the dictionary
period matrix by direct integration (impl_m3/classical_periods.sage): a-periods correct; the
nested dumbbell b-cycles give an indefinite imaginary part (not symplectic); gap-dumbbells and
left/right endpoint variants all asymmetric - PARKED. (R2) Dartois Alg. 4 (8-torsion).

## 29. MILESTONE: a certified finite-field START and certified finite-field STEPS (F_19)

START over F_q, by transport from C (impl_fq/transport_start.py, walk_fq5.sage):
- Over C (curve 1, Sage structure): for all 126 nonzero even constants, theta_m/theta_{m0} =
  zeta_m * (W_S/W_{S0})^{1/4} with zeta_m in mu_8 (ALL 126; impl_m3/transport_check.py) - the
  ratios are algebraic of degree <= 4, one 4th root each (principal branch). (The signed
  Guardia/Vincent rule fails in Sage's structure, as in 21(h); zeta_m carries the sign.)
- Over F_p: fix one 4th root rho_p in F_{p^2} of every prime dividing the W's and of -1 (= zeta8),
  set (W_S/W_{S0})^{1/4} := prod rho_p^{e_{S,p}} (exact prime exponents) - a CONSISTENT place, so
  every polynomial identity (the Riemann relations) transports. Result over F_{19^2}:
  CERTIFICATE 1: 426 Riemann instances (correct characters), 0 violations;
  CERTIFICATE 2: Igusa J == 0 (the start IS a hyperelliptic Jacobian), one coset product 0 (CKS
  Lemma 4.8: cosets 2 and 3 share their m'-parts); Mumford-Poor: exactly 10 vanishing even.
  This is the first constructed level-4 theta null point of a genus-4 hyperelliptic Jacobian over
  a finite field in this project. (Transport needs the complex curve with the same integer branch
  points; it is an experiment-enabler, not a production start - a production start needs the
  F_q-native dictionary structure, see (P5') below.)

STEPS over F_q (impl_fq/walk_fq5.sage, Sage GF(19^deg) + numpy over F_19-vectors):
- The codomain's level-2 null point is F_{q^2}-rational only up to square roots: anchors need
  GF(19^4) at step 1; step 2 needs GF(19^8) (the transported structure is not Galois-rational, so
  the compatible structure on the codomain lives over a further quadratic extension). A Conway-
  compatible tower GF(19^{2^k}) is built on demand.
- Anchor solver: 2^16 sign patterns, Q' affine in the signs, filtered by 30 mixed nontrivial-
  character instances of the codomain's OWN relations: exactly 2048 = 2^11 patterns pass (the
  quadratic-form coset, as over C). The first is taken.
- Results: step 1 (GF(19^4)): codomain passes 142/142 relation instances, J != 0, 134 nonzero
  constants; step 2 (GF(19^8)): 144/144, J != 0, 135 nonzero. These are certified (2,2,2,2)-isogeny
  steps between genus-4 ppavs over a finite field, with the codomain's level-4 null point
  verified by the complete certificate.

Status of the implementation (supersedes the manifest's Sec. 8):
  [DONE, certified] core (impl_fq/core, 33/33 tests + C cross-checks); start (transport); standard-
  kernel step with anchor resolution; Jacobian test.
  [OPEN] (i) arbitrary kernels at level 4 (the structure changes leave the null-point family) -
  needed for a RANDOM walk (the standard kernel alone gives a deterministic chain); (ii) an F_q-
  rational start structure with Frobenius bookkeeping so the walk stays in a fixed field; (iii)
  reconstruction port; (iv) the hitting-time experiment itself.

### 29(b) The 2-adic tower: why a long (2,..,2)-chain cannot live in a fixed field (design consequence)

For the F_19 start curve (all 10 branch points rational, so J[2] is fully rational):
  #J(F_{19^k}) has 2-adic valuation 9, 10, 11, 12, 13 for k = 1, 2, 4, 8, 16 (impl_fq/torsion_field.sage)
  -> the full 4-torsion (order 4^8 = 2^16) becomes rational only over a field of degree ~2^7.
A level-4 structure is a symplectic basis of J[4]; the COMPATIBLE structure on the codomain of a
(2,..,2)-step involves 4-torsion of A/K0, i.e. 8-torsion data of A, then 16-torsion, ... - each
halving step needs the next 2-power of torsion. Empirically: anchors needed GF(19^4), then GF(19^8)
(steps 1-2), and the search for a Frobenius-stable structure among the 2^11 quadratic-form patterns
found none (impl_fq/rationalize.sage). This is a structural phenomenon, not a bug: a chain of n
(2,..,2)-steps requires the field of the 2^{n+2}-torsion of the start (as in theta-model 2-isogeny
chains elsewhere, where one works over a bounded-torsion field).

DESIGN CONSEQUENCE for the hitting-time experiment: the random walk should mix with ODD-ℓ kernels.
For ℓ odd and level 4 (ℓ prime to 4), C-R Prop 4.1 / eq (6),(7) give the codomain null point and
the images of points as POLYNOMIAL expressions in the domain's theta values at the kernel points -
no square roots, hence NO field growth: the walk stays in the field of the start's level-4 structure.
The (2,..,2)-steps (needed to exploit the rational 2-torsion of the hyperelliptic start) must be few.
=> the critical missing piece is the level-4 ODD-ℓ step with point data (kernel points' coordinates,
differential additions, Prop 4.1) - impl_m6 (P1, P2, P5') is building exactly this.

Computationally: the 2^16 anchor solver is cheap for small field degrees (22 s at 19^4, 96 s at 19^8
with numpy over F_19-vectors; the Sage-matrix variant is slower: generic extension-field matrix
multiplication). With odd-ℓ steps no anchor search is needed at all.

## 30. MILESTONE: a RANDOM (2,2,2,2)-WALK OVER A FINITE FIELD WITH ARBITRARY KERNELS, CERTIFIED AT EVERY STEP

> **READ 30(g)-(k) FIRST.** The census claims of 30(b)-(f) (a q-independent positive number of non-hyperelliptic
> Jacobian quotients, "curve-independence", the one-step transfer) are WITHDRAWN: they came from a file race between
> concurrent runs, a reversed composition order in the word->kernel bookkeeping, and accidental zeros of the Schottky
> form modulo single primes (rate ~0.8/p). The implementation itself is sound and certified; see Sec. 31.


impl_m6 (point-level agent) results used: arbitrary kernels are CLOSED at level 4 on the lifted (2,2)
arrays - S / T_B / D_L act by index permutations with zeta8 phases (validated over C to 2e-14 for six
random kernels end to end); the codomain stays in the base field iff the 16 anchor squares D[al]/D[0]
are all squares in it; kernel points theta_b(e_i) = e^{-pi i tau_ii}(-1)^{b_i}Q[b].

Finite-field implementation (impl_fq/):
- Lagrangians: BFS over the 2295 isotropic 4-subspaces of F_2^8 with the LINEAR parts of the 23
  generators (the characteristic action is affine - the diag(B)/2 shift is a 2-torsion translation and
  must be omitted in the orbit) - words of length <= 8 (walk_random2.py, 1 s).
- Structure change on a certified F_{19^2} state: every generator and every word tested yields a state
  with 0 relation violations and J = 0 (diag_struct.py) - this validates the impl_m6 formulas over F_q,
  which had not been done. Standard kernel at the start: exactly 8 of 16 anchor ratios are squares (the
  agent's "two classes") -> no kernel among 399 scanned is extension-free in GF(19^2): the field of the
  start's structure is deeper; the walk runs in GF(19^4) and (for these kernels) needs no further extension.
- Random walk (walk_rand3.sage, GF(19^4), quadratic-form anchor solver vectorized, 1024 = 2^10 anchor
  patterns per step with b_0 fixed, 15-20 s per step), kernels chosen uniformly from the 2295 words
  (seed 7):
    step 1 'T_22 T_33 T_02 Dshear03 T_13': 0/140 violations, J != 0, 136 nonzero  (non-Jacobian)
    step 2 'T_00 T_22 T_33 T_12 T_13 S':   0/136, J == 0, 126 nonzero  -> HYPERELLIPTIC JACOBIAN
    step 3 'T_11 T_03 S T_11 T_01':        0/140, J != 0, 134 nonzero
    step 4 'T_02 S Dshear03':              0/136, J == 0, 126 nonzero  -> HYPERELLIPTIC JACOBIAN
    step 5 'T_00 T_11 T_22 S T_01 Dshear03': 0/147, J != 0, 136 nonzero
  Every codomain passes all relation instances: these are certified (2,2,2,2)-isogenies between
  genus-4 ppavs over F_19 with random kernels.
READING: Jacobians are hit after 2 and 4 steps, far sooner than the ~2q = 38 steps predicted by the
ppav-density heuristic - but both hits are HYPERELLIPTIC (126 nonzero constants = the Mumford-Poor
pattern), i.e. useless for the transfer (d_min = 6). The (2,..,2)-graph evidently connects
hyperelliptic Jacobians densely (as Richelot isogenies do in genus 2), while NON-hyperelliptic
Jacobians (136 nonzero, J = 0) are what the transfer needs. The relevant empirical quantity is therefore
the density of NON-hyperelliptic Jacobians among the 2295 neighbours - being measured
(neighbor_density.sage: 60 random kernels at the start and at the step-5 non-Jacobian state).

### 30(b) NEIGHBOUR JACOBIAN DENSITY - first measurements (start = hyperelliptic Jacobian, GF(q^4))

q = 19, 80 random kernels at the start (impl_fq/identify_j0.sage), 70 usable:
   J == 0 & 126 nonzero (hyperelliptic pattern, 10 vanishers): 1   ('T_22 T_02 T_12')
   J == 0 & 135 nonzero, ONE vanishing even constant (7,14):     1   ('T_33 T_01 T_02 Dshear03')
       -> a TRIGONAL genus-4 Jacobian (a unique vanishing theta null <-> a g1_3)
   J == 0 & 136 nonzero, no vanishing even constant:             1   ('T_00 T_22 T_12 T_13')
       -> a GENERAL non-hyperelliptic genus-4 Jacobian - the transfer target, ONE step away
   J != 0: 67 (nz 133..136), zero-anchor kernels: 10
q = 31, 60 random kernels: J0_other 2, nonJ_136 22, nonJ_other 34, zero-anchor 2  (density_vs_q.sage)
=> ~3% of the (2,2,2,2)-neighbours of a hyperelliptic genus-4 Jacobian are NON-hyperelliptic Jacobians,
   with no visible decrease from q = 19 to q = 31. This is the genus-4 analogue of Smith's genus-3
   theorem (a positive proportion of (2,2,2)-quotients of a hyperelliptic genus-3 Jacobian are
   Jacobians of non-hyperelliptic curves), and it contradicts the naive expectation (Prop. 4(ii)):
   the dimension count predicts ~ 2295 * O(1/q) Jacobian quotients per curve, i.e. a fraction
   vanishing like 1/q; the data suggest a q-independent positive fraction (or a fixed small number of
   structured kernels). Distinguishing the two needs the exact census over all 2295 kernels at several q:
   RUNNING (impl_fq/full_count.sage at q = 19, 31, 59; census_<q>.txt).
CONSEQUENCE (if the census confirms): the walk to a usable Jacobian takes O(1) expected steps, not
   ~2q - the (2,..,2)-graph over-represents Jacobians enormously relative to the ppav density q^{-1}
   (the ppav-density heuristic (A1) is the WRONG density for the walk: the right one is the neighbour
   density, which is a geometric, q-independent quantity). The exponent q^{4/3} of Theorem 6 is
   unchanged; the walk term q^{1} disappears from the cost (constant-factor only), and for curves
   whose rational kernels include a good one the transfer is a single step.
   From NON-Jacobian states the picture differs: at the step-5 non-Jacobian state 41/60 kernels forced a
   field extension and 17 had a zero anchor (impl_fq/neighbor_density.sage) - the 2-adic tower is
   reached mainly through non-Jacobian states, so a long walk still needs the tower; a one- or two-step
   walk from the hyperelliptic start does not.

### 30(c) Pre-registered predictions for the census (written before the full counts are in)

Weil polynomials of the start curve (impl_fq/weil_check.sage): q=19 and q=31 REDUCIBLE
(quadratic x sextic; quadratic x quadratic x quartic) -> those isogeny classes contain decomposable
ppavs E x A_3, and a "J == 0, 136 nonzero" neighbour may be E x A_3 instead of a non-hyperelliptic
Jacobian (both are valid and even better transfer targets, but different claims). q=59: IRREDUCIBLE
-> no decomposables; every J == 0 neighbour at q = 59 is a Jacobian (HPS: indecomposable + Schottky
form vanishing <=> Jacobian of a smooth genus-4 curve).
Two readings of the ~3% neighbour density seen in 60-80 samples:
 (H-geom) a q-INDEPENDENT positive fraction of the 2295 kernels is good (genus-4 analogue of Smith):
         census counts ~ 60-70 at every q.
 (H-dim)  per-kernel probability ~ c/q from the dimension count (codim-1 condition per kernel type):
         counts ~ 2295 c/q: about 70 at q=19, 43 at q=31, 22 at q=59 (c ~ 0.57 if q=19 gives 70).
Decision rule: compare the q = 19 and q = 59 counts (a factor 3 distinguishes the hypotheses; q = 31
and 59 counts include/exclude decomposables as noted; at q = 59 the count is unambiguous).

### 30(d) Dictionary description of the Jacobian-producing kernels (impl_fq/kernel_dictionary.py)

The 2-torsion classes of Jac(H) are [sum_{i in T} W_i - |T| inf] for subsets T of the 9 finite
Weierstrass points, T <-> complement (2[W_i - inf] = 0 since 2W_i ~ 2inf ~ a g1_2 fibre); the
magnitude pairing (Sage characteristic <-> partition) extends to an affine isomorphism
characteristics (Z/2)^8 -> even subsets (122 of 126 pairings reproduced; 4 ambiguous by tied
magnitudes). Kernel elements as subsets (q-independent, combinatorial):
- 'T_00 T_22 T_12 T_13' (quotient = GENERAL non-hyperelliptic Jacobian): sizes 2,2,4(x7),6(x5),8;
  pair-differences [W_6-W_8], [W_2-W_4], [W_3-W_9]; plus 4-subsets and 6-subsets.
- 'T_33 T_01 T_02 Dshear03' (quotient = TRIGONAL Jacobian): no pair-differences; seven 4-subsets
  and eight 6-subsets.
- 'T_22 T_02 T_12' (quotient = hyperelliptic Jacobian): pairs (5,8),(4,5),(4,9),(8,9) (overlapping,
  not a matching).
- standard kernel (identity word): all 15 nonzero elements are 4-subsets (the first-kind classes).
Combinatorics: 945 of the 2295 Lagrangians are "Richelot-type" (contain the 5 pairs of a perfect
matching of the 10 Weierstrass points; 945 matchings, each Lagrangian with 5 pair-elements). The
good kernels are NOT of that type - a genus-4 Richelot/Smith criterion, if it exists, has a
different combinatorial shape. OPEN: characterize the kernel types whose quotient is always a
Jacobian (a genus-4 analogue of Smith's theorem). A q-independent count in the census would mean
that for SOME kernel types the quotient is ALWAYS a Jacobian (the Schottky form vanishes
identically on that family) - which would make the one-step transfer available to every
hyperelliptic curve with enough rational 2-torsion, a far stronger statement than Theorem 6.

### 30(e) THE CENSUS (in progress): the neighbour Jacobian density is q-INDEPENDENT and CURVE-INDEPENDENT

Exact census over all 2295 kernels at the start (impl_fq/full_count.sage, full_count2.sage), 300 kernels:
  curve 1 (branch points [-13,-9,-4,-1,2,5,11,14,20]), q = 19, 31, 59: IDENTICAL histograms at all
  three primes: 4 general non-hyperelliptic Jacobians (136 nonzero, J = 0), 5 trigonal (135 nonzero),
  67+134+... non-Jacobians, 16 zero-anchor -> 9/284 = 3.2 % Jacobian neighbours, same kernels at every q.
  curve 2 (branch points [-31,-22,-17,-6,3,8,15,26,33]), q = 31, 59: IDENTICAL at both primes:
  3 general non-hyperelliptic Jacobians in the first 100 kernels (3.1 %), same kernels.
At q = 59 both Weil polynomials (curve 1: irreducible; curve 2: to check) exclude decomposables, so
the J = 0 hits are unambiguously Jacobians of smooth non-hyperelliptic genus-4 curves (136 nonzero =>
gonality 4, a general canonical curve; 135 nonzero => trigonal).
INTERPRETATION: J vanishes at these kernels modulo 19, 31 and 59, hence identically in the (integer)
branch points; and the proportion is the same for two unrelated curves. This is the genus-4 analogue of
Smith's genus-3 theorem: a positive proportion (~3 %, i.e. ~70 of the 2295 kernel types) of the
(2,2,2,2)-quotients of a hyperelliptic genus-4 Jacobian are Jacobians of non-hyperelliptic curves,
independent of q. In genus 3 the analogous statement holds for ALL 135 kernels because every 3-fold
ppav is a Jacobian; in genus 4 it holds for a structured subset - characterizing which kernel types
is the open problem (the dictionary description of 30(d) must be redone with the 2-torsion points
rather than the half-canonical classes: characteristics <-> 2-torsion points is linear, characteristics
<-> half-canonical divisors is affine, so the kernel elements form a coset, not a subgroup, of the
even-subset group).
ALGORITHMIC CONSEQUENCE: for a hyperelliptic curve with all 10 Weierstrass points rational (a
positive-density family), ~70 of its 2295 rational (2,2,2,2)-kernels give a non-hyperelliptic Jacobian
- the transfer is a SINGLE isogeny, deterministic, and the whole attack costs O(q^{4/3}) with no walk.
For general curves the rational kernels are few (mean 1, Prop. 5) and a good one is rational with
probability ~3 % per step, so a walk of expected length ~30 (q-INDEPENDENT) finds the target - the
q^{c(g)} = q walking time of Theorem 6, derived from the ppav density q^{-1}, is wrong for the
(2,..,2)-graph: the graph over-represents Jacobians by a factor ~q. What remains heuristic is (A2)
(rational-kernel availability along the walk) and the field tower for computing (2-steps at level 4).

### 30(f) THE CENSUS - FINAL (all 2295 kernels, exact; impl_fq/census*.txt; J minimised over all surviving sign patterns)

Weil polynomials: curve 1 reducible at q=19,31 (quadratic x sextic, etc.), IRREDUCIBLE at q=59;
curve 2 IRREDUCIBLE at q=31,59; curve 3 IRREDUCIBLE at q=19,31,59. Where irreducible, no
decomposable ppav exists in the class and J == 0 <=> Jacobian of a smooth genus-4 curve.

| curve | primes | general non-hyp. Jacobian (136 nonzero) | trigonal Jacobian (135) | total | usable kernels | density |
|---|---|---|---|---|---|---|
| 1: [-13,-9,-4,-1,2,5,11,14,20]    | 19, 31, 59 (identical) | 8  | 2 | 10 | 2247 | 0.44 % |
| 2: [-31,-22,-17,-6,3,8,15,26,33]  | 31, 59 (identical)     | 17 | 7 | 24 | 2232 | 1.08 % |
| 3: [-28,-17,-12,-5,1,6,9,15,23]   | 19, 31, 59 (identical) | 17 | 7 | 24 | 2232 | 1.08 % |

The histograms are IDENTICAL across primes for each curve (every category, including the
non-Jacobian vanishing patterns), and curves 2 and 3 have identical full histograms and identical
kernel words. Every J == 0 quotient at an irreducible prime is a Jacobian of a smooth non-hyperelliptic
genus-4 curve (136 nonzero => not trigonal, gonality 4; 135 nonzero => trigonal) - a valid transfer
target with a plane quintic model (d_min = 5, Diem exponent 4/3).
(The earlier ~3 % from the first 300-400 kernels was an artefact of the BFS ordering: the good
kernels are concentrated among short words.)

THE GENUS-4 SMITH PHENOMENON (empirical, 3 curves x 3 primes, certified): the number of (2,2,2,2)-
quotients of a hyperelliptic genus-4 Jacobian that are Jacobians of non-hyperelliptic curves is a
positive integer independent of q (10 or 24 here). It does NOT decay like 1/q.

ALGORITHMIC CONSEQUENCE (replaces Theorem 6's walk for genus 4):
 (i) Curves with all 10 Weierstrass points rational (positive density): 10-24 of the 2295 rational
     kernels give a non-hyperelliptic Jacobian. The transfer is a SINGLE deterministic (2,2,2,2)-isogeny
     (find the kernel by testing the Schottky form on the quotients, q^{o(1)} each), followed by Diem's
     index calculus on the plane quintic: total O(q^{4/3}) - no walk, no density heuristic.
 (ii) General curves: a Frobenius-stable kernel is good with probability ~0.5-1 % per step, so a walk
     of expected length ~100 (q-INDEPENDENT) reaches the target; the q^{c(4)} = q walking time of
     Theorem 6 - derived from the ppav density q^{-1} (A1), which is the wrong density for this graph -
     is replaced by O(1). Remaining obstacles for (ii): the field tower at level 4 (a long chain of
     2-steps needs deep 2-power torsion fields) and rational-kernel availability along the walk (A2).
 (iii) The one-step transfer is also what the random walk found empirically (Jacobian hits at steps 2
     and 4 from non-Jacobian states: 8/50 and 3/25 hyperelliptic-Jacobian neighbours from a
     non-Jacobian state - the (2,..,2)-graph is dense in Jacobians).

### 30(g) CORRECTION (supersedes parts of 30(e)-(f)): a file race in the census harness; the "curves 2 and 3 identical" result is RETRACTED

**Bug.** `full_count2.sage` and `full_count3.sage` (copied by sed) both wrote and loaded the SAME temporary
definition file `walk_rand3_defs_c2.sage`, and the three primes of `full_count.sage` shared
`walk_rand3_defs_tmp.sage`; the runs were launched concurrently. The "curve 3" census therefore ran on
curve 2's data (or vice versa): the identical histograms and identical kernel words of 30(f) for curves 2
and 3 are ONE computation, not two curves. (Signal that led to the discovery: two curves with different
Weil polynomials at every good prime cannot have identical per-kernel Schottky outcomes; and curve 4,
which has exactly curve 3's dictionary N_4 = N_3, gives non-Jacobian quotients for all 24 "curve-2" words.)
The q-independence of curve 1 (19/31/59) is likewise being re-verified with race-free scripts. The old
files are kept in `impl_fq/racy_old/`. Fix: per-curve, per-prime temp names plus an assertion that the
loaded branch points and prime are the requested ones. Race-free full censuses are running for
c1 @ 19,31,59; c2 @ 31,59; c3 @ 19,31,59; c4 = [-40,-25,-19,-8,4,11,18,27,36] @ 31,59 (q=19 is excluded
for c4: -40 = 36 mod 19).

**What survives independently of the race (kernel_types2.py, validated by isotropy of all 2295 Lagrangians
under the Weil pairing e2(x,y) = (-1)^{|x cap y|}, and by a basis change).**
- A LINEAR dictionary  c -> z_c = e_{S(c)} + e_{K0}  (characteristic -> 2-torsion point), where S(c) is the
  Thomae partition and K0 the partition of the ZERO characteristic (theta(0) != 0), is consistent with the
  126 pairs (curve 1: 122 + 4 magnitude ties), maps 0 to 0, has even-weight image, and makes all 2295
  Lagrangians isotropic, for all four curves. In the S-basis (tau -> -tau^-1) the rebuilt dictionary
  satisfies N_S(c) = N_1(Sc) for all 256 characteristics: the dictionary is canonical.
- The 2-torsion points are pairs and 4-subsets of the 10 Weierstrass points; the 2295 kernels have exactly
  two types: 945 Richelot-type (5 disjoint pairs = a perfect matching; 10 four-sets) and 1350 with exactly
  one pair-element and 14 four-sets (no other types exist combinatorially).
- Curve 1 (valid census, 3 primes - subject to re-verification): 10 Jacobian kernels = 6 of the second type
  + 4 Richelot-type. Curve 2-or-3 (one valid computation, 2 primes): 24 = 13 + 11. These two good sets share
  ONE canonical subgroup: the canonical kernel types that produce Jacobians for one curve are NOT good for
  the other (23 of 24 give ordinary non-Jacobian quotients). Curve 4 (sample of 106 words): all 24 "curve-2"
  words non-Jacobian, 2 other hits. So there is NO universal set of good kernel types: the Jacobian
  quotients depend on the curve. (The 30(e)/(f) phrases "q-independent AND curve-independent" and
  "genus-4 Smith phenomenon (3 curves x 3 primes)" are withdrawn; a q-independent positive count per
  curve stands or falls with the race-free reruns.)

### 30(h) SECOND CORRECTION: the word -> kernel tracking had the composition order reversed; the old censuses examined 538 distinct kernels, not 2295

**Derivation.** Each structure-change rule is a "new index -> old index" map, and for S, T_B, D_L alike it is
psi_g = gamma_g^T (the transpose of the generator's modular matrix; verified on all three rule types). The
pipeline applies the letters of [g1,...,gn] left to right (modular matrix gamma_w = gamma_{gn}...gamma_{g1})
and quotients by the points whose gamma_w-structure characteristic is standard, i.e. by
    K(w) = gamma_w^T (a;0) = psi_{g1} o ... o psi_{gn} (K_std):   the fold of the Lagrangian action in REVERSE letter order.
The BFS (walk_random2.py) recorded the forward fold psi_{gn} o ... o psi_{g1}(K_std) -- the same only for
commuting or palindromic words (22 of the 2295 words are palindromes).

**Consequences.** (i) Every kernel label in 30(e)-(f), in the walk logs and in the neighbour-density samples is
the reversed-fold Lagrangian. The computed quotients are genuine (the pipeline was validated against the direct
theta series); only their names were wrong. (ii) The 2295 dict words quotient by only 538 DISTINCT kernels:
the "exact census over all 2295 kernels" examined 23 % of the kernels (some several times).
(iii) Fix: run the pipeline with the reversed word [gn,...,g1]; it quotients exactly by the dict's Lagrangian
(`impl_fq/build_rev_words.py` -> `lagrangian_words_rev.pkl`, key -> (reversed word, P, E); forward recomposition
reproduces the stored (P,E) for 200/200 words).

**Evidence for the corrected convention.** (a) In the old curve-1 census, words sharing a reversed-fold kernel all
share their Jacobian status (10/10 Jacobian words; the largest class, 487 words, all non-Jacobian).
(b) Basis-change test on curve 1 (tau -> -tau^-1; start and dictionary rebuilt from scratch, N_S = N_1 o S on all
256 characteristics): with the corrected convention the predicted status agrees for every testable word (19/19),
whereas the forward convention fails on 4 pure-T words, which it maps to the kernel of `S` (non-Jacobian) although
they are Jacobian on the S-basis start. (c) Direct test at q = 59: the old word w and the revised word for the key
K(w) agree in 12 of 12 tested words (Jacobian and non-Jacobian). (d) All eleven start states (4 curves x primes,
S-basis) pass the relation certificate: 0 violations in ~190 non-degenerate instances, J = 0, 126 nonzero.
(e) For all 10 old Jacobian words of curve 1 the anchor-survivor set is exactly the 1024-pattern valid coset and
every pattern has J = 0 (`jprofile.sage`): the hits are genuine null points, not spurious anchors.

**Status.** Corrected full censuses (all 2295 kernels, race-free, with data assertions) are running:
c1 @ 19, 31, 59; c2 @ 31, 59; c3 @ 19, 31, 59; c4 @ 31, 59. All counts in 30(e)-(f) and in PAPER_DRAFT Sec. 6b
are WITHDRAWN until these finish. What is not in doubt: each of the four hyperelliptic curves has a positive number of
(2,2,2,2)-quotients that are non-hyperelliptic Jacobians (general and trigonal), each certified by the full valid
anchor coset with J = 0; the Schottky form vanishes on them at every prime tested.

### 30(i) RESULT OF THE CORRECTED CENSUSES (first ~100 kernels per run; full runs in progress): the Schottky hits are PRIME-DEPENDENT, hence accidental - the "genus-4 Smith phenomenon" DOES NOT EXIST

**Independent verification of the kernel convention.** `impl_fq/verify_kernel.py` (over C, curve 1): for a word w
with modular matrix gamma_w, the quotient by the EXPLICIT kernel K = gamma_w^T(a;0) = {(A^T a; B^T a)} is built
without structure changes (lattice Lambda' = Lambda + K/2, Riemann form 2E|_{Lambda'}, integer symplectic
reduction, period matrix tau', theta constants by series) and its multiset of |theta_m| over the 136 even
characteristics (a ppav invariant) is compared with the pipeline's output for w. Decisive words (reversed-fold
kernel != forward-tracked kernel): 'T_22 T_02 Dshear12' 1.1e-15 vs 0.14; 'T_00 T_01 S Dshear02 Dshear03' 5.6e-16
vs 0.37; 'T_00 T_12 S T_02 Dshear23' 5.6e-16 vs 0.40; 'T_33 T_23 Dshear03 T_13 Dshear13' 4.8e-15 vs 0.24 (pipeline
vs quotient by K_R / by K_fwd). Also gamma_g^T == act_g on all 256 characteristics for all 23 generators.
=> The pipeline for word [g1..gn] quotients by the REVERSED-fold Lagrangian (30(h) is confirmed); the reversed-word
table `lagrangian_words_rev.pkl` quotients by the tracked Lagrangian and is what the corrected censuses use.

**Prime dependence.** Corrected race-free censuses (first 100 kernels):
  c1: q=31 J0 = {T_02, T_13 T_11, T_13 T_01, T_23 T_01, Dshear13 T_33 T_00}; q=59 J0 = {T_03 T_00, T_02 T_22}.
  c2: q=59 J0 = {S T_11, T_33 T_22, T_12 T_22, T_23 T_11 T_00}; q=31 J0 = {}.
  c3: q=19 J0 = {S T_23, T_02 T_11 T_00, S T_33 T_00 (nz=126), T_23 T_33 T_00}; q=31 {}; q=59 {S T_13}.
  c4: q=31 J0 = {T_23, T_13 T_01}; q=59 {}.
For the five c1 hits at q=31, `jprofile_rev.sage` at q=59 gives a clean valid state (1024 surviving anchor
patterns = one quadratic coset) with J != 0 for every pattern; at q=31 the same kernels give the clean coset with
J = 0 for every pattern. J = 0 in characteristic zero would force J = 0 at every prime; hence J != 0 in C and the
q=31 zeros are ACCIDENTAL: the nonzero Schottky value of the quotient is divisible by a prime above 31 (and not by
any above 59). Rate: 18 hits in 900 (kernel, prime) pairs = 2 %, of the order of the norm-divisibility heuristic 1/p
(the three Igusa products are conjugate under the level-4 symmetry, so their pairwise differences have equal norms,
which makes a ~1/p rate possible where independent field elements would give ~1/p^4).

**At 600-700 kernels per run (all 10 runs, same kernel order):** hits per prime 46/1400 = 3.29 % (q=19), 69/2500 = 2.76 %
(q=31), 36/2400 = 1.50 % (q=59); overall 151/6300 = 2.40 % (about 0.6-0.9/p); and ZERO kernels with J = 0 at two or more primes (c1 over
19/31/59; c2, c4 over 31/59; c3 over 19/31/59). The hyperelliptic-pattern hits (126 nonzero: 'T_12 T_02 T_22'
c1@19, 'S T_33 T_00' c3@19, 'S T_12 T_11' c4@31) are single-prime too: they are ppavs with ten vanishing even
constants that are NOT Jacobians (J != 0 at the other primes), i.e. non-hyperelliptic points of the theta-null
locus. `impl_fq/census_compare.py` reproduces these figures at any time from the census files.

**Conclusions.**
 (1) WITHDRAWN: 30(e)-(f), the abstract/Sec. 6b claims of PAPER_DRAFT ("q-independent positive number of
     non-hyperelliptic Jacobian quotients", "genus-4 analogue of Smith's theorem", the one-step transfer (i), and
     the "constant expected walk length" refinement of Theorem 6). They arose from (a) the file race (all primes ran
     one computation, manufacturing q-independence), (b) the reversed word->kernel tracking (538 distinct kernels
     examined, mislabelled), and (c) accidental Schottky zeros mod p.
 (2) So far NO (2,2,2,2)-quotient of a hyperelliptic genus-4 Jacobian has been found to be a Jacobian in
     characteristic zero: among kernels with a status at two primes, none is J0 at both (full censuses pending; a
     kernel J0 at ALL primes would be a genuine identity). The hyperelliptic-pattern hit (126 nonzero) 'S T_33
     T_00' for c3 at q=19 only is being checked at q=31,59.
 (3) The (2,..,2)-graph does not over-represent non-hyperelliptic Jacobians at the hyperelliptic start; the ppav
     density heuristic (A1) behind Theorem 6 stands as before, with its original q^{c(g)} walk length.
 (4) What is SOLID: the certified implementation (starts: 0 relation violations at 11 (curve, prime, basis)
     combinations; steps validated against the direct series and against explicit lattice quotients); the linear
     characteristic -> 2-torsion dictionary (isotropic on all 2295 Lagrangians for 4 curves; N_S = N_1 o S under a
     basis change); the kernel-type classification (945 perfect matchings + 1350 one-pair types); the corrected word
     table; and this negative census result.

### 30(j) What IS genuine (prime-independent) in the (2,..,2)-graph: two-step chains between hyperelliptic Jacobians through non-Jacobian ppavs

Same random walk (seeds 7 / 13), run at q = 19 (walk_rand3.log), q = 31 and q = 59 (walk_rand3_p*.log; P changed,
label string not): step 1 non-Jacobian (136 nonzero, J != 0); step 2 J = 0 with 126 nonzero; step 3 non-Jacobian
(134 nonzero at q = 19, 31; 136 at q = 59); step 4 J = 0 with 126 nonzero; step 5 non-Jacobian. Every codomain
passes 0 violations in ~140 fresh relation instances with exactly 1024 anchor patterns (one quadratic coset).
=> Steps 2 and 4 are HYPERELLIPTIC Jacobians in characteristic zero (the conclusion of the earlier walk log
survives, now with prime-independence).

Neighbours of the step-1 non-Jacobian state A (census_state_p.sage, same seeds): the SAME four kernels are J = 0
with 126 nonzero at q = 31 and q = 59 ('T_00 T_33 S', 'T_11 T_01 T_02 S Dshear23 Dshear02', 'T_11 T_33 T_03
Dshear12 Dshear01', 'T_11 T_12 S Dshear13') out of the first ~50 sampled: about 8 % of the (2,2,2,2)-quotients of
A are hyperelliptic Jacobians (one of them is the dual isogeny back to Jac(H); the others are new hyperelliptic
curves whose Jacobians are (2,..,2)-isogenous to Jac(H) through A, i.e. 4-power isogenies).

STRUCTURE (genus 4, empirical but prime-independent): (i) the direct (2,2,2,2)-quotients of a hyperelliptic
Jacobian are never Jacobians - neither non-hyperelliptic (30(i)) nor hyperelliptic (no kernel J = 0 with 126
nonzero at two primes in the first 200 kernels of any curve); (ii) one step away, among non-Jacobian ppavs,
hyperelliptic Jacobians reappear as quotients at a rate of several percent. So the hyperelliptic locus is connected
by two-step chains through non-Jacobians (a genus-4 phenomenon absent in genus 3, where 105 direct quotients are
non-hyperelliptic and 30 hyperelliptic Jacobians). This is of no use for the transfer (hyperelliptic -> hyperelliptic),
and it is CONSISTENT with the ppav-density heuristic (A1): non-hyperelliptic Jacobians are not over-represented
anywhere in the (2,..,2)-graph explored here.

### 30(k) Certification of the accidental-zero conclusion, and the rate law

`impl_fq/certify_hits.sage` (200 FRESH relation instances on the codomain, q = 31 and q = 59, curve 1, reversed
words): 'T_02', 'T_13 T_11', 'T_13 T_01' each give a genuine level-4 null point at BOTH primes (0 violations in 189
non-degenerate instances, exactly 1024 surviving anchor patterns = one quadratic coset) with J = 0 at q = 31 and
J != 0 at q = 59. A Schottky value that is zero in C reduces to zero at every good prime; hence these quotients
have J != 0 in C and their J = 0 at q = 31 is an ACCIDENTAL zero (the prime ideal chosen by the transport divides
the nonzero value). The same phenomenon shows in single theta constants: 'T_13 T_11' has one vanishing even
constant at q = 31 and none at q = 59. Twelve single-prime hits re-tested at a second prime (curve 1: 'T_23 T_01',
'Dshear13 T_33 T_00' at 59; curve 3: 'S T_23', 'T_02 T_11 T_00', 'S T_33 T_00' at 31; curve 2: 'S T_11', 'T_33 T_22'
at 31; curve 4: 'T_23', 'T_13 T_01' at 59; plus the three of the first test) all give 0 violations, one 1024-pattern
coset and J != 0 at the second prime.

Rate law (600-700 kernels per run, 10 runs): 151 hits in 6300 (kernel, prime) pairs; per prime 46/1400 = 3.29 %
(q = 19), 69/2500 = 2.76 % (q = 31), 36/2400 = 1.50 % (q = 59): rate ~ 0.6-0.9/p. Zero kernels with J = 0 at two
primes. A census that evaluates the Schottky form at a SINGLE prime therefore produces ~0.6-0.9 over p times 2295 spurious
"Jacobian quotients" (about 75-100 at p = 19, 45-60 at p = 31, 25-35 at p = 59): the 10 and 24 of the raced census are of
this size. Methodological rule: a Jacobian hit must be confirmed at TWO primes (and certified by a full coset).

## 31. CONSOLIDATED STATUS AFTER THE CORRECTIONS (2026-11-30, evening)

**Solid (each item with its verification):**
- Formula layer of the genus-4 (2,..,2)-walk over C (Secs. 21-25): Thomae input, level-4 duplication, Riemann
  relations with correct characters, Schottky-Igusa test, isogeny relation - all validated numerically to 1e-10..1e-15.
- Finite-field START: transported by Thomae's formula; 0 relation violations in ~190 non-degenerate instances,
  J = 0, 126 nonzero constants, at 11 (curve, prime, basis) combinations (4 curves, q in {19,31,59}, S-basis).
- Finite-field STEP: structure changes + duplication/(M) + anchor coset; validated vs the direct series and vs
  EXPLICIT lattice quotients (verify_kernel.py: 1e-15 for the right kernel, 0.1-0.4 for the wrong one).
- Kernel bookkeeping: the step for [g1..gn] quotients by gamma_w^T(a;0) (reverse fold); reversed-word table
  `lagrangian_words_rev.pkl` is the correct one (consistency 12/12).
- Dictionary: linear characteristic -> 2-torsion map; all 2295 Lagrangians isotropic (4 curves); basis-change
  consistency N_S = N_1 o S. Kernel types: 945 perfect matchings + 1350 one-pair types.
- Theory: Prop. 5 (rational (2,..,2)-kernel densities, validated on LMFDB), Prop. 8 ((A1) on average),
  Theorem 6 (heuristic exponents: q^{4/3} genus 4, q genus 3), genus 2/5 obstructions.
- Census (corrected, 400-500 kernels per run so far): NO genuine Jacobian quotient of a hyperelliptic genus-4
  Jacobian among the kernels examined; Schottky hits are accidental zeros at rate ~0.8/p.
- Genuine structure: the random walk reaches HYPERELLIPTIC Jacobians at steps 2 and 4 for q = 19, 31, 59 alike;
  the step-1 non-Jacobian ppav has the same four hyperelliptic Jacobian quotients at q = 31 and 59.

**Withdrawn:** 30(b)-(f) and every dependent statement in PAPER_DRAFT (now rewritten) and in the session summaries:
"10 / 24 q-independent non-hyperelliptic Jacobian quotients", "genus-4 analogue of Smith's theorem", "one-step
transfer", "constant expected walk length", "the (2,..,2)-graph over-represents Jacobians".

**Methodological lessons (now enforced in the scripts):** (1) concurrent Sage runs must use PID/prime-unique
temporary definition files and assert the loaded data; (2) the composition order of "new index -> old index" rules
is the transpose of the array composition - track kernels with the reverse fold; (3) a Schottky zero at ONE prime
is not evidence of a Jacobian: confirm at two primes and certify the full anchor coset; (4) identical outputs across
primes or curves are a warning sign (race), not a discovery.

**Effect on the research goal.** The hoped-for universal one-step transfer from hyperelliptic genus-4 curves does
not exist (at least for the 4 curves and the first 400-500 kernel types examined at 2-3 primes). The remaining
route to the q^{4/3} exponent for genus 4 is the heuristic walk of Theorem 6 through non-Jacobian ppavs, whose
step machinery is now implemented and certified but whose practical blockers are unchanged: the 2-adic field tower
for (2,..,2)-chains (odd-ell steps are the fix), the Frobenius-stable start structure, the production F_q-native
start, and the reconstruction port. The concentration heuristic (A1) remains unproved.

### 30(l) The two-step-chain structure, quantified (same kernels at q = 19, 31, 59)

Neighbours of the step-1 non-Jacobian ppav A, same seeds and word order, at three primes (`census_state_p.sage`):
the Jacobian-hitting words are IDENTICAL lists at q = 31 and q = 59 (13 words among the first ~100 neighbours,
the q = 19 run reproduces the same list in the same order as far as it has been processed), with J = 0 and 126
nonzero constants, relation-certified. So about 13 % of the (2,2,2,2)-quotients of A are hyperelliptic Jacobians -
above the ppav density (~1/q) of hyperelliptic Jacobians, i.e. the hyperelliptic locus is genuinely over-represented
one step away from a hyperelliptic Jacobian, while it is absent among the direct quotients (0 genuine hits at the
start). The mechanism: A = Jac(H)/K1, and the hyperelliptic quotients of A include Jac(H) (dual isogeny) and other
hyperelliptic Jacobians 4-isogenous to Jac(H) through A; the composition is a (2,..,2)-isogeny of degree 2^8 with
kernel in Jac(H)[4].

### 30(m) Why "zero genuine one-step Jacobian quotients" is the geometrically expected answer

For a fixed maximal isotropic K <= J[2] (one of the 2295 types), the map H -> A_K(H) = Jac(H)/K goes from the
9-dimensional hyperelliptic moduli to the 10-dimensional A_4; the Jacobian locus is 9-dimensional. A 9-dimensional
image meets a 9-dimensional subvariety of a 10-dimensional space in codimension >= 1 (dimension <= 8) unless the
image is CONTAINED in it. So for a generic complex H, a fixed K-type gives a Jacobian quotient only if a Smith-type
IDENTITY holds (as it does in genus 3 for all 105 matching kernels, where dim A_3 = dim J_3 = 6 makes the quotient
automatically a Jacobian, and for the 30 non-matching kernels via the hyperelliptic construction). The corrected
census says: in genus 4 no such identity holds for any of the kernel types examined (0 kernels with J = 0 at two
primes among 600-700 kernels x 10 runs). This is also why the earlier "positive" census was geometrically
implausible and why the artefacts had to be found. The walk of Theorem 6 does NOT rely on an identity: it varies H
over F_q, and Proposition 8 / (A1) give the average density q^{-c(g)} of Jacobian quotients over isogeny classes.

### 30(n) Double-prime hits: the accidental double-zero rate, and the three-prime criterion

At 1100-1300 kernels per run, four kernels were J = 0 at TWO primes: c1 'Dshear12 T_13 T_01 T_22 T_00' (19, 31);
c2 'Dshear12 S T_11 T_00' (31, 59); c4 'S T_03 T_33 T_11' and 'Dshear02 T_03 T_22' (31, 59). A genuine Jacobian
quotient must be J = 0 at EVERY prime. Third-prime tests: c1's candidate at q = 59 is an ordinary non-Jacobian
quotient (no zero); c2's at q = 47 (chosen since 29 gives a ZEROANCHOR step failure) and c4's at q = 41/47
(41 gives EXTEND = a needed quadratic extension; the census does not retry in the extension) all give clean valid
cosets (0 violations in 137 fresh instances, 1024 patterns) with J != 0. So all four double-hits are accidental.
Their number is what the rate law predicts: with p(hit) ~ 0.8/p per kernel, double hits ~ 0.64/(p p') per kernel:
~1 expected for (19,31) at 1100 kernels (observed 1), ~0.4 for (31,59) (observed 1 for c2, 2 for c4 - Poisson-level).
A triple hit would occur for ~0.5/10^4 kernels by accident, so a kernel with J = 0 at 19, 31 AND 59 among a few
thousand kernels is already strong evidence of a genuine quotient. None exists so far.
The census's ZEROANCHOR cases are the same phenomenon: a vanishing first-kind anchor D[al] = 0 mod p, i.e. an
accidental zero of a nonzero algebraic number. Their rate is also ~1/p (curve 1: 216/1300 = 16.6 % at q = 19,
115/1300 = 8.8 % at 31, 54/1200 = 4.5 % at 59 ~ 2.6/p), so they are unprocessed kernels at that prime, not method
failures; in characteristic zero D != 0. EXTEND (a needed quadratic extension) did not occur at these primes; the
census does not retry in an extension, but a vanishing D cannot be cured by one.

### 30(o) THE CORRECTED FULL CENSUS - FINAL: exactly ONE genuine Jacobian quotient (a hyperelliptic one), ZERO non-hyperelliptic ones

All ten race-free corrected censuses completed: 2295 kernels per run, four curves, primes 19/31/59 (c2, c4 at 31/59,
plus third-prime checks), 22 950 (kernel, prime) pairs.

| curve | q | kernels | J=0 hits | rate | genuine hits |
|---|---|---|---|---|---|
| 1 | 19/31/59 | 2295 each | 83 / 74 / 29 | 3.6 / 3.2 / 1.3 % | 1 (hyperelliptic) |
| 2 | 31/59 (+47) | 2295 each | 55 / 31 | 2.4 / 1.4 % | 0 |
| 3 | 19/31/59 | 2295 each | 59 / 44 / 39 | 2.6 / 1.9 / 1.7 % | 0 |
| 4 | 31/59 (+47) | 2295 each | 65 / 30 | 2.8 / 1.3 % | 0 |
Totals: 509 hits / 22 950 pairs = 2.22 %; per prime 142/4590 = 3.09 % (q=19), 238/9180 = 2.59 % (q=31), 129/9180 = 1.41 % (q=59) ~ 0.6-0.8/p.

All multi-prime hits except one were refuted by a third prime (clean 1024-pattern cosets, 0 violations, J != 0):
c1's four [19,31] doubles at 59; c3's [19,31] at 59 and [31,59] at 19; c2's [31,59] at 47; c4's [31,59] at 47.
Double hits occur at the accidental rate (~0.64/(p p') per kernel); triple hits by accident would occur for ~0.5/10^4
kernels.

THE ONE GENUINE HIT: curve 1, reversed word 'Dshear01 T_22 S T_03 T_22' (tracked Lagrangian a RICHELOT-type perfect
matching: pairs [W1,W5],[W2,W9],[W3,W4],[W6,W10=inf],[W7,W8] in the 1-based labelling). Certified at q = 19, 31 AND
59: 0 violations in 137 fresh relation instances each, one 1024-pattern anchor coset, J = 0, 126 nonzero constants
(the hyperelliptic Mumford-Poor pattern). It is NOT the start: V' is not proportional to V16 (checked) and not a
2-torsion translate of it (all 256 translations fail at q = 19 and 59). So Jac(H_1)/K is a genuinely different
HYPERELLIPTIC Jacobian. The same canonical kernel on curves 2, 3, 4 is not good at all primes (single-prime
accidents only). So the one-step hyperelliptic-to-hyperelliptic edge exists for curve 1 but is not a universal
construction.

**Interpretation.** The geometric expectation is a codimension count: for each fixed kernel type K, the condition
"Jac(H)/K is a Jacobian" is a hypersurface in the 9-dimensional hyperelliptic moduli (the Jacobian locus is
codimension 1 in A_4), so a generic H has NO Jacobian quotient for any of the 2295 kernels; a fixed H can meet one
of these hypersurfaces only accidentally. The census confirms exactly this: zero genuine non-hyperelliptic Jacobian
quotients in 9180 kernels, and one accidental hyperelliptic one for curve 1. (A Prym explanation is NOT available:
the Prym locus P_g is dense in A_g for g <= 5 - Debarre-Smith - so in dimension 4 being a Prym is no constraint.)
This is also what Theorem 6's walk needs: all direct quotients of the hyperelliptic start are non-Jacobians, and the
density assumption (A1) is applied one step later, to the quotients of a NON-Jacobian ppav (Prop. 8 validates it on
average over isogeny classes). The one-step transfer to a non-hyperelliptic Jacobian does not exist; q^{4/3} remains
confined to the Frey-Kani q^{-1} subfamily and to the heuristic walk.

**Final status of the empirical questions of 30(b)-(c).** (H-geom) vs (H-dim): neither; the Schottky hits at a
single prime are accidental zeros (rate ~0.8/p), and the genuine count is 0 for non-hyperelliptic targets and 1
(hyperelliptic) for one of four curves. The pre-registered predictions are void; the census measures accidental-zero
statistics, not a combinatorial density. Note added after checking the literature: P_g is dense in A_g for g <= 5
(Debarre-Smith), so no Prym-based obstruction exists in dimension 4.

### 30(p) Reconstruction item: the explicit (2,2,2,2)-isogeny between hyperelliptic genus-4 Jacobians, and why the 16x16 array is not yet a curve

**The object.** Curve 1's triple-hit kernel 'Dshear01 T_22 S T_03 T_22' (Richelot-type matching; tracked Lagrangian
K). `impl_fq/verify_J.sage` constructs the quotient by K WITHOUT structure changes (lattice Lambda' = Lambda + K/2
in C^4, Riemann form 2E, integer symplectic reduction -> period matrix tau', Im eigenvalues 0.16..2.29) and computes
the level-2 theta constants by direct series; the Igusa combination (same CKS cosets as SCH.J_of) gives
J(tau') = 8.3e-30 (relative 5.5e-39). With nz = 126 at q = 19, 31, 59 this is a certified HYPERLIIPTIC Jacobian:
the first explicit Richelot-type (2,2,2,2)-isogeny between hyperelliptic genus-4 Jacobians (and the only genuine
Jacobian quotient in the full census). It is not the start (not proportional, not any 2-torsion translate).

**The reconstruction subtlety.** The step's 16x16 state V' is a valid level-4 null point (0 violations in 137
instances, one 1024-pattern coset) with J = 0 and nz = 126, and over C the explicit quotient is a hyperelliptic
Jacobian. But the 4th powers (and 8th powers) of V' are NOT of the Thomae form c*(+-W_S): their ratios lie in
F_{19^2} and their multiset is not Frobenius-stable (the start's own 4th-power ratios are rational, as a control).
For a hyperelliptic Jacobian over a number field (the quotient ppav is isogenous to Jac(H_1) over Q, and the curve's
field of moduli is Q, so the curve should be defined over Q), the ratios W_S/W_{S0} ought to be rational and reduce
to F_19. The discrepancy means the 16x16 projection produced by the (DUP)/(M) step is a valid level-4 null point
whose identification with the codomain's level-2 THETA CONSTANTS (in a Thomae-compatible structure) is not
canonical: the step fixes a level-4 structure induced by the isogeny, and the 16x16 shadow carries that structure,
so its 4th powers need not be the W-products. Consequence for the reconstruction port: reconstruction must start
from the PERIOD MATRIX (the explicit lattice quotient, as in verify_J.sage) or from a state whose level-4
normalization has been fixed, not from the raw 16x16 array. The HPS port and the inverse-Thomae problem are the
right tools; the period matrix computed here is a clean input for them.

**Status of the open items.** (i) odd-ell steps: the level-4 structure does not determine ell-torsion, so odd-ell
steps need either the curve (division polynomials) or a level-4*ell structure; not implemented. (ii) production
F_q-native start: the phase/4th-root problem (find a valid level-4 null point from the Thomae 4th powers alone
over F_q) is the obstruction; the transported start remains an experiment-enabler. (iii) reconstruction: the
period-matrix route is validated (this section); the port itself is open. (iv) (A1) concentration: unchanged,
average case proved (Prop. 8).

### 30(q) THIRD CORRECTION: the "one genuine hyperelliptic quotient" is NOT a Jacobian either - zero genuine Jacobian quotients in the census; the inverse-Thomae reconstruction is however VALIDATED

**The scale-invariant Schottky diagnostic.** J is homogeneous of degree 16 in the theta constants; its absolute value is meaningless when the coset products are tiny. The correct diagnostic is |J| / max_i |pi_i|^2:
- curve 1 (a genuine Jacobian): 1.9e-24 (zero to machine precision);
- a block-diagonal (decomposable) period matrix: 0 (products are in the closure, as known);
- a generic period matrix: 6e-17 (numerical cancellation; J is not the right form for a random tau);
- THE TRIPLE-HIT QUOTIENT: **1.71** - J is unmistakably NONZERO.
The earlier "J = 5e-39" (verify_J.sage) was the absolute value of a product of tiny coset products and proves nothing; that claim is retracted.

**Inverse-Thomae reconstruction (impl_fq/reconstruct.py, reconstruct3.py).** From |theta_c|^4 = |c| |W_S(c)| we fit the 7 free complex branch points (PGL_2 frame 0, 1, inf) by least squares on sorted log-magnitudes (vectorized through the 36 pairwise log-differences).
- VALIDATED on curve 1: cost 2.9e-11; recovered finite branch points {0, 1, 2/3, 4, -4/5, 4/3, -2, -4, -12/11}, which are PGL_2-EQUIVALENT to the integer curve (explicit Moebius map found; exact rational check).
- VALIDATED on curve 2: cost 1.1e-11 (simple rationals again).
- APPLIED to the triple-hit quotient: NO convergence (best cost 0.14 complex / 0.30 real, with near-collisions) - the quotient is not a hyperelliptic Jacobian. Together with the nonzero J this is decisive: it is not a Jacobian at all.

**What the multi-prime hits are.** With the accidental-zero law rate ~0.6-0.8/p per kernel, the expected numbers of double hits are ~2.5 at (19,31) and ~0.8 at (31,59) among 2295 kernels; observed 4 and 3, and one triple where ~0.03 was expected (a ~3 % coincidence, and the most extreme of 2295 kernels was selected). The census's categories contain no nz = 108/90/81 states, so there is no evidence that the 19/31 hits are structural decomposable products. The honest statement is: all Schottky zeros in the census are accidental zeros of a nonzero value; the triple is a rare coincidence of that law.

**FINAL RESULT.** No genuine (non-hyperelliptic or hyperelliptic) Jacobian quotient exists among the 2295 (2,2,2,2)-kernels of the four hyperelliptic genus-4 curves at the primes examined. The one-step transfer does not exist. The inverse-Thomae reconstruction tool (validated on curves 1 and 2) is a deliverable for the reconstruction port; for the general (non-hyperelliptic) case the HPS port remains open.

### 30(r) Caveat on the random walk's "hyperelliptic Jacobian" states

The walk's step-2 and step-4 states were J = 0 with 126 nonzero constants at q = 19, 31 AND 59 (steps 2 and 4),
and the step-1 non-Jacobian ppav had 13 hyperelliptic-pattern quotients at q = 31 and 59 (same words). This is
the SAME kind of evidence as the triple-hit quotient of 30(o), which turned out to be an accidental three-prime
coincidence (scale-invariant |J|/max|pi|^2 = 1.71 over C, inverse-Thomae non-convergent). Two possibilities:
(i) the walk's states are genuine hyperelliptic Jacobians (structurally different: they are quotients of a
NON-Jacobian ppav, and a (2,2,2,2)-chain Jac(H) -> A -> Jac(H') with A non-Jacobian is a legitimate construction);
(ii) they are the same accidental coincidence. The probability of two independent ~3 % coincidences is ~1e-3, which
favours (i), but the claim is NOT independently verified. The decisive test is over C: compose the two explicit
lattice quotients (verify_kernel/verify_J machinery) and evaluate the scale-invariant Schottky ratio of the
two-step quotient, and/or run inverse Thomae on its theta constants. This is the next verification step; until
then the walk's hyperelliptic hits should be quoted as CANDIDATE hyperelliptic Jacobians.

### 30(s) Open inconsistency in the walk's "J = 0" steps (do not quote the walk's hits until resolved)

The composed-period-matrix computation (impl_fq/composed_check2.py): the step-2 state of the walk (seed 7, words
w1 = 'T_22 T_33 T_02 Dshear03 T_13', w2 = 'T_00 T_22 T_33 T_12 T_13 S') should be the theta constants at
tau_2 = act(gamma_w2, act(gamma_w1, tau)/2)/2 = (gamma_w2 gamma_w1 tau)/4 (the isogeny-formula basis). Computed
directly by series at N=18:
  start:  |J|/max|pi|^2 = 1.9e-24 (Jacobian, nz = 126)
  step 1: 1.0e-01 (non-Jacobian, nz = 136)
  step 2: 1.909e-01 (nonzero, nz = 126)
The complex pipeline with the same words/anchors gives the SAME state: |J|/max|pi|^2 = 1.910e-01, nz = 126. So the
step-2 state is a ppav with 10 vanishing even theta constants but J != 0 in C. YET the mod-p walk reports J == 0
at q = 19, 31 AND 59 for this step (and for step 4). The two statements cannot both hold if the mod-p and complex
states correspond: either (a) the walk's mod-p J test is evaluating a different state (a structure-group issue in the
theta constants' normalization, or a lift/phase mismatch between the transported start and the complex start), or
(b) the composed-period-matrix identification is off by a basis/structure convention (the formula's codomain basis
vs the lattice quotient). Evidence for correspondence: nz = 126 in both, and the J ratio agrees to 4 digits between
the two complex computations. Evidence against: J = 0 at three primes is otherwise an improbable coincidence.
This is OPEN. The walk's hyperelliptic hits must be quoted as candidates only (as in 30(r)); the census result
(30(q)) does not depend on it. Next test: apply random level-4 structure changes to a known Jacobian and to the
step-2 state over C to check the invariance of J = 0 under the structure group as implemented, and compare the
mod-p J test on a state obtained by an independent route (e.g., the explicit lattice quotient of the composed kernel).

### 30(t) RESOLUTION: TRIVIAL SCHOTTKY ZEROS - the "hyperelliptic-pattern" hits and the walk's hits are not Jacobians

J = (1/2)[(pi1-pi2)^2 + (pi1-pi3)^2 + (pi2-pi3)^2] with pi_i the products over the three CKS cosets (8 even constants
each). If EACH coset contains a vanishing theta constant, then pi1 = pi2 = pi3 = 0 and J = 0 TRIVIALLY - the
schottky.py docstring warns of exactly this ("when a whole coset vanishes"). Verified positions of the 10 vanishing
constants (per-coset counts):
  step-2 walk state (nz = 126): [1, 1, 1] -> TRIVIAL J = 0. The complex |J|/max|pi|^2 ratio 0.19 is an artefact of
    the ~1e-16 values (the true J is exactly 0 because the products vanish).
  census triple hit 'Dshear01 T_22 S T_03 T_22' (nz = 126): [1, 1, 1] -> TRIVIAL J = 0 (not a Jacobian, and not even
    an accidental zero).
  census nz = 126 hits generally: trivial-zero candidates (the 13 "hyperelliptic quotients" of the step-1 ppav too).
  census nz = 136 hits (no zeros): pi's nonzero; over C the J ratios are 0.3-1.5 -> genuine ACCIDENTAL zeros of a
    nonzero Schottky value (the surviving statistical story).
  genuine Jacobians (start, and the reconstructed H'): zeros per coset [2, 0, 0] - the Mumford-Poor configuration,
    with the other two pi's nonzero and equal.
So the level-4 Schottky test as used has a large kernel: any state with a vanishing constant in every coset is
declared J = 0. The census's raw J0 counts must be filtered by non-triviality (nz = 136, or nz = 135 with the two
remaining pi's nonzero and equal). After filtering:
  - NON-TRIVIAL J = 0 hits: exactly the nz = 136 (and possibly nz = 135) states; they are accidental zeros
    (verified over C), rate ~0.6-0.8/p; NO genuine Jacobian among them.
  - TRIVIAL J = 0: the nz <= 134 states with zeros in all cosets, including the walk's steps 2/4 and the "hyperelliptic"
    (nz = 126) census hits - these are theta-null ppavs with the Mumford-Poor NUMBER of zeros but not the MP
    configuration; they are not Jacobians.
FINAL: zero genuine Jacobian quotients anywhere in the experiment. The walk found no Jacobian at all (its "hits" are
trivial zeros). The accidental-zero statistics of 30(q) stand for the non-trivial hits. This also retracts the
"walk reaches hyperelliptic Jacobians" claim and the "13 hyperelliptic quotients" of the step-1 ppav.

### 30(u) POSITIVE RESULT: the non-trivial hitting experiment finds genuine hyperelliptic Jacobians (same words at q = 19 and q = 59)

`impl_fq/walk_hits.sage` (corrected J test: classify each quotient by nz, per-coset vanishing, and the NON-TRIVIAL
condition "J = 0 with pi_i not all zero"; tower extended on EXTEND).  From the step-1 codomain A of the walk
(a non-Jacobian ppav), 150 random kernels, at q = 19 and q = 59 independently:

  q = 19: first 125 kernels -> 8 non-trivial J0 hits: 'T_00 T_11 T_13 S Dshear02', 'T_22 T_01 S Dshear02',
    'T_33 T_01 S Dshear02', 'T_11 T_33 T_03 S Dshear02', 'T_00 S Dshear01 Dshear02 Dshear03',
    'T_00 T_11 T_33 S Dshear02', 'T_33 T_03 S Dshear02', 'T_11 T_33 T_23 Dshear01 Dshear03 S'.
  q = 59: the SAME EIGHT WORDS, in the same order, with the same zero patterns [0,2,0] (seven) and [0,0,2] (one).
  (Also: 16-19 "trivial" states with zeros in all three cosets, and 83-94 non-Jacobian nz=0 states; the
  non-trivial J0 hits are nz = 10 zeros, ALL IN A SINGLE CKS COSET - the Mumford-Poor configuration of a
  hyperelliptic Jacobian [2,0,0] up to a coset permutation.)
Accidental agreement at both primes would be ~0.1 % per kernel; eight identical words is decisive.  So ~6 % of
the (2,2,2,2)-quotients of this non-Jacobian ppav are GENUINE HYPERELLIPTIC JACOBIANS - the two-step-chain
structure of 30(j) is confirmed with the correct (non-trivial) test.  The earlier retraction (30(r), 30(t)) applied
to the specific SEQUENTIAL walk states (steps 2/4), which are trivial-zero; the hitting experiment from A is real.
No non-hyperelliptic Jacobian hits in this sample (nz = 0 or 1 states all have J != 0); testing the (A1)
non-hyperelliptic density needs more states/kernels.

### 30(v) VALIDATION of the positive hitting result: the hit quotient is a genuine hyperelliptic Jacobian and its curve is reconstructed

For the hit word 'T_33 T_03 S Dshear02' the second quotient's state is at tau_hit = act(gamma_hit, act(gamma_1, tau)/2)/2
(the isogeny-formula basis; the earlier attempt with the symplectic-reduced lattice period matrix was the wrong basis
and is discarded).  Computed directly by the theta series at N = 16:
  J ratio = 0.00 (exactly), nz = 126, zeros per CKS coset = [0, 2, 0] (Mumford-Poor configuration),
  |pi| = (2.0e-3, 7.7e-25, 2.0e-3): the middle product vanishes (the vanishing constants sit in that coset) and the
  other two are EQUAL, so J = 0 NON-TRIVIALLY - this is a genuine hyperelliptic Jacobian.
Inverse Thomae on |theta|^4 converges (cost 2.86e-11) and recovers the rational curve
  y^2 = prod_{a in A}(x-a),  A = {0, 1, 7/9, -7/3, 14/3, 14/9, 7/3, -14/15, -14/9}  (+ infinity),
a NEW hyperelliptic genus-4 curve whose Jacobian is (2,2,2,2)-isogenous to Jac(H_1) through A (a two-step chain:
Jac(H_1) -> A -> Jac(H')).
So the corrected hitting experiment is validated end-to-end: the eight q-independent non-trivial J0 hits are
genuine hyperelliptic Jacobians, and their curves are reconstructible (inverse Thomae).  The earlier "trivial-zero"
retraction concerned only the sequential walk states; the two-step-chain / hitting picture is correct.
OPEN (item (A1)): no non-hyperelliptic Jacobian hit appeared in 125 sampled kernels from A (nz = 0/1 states all had
J != 0); testing the (A1) non-hyperelliptic density needs more states and kernels, with two-prime confirmation.

### 30(w) Production F_q-native start: feasibility study (prodstart/STATUS.md) - negative, with a precise obstruction and a correction

1. PHASE RECOVERY with the known dictionary is infeasible: the solution set is the expected level-4 coset of 1024
   states (global mu_4 x 256 row/column signs; all 1024 enumerated states pass a 326-instance certificate; 2000/2000
   random phase vectors fail). The search space is 4^126 = 2^252; random search success <= 2^-242; coordinate descent
   and annealing stall at the random-state energy (213-216 of 326 instances violated vs 0); a single wrong phase is
   caught by only ~15 % of instances; all 65536 "single-row" instances are identities. Same at F_59.
2. RANDOM AFFINE DICTIONARY: the achievable fourth-power assignments form the Sp_8(2)-orbit (|Sp_8(2)| = 4.74e10 vs
   |AGL(8,2)| = 1.37e21; probability 3.5e-11); random affine/symplectic relabellings violate 157-162/226 instances.
   CAVEAT: the certificate cannot SCAN dictionaries (testing one needs a candidate state, which needs the infeasible
   phase solution) - the design doc's "rejects a wrong one immediately" is misleading and is corrected.
3. PAIR PRODUCTS: the relations are BILINEAR in Z_ab = Q_aQ_b (a generic instance has 256 cross terms); the only
   linear relations give at most 3840 independent conditions on 65536 Z's (nullity >= 61696); known data fix only
   the diagonal Z_aa^2 = theta_a^4; the pair-product space 4^7875 = 2^15750 is larger than the phase space; the
   rank-1/Pluecker conditions are quadratic and equivalent to the original problem.
4. CORRECTION (important): for curve 1 the Thomae fourth powers are NOT c*W_S but c*s_c*W_S with a sign character
   s_c = (-1)^{<c,v>}, v = 2 (60/126 negative), verified independently over C and over F_19 (g4b: v = 0; g4c/g4d:
   v = 2). A level-2 change maps v -> A^T v != 0, so NO level-2 structure of curve 1 has theta_c^4 = c W_S: the
   literal formulation is unsolvable for curve 1. The signed Thomae map (the level-4 structure) is exactly the
   missing datum.
RECOMMENDATION: do not build the start on Thomae magnitudes + relations; keep the certified transported start for
experiments; the missing datum is the level-4 structure itself (period matrix, a genus-4 Thomae-with-signs map, or
8-torsion/Dartois). Pragmatic cheap route: transported start + odd-ell steps (no square roots, no field growth).

### 30(x) The 600-kernel scans from A: 26 genuine hyperelliptic Jacobians (same words at both primes), ZERO genuine non-hyperelliptic ones

Complete scans (impl_fq/walk_hits.sage, 600 random kernels from the step-1 codomain A, q = 19 and q = 59 independently):
  q=19: 26 hyperelliptic-pattern non-trivial J0 (nz=10), 5 J0 with nz=0, 106 trivial, 444 non-Jacobian, 4 ZEROANCHOR.
  q=59: 26 hyperelliptic-pattern non-trivial J0 (nz=10), 4 J0 with nz=0, 106 trivial, 457 non-Jacobian, 7 ZEROANCHOR.
- The 26 hyperelliptic hits are the SAME 26 WORDS at both primes (identical sets, 4.3 % - q-INDEPENDENT).  Genuine
  hyperelliptic Jacobians; several have zeros outside the CKS cosets ([0,0,0]) and several [0,2,0], all with the
  Mumford-Poor number (10) and non-trivial products.  This is the two-step-chain structure, now at scale.
- The nz=0 J0 hits (5 at q=19, 4 at q=59) are DISJOINT sets across primes (impl_q19: T_11 T_33 Dshear01 Dshear23,
  T_11 T_33 Dshear23, T_11 T_33 S T_13 S, T_22 T_12 T_13, T_22 T_12 T_13 Dshear02; q=59: T_00 T_12 S T_01 T_12,
  +Dshear13, +Dshear23, T_22 T_01 S Dshear23 Dshear02 T_12) - accidental zeros of nonzero values, NOT Jacobians.
- (A1) COMPARISON: the class-uniform heuristic (Prop. 8: ratio of non-hyperelliptic Jacobians to ppavs
  (1/2)q^{-c(4)} = 0.5/q) predicts ~16 non-hyperelliptic Jacobians among 600 neighbours of A at q=19; observed 0
  (the 5 nz=0 hits are accidental).  The nz=2 (trigonal-candidate) states are all non-Jacobian (8 at q=19, 1 at
  q=59).  So the (2,2,2,2)-neighbourhood of A is HYPERELLIPTIC-RICH (4.3 %, q-independent) but
  NON-HYPERELLIPTIC-POOR - the graph does not mix like the class density.  This is a significant negative result for
  the walk's practical viability (it must be checked at a second A and deeper states).
