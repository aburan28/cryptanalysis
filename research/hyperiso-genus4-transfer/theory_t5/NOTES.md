# theory_t5 — What is PROVABLE about assumption (A1) on average over isogeny classes

Session 4 (2026-11-29/30, sub-agent). Question: for genus g = 3, 4, 5, is the spread of Jacobians
over abelian-variety isogeny classes over F_q in proportion to class size ("assumption (A1)",
density of non-hyperelliptic Jacobians among ppavs in a class ≈ const · q^{-c(g)}, c(g) =
(g-2)(g-3)/2) — how much of this is a theorem, and do the LMFDB data (avfq_smallq.tsv) support
the rest?

Tags: **[P]** proved below (proof included); **[V]** verified from the cited source (theory_t2/NOTES.md
tags, or read there); **[C]** computed here (script + exact numbers); **[H]** heuristic;
**[O]** open.

Files: `analyze_means.py` (+ `analyze_means.log`), `constants.py`, `quartic_f2.py`.
Data: `/Volumes/SSD990/llm/tmp/opencode/hyperiso/avfq_smallq.tsv` (LMFDB `av_fq_isog`,
extracted by the parent session; columns `jacobian_count` = #curves in the class,
`hyp_count` = #hyperelliptic among them, `principal_polarization_count` = #ppavs in the class,
`size` = unpolarized class size; `curve_count`, `abvar_count` are POINT counts, not class counts).

---

## 0. Setup and the two exact identities

Fix g and q. Let I_g(q) = set of F_q-isogeny classes of g-dimensional abelian varieties;
for c ∈ I_g(q): J_c = #F_q-isomorphism classes of genus-g curves with Jacobian in c
(= `jacobian_count`), H_c = #hyperelliptic among them, P_c = #ppavs in c
(= `principal_polarization_count`).

* **[P] Identity (Torelli).** Σ_{c∈I_g(q)} J_c = #C_g(q) := #isomorphism classes of genus-g
  curves over F_q, and Σ_c P_c = #P_g(q) := #isomorphism classes of ppavs over F_q.
  (Curves ↔ canonically polarized Jacobians bijectively over F_q, twists included; each Jacobian
  lies in exactly one class; each ppav lies in exactly one class.) The first identity is usable in
  the data only where the curve tables are complete, i.e. where `jacobian_count` is populated on
  every class. **[C]** This holds at exactly 7 cells: (g,q) = (3,2),(3,3),(3,4),(3,5),(4,2),(4,3),(5,2)
  (analyze_means.py coverage scan). External validation: the fractions of classes containing a
  Jacobian reproduce Costa et al. (arXiv:2002.02067) Table 5.1 exactly — 108/215, 479/677,
  2611/2953 at g=3, q=2,3,5 — so the LMFDB per-class curve counts are the same complete data.

---

## 1. The counting ingredients (status of each)

### 1.1 Number of isogeny classes **[V]**
DiPippo–Howe (JNT 73 (1998) 426–450 + corrigendum; arXiv:math/9803097, Thm 1.1, read in theory_t2):
#I_g(q) ∼ v_g · r(q) · q^{g(g+1)/4}, r(q) = φ(q)/q, with explicit error term; non-ordinary classes
are O(q^{(g+2)(g-1)/4}) = o of the main term. **Correction to the parent's phrasing:** the prefactor
is v_g·φ(q)/q, not "v_g(φ)" = v_g·φ(q). v_g = (2^g/g!)·∏_{j=1}^g (2j/(2j-1))^{g+1-j}:
v_2 = 32/3 ≈ 10.667, v_3 = 1024/45 ≈ 22.756, v_4 = 65536/1575 ≈ 41.610,
v_5 = 33554432/496125 ≈ 67.633 (constants.py, exact fractions).
Corroboration at (4,5): predicted 104 025 vs 105 600 actual ordinary classes (DKRV, arXiv:2003.05380
Table 2) **[V]**.

### 1.2 Number of ppavs **[V]**
Howe 2022 (Ann. H. Lebesgue 5, 677–702; arXiv:2005.14365, p. 2, read in theory_t2): #P_g(q) ∼
2·q^{g(g+1)/2} as q → ∞ ("well-known": irreducible coarse moduli space + generically two twists —
the generic ppav has automorphism group {±1}, giving two F_q-forms per generic coarse point).
Howe p. 3 also states the consequence: mean #ppavs per class = (2q/(v_g·φ(q)))·q^{g(g+1)/4}.

### 1.3 Number of curves of genus g ≥ 3 — proved here **[P]** (appears to be folklore; no citation found)
**Theorem 1.** For fixed g ≥ 3, as q → ∞ over prime powers,
  #C_g(q) = q^{3g-3} · (1 + O_g(q^{-1/2})).
For g = 2 the leading constant is 2: #C_2(q) = 2q³(1 + O(q^{-1/2})).

*Proof.* Let M_g be the coarse moduli scheme (over Z; work over F_q). (a) M_g is geometrically
irreducible of dimension 3g-3 and of bounded complexity for fixed g, so Lang–Weil gives
#M_g(F_q) = q^{3g-3} + O_g(q^{3g-7/2}). (b) Stratify by automorphism group. For an F_q-point x
of M_g (a Galois-stable geometric isomorphism class [C_0]) the F_q-isomorphism classes of curves
over x are the twists of the stable class, a torsor/H^1-count bounded by |Aut(C_0)|; if
Aut(C_0) = 1 the Frobenius-semilinear isomorphism σ: C_0 → C_0^{(q)} is unique and therefore
satisfies the cocycle condition automatically, so x carries **exactly one** F_q-isomorphism class
(and 1 = the number of H^1(Ẑ, 1)-classes). (c) |Aut(C)| ≤ c(g) for all genus-g curves in all
characteristics: the inertia of the DM stack M_g over Z is finite type over a noetherian base,
so stabilizer orders are bounded. (d) The locus of curves with Aut ≠ 1 is a proper closed subset of
M_g for g ≥ 3 (the general curve has trivial automorphism group): over Q this is classical; since
the Aut = 1 locus is a nonempty open subset of finite type over Z, its image in Spec Z misses only
finitely many primes, and the remaining small characteristics are covered by the same
fixed-subspace argument on canonical models (for g = 3: plane quartics; for g = 4: (2,3)-complete
intersections; for g = 5: canonical curves in P^4) — at (g,p) = (3,2) verified computationally in
quartic_f2.py, which shows every non-identity γ ∈ PGL_3(F_2) fixes only a proper sublocus of smooth
quartics. Hence #{x ∈ M_g(F_q): Aut ≠ 1} = O_g(q^{3g-4}) by Lang–Weil on the (finitely many)
components, and these points carry at most c(g) curve classes each. Summing:
#C_g(q) = #{Aut=1 points}·1 + O_g(q^{3g-4}) = q^{3g-3} + O_g(q^{3g-7/2}). ∎

Remarks. (i) The twist constant m_g ("#C_g(q) ~ m_g q^{3g-3}") is therefore **m_g = 1 for g ≥ 3**
(generic Aut trivial) and m_2 = 2 (every genus-2 curve carries the hyperelliptic involution,
Aut ⊇ {±1}, two twists per generic coarse point). This is exactly parallel to Howe's ppav
constant 2 (generic Aut(ppav) = {±1}); the two 2's cancel in every ratio below. (ii) For g = 2 the
statement is classical with exact formulas (see 1.4). (iii) The same argument on H_g gives the
hyperelliptic count's order 2q^{2g-1} in every characteristic.

### 1.4 Hyperelliptic curves **[V]**
Nart, "Counting hyperelliptic curves" (Adv. Math. 221 (2009) 774–787): exact closed formula
(polynomial in q) for odd q; leading term H_g(q) = 2q^{2g+1}/(q²-1)(1 + O(1/q)) — the "standard
count" used in RESEARCH_NOTE 20(c). Char 2, g = 3: exact formula by Nart–Sadornil (FFA 10 (2004)
198–220) **[V]**. No closed formula for g = 4,5 in char 2 **[O]** (empirically, see §4, the odd-q
leading term is close at q = 4 but 20–25% above the LMFDB sums at q = 2 for g = 4,5 — either
incomplete hyperelliptic lists at those cells or a different char-2 constant; unresolved).

### 1.5 Data check of every constant **[C]** (analyze_means.py / analyze_means.log)

| g | q | #classes | v_g(q) | v_g | v_g(q)/v_g | #curves (ΣJ) | m_g(q) = ΣJ/q^{3g-3} | ΣH | 2q^{2g+1}/(q²-1) |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 2 | 215 | 53.75 | 22.756 | 2.36 | 154 | 2.406 | 76 | (85.3; char 2) |
| 3 | 3 | 677 | 37.61 | 22.756 | 1.65 | 1331 | 1.826 | 526 | 546.8 |
| 3 | 4 | 1397 | 43.66 | 22.756 | 1.92 | 6510 | 1.589 | 2162 | (2184.5; char 2) |
| 3 | 5 | 2953 | 29.53 | 22.756 | 1.30 | 22680 | 1.452 | 6508 | 6510.4 |
| 4 | 2 | 1645 | 102.81 | 41.610 | 2.47 | 1044 | 2.039 | 264 | (341.3; char 2) |
| 4 | 3 | 10963 | 67.67 | 41.610 | 1.63 | 30966 | 1.573 | 4463 | 4920.8 |
| 5 | 2 | 14325 | 158.27 | 67.633 | 2.34 | 7829 | 1.911 | 1070 | (1365.3; char 2) |

(v_g(q) = #classes/(r(q)q^{g(g+1)/4}); q=4 has r = 1/2.)
Reading: v_g(q) → v_g and m_g(q) → 1 from above, at the expected O(1/q)-ish rate, at every
genus; the hyperelliptic sums match the odd-q formula to 0.03% (3,5), 4% (3,3), 9% (4,3) —
consistent with 20(c). **Both** small-q inflations (of classes and of curves) are of the same
size in each cell, and they cancel in the ratio of means (§4) — the ratio is accurate at q ≤ 5
to ±10% while the ingredients individually are off by up to 2.5×. This cancellation is an
empirical observation **[C]**, not something the O(q^{-1/2}) error terms predict.

---

## 2. The average-case proposition **[P]** (paper-ready)

> **Proposition (A1 on average: ratio of means).** Fix g ≥ 3 (cases of interest g = 3, 4, 5) and
> let q → ∞ over odd prime powers. Keep the notation of §0, and put
> c(g) := g(g+1)/2 − (3g−3) = (g−2)(g−3)/2  (so c(3) = 0, c(4) = 1, c(5) = 3), and
> v_g := (2^g/g!)·∏_{j=1}^g (2j/(2j−1))^{g+1−j} (v_3 = 1024/45, v_4 = 65536/1575,
> v_5 = 33554432/496125). Then:
>
> (i) *(identities)* Σ_{c∈I_g(q)} J_c = #C_g(q) and Σ_c P_c = #P_g(q).
>
> (ii) *(counts)* #C_g(q) = q^{3g−3}(1 + O_g(q^{−1/2})); #I_g(q) = v_g·(φ(q)/q)·q^{g(g+1)/4}(1+o(1))
> [DiPippo–Howe]; #P_g(q) = 2q^{g(g+1)/2}(1+o(1)) [Howe 2022].
>
> (iii) *(means over classes)*
>   (1/#I)·Σ_c J_c = (q/φ(q))·(1/v_g)·q^{3g−3−g(g+1)/4}·(1 + O_g(q^{−1/2})),
>   (1/#I)·Σ_c P_c = (q/φ(q))·(2/v_g)·q^{g(g+1)/4}·(1+o(1))  [Howe 2022, p. 3].
>
> (iv) *(ratio of means)*
>   Σ_c J_c / Σ_c P_c = (1/2)·q^{−c(g)}·(1 + o(1));
>   non-hyperelliptic Jacobians:
>   Σ_c (J_c − H_c) / Σ_c P_c = (1/2)·q^{−c(g)}·(1 − 2q^{4−g}/(q²−1) + O_g(q^{−1})),
>   using Nart's Σ_c H_c = 2q^{2g+1}/(q²−1)·(1 + O(q^{−1})).
>
> In particular the mean number of non-hyperelliptic Jacobians per isogeny class is
> (q/φ(q))·v_g^{−1}·q^{3g−3−g(g+1)/4}·(1 − 2q^{4−g}/(q²−1)), numerically
> 0.0440·q³·(1 − 2q/(q²−1)) (g=3), 0.0240·q⁴·(1 − 2/(q²−1)) (g=4),
> 0.0148·q^{9/2}·(1 − 2q^{−1}/(q²−1)) (g=5), and the mean density of non-hyperelliptic
> Jacobians among ppavs, averaged over classes, is Θ(q^{−c(g)}) with leading constant 1/2.
>
> *This is a statement about ratios of means over isogeny classes. It does not assert that any
> individual class contains ≈ ρ·P_c Jacobians; that concentration is exactly the remaining
> heuristic content of (A1) (§3).*

*Proof.* (i) is Torelli (§0). (ii): Theorem 1 above; DiPippo–Howe Thm 1.1 (non-ordinary classes
are O(q^{(g+2)(g−1)/4}) = o(q^{g(g+1)/4}), so the count of all classes is asymptotic to the
ordinary one); Howe 2022 p. 2. (iii): divide (ii)'s identities by the class count; the ppav mean
is stated by Howe (p. 3). (iv): take the ratio of (iii); for the non-hyperelliptic refinement,
subtract Nart's hyperelliptic total from #C_g(q) (valid since 2q^{2g+1}/(q²−1) = o(q^{3g−3}) for
g ≥ 3 and the relative error of the hyperelliptic count is O(1/q)). ∎

For g = 2 the analogous statement (m_2 = 2) reads: Σ J/Σ P = q³/(q³+q²) = 1/(1+1/q) → 1
(no decay, c(2) = 0; the deficit is the decomposable ppavs E_1×E_2) — consistent with
Achter–Howe's weighted counts q³ (curves) vs q³+q² (ppav surfaces) **[V]**.

---

## 3. Separating (A1) into "provable mean" + "concentration" **[P]**

> **Proposition (concentration criterion).** Fix (g,q) with all P_c > 0 and put
> ρ := Σ_c J_c / Σ_c P_c (the ratio of means; = the mean of the per-class density
> d_c := J_c/P_c over classes **weighted by P_c**, i.e. the expected Jacobian density in the
> class of a uniformly random ppav). Define the Cauchy–Schwarz efficiency
> e := (Σ_c J_c)² / [ (Σ_c P_c) · (Σ_c J_c²/P_c) ] ∈ (0,1].
> Then: (i) E_pp[d] = ρ exactly, and Var_pp(d)/ρ² = 1/e − 1, where E_pp is the P_c-weighted
> average (Cauchy–Schwarz on (√P_c) and (J_c/√P_c); equality e = 1 iff d_c is constant).
> (ii) (A1) in its per-class density form holds in L²(ppav-weighted) **iff** e → 1.
> (iii) The sharp second-moment bound that suffices (and is necessary up to 1+o(1)):
> **Σ_c J_c²/P_c ≤ (1+o(1))·ρ²·Σ_c P_c.**
> (iv) If additionally class sizes concentrate, P_c = μ(1+o(1)) uniformly over classes (the
> Shankar–Tsimerman conjecture — the *other* half of (A1)), (iii) is equivalent to
> **Σ_c J_c² ≤ (1+o(1))·ρ²·μ²·#I_g(q)** — the bound on Σ_c jacobian_count² requested in the task.
> (v) Under the Poisson null (J_c independent, J_c ~ Poisson(ρ P_c) — the natural "no clustering
> beyond class size" model), E[Σ_c J_c²] = ρ²·Σ_c P_c² + ρ·Σ_c P_c and E[e] = ΣJ/(ΣJ + #classes).

*Proof.* (i) is Cauchy–Schwarz: (Σ J)² = (Σ √P·J/√P)² ≤ (ΣP)(ΣJ²/P), with equality iff
J_c/√P_c ∝ √P_c, i.e. d_c constant. (ii)–(iv) follow by expanding Var_pp(d) =
(Σ P·d²)/(ΣP) − ρ² = (Σ J²/P)/(ΣP) − ρ². (v) E[X²] = λ² + λ for X ~ Poisson(λ), λ_c = ρP_c. ∎

So the complete logical status of (A1) is:

* mean density over classes = Θ(q^{−c(g)}) with constant 1/2 (all Jacobians) — **theorem [P]** (§2);
* "each (typical) class has this density" = ratio-of-means **+ concentration** (e → 1) — the
  concentration is the *only* heuristic content of (A1), and it splits further into:
  (a) Jacobian-density concentration (§3, measured empirically in §5) and (b) ppav-class-size
  concentration (S–T Conjecture 3.1 [V]; upper bounds known only for g ≤ 1 — see theory_t2 Q1.12).

---

## 4. Data: the ratio of means reproduces the 0.32–0.43 constant **[C]**

`principal_polarization_count` is populated on a subset S of classes (17–37% per cell, zero
excluded; coverage: 46/215, 179/677, 1083/2953 at g=3; 306/1645, 3141/10963 at g=4; 2698/14325 at
g=5). On S we compute the ratio of means R = Σ_S(J−H)/Σ_S P and the unweighted per-class mean
density d̄ = (1/|S|)Σ_S (J−H)/P. (Numerical note: the densities 0.316/0.320/0.387/0.189/0.143/0.048
in RESEARCH_NOTE 20(b) coincide with the *pp-weighted* R values below, not with d̄.)

| g | q | S | Σ_S P | mean P (Howe) | R·q^{c(g)} | d̄·q^{c(g)} | R_all·q^{c(g)} (all Jacobians) |
|---|---|---|---|---|---|---|---|
| 3 | 2 | 46 | 79 | 1.72 (1.41) | **0.32** | 0.37 | 0.54 |
| 3 | 3 | 179 | 704 | 3.93 (3.56) | **0.32** | 0.32 | 0.50 |
| 3 | 5 | 1081 | 15088 | 13.96 (13.73) | **0.39** | 0.38 | 0.54 |
| 4 | 2 | 278 | 928 | 3.34 (3.08) | **0.38** | 0.40 | 0.51 |
| 4 | 3 | 3106 | 51632 | 16.62 (17.52) | **0.43** | 0.44 | 0.50 |
| 5 | 2 | 2657 | 25577 | 9.63 (10.71) | **0.39** | 0.41 | 0.45 |

Findings:

1. **The provable constant 1/2 is confirmed.** The all-Jacobian ratio of means Σ_S J/Σ_S P,
   normalized by q^{−c(g)}, is 0.45–0.54 at all six cells (and the global estimate
   Σ_all J / (#classes × Howe mean) gives 0.41–0.56). The theoretical 1/2 needs no small-q
   correction (all-Jacobian), so this is a clean check of Prop. 2(iv) at the ±10% level.
2. **The 0.32–0.43 constant of 20(b) IS the ratio of means.** The pp-weighted (R) and
   class-unweighted (d̄) mean densities agree within 0.02 at five of six cells (0.06 at the
   46-class cell (3,2)). Agreement of the two weightings means the per-class density is
   uncorrelated with class size: **no first-moment clustering** — the distribution over classes
   and the ratio of means carry the same information, and both are ≈ 0.39·q^{−c(g)}
   (mean of the six values: 0.37–0.39).
3. Why 0.39 and not the asymptotic 1/2 − (hyperelliptic share)? The asymptotic non-hyp constant
   1/2 is reduced by the hyperelliptic share 2q^{4−g}/(q²−1) only *asymptotically*; at q ≤ 5 the
   plane-quartic/moduli counts are still 1.4–2.4× above their q^{3g−3} limits while the
   hyperelliptic counts are at their limits, so the observed 0.32–0.43 is the small-q value of
   m_g(q)·(ppav-const correction)/2 — consistent in trend with 1/2 (g=3: 0.32 → 0.39 as q: 2 → 5)
   but not yet at the limit. No contradiction with Prop. 2; the *exponents* c(g) = 0,1,3 are
   what the data can and do confirm at these q.
4. Representativeness of S: mean J inside/outside S = 7.50/7.78 ((3,5)), 2.78/2.84 ((4,3)),
   0.54/0.55 ((5,2)) — unbiased; at the q=2 cells S is biased toward larger classes
   (0.94/0.66 at (3,2); 0.86/0.59 at (4,2)), which inflates R there by an unknown but modest
   factor (the two weightings still agree). Mean P on S matches Howe's mean to 5–10% at the
   four larger cells.
5. Genus-2 control (complete data): global ratio-of-means = 0.749 (q=3), 0.843 (q=5) vs
   predicted q³/(q³+q²) = 0.75, 0.833 — the machinery (curve totals + Howe mean) reproduces the
   g=2 constant to 1%. Σ J = 69, 285 (formulas 60.8, 260.4).

Independent recount: quartic_f2.py brute-forces all smooth plane quartics over F_2 up to
PGL_3(F_2)-isomorphism (Burnside over the 168 elements; smoothness tested on all points of
P²(F₈) ∪ P²(F₁₆), 346 points). Result: **78 iso classes, exactly the LMFDB Σ(J−H) = 154 − 76**
(§6). This independently validates (a) the non-hyperelliptic half of the LMFDB genus-3 curve
table over F_2, hence the identity Σ_c J_c = #C_g(q) and m_3(2) = 154/64 = 2.406, and
(b) — via the fixed-space dimensions (every non-identity γ fixes a subspace of dim ≤ 9 < 15) —
the "generic Aut = 1" step of Theorem 1 at (g, p) = (3,2).

---

## 5. How much clustering is actually present? **[C]**

On the same subsets S (analyze_means.log):

| g,q | e (C-S eff.) | Poisson-expected e | ψ = Σ(J−H)²/(S²H_p + S) | CV²(d) | H_J/H_P | max share of J (uniform) | zero-density classes, their mean P vs rest | r(J,P) |
|---|---|---|---|---|---|---|---|---|
| 3,2 | 0.42 | 0.35 | 0.68 | 1.33 | 1.32 | 0.070 (0.022) | 23/46: 1.6 vs 1.8 | 0.64 |
| 3,3 | 0.57 | 0.56 | 1.05 | 1.07 | 1.34 | 0.028 (0.006) | 69/179: 2.7 vs 4.7 | 0.79 |
| 3,5 | 0.75 | 0.84 | 1.10 | 0.53 | 1.19 | 0.006 (0.0009) | 184/1081: 5.5 vs 15.7 | 0.88 |
| 4,2 | 0.41 | 0.39 | 0.89 | 2.17 | 1.45 | 0.025 (0.004) | 156/278: 2.4 vs 4.6 | 0.62 |
| 4,3 | 0.59 | 0.70 | 1.13 | 1.40 | 1.33 | 0.0025 (0.0003) | 1030/3106: 8.1 vs 20.8 | 0.74 |
| 5,2 | 0.24 | 0.32 | 1.18 | 5.62 | 2.37 | 0.006 (0.0004) | 1880/2657: 7.6 vs 14.6 | 0.48 |

(H_p = ΣP²/(ΣP)² = Herfindahl of ppav counts = the "spread ∝ class size" prediction for H_J;
ψ compares Σ(J−H)² to the Poisson-proportional prediction ρ̂²ΣP² + ρ̂ΣP (Prop. 3(v));
"zero-density classes" = classes in S with J−H = 0.)

Reading:

1. **First moment: none.** (§4.2: weighted = unweighted mean density.)
2. **Second moment: almost none.** The Poisson-proportional null (Jacobians ∝ class size +
   shot noise) predicts the observed Σ(J−H)² to within **−32%/+18%** (ψ = 0.68–1.18; the two
   q=2 cells are *under*dispersed). The Herfindahl excess H_J/H_P = 1.2–2.4 is almost entirely
   shot noise: e.g. (5,2): H_P + 1/Σ(J−H) = 0.0007 + 0.0008 = 0.0015 vs observed 0.0016.
   The C-S efficiency e = 0.24–0.75 sits near its Poisson-expected value 0.32–0.84 (deficit
   ≤ 0.15 at the three largest cells). The large raw CV²(d) = 0.5–5.6 and the many
   zero-density classes (17–71%) are exactly what sparse counts (mean 0.5–8 curves/class)
   produce under the null — NOT clustering.
3. **The clustering that does exist is "into big classes, proportionally".** Classes with zero
   non-hyperelliptic Jacobians are systematically *small* (mean P 5.5 vs 15.7 at (3,5); 8.1 vs
   20.8 at (4,3); 7.6 vs 14.6 at (5,2)), and r(J, P) = 0.48–0.88: Jacobians follow class size.
   This is (A1)-proportional behavior, not concentration into few classes: the max share of all
   Jacobians held by one class is 0.6–7% against a uniform-over-classes prediction of 0.04–2.2%
   and a proportional-to-P prediction of the same order (max P share 3–5%).
4. **Consequence for the walk:** density ≈ (0.39 ± 0.03)·q^{−c(g)} ⇒ expected steps to hit a
   non-hyperelliptic Jacobian ≈ 2.6·q^{c(g)} — i.e. ~2.6 steps at g=3, ~2.6q at g=4, ~2.6q³ at
   g=5 (refines the "2.5–3 q^{c(g)}" of 20(b); asymptotically the constant should tend to 2).

---

## 6. Independent recount (F_2 plane quartics) **[C]**

`quartic_f2.py`: Burnside count of smooth plane quartics over F_2 up to PGL_3(F_2)-isomorphism
(= F_2-isomorphism classes of non-hyperelliptic genus-3 curves, via the canonical embedding;
over F_2 the projective space of quartic forms is the 32767 nonzero vectors of the 15-dim
F_2-space Sym⁴(F_2³)*, and PGL_3(F_2) = GL_3(F_2) has order 168). Smoothness = no singular point,
tested at every point of P²(F₈) ∪ P²(F₁₆) (73 + 273 = 346 points; F₈ and F₁₆ are incomparable
extensions of F₂).

**Result: Burnside total 13104, /168 = exactly 78 iso classes.** LMFDB: Σ(J − H) at (3,2)
= 154 − 76 = 78. **Exact match.** (Of the 32767 quartic forms, ≈ 37.6% are smooth; the identity
element contributes ≈ 12300 to the Burnside sum; non-identity elements have fixed spaces of
dimension ≤ 9 < 15, confirming generically trivial stabilizers.)

**Char-2 trap (worth recording):** a first implementation testing only P²(F₈) gave **92**
classes. The reason: "all singular points of a plane quartic have degree ≤ 3" (from δ ≤ 3 =
p_a of the normalization) is valid only for *geometrically irreducible* quartics. A reducible
form f = q·q′ (product of two smooth conics meeting transversally in a single closed point of
degree 4 — four conjugate nodes) has its *only* singularities in P²(F₁₆) \ P²(F₈). There are 63
closed points of degree 4 in P²(F₂); the conics through one of them form a pencil with 3
F₂-members, and the 3 cross-pairs evade an F₈-only test. Testing F₁₆ as well removes exactly
the 14 spurious classes (92 → 78). Nothing of degree > 4 can occur (the singular locus of a
degree-4 form has degree ≤ 4). Any recount of char-2 plane curves must search both fields.

---

## 7. What remains open **[O]**

1. **Concentration (the real content of (A1)).** No bound of the form Σ_c J_c²/P_c ≤
   (1+o(1))ρ²Σ_c P_c (Prop. 3(iii)), nor Σ J_c² ≤ (1+o(1))ρ²μ²·#classes under S–T, is proved
   for any g ≥ 3. Empirically ψ ≤ 1.18 and e ≈ its Poisson value (§5), i.e. the data support
   the Poisson-proportional model — but at q ≤ 5 with mean 0.5–8 Jacobians/class, so shot noise
   dominates and the test has limited power against clustering of a few large classes.
   A q = 7,8,9 rerun (curve tables complete at g=3?) would sharpen it.
2. **Per-class density (A1) for even one class** — nothing proved for g ≥ 3 (theory_t2 Q2.2);
   the mod-2 obstruction already shows 25% (g=3) / 37.5% (g=4) / 53% (g=5) of odd-q classes have
   no *hyperelliptic* Jacobian, so (A1) can only hold for the non-hyperelliptic count and only
   in an average/typical sense.
3. **Class-size concentration** (S–T Conjecture 3.1): upper bounds only for g ≤ 1; needed for
   Prop. 3(iv) and for the absolute (non-ratio) form of (A1).
4. **Even characteristic:** hyperelliptic counts for g = 4,5 in char 2 not published; the LMFDB
   sums at (4,2),(5,2) are 20–25% below the odd-q leading term (incomplete lists vs different
   constant — unresolved). Theorem 1's proof is complete in char 2 except for the
   "generic Aut = 1 in every fiber" step, verified computationally at (g,p) = (3,2) (quartic_f2)
   and standard from the explicit classifications elsewhere at g ≤ 5, p ≤ 5.
5. **Validation of `principal_polarization_count` against an absolute total:** Σ_c P_c = #ppavs
   can only be checked on 17–37%-subsets; an exact total ppav count over F_q (weighted mass
   formulas / exact #A_g(F_q)) at one cell would close the loop. Mitigated by §4.1 (the
   all-Jacobian ratio ≈ 1/2 constrains ΣP relative to ΣJ) and §4.4 (S unbiased at the larger
   cells).
6. **The small-q inflation cancellation** (§1.5 remark): both #curves and #classes carry the
   same 1.3–2.5× O(1/q) factor at q ≤ 5, making the ratio accurate far earlier than either
   ingredient. Unexplained; presumably the same boundary-stratum geometry (LW next terms) enters
   both counts. **[H]** Worth one asymptotic-expansion computation (e.g. #A_3(F_q), #M_3(F_q)
   exactly) before trusting the ratio at q = 7–13.
7. **The constant 1/2 → 0.39 gap** (§4.3): to *predict* the observed constant at given small q
   one needs the next terms of all three counts; only the exponents are tested by the data.

## 8. Scripts

* `analyze_means.py` → `analyze_means.log`: all tables of §1.5, §4, §5 (pure Python 3.9; reads
  ../avfq_smallq.tsv; cells (3,2..5),(4,2,3),(5,2) + genus-2 controls).
* `constants.py`: v_g exact fractions, 1/v_g, 2/v_g, predicted means/ratios at the data cells.
* `quartic_f2.py`: Burnside count of smooth plane quartics over F_2 up to PGL_3(F_2) (§6).
