# Odd-ℓ steps and the reconstruction port — requirements and first steps (2026‑12‑01)

## 1. Odd-ℓ steps (to escape the 2-adic field tower)
Why: a chain of n (2,…,2)-steps needs the 2^{n+2}-torsion (level-4 structure of the codomain involves the
8-torsion of the domain, then 16-, …); the field grows by a quadratic at almost every step.  An ℓ-isogeny
for odd ℓ is polynomial (no square roots) and stays in the base field, so a walk that alternates ℓ-steps
would avoid the tower.

What is missing: the level-4 structure determines the 2-torsion, not the ℓ-torsion.  An ℓ-isogeny in theta
coordinates needs theta values at ℓ-torsion points, i.e.
  (a) a level-4ℓ structure (theta characteristics with denominators 4ℓ), or
  (b) the curve (division polynomials / Cantor arithmetic) to compute the ℓ-torsion directly.
Option (a) is the theta-model route (Dartois/De Feo–Maino–Pope–Robert style for genus 2; the general genus-g
formulas use the "isogeny formula" with the kernel points' theta values).  Option (b) is curve-based and
requires a genus-4 Mumford/Cantor implementation plus ℓ-division polynomials — heavy but standard.

First concrete test (proposed): genus 2, ℓ = 3, using the published (3,3)-isogeny formulas in the theta
model, validated against explicit curve computations.  This would establish the ℓ-step machinery end-to-end
in the smallest case and give the template for genus 4.  Not started.

## 2. Reconstruction port (Hanselman–Pieper–Schiavone) for non-hyperelliptic targets
Why: once the walk hits a non-hyperelliptic genus-4 Jacobian, its curve (needed for Diem's index calculus)
must be reconstructed from the theta constants / Igusa invariants.

What is done: the hyperelliptic case is solved in practice by inverse Thomae (impl_fq/reconstruct3.py):
126 branch-point-free unknowns, |theta|^4 magnitudes, least squares, validated to 1e-11 on two curves
(PGL_2 equivalence verified exactly).

What is missing: the HPS algorithm for the general (non-hyperelliptic) genus-4 case.  It reconstructs the
canonical curve (an intersection of a quadric and a cubic in P^3) from the Igusa–Clebsch invariants.  Needs:
  (a) the exact HPS formulas / Magma code (to be located; the publication and any accompanying code should
      be consulted);
  (b) a port to Sage/Python with a validation against known genus-4 curves (e.g., the trigonal/non-trigonal
      examples already in the record);
  (c) a bridge from the walk's theta constants to the Igusa invariants (theta constants -> Igusa invariants
      is classical for genus 4; the inverse is the HPS step).
First concrete step: locate the HPS paper/code and transcribe the invariant→curve reconstruction; validate on
a known plane model.  Not started.

## 3. Current status
- (2,..,2)-steps: implemented and certified (2-adic tower is the practical limit).
- Reconstruction: hyperelliptic done; non-hyperelliptic open (HPS).
- Odd-ℓ: requirements identified (level-4ℓ or division polynomials); toy genus-2 test proposed.

## 4. HPS port — status (2026‑12‑01, after four rounds)

VALIDATED end-to-end (all to machine/precision limits):
- theta constants via FLINT acb_theta (1.3e-41 vs brute force); characteristic/index conventions.
- Rosenhain invariants step (rosenhain.m): reconstructed models PGL2-equivalent to the input curves on two
  genus-4 hyperelliptic curves, max cross-ratio deviation 0.000e+00 over all 210 quadruples.
- Universal theta relations: the full 105-block set; rank 29 -> 7-dim Heisenberg sign kernel; coefficients
  universal across two genus-3 curves (0/105 violations, residual 3e-30).
- Tritangent structure (rank 7/kernel 3), theta jets vs finite differences 1e-86.
- Aronhold-Weber bitangents: 25/28 tangent (block "(6)" of the paper's alpha67 family not reproduced).

EXHAUSTIVE NEGATIVES (recorded so they are not repeated):
- sigma (the Farkas labelling twist) is NOT the obstruction: 40320 group elements tested, 24 make the Farkas
  values a genuine theta structure (residual 5e-116), but the best Milne gap among them is s10/s9 = 2.85e-2
  (expected ~1e-100).
- The missing bitangent is ruled out as the sole cause: treating block (6) as a free line and optimising gives
  s10/s0 = 2.95e-3, still no gap.
- ComputeCurve still stops at gammaiinv (rank(N)=10, needs 9).

REMAINING BLOCKER: the Milne relation fails by O(1) for every sigma and bitangent choice; the only input never
independently cross-checked is the TRITANGENT PLANES (from theta derivatives).  Minimal next step: implement
Magma's ComputeTritangents via signs.m + azygetic.m (special_fundamental_system, signs_in_derivative_formula)
with the absolute normalisation of the carry formula, and compare with theta_jets . Pi1^{-1} up to per-plane
scalars; then instrument Upart/phi/Qpre (rank(phi)=6, dim Qpre=1, perfect-square residual of det(qdual) ~1e-90),
ideally against a synthetic known (2,3) curve.

## 5. HPS port — round 5 (tritangent normalisation ruled out)

- `special_fundamental_system` implemented and validated (S1/S2 six even characteristics each; {azy}+S1 and
  {azy}+S2 azygetic; S symplectic).
- The formula comparison (T1,T2 over S1/S2 vs the FLINT derivative vector) is INCONCLUSIVE (relative spread
  0.8-2.8): the azygetic property alone does not pin down S1/S2; `signs_in_derivative_formula` unimplemented.
- DECISIVE NEGATIVE: the rank(N)=9 condition is invariant under arbitrary GL_4 changes of the plane coordinates
  (4 random M in GL_4(C): identical gap 1.393e-1 every time, also invariant under diagonal rescalings).  Since the
  derivative planes ARE the geometric tritangent planes, no normalisation difference can explain the failure.
- Remaining untested ingredient: the BITANGENT <-> TRITANGENT PAIR CORRESPONDENCE (the paper hardcodes
  [10,23,4,20,17,9,12,1,5,11]; index 22 comes from the broken block (6)).  Next: derive it from the Aronhold
  characteristics (paper 2.1) and fix block (6) (Dolgachev or numerical fit).

## 6. HPS port — END-TO-END WORKING (round 6)

The reconstruction of a genus-4 curve from its theta constants now works:
- The bitangent <-> tritangent correspondence was DERIVED from the Aronhold characteristics and equals Magma's
  hardcoded list [9,22,3,19,16,8,11,0,4,10] exactly; hence the raw Farkas thetas with identity sigma are correct
  (the earlier sigma search was unnecessary).
- Block (6) resolved numerically: the perfect-square system solved from 400 random starts found 26/28 bitangents,
  including the 3 missing alpha67-family lines; the correct alpha67 was identified by Milne (placing it at index 22
  drops the last singular value from 1.3e-2 to 3.8e-9), refined to 1e-140 and stored in data/alpha67_bitangent.json.
- A real ComputeCurve porting bug was found and fixed (the matrix N used vi[k][i] with a leftover loop variable
  i = 3 instead of the row index); this was the actual cause of all earlier gammaiinv failures.
- VALIDATION (modular example): Milne singular values 1.00 ... 2.44e-02, 3.30e-118; rank(N) = 9 with a 3.3e-118
  gap; smooth quadric (rank 4) and a genuine cubic (20 terms); 20/20 input tritangent planes genuinely tangent
  (restriction of the cubic to the conic Q cap H is a perfect square to 1e-15).
REMAINING: rational reconstruction and the L-polynomial check against newform 778.2.a.a; a closed formula for the
alpha67 family (the numerical line suffices for the port); a 300-digit rerun.  The port is thus functional for
non-hyperelliptic genus-4 targets once such a Jacobian is hit.

## 7. HPS port — final status (round 7): WORKS at 120 and 300 digits

| precision | Milne gap s10/s0 | quadric | cubic | tritangents | runtime |
|---|---|---|---|---|---|
| 120 digits | 3.30e-118 | 10 terms, rank 4 | 20 terms | 20/20 | 4.9 s |
| 300 digits | 1.20e-297 | 10 terms, rank 4 | 20 terms | 20/20 | 5.4 s |

- The 300-digit gap is limited by the numerical alpha67 bitangent; refined to 320 digits (residual 1e-321) it
  reaches 1.2e-297, confirming the expected precision scaling.
- alpha67 CLOSED FORMULA: the published formula (2.4) is MEASURABLY WRONG (direction 7.0 degrees off; Hermitian
  overlap 0.99264; a grid fit of the normalisation constant k does not exceed 0.994). The exact numerical line
  (-0.051572507137642773902768...-0.03677865444919121830875...j, -1.114947555518741588337769...-0.0276950953804233767842...j)
  is stored in data/alpha67_bitangent.json and used by the working pipeline.
- The rational reconstruction / L-polynomial check is blocked on the LEVEL STRUCTURE, not on the reconstruction:
  the five rescaling planes must be rational planes of the Q-curve, and which geometric planes they are depends on
  the Siegel-reduced frame (Magma computes theta constants and tritangent planes from the REDUCED period matrix;
  the hardcoded tritangentbasis characteristics refer to that frame).  The tau translation (|Re tau| < 1/2) works;
  the LLL-based Im(tau) reduction is not yet finished.  Next step: finish the Im(tau) LLL reduction and rerun the
  rational reconstruction (the newform data are local: 778.2.a.a.m).
- Everything else is validated: correspondence = Magma's [9,22,3,19,16,8,11,0,4,10]; smooth quadric rank 4; genuine
  cubic; 20/20 tritangent planes tangent.

## 8. HPS port — L-polynomial validation blocked on the Siegel reduction (round 8, final state)

The reconstruction works (rank(N)=9 gaps 3.3e-118 / 1.2e-297 at 120/300 digits; smooth quadric rank 4; genuine
cubic; 20/20 tritangent planes tangent).  The rational reconstruction / L-polynomial check against 778.2.a.a is
blocked on the LEVEL STRUCTURE:
- Siegel reduction implemented (three real bugs fixed: Im vs Re, U Y U^T vs U^T tau U, Cholesky B^T); it converges
  in 1-2 steps to max|Re tau| = 0.486, but is WEAK: Im eigenvalues 5.9e-5..0.126 stay spread by 1000 (det(Y)=1.9e-9
  implies a fully reduced form ~0.0066); Magma's SiegelReduction additionally does a Koecher/fundamental-matrix step.
- Rational reconstruction implemented exactly as Magma (TtoS, D, M = TtoS^{-1}D^{-1}, x -> M^{-1}x, continued
  fractions): the unreduced frame gives imag/real ratio 2.7; 4000 random 5-subsets of the 120 tritangent planes give
  best 1.1e-2 - not rational.  In the reduced frame the reconstruction fails (gammaiinv dim 0) because the nine Weber
  moduli, the quartic, the bitangents and the numerical alpha67 line are all frame-specific.
- Diagnosis: the five rescaling planes must be RATIONAL planes of the Q-curve; which geometric planes those are is
  fixed by the level structure (Magma's reduced period matrix).  The plane COORDINATES are wrong, not the subset.
- MINIMAL NEXT STEP: complete the Siegel reduction with the Koecher/fundamental-matrix step (or run Magma's
  SiegelReduction once and feed the resulting tau into the port); then rational_reconstruction.py should produce
  rational coefficients and the L-polynomial comparison can run at primes <= 60.

## 9. Odd-ell (3,3) step in the theta model — IMPLEMENTED AND VALIDATED (genus 2, odde/)

The Cosset-Robert Alg. 4.3 l-isogeny step (genus 2, l = 3, level n = 2 and 4) now works:
- thetacore.py: level-n theta series theta_b(z) = Theta[0;b/n](z, Omega/n); quartic Riemann relations (eq. 3);
  Koizumi differential addition (eq. 4) solved as a full-rank linear system; exact F_p linear algebra.
- cr_step.py: null point + theta coordinates of the lifts of e1, e2, e1+e2 -> codomain null point, with the
  lambda^l (alpha = lambda^3) bookkeeping.

VALIDATION: over C (curve y^2 = x^6+3x+1, tau at 150 digits):
  domain relations 640 tested 3.9e-16 (n=2) / 216064 tested 7.6e-15 (n=4);
  step vs the INDEPENDENT analytic quotient theta(0,3 tau): 5.2e-15 (n=2) / 5.4e-14 (n=4);
  codomain relations 3.8e-16 / 4.7e-12; kernel-rescaling invariance 1e-15..6e-15;
  two composed steps = 9-isogeny theta(0,9 tau): 6.3e-15 / 6.3e-13.
Over F_109: the published C-R null points pass 1024/1024 Riemann instances exactly; the step runs exactly and
reproduces the paper's lambda^3 for 2 of 3 kernels (27, 43 vs published 93, 27, 43); independent curve-level check:
y^2 = x^5+82x^4+24x^3+95x^2+16x and y^2 = x^6+108 have identical zeta functions; #Jac(F_109) = 11664 = 108^2,
#Jac(F_109^2) = 146313216.
TWO TRAPS (matter for genus 4): (i) the lambda-scale recursion is QUADRATIC: differential addition is quartic in
the lifts, so E_{x+y} = 2E_x + 2E_y - E_{x-y} and E_{2p} = 4E_p; the linear recursion breaks the l-divisibility.
(ii) the 2-torsion inside (Z/n)^g is {0,n/2}^g ({0,1}^g fails for n = 4: 182208/247808 violations).
REMAINING: native F_p kernel data (Mumford -> theta, C-R Appendix A) - now being implemented; general kernels need
the symplectic reduction; C-R Example 4.4's printed P = (35:63:68:67) fails theta(2P) = c theta(P) (no single-
coordinate repair fixes it; 2 of 3 lambda^3 match), so that example cannot be reproduced verbatim.

## 10. Odd-ell — native F_p start (genus 2) and the genus-4 plan (odde/, round 2)

NATIVE F_p START (genus 2): the genus-2 Thomae formula in the usable form
  Theta_e(0)^4 = A * prod_{i<j, i,j in S}(e_i-e_j) * prod_{i<j, i,j in S^c}(e_i-e_j)
for the partition {S,S^c} of each even characteristic, with ONE curve constant A (verified over C on all 10 even
characteristics).  Consequence: over F_p the level-(2,2) constants need only a SQUARE root; the squaring formula
becomes a 10x10 LINEAR system for the products theta_b theta_c, then two square roots give Q.  Validated at p = 109
(curve y^2 = x(x-1)(x-2)(x-3)(x-5)(x-7)): Q = (40+35s, 41+95s, 97+65s, 64+83s), s^2 = 2, from the curve with no
complex detour; 1024/1024 level-2 Riemann relations, 0 violations; 10/10 Thomae ratios match the C-side rationals.
KERNEL DATA (the one remaining genus-2 piece): two shortcuts numerically excluded - Kummer linearity
(theta_b(D)^2 = M.(1, x1+x2, x1x2, w): the 15 two-torsion images are not coplanar) and the "anchor from 2-torsion"
(the level-2 Heisenberg action is NOT monomial: tau b/2-translations are dense tau-dependent 4x4 matrices; the
monomial description is a level-4 phenomenon).  Remaining recipe: C-R Appendix A.2/A.3; each Van Wamelen equation
u(a_k) = ... Theta_10(z)^2/Theta_14(z)^2 is ONE linear equation in the ten products p_bc = theta_b(z)theta_c(z);
five roots give five equations and the Plucker conditions close the system (purely algebraic over F_p).
GENUS-4 PLAN (GENUS4.md): the step formula is genus-generic for (l,g) = (3,4): r = 4, 3^8 = 6561 terms, 256
outputs, ~1.7e6 mults/step; the lambda bookkeeping and the {0,n/2}^g convention carry over verbatim.  Kernel data:
recommended route is the level-4l = 12 state (20736 constants); the DOWNWARD change of level is easy (C-R Prop.
3.1/3.2) - no division polynomials, no field growth; genus-4 Mumford->theta has no Appendix-A analogue.  Two new
modules to write: odd_step.py (~150 lines) + the lambda bookkeeping (~40 lines), on top of impl_fq/core and the HPS
theta code.

## 11. Genus-4 (3,3,3,3)-step — IMPLEMENTED AND VALIDATED OVER C (odde/odd_step4.py)

Cosset-Robert Alg. 4.3 for g = 4, l = 3, n = 4, r = 4:
- 6561 = 3^8 kernel tuples, 256 outputs, 10 lambda's (4 generators + 6 pairwise sums);
- the 71 non-generator kernel points by chained differential additions (BFS over (Z/3)^4) with the QUARTIC exponent
  recursion E_{x+y} = 2E_x + 2E_y - E_{x-y} (the linear recursion fails, as in genus 2);
- alpha_p = lambda_p^3 from theta(2z_p) = theta(-z_p) = theta_{-b}(z_p); correction alpha^{E/3};
- level-4 theta series for g = 4 via the m = r + 4n split + 4-dim DFT over (Z/4)^4 (N = 2-3 suffices).
VALIDATION over C (project period matrix g4_data.json):
  domain level-4 relations 57 tested, 0 bad, 1.4e-12;
  step from the 10 generators (chained additions) vs theta(0,3 tau): 7.3e-10;
  overall constant 6561.000000 = 3^{rg/2} EXACTLY; all 6561 monomial exponents divisible by 3 (0 violations);
  alpha_i = lambda_i^3 exact; formula-only path (all 81 kernel values from theta series): 1.1e-14;
  codomain relations 1.0e-11; two composed steps vs theta(0,9 tau): 3.2e-14; different F: 4.6e-15.
  (The 1e-14 vs 7e-10 gap is numerical: 80 chained 256-dim least-squares solves at 4.5e-13 each.)
  Timing 40-50 s/step, dominated by the 80 differential additions; the 6561-term sum ~0.2 s.
LEVEL-4l = 12 ROUTE: no down-change is needed if the walk runs at level 12; the 3-torsion coordinates at level 12
are determined by the level-12 null point through the translation action (monomial in tau, length-12 DFT in a,
factorised, O(g n n^g) ~ 1e6 ops).  Price: 81x arithmetic per step (~5.4e8 mults vs 6.7e6).  A level-4 state +
level-12 side-channel needs the trace-over-3-torsion down-change (indices not yet derived).
REMAINING for an F_p genus-4 step: the exact 256x256 eliminations (~1.3e9 field ops in pure Python -> wants a C/numba
kernel), and the kernel-data decision.  Next round: F_p implementation.

## 12. Genus-4 odd-ell step over F_p — works in ~6 s/step; kernel data must come from the curve

F_p ARITHMETIC (p = 109, genus 4, level 4, exact):
  256x256 solve over F_p (vectorised int64 Gauss-Jordan) 0.029 s;
  one differential addition (512x256 system + solve) 0.068-0.074 s;
  80 differential additions (all 81 kernel points) 6.0 s;
  level-4 change-of-level sum (6561 terms x 256 outputs) 0.04 s;
  FULL (3,3,3,3)-step over F_p ~= 6 s (vs 45 s over C); level-12-shaped sum 1.33 s.
LEVEL-12 ROUTE: theta12 (20736 values, m = r + 12j split + factorised length-12 DFT) 1.3 s over C, checked vs the
direct series; translate12 derived and validated: theta_c(z+t) = exp(-(pi i/n) beta^T tau beta - 2 pi i beta^T(z+c/n)
- 2 pi i (beta.alpha)/n) theta_{c+alpha}(z) for t = (alpha + tau beta)/n, 4.5e-16 (alpha direction), 2.6e-12 (tau
direction).  Hence the level-12 3-torsion coordinates are zeta_3^{-(b.c)} Q12[c+4a] (monomial, field-independent up
to a global scalar).
THREE OBSTRUCTIONS (two corrections to the earlier plan):
  (i) CORRECTION: the (3,3,3,3) formula CANNOT run at level 12 - C-R requires gcd(l,n) = 1 and gcd(3,12) = 3; the
      walk cannot live at level 12; level 12 can only be a SOURCE of kernel data.
  (ii) the down-change 12 -> 4 is NOT linear (level-4 theta's are sections of L^4, level-12 of L^12; the extraction
      needs division by an L^8 section at the kernel point - not derived).
  (iii) FIELD OF DEFINITION: the level-12 theta ratios live in the conductor-12 ray class field (~degree 24 over Q;
      measured at the CM point tau = i, PSLQ degree > 16), so a small-prime instance needs F_{p^d} with d ~ 12
      (~144x arithmetic), whereas the walk only needs the kernel's own (small) field.
CONSEQUENCE: over F_p the kernel data should come from the CURVE (genus-4 division polynomials / Mumford arithmetic)
in the kernel's field.  The F_p step arithmetic is fast enough (~6 s/step) that once kernel data is available the
walk is practical - the level-4l route does not deliver it in a small field.
