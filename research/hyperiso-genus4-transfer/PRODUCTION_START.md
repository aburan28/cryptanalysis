# Production F_q-native start — design and status (2026‑12‑01)

## Goal
Given a hyperelliptic genus-4 curve C/F_q with rational Weierstrass points, construct a level-4 theta null
point V (16×16 over F_q or a small extension) of Jac(C) — valid (satisfies the quartic Riemann relations) —
without leaving F_q and without a complex period matrix.  Any level-4 structure is acceptable: the
(2,…,2)-walk enumerates all 2295 Lagrangians of Jac(C)[2] and its results do not depend on the chosen
structure, so a random valid structure is as good as the transported one.

## What is known from the curve (Thomae, exact over F_q)
For the 126 partitions S (|S| = 4 of the 9 finite branch points):
    theta_c^4 = c * W_S(c),      W_S = prod_{i<j in S}(a_i-a_j) * prod_{i<j in S^c}(a_i-a_j) in F_q,
with c a single normalization constant.  So the 126 fourth powers are known up to the constant c.

## The two unknowns
1. The dictionary c <-> S (which characteristic carries which partition).  It is affine (a level-2
   symplectic structure) and is NOT determined by the curve over F_q; it is the "theta structure" of the
   curve.  Over C it comes from the period matrix.  Over F_q it is part of what must be constructed.
2. The fourth roots / phases: theta_c = zeta_c * (c W_S(c))^{1/4} with zeta_c in mu_8, constrained by the
   quartic Riemann relations.

The set of valid null points with the given fourth powers is a torsor under the level-4 structure group;
any element works.  So the production start is: FIND ONE valid element, using the relation certificate as
the acceptance test.

## Proposed algorithm (to prototype)
A. Fix the dictionary by a canonical combinatorial choice (e.g., the lexicographic pairing of the 126
   partitions with the 126 even nonvanishing characteristics, avoiding the 10 vanishing ones).  This is
   one of finitely many affine dictionaries.  CAVEAT (from the feasibility study): the relation
   certificate cannot be used to SCAN dictionaries - testing a dictionary requires a candidate state,
   which requires the (infeasible) phase solution; see prodstart/STATUS.md.
B. Given a dictionary, solve for the 126 phases in mu_4 (the fourth-root choices): theta_c =
   zeta_c * root4(W_S(c)/W_S0) (in F_{q^k}).  The quartic relations become a system over mu_4.  (FEASIBILITY
   RESULT: this is infeasible in practice - the search space is 2^252, the solution set is the expected
   1024-coset, and local searches stall; see prodstart/STATUS.md.  Also: the Thomae fourth powers carry a sign
   character s_c = (-1)^{<c,v>} (v = 2 for curve 1), so the literal theta^4 = c W_S does not hold in any level-2
   structure for curve 1; the signed Thomae map is part of the missing level-4 datum.)  Two sub-approaches:
   B1. Linearization in the pair products: introduce Z_{ab} = theta_a theta_b; the relations are linear
       in the Z's (the standard "Riemann relations as quadratic Plücker-like equations"); solve for the
       Z's from the known fourth powers and the linear equations, then extract the theta's.
   B2. Anchor-style search on the signs only (mu_2), as in the F_p step: given the fourth powers, the
       problem is the same shape as the anchor resolution but over the whole 16×16 array instead of one
       step; the solution set is the structure-group coset.
C. Verify with the full relation certificate (0 violations in many instances) and with J = 0
   non-trivially (nz = 126, zeros in a single CKS coset).

## Feasibility risks
- The dictionary search may be the bottleneck: the relation certificate must be evaluated for each
  candidate dictionary (cheap: 8–20 instances), but the number of candidates could be large.
- The phase system over mu_4 may have many solutions (the structure torsor) — fine, any is valid.
- The construction must be stable under reduction for curves over F_q (the fourth roots may need F_{q^4}).

## Validation plan
1. Take curve 1 over F_19, compute the W_S, forget the transported start.
2. Run the algorithm; compare the resulting null point with the transported one up to the structure group
   (e.g., compare the |theta|^4 multisets and the non-trivial J test).
3. Then run the walk from the newly constructed start and compare its census statistics with the
   transported-start census.

## Status
Not implemented yet.  The transported start (from C) remains the experiment-enabler.  The first concrete
step is B1: test whether the pair-product linear system determines the theta constants from the fourth
powers for curve 1 over F_19.
