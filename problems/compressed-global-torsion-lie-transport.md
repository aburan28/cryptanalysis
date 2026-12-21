# Compressed common-field Lie transport for global torsion logarithms is missing

- **Status:** `open`
- **Kind:** proved obstruction for explicit common-field reconstruction; implementation/proof gap for compressed transport [pcc:unverified]
- **Affected work:** prime-field Lie-deformation / periodic-EDS research in draft PR #3190; local torsion and Miller/EDS controls in `research/prime_lifting_e2e_20261220/`; global-torsion branch selection in crypto `research/prime_field_transfer_goal_20261116/`
- **Next action owner:** unassigned
- **Last updated:** 2026-12-21

## Problem

A coordinate-only sub-rho ECDLP algorithm cannot use the natural global Lie-group torsion transport unless it
supplies a compressed common-field/oriented-log evaluator. Local `p`-adic torsion lifts are cheap and preserve
the scalar, but their additive formal logarithm is zero. A global algebraic torsion lift would support complex
elliptic logarithms and immediate scalar extraction, yet the explicit common number field is too large.

**Instances and acceptance criterion:** `E/F_p`, prime-order subgroup generator `P` of order `r`, arbitrary
`Q=[d]P`, good-reduction global lifts with `p ∤ r`. The evaluator receives only curve/point coordinates. All
setup, branch selection, field arithmetic, periods/logarithms and scalar verification must cost `o(sqrt(r))`.

## Evidence and uncertainty

- **Derived conditional algorithm:** choose a global curve lift and global `r`-torsion points `P~,Q~` reducing
  compatibly to `P,Q`. Reduction injectivity on prime-to-`p` torsion gives `Q~=[d]P~`. Embed their common
  field into `C`, write the complex torus as `C/Lambda`, and choose elliptic logarithms `u,v` of `P~,Q~`.
  Then `v=d*u (mod Lambda)`. Since `r*u in Lambda`, write `u=(a*omega_1+b*omega_2)/r` modulo `Lambda` and
  `v=(c*omega_1+e*omega_2)/r`. Recover `c=d*a` and `e=d*b (mod r)`; at least one of `a,b` is invertible
  because `r` is prime and `P~` is nonzero. Numerical periods/logarithms plus exact `[d]P=Q` replay therefore
  finish the scalar extraction once the oriented global representation is available. This is an application
  of Silverman's global-torsion lifting scenario, not a claimed new standalone attack.
- **Proved explicit-field obstruction:** Merel–Osterlé's prime-torsion bound for an elliptic curve over a
  degree-`d` number field is `r <= (3d/2+1)^2`. If a common field `K` contains the lifted curve coefficients
  and `P~`, then `E/K` has a `K`-rational `r`-torsion point, so
  `[K:Q] >= (2/3)(sqrt(r)-1)`. A dense power-basis or coefficient-vector representation therefore already
  needs `Omega(sqrt(r))` storage and cannot meet the strict `o(sqrt(r))` gate. This applies when the global
  curve is defined over a smaller field and later base-changed to `K` as well.
- **Stronger obstruction for integer lifts over `Q`:** Lozano–Robledo, *On the field of definition of
  p-torsion points on elliptic curves over the rationals*, Theorem 2.1, gives for prime level `r >= 11`,
  `r != 13`, the bound `[Q(R):Q] >= (r-1)/2` for every point `R` of exact order `r`, apart from the stated
  `r=37`, `j=-7*11^3` exception with degree at least 12. Borel cases are restricted to the listed prime
  levels. Thus deforming integer coefficients of an `E/Q` lift does not produce a sub-rho explicit point
  field in the generic large-prime range.
- **Local deformation budget:** on each coefficient deformation `lambda`, periodic Miller/EDS data has the
  form `A_lambda=c_lambda*rho_d(lambda)*D_lambda^d`. Adding `L` deformations adds `L` equations but also the
  `L` new values `rho_d(lambda)`. First-order digits are linear in the deformation parameter, so additional
  scalar multiples of one deformation are redundant. A bounded-degree relation linking these values across
  genuinely different deformations is absent; without it, candidate enumeration remains and the equation
  budget does not shrink.
- **Observed locally:** the preceding frozen F67 controls certified compatible torsion sections and exact
  K1/K2/periodic identities at two precisions, while all 5,100 wrong free-EDS gauge candidates fit. Periodic
  panel work exceeded Miller work. These results are `[pcc:unverified]` and are evidence about the local
  instrument, not about every global construction.
- **Missing capability:** a coordinate-only representation that identifies the *same* global torsion branch
  for `P` and arbitrary `Q`, supports an oriented complex embedding or equivalent scalar map, and avoids
  materializing a degree-`Omega(sqrt(r))` common field. Crypto's CT124 two-prime CRT chimera controls show why
  independent local roots are insufficient.
- **What this evidence does not establish:** no impossibility theorem is claimed for sparse, implicit,
  modular, analytic or otherwise compressed global transport. Field degree alone is not a lower bound on
  every conceivable representation. It closes the dense explicit-field and integer-lift point-field versions
  of this pipeline and leaves the compressed evaluator as the exact open obligation.

## What would unblock it

- [ ] A coordinate-only evaluator for arbitrary `Q` that returns an oriented common-field logarithm or an
  equivalent scalar-preserving image, with a proof that both inputs use one global torsion branch.
- [ ] Exact finite controls covering every nonzero target, independent `[d]P=Q` replay, and rejection of
  CT124-style local/CRT chimeras and conjugate/orientation substitutions.
- [ ] A charged construction with total setup plus query work `o(sqrt(r))`, including the representation,
  branch selection, periods/logarithms and verification. A dense field basis of degree `Omega(sqrt(r))` does
  not satisfy this condition.

Meeting these would make the conditional complex-log extraction above an actual algorithm. Growing-size
replays and matched same-target Pollard rho would still be required before a performance claim.

## Next discriminating step

- **Action or proof obligation:** supply either (a) a compressed common-field/oriented-log construction, or
  (b) a bounded-degree cross-deformation relation for `rho_d(lambda)` that eliminates the per-lift unknowns.
  Derive its cost before implementing another local panel.
- **Inputs and controls:** the existing F7 order-13 and F67 order-53 fixtures for arithmetic qualification;
  arbitrary coordinate targets, CT124 chimeras, wrong-conjugate controls and exact finite-field replay.
- **Execution limits and stop condition:** no new local ratio/identity run is admitted without construction
  (a) or relation (b). A proposed construction must first state its field/representation and asymptotic cost.
- **Outcomes and next actions:** a qualifying construction proceeds to a frozen E2E protocol. A proof that
  every compressed representation of the stated type requires `Omega(sqrt(r))` work closes that type. A
  bounded arithmetic failure without such a proof remains inconclusive.
- **Recheck trigger:** a new global branch certificate, compressed algebraic-number representation, or
  cross-deformation EDS identity.

## Resolution and history

- **2026-12-21:** opened after combining local Lie torsion lifts, global complex logarithms, curve
  deformation and periodic EDS data. Primary sources checked include Silverman, *Four Faces of Lifting* and
  *Lifting and Elliptic Curve Discrete Logarithms*; Merel–Osterlé torsion bounds as summarized in
  Lozano–Robledo; Lozano–Robledo Theorem 2.1; and the lab's global-torsion/common-field records. Unresolved.
- **2026-12-21 follow-up:** two byte-identical F67 deformation reports (SHA-256
  `c4d56859aab4b59ac3298b9fdd5df45fcaa87b999bf8d74000eab1878c194213`) passed all51 first-order jet
  identities and planted/random controls. Both actual quadratic arms had public rank15, full rank21 and zero
  target relations; the planted arm had one replayed relation. This is a bounded quadratic diagonal null,
  not a higher-degree/higher-jet absence result. `[pcc:unverified]` Modular-curve low-degree-point review
  found no sparse common-field evaluator with sub-rho arithmetic. The next EDS test is a pooled fresh-curve
  cubic screen or explicit higher-jet relation; the global opening remains compressed oriented transport with
  CT124 rejection and total o(sqrt(r)) work. Unresolved.
