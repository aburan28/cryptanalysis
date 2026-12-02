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
