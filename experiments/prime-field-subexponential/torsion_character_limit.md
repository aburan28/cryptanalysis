# Torsion characters and the embedding-degree boundary

Let `G=<P>` have prime order `r`. For every homomorphism `chi:G->H`, the image
order divides both `r` and `|H|`. If `r` does not divide `|H|`, `chi` is
trivial. Consequently no collection of small auxiliary-torsion characters can
provide nonconstant coarse labels on `G`.

The same observation applies to a bilinear pairing after fixing its second
argument. If `D` makes `P -> e(P,D)` nontrivial, then `e(P,D)` has order `r`.
The pairing therefore transfers the complete DLP to `mu_r`; it does not reveal
a small residue of the source scalar. In a finite-field target, `mu_r` exists
over `F_(p^k)` exactly when `r` divides `p^k-1`, and the least possible degree
is `k=ord_r(p)`.

For a target-field index-calculus proxy

`log T = O((log Q)^(1/3) (log log Q)^(2/3)),  Q=p^k`,

the exponent relative to `p` tends to zero precisely in the regime

`k = o((log p)^2/(log log p)^2)`

up to the omitted `L`-notation constant. At the displayed boundary the proxy
has a nonzero limiting exponent; above it the pairing transfer is not a
`p^o(1)` route. Merely representing a generic extension-field element also
costs `Omega(k)` base-field coordinates.

This explains both sides of the existing evidence. The embedding-degree-one
family in `prime_field_subexponential.md` legitimately gives a special-family
subexponential solve. A generic fixed-genus claim would need a uniform bound on
`ord_r(p)` for every large prime component, which does not follow from the
Jacobian setting and is false as a pairing strategy on unrestricted inputs.

## Frozen ledger protocol

`torsion_character_ledger.py` computes exact embedding degrees for the existing
prime-field fixtures and evaluates the constant-free target-field proxy at
128--4096 base-field bits for constant, logarithmic, boundary, quadratic, and
`p^0.1` embedding-degree regimes. The prediction is that the known order-seven
witness has degree one, while the independent prime-order fixtures have much
larger degrees; the proxy decreases only below the stated boundary. This is a
symbolic ledger and a finite fixture check, not a performance measurement or a
distribution theorem for embedding degrees. [pcc:unverified]
