# Tian eleven-polynomial signed divisor-lift protocol

Frozen 2026-11-29 before execution. Input is a qualified destination
Weil-basis bridge from `DESTINATION_WEIL_BRIDGE_PROTOCOL.md`; a Kummer point or
an eight-dimensional function space alone is insufficient. [pcc:unverified]

Expand the retained eight symmetric good functions as polynomials in

```text
x1, y1, x2, y2, x3, y3.
```

Let `omega` be the determinant of the three affine projective point rows. For
a nonzero projective image `H`, choose and retain its first nonzero pivot `j`,
normalize `H_j=1`, and construct exactly eleven equations in seven variables:

- the three descended plane-quartic equations;
- `h_i - H_i h_j` for the seven nonpivot coordinates; and
- `t h_j omega - 1`.

The last equation saturates away zero, colliding, and collinear triples. No
root of the unsaturated system counts as a divisor lift.

First qualify the system on the sixteen held-out triples from the Weil bridge.
For each triple, all eight expanded values must agree with the retained
function evaluation after the declared `omega^2` normalization, and all
eleven equations must vanish. Changing one nonpivot image coordinate must
reject. A collinear substitution must fail the saturation equation for both
`t=0` and `t=1`, with its symbolic `t` coefficient also zero.

Only then apply the system to fixed source images. A claimed lift must retain
the complete root field and all roots considered, verify the quartic and all
eleven equations exactly, form the effective degree-three divisor, subtract
the declared reference divisor, and check that its destination Kummer image
equals the source image. The two lifts exchanged by negation must not be
silently identified: the chosen orientation and a negation control are part of
the certificate.

Emitting the eleven polynomials, or validating already-known target triples,
does not by itself construct a source-to-destination signed map. The accepted
stage is an executable root plus exact divisor-class re-encoding for at least
the fixed public source fixtures. All results remain producer-unverified.
