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

`src/signed_divisor_lift.py --verify-source-root ROOT.json` accepts the
versioned coefficient-field `*-signed-root-v1` form and P-224's
`nist-p224-tian-signed-root-v2` quadratic-extension form. It requires `values`
in the declared seven-variable order, the exact bridge and system SHA-256
digests, the SHA-256 digest of the bridge's canonical reference divisor, and
`orientation: D-minus-canonical-origin`. It recomputes all eleven residuals,
curve incidence, distinct/noncollinear support, the effective divisor, the
eight good-function coordinates, and the destination Kummer coordinates. A
changed saturation variable is the mandatory local mutation control.
The `--emit-source-system` output carries all four binding fields plus the
prime, cubic modulus, quadratic radicand, and coefficient encoding of the
degree-six field. An external exact solver can therefore reconstruct the
system and return a root without consulting implicit Python field state.

```json
{
  "format": "nist-p256-tian-signed-root-v1",
  "bridge_sha256": "...",
  "system_sha256": "...",
  "reference_divisor_sha256": "...",
  "orientation": "D-minus-canonical-origin",
  "values": ["x1", "y1", "x2", "y2", "x3", "y3", "t"]
}
```

Each placeholder in `values` is replaced by the existing exact field encoding
used by the bridge certificate, not by a decimal approximation.

This verifier deliberately reports `signed_orientation_verified: false`.
Kummer re-encoding proves the unordered pair `{D,-D}`, not the chosen sign.
The orientation field binds the intended representative but becomes verified
only when the destination group-law/dual backend supplies the negation
control. Thus an equation-solving root advances the construction without
being promoted to a signed map prematurely.

The retained P-224 quotient algebra has dimension 12. Exact extraction found
twelve ordered roots over a quadratic extension of `F_(p^6)`, forming two
six-permutation effective-divisor orbits. One selected divisor descends to
`F_(p^6)` and passes the original eleven equations, good-function replay, and
destination Kummer replay. Actual Khuri–Makdisi negation verifies that the
second orbit is its inverse. Four coordinate-only systems for `P`, `Q`, `P+Q`,
and `2P` now repeat the exact 12-root/two-orbit checks; actual addition and
doubling select a unique compatible sign assignment. This fixes those finite
fixtures only, so the global sign/interpolation condition remains open.
[pcc:unverified]

Emitting the eleven polynomials, or validating already-known target triples,
does not by itself construct a source-to-destination signed map. The accepted
stage is an executable root plus exact divisor-class re-encoding for at least
the fixed public source fixtures. All results remain producer-unverified.
