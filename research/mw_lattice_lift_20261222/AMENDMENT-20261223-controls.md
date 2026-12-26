# Prospective additive control amendment — 2026-12-23

This amendment governs only a new corrected-control record. It does not alter
record `20261223T0140Z-mw-lattice-lift-complete-v2`, its 714,084-byte raw file,
or its cold wall measurements. That raw file remains historical evidence with
SHA-256 `ae8f1517e9f2b3f374156c3b29b060c84a95aa3344b77ee5e9d7aaec7bf04420`.

## Honest-derived invalid targets

For each replicate, let `i` be the selected honest target's index in the
lexicographically ordered affine fibre list. Starting at `i`, test the point
`(x_i, y_i + 1 mod p)`. If it is on the fibre, increment `i` and apply the same
rule to subsequent affine points. The first off-fibre point is the invalid
control. Do not restart at index zero. Serialize the source honest target,
source affine index, derived invalid target, derived affine index, and rejection
result.

## Exact counter abstraction and erratum

`polynomial_multiplications` counts calls to `Poly::mul`, not calls to
`RatFn::mul` and not a free-form cost estimate.

The surface check has four `RatFn::mul` calls: two for X^3, one for aX, and one
for Y^2. Every `RatFn::mul` invokes `Poly::mul` once on its numerators and once
on its denominators, so one surface check performs **8 polynomial
multiplications**.

One output-certificate operation total has the following exact diagnostic
components:

- 8 polynomial multiplications;
- 2 degree-bound checks;
- 2 fibre coordinate evaluations;
- 1 fibre membership check;
- 1 surface identity check.

The corrected `output_certificate_operations` total is therefore **14 per
match**, not 11. Input setup uses `8 * parsed_sections`, not `5 *
parsed_sections`. Direct affine specialization continues to use zero elliptic-
curve group additions.

The previous v2 values 5 and 11 are a diagnostic counter erratum only. They do
not change any measured interval, recovered section, lattice coordinate, cold
slope, bootstrap value, or gate classification. The new record serializes
corrected input/output counter witnesses and the honest-derived invalid-target
controls. No new wall-time fit is introduced by this control record.
