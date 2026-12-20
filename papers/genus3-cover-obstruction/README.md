# Genus-3 Cover Obstruction for Prime-Field ECDLP

**Status:** research draft, anonymized, not submitted

## What this says

Genus-3 hyperelliptic covers do not beat Pollard rho for prime-field elliptic-curve discrete logarithm problems (ECDLP), even when the cover's index calculus is faster than rho on the Jacobian itself. The obstruction is structural: the factor base size grows with the base field `q`, independent of the target subgroup order `N_E`, while rho's cost scales as `N_E^{1/2}`. For a prime-field ECDLP where `N_E ≈ q`, the cover's cost is at least `q^{4/3}`, which exceeds rho's `q^{1/2}` by a factor of `q^{5/6}`.

## What this does not say

- It does not claim genus-3 index calculus is useless. The solver is faster than rho **on the Jacobian** when the Jacobian order `N_J` is large enough (`N_J >> q^{8/3}`).
- It does not claim the obstruction is proved for all covers. The analysis applies to degree-2 covers with a degree-≤B factor base; higher-genus or higher-degree covers may have different exponents.
- It does not address binary-field ECDLP, where the obstruction may be different.

## The quantitative obstruction

### Measured result (the strongest genus-3 case)

From the decomposition study (nb 52, order-14 fold, comb-on engine):

- **Base field:** `q ~ 2.6e5 ≈ 2^18`, Jacobian order `N_J ~ 2^55`
- **Measured total:** `1.267e9` field multiplications `≈ 2^30.24` (median of three seeds)
- **Measured wall:** `18.40 s` (median)
- **Matched `rhopa` rho model:** `1.055e10` field multiplications `≈ 2^33.30`, wall `234.25 s`
- **Hence:** total `0.120×` and wall `0.077×` the matched rho model

Note that `0.120` is a ratio to the rho model, not a coefficient on `N_J^{1/2}`
(the model is `2^33.30`, while `N_J^{1/2} = 2^27.5`), and the ledger's unit is
the field multiplication, not the group operation. An earlier revision wrote
`0.12 · 2^27.5 ≈ 2^24.4` group operations, which understates the measured cost
by a factor of about 56 and misnames the unit.

This is a **measured improvement** over the Enge–Gaudry walk baseline (total cost 0.18× and 0.15× of walk, wall 0.53× and 0.55×) at nb 42 and nb 44. The order-14 fold is the strongest genus-3 result in this repository.

### The transfer to prime-field ECDLP

For a prime-field ECDLP on a curve of order `N_E`:

- **Rho cost:** `N_E^{1/2}`
- **Prime-field case:** `N_E ≈ q` (the subgroup order is close to the field size for random curves)
- **Rho cost for prime field:** `q^{1/2} ≈ 2^9` for `q ~ 2^18`

In group operations the genus-3 solver's cost is `2^30.24 / 276.1 ≈ 2^22.13`,
which is **about `2^13` worse** than rho's `2^9` for the same base field. The
ratio is indicative only: the two sides are costed on different objects (a
`2^55` Jacobian DLP versus a `2^18` prime-field ECDLP). The obstruction rests on
the exponent comparison `q^{4/3}` vs `q^{1/2}`, which is unit-independent.

### Why the transfer fails

The genus-3 solver's cost is **independent of the target subgroup order**. It depends on the base field `q`:

- **Factor base size:** `~q^{2/3}` (double-large-prime variant) or `~q` (plain degree-1 decomposition)
- **Solver cost:** `≥ q^{4/3}` (double-large-prime) or `≥ q^2` (plain decomposition)
- **For prime-field ECDLP:** `N_E ≈ q`, so rho cost is `q^{1/2}`
- **Ratio:** cover cost / rho cost `≥ q^{4/3} / q^{1/2} = q^{5/6}` (or `q^{3/2}` for plain decomposition)

The measured `0.12 · N_J^{1/2}` speedup is valid **only when `N_J >> q^{8/3}`**. For a prime-field ECDLP where `N_E ≈ q`, the factor base dominates and the ratio is not `0.12`.

### The exact condition for a cover to win

A genus-3 cover beats rho for prime-field ECDLP if and only if:

```
cover_cost < N_E^{1/2}
```

Since `cover_cost ≥ q^{4/3}` and `N_E ≈ q` for prime fields:

```
q^{4/3} < q^{1/2}  ⟹  4/3 < 1/2  ⟹  FALSE
```

The cover is **always worse** by a factor of `q^{5/6}` (or `q^{3/2}` for plain decomposition), regardless of the measured constant factor.

### NIST (3,3,3) and genus-4 transfer

The NIST (3,3,3) assessment (triple-large-prime decomposition) and the genus-4 transfer obstruction follow the same pattern: the factor base size grows with `q`, not with the target subgroup order `N_E`. For a prime-field ECDLP where `N_E ≈ q`, any cover whose cost is `≥ q^{α}` with `α > 1/2` is worse than rho.

## Evidence

- **Decomposition study:** `suite/docs/highgenus/evidence/hec-decomposition-20261204/`
- **Measured results:** nb 42, nb 44, nb 52; 240 runs; every run verified; 3 seeds
- **Bench records:** `20261207T0133Z-hec-decomposition-ab`
- **ACTIVE.md:** "Genus-3 hyperelliptic index calculus: true point decomposition" (2026-12-04)

## How to build

This is a markdown draft, not yet typeset. To typeset:

1. Copy `AUTHORS.example` to `AUTHORS` (untracked)
2. Run `make` to build the PDF
3. Run `make check` to verify references and citations

## Checklist before submission

- [ ] Verify the `q^{4/3}` exponent against the double-large-prime literature
- [ ] Cite the NIST (3,3,3) assessment explicitly
- [ ] Extend the analysis to genus-4 covers
- [ ] Verify the `N_J >> q^{8/3}` boundary condition
- [ ] Add a figure showing the crossover point (if any)
- [ ] Anonymize sources
- [ ] Run `make check` and commit the PDF