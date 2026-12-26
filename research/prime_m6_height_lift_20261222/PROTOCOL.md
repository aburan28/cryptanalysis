# Frozen screen: bounded-height integer lift of a seven-point determinant

## Mechanism and scope

For seven distinct affine points `R=-T,B1,...,B6` on an ordinary curve
`y^2=x^3+ax+b` over `Fp`, evaluate `(1,x,y,x^2,xy,x^3,x^2y)` at each point.
The seven-by-seven determinant is zero modulo `p` exactly when
`R+B1+...+B6=O`. This is a full-point, distinct-label relation. Duplicates,
2-torsion and infinity require confluent/projective handling and are outside
this first height window; the screen records their occurrence rather than
inferring performance from them. [pcc:unverified]

Lift each coordinate to its signed integer representative. If every one of
the fourteen coordinates has absolute value at most `H>=1`, each determinant
monomial has absolute value at most `H^12`. Hence `|D|<=7! H^12`. The frozen
no-wrap window is the largest nonnegative `H` with `5040 H^12 < p`. In that
window, a true modular relation has integer determinant zero. An integer
zero is also a true modular relation. The proposed acceleration is to exploit
integer low-height structure to avoid modular six-subset enumeration. This
screen tests the prerequisite supply of eligible base points and arbitrary
targets before writing an integer solver. It does not assume such a solver
exists. [pcc:unverified]

For a full-prime-order curve, the eligible nonidentity target count is at most
`(2H+1)^2`. A uniform nonzero public multiplier of a fixed nonidentity target
is uniform in the subgroup, so `p_window <= (2H+1)^2/(r-1)` and useful
six-summand yield is at most this. When `p~r`, the no-wrap bound has
`H=O(r^(1/12))`, so `p_window=O(r^(-5/6))`. Even one eligible target needs
`Omega(r^(5/6))` uniform source tests in expectation, priced at an optimistic
one Fp operation each. Collecting `N_rel=Theta(r^(1/6))` rows would cost
`Omega(r)` **if** each eligible source supplied at most one independent row;
that extra condition is not assumed in the one-hit bound. This is a
necessary-condition bound on this height-window strategy, not a lower bound
for unrestricted implicit oracles. Dated clarification after the frozen run:
2026-12-22 UTC; the source and output bytes are unchanged.
[pcc:unverified]

## Frozen inputs and controls

Use the four ordinary full-prime-order public toy curves and coordinate-only
`Q` values already independently audited in cryptanalysis PR #3312. They are
reused solely to falsify this component and make no performance or
growing-size claim. The tuples `(p,a,b,r,G,Q)` are:

| p | a | b | r | G | Q |
| ---: | ---: | ---: | ---: | --- | --- |
| 4099 | 3368 | 1303 | 4073 | (2,1636) | (4097,1434) |
| 65519 | 35217 | 65113 | 65831 | (0,23000) | (65516,53336) |
| 131071 | 35095 | 108302 | 131009 | (1,58832) | (131070,41498) |
| 524287 | 45093 | 323012 | 524497 | (0,415214) | (524286,479292) |

FactorDB returned `P` for all eight p/r values, fid equal to the integer, at
2026-12-22 12:28:09 UTC. Recheck before reporting. [pcc:unverified]

The relaxed comparison window is `H_relax=ceil(sqrt(p*N_target)/2)` with
`N_target=ceil(r^(1/6))`. It is a diagnostic only; no integer no-wrap claim
applies to it. Enumerate every signed `x` in each window, use the charged
Legendre/square-root route for `y`, and retain both signs that fit. For each
rung draw 256 public nonzero multipliers with SHA-256 domain
`prime-m6-height/1/{r}/{i}/{nonce}` and rejection sampling from the full
256-bit range; compute `[u]Q` from Q coordinates, without the target log.
The PRNG and domain are frozen here. Use the same source stream in both
windows. The prior same-Q cold rho receipt is a matched control, but this
screen makes no end-to-end DLP performance claim. [pcc:unverified]

## Primary endpoint and falsifier

Record exact eligible base count, eligible source count/256, exact full-point
six-sum support of each window's base (auditor only), naturally encountered
true relations and useful height-window relations, full cold setup and source
field-operation counts (M/S/A/I, Legendre, sqrt, inversion exponentiation
included once), rejected x, wall time and peak RSS. The primary endpoint is
`(cost_per_trial/p_useful)*N_target`, with zero useful yield reported as
undefined/infinite. No CI containing 1 will be called equivalence. [pcc:unverified]

Falsify this strategy if the exact one-hit target-window lower cost alone
exceeds the cube-root budget, or if the frozen natural
source screen has zero useful relations. Do not write full solver plumbing
after either failure. The direct/quotient-Horner, existing IC and
automorphism-aware rho baselines remain the comparators for any later
end-to-end claim. No planted relation counts toward the natural endpoint.
[pcc:unverified]
