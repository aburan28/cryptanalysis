# Frobenius-shifted geometric charts: prospective control

Question: do adjacent Frobenius translates of one polynomial-basis geometric
seed retain useful algebraic structure for two-point decomposition? Can this
reduce the degree reached by the existing Boolean Macaulay resolver at matched
base dimension, without losing more in chart coverage than it saves?

Candidate: on K_0 let `V = span(z, ..., z^ell)`, `V_delta = V^(2^delta)`;
search labelled charts `x_1 in V`, `x_2 in V_delta` for delta 0, 1, 2.
Their simultaneous Frobenius translates belong to an invariant union, but
searching only these relative shifts does not cover every pair of the union.
The exact 131-bit curve uses `z^131 + z^13 + z^2 + z + 1`. This is a candidate,
not a novel-result or lower-degree claim.

Before outcomes, freeze a deterministic n=7, ell=2 exhaustive coordinate
control: use `z^7+z+1`, all 128 target x coordinates, all 16 Boolean
assignments, and delta 0, 1, 2. Compare every symbolic equation evaluation
with direct field arithmetic. At every target retain the existing resolver's
first refutation/linear-pinning degree through degree 4 and its unsolved
results. Do not call this theoretical regularity or equate timeouts to degrees.
Print every paired target and all three chart outcomes; no seed or timing is
involved. No sample is treated as an independent challenge-sized result.

Also check the actual n=131, ell=16 product and sum span dimensions, by
independent exponent-set calculations and Rust field linear algebra. The
candidate predicts 24 for `dim(V+V^2)` and 46 for `dim(span(V V^2))`;
this is a structural check, not a solver-degree or attack-cost result.

Success is a verified, repeatable lowering of a defined degree against the
same-dimensional geometric baseline on ordinary subgroup targets, then on
held-out field sizes, with all chart costs, coverage, point lifting, subgroup
membership, valid witnesses, rank, memory, and same-target rho charged.
This first control cannot establish that success. If no improvement appears,
retain the negative result and revise the candidate. Raw outputs and commands
are kept in this directory; no result is added to the live campaign.
