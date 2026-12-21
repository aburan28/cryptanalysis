# Protocol: auxiliary-curve obstruction round 2 (plateau persistence)

Frozen 2026-12-21, before the m=4 runs. Continues the merged
`RES-aux-curve-isogeny-dickson-conjugacy-20261219` (cryptanalysis#3057).
Stage diagnostic of the solver axis; no S, no rho comparison, no sub-rho claim.

## Question
Round 1 (m=2,3) found: isogeny (Velu) D_max flat at its plateau; Dickson
(torus) one lower at small t and rising to it; gap <= +1, closing with depth;
null == tower. Honest scope flagged the plateau as "not proven to persist"
(m=2,3; deeper t and m>=4 timed out on 4 vCPU). This round:

1. Does the D_max plateau and the isogeny/torus ordering persist at **m=4**?
2. How does the plateau value and the rejoin depth move with arity m?
3. At the plateau degree, how does the F4 matrix width grow with |V| = 2^t, and
   is that growth exponent the same for the two presentations? (A flat solving
   degree does not imply flat cost.)

## Fixed inputs
Same as round 1: p = 2147483647 (M31), supersingular y^2=x^3+x T2 side,
instrument suite/examples/pkm_tower_pilot.rs --engine tower, seed 1347112276,
controls tower + null, planted + random targets. m=4 at t=2..4 (budget 120 s;
t=4 is expected to exceed budget on 4 vCPU and reads as a lower bound D>=...).
Metric: solving_degree_max (framework solving degree) and
max_cols_to_solution (Macaulay/F4 matrix width at the solution degree).

## Reads / stop
- Gap(m=4, t) = D_max(isogeny) - D_max(torus). Timeouts are resource limits,
  not degrees; a timed-out cell gives D_max as a lower read.
- plateau(m): the bounded D_max value per arity; rejoin_depth(m): first t with
  gap 0. Width exponent: slope of log2(max_cols_to_solution) vs t.
- Outcome strengthens the obstruction if isogeny is never below torus at m=4 and
  the width exponents match. [pcc:unverified].
