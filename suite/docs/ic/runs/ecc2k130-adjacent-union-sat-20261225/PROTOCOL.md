# Prospective two-arm five-summand circuit control

Status: frozen before Rust test outcomes. This develops the next exact
ECC2K-130 decomposition candidate after the complete adjacent-Frobenius
union census; it is not an ordinary-target yield run.

Each of five Semaev S3 leaf domains uses a normal-weight-at-most-five
cofactor-projected abscissa `x`. A Boolean branch chooses the original point
or its adjacent-Frobenius image with abscissa `z=x+1/x`. Enforce the latter
without inversion by the exact field equation `x*z=x²+1`, and constrain the
chosen abscissa with an exact Boolean mux. Four chained S3 links join the
five chosen abscissae to a coordinate-input target. Every SAT model must
replay rational lifts, cofactor projection, chosen adjacent-Frobenius group
maps, S6, direct five-point addition, and a signed Frobenius row on the
*original* log columns. Each transformed term contributes `1+lambda`
times its original signed-column coefficient. A wrong-target control must
reject the same fully fixed source and branch assignment.

The first deterministic control uses five exact rational weight-five seeds,
at least one transformed branch, and a target constructed by group addition.
Fix all seed, projection, transform, mux, branch, and bridge wires before the
SAT consistency solve. The same fixed wires with an altered nonzero subgroup
target must be UNSAT. Record circuit variable/CNF/XOR sizes, build/test wall
and peak RSS; cap each release test process at 120 seconds and 2 GiB.
Separately test the direct verifier without SAT on the same witness and
altered target. No randomness is used. A SAT model that fails group or row
replay rejects the encoding; timeout is censored rather than unsatisfiable.

Success establishes exact circuit and witness consistency only. A separate
predeclared blinded ordinary-target panel with complete setup/query costs,
failures and matched signed-Frobenius rho control is still required before
any relation-yield claim. [pcc:unverified]
