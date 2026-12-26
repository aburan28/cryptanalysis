# Prospective short-XOR lowering for the one-split five-point circuit

Status: frozen after the one-split native-XOR control exhausted 4 GiB,
before this candidate is implemented or run. This changes the solver's
constraint representation, not the field multiplier threshold, factor
base, curve, target, or Semaev system. It is one fixed candidate, not a
cutoff sweep.

Use the threshold-128 one-split Karatsuba backend committed at `ddbe6b1c3`.
After constructing the complete masked two-arm five-S3 circuit but before
fixing the constructed witness or starting SAT, call the existing exact
`Solver::lower_short_xors_to_cnf(4)` once. Each XOR row of arity at most
four is replaced by its full parity-forbidding CNF clauses; longer rows
remain native XOR. Record the number of rows lowered, clauses added,
resulting variables/clauses/XOR rows, and conversion/build times. Keep the
adjacent mask `[false,true,false,true,false]`, fixed-target final S3,
normal-seed branch priority, and group/S6/signed-row verifier unchanged.

Run one fresh Rust1.88 release process with a 120-second wall cap and a
4-GiB address-space cap. Require the constructed positive to return SAT,
replay exact five-point addition and signed Frobenius row, and the same
fixed wires with an altered target to return UNSAT. Retain create-new
stdout/stderr/receipt and binary SHA-256. Compare the resulting resource
cost with the prior native-XOR one-split receipt without rerunning it.
An OOM or timeout is a bounded resource result, not a decomposition
impossibility proof.

If the constructed control fails, do not query ordinary targets with this
encoding. If it passes, first freeze a separate protocol for a matched
ordinary blinded-target panel, complete cold setup/query/replay/storage
costs, independent row/rank verification and signed-Frobenius rho baseline.
No ordinary relation, scalar or `p^{o(1)}` claim follows from a constructed
control alone. No randomness or post-outcome selection is used here.
[pcc:unverified]
