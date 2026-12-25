# Prospective exact group-root first-bridge oracle

Status: frozen before implementation or outcome. The four blinded
mixed-XOR ordinary queries all timed out. This candidate changes the
decomposition search itself: replace the **first** full-width Semaev S3
multiplier circuit, connecting chosen leaf abscissae 0 and 1 to bridge
0, with guarded consequences computed from exact ECC2K-130 group
addition. Keep the other two variable S3 links and the fixed-target S3,
the threshold-128 field products, short-XOR cutoff 4, adjacent mask
`[false,true,false,true,false]`, and independent group/S6/signed-row
verifier. This searches the same intended rational projected base, with
no scalar or target-specific hint. [pcc:unverified]

Use the existing `Solver::solve_with_lazy_clauses` interface. Trigger
when the first two 131-bit normal-coordinate seed blocks and any branch
selector for those slots are assigned. Convert each normal seed to its
exact field abscissa with `CheckpointBasis`; enumerate rational lifts,
cofactor-project by four, apply the selected adjacent Frobenius map, and
form every finite `P+Q` abscissa. Deduplicate the resulting set, expected
to have at most two roots. The Semaev bridge must equal one of these
abscissae for every verified relation. A seed with no rational lift, or
a pair with no finite bridge, gets a blocking consequence. Never treat
an unassigned seed or selector as known.
[pcc:unverified]

Guard each consequence by the exact first-two seed/branch assignment.
When a seed has weight exactly five, its five positive support bits
suffice as guard under the already encoded at-most-five constraint;
otherwise guard all 131 assigned seed bits. Include each assigned branch
selector. For one root, imply each bridge bit. For two roots, choose the
lowest differing bridge bit as anchor, imply every common bit and the
equality/inequality of every other differing bit to the anchor. Add only
globally valid guarded clauses; cache handled assignments to avoid
duplicate insertion. Do not impose a heuristic theory-call cap. Preserve
the solver's exact `Unknown`/`Unsat`/`Sat` distinction and reject any
model that fails independent group/S6/signed-row replay.

Before an ordinary target query, run one Rust1.88 release constructed
five-point positive and same-wire altered-target negative in a fresh
120-second/4-GiB process. The positive must invoke the theory, return a
SAT witness and replay exact group addition and signed row. The negative
must return UNSAT. Record bridge roots, guarded-clause counts, circuit
variables/CNF/XOR rows, setup/conversion/theory/search and full process
wall/CPU/RSS, binary hash and create-new raw streams/receipt. Compare
against the prior full-S3 mixed-XOR constructed control without
rerunning it. Any root or clause soundness failure rejects the candidate.

If this gate passes, freeze a separate coordinate-only blinded ordinary
panel before querying. That panel must include all failures, complete
cold setup/query/replay/storage costs, independently replayed relation
rank and a matched signed-Frobenius rho comparison before any speed
claim. Do not claim an asymptotic oracle or ECC2K-130 solve from a
constructed control. [pcc:unverified]
