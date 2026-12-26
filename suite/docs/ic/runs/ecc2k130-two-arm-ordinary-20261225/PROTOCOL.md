# Prospective ECC2K-130 masked two-arm ordinary-target gate

Status: frozen before target generation and query outcomes. This tests the
exact native Rust two-arm S3 candidate that passed a constructed 4-GiB
control. It does not assume an affordable relation oracle.

## Inputs and blinding

Use the published ECC2K-130 K0 curve, generator and prime subgroup order.
Generate exactly four nonzero distinct scalars with
`SHA256("ECC2K130-ADJ2-ORDINARY-20261225-v1:" || ASCII(i)) mod N`, for
`i=0,1,2,3`; replace a zero residue with one. Compute `Q_i=[k_i]G` using
the native Rust group law. Commit a coordinate-only JSON panel with IDs and
`x,y` in the published polynomial basis **before** querying. The collector
receives only that file; it does not receive the scalar generation string,
scalars or a `known_log` field as input. The deterministic construction is
auditable and independent of the decomposition solver. Check curve and
prime-subgroup membership on every coordinate input. No target may be
selected, replaced or omitted after seeing a query outcome.

## Candidate and complete workload

For each target in ID order, start a fresh native Rust process with the
normal-weight-at-most-five cofactor-projected source and adjacent mask
`[false,true,false,true,false]`. Its solver uses the current native XOR
backend, normal-seed branch priority and `conflict_budget=100`. Bound the
entire child process, including curve validation, basis conversion,
constraint construction, solve, witness replay and output, to 35 seconds
wall and 4 GiB address space. Preserve a create-new stdout, stderr and
receipt per target; a timeout, OOM, `unknown`, UNSAT, SAT-but-rejected model
and verified relation are distinct statuses. No retries or changed budgets
are part of this panel. The runner resumes only targets with no completed
receipt, and never overwrites attempts. [pcc:unverified]

Every claimed relation must list five source seed coordinates, branch bits,
selected points and the signed Frobenius row on original columns. Replay it
in a separate native verification process using exact group addition and
S6 before counting yield or rank. Count distinct rows, not repeats. Report
all four outcomes, complete cold build/setup/query/verification/storage
costs, failed attempts and artifact hashes. A planted fixed-wire control
from the adjacent-union SAT report is the correctness baseline, not an
ordinary success. A matched signed-Frobenius rho comparison becomes
meaningful only if verified ordinary relations and their end-to-end costs
exist; do not infer a speedup from four censored queries. [pcc:unverified]

This four-target panel is a bounded solver feasibility gate. Verified
nonzero relation yield advances to a larger predeclared rank campaign;
zero verified relations or resource exhaustion is a bounded negative for
this exact implementation and budget, not proof that targets lack
five-summand decompositions. [pcc:unverified]
