# Prospective exact three-leaf group-root bridge

Status: frozen after the [first-bridge ordinary panel](../ecc2k130-lazy-first-bridge-ordinary-20261225/RESULT.md)
and before implementation, build or outcomes for this candidate.
The observed first-bridge panel timed out on four of four ordinary
coordinate-only targets at 35 s/4 GiB, despite one theory activation per
query. Replacing just one S3 link was insufficient under that cap.
[pcc:unverified]

For the same ECC2K-130 K0 projected normal-weight-five source and adjacent
mask `[false,true,false,true,false]`, remove the first **two** variable S3
circuits. Keep the third variable S3 and fixed-target S3 circuits with the
threshold-128 product and short-XOR cutoff four. Once the first three
seed supports and branch selectors are assigned, compute all rational
source lifts, project by `[4]`, apply each selected adjacent Frobenius
image and sum the three points in the exact binary-curve group. Collect
the distinct abscissae of nonzero sums. The exact theory must constrain
the second bridge to this entire finite root set and reject the branch
if the set is empty. The first bridge may be omitted from the search
only if no remaining constraint references it. In characteristic two,
three lifts can yield more than two distinct abscissae; do not reuse the
two-root clauses without proving their precondition. Use a guarded exact
finite-domain encoding and unit-test each allowed root, mixtures and
rootless cases before a full circuit run. Independently replay every
returned model by exact group sum, S6 and signed Frobenius row verification.
[pcc:unverified]

First run a constructed positive and an altered-target negative, each in
a fresh Rust 1.88 release test process with 120 s wall and 4 GiB address
space. Record all builds, failures, hashes, circuit sizes, theory work,
solver stats, RSS, CPU and wall. Positive must pass independent replay;
negative must report UNSAT. If either fails, preserve the failure and do
not run ordinary targets until a prospectively documented amendment and
passing control. If both pass, freeze a separate ordinary protocol using
the same committed coordinate-only four-target panel (SHA-256
`1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a`)
and matched 35 s/4 GiB limits before any query. No generating scalar enters
the worker or verifier. Count only independently replayed ordinary rows,
rank them modulo the public subgroup order, and charge complete cold
setup/query/verification/storage costs. A speed claim requires a matched
signed-Frobenius rho workload; a challenge scalar requires independent
`[d]G=Q` verification. Timeouts are censored, not UNSAT, and a constructed
positive does not count toward ordinary yield. [pcc:unverified]
