# Prospective target-coupled exact group-root bridge

Status: frozen after the [batch-32 ordinary panel](../ecc2k130-xor-batch32-ordinary-20261225/RESULT.md)
returned at the 100-conflict budget on all four coordinate-only targets,
before target-root code or outcomes. All four used exactly 3,456
decisions, 151 XOR passes and 382,310 row scans without a witness.
This shared search prefix is consistent with weak early target coupling;
the identical counters alone do not prove that the targets are
equivalent. [pcc:unverified]

For the same ECC2K-130 K0 projected normal-weight-five source and
adjacent mask `[false,true,false,true,false]`, derive necessary bridge
abscissae from the **full target point** `Q` and last chosen point `P5`:
`B2 = Q - P5`, where `B2` is the sum of the first four points. Once the
last seed support and branch selector are assigned, enumerate both
rational lifts, project by `[4]`, apply the selected adjacent Frobenius
image, and collect the distinct x-coordinates of `Q - P5` for nonzero
sums. There are at most two. Insert exact guarded root clauses for
bridge 2, or block a rootless support. Remove only the fixed-target S3
circuit whose necessary x-condition this replaces. Retain the
three-leaf group-root theory for bridge 1 and the remaining variable
S3 circuit, and independently replay every returned model by full
group addition, S6 and signed Frobenius row verification. A root in
this x-set is necessary, not by itself an accepted relation.
[pcc:unverified]

Arrange a target-first branch priority so the last seed/selector is
completed and its target-root clauses installed before the three-leaf
support theory, while retaining deterministic solver behavior. Freeze
the branch priority implementation before any full-curve control;
record target-root activation, roots, guards, clauses and group work.
Keep short-XOR cutoff four, threshold-128 products for the remaining
variable S3, and the exact opt-in 32-decision parity schedule with
mandatory initial/level-zero/pre-SAT fixpoints. [pcc:unverified]

First test the guarded two-root clauses against each allowed root,
bitwise mixtures and rootless cases, and test that group-derived roots
contain an exact constructed `Q - P5`. Then run constructed five-point
positive and altered-target negative in fresh Rust 1.88 release
processes, each capped at 120 s wall and 4 GiB address space. The
positive must independently replay group/S6/signed row; the negative
must report UNSAT. Record failures, binary hashes, all builds, CPU,
wall, RSS, circuit/theory/solver counters and raw receipts. If a
control fails, preserve it and do not query ordinary targets without
a prospective amendment and passing control. [pcc:unverified]

Prediction: the target-root theory activates before the three-leaf
theory on a constructed positive, and the resulting circuit is smaller
than the batch-32 ordinary circuit (228,178 variables, 647,955 CNF
clauses, 12,599 XOR rows). Falsify if either ordering or size condition
fails. If controls pass, freeze a separate ordinary protocol for the
same coordinate-only four targets, 35 s/4 GiB caps, 100-conflict budget
and once-only order before any query. Measure whether target-specific
search traces diverge and whether any returned row independently
replays; rank only verified rows modulo the public subgroup order.
Charge complete cold setup/query/verification/storage costs. A rho
speedup or challenge scalar needs its separate matched/independent
verification; no bounded control establishes a `p^{o(1)}` oracle.
[pcc:unverified]
