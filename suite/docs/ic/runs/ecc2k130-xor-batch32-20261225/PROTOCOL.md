# Prospective batched exact parity propagation

Status: frozen after the [native telemetry result](../ecc2k130-three-leaf-telemetry-20261225/RESULT.md)
and before code or outcome for this candidate. On ordinary blind-0,
the three-leaf solver completed 353 XOR passes and 2,626,979 row scans
by 30.021 s of search, but only 308 decisions and no conflicts. Completed
XOR propagation time was 29.925 s versus 0.058 s CNF propagation.
The target timed out at 35 s/4 GiB with no model. [pcc:unverified]

Add an opt-in native Rust `xor_decision_batch=32` schedule to the CDCL/XOR
solver, defaulting to the existing eager behavior. Always perform the
initial level-zero parity pass. Thereafter propagate CNF to a fixpoint
after every decision, but perform a complete CNF/XOR alternating
fixpoint only after 32 further decisions, at a level-zero restart, or
before **any SAT return**. A delayed XOR conflict must enter the same
conflict-analysis and backjump path. Never accept a SAT model with
pending parity rows. The schedule may defer discovery but must not
delete or weaken XOR constraints, clauses or theory consequences.
Retain the existing exact three-leaf group-root theory and independent
group/S6/signed-row witness verifier. [pcc:unverified]

Before a full curve attempt, compare eager and batched SAT/UNSAT answers
on deterministic small CNF/XOR cases (including a parity conflict that
becomes visible only at the final forced pass). Run an exact constructed
five-point positive and altered-target negative, each in a fresh Rust
1.88 release process under 120 s wall and 4 GiB address space. The
positive must independently replay group, S6 and signed Frobenius row;
the negative must report UNSAT. Record all builds, failures, seeds,
binary hashes, circuit sizes, timing, CPU, RSS, decisions, conflicts,
XOR passes/scans and theory activations. If controls fail, preserve the
failure and do not query ordinary targets until a prospectively recorded
amendment and passing control. [pcc:unverified]

Prediction: with the same planted witness, the schedule returns the
same positive/negative answers and reduces XOR passes relative to the
eager control. Falsify this if any answer/replay changes, parity remains
unchecked at SAT, or the cap is exceeded. If controls pass, freeze a
separate ordinary protocol before any blinded query: same coordinate-only
four targets (panel SHA-256
`1b3fa05ba1d71702c1ff939efa11a84fdb708f3a9125002cc585db63a21cd27a`),
same 35 s/4 GiB limits, 100-conflict budget and once-only order. The
first diagnostic comparison is blind-0, with prior telemetry values above.
Count only independently replayed ordinary rows and rank modulo the
public subgroup order. Charge complete cold setup/query/verification/
storage costs. A rho speed or public scalar claim needs its separate
matched/independent verification; no asymptotic claim follows from a
bounded batching experiment. [pcc:unverified]
