# Independent Kissat compact-planted diagnostic protocol

Protocol `EXP-PRIME-M3-TWO-CHORD-KISSAT-DIAGNOSTIC-20261220-V1`, frozen before Kissat outcomes. This does
not replace or relax the unresolved CaDiCaL screen. It distinguishes a solver-specific search failure from
an encoding bottleneck using one unchanged public input.

Input is the existing planted two-chord CNF with SHA-256
`ef323feecb049a41c71e13c8e515e31242cf8eb3a81e775ce5d21b55db8d49e5`, emitted from the immutable planted
IR and known to have one algebraic signed relation. CaDiCaL already returned UNKNOWN at its 300-second cap;
this is a new independent-backend diagnostic. `[pcc:unverified]`

Run Kissat 4.0.3-2 with `--default --seed=0 --statistics --no-color --time=300 --conflicts=5000000
--decisions=10000000 --no-binary` on that exact CNF, writing a new DRAT file and retaining all output.
One local CPU solve, no paid job and no timing comparison. A SAT result must pass `m3-cnf-replay` over every
clause and exact signed group addition. An UNSAT result contradicts the planted control and must be rejected
even if a proof is emitted. UNKNOWN, timeout or resource exhaustion remains unresolved.

A replayed SAT result shows only that the existing relation encoding is practically solvable by this backend
at s=5. It does not complete the CaDiCaL baseline comparison, prove projected uniqueness or establish a
speedup. `[pcc:unverified]` A timeout motivates a functional modular-reduction encoding rather than repeated solver tuning.
Retain CNF/solution/proof/log/replay bytes and hashes on NAS under `raw/static-two-chord-kissat/`.
