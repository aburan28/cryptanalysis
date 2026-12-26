# Practical static two-chord CNF relation-solving protocol

Protocol `EXP-PRIME-M3-STATIC-TWO-CHORD-20261220-V1`, frozen before solver outcomes. Tracking draft
cryptanalysis#3108. The impractical hashed-tensor paper is excluded. This lead evaluates an actual SAT
relation finder on public prime-field instances with exact replay and measured solver operations.

## Question and baseline

Can the existing inversion-free two-chord bit circuit solve complete SAT and UNSAT relation instances, and
does it reduce solver work relative to the existing model-equivalent static full-theory closure under the
same solver settings? The baseline is `m3-static-cnf`: 4,096 first-pair guards plus implications for each
present relation. The candidate is the frozen `tools/m3_compact_cnf.py` local bit circuit, executed verbatim.
No new Python arithmetic is introduced.

Fixed archived fixtures under `crates/prime-field-m3-cdclt/fixtures/s5/`:
- planted: exactly one signed relation, target `(112778,527753)`;
- natural: zero relations, with its exact target in the immutable IR;
- exact-UNSAT: zero relations, with its exact target in the immutable IR.
All use E/F_884981 with the exact coefficients and three 32-abscissa windows in their IR. Existing Rust tests
exhaustively compare all 2^18 signed selections with group addition for both encodings.

## Solver and accounting

CaDiCaL 2.1.3, `--default --seed=0 --stats --no-colors --no-binary`, default preprocessing and inprocessing.
Every solve writes a witness/result file and a DRAT proof. No wall-time comparison is made. Record exact CNF
variables/clauses/bytes, solver decisions, conflicts, propagations, restarts and result codes. Two invocations
must have identical result codes and operation counters; repeated runs are repeatability controls, not
independent samples.

Each invocation contains eight solves: three baseline, three compact, and one uniqueness continuation per
planted encoding. The continuation adds a clause blocking all 18 selector bits of the recovered planted
model and must be UNSAT. Every UNSAT result, including both uniqueness continuations and both null cases in
each arm, must pass independent `drat-trim` verification. Every SAT witness must satisfy every CNF clause
and independently replay its selected signed points to the target through native Rust curve arithmetic.
`[pcc:unverified]`

Per-solver admission limits: 300 seconds, 5,000,000 conflicts and 10,000,000 decisions. A timeout, UNKNOWN,
OOM or proof failure is unresolved, not a null. Resource ceiling: 16 solves across two invocations, local CPU
only, no paid job or external pod. CNF/proof/log bytes go to NAS with immutable hashes. `[pcc:unverified]`

## Acceptance and decision

- Correctness gate: all six primary outcomes agree with the exact model counts, both planted SAT witnesses
  replay, all six UNSAT proofs per invocation verify, and both planted uniqueness continuations are UNSAT.
  `[pcc:unverified]`
- Projection gate: blocking the recovered 18 selector bits proves no second planted projected model.
  `[pcc:unverified]`
- Practical signal: candidate decisions+conflicts are below baseline on all three matched cases, with no
  increase in candidate propagations on any case. This is only a solver-operation signal at s=5.
- If the practical signal fires, freeze a separate growing-size and isolated timing experiment before any
  speedup interpretation. If it does not fire, retain exact costs and close only this s=5 encoding pair.
- Any solver or proof failure leaves the lead unresolved and triggers a concrete implementation diagnosis.

Raw evidence goes to `raw/static-two-chord-s5/` with solver/binary/input hashes, CNF/proof/log files and
native replay receipts. Add results and an explanatory figure to the combined report. No ECDLP scalar-recovery
or NIST-size claim is made by this relation-stage screen.
