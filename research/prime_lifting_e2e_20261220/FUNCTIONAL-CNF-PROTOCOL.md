# Fully functional modular-reduction CNF protocol

Protocol `EXP-PRIME-M3-FUNCTIONAL-REDUCTION-20261220-V1`, frozen before candidate implementation outcomes.
This is the discriminating successor to the unresolved existential two-chord solver screen. The owner-excluded
hashed-tensor paper remains archived.

## Hypothesis and mechanism

The previous two-chord CNF introduced free quotient, remainder and carry witness words and returned UNKNOWN
under both CaDiCaL and Kissat at 300 seconds. `[pcc:unverified]` Test whether making modular arithmetic fully
functional removes that solver-admission bottleneck while preserving the exact signed relation language.

Implement a native Rust `m3-functional-cnf` emitter on the identical s=5 IRs. The only independent production
inputs are the 18 selector bits. Modular addition/subtraction use deterministic ripple add/subtract and
conditional reduction. Modular multiplication forms the exact 41-bit product, then reduces it MSB-to-LSB by
41 deterministic shift/compare/subtract steps. No free quotient or remainder word is allowed. Every production
auxiliary variable must be a gate output with defining clauses; gate simplification may reuse an existing
literal or constant.

## Required pre-solver controls

- Primitive AND/XOR/MUX truth tables and clause replay, including output mutations.
- All 25 ordered input pairs in F_5 for modular add/subtract/multiply, checked against independent native
  integer arithmetic and with mutated-output rejection.
- The planted selector `0x2eddf` produces a complete assignment satisfying every emitted clause; native
  `m3-cnf-replay` independently checks all clauses and the signed group sum. A changed selector or auxiliary
  bit is rejected.
- Structural audit: every auxiliary production variable is functionally defined; no `variable_word`-style
  free arithmetic witness exists.
- Existing crate and frozen emitter tests remain green. Preserve compiler/test logs and source/binary hashes.

## Solver admission

Use CaDiCaL 2.1.3 with the same arguments and 300-second/conflict/decision caps as the previous screen.
First solve only the planted functional CNF. A SAT result requires native full-clause/group replay. Then:

1. Block the recovered 18 selectors and require UNSAT with independent DRAT verification.
2. Solve natural and exact-UNSAT functional CNFs; require UNSAT with independent DRAT verification.
3. Repeat those four solves in a second invocation. Outcomes and all correctness checks must repeat; retain
   counters even if preprocessing makes exact operation counts differ. `[pcc:unverified]`

Resource ceiling: eight solves across two invocations, 300 seconds per solve, local CPU only. A timeout,
UNKNOWN, OOM or proof failure leaves the corresponding stage unresolved and stops later stages. No wall-time
comparison or speedup claim is made. `[pcc:unverified]`

A replayed planted SAT establishes solver admission only. Full functional-circuit correctness requires both
null proofs and planted projected uniqueness. Practical promotion requires a separate full-cost baseline and
timing protocol. Record CNF variables/clauses/bytes and solver decisions/conflicts/propagations descriptively.

Raw evidence goes to `raw/functional-two-chord-s5/` with qualification artifacts under
`raw/functional-cnf-qualification/`. Update the combined report, visual and existing M3 obstruction record.
