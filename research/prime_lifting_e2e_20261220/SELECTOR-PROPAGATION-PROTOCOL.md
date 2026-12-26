# Selector-prioritized native propagation protocol

Protocol `EXP-PRIME-M3-SELECTOR-PROPAGATION-20261220-V1`, frozen before
implementation outcomes. This is the discriminating successor to the
unresolved existential and fully functional two-chord CNF screens, in which
CaDiCaL and Kissat returned UNKNOWN at 300 seconds on the planted functional
CNF (101,381 variables, 358,310 clauses). `[pcc:unverified]`

## Hypothesis and mechanism

The external solvers branch on gate-defined arithmetic auxiliaries. The
functional circuit has only 18 independent selector inputs, so search over
the auxiliaries is the suspected admission bottleneck. Test whether a native
search over the 18 selectors only, with `F_p` chord-coefficient theory
propagation, decides the same s=5 instances within the frozen caps.

Implement a native Rust `m3-two-chord-prop` binary in
`crates/prime-field-m3-cdclt`. It emits no CNF and calls no external solver.
It uses the crate's `CdclSolver` over exactly 18 decision variables with
branch priority chord-1 windows first (window 0 index bits 1..5, sign 16;
window 1 index bits 6..10, sign 17; then window 2 index bits 11..15, sign 18),
so the first chord is fully determined after 12 decisions.

Selector decoding is the functional emitter's: for window `w`, variable
`16 + w` is the rational-lift sign (table position least significant bit)
and variables `5w + 1 ..= 5w + 5` are index bits least-significant first;
the table position is `2 * index + sign` over the 32 sorted abscissae with
canonical-lift sign 0 then sign 1.

The `TwoChordTheory` propagator evaluates chord coefficients in `F_p` with
native modular arithmetic. For points `u, v` with `d = v.x - u.x`,
`n = v.y - u.y`, `d2 = d^2`, `d3 = d^2 * d`:

- `a = n^2 - (u.x + v.x) * d2`
- `b = n * (u.x * d2 - a) - u.y * d3`

Chord 1 is `(P0, P1)` giving `(a, b, d2, d3)`; chord 2 is
`(Q, -P2)` giving `(c, e, f2, f3)`. The circuit condition is
`a * f2 == c * d2` and `b * f3 == e * d3` in `F_p`, exactly the two
`assert_equal` conditions of `m3-functional-cnf`. The independent
group-law form of the same condition is `P0 + P1 + P2 == Q` under
`CurveFp::add`.

Partial propagation: when one chord is fully determined and the other is
not, enumerate every completion of the other chord consistent with its
currently assigned selector bits (64 completions for chord 2, 4096 for
chord 1). If no completion satisfies the chord condition, emit a theory
clause negating every currently assigned selector literal. When both
chords are determined and the condition fails, emit the same clause;
`check_model` returns the negation of all 18 selectors as its blocking
clause. A SAT model is accepted only after the group-law check
`P0 + P1 + P2 == Q` passes.

## Required pre-solver controls

- Exhaustive chord-vs-group-law agreement on the planted IR: for all
  `2^18` selectors, the chord-coefficient condition holds if and only if
  the independent group-law sum equals the target.
- Planted selector `0x2eddf` is accepted by both evaluators; mutated
  `0x2edde` is rejected by both.
- Independent exhaustive group-law enumeration (`m3-two-chord-prop
  enumerate`) reports model counts matching `expected_models` in
  `SELECTOR-PROPAGATION-INSTRUMENT.json` for all three IRs, before any
  solver result is interpreted.
- Solver unit test: planted IR returns SAT with selector `0x2eddf` and a
  passing group-law replay; blocking that selector and re-solving
  returns UNSAT.
- Existing crate tests and the frozen functional-emitter tests remain
  green. Preserve compiler/test logs and source/binary hashes.

## Solver admission

Use the same three s=5 IRs and `expected_models` as
`functional_cnf_s5.json`, pinned by SHA-256 in
`SELECTOR-PROPAGATION-INSTRUMENT.json`. Per invocation, in order:

1. Planted: require SAT, selector decode, and group-law replay.
2. Blocked planted (found selector blocked): require UNSAT.
3. Natural: require UNSAT.
4. Exact-UNSAT: require UNSAT.

Repeat all four solves in a second invocation; outcomes and all
correctness checks must repeat. Cap each solve at 120 seconds with an
external `timeout`; local CPU only. A timeout, UNKNOWN, OOM or check
failure leaves the corresponding stage unresolved and stops later stages
in that invocation. Record decisions, conflicts, propagations,
theory calls, theory propagations and theory conflicts descriptively.
No wall-time comparison or speedup claim is made; the native counters
are not comparable with CaDiCaL/Kissat counters. `[pcc:unverified]`

Resource ceiling: eight solves across two invocations, 120 seconds per
solve. A replayed planted SAT establishes solver admission for this
native encoding only. Full correctness requires the blocked-planted and
both null UNSAT stages plus the exhaustive enumeration agreement.
Practical promotion (any speed claim) requires a separate full-cost,
matched-rho protocol. This is selector-search machinery on frozen IRs,
not a coordinate-input target evaluator, so no `PCC-*` claim is minted.

## Evidence

Raw evidence goes to `raw/selector-propagation-s5/` with qualification
artifacts under `raw/selector-propagation-qualification/`. Update the
combined report and the M3 obstruction record with the outcome, including
a timeout or UNKNOWN if that is what happens. Do not repeat the same
external-solver or arithmetic ablation without a new search mechanism.
