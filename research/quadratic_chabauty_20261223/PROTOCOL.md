# Quadratic Chabauty on a rank-one global lift — protocol

Protocol `EXP-QC-RANK1-37A-P11-20261223-V1`, frozen before implementation and outcomes. All statements and
outcomes in this lane are `[pcc:unverified]`; no `PCC-*` claim is minted. Only the public LMFDB curve and its
public synthetic reduction are used.

## Question and non-substitution rule

Construct a target-dependent global rational lift on a certified Mordell–Weil-rank-one curve, with a global
generator whose finite reduction has a known logarithm. Certify each global relation over `Q` and its reduction
modulo the source prime. Then test actual quadratic Chabauty: Coleman integrals plus a global `p`-adic height
pairing must constrain the lifted target without reading the multiplier found during construction.

A real Néron–Tate height proposal, a finite-field discrete-log enumeration, the simplified formal sigma series in
`mazur_tate_sigma.rs`, or the free-gauge iterated formal integral in `lie_coleman_gauge.rs` is not quadratic
Chabauty. If the required rank certificate, known-log generator, global target lift, global `p`-adic height, or
Coleman component is unavailable, retain the exact feasible component and report the precise blocker with no
ECDLP or quadratic-Chabauty recovery claim.

## Fixed global curve and rank certificate

Use LMFDB `37.a1`, transformed exactly from `y^2 + y = x^3 - x` to the short model

`E/Q: y^2 = x^3 - 16*x + 16`, `P = (0,4)`.

The transformation is `(x_original,y_original) = (x_short/4, y_short/8 - 1/2)` (corrected by pre-outcome
Amendment 01). The external rank certificate is
the LMFDB `37.a1` record: analytic rank and Mordell–Weil rank one, trivial rational torsion, with `(0,0)` a
generator on the original model. The Rust implementation must check the model transformation, nonsingularity,
on-curve generator, good-reduction discriminant conditions, and certificate identity. It must not infer rank from
numerical heights or from the finite relation search. The accepted rank-certificate key is exactly `LMFDB:37.a1`;
missing or different keys are hard errors.

At `p=11`, the source is `E/F_11: y^2 = x^3 + 6*x + 5`. Exact point enumeration must certify `#E(F_11)=17`, prime,
and `G = reduction(P) = (0,4)` has order 17 and logarithm 1 with respect to itself. The trace is `-5`, so the
reduction is good and ordinary. These are finite arithmetic certificates, not a new rank proof.

## Coordinate-only target custody and construction

The evaluator generates every target `Q_d=[d]G` for `d=1,...,16` and retains `d` in evaluator custody. The
construction routine receives only `(x(Q_d),y(Q_d))`, never `d` or a target-generation closure. Targets are
processed in increasing evaluator order solely for deterministic reporting.

For each coordinate target, enumerate exact global multiples `[n]P`, `n=1,...,16`, reduce their rational
coordinates modulo 11, and select the unique global point whose reduction is the supplied target. This is a
bounded synthetic construction oracle and a generic enumeration; it is not presented as a quadratic-Chabauty or
sub-rho method. The target-dependent global output consists only of the rational coordinates of `Q~=[n]P`; the
construction integer `n` is withheld from the subsequent quadratic-Chabauty admission routine.

For every selected lift, retain independent certificates:

1. `Q~` and `P` lie on the exact rational curve and `Q~-[n]P=O`, recomputed by exact rational group arithmetic;
2. both points reduce to the declared source curve, `red(Q~)=Q`, and `red(P)=G`;
3. the modular relation `[n]G=Q` is recomputed from the coordinate target;
4. a separate report-replay path recomputes the global relation and finite scalar multiplication using only the
   emitted target, lifted point, generator, and claimed relation coefficient.

There are no auxiliary points or auxiliary unknown logarithms. A missing global lift, a nonunique match, an
off-curve point, a malformed rational coordinate, or any failed certificate is an error, not a recovery.

## Actual quadratic-Chabauty admission

The quadratic-Chabauty stage, if implemented, receives the exact global target coordinates but not the
construction integer. It must implement and document all of the following at a stated `11`-adic precision:

- Coleman integration of the holomorphic and required second-kind differentials on the good ordinary reduction,
  including Frobenius/unit-root normalization and precision loss;
- the global `11`-adic height pairing for a declared idele-class character, including the finite-place local-height
  decomposition and normalization, evaluated independently at `P` and at the supplied global target;
- the rank-one quadratic relation `h_11(Q~) = n^2 h_11(P)` and the Coleman/global-height quadratic-Chabauty
  equation, without substituting the real duplication-limit height;
- candidate extraction over the source modulus, followed by exact global `[n]P=Q~` and independent modular
  `[n]G=Q` replay.

The construction integer may appear only in the final certificate comparison after candidates have been produced.
Any candidate routine that reads it, recomputes the target as `[n]P` before evaluating heights, or uses an
auxiliary unknown logarithm is circular and fails admission. A formal-log-only or free-discrepancy equation also
fails admission. If these components are not available, emit `quadratic_chabauty_status="blocked"` and name the
missing global-height/Coleman implementation; construction certificates remain in scope.

## Controls and predictions

- **C1 model/rank:** the exact transformation, discriminant, LMFDB certificate key, finite order 17, generator
  order, good ordinary reduction, and known generator logarithm all pass. A wrong certificate key and a singular
  model are rejected.
- **C2 global relation:** every one of the 16 coordinate targets receives a unique exact rational lift and both
  global and modular certificates pass. Mutating a lifted `y` coordinate by `+1` is rejected by replay.
- **C3 custody:** inspection of the construction interface shows only target coordinates; separate replay does not
  call the constructor or consume evaluator scalars. A target with the `y` coordinate negated selects the
  order-complement global relation `[16]P`; that rational point is not required to equal `-P` even though their
  reductions agree (Amendment 03).
- **C4 deterministic repeatability:** two fresh processes produce byte-identical deterministic mathematical result
  payloads. Timing and executable metadata, if any, are outside that payload.
- **C5 quadratic Chabauty:** either all admission checks and both replay layers pass for candidates produced from
  Coleman/global-`11`-adic-height data, or the stage is explicitly blocked. Real-height or formal-sigma output
  cannot satisfy C5.

P1 predicts C1–C4 succeed on the fixed synthetic panel. P2 makes no prediction that the full height/Coleman
implementation will be available; an explicit blocker is a permitted outcome, not a mathematical null.

## Frozen resources, evidence, and stop conditions

This is a correctness experiment with no benchmark, timing ratio, cloud job, or performance claim. Exact rational
coordinates can be large; enumeration is capped at 16 global multiples per target and 16 targets. No random target
selection or PRNG is used. `SEEDS.json` freezes the deterministic target law and repetition count.

Before either frozen invocation, commit the instrument and input, then require successful
`CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push` and `CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate`
receipts. Run two fresh invocations of the frozen input and one separate replay per emitted report. Store raw JSON
and logs under `raw/` through the artifact-store manifest workflow; retain failures and stderr.

Stop when construction and replay outcomes are fully reported and the quadratic-Chabauty stage has either met C5
or has a precise open problem record. `docs/ACTIVE.md` is reserved (T-948 in the assignment and T-952 reported by
Conductor) and must remain untouched; record that tracking blocker here and in the draft PR. The required visual
report and PDF must distinguish construction success, generic enumeration, quadratic-Chabauty status, and remaining
obligations.
