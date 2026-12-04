# Resume: small-coordinate long-sum descent

## Goal

Determine whether coordinate height supplies a genuine descent invariant for
generic fixed-genus Jacobian DLP over growing prime fields, and continue the
search for a complete expected `p^o(1)` algorithm without claiming one before
all end-to-end phases are proved.

## Lead / hypothesis

The two-variable Coppersmith/Semaev small-root lane is already closed by its
recorded reach bound.  The unclosed variant uses a growing-arity,
bounded-degree addition circuit whose endpoints all have small least-residue
coordinates.  Fixed-arity contraction should behave like mixing in the full
Jacobian, while an `L_p(1/2)` base makes capacity possible at arity
`k=Theta(sqrt(log p/log log p))`.  The missing bridge is a complete circuit
inverter with `p^-o(1)` success and at most `exp(O(k^2))` work.

## Spec

The frozen protocol and executable are:

- `experiments/prime-field-subexponential/small_coordinate_descent_protocol.md`
- `experiments/prime-field-subexponential/small_coordinate_descent_control.py`

The exact control exhausts genus-two triples on the public curve already used
by this experiment directory over `p in {11,31,53,61}`.  It records no timing
and no benchmark claim.  The prediction/falsifier, capacity ledger, sources,
and scope limits are frozen in the protocol before the run.

## State

- Repository: `/workspace/fixed-genus-inversion-20261204`
- Branch: `codex/small-coordinate-descent-20261204`
- Draft PR: #2283, stacked on ready PR #2282
- Tracking commits: `a8d749836`, `e3af6adc3`
- The inherited benchmark gate reports 707 unrelated historical artifact
  problems and one unrelated open record.  Non-benchmark pushes use the
  documented `BENCHREC_SKIP` reason; no gate implementation is changed.
- Protocol and script are written but not yet committed or run.
- `research-kb` CLI fallback has no executable; repository prior-art files
  were checked and are cited in the protocol.

## Next steps

1. Commit and push the frozen protocol and script.
2. Run `scripts/checkpoint.sh gate` and stop if it does not pass.
3. Execute
   `python3 experiments/prime-field-subexponential/small_coordinate_descent_control.py`
   and retain stdout as `small_coordinate_descent_control.json`.
4. Replay byte-for-byte, inspect the prediction/falsifier, and write the
   bounded result note and README index entry.
5. Commit, push, run focused checks, update PR #2283, and keep it draft until
   the stacked parent merges.

## Runs in flight

None.  No scientific control has been launched on this branch.

## Stop and success conditions

Stop this lane as negative if outside-base triple coverage becomes substantial
only at constant triple load, with no stable low-load twofold excess on both
larger fixtures.  Promote it only if both larger fixtures meet the frozen
falsifier.  The overall goal succeeds only with a proved and verified
`p^o(1)` inverter plus subexponential setup, relation collection, linear
algebra, and source-Jacobian verification; this control alone cannot satisfy
that goal.
