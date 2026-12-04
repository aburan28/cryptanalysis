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
- Protocol and script are committed at `1c3855a55`; the checkpoint gate
  passed at `snapshots/20261204T080950Z-1c3855a5531b/`.
- The exact control completed once.  Every fixture (`p=11,31,53,61`) had
  zero outside-base degree-one targets reached by distinct-abscissa triples,
  even at triple load above one; the largest fixture reached load 10.98.
  This falsifies the mixing reference in the opposite direction and suggests
  the exact genus-two linear-system obstruction that any 3-to-1 rewrite is
  target reuse plus a hyperelliptic inverse pair.  The full JSON still needs
  to be captured by the replay command and the geometric interpretation
  checked directly.
- Replay was byte-identical.  A reporting defect was then found: the protocol
  asks for total degree-one hits as well as outside-base hits, but the JSON
  exposed only the latter.  The script now adds total target/hit counts; this
  is an in-protocol observability fix and requires a fresh checkpoint and
  regenerated JSON.
- The corrected output is now retained as
  `small_coordinate_descent_control.json`; its byte-for-byte replay exits 0.
  Total degree-one hits and outside-base hits are both zero on all four
  fixtures.  The result note proves the genus-two arity-three degeneracy via
  `L(T+2 infinity)=L(2 infinity)` and leaves only the growing-arity circuit
  inverter open.  Result successor PR #2284 targets `main`; tracking PR #2283
  merged before the protocol/result commits.
- `research-kb` CLI fallback has no executable; repository prior-art files
  were checked and are cited in the protocol.

## Next steps

1. Run the focused JSON identity assertions, syntax check, and diff check.
2. Commit and push the output, bounded result note, README entry, and ACTIVE
   pointer to result PR #2284.
3. Update PR #2284 with the exact result and scope, mark it ready, enable
   auto-merge, and continue the overall goal on a fresh branch after it lands.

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
