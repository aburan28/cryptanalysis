# Resume: arity-four coordinate-height descent

## Goal

Test the first nondegenerate degree-one rewrite for a generic genus-two
hyperelliptic Jacobian over growing prime fields, and continue toward a
complete expected `p^o(1)` DLP algorithm without promoting finite controls to
an asymptotic claim.

## Lead / hypothesis

Arity three is exactly target reuse plus a hyperelliptic inverse pair.  Arity
four is parametrized by the genuine section family
`(y+b)/(x-a)+c*x+d` in `L(T+3*infinity)`.  The coordinate-height hypothesis is
that these relations might recursively express every point in terms of a much
smaller interval base.  The null prediction is a `Theta(sqrt(p))` seed floor,
as required by the fixed-arity capacity scale.

## Spec

The frozen protocol and executable are:

- `experiments/prime-field-subexponential/arity_four_height_protocol.md`
- `experiments/prime-field-subexponential/arity_four_height_control.py`

The run exhausts all normalized section parameters for every rational affine
target on the existing public curve over `p in {11,31,53,61}`, replays every
accepted relation in the Jacobian, and computes least recursive closures for
every coordinate-height seed threshold.  It records no timing or benchmark
claim.

## State

- Repository: `/workspace/fixed-genus-inversion-20261204`
- Branch: `codex/arity-four-height-20261204`
- Draft PR: #2285, stacked on ready/auto-merge PR #2284
- Tracking commits: `7a106fc87`, `261c1551a`
- The inherited benchmark gate reports 707 unrelated historical artifact
  problems and one unrelated open record.  Non-benchmark pushes use the
  documented scoped `BENCHREC_SKIP`; no gate implementation is changed.
- Protocol and script are written but not yet committed or executed.
- `research-kb` has no installed executable; repository prior-art files were
  searched and are cited in the protocol.

## Next steps

1. Syntax-check, commit, and push the frozen protocol and executable.
2. Run `scripts/checkpoint.sh gate`; do not launch if it fails.
3. Execute
   `python3 experiments/prime-field-subexponential/arity_four_height_control.py`
   and retain stdout as `arity_four_height_control.json`.
4. Replay byte-for-byte, inspect the frozen falsifier, and write the bounded
   result note and README entry.
5. Push the result to PR #2285, retarget after #2284 merges, mark ready, and
   enable auto-merge.

## Runs in flight

None.  No arity-four control has been launched.

## Stop and success conditions

Close coordinate height as an arity-four descent invariant if the larger
fixtures do not both reach every rational point from seed height below
`0.5*sqrt(p)`.  Promote to larger fields only if both pass.  The overall goal
requires a proved, verified `p^o(1)` inverter plus setup, relation collection,
linear algebra, and source-Jacobian verification; this finite control alone
cannot meet it.
