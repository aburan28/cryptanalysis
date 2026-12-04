# Resume: relation-hypergraph bootstrap ledger

## Goal

Determine whether multiple cheap fixed-arity point rewrites can bootstrap an
individual fixed-genus Jacobian logarithm from a `p^o(1)` seed, with every
relation-generation and seed-log cost charged.

## Lead / hypothesis

The exact arity-four sections provide random four-child rewrites in expected
field-polynomial work, and finite controls sometimes show global closure from
a tiny seed.  The proposed explanation is an AND--OR bootstrap transition.
For seed density `b` and `d` alternatives per target, the least fixed point of
`x_next=b+(1-b)(1-(1-x^k)^d)` escapes the seed only when
`d=Omega(b^(-(k-1)))`.  With a subexponential seed this requires a positive
power of `p` explicit alternatives.

## Spec

The frozen protocol and ledger are:

- `experiments/prime-field-subexponential/bootstrap_percolation_protocol.md`
- `experiments/prime-field-subexponential/bootstrap_percolation_ledger.py`

The ledger records exact rational critical constants and charged exponents,
then calibrates the independent-child recursion against the retained
arity-four closure panels.  It is untimed and makes no benchmark claim.

## State

- Repository: `/workspace/fixed-genus-inversion-20261204`
- Branch: `codex/arity-four-bootstrap-20261204`
- Draft PR: #2287 targeting `main`
- Tracking commits: `27af3f43e`, `e50cd620e`
- Parent result PR #2286 is merged.
- The inherited benchmark gate reports 707 unrelated historical artifact
  problems and one unrelated open record.  Non-benchmark pushes use the
  documented scoped `BENCHREC_SKIP`; no gate is changed.
- Protocol and script are written but not committed or executed.
- `research-kb` is unavailable; repository prior-art searches are recorded in
  the protocol.

## Next steps

1. Syntax-check, commit, and push the frozen protocol and ledger.
2. Run `scripts/checkpoint.sh gate`; do not execute if it fails.
3. Execute the ledger and retain stdout as
   `bootstrap_percolation_ledger.json`.
4. Replay byte-for-byte, verify rational identities and the finite calibration,
   and write the bounded result note and README entry.
5. Push to PR #2287, mark ready, and enable auto-merge.

## Runs in flight

None.  The bootstrap ledger has not been executed.

## Stop and success conditions

Close explicit independent bootstrap if every fixed-arity charged exponent is
positive and the `p^o(1)` seed requires polynomially many alternatives.  Keep
open only a concrete compressed implicit relation representation with
`p^o(1)` size/evaluation that supplies the same effect without enumerating
edges or all `Theta(p)` atoms.  The overall goal remains incomplete until all
DLP phases have proved `p^o(1)` work.
