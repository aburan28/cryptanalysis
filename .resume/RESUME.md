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
- The protocol and script are committed, the checkpoint gate passed at
  `snapshots/20261204T083033Z-ba4f0e35c591/`, and the retained output replays
  byte-for-byte.
- Explicit fixed-arity bootstrap remains polynomially charged.  Arity four
  has critical constant `27/256`; balancing global edges and seed linear
  algebra gives `alpha=4/5` and exponent `8/5`.
- Finite mean-field calibration has maximum absolute errors `0.667`, `0.842`,
  `0.880`, and `0.910` over `p=11,31,53,61`, retaining the geometric
  correlation mismatch rather than fitting it away.
- `research-kb` is unavailable; repository prior-art searches are recorded in
  the protocol.

## Next steps

1. Replay byte-for-byte and run the structural rational assertions.
2. Commit the retained output, bounded result note, and README entry.
3. Push to PR #2287, mark ready, and enable auto-merge.
4. Continue only with a concrete compressed implicit relation operator;
   explicit edge enumeration is closed by this ledger.

## Runs in flight

None.  The bootstrap ledger completed after the frozen checkpoint gate.

## Stop and success conditions

Close explicit independent bootstrap if every fixed-arity charged exponent is
positive and the `p^o(1)` seed requires polynomially many alternatives.  Keep
open only a concrete compressed implicit relation representation with
`p^o(1)` size/evaluation that supplies the same effect without enumerating
edges or all `Theta(p)` atoms.  The overall goal remains incomplete until all
DLP phases have proved `p^o(1)` work.
