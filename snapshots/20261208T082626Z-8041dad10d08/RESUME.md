# Resume: P-224 localized Tian sign obstruction

## Goal

Continue the six open NIST P-224/P-256 `(3,3,3)` obligations. The current
milestone is the P-224 destination level-2 sign bridge: replay both divisor
lifts of every retained source fixture, test reducedness of the localized
Tian fibers, and identify the additional odd orientation datum required before
exceptional charts, a transpose, and executable `pi^dagger*pi=[3]`.

Repository: `isogeny-labs/cryptanalysis`. Branch:
`codex/nist-p224-tian-sign-obstruction-impl-20261208`. Draft PR:
https://github.com/isogeny-labs/cryptanalysis/pull/2432. PR #2430 merged only
the earlier tracking text and is not the implementation result.

## Lead / hypothesis

The accepted source formulas end in level-2/Kummer coordinates, so the
localized graph should retain an unordered pair of inverse divisor classes
rather than choose a signed Jacobian class. The finite prediction is:

1. all 23 retained root artifacts report 12 ordered roots partitioned into two
   six-permutation divisor orbits;
2. both representatives satisfy the same localized eleven-equation Tian
   system and Kummer image;
3. the first ten destination equations have rank six in the six symmetric
   divisor coordinates at all 46 representatives; and
4. a one-scalar finite separator distinguishes the already oriented pairs,
   while swapping their orientation leaves the unordered graph unchanged and
   negates the centered separator.

Failure of any exact replay, localization factor, rank, or mutation condition
invalidates the certificate. A pass does not establish a global odd section,
generic degree, exceptional coverage, transpose, DLP reduction, or speedup.

## Spec

Prospective protocol:
`experiments/nist-333-transfer-20261120/TIAN_SIGN_OBSTRUCTION_PROTOCOL.md`.

Producer:
`experiments/nist-333-transfer-20261120/src/p224_tian_sign_obstruction.py`.

Replay test:
`experiments/nist-333-transfer-20261120/tests/test_p224_tian_sign_obstruction.py`.

Planned artifact:
`experiments/nist-333-transfer-20261120/artifacts/p224_tian_sign_obstruction.json`.

Frozen inputs are the accepted bridge and symbolic graph; the three source,
Tian-system, and orientation sets; and all 23 retained root artifacts. The
protocol freezes the separator search order. The run is deterministic and
uses no random seed.

## State

Tracking commits `622bcd8ce` and `61ec15edd` are pushed. The protocol,
producer, and replay test are committed locally and pass `py_compile`; no
certificate outcome artifact exists yet. The first launch at 2026-12-08
04:01 UTC failed with exit 127 before Python started because this image has no
`/usr/bin/time`. A second launch omitted the protocol's
`SYMPY_GROUND_TYPES=python` setting and failed during SymPy/FLINT P-224 setup
before the certificate logic ran. The correctly configured third launch then
ran CPU-bound at low memory for roughly 90 minutes, but the tool session was
aborted externally before it emitted any stdout, stderr, or artifact. All
three attempts are non-results. A fourth launch used one-pass sparse
polynomial differentiation but was interrupted after about two minutes while
constructing the expanded symmetric system, before the first fixture or any
outcome. Its traceback identifies symbolic initialization as the bottleneck.
The fourth attempt is also a non-result. A fifth launch used the exact
straight-line jet evaluator and ran for 4597.82 seconds. All 46 lifts passed
the eleven-equation/localization replay, rank-six check, and destination
Kummer replay, but finalization then failed before artifact output because the
separator helper assumed a `.field` attribute on a coefficient-field element.
The one-line field-generic zero fix is not an acceptance change; attempt five
is retained as an exact diagnostic run but is not the certificate artifact.
Their empty stdout files and exact available
errors are retained under
`experiments/nist-333-transfer-20261120/runs/tian-sign-obstruction/`. Local
`.resume/RESUME.md` and the pre-existing ignored `runs/` tree must not be
committed.

The existing symbolic milestone remains producer-unverified: eight factored
source Kummer/good coordinates have source weight at most 54 and its localized
seven-relation graph replays 19 selected divisors. Open claims remain expanded
saturation/elimination, generic sign, exceptional atlas, global map, transpose,
executable multiplier-three composition, and any complexity reduction.

The localized sign-obstruction milestone now has a completed artifact. The
4,597.82-second direct diagnostic checked source theta, all 46 rank-six local
systems, and destination Kummer replay before a post-check finalizer error. Its
hash-bound execution receipt is committed as input to the final certificate;
the corrected producer independently recomputed all local equations, chart
factors, ranks, `s1` separator, and orientation mutation in 2,264.74 seconds.
Artifact SHA-256: `25d15449283c623e2c9dd8a2133050dc7610e4f45a68a5f4aaf4ac16d6b43b49`.

## Next steps

1. Commit the completed certificate, receipt, generated assessment/status,
   report, figure, PDF, tests, and documentation; keep this resume note and
   the ignored `runs/` tree out of the commit.
2. Push with the documented non-benchmark `BENCHREC_SKIP`, update draft PR
   #2432 with the exact runtime/hash evidence, mark ready, enable auto-merge,
   and track it through merge.
3. Deliberately pin the merged cryptanalysis revision from the workspace-root
   repository and update `docs/results/index.json` in a separate root PR.
4. Open the next research milestone on a rational odd section (or equivalent
   signed group-law chart), independent generic two-lift certification, and
   exceptional-locus coverage before attempting the transpose.

## Runs in flight

None. The exact replay test now passes all five controls in 8.724 seconds by
reusing the 46 ignored hash-bound local cache rows. The generated assessment,
six-obligation status, DOT/SVG/PNG figure, and 19-page PDF have been rebuilt.

## Stop and success conditions

This milestone succeeds only if all 46 exact representatives pass the eleven
localized equations, Kummer replay, nonzero chart factors, and rank-six
Jacobian test, all 23 pairs are distinct, and the frozen separator plus
orientation-swap mutation control passes. The artifact must keep the
independent Gröbner census, generic degree/sign, exceptional atlas, transpose,
composition, and complexity claims false.

The larger user request remains open after this milestone. The next
discriminating mathematical obligation is a rational odd section (or
equivalent signed group-law chart) compatible with the level-2 graph, followed
by coverage of `disc(U)*v2*h_pivot*G_pivot=0`.

## Open questions

The research-visuals skill referenced by repository instructions is not
available in this runtime. Use the existing editable DOT transfer diagram,
render it locally, and update the source-linked Markdown report; do not claim
that the missing skill was used.

The sparse checkout makes the global benchmark-record gate report pre-existing
missing raw objects. This task is not a benchmark and must not alter those
records; pushes use the documented non-benchmark `BENCHREC_SKIP` reason.
