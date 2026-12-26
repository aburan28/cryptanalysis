# Quadratic twists as an auxiliary relation source

Date: 2026-12-26. Status: deterministic formal-resultant Rust replay; negative
operation-count result for the stated mixed-relation mechanism. Not an ECDLP
speedup, asymptotic impossibility proof, or verified PCC claim.
[pcc:unverified]

## Result

For E/F_103: y^2 = x^3 + 2x + 11, every mixed four-summand relation projects
under Frobenius trace to an ordinary relation already found by direct
lower-arity search. With interval boxes 0..7 and 0..11, the projected mixed
and direct target--row sets are exactly equal. Their ranks are respectively
5/5 and 7/7, with identical coverage 36/96 and 64/96. The ordinary-only union
also has identical rows, rank, and coverage on both arms. Twist augmentation
requires 6.301538x and 8.439560x as many polynomial evaluations as the
separate ordinary-plus-direct baseline; these are operation counts, not wall
times. [pcc:unverified]

All 6,480 small-box mixed decompositions have a repeated twist x. In the large
box, 21,840 have a repeated twist pair and 1,344 have a nonrepeating
three-twist zero relation. The latter project to only 14 one-summand ordinary
rows. Raw mixed decompositions per unique target--row pair are 129.6 and 207;
the direct ratios are 3.6 and 3.375. [pcc:unverified]

## Files

- `PROTOCOL.md`: retrospective question, inputs, controls, and scope.
- `REPORT.md`: mathematical projection argument, formal-resultant definition,
  exact tables, correction note, interpretation, and sources.
- `results.json`: deterministic metrics emitted by the Rust executable.
- `projection.svg`: editable explanatory visual.
- `quadratic_twist_relations_20261226.pdf`: deterministic ASCII-only vector PDF
  containing the report and visual.
- `VALIDATION.md`: commands, environment, checks, and submission limitations.
- `test-output.txt`: seven-test replay receipt.
- `SHA256SUMS`: source and evidence digests.
- `../../../suite/examples/quadratic_twist_relations.rs`: standalone Rust
  implementation and deterministic tests.

## Reproduce

```sh
rustc --edition=2021 -O -D warnings \
  suite/examples/quadratic_twist_relations.rs -o quadratic_twist_relations
./quadratic_twist_relations > results.json

rustc --edition=2021 --test -D warnings \
  suite/examples/quadratic_twist_relations.rs -o quadratic_twist_relations_test
./quadratic_twist_relations_test --nocapture
```

The executable checks every expected metric and emits the two JSON rows. The
seven tests cover Frobenius separation, formal S4/S5 controls, 150 full-degree
resultant cross-checks, actual S3 decomposition roots, and both exhaustive
expected-count replays. [pcc:unverified]

## Formal-specialization correction

The implementation of record uses formal-degree Sylvester matrices at both
recursive resultant levels, preserving zero leading coefficients. An earlier
interactive evaluator used actual-degree reduction on those zeros. This changed
raw root/decomposition counts but no unique projected row, rank, coverage, or
cost ratio. The corrected formal counts in this directory supersede those
exploratory raw values; see REPORT.md for the exact deltas. [pcc:unverified]
