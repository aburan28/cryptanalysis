# Prime-field lifting E2E and non-generic ECDLP search

Status: finite coordinate-only Xedni E2E controls complete and two bounded lifting-relation screens null.
The active static two-chord SAT lead is solver-admission unresolved after CaDiCaL and Kissat timeouts.
The hashed-tensor E2E artifacts are archived after the owner excluded that paper from the practical search.
Tracking branch `research/prime-lifting-e2e-20261220`.
`docs/ACTIVE.md` is reserved by Conductor T-764, so its task line is deferred. All empirical statements
are `[pcc:unverified]`.

Results and reproduction: [REPORT.md](REPORT.md). The remaining mathematical obstruction is tracked in
[the existing lifting problem record](../../problems/lifts-only-decode-existing-short-relations.md).

## Deliverables

1. A unified native Rust path from public prime-field curve/generator/target coordinates through a
   supplied or constructed characteristic-zero lift, exact global relation certification, reduction,
   target-scalar extraction and independent `[d]G = Q` replay.
2. Explicit stage/failure records for off-curve lifts, bad reductions, line/alias relations, independent
   selected points, noninvertible target coefficients, wrong scalars and height/coefficient limits.
   Existing partial Xedni recoveries are controls; they are not presented as a general lift solution.
3. A coordinate-only evaluator on finite public controls. Any claimed solve/algorithm result requires
   every nonzero target scalar on the control subgroup, all failures retained, and matched same-target
   Pollard-rho accounting before performance interpretation.
4. A separate non-generic mechanism track requiring named curve-specific structure and a falsifiable
   per-query growth law. Scalar-only endomorphisms, generic enumeration, uncharged precomputation and
   known-scalar fixtures do not satisfy the requested non-generic algorithm bar.

## Method

- Reuse `suite/src/cryptanalysis/xedni_{lift,solver}.rs`, the `ca-icx` interfaces and merged rank-zero /
  natural-rank-one controls from cryptanalysis#2567/#2573. Add missing native capabilities and unit/CLI
  controls rather than new Python arithmetic.
- Preserve exact rational/global certificates and finite-field source certificates. Distinguish planted
  dependence, natural dependence and end-to-end target recovery.
- Before selecting a new mechanism, complete the KB/atlas and primary-literature review, including
  Silverman's four lifting obstructions and the JKSST conditional coefficient bound. State a small
  discriminating experiment, predictions, controls, stop conditions and full-cost accounting in a frozen
  protocol before outcomes.
- Use fresh held-out public inputs and growing prime-field sizes for any proposed non-generic route.
  Preserve negative and inconclusive results; no novelty or general-algorithm claim follows from effort,
  known-scalar recovery or a toy end-to-end certificate alone.

## Initial sources

- `research/xedni_rank_controlled_relations_20261210/README.md` and merged #2567/#2573.
- `research/xedni_plane_group_20261117/RESULTS.md`, `xedni_target_relation_20261118/RESULTS.md`, and
  `xedni_rank_decay_20261118/README.md` for relation supply, target usefulness and current blockers.
- Silverman, *The Four Faces of Lifting for the ECDLP* (2007), and Jacobson–Koblitz–Silverman–Stein–Teske,
  *Analysis of the Xedni Calculus Attack* (2000), especially Lemma/Theorem 4.1.
- KB/atlas receipts and any new mechanism selection will be added before its implementation or run.
