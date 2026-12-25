# Research notes: Cheon singleton-certification study

Date: 2026-12-16. Thread: `prime_field_relation_next_20261211` (lane 9a
cost-polish successor), cryptanalysis repo, conductor T-904, branch
`research/cheon-singleton-cert-20261216`.

## Lead and provenance

The screen-set study (`CHEON-SCREEN-SET-20261215`, PR #2960, merge
`a54e92181`) measured that the singleton `{1013}` dominates the singleton
`{1009}` on the frozen corpus: arm E rejected at least as many cells as
arm D everywhere and had the lower rational tail everywhere — strictly
lower at p=101 (-1,848), p=103 (-1,848) and p=107 (-3,696), equal at
p=43 and p=59. The REPORT named the next step: freeze that dominance as
a bet in the full stack (`{1013}` + certification screen), and test the
dedicated certification prime the certification-screen study never tested
(it reuses the dependency prime 1009).

Three structural facts drive the design, all theorems of the frozen
instrument logic:

1. **Subset monotonicity** (`S ⊆ T` ⇒ `rejections(S) ⊇ rejections(T)`):
   a smaller dependency set rejects at least as many cells.
2. **Losslessness for any set**: a cell with a rational relation in the
   box passes every set.
3. **Instrument order**: the certification screen runs after the
   dependency screen, so it never changes the dependency screen's
   rejection counts. Arm G's dependency rejections must equal the
   screen-set study's frozen arm-E counts exactly, and arm F's its
   frozen arm-D counts. This is the exact cross-study control of P2.

The dominance bet (P3's second half) is measured-data-based, not
theorem-backed: the survivor sets of `{1009}` and `{1013}` need not be
nested (a cell rejected by one can pass the other), so the tail ordering
of the stacks is a bet with an explicit falsifier, frozen before outcomes
on the strength of the previous study's measured per-cell totals.

## Sources checked

- research-kb `search_knowledge` 2026-12-16 (catalog revision
  `60cbb2d67f504d5689d28ad66770ed53`, last refresh 2026-12-15):
  three queries — "certification screen prime elliptic curve Mazur
  torsion reduction", "dependency screen prime set witness relation box
  Cheon", "dedicated certification prime mod-prime non-torsion check
  lifted points". All hits are this thread's own internal notes (the
  silent-selector REPORT, this study's predecessors) or the local
  rational-torsion data note; no supersession, and nothing in the kb
  tests a dedicated certification prime or freezes the singleton
  dominance as a stack bet. A miss is not evidence of absence.
- Lead atlas: VLT1 ciphertext in this checkout; matcher not runnable
  (disclosed, as in every predecessor study).
- Frozen predecessor evidence (read-only): `cheon_tail_screen_20261214/
  results.json` (SHA-256 `186a3c97...75ed`), `cheon_lifting/results.json`
  (`aced3ff...f229`), `cheon_screen_set_20261215/results.json`
  (`fb8c9e7e...c616`), certification-screen REPORT (the limits section
  naming the untested dedicated cert prime).

## Design decisions (frozen in PROTOCOL.md / PREDICTIONS.json)

- Arms A (frozen pair, continuity), F (`{1009}`+cert@1009, cross-study
  control — must reproduce the screen-set frozen arm-F numbers exactly),
  G (`{1013}`+cert@1009, isolates the dependency singleton), H
  (`{1013}`+cert@1013, dedicated cert prime). F is a re-run of an
  already-measured arm: cheap (~15 s of the panel) and it guards the
  driver composition against bugs by pinning every statistic block.
- Targets on arms A and G (control arm + the arm the bet concerns).
- The H-vs-G certification-prime dimension carries no frozen bet: the
  skip/inconclusive structure at ell_c=1013 versus ell_c=1009 has no
  obvious direction, so it is recorded as a measurement either way.
- P1's cross-study clause, P2's exact equalities, P3's dominance bet,
  P4's stack shape and P5's target equality are all frozen with
  falsifiers in PREDICTIONS.json before any outcome.