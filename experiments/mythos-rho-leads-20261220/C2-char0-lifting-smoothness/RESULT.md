# C2 result — char0 lifting smoothness: cost model built from existing measurements; smoothness leg empirically dead, dependency leg is the cost

**Experiment**: `C2-char0-lifting-smoothness` (batch `mythos-rho-leads-20261220`)
**Desk date**: 2026-12-21
**Record**: `LEAD-ICP-char0-lifting-xedni-smoothness` ("lift x-coordinates and
hope for smoothness; desk only, no cost model").

## The cost-model question

What smoothness rate would integer lifts of x need, and at what cost, to yield
relations? The record had no cost model; the two available measurements supply one.

## Measurement 1 — smoothness leg (toy, already run)

`crypto:research/lead_sweep_20261110/LEAD-ICP-char0-lifting-xedni-smoothness/RESULT.md`
(ran 2026-11-10, `[pcc:unverified]`, single local toy run):

- x-coordinates of random curve points lifted as `x + kp` were tested for
  B-smoothness against a uniform-integer null: **B = 300, k in 1..63,
  p in {65521, 1048573, 4194301}, N = 150,000 per arm.**
- Smooth rates: point-lift 0.062607, null 0.062473, A/A 0.062193, planted 1.0.
- **R = 1.00213 (SE 0.01417)** vs the pre-registered prediction R ~ 1.00
  (consistent if |R-1| <= 3 SE + 0.03 = 0.0725; falsified if R - 3 SE > 1.10).
  |R-1| = 0.0021 — **consistent**; controls pass (A/A 0.99552; planted 16.0).
- Resolution: +/- ~3-5%; a bias below ~5% would not be seen.

**Reading**: lifted x-coordinates are no more B-smooth than uniform integers of
the same size. The smoothness leg has **no bias to exploit** — it behaves exactly
like the random-image model.

## Measurement 2 — dependency leg (paper audit)

`crypto:research/jksst_xedni_audit_20261101/README.md`: kernel-checked scoped
audit of JKSST's xedni analysis — conditional theorem repaired, overbroad
inferences refuted, algorithm-specific bridges open. Theorem 4.1 begins "under
certain plausible assumptions"; Lemma 4.1 assumes a uniform height/discriminant
comparison **and Lang's conjecture**; the final finite-field step is "approximate"
((2*C2)^r/p). Eight open audit obligations remain (closure ledger A8 calls the
lead "Inconclusive, open only in the sense of being unmeasured").

## The cost model (built from the two)

1. **Smoothness is free but useless alone.** At smoothness bound B = p^alpha,
   the fraction of B-smooth lifts equals the random-integer Dickman density
   rho(1/alpha) (measured: no bias). At alpha = 1/2 that is ~31% of lifts — but
   their smooth parts live in a multiplicative group of rank ~pi(B) ~ 2^128/B'
   (huge), so smoothness gives membership in a large group, not a small one.
   Small rank (B ~ polylog p) forces the smooth fraction down to rho(log p /
   log log p) ~ 10^-14 at 256 bits — too few lifts. The tension is structural:
   **large B -> no small-rank structure; small B -> too few smooth lifts.** No
   choice of B makes smoothness alone produce relations.
2. **The cost is dependency certification.** Relations must come from the xedni
   leg: lifted points dependent in E(Q)/E(K). Its cost is Theorem X's rho_0
   conditioning (measured only on no-relation lifts — the F1 wrong population),
   JKSST's conditional assumptions (Lang, height/discriminant comparison), and
   the eight open audit obligations.
3. **Verdict**: the lead's framing ("hope the lifted points are smooth") is
   empirically dead as a standalone route — the smoothness leg is exactly at the
   random-integer baseline. The live route is the dependency leg, and its cost is
   the open audit obligations, not smoothness. [pcc:unverified]

## Next action (named by the record)

"Decide on paper the 8 open JKSST audit obligations
(research/jksst_xedni_audit_20261101/README.md) or run the bounded
H-XEDN-4a5b50 search; local desk/CPU only." The C1 experiment
(`C1-lifting-height-gap/RESULT.md`) covers the height/selector side of the same
dependency leg; the two converge on the same blocker: relation-carrying lifts
with measured small rho.

## Scope limits

- Desk analysis; the toy measurement is quoted, not re-run. It tests only the
  smoothness-of-integer-lift leg at toy sizes (B=300); per-size breakdown not
  examined (the record's own note).
- The rank/density figures in the cost model are the standard Dickman/Mertens
  estimates, labelled as such; no new computation was run for them.
- The lead stays open: the dependency leg's obligations are undecided.