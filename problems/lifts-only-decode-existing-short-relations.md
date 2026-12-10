# Lifting to Q only decodes short factor-base relations that already hold mod q

- **Status:** `open`
- **Kind:** proved obstruction (paper, not machine-checked) and empirical
  bottleneck (measured decoding rate) [pcc:unverified]
- **Affected work:** lead L2 of `research/relation_leads_20261202/`
  (isogeny-labs/cryptanalysis#2227); the "shared factor-base decomposition"
  hypothesis in `research/xedni_scaling_20261118/README.md`; Theorem X remark
  (b) in crypto `research/prime_leads_chase_20261113/L4-lifting/PROOF.md`;
  supplied-lift relation-row interface in
  `research/xedni_lift_relations_20261209/` (PR #2559)
- **Next action owner:** unassigned
- **Last updated:** 2026-12-09

## Problem

Lifting factor-base points of E(F_p) to curves over Q cannot supply relations
among a fixed factor base beyond the short relations that already hold in G_q.
In the measured two-point Weierstrass lifts, it does not even recover the
line relations that are visible mod p.

**Instances:** E/F_p of prime order, p from 2^10 to 2^20; factor base =
integer abscissae in [0, ⌈√p⌉); 2,000 lift draws per p, which are 683, 1,289, 1,831, 1,938, 1,989 and 1,998 distinct curves (9,728 of 12,000; corrected 2026-12-03).

**Original question:** can lifts be harvested for factor-base relations,
rather than for one-shot solves? [pcc:unverified]

## Evidence and uncertainty

- **Observed** (`research/relation_leads_20261202/l2_lift_harvest/`,
  `results.json` sha256 4b6e6286…):
  - Every independent relation found on any lift is collinear over Q,
    i.e. a mod-p line relation: 36, 11 and 5 relations at b = 10, 12, 14,
    and 0 at b = 16, 18, 20. They come from 4, 4 and 2 distinct curves,
    drawn many times.
  - They are only 2 distinct factor-base relations. The mod-p references
    are: line ranks 7, 7, 21, 16, 39 and 114; with tangent relations
    2T + U = O, ranks 8, 7, 23, 16, 39 and 114 (added 2026-12-03).
  - Non-collinear relations: 0. The 95% upper bound is 3.1e-4 per
    distinct curve pooled, and 1.5e-3 to 4.4e-3 per prime. The first text
    gave 1.5e-3 per lift, which treated repeated draws as independent.
  - Positive controls: 20/20 per prime. Replay: identical.
- **Derived or proved:** Theorem X′ (`l2_lift_harvest/THEOREM_X_PRIME.md`).
  [pcc:unverified]
  - **Hypotheses:** H1 and C = (γ_S ρ₀)^{S/2} < q.
  - **Conclusion:** the F_q-span of all relations from (S, ρ₀)-bounded lifts
    lies in the span of the short relations R_F(C, S) that hold in G_q.
    E[dim] ≤ |M_r(C,S)|/q.
  - **Consequence:** rank ≤ 2 lifts cannot supply the r − 1 relations an
    index calculus needs when r is small enough for its linear algebra to
    beat rho.
- **Suspected explanation:**
  - Each lift's rational points of small height reduce to essentially random
    points.
  - Its rank deficiency is generically only the collinearities forced by
    the construction.
  - This is a conjecture; no lower bound on the height ratio is proved.
- **Missing capability:** a decoder for red restricted to small-height
  points (PROOF Remark F2), or lifts of rank ≥ 3 whose rank deficiency is
  not linear-algebraic mod p.
- **What this evidence does not establish:**
  - nothing about rank ≥ 3 lifts (counting no longer excludes them);
  - nothing about number-field lifts of growing degree;
  - the lifts sampled are one family (two-point Weierstrass).

## What would unblock it

- [ ] A lift family whose relations among a fixed factor base include
  non-collinear relations (not spanned by lines or conics mod p), at a
  per-lift rate that does not fall with p. Acceptance: slope ≥ −0.5 in
  log p over b = 10..20, at least 5 such relations at b ≥ 16, every
  relation verified over Q and mod p. [pcc:unverified]
- [ ] Or a proof that the height ratio of such lifts is bounded below by a
  power of p, which would close the route.

Meeting the first would establish only a relation source. Its cost per
relation against mod-p enumeration of lines (|F|²/2 additions) and against
rho would remain to be measured.

## Next discriminating step

- **Action:** repeat the harvest on lifts of forced rank ≥ 3: plane cubics
  through up to 9 factor-base lifts, the JKSST frame of
  `research/xedni_chord_bridge_and_frame_20261118`. Classify relations by
  whether a plane curve of degree ≤ 3 mod p already explains them.
- **Inputs and controls:** the same primes and factor bases. Use the
  positive control of appended dependent points, and the mod-p conic/cubic
  relation rank as the reference.
- **Outcomes:**
  - Non-collinear, non-conic relations at a flat rate would reopen L2.
  - Otherwise the route stays closed for Q-lifts of bounded degree.
- **Recheck trigger:** a new lift family or a height lower bound.

## Resolution and history

- **2026-12-02:** opened with the L2 result above. Unresolved.
- **2026-12-03:** corrected after an independent validation
  (`research/relation_leads_20261202/README.md` §7):
  - distinct-curve counts;
  - the curves behind the 36, 11 and 5 relations;
  - the tangent-inclusive mod-p ranks;
  - the upper bound recomputed per distinct curve.

  The conclusion is unchanged.
- **2026-12-09:** PR #2559 adds a Rust/CLI interface that verifies supplied
  direct Weierstrass lifts and exports their exact source relation rows across
  batches. Its deterministic rank-one control recovers a coordinate-only
  target, but it is not a fixed-factor-base rank ≥ 3 harvest and provides no
  new yield evidence. The next discriminating step above remains open.
  [pcc:unverified]
