# Lifting to Q only decodes short factor-base relations that already hold mod q

- **Status:** `open`
- **Kind:** proved obstruction (paper, not machine-checked) and empirical
  bottleneck (measured decoding rate) [pcc:unverified]
- **Affected work:** lead L2 of `research/relation_leads_20261202/`
  (isogeny-labs/cryptanalysis#2227); the "shared factor-base decomposition"
  hypothesis in `research/xedni_scaling_20261118/README.md`; Theorem X remark
  (b) in crypto `research/prime_leads_chase_20261113/L4-lifting/PROOF.md`;
  supplied-lift relation-row interface in
  `research/xedni_lift_relations_20261209/` (PR #2559); coordinate-only E2E
  control and held-out relation screens in
  `research/prime_lifting_e2e_20261220/` (PR #3108); target-dependent rational
  curves and height-pairing completion in `research/mw_basis_completion_20261222/` (PR #3388); auxiliary-prime
  global-torsion/nodal transport in `research/neron_degeneration_20261223/` (PR #3415)
- **Next action owner:** unassigned
- **Last updated:** 2026-12-23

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
- **Observed (2026-12-20):** `research/prime_lifting_e2e_20261220/` adds a
  coordinate-only all-target control and two exact relation-rank panels.
  - The E2E control recovers and independently replays all 52 nonzero targets
    on E/F67, with 55 certified relations and 52 non-collinear relations;
    its work/rho ratio is 795.4537786774625, so this is machinery evidence only.
  - Nine N=8 cells over p=67,127,251 and nine fresh N=12 cells over
    p=509,1021,4093 pass every degree-N membership positive control and produce
    zero below-N rank differences against matched random-curve controls. Each
    pair of reports is byte-identical; raw files are NAS-backed. This is a
    bounded coordinate-relation null, not a proof about all lifts.
  - Merged PR #1846 already tested one Cayley–Bacharach rank-8 pencil successor:
    all 960 constructions had their forced hyperplane relation, and strict
    non-tautological hits did not scale. Repeating that construction is not the
    remaining rank >= 3 experiment.
  `[pcc:unverified]`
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
  not linear-algebraic mod p. For target recovery, the relation must also be
  non-tautological in the independently selected source points and carry an
  invertible target coefficient; a geometrically derived ninth point whose
  source sum is already known does not meet this condition. For basis completion specifically, numerical
  duplication-limit height pairings do not prove independence or saturation. A full MW basis requires rigorous
  local/canonical-height intervals and determinant bounds, plus descent/saturation and torsion certification;
  those capabilities are absent from the current Rust implementation. `[pcc:unverified]`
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
- **2026-12-20:** PR #3108 adds the all-target coordinate E2E gate and two
  bounded relation-structure nulls described above. The existing problem stays
  open: working certificates on one small subgroup do not supply a scalable
  independent relation source. Before another rank >= 3 harvest, a proposed
  family must specify its non-tautological source relation and target
  coefficient, then use `research/prime_lifting_e2e_20261220/E2E-PROTOCOL.md`
  for coordinate-only replay and full-cost admission. The registered
  XEDNI-FF-DEG2 proposal remains unrun because its required derived exponent
  below 1/2 is unavailable. Unresolved. [pcc:unverified]
- **2026-12-20 Coleman–Lie gauge:** the all-target F67 hybrid screen evaluated52 independent coordinate
  lifts with formal d=5 controls and zero errors. Linear/quadratic replay hit only4/52 and6/52 rows, while
  every one of2652 wrong candidate/target pairs admitted an exact free formal correction. Single and iterated
  Coleman functionals on the same one-dimensional formal coordinate therefore did not identify the scalar.
  This is bounded local evidence, not a proof about global dependent lifts or compatible torsion points.
  A continuation must supply such a gauge-breaking relation and charge its construction. Raw reports are in
  `research/prime_lifting_e2e_20261220/raw/lie-coleman-p67/`. `[pcc:unverified]`
- **2026-12-21 torsion/Miller and periodic EDS:** four parallel F67 reports completed as two byte-identical
  pairs. Compatible torsion sections passed104 target/precision rows; K1 passed2,352 pairs per precision and
  K2 passed51 rows per precision. The additive formal log remained zero and all5,100 wrong free-EDS gauge
  candidates fit. The logarithmic-index periodic normalization also passed all51 rows at both precisions and
  higher-precision reduction, but its panel work exceeded Miller:39,989/33,306 at precision1 and
  217,621/35,652 at precision6 (periodic/Miller). Direct normalization differed by a fixed factor explained
  by the recorded constants and common drift. Lauter–Stange arXiv:0803.0728 identifies the remaining
  coordinate-only unscaled-term problem as EDS Association in their stated hardness equivalence. The next
  cost discriminator is a separately charged one-target symbolic Miller setup-plus-evaluation row against
  the2,301-operation cold periodic control; the next algorithm discriminator is a coordinate-only EDS
  Association solution with total o(sqrt(r)) work. Repeating K1/K2 without one of those inputs is not a new
  experiment. Raw hashes are84026bb4…ad6e8 and36e40848…1b06; artifacts are NAS-verified.
  `[pcc:unverified]`
- **2026-12-22 MW basis completion:** PR #3388 implements a target-dependent rational short-Weierstrass lift,
  bounded additional rational points, numerical height-pairing proposals, exact global certificates and full
  auxiliary-log RREF. The initial F7 and F67 residual-relation classifications were withdrawn after exact review
  showed negation-closure representatives and duplicate quotient classes. Amendment 06 replaces them with exact
  rational negation/line/conic quotienting and projective residual deduplication; corrected replay counts are
  reported separately. Both original F67 reports stopped at3/52 targets under the300-second cap with one forced
  replayed recovery and zero honest positives, leaving the other49 targets unresolved. Full canonical-height
  intervals, MW descent/saturation and a charged useful-lift construction remain open. `[pcc:unverified]`
- **2026-12-22 corrected quotient replay:** the exact-quotient F7 panel completed all12 targets twice byte-
  identically, retaining15 relations with exactly2 residual classes. Both residuals are target-free at d=3/8;
  the d=10 candidate is known-sum closure. Non-forced recoveries are0 and corrected work is8,640 diagnostic
  operations. Two byte-identical corrected F67 runs each reached5/52 targets before the300-second cap, retained55
  relations entirely explained by negation/lines/conics/known sums, and had zero residual classes and zero
  non-forced recoveries. Their work is6,756 diagnostic operations; the remaining47 targets are unresolved.
  `[pcc:unverified]`
- **2026-12-22 independent review, Amendments 07–08:** repeated `2P+R` tangent lines and degree-three
  multiplicities now enter exact tautology RREF, every modular representative is retained, CM models are refused
  before honest residual admission, and setup-inclusive checks fire inside target work. The complete review-07-v2
  F7 panel has zero residual classes: the two former residuals are tangent closure. It retains10 negation,2
  tangent/line,2 conic and5 known-sum closure, with two forced recoveries and10,565 diagnostic operations. Two
  resource-limited F67 runs stopped at4/52 and3/52 targets with zero residuals and one forced recovery each;
  repeatability is unresolved and48/49 targets remain unevaluated. Exact invocation, elapsed, binary and source
  receipts are retained. `[pcc:unverified]`
- **2026-12-22 Amendment 09:** checkpoints now cover HNF/intersection, fixed-point LLL, exact/modular RREF,
  classification and replay, with setup admission and final invocation checks. Review-09 F7 again has zero
  residuals. Both F67 runs stopped inside d=5 with zero residuals, one forced recovery and exactly one aggregate
  error. Stop operations equal aggregate work:7,047 and7,059, including current target generation. Stop rows have
  explicit resource/complete flags and185/197 partial operations;47 targets remain unevaluated and repeatability is
  unresolved. `[pcc:unverified]`
- **2026-12-22 Amendment 10:** the original failed review-09 MW qualification receipt is preserved. A local
  reproduction confirmed zero-budget admission incorrectly passed exact RREF, so `max_operations=0` is now rejected
  immediately. The new source-bound qualification passes 8/8 MW, 14/14 Xedni, 2/2 Hilbert and 1/1 CLI at
  `51d50de88c`. Affected F7 has zero residuals. Affected F67 runs stop inside d=5 with zero residuals and exact
  stop/aggregate operations7,067 and7,066, one error each and205/204 partial operations;47 targets remain
  unevaluated and repeatability is unresolved. `[pcc:unverified]`
- **2026-12-23 auxiliary-prime Néron degeneration:** PR #3415 constructs an exact order-five example on
  `E/Q:y^2-y=x^3-x^2`, with good reduction at5 and split multiplicative I1 reduction at11. Global rational
  torsion gives the exact homomorphism `[d]P -> 3^d` in `F_11^*`, with inverse, all-pairs, coordinate-only and
  source-replay certificates. This does not remove the present obstruction: target transport scans the global
  section table and the destination is ordinary finite-field DLP, with both charged. For the tested r=13 and
  r=53 source controls, Mazur proves that the required global rational-r-torsion sections do not exist; that
  conclusion is restricted to elliptic curves over Q and does not cover number-field or function-field models.
  The next discriminating requirement is a compatible global construction beyond rational small torsion together
  with a sublinear coordinate-only section selector and a separately charged destination mechanism. Unresolved.
  `[pcc:unverified]`
