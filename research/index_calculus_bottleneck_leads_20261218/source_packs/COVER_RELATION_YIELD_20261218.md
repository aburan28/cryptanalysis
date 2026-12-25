Inventory is from repository HEAD `45d7b069f`. Paths are absolute. Several `research/` and `suite/` reports are tracked at HEAD but absent from this sparse worktree; those were read with `git show`. Empirical outcomes are producer assertions tagged `[pcc:unverified]` unless independent validation is explicitly noted.

## Covers, Prym/complementary components, conorm/norm

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/prime_field_qq_prym_relations_20261212/REPORT.md`
  - Prime-field Prym/gluing falsifier: ambient `#Jac(C)/#E` inflation was `127x–163x` at genus 2. Across `1,847` untwisted and `1,796` twisted deck-norm identities, pushed-forward relations added **zero rank outside the ordinary elliptic relation space**.
  - Direct Prym covers cost `2.82x–5.29x` more field operations per independent relation than direct QQ-Horner. Single-cover lift rates were `46.38%–57.97%`; complementary quadratic twists restored `100%` lift, and two-shift stacks reached `70%–77%`, but still added no new rank.
  - Requiring principality on the cover imposed the parasitic complementary/Prym-annihilation constraint: among `192,192` signed 6-subsets per cell, elliptic-zero sets `1,370 / 1,442 / 1,306` collapsed to actual principal sets `6 / 10 / 2`, measured suppression **`228.3x / 144.2x / 653.0x`**.
  - Genus-3 quartic lines reached rank `0/6`, `7/8`, and `10/10` at the three cells; dual projection rank gain per unknown was `0.000`.
  - Separate QQ solver measurements: `5.40x–14.08x` solve+witness gains over the previous split-graph arm; arity-3 same-sign relation supply increased `1.56x–1.86x`; coordinate-only IC recovered `138/138` and `16/16` targets but remained `5.68x–6.35x` above matched rho in group-step `S`.
  - Invalid records retained: earlier rho references `benchmarks/records/20261213T0744Z-prime-qq-horner-gcd-prym-relations-r1.json` and `...0756Z-...-r2.json` used walks with multi-step negation bounces; `r3` replaced them with balanced-ternary Teske tables.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/gluing_conservation_pure_ic_20261210/REPORT.md`
  - Prime-field Clifford/deck result: pushforward of the hyperelliptic `g¹₂` is tautological, leaving genus-2 gluing smoothness at `Θ((|B|/p)²)` versus native genus-1 `Θ(|B|/p)`.
  - Self-gluing beat twist-gluing by `2.28x–17.68x` trials and `1.94x–14.92x` counted FPM, but native genus-1 `S₃` remained fastest over prime fields.
  - Higher-cover controls: degree-3 Chebyshev–Kuhn covers solved `9/9`; a degree-12 isogeny-cover route solved end-to-end; rational 2-torsion Prym covers produced **`0/224`** odd-order matches.
  - Extension-field measurements were much stronger: quadratic descent at `q=251` gave `216.3x–275.0x` fewer trials, `16.08x–20.26x` fewer FPM, and `21.83x–27.49x` exploratory wall improvement; cubic Ciani descent at `q=43` gave `15.3x–19.9x`, `1.78x–2.30x`, and `2.13x–3.03x`.
  - Narrowness: all timings are exploratory and unsigned; the Pure-IC crate has no matched Pollard-rho arm. Prime-field native `S₃` still wins, and these are small public instances, not production-scale claims.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/bielliptic-quartic/README.md`
  - Bounded norm-projection control: 45 rational quartic points, 79 certified sections, 22 distinct norm images, 11 folded columns, rank 11, and verified target scalar 17.
  - Columns are elliptic norm images, **not a full-Jacobian factor base**; deck-conjugate divisors can differ in the Prym component.
  - Explicitly not a natural-yield or performance benchmark. Full-Jacobian target decomposition, extension fields, larger fields, large-prime recombination, and matched performance remain unimplemented.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/p192-bielliptic-line-sweep/REPORT.md`
  - Fixed P-192 panel: `4,910/10,000` complete sections (`49.1%`), reduced to 3,664 unique full-rank rows. Against the 4,946-column fixed base, **closed rows = 0 and closed rank = 0**; all 7,328 residual columns were private.
  - Horizontal residual completion raised closed rank to 936 but expanded the base to 12,268 columns and left 5,347 active columns; all 936 closed rows had private active columns.
  - Antipodal recurrence added no closed dependency beyond the same 936. Horizontal-fiber-complete base produced 1,648 closed rows/rank but secant-added rank `0`, with rank deficit 3,296.
  - Exact F103 positive control: B=12 gave 14 recombined rows/rank 11; B=20 gave 87 recombinations/rank 19; full matrix rank 55/56 and verified target log 20.
  - Scope is one deterministic schedule. Other line families and large-prime strategies are not ruled out.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/binary_genus2_cover_20261014/REPORT.md`
  - Constructs an explicit separable degree-3 genus-2 cover for both binary `n=83` curves and verifies pullback, explicit image inverse, subgroup injectivity, and scalar relations.
  - This is construction and bounded arithmetic evidence only: no unknown logarithm was recovered and larger Jacobian size does not reduce the elliptic subgroup’s DLP cost.
  - Generic norms, other `b` values, arbitrary cover search, non-hyperelliptic arithmetic, and a faster destination solver remain untested.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/hyperelliptic-cover-infrastructure/README.md`
  - Companion quotient controls: both natural cross-factor compositions are zero, `π₂*π₁* = 0` and `π₁*π₂* = 0`; the second quotient therefore gives no nontrivial subgroup transport.
  - Prime smoke retained four primary candidates and four nested companions; the `GF(5²)` companion backend returned structured `unsupported_non_prime_field_companion_backend`, which is not a nonexistence result.
  - Generic pullback/pushforward across other families, full-Jacobian relation collection, target decomposition, calibrated costs, matched rho, and end-to-end advantage remain unsupported.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/genus3-hecdlp-cover-reduction-20261120/report.md`
  - Smith `(2,2,2)` transfer gives the published genus-3 hyperelliptic `Õ(q^{4/3})` to plane-quartic `Õ(q)` route for eligible instances; modeled rational-kernel rate `18.57381419453889%`.
  - Same-prime-field elliptic ECDLP does **not** benefit: plane-quartic `Õ(p)` is worse than elliptic rho `Õ(p^{1/2})`; a smaller subfield is required.
  - Toy split-line relation slope `0.9990` versus model `1.0`; rho operation slope `0.5128` versus model `0.5`. Seven complete toy hyperelliptic solves crossed rho after 2–6 targets, but this is toy amortization, not single-target evidence.
  - Actual P-224 signed transfer remains blocked: Kummer evaluation at `P` and `-P` collided on all 64 coordinates. User-specific cover/map, NIST-scale benchmark, and full transfer remain open.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/suite/docs/highgenus/evidence/ghs-cover-fq6-20261208/README.md`
  - All 12 toy `F_{p^6}` instances passed cover degree 4, genus 3 hyperelliptic, Weil-restriction order identity, and explicit `F_{p²}`-model `#H(F_{p²})=p²`.
  - Construction cost, dominated by exhaustive `O(p^6)` point counting: `0.15 s` at p=5, `1.41 s` at p=7, `24.6 s` at p=11.
  - Native-engine `Y²=f(t)` Weierstrass reduction and Mumford DLP round-trip are still missing; no cover-and-decomposition speed study was run.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/hyperiso-genus4-transfer/RESEARCH_NOTE.md`
  - Final corrected census found **zero genuine Jacobian quotients**, hyperelliptic or non-hyperelliptic, among 2,295 `(2,2,2,2)` kernels on four genus-4 curves.
  - Earlier claims of one-step transfers and hyperelliptic-walk hits were retracted: Schottky hits were accidental or trivial zeros; inverse-Thomae failed on the supposed positive.
  - Diem plane-quintic line-splitting checks were positive: `0.03507` versus `0.03596` and `0.07218` versus `0.07025`, ratios `0.98` and `1.03`.
  - The non-Jacobian-walk remains heuristic: odd-degree steps, production `F_q`-native start, reconstruction, and concentration assumption A1 are unresolved.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/prime-field-subexponential/cover_lift_limit.md`
  - Complete fibers collapse exactly to the source relation problem; partial fibers pay the complementary/Prym cancellation constraint. Ambient long-sum search needs `(nB)^m ≳ p^{g'}`, not merely `p^g`.
  - Growing-genus lifting therefore does not remove the prime-field exponent. A special Prym-specific inverter remains outside the tested argument.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/chained_genus2_arithmetic_20261124/inputs/crypto5114/ACTUAL_GENUS2_PRYM_PROOF_D.md`
  - Constructs a concrete `F_7` genus-2 curve `Y²=6W⁶+2W⁴+1` with two degree-2 maps and identifies its Jacobian with the actual Prym.
  - Supplies the written geometric bridge and pullback formulas; complete even-degree Mumford arithmetic, pushforward/replay, toy DLP correctness, and priced solve remain unimplemented.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/chained-transfer-reference/reports/prime-norm-independent-unit/REPORT.md`
  - Completed F101 norm/pullback correctness over all 12,317 rational balanced classes, including both `[4]` compositions, public inverse routes, repeated supports, and exceptional fibres.
  - This is map correctness only; no destination solver or computational advantage was established.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/chained-transfer-public-target/reports/norm-assisted-IC-01/REPORT.md`
  - Norm-assisted sampling and original Picard sampling produced identical relation outcomes: 45 correct solves and all 15 FB30 failures preserved.
  - No stage win or price was established because map/setup/admission/verification work is not covered by existing counters.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/chained-transfer-public-target/reports/common-origin-IC-01/REPORT.md`
  - Source-bound and class-input solvers agreed on all 20 outcomes, with 15 correct solves; all factor-base vectors and RNG states matched.
  - This establishes bounded compatibility only, not equal random paths, complete operation coverage, or cost improvement.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/chained-transfer-public-target/reports/new-target-IC-01/REPORT.md`
  - Actual prime-field Jacobian IC succeeded in each of 15 public cases, with three correct settings per case; all 60 attempts were retained.
  - Prepared-model reuse is not cold cost. Source/model setup, maps, input admission, independent verification, and global relation-log extension remain unpriced/open.

## Isogeny transport and quadratic twists

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/benchmarks/20261212-isogeny-pullback-lead-phase1/SUMMARY.md`
  - Horizontal-isogenous pullback failed: baseline/lead `S` ratios were `0.717` and `0.590` at 16 bits, `0.784` and `0.635` at 18 bits.
  - Lead `S/rho`: `14.19–20.09`, versus baseline `10.18–12.75`. Base construction cost `1,600 / 3,276` field multiplications and `80 / 126` inversions.
  - `m=4..9` was unsupported by the plug-in.
  - `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/benchmarks/20261212-isogeny-pullback-lead-phase1/validation/validator_report.json`: independent validator recomputed every headline and found all 36 rows verified. At equal `m=2`, lead/baseline hit-rate ratios were `0.902` and `0.937`; the much larger `m=3` hit-rate changes are not a same-yield comparison.
  - `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/benchmarks/20261212-isogeny-pullback-lead-phase1/README.md`: exhaustive 10-bit control solved `976/976` scalars with both arms; baseline/lead `S` ratio `0.683`, hit rates `0.73` versus `0.69`.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/cm_joint_s4_20261123/TRANSPORTED_RELATION_GATE.md`
  - Injective transport preserves every indexed target/zero relation, multiplicities, coefficient informativeness, support probability, and rank for an unchanged labelled base.
  - Any gain must therefore come from a different base-selection law or cheaper coordinate equations, with construction and evaluation charged.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/cm_joint_s4_20261123/README.md`
  - Repeated source/endpoint/joint S4 panel: summed medians `5.493 ms` source, `5.403 ms` endpoint, `9.715 ms` joint; joint cost `1.77x` source before map setup.
  - Exact three-sum support was `92/1068`; a native independently selected base gave source support `96` and codomain support `92`.
  - P-192 depth-3 confirmation’s all-pairs criterion failed, and an identity-wire control improved more strongly than the horizontal map, so the solver signal was not attributable to isogeny structure.
  - Orbit relation experiments found informative relations, but horizontal and native-scalar orbits were point-identical, yielding no CM-attributable gain.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/cm_joint_s4_20261123/MIXED_EQUAL_YIELD_COST_REPORT.md`
  - At identical exact support `96/1068`, mixed/source CPU ratios were `0.9840–0.9927`, missing the required `≤0.90` component-gain threshold; random controls also failed it.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/p1_smoothness_leads_20261125/RESULTS.md`
  - Exactly shared transported bases give no best-of-`K` relation-probability gain; coordinate-defined bases can differ, but their union determines unknown dimension.
  - Five-arm network: hit union `1,161/10,193`, close to independent-hit counterfactual `0.113396`; strongest single arm improved `2.574x`, but true base union was 104 versus 30 points.
  - Corrected cold target `7001G`: strongest isogenous arm used `803+6=809` membership queries; five-arm network used `6,350+30=6,380`.
  - Native full scan: `9.140 s` versus `82.283 s` solver wall and `5.404 s` versus `47.400 s` CPU, approximately 9x worse for the network before isogeny construction/evaluation and sparse LA were charged.
  - Same-target rho recovered in all 16 runs; the network was already far slower before omitted costs.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/pkm_aux_curve_odd_isogeny_20261123/README.md`
  - Odd isogeny degrees produced constant-factor improvements only: degree 3 gave `1.4–2.5x` wall and `1.3–2.0x` widest-matrix gains; degree 5 gave `3.3–5.7x` and `1.1–2.5x`. Growth rate was unchanged.
  - Frontier at 60 seconds: `|V|≈2^8–2^9.5` at m=2, `2^5` at m=3, `2^3` at m=4; nothing completed at m≥5.
  - Resultant elimination matched enumeration order: linear in `|V|` at m=2 through `2^20`, quadratic at m=3 through `2^10`; all 36 solver systems agreed with enumeration.
  - Not run: m=8,9; phases 2 and 3; lead-sweep gates for degree 5 and mixed 2·3. Timeouts/OOM are censored, not negatives.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/p256_cm_smoothness_20261205/track1_intrinsic_cm_isogeny_smoothness/REPORT.md`
  - Principal CM ideals act as known scalars on rational points and contribute zero independent DLP constraints.
  - Split-base multi-curve dilution averaged `4.694x`; full-base multi-curve samples averaged `1.398x`, consistent with `W/W` cancellation plus coupon tail.
  - All `160/160` toy DLs verified; single-curve Semaev IC remained optimal, with multi-curve operation ratios generally `3.78x–9.88x` for split and `2.61x–15.41x` for full bases.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/examine-twist-trace-20261118/REPORT.md`
  - Quadratic-twist trace projection annihilates the entire original prime-order subgroup, so the smooth rational-twist DLP transfer fails algebraically.
  - Mapped `F_{p²}` arithmetic cost `95,395` versus `14,982` base-field multiplications and `81,431` versus `23,685` additions for the same BSGS calls.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/prime-field-auxiliary-ic/m31-twist-joint/README.md`
  - Same-input twist label prediction was correct only `50.002467%`; filtering by it would lose valid coordinates (`6/17` actual lifts had negative twist label).
  - `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/prime-field-auxiliary-ic/m31-group-order/TwistExtension.md`: the first odd extension carrying any independent twist `N`-torsion has degree `536,876,323`; both directions require `1,073,752,646`, excluding a small-extension independent direction.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/chained-transfer-public-target/norm-point-reuse-01/CT158_TWIST_GROUP_ORDER_REPORT.md`
  - Independently counted original/twist orders `11,092,292` and `11,086,844`, but explicitly distinguishes the counted twist from the actual fixed `nu12` model.
  - No complete transferred ECDLP or cost result; source binding and full solver remained open.
  - `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/chained-transfer-public-target/norm-point-reuse-01/CT160_FIXED_NU12_REPORT.md`: actual source/target orders both `11,086,844`; specific prime-field-to-Weil-restriction Hom group is zero by exhaustive trace check. This closes only that bridge, not other Jacobians or nonhomomorphic methods.

## Factor bases and relation-yield experiments

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/fb-ab-sweep-20261210/README.md`
  - `n=15`: random probes yielded `1,210/2,944 ≈ 41%`; exhaustive produced 2,010 verified relations. Exact decomposable sets were unions of order-30 cosets, with sizes `{0,30,90,120,150,180,210}`.
  - `n=45`: `0/28,800` probes and exactly empty decomposable set across 24 cells; planted control passed `384/384`.
  - `n=51` and `n=57`: exact decomposable sets also empty in all eligible cells.
  - Raw heuristic `F^m/(r m!)` over-predicted even where it expected about eight hits at n=45; actual was zero. The n=131 invariance correction remains untested.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/factorbase-census/appendix-curve-choice.md`
  - Complete constructible ECC2K-130 isogeny-class scope: only `E0` and the 263-descendant floor are reachable; deeper levels are unconstructible and cannot receive the challenge transfer.
  - Full-density adapted-subspace counts matched or fell below random-model predictions; useful dimension is about 10 versus required near 33.
  - Best measured k=4 relation image `I=880` gives natural-hit probability `2^-119.2`; expected hits in 8,608 probes was `1.1×10^-32`.
  - Point-decomposition asymptotics remain explicitly open despite the curve/factor-base search closure.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/prime_field_large_prime_residual_20261214/REPORT.md`
  - One-large-prime harvesting produced `21x,19x,21x` as many verified rows as full-m3 at 16/18/20 bits, and `107x` at `L=100` on the 16-bit rung.
  - Rank gained per charged operation was only **`0.001x–0.104x`** of the full-relation baseline at every rung and window.
  - Two-LP elimination consumed `98–99%` of charged totals; cells censored after `744,45,11` targets at `L=20`.
  - Baseline full-m3 was already `37.1x,83.7x,61.9x` above matched rho; LP arms were another `10x–1000x` worse.
  - Explicitly untested: the baseline-starved narrow-base regime and block-Wiedemann on the peeled 2-core. The measured LP oracle was exact MITM, not Gröbner.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/prime_field_base_relations_20261214/REPORT.md`
  - Exhaustive signed-subset census on 12 split-graph bases found 3,882 identity-summing pairs versus 3,851 expected, ratio **`1.008`**.
  - Only the structured Abel relation was present; near-Abel sizes gave 706 versus 707.3 expected, ratio `0.998`.
  - Abel supplies one free relation out of `2d`, a constant saving only.
  - Label-GAP, window, log-GAP bases, and target-containing tuples were not tested.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/prime_field_m3_pencil_ratchet_20261213/REPORT.md`
  - All-eight m=3 relation yield expanded `3.95x–4.19x` over same-sign m=3, with 100% ground-truth bijection and `2.96x–3.52x` gain over two-variable F4.
  - End-to-end group-step `S` was below matched rho at the three cells, but field operations remained `229.2x`, `12,700.2x`, and `48,901.1x` above rho.
  - `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/prime_field_m4_ratchet_20261214/REPORT.md`: all-16 m=4 expanded unique relations over all-8 m=3 by `1.51x`, `2.79x`, `3.88x`, and `6.17x`; same-sign m=4 beat dense F4 by `204.51x–552.39x`. Field ops remained hundreds to thousands of times above rho.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/prime_field_shifted_m2_qq_20261213/REPORT.md`
  - Shifted-m2 reproduced every relation with zero mismatches and beat the prior PRS arm by `21.6x–257.5x`, but generic MITM lookup was cheaper at every arity, about `62x` cheaper at d=5.
  - End-to-end hybrid remained `37x/101x` above matched rho in field ops; original decision was inconclusive because trial drift exceeded ±25%.
  - `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/prime_field_shifted_m2_trial_drift_20261215/REPORT.md`: 17,280 matched solves attributed the drift to walk schedule and stop rule, not decomposition yield. The earlier PRS-semantics path needed `1.95 / 4.11 / 14.67` fewer trials; final reading is **obstructed by the generic pair table**, not a trial-yield defect.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/prime_field_m4_scaling_20261214/REPORT.md`
  - Pruned arity-4 solver cost about 23 field ops per signed tuple, hence about `23r` per relation; generic pair-table gap widened from `9.6x` at d=3 to `63.1x–66.9x` at d=6.
  - Measured relation yields against `16*C(2d,4)/r` were `0.69–1.38`; at `probe-p16381-d6`, algebraic cost was `470,662` ops/relation versus `7,456` for the generic table.
  - No cell was excluded and all solvers matched exhaustive ground truth.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/homogeneous-fraction/README.md`
  - Subgroup-valid k=2 collector cost median `0.111 s` per independent row in Python; compiled direct controls gave `4.03 ms` at k=2 and `1.237 ms` at k=3.
  - k=3 reached rank eight in eight ordinary targets with zero misses, showing a small-base yield effect, not a homogeneous-solver speedup.
  - All bounded homogeneous candidates timed out before a verified relation; cost per row and promotion gate remain null. n=53/n=83 ordinary-target collectors were not run.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/chained-transfer-public-target/reports/original-relation-character-result-01/REPORT.md`
  - FB30 nullities were `6/10/13` and every candidate disagreed with the independently checked source character; all 180 canonical Picard/source decompositions nevertheless held.
  - Larger FB36/48/64 had nullity 1 and agreed. This is a finite mismatch diagnosis, not proof of causation or a global class-group result.
  - `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/chained-transfer-public-target/original-relation-rank-01/RANK_RESULT_01.md`: exact FB30 ranks/columns/nullities were `24/30/6`, `20/30/10`, and `17/30/13`; all available rows were already training rows, leaving no unused-row separator.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/suite/docs/highgenus/evidence/hec-decomposition-20261204/README.md`
  - Double-large-prime Arm 2 beat the walk at nb42/44: total `0.18x/0.15x`, wall `0.53x/0.55x`; plain decomposition never beat the walk.
  - It did **not** beat the matched rho model: `2.28x` at nb44. Scaling was `1.66` against realized q and `1.57` against literal q, not the targeted `4/3`.
  - One-family, three-seed toy scope. One-large-prime was not run at nb42/44; pilot timeouts there are censored.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/suite/docs/highgenus/evidence/hec-profile-20261208/README.md`
  - Fast factor-base enumeration reduced factor-base products to `0.271` and inversions to `0.0003`, with relation products and group operations identical.
  - Relation stage remained `74–86%` of end-to-end time; the improvement is a constant factor on a `Θ(p log p)` stage, not an exponent or relation-yield change.
  - Order-14 folded arm at nb52 was `0.084` of matched `rhopa` total and `0.056` end-to-end, but only on one special toy family and not a general beat-rho result.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/suite/docs/highgenus/evidence/hec-fq2-20261208/README.md`
  - Same enumeration improvement over `F_{p²}`: factor-base inversions `5.6–23M → 0`, products to about `0.27x`, identical relations and recovered logs.
  - One near-full-order p=197 instance had IC total/rho model `0.873`, improved to `0.844`; this is a single instance against a model, not robust beat-rho evidence.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/suite/docs/highgenus/evidence/fold-genus3-scaling-20261209/fold-relations/README.md`
  - Fold-target reduction cut relation rows by about `1.5x`; external-wall BASELINE/REDUCED ratios were `1.0009,1.0084,1.8126,3.4835` at 18/21/24/27 bits, with all 120 logs verified.
  - `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/suite/docs/highgenus/evidence/fold-genus3-scaling-20261209/README.md`: folding alone did not reproduce end-to-end wall speedup at larger sizes; only the separate relation-target change produced it. Both remain one-family shared-host toy results.

## Explicitly untested or proposal-only classes

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/docs/ic/index-calculus-leads-genus-2-9-20261217/REPORT.md`
  - All 24 genus 2–9 cards are proposals: no curve, subgroup, target, relation collector, or timing experiment was run. Plane quintic/sextic cards additionally require normalization/Picard support before meaningful performance tests.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/prime_field_ic_workstream_synthesis_20261215/REPORT.md`
  - Records remaining open items rather than results: matched-size random-base F4 comparisons, AP-chain connectivity, Graeffe membership growth, order-matched weak-class instruments, and larger fall-degree cells.
  - Its measured synthesis closes presentation-level improvements, base statistics, target schedules, partial relations, lifts, and coordinate instruments **for their stated protocols**, not universally.

- `/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/docs/notes/oq-cover-decomposition-20261208/README.md`
  - Source-linked cost-model collation only; no new engine or experiment. It explicitly warns that toy low slopes and sub-1 rho ratios are driven by near-linear stages, planted subgroup order `N`, and path-dependent rho denominators, not a demonstrated asymptotic advantage.
