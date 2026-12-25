# Independent outcome review — frozen m=3 run (commit `1c94a36…`)

**Reviewer basis.** I worked only from the attached results summary and the eight stage JSON files (A3 ×4, C1 ×4). Not present in what I received, hence unverifiable here: PROTOCOL.md text (gate wording is taken from the JSON `H_A3`/`H_A3_prime` strings and the summary), SEEDS.json, **all B1 stage JSON**, A0/A2/C1.0 outputs, and replay-hash inputs. Nothing was run or browsed. All producer figures remain `[pcc:unverified]` pending independent replay; items below marked "recomputed" are arithmetic/consistency checks on the attached JSON only.

---

## 1. A3 recomputation — arithmetic ACCEPTED

`combined = M + S + 20·I` reproduces on all 12 blocks (e.g., I1s shared 58,746 + 14,548 + 20·258 = 78,454; I1m twist 76,172 + 17,124 + 280 = 93,576). `raw_zeros = degenerate + non_degenerate` holds everywhere. Yields, summed costs, and ratios (recomputed):

| Inst | shared yield / E+twist | shared cost | summed separate | ratio |
|---|---|---:|---:|---|
| I1s | 14 / 6+8 | 78,454 | 12,608+18,161 = 30,769 | 2.54977 → 2.5498 ✓ |
| I2s | 21 / 4+17 | 82,874 | 7,414+30,580 = 37,994 | 2.18124 → 2.1812 ✓ |
| I1m | 2 / 1+1 | 504,920 | 45,440+93,576 = 139,016 | 3.63210 → 3.6321 ✓ |
| I2m | 0 / 0+0 | 503,360 | 65,824+65,824 = 131,648 | 65/17 = 3.82353 → 3.8235 ✓ |

Pure-E and pure-twist non-degenerate counts in the shared arm equal the respective baselines on all four instances (6/8, 4/17, 1/1, 0/0); `mixed_non_degenerate = 0` everywhere.

**Structural finding (recomputed).** Every tuple count is C(n,3): n_E/n_t/n_shared = 17/19/34 (I1s), 14/22/34 (I2s), 30/38/66 (I1m), 34/34/66 (I2m) — so **n_shared = n_E + n_t − 2 on all four instances**. Base evaluation cost is exactly 9M + 2S = 11 units per tuple (I2m, no zeros: 53,856/5,984 = 9; 11,968/5,984 = 2). Zero-handling work in the shared arm equals the *sum* of the two baselines on every instance (I1s: inversions 258 = 104+154; excess M 4,890 = 2,008+2,882; I2s: 14 inversions per raw zero in all three blocks; I1m: 496 = 2·248 excess M). Therefore

> shared − summed = 11 · [C(n_E+n_t−2,3) − C(n_E,3) − C(n_t,3)] **exactly**: 47,685 / 44,880 / 365,904 / 371,712.

The entire cost excess is the base evaluation cost of the mixed tuples (4,335 / 4,080 / 33,264 / 33,792 per instance), none of which yielded a non-degenerate zero. The ratio is a deterministic function of factor-base sizes, not of anything discovered about the curves.

---

## 2. Are H_A3 and H_A3′ validly killed?

**Gate-level.** Both per-instance JSONs correctly report INCONCLUSIVE; panel aggregation exists only in the summary (no panel JSON attached). Taking the gates as stated in the JSON strings: H_A3 requires set equality on 4/4 — satisfied; H_A3′ requires ≥3/4 — satisfied on 4/4 by raw cost.

**Substantive problems — REVISE the claims:**

1. **H_A3 set equality is guaranteed by the enumerator design, not tested by it.** Shared-V = V_E ∪ V_t with 2 overlapping elements, so the pure-E 3-subsets of shared-V are *exactly* the V_E 3-subsets evaluated by the rational baseline. Identical tuples under the same polynomial must give identical zeros; `target_pure_e_set_equal=true` is an implementation-consistency check. It is also theoretically expected: for a quadratic twist, applying Frobenius to a mixed relation ±P₁±P₂±Q = O with all x ∈ F_p forces 2Q = O, so `mixed_non_degenerate = 0` is predicted. The summary's "KILLED" should not read as an empirical discovery.
2. **Thin substantive base.** I2m contributes ∅ = ∅ (vacuous), I1m a singleton set. The kill rests substantively on 10 pure-E relations (I1s: 6, I2s: 4). The summary's own evidence-boundary rule ("zero-row cells are not promoted") is violated in spirit by counting I2m toward the 4/4 gate without annotation.
3. **Scope mismatch.** The field is named `target_pure_e_set_equal`, but the A3 payload contains only homogeneous (`target_id: null`) enumeration. No target-inclusive shared-x enumeration is reported. The C1 tables show that target-inclusive mixed zeros do exist (I2s: 50 non-degenerate `mixed-T` zeros; `mixed-decomposable` zeros on all instances), so the homogeneous-only scope is material. Either rename the field or supply target-case A3 data; state the kill as "homogeneous form."
4. **Set vs. count.** The JSON exposes counts only; set identity (same tuples) must be checked by tuple identity in replay.
5. **H_A3′ metric double-counts inversions.** The summary states "M/S already include inversion exponentiation work" and then adds 20·I. Per-zero data confirm Fermat inversion is embedded (I2s: 140 S / 14 I = 10 S per inversion; I1m: 252/14 = 18). Direction of the kill is robust; magnitudes are not. Recomputed with M+S only: **2.8620 / 2.4480 / 3.6427 / 3.8235**. Report one convention.
6. **Yield accounting credits twist relations to the shared arm.** If the target quantity is E-relations, the E-only view is shared cost vs. rational baseline for equal pure-E yield: 78,454/12,608 = 6.22×, 82,874/7,414 = 11.18×, 504,920/45,440 = 11.11×, I2m undefined. Kill is stronger, but the summary should say which yield it means.
7. **Cost-per-relation is undefined on I2m** (0/0 both arms). H_A3′ passes 3/4 on cost-per-relation, 4/4 on raw cost; say so.

**Disposition:** H_A3 — REVISE wording (gate met; structurally guaranteed; homogeneous-only; 2/4 instances ≤1 relation). H_A3′ — REVISE wording and metric (gate met; excess cost = 11 × mixed-tuple count by identity; drop or justify the 20·I term).

---

## 3. C1 recomputation — ACCEPTED with reporting revisions

Sums of `by_class` reproduce every `checked`/`singular` figure: I1s 5,780/1,248; I2s 3,520/1,362; I1m 1,844/832; I2m 2,088/512; totals 13,232/3,954 ✓. Homogeneous class counts match A3 baseline `raw_zeros` (8+11, 5+20, 1+1, none) ✓ — correctly drawn from baselines, not the shared arm (no double count).

**Stratum structure (recomputed, pooled across instances):**

| Stratum | zeros | singular |
|---|---:|---:|
| non-degenerate pure-E (target) | 7,503 | **0** |
| homogeneous pure-E / pure-twist | 46 | 0 |
| degenerate pure-E (target) | 3,426 | 1,697 |
| mixed (decomposable + mixed-T) | 2,257 | **2,257** |

Singularity is fully determined by stratum label except in "degenerate pure-E." Consequences:

- The classifier's **sensitivity on the ECDLP-relevant stratum (non-degenerate pure-E) is untested** — there are no positives to detect. The summary should state this.
- "Agreement after exact derivative recheck: 100%" with `persistent_disagreements_after_exact_derivative_recheck: []` implies a recheck procedure that may have resolved initial disagreements. **Pre-recheck disagreement counts are not reported.** If any were nonzero, the headline must be the pre-recheck accuracy; if zero, say "0 initial disagreements."
- Criterion `r>=2 or |J|>=2` is undefined in the artifacts. If |J| counts vanishing partials, |J| ≥ 2 is weaker than the hypersurface singularity condition (all partials vanish) for three variables. "Singular" here is then a classifier-specific label and the 3,954 figure is not comparable to the standard notion. Define J.
- The all-singular mixed stratum and the identical planted/random-matched counts (below) suggest much of the "singular" mass is structural; the C-2′ result should be presented as self-consistency on frozen tables — which the summary does — plus the caveats above.

**Disposition:** C1 supports only the implemented C-2′ classifier's internal consistency — ACCEPT that limited claim; REVISE to add pre-recheck counts, J definition, and the zero-positive caveat.

---

## 4. B1 / planted controls — CANNOT VERIFY; inconsistencies to resolve

No B1 JSON was attached; the 256/256, 59/64, 62/64, 27/64, 325/1024, 324/1024, 481/1024, 495/1024 figures are unchecked. From what is visible:

1. **Apparent contradiction:** "256/256 planted decompositions recovered" vs. "Planted decomposable 59/64 (I1m), 62/64 (I2m)." A recovered planted decomposition *is* a decomposition unless "decomposable" is defined to exclude degenerate/2-torsion/repeated-x tuples, in which case 5+2 planted tuples were degenerate and the control is weaker than stated. State the definition and reconcile.
2. **Identical random-matched counts across instances** (27/64 on both I1m and I2m) — coincidence or shared RNG path; check.
3. **Class-coupled degenerate structure in C1:** planted and random-matched have *identical* `mixed-decomposable` and identical singular-degenerate-pure-E counts on all four instances (187/165, 260/156, 216/168, 96/96), while their non-degenerate pure-E counts differ (e.g., 86 vs 31). Per-target rates of degenerate/mixed zeros are ~100× higher for planted/random-matched (64 targets) than for random/arbitrary-x (1,024 targets; I1m arbitrary-x has zero mixed zeros). Degenerate zero sets should depend on the target (e.g., tuples with x = x_T require P_a ± P_b = ±2T). Either the enumeration domain differs by class (e.g., x_T or planted x's inserted for planted/matched only), or "matched" couples the targets so tightly that the B4 planted-vs-matched comparison is confounded, or there is a cache/attribution bug. Any of these invalidates cross-class decomposability comparisons until explained.
4. **Oracle fix ambiguity:** "includes the target and both signs" — for m=3 a decomposition T = ±P₁±P₂±P₃ has four relative sign patterns. Confirm the oracle covers all (or is x-only via S₄) rather than only R = ±T for a fixed internal sign.
5. Small-instance "64/64 decomposable" carries no yield information (factor base covers the group); summary already says so — ACCEPT.

**Disposition:** B1 — REVISE: supply stage JSON, reconcile item 1, explain items 2–3, document item 4. The "correctness control, not natural-yield evidence" framing is appropriate and not overclaimed, conditional on item 1.

---

## 5. Blocked stages — framing largely ACCEPTED

Overall status BLOCKED, no end-to-end/asymptotic/usefulness claims, H_C unresolved, B4/B5 not run — all correctly stated. Minor fixes:

- "A2 passed" (Evidence boundary) vs. "A2.0 unimplemented" (Status): clarify the nomenclature.
- A0, A2, C1.0 are listed as passed but no artifacts were attached; mark "artifact not in review bundle."
- The two preregistered kills are the only hypothesis-level conclusions; with the Section 2 caveats they are enumeration-accounting identities, and the summary's "bounded enumeration-accounting result" sentence should be moved into the headline rather than left as a trailing qualifier.

---

## 6. Additional implementation/accounting observations

1. **Constant overlap of 2 between V_E and V_t x-sets on all four instances.** For an elliptic curve, x-values on both E and twist are roots of f(x) (0, 1, or 3 of them); an overlap of exactly 2 on every instance means either a restricted factor base, two sentinel elements counted in both baselines but once in shared-V, or a bug. Replay should dump the three x-sets and verify the overlap elements and their degenerate handling.
2. **Per-zero inversion counts vary oddly:** I1s rational 104/8 = 13.0 per raw zero, twist 154/11 = 14.0, I2s all blocks exactly 14.0. Not wrong, but document what triggers the 14th inversion.
3. **Class labels embed Rust `Debug` output** (`Some("mixed-decomposable")`, `None`, `multi-x0/false` in every row). Replace with stable enum strings; `multi-x0` is constant-false in all 13,232 rows and should be reported as such or dropped.
4. **Additions/subtractions/negations** are excluded from the metric (acceptable) but field-size differs between small (~10-bit, from 10 S/inversion) and medium (~18–19-bit) instances; the summary never states p for any instance.

---

## 7. Dispositions and exact corrections

| Item | Disposition |
|---|---|
| A3 arithmetic (counts, costs, ratios) | **ACCEPT** |
| H_A3 "KILLED" | **REVISE** |
| H_A3′ "KILLED" | **REVISE** |
| C1 totals and "supports C-2′ only" | **ACCEPT** totals; **REVISE** reporting |
| B1 figures and planted control | **UNVERIFIABLE → REVISE** (supply artifacts; reconcile) |
| Blocked-stage framing | **ACCEPT** with two wording fixes |
| Overall | **REVISE** (not reject); status BLOCKED stands |

**Exact corrections to the summary:**

1. Replace "Thus **H_A3 is KILLED for this frozen panel**: shared-x enumeration supplied no additional E-only relation" with: "H_A3 (homogeneous form) meets its preregistered 4/4 set-equality gate. Note: I2m contributes ∅ = ∅ and I1m a singleton; the pure-E tuple set of shared-V is identical to the V_E tuple set by construction, so equality is implied by the enumerator design and is consistent with the Frobenius constraint on quadratic twists. No target-inclusive shared-x enumeration was run."
2. Replace "the shared cost is greater on at least three of four instances" with: "greater on 4/4 (cost-per-relation defined on 3/4; I2m yielded 0/0). shared − summed = 11·[C(n_E+n_t−2,3) − C(n_E,3) − C(n_t,3)] exactly (47,685 / 44,880 / 365,904 / 371,712); zero-handling cost is identical in both arms."
3. Replace the metric sentence with one convention. If M/S embed Fermat inversion, report M+S: ratios 2.8620 / 2.4480 / 3.6427 / 3.8235. Otherwise strip exponentiation from M/S before adding 20·I.
4. Rename `target_pure_e_set_equal` → `homogeneous_pure_e_set_equal` or add the target-case block; change count comparison to tuple-set comparison.
5. C1 table: add columns "pre-recheck disagreements" and "non-degenerate pure-E singular (0 / 7,503)"; add the definition of r and |J| and a sentence: "No singular case occurs in the non-degenerate pure-E stratum; sensitivity there is untested."
6. B1 table: add the operative definition of "decomposable" and reconcile 256/256 with 59/64 and 62/64; footnote the identical 27/64; attach B1 JSON.
7. Add to Evidence boundary: "Degenerate/mixed zero counts are identical for planted and random-matched targets on all instances and ~100× higher per target than for random/arbitrary-x; the enumeration domain per class must be verified `[pcc:unverified]` before any cross-class rate comparison (B4)."
8. Fix "A2 passed" vs "A2.0 unimplemented"; mark A0/A2/C1.0 as "artifacts not in bundle."

**Replay checklist for the independent run:** dump x-sets and verify the 2-element overlap; confirm tuple-level identity of pure-E zero sets; recompute C1 pre-recheck disagreements; verify oracle sign completeness on `[0,8,31,114]` and three random planted targets; dump per-target zero lists for two planted/random-matched pairs per instance.
