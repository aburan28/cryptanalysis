# Index-calculus research leads for genera 2–9

17 December 2026. Proposal-only follow-up to the [published-results review](../literature-genus-2-9-20261217/REPORT.md). [Illustrated PDF](REPORT.pdf).

## Question and outcome

Which distinct index-calculus mechanisms merit a controlled screen for the degree-zero class group of a curve of each fixed genus 2 through 9? This report supplies **three separate, testable leads per genus (24 total)**. Every card is a proposed experiment; no attack cost or literature novelty is claimed. No curve, subgroup, target, relation collector, or timing experiment was run for this report. The listed model families are candidate strata; a condition on a plane model is never inferred from the genus alone.

The companion review records the published general expected-time bound Õ(q^(2−2/g)) [D11] and the conditional degree-d plane-model bound Õ(q^(2−2/(d−2))) [D12]. It also records the unconditional Õ(q) result for non-hyperelliptic genus 3 [D12]. Those bounds give the comparison context, not an expected outcome for any card here. The repository already has hyperelliptic and trigonal collectors, a general plane-quartic path, one- and two-large-prime handling, automorphism folding, and sparse linear algebra [HCLI]. A lead below must lower total cost against a precisely named incumbent on the **same** curve and subgroup to count as a measured advance.

![Map of the 24 proposed leads by genus and the part of the index-calculus pipeline they would change. Every box is a proposal, without a measured cost claim.](lead-map.svg)

The [editable diagram source](lead-map.py) renders the [vector image](lead-map.svg) and [print image](lead-map.pdf). The three lanes are model geometry (M), relation collection (R), and rank or cost (C). They organize different tests; the boxes do not imply that all three leads can be combined on a single curve.

## Common admission and measurement rule

For each proposed experiment, freeze a public, toy, or synthetic curve equation and field, its independently checked Jacobian and prime-subgroup order, generator and target, the exact incumbent configuration, seeds, and a paired A/B protocol **before** observing the new arm. Check the model assumptions first: smooth normalization, rational point or divisor base, permitted characteristic, suitable plane degree, and any split-line, reflexivity, or automorphism-scalar condition. A singular plane equation is only a presentation; its Jacobian is that of the smooth normalization. The displayed cubic Kummer models y³ = f(x) require characteristic different from 3. For superelliptic examples, verify genus and the stated gcd condition rather than inferring either from the display equation.

Replay every relation as a divisor-class identity, verify each recovered logarithm by scalar multiplication, and measure independent rank gained per charged relation work. Charge model conversion, base construction, precomputation, relation generation, large-prime graph processing, sparse or dense linear algebra, and target descent in the cold pipeline. Report online cost separately only when setup is truly reusable. Include a same-instance matched rho and an A/A control, as required by the lab baseline [HCLI, BASE]. A higher smoothness rate, smaller matrix, or cheaper isolated step is a stage observation until the complete solve costs less. Each card names its cheapest falsifying test; a full performance run would require its own frozen protocol and independent evidence under the repository rules.

## Genus 2

### G2-M — Kummer-level rejection before divisor reconstruction

**Eligibility and mechanism.** On a hyperelliptic genus-2 Jacobian with a rational base divisor, use its Kummer quotient only as a cheap *rejection* filter for a proposed relation. Reconstruct the signed divisor and replay the relation for every survivor. Smoothness of a reduced divisor's support may be visible from sign-invariant x-data, but the Kummer class by itself does not give the signed group relation [G00, HCLI].

**First test and failure signal.** Exhaust all classes on a small public control curve. Compare the filter with full signed smoothness, requiring zero rejected true relations; count its field operations and reconstruction calls. Then compare end-to-end cold cost with the current genus-2 collector. Any false negative or a filter cost above the saved reconstruction cost closes this form of the lead. **Defensive use:** a concrete genus-2 estimate should include a cheaper screened collector only if this correctness and cost gate passes.

### G2-R — Bounded degree-two large-prime pool

**Eligibility and mechanism.** Keep rational places as the main factor base, but admit a capped pool of degree-two places as large primes in genus-2 reduced-divisor relations. Using every degree-two place as a full base would create too many columns; the proposal is to trade a controlled partial-relation graph for more usable trials [GTTD07, N07, HCLI].

**First test and failure signal.** Freeze the same walk and rational base for no pool, one-large-prime, and capped two-large-prime arms. Count full and partial relations, cycle yield, independent rank, graph memory, and final matrix fill. Reject the proposed pool if its rank per charged operation or cold solve loses to the incumbent, even if raw partial-relation yield rises. **Defensive use:** price both relation yield and elimination fill at the candidate field size.

### G2-C — Rank-aware involution folding

**Eligibility and mechanism.** The hyperelliptic involution pairs place columns with opposite subgroup logarithms after its scalar action is confirmed. The current engine can fold these columns but leaves folding off automatically for walk relations because the dense core can dominate [HCLI]. Test whether targeting independent rank rather than a fixed relation count makes folding worthwhile specifically in genus 2.

**First test and failure signal.** Replay identical walks under folded and unfolded encodings, verify the involution's scalar action and all transformed rows, then compare live columns, rank deficit, fill, memory, and cold solve. If the dense core or extra collection erases the column reduction, retain the unfolded baseline. **Defensive use:** do not equate a twofold column reduction with a twofold attack-cost gain.

## Genus 3

### G3-M — Batched general-quartic line intersections

**Eligibility and mechanism.** Every smooth non-hyperelliptic genus-3 curve has its canonical plane-quartic model [D12]. The engine already handles general quartics without a rational hyperflex [HCLI]. Batch line/intersection calculations for many pairs of rational factor-base points while retaining the hyperplane-class column and canonical Picard arithmetic.

**First test and failure signal.** On the *same* quartics, compare existing line enumeration with batched evaluation, including table build and memory. Verify each four-point intersection and row independently. Discard the batch if savings per line fail to offset setup over the frozen number of targets. **Defensive use:** include the published plane-quartic branch in genus-3 estimates regardless of this engineering outcome.

### G3-R — Hyperelliptic two-large-prime rank screen

**Eligibility and mechanism.** For a hyperelliptic genus-3 curve, test whether a reduced rational base plus two large primes raises independent relation rank per charged operation after graph elimination, using the existing large-prime machinery [GTTD07, N07, HCLI]. This is a different curve stratum from G3-M; no quartic theorem is transferred to it.

**First test and failure signal.** Freeze the same target and walks under full-base, one-large-prime, and two-large-prime configurations. Compare cost per independent row after singleton removal, graph cycles, and matrix fill. A raw yield increase without a cold-cost reduction is a negative result. **Defensive use:** cost the hyperelliptic and non-hyperelliptic branches separately.

### G3-C — Picard orbit folding at the rank threshold

**Eligibility and mechanism.** On a Picard quartic with a rational cubic automorphism acting as a scalar on the chosen prime subgroup, orbit columns can be folded [HCLI]. Test a rank-triggered relation target and sparse solver switch against the current fixed target and solver choice; do not assume the automorphism acts as a scalar on every subgroup.

**First test and failure signal.** Pair the arms on one certified Picard subgroup and count independent rank, dense-core size, LA work, and cold total. Include a non-scalar-action control that must decline folding. If extra rows or fill remove the gain, keep the current strategy. **Defensive use:** treat special automorphisms as a curve-specific cost input, not a property of all genus-3 curves.

## Genus 4

### G4-M — Split-quadric ruling as a relation template

**Eligibility and mechanism.** Restrict to a non-hyperelliptic genus-4 canonical curve presented as a quadric–cubic intersection whose quadric has a split ruling confirmed over the base field. Each ruling supplies a degree-three map. Search auxiliary sections that combine ruling fibers with moving divisors to create nontrivial class-group relations; differences of fibers alone are principal and carry no new rank.

**First test and failure signal.** Verify the map degree and divisor identities, then compare the span and cost of mixed-section relations with the genus-4 walk. Reject a family whose rows are all dependencies, even if it yields many split fibers. **Defensive use:** check the actual quadric and field before assigning any benefit to gonality.

### G4-R — Two-node plane-quintic line collector

**Eligibility and mechanism.** A degree-five plane model has arithmetic genus six; an ordinary two-node model has normalization genus four. For a candidate with such a certified birational model, test line relations on the normalization, keeping branch preimages and hyperplane terms explicit. The Õ(q^(4/3)) theorem applies only after its split-line or reflexivity hypothesis is checked [D12].

**First test and failure signal.** Verify normalization genus, node branches, line-divisor pullbacks, and theorem conditions. Compare valid independent rows per line and cold cost with [D11]'s general route. A model conversion that cannot be certified, or a line family whose rows lack rank, closes the card. **Defensive use:** include the plane bound only for certified eligible models.

### G4-C — Mixed-degree base versus matrix growth

**Eligibility and mechanism.** On a hyperelliptic genus-4 curve, compare a rational-place base with a small, declared set of degree-two places. The question is whether reduced-divisor smoothness gain exceeds the extra columns and sparse fill [G00, HCLI].

**First test and failure signal.** Hold curve, subgroup, walk, and seed streams fixed; count accepted rows by place-degree profile and independent rank, then solve both matrices at equal rank. Reject the mixed base if the total cold cost rises. **Defensive use:** record the chosen degree cutoff and memory, not just a smoothness probability.

## Genus 5

### G5-M — One-node plane-quintic presentation

**Eligibility and mechanism.** A degree-five model with one ordinary node can normalize to genus five. On a curve where that model and its rational branch data are certified, compare line relations with the existing genus-5 collector. Diem's degree-five bound is conditional on the plane-model theorem's explicit hypotheses [D12].

**First test and failure signal.** Check the birational maps and pulled-back line divisors on small public fixtures, then measure valid relation rank per trial and the full matrix. A failed model condition or lost rank at the node disqualifies the plane arm. **Defensive use:** test the presentation and theorem hypotheses before using the exponent 4/3.

### G5-R — Trigonal interpolation schedule

**Eligibility and mechanism.** The high-genus engine already supports genus-5 trigonal curves of the form y³ = f₁f₂² and interpolated line relations [HCLI, HRES]. Compare line degrees and choices of factor-base places to maximize *independent* relation yield per charged interpolation and residual-factorization cost.

**First test and failure signal.** On one frozen trigonal curve, enumerate only feasible schedules under the engine's residual-degree formula and compare them with its current automatic choice and a walk control. Replay each row, count duplicates and rank, and reject a schedule that buys smoothness only by increasing line cost or matrix size. **Defensive use:** model-specific line geometry can change constants but is not a universal genus-5 bound.

### G5-C — Large-prime cap from marginal rank

**Eligibility and mechanism.** For a genus-5 hyperelliptic base with degree-two places, tune the one- and two-large-prime cap by the marginal independent rank after graph and matrix elimination, rather than by partial-relation count [GTTD07, HCLI].

**First test and failure signal.** Predeclare several caps and price collection, singleton removal, graph cycles, sparse fill, and descent on the same subgroup. Stop at the first cap where extra partial relations fail to lower cold cost; preserve all arms, including losses. **Defensive use:** a high partial yield alone must not lower an attack-cost estimate.

## Genus 6

### G6-M — Smooth plane-quintic collector

**Eligibility and mechanism.** A smooth plane quintic has genus six. For certified smooth quintics, implement and compare line-divisor relations on the plane model, preserving the hyperplane-class bookkeeping used for quartics [D12, HCLI]. A suitable split line or reflexivity condition is still needed to invoke [D12]'s exponent 4/3.

**First test and failure signal.** Validate smoothness and line intersection multiplicities, replay each row in Picard⁰, and compare rank and full cost with the generic genus-6 route. If the chosen model lacks the theorem condition, report only the experiment's observed cost. **Defensive use:** genus six alone does not certify the plane bound.

### G6-R — One-point cubic-cover line degree

**Eligibility and mechanism.** For a smooth one-point model y³ = f₇(x) with squarefree degree-seven f and gcd(3,7)=1, the genus is six [HCLI]. The engine's residual-degree formula gives degree four at interpolation parameter ℓ=2; compare this line family with ℓ=1, ℓ=3, and the walk.

**First test and failure signal.** Verify the one-point model and actual residual degrees, then count the available lines, split rates, duplicates, independent rank, and charged factorization work. Reject ℓ=2 if its smaller residual does not lower complete cost. **Defensive use:** the model's pole orders matter alongside genus.

### G6-C — Cubic-automorphism folding after rank

**Eligibility and mechanism.** On the same y³ = f₇ family when ζ₃ lies in the field and its automorphism acts as a confirmed scalar on the prime subgroup, fold orbits only after checking rank impact [HCLI]. This tests a matrix/collection tradeoff distinct from G6-R's line-degree choice.

**First test and failure signal.** Keep the line schedule fixed, compare folded and unfolded rows and full solve, and include an ineligible-subgroup control that must refuse the fold. A smaller column count with worse dense fill or extra collection is a loss. **Defensive use:** orbit compression is conditional on field and subgroup action.

## Genus 7

### G7-M — Three-node sextic pencil portfolio

**Eligibility and mechanism.** An ordinary three-node plane sextic has normalization genus seven. On a certified model, compare the three line pencils through its nodes, each with explicit branch pullback, with generic lines and the genus-7 walk. These pencils are finite families over F_q; their rank and capacity are open questions, not inferred from intersection degree.

**First test and failure signal.** Verify all three nodes and the normalization; replay lines through each node and their union, recording duplicate classes and independent rank before costing. Stop if the node pencils saturate below required rank or model conversion dominates. **Defensive use:** apply [D12]'s degree-six bound only after its separate theorem conditions hold.

### G7-R — Degree-eight cubic-cover line schedule

**Eligibility and mechanism.** A smooth one-point y³ = f₈(x) with gcd(3,8)=1 has genus seven [HCLI]. The engine formula gives residual degree five for ℓ=2 and ℓ=3. Test which schedule supplies more *distinct independent* lines per cost; equal residual degree does not imply equal family size or interpolation cost.

**First test and failure signal.** Freeze one curve and compare ℓ=2, ℓ=3, and walk arms with equal-rank stopping. Count duplicate lines, factorization work, matrix fill, and cold total. Reject either schedule if its extra family size costs more than the useful rank it adds. **Defensive use:** cost the chosen schedule, not the residual degree alone.

### G7-C — Degree-three places and sparse-core threshold

**Eligibility and mechanism.** On a genus-7 hyperelliptic curve, include degree-three places only when the degree-one/two base produces too few smooth reduced divisors. Test whether the resulting base and sparse solver reduce total work [HRES, HCLI].

**First test and failure signal.** Pair cutoffs B=2 and B=3 on the same curve and target; report smoothness, columns, independent rank, Wiedemann or dense-core work, memory, and descent. A higher smoothness rate with a larger cold solve is negative. **Defensive use:** high-genus field size and place-degree distribution must enter concrete estimates.

## Genus 8

### G8-M — Two-node sextic pencil union

**Eligibility and mechanism.** An ordinary two-node plane sextic has normalization genus eight. Compare each node's line pencil and their union with generic sextic lines, using checked branch pullbacks. A single line through both nodes is only one relation and cannot be treated as a scalable collector.

**First test and failure signal.** Verify genus, branches, and row identities, then count independent rank and line-family exhaustion for each arm. Discard the union if its apparent yield is mostly duplicate rows or conversion overhead. **Defensive use:** a degree-six model and [D12]'s split-line/reflexivity condition require separate checks.

### G8-R — Exact staged smoothness rejection

**Eligibility and mechanism.** For a genus-8 hyperelliptic walk, test a staged norm-factorization screen that rejects a degree-eight norm once a factor exceeding the declared place-degree bound is certified. It must accept exactly the same relations as the full factorization path [HCLI].

**First test and failure signal.** Exhaust small-field norms to check zero false rejections and identical accepted rows, then compare field operations and wall time per trial at frozen B. If staging overhead or the survivor fraction removes the saving, keep the existing factorizer. **Defensive use:** only an end-to-end priced filter changes a concrete estimate.

### G8-C — Frobenius-orbit columns over a proper subfield

**Eligibility and mechanism.** Restrict to a genus-8 curve defined over F_p but attacked over F_(p²). Test whether p-Frobenius-related factor-base places can be represented by orbit columns **only when** the subgroup action is shown to be scalar and the target relation remains valid. The engine already checks analogous scalar actions for geometric automorphisms [HCLI].

**First test and failure signal.** Verify the actual Frobenius map, its order and scalar action on the chosen subgroup, replay every folded row, and compare rank, LA, and full setup/descent with unfolded columns. Any unsupported scalar action or rank loss ends the fold. **Defensive use:** a subfield equation is a structural warning, not an automatic cost reduction.

## Genus 9

### G9-M — One-node sextic pencil capacity

**Eligibility and mechanism.** An ordinary one-node plane sextic has normalization genus nine. Test its one node-centered line pencil as a relation source and supplement it with generic lines after the finite pencil saturates. Track branch preimages explicitly; the possible degree-six Õ(q^(3/2)) bound still needs [D12]'s theorem conditions.

**First test and failure signal.** Certify normalization and divisor pullbacks; measure independent rank from the pencil alone and after generic-line supplementation, including conversion cost. Reject the node route if it exhausts before useful rank or does not lower the cold total. **Defensive use:** one node gives less pencil diversity than the genus-7 and genus-8 cases.

### G9-R — Degree-ten cubic-cover residual minimum

**Eligibility and mechanism.** For a smooth one-point y³ = f₁₀(x) with squarefree degree-ten f and gcd(3,10)=1, the genus is nine [HCLI]. The engine formula gives residual degree six at ℓ=3, compared with degree seven at ℓ=2 or ℓ=4. Test whether this local minimum raises independent relation yield after line construction is charged.

**First test and failure signal.** Compare the three ℓ values and a walk on the same public curve and subgroup; verify every row and measure family size, duplicates, factorization, rank, and full cost. Reject ℓ=3 if its interpolation and matrix costs exceed its splitting benefit. **Defensive use:** the smaller residual is only a candidate advantage.

### G9-C — Measured cutoff versus the proxy selector

**Eligibility and mechanism.** On a genus-9 hyperelliptic model, the engine selects place-degree bound B using predicted trials plus a proxy for sparse LA [HCLI]. Test whether a calibration from actual rank and solver work selects a better B among feasible B=1…4 on one frozen family. This is a selector study, not a new smoothness theorem.

**First test and failure signal.** Predeclare the panel and selection rule, use one training set and held-out curves/targets, and compare the selected B with the current automatic choice on cold cost. Include failed or infeasible cells and memory. A selector that wins only on its training curves is rejected. **Defensive use:** factor-base cutoff and LA cost must be priced together.

## Prior art, limits, and next step

These leads intentionally build on published hyperelliptic, large-prime, and plane-curve index calculus [G00, GTTD07, N07, D11, D12] and on the current implementation [HCLI, HRES]. They do not claim that any underlying idea is new. The most direct first implementation choices are G3-M (existing general-quartic backend), G6-R and G9-R (existing one-point line machinery), and G8-R (an exact filter on an existing walk). Plane quintic and sextic cards require new normalization/Picard model support before a performance experiment can be meaningful. Every lead remains open until its card's correctness, rank, and cost tests run.

The shared research-kb CLI and MCP catalog were not available in this workspace. The ECDLP lead atlas directory listing in isogeny-labs/crypto-autoresearcher was checked on 17 December 2026, but its record bodies returned VLT1 encrypted content here; their dispositions could not be read. The repository source files [HCLI, HRES, BASE] and [the published-results review](../literature-genus-2-9-20261217/REPORT.md) were read at base revision bd892afd98c68bc4eeecab4a48a323b2e7761ef8. The prior-art screen is therefore incomplete; atlas absence or unreadability is not evidence of originality. Full text of [D12] was checked in the earlier review; [D11] and [GTTD07] were checked there through publisher abstracts, while several older citations had bibliographic checks only.

No new benchmark row, curve edge, or measured cost is added. The [IC baseline figure](../BASELINES.md), [higher-genus results](../../../suite/docs/highgenus/RESULTS.md), and their underlying graphs were checked for relevance and left unchanged because the cards contain proposals only.

## Sources

- **BASE**. [Index-calculus baselines](../BASELINES.md), repository source and cost convention, base revision above.
- **HCLI**. [Hyperelliptic and plane-quartic CLI guide](../../../suite/docs/highgenus/IC_HEC_CLI.md), model support, relation formula, large primes, folding, and cost fields, base revision above.
- **HRES**. [Higher-genus results](../../../suite/docs/highgenus/RESULTS.md), scoped laboratory examples and limitations, base revision above.
- **G00**. P. Gaudry, “An Algorithm for Solving the Discrete Log Problem on Hyperelliptic Curves,” EUROCRYPT 2000. [DOI](https://doi.org/10.1007/3-540-45539-6_2).
- **GTTD07**. P. Gaudry, E. Thomé, N. Thériault, and C. Diem, “A double large prime variation for small genus hyperelliptic index calculus,” Mathematics of Computation 76 (2007). [DOI](https://doi.org/10.1090/S0025-5718-06-01900-4).
- **N07**. K. Nagao, “Index calculus attack for Jacobian of hyperelliptic curves of small genus using two large primes,” Japan Journal of Industrial and Applied Mathematics 24 (2007). [DOI](https://doi.org/10.1007/BF03167541).
- **D11**. C. Diem, “On the discrete logarithm problem in class groups of curves,” Mathematics of Computation 80 (2011). [DOI](https://doi.org/10.1090/S0025-5718-2010-02281-1).
- **D12**. C. Diem, “On the discrete logarithm problem for plane curves,” Journal de Théorie des Nombres de Bordeaux 24 (2012). [DOI](https://doi.org/10.5802/JTNB.815); [full text](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.815.pdf).

Run [build.sh](build.sh) from this directory to regenerate the diagram and PDF. The checked build used Python 3, Matplotlib 3.10.8, Pandoc 3.1.11.1, and XeLaTeX.
