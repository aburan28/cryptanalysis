# AG4 independent source review

## Verdict

All nine assigned IDs occur exactly once in `MYTHOS_REPORT.md`, in the required order, with titles matching `source_packs/ARXIV_AG_20261217.md`. Coverage is complete.

**No positive attack survives.** The only potentially useful research output is a **negative Xedni height-barrier proof obligation** in Card 31, with Card 35 as a lower-priority function-field companion after substantial repair. Card 32 contains a valid classical relation-detection lemma but is a duplicate of PDP/Mahalanobis/Xedni structure, not a new algorithm. No experiment, proof verification, or PCC claim is made here.

## Corrections applying across the report

1. **Update the literature baseline.** The supplied prior-art pack explicitly says that blanket “no published subexponential/no below-rho prime-field algorithm” statements are outdated after December 2026. Those new algorithms remain conditional, incompletely reviewed, and impractical at relevant crossovers; they must neither be endorsed nor erased. A costed future comparison must name the applicable claimed baseline and its audit status. [pcc:unverified]
2. **Do not use Shoup as an unconditional coordinate lower bound.** Cards 28 and 30 incorrectly suggest that a coordinate-defined homomorphism or formula would contradict the generic-group bound. Coordinate-exploiting maps are outside that model. The actual missing construction is enough to reject these cards.
3. **Avoid universal homomorphism/no-structure assertions.** The list of “only known non-generic homomorphisms” is unnecessary and not established. Rejection should follow from the absence of an explicit efficient arbitrary-target map, not from an exhaustive classification the report does not prove.
4. **Separate a negative theorem from an attack survivor.** Cards 31 and 35 may bound particular bounded-height lift families; they cannot prohibit all global/function-field lifts, consistent with the prior-art pack’s warning about the limited scope of JKSST-style failure results.

## Coverage and dispositions

| Card | arXiv ID | Review disposition |
|---|---|---|
| 28 | 2612.25290 | Reject: no point-dependent finite-field evaluator; several transfer claims are unsupported. |
| 29 | 2612.25324 | Reject the toric pushforward surrogate; its splitting calculation is useful only as a scoped invisibility argument. |
| 30 | 2612.25340 | Reject: no residue algorithm; interpolation bounds do not exclude every concise coordinate formula. |
| 31 | 2612.25347 | Advance only as a repaired, explicitly conditional negative Xedni height-barrier proof audit. |
| 32 | 2612.25415 | Real Cayley–Bacharach/zero-sum relation structure, but duplicate PDP/Mahalanobis and dominated as costed. |
| 33 | 2612.25572 | Reject: complex singularity spectrum supplies no target-point dependence. |
| 34 | 2612.25640 | Reject: no ECDLP mechanism and no reliable new theorem to import; remove the false no-arithmetic-function rationale. |
| 35 | 2612.25967 | Merge with Card 31 only after deriving a valid Shioda-height bound; current explicit formula is unsupported. |
| 36 | 2612.25990 | Reject the GW route; its relation-fibre surrogate duplicates Card 32. |

## Card-specific findings

### Card 28 — no point input; unsupported auxiliary assertions

The abstract’s partition functions, residues, and modular generating functions are not algorithms on a point of a fibre. The report supplies no finite-field residue depending on target coordinates and no recovery stage, so rejection is straightforward.

The asserted genus and direction of the Ruijsenaars–Schneider spectral cover are not derivable from the supplied abstract and should not be stated without a primary-source check. Likewise, a new homomorphism would not by itself contradict Shoup if it exploited coordinates. Remove those arguments; they are unnecessary for the no-go.

### Card 29 — correct splitting obstruction, overbroad fixed-point exclusion

For the degree-two `x`-map, the computation `π_*O_E(Q-O) ≅ O(-1)⊕O(-1)` for nonidentity `Q` is a meaningful reason that this particular pushforward forgets the target. It yields no attack.

However, absence of a nontrivial torus action on `E` does not exclude a torus action on every moduli space attached to `E`. The proposed “missing bridge excluded by (i)” is too strong. Keep only the direct-action obstruction and the explicit splitting-type computation. No experiment is needed.

### Card 30 — no algorithm; lower-bound scope overstated

Polynomial interpolation lower bounds can obstruct low-degree/low-weight polynomial formulas on large subsets. They do not rule out every rational, algebraic, piecewise, or nonuniform coordinate-computable formula. Shoup cannot fill that gap because such formulas are outside the generic model. Exact theorem statements and constants must be checked before citing degree **and sparsity** bounds.

The report has no residue-to-target construction in any event. A toy interpolation calculation would merely reproduce known behavior and should not be prioritized.

### Card 31 — worth a proof audit, not an attack experiment

The core observation is plausible and useful: for two non-torsion rational lift points whose canonical heights are bounded, a rational dependence forces representation by a common non-torsion generator with bounded coefficients; good reduction then bounds the residue-class ratios reachable by that lift family. This could give a clean, explicit **reachable-set bound for a fixed bounded-height lift family**.

The current statement is not yet a theorem:

- Verify the precise canonical-height difference and positive lower-bound formulas against Silverman and Hindry–Silverman, including all dependencies on the curve and Szpiro ratio.
- State the rank-one/mod-torsion argument, reduction of torsion, nonidentity target cases, coefficient inversion modulo `n`, and the distinction between counting coefficient pairs and distinct ratios rigorously.
- The assertion that producing a lift for a given `k` “requires height `≈k²λ`” is too strong without fixing the common generator and representatives; modulo-`n` representatives can change the coefficients.
- Attribute the prior Xedni analysis to **Jacobson–Koblitz–Silverman–Stein–Teske**, as in the supplied prior-art pack, not to the misnamed author set in the report.
- Present the result as conditional on its exact hypotheses and as a bound on the declared lift family, never as a universal Xedni impossibility result.

**Advancement acceptance:** a written proof with checked constants and quantifiers, plus a Lean proof map identifying the unformalized height and reduction lemmas. If a computational control is later authorized, it must enumerate arbitrary target coordinates for toy curves, construct lifts without using the target scalar, compare planted dependent lifts with random coordinate lifts, log all heights and failures, and search for counterexamples at the stated bound. A counterexample within the hypotheses kills the lemma; absence of small dependences does not prove it. [pcc:unverified]

### Card 32 — classical PDP relation detector, not a new lead

For reduced degree-`3d` point sets on a smooth plane cubic, the principal-divisor/zero-sum, complete-intersection, and Cayley–Bacharach formulations are the standard relation detector. This is genuine structure, but the supplied prior-art pack already identifies Mahalanobis and PDP mechanisms with costs worse than rho after success probability is charged.

The residual calculation is immediate for one residual point, not for an arbitrary unordered set of `r` residual points in `O(d²)` operations as the text implies. The claimed work lower bound must also state the sampling distribution, relation novelty/linear independence, and linear-algebra regime rather than assert a uniform conclusion “for all `α,d`.” None of these repairs changes the duplicate/dominated disposition. A future null test is unnecessary unless a new bias or sieve is first defined.

### Card 33 — scoped complex-only rejection

The source abstract supports a spin-number formula in terms of the spectrum of complex weighted-homogeneous hypersurface singularities. No point on a simple-elliptic exceptional curve enters that formula, and no finite-field target evaluator is constructed. Reject without computation. Avoid turning this into a general assertion that monodromy can never act on arithmetic point data.

### Card 34 — reject without relying on a false structural claim

The unverified headline theorem is not an admissible algorithmic ingredient, and the report supplies no ECDLP mechanism even if the theorem were true. That is sufficient.

The statement that `E(F_p)` carries no arithmetic function compatible with its group law is false as written: group characters and the abstract cyclic-group presentation exist. The real obstruction is the absence of an efficiently computable sieve-compatible coordinate structure with a charged advantage. No further literature or compute budget is warranted for this card.

### Card 35 — companion height idea, but the displayed bound is not derived

The Shioda-height pairing is a plausible algebraic companion to Card 31. The report, however, jumps from “polynomial sections of degree at most `D`” to `ĥ=O(D)` and then to an explicit `(2χ+2D)N` reachable-set formula without bounding `(R·O)`, fibre contributions, constants, or the family dependence. Polynomial coordinate degree alone does not justify that displayed bound. Positivity and denominator bounds also need hypotheses excluding isotrivial/torsion degeneracies.

Do not carry the explicit formula forward. First derive a theorem with fixed family, height norm, denominator bound, section class, specialization fiber, and arbitrary nonidentity target handling. Then merge it into Card 31’s single negative Xedni proof task rather than maintaining a separate lead. The proposed small-multiple degree-growth computation cannot validate the missing inequality.

### Card 36 — duplicate relation-fibre framing

No elliptic-curve GW evaluator depending on a target scalar is supplied. Translation invariance defeats the specific attempt to obtain point-sensitive numerical invariants, provided “deformation” is stated only for the actual smooth families involved. The `Sym^d E` linear-system fibre is the same principal-divisor relation question as Card 32 and adds no algorithm. Reject and deduplicate under PDP.

## Independent structure-first priorities

1. **Proof-only priority: repair Card 31’s bounded-height reachable-set lemma.** Its value is a precise negative boundary for an existing Xedni lead, not a new attack. Acceptance requires exact quantifiers/constants and a Lean proof map; no benchmark is indicated.
2. **Secondary: fold Card 35 into that proof task only if a valid Shioda-height analogue is actually derived.** Otherwise discard the displayed formula and retain only the observation that function-field lifts need their own height accounting.
3. **Reference only: retain Card 32’s classical CB/zero-sum lemma as a duplicate PDP/Mahalanobis explanation.** Do not open another relation-sampling experiment without a new bias mechanism.
4. **No other AG4 card merits advancement.** Their rankings should not outrank independent structure-first lanes merely because a toy check is cheap.

## Mandatory gate for any future positive survivor

Before any experiment or speed comparison, a positive mechanism must:

- accept arbitrary public `E,P,Q` using only curve, generator, and target coordinates, with all nonzero scalars testable on a finite control curve and no secret scalar/lift used by the evaluator; [pcc:unverified]
- specify setup, online target processing, relation generation, failed attempts, memory, final linear algebra, target descent, and scalar verification, with no missing phase treated as zero;
- use matched random-target and planted-relation controls, independent scalar replay, frozen seeds, public toy instances, and a declared resource cap;
- compare on the same target against rho and the best relevant prime-field IC route, qualifying recent conditional claims rather than ignoring or endorsing them;
- freeze a kill criterion based on verified arbitrary-target recovery and full charged cost. A stage identity, height growth observation, or uniform-residual test alone cannot pass this gate.

Cards 31 and 35 proceed, if at all, only under their separate proof-audit acceptance criteria above.
