# AG3 independent source review

## Verdict

All nine assigned IDs are present exactly once in `MYTHOS_REPORT.md`, in the required order and with titles matching `source_packs/ARXIV_AG_20261217.md`. Coverage is complete.

**No positive prime-field ECDLP mechanism survives review.** Cards 22 and 24 contain genuine zero-sum/relation-lattice structure, but it is the existing Xedni/PDP obstruction rather than a new algorithm. Card 20 is an exact but dominated translation-oracle reformulation. The remaining cards supply, at most, scoped negative checks. No experiment, proof verification, or PCC claim is made here.

## Corrections applying across the report

1. **The baseline summary is outdated.** The supplied prior-art pack explicitly records December 2026 sub-rho/subexponential claims. They are recent, conditional, incompletely reviewed, and impractical at deployed sizes, but “no published subexponential prime-field ECDLP algorithm exists” is no longer an accurate literature statement. Use “no independently validated practical sub-rho baseline” and name the relevant claimed comparator when one is actually compared. [pcc:unverified]
2. **Shoup is not a coordinate-algorithm no-go.** Its lower bound applies only inside the generic-group model. Cards 20, 22, and 24 may reject their own group-law-only implementations as generic, but must not infer that coordinate-based Ext, interpolation, or surface algorithms obey that bound.
3. **A failed construction is not a family-wide impossibility theorem.** The report often proves only that its own surrogate is tautological or slower than rho. The atlas receipt lists same-field genus embeddings, PKM/PDP, and isogeny transport as open or blocked leads, not universally closed families.
4. **Tautological toy checks do not revive or certify a lead.** Fibre counts independent of a point, Frobenius fixing rational points, and a scalar endomorphism acting by a scalar are correctness controls, not evidence of attack reach. Any future survivor needs the advancement gate below before an experiment is proposed.

## Coverage and dispositions

| Card | arXiv ID | Review disposition |
|---|---|---|
| 19 | 2612.26965 | Reject the proposed support/trace route; keep the obstruction narrowly scoped to constant-sheaf forgetful-pushforward data. |
| 20 | 2612.26971 | Dominated translation/BSGS reformulation; no independent Ext oracle or sub-rho construction. |
| 21 | 2612.27037 | Reject the exhibited birational coordinate change; do not generalize this to every rational surface containing an elliptic curve. |
| 22 | 2612.27055 | Real relation-lattice structure, but duplicate Xedni/PDP and exponentially dominated as costed. |
| 23 | 2612.27100 | Dominated same-prime-field higher-genus cover proposal; the broader atlas lead remains open. |
| 24 | 2612.27120 | Reject the non-independent realizability oracle; one effectivity assertion is mathematically unsupported. |
| 25 | 2612.27129 | Reject: complex/Tate/multiplicative-period setting supplies no good-reduction arbitrary-target mechanism. |
| 26 | 2612.27159 | Reject the dynamic-degree analogy; retain only scalar-action and small-embedding-degree special cases. |
| 27 | 2612.24342 | Reject the Milnor-symbol route, but narrow several false claims about rigidity and motivic invariants. |

## Card-specific findings

### Card 19 — scoped no-go, not a cohomology lower bound

The graph-class calculation is consistent with the standard class of the graph of `[k]`, and the abstract supports only statements about strict supports of stable-graph strata. The interior graph loci are therefore not supplied by the cited support theorem. Fibre counts of the constant sheaf do not expose a target-dependent trace.

The statement that no global datum can test membership faster than the group-law membership test is too broad without a specified oracle model. The defensible conclusion is that **this report has not constructed a point-sensitive, computable invariant**, not that every `ℓ`-adic or moduli invariant is pointwise invisible. The proposed fibre-count experiment is a tautology and should not consume a research budget. [pcc:unverified]

### Card 20 — dominated duplicate of scalar translation

The twisted-homogeneous-coordinate-ring analogy can represent translation, but the report itself charges construction of shifted point modules with scalar multiplications and then searches shifts by BSGS. That is slower than same-target rho and creates no relation, factor base, descent, or new group representation. Its “kill criterion” is also ill-posed: `O(log j)` is already sublinear in `j`; the relevant requirement would be total arbitrary-target recovery below the matched baseline with all module construction charged.

Assertions about the full higher-Ext support and exact sign conventions remain unverified and are unnecessary for rejection. Do not cite Shoup against a future coordinate-exploiting Ext algorithm. Reject this implementation, not every possible noncommutative invariant.

### Card 21 — coordinate change only

The explicit parametrization is a birational rescaling on each elliptic fibre and provides no decomposition or complexity improvement. The genus argument correctly rules out nonconstant maps from a rational curve into a fixed elliptic fibre, but it does not prove that every rational-surface construction involving `E` is cost-neutral. The ranking’s claim to close all “rational surface containing `E`” variants is overbroad. No attack survives. [pcc:unverified]

### Card 22 — genuine relation detector, already known and dominated

The useful content is the classical dictionary between principal divisors on a plane cubic, zero-sum relations, and linear-system rank. That is real ECDLP structure, but it is the existing Xedni/PDP/Mahalanobis relation-detection mechanism. The report’s large interpolation systems and relation-lattice enumeration do not improve its exponent. [pcc:unverified]

The assertion that first-order integrability is **iff** `h^0(N)=1` and then iff an actual pencil exists needs a theorem and hypotheses from the paper; the abstract supplies a general integrability theory, not this simplified equivalence. Retain the zero-sum linear-algebra fact independently of that unproved ribbon assertion. The proposed experiment measures a known rank construction and is unnecessary unless a new, cheaper oracle is first specified.

### Card 23 — dominated proposal, overbroad family closure

For the report’s own same-field higher-genus Jacobian transfer, the quoted fixed-genus index-calculus costs are worse than rho and no transport gain is demonstrated. This is sufficient to reject the proposal. It is not sufficient to label every same-field cover a known dead end: the supplied atlas explicitly keeps `LEAD-TRF-same-field-genus-g-embedding` open.

The claims that any target curve can be placed compatibly in the construction and that specialization has a useful short relation are heuristic and lack an explicit arbitrary-target map. The proposed genus test on three pullbacks could not establish the broad no-go. No independent survivor.

### Card 24 — no independent oracle; remove the false effectivity shortcut

Replacing the cuspidal cubic by a smooth elliptic curve leaves the paper’s actual setting. The algebraic period reformulation may still be studied, but every proposed realizability test is implemented by evaluating known linear congruences in the unknown scalar. It therefore supplies only guess-and-check, and the effective-root variant returns to Card 22’s relation search.

In particular, **`φ(α)=0` and `α²=-2` do not by Riemann–Roch alone imply that `α` or `-α` is effective**. With the stated numerical conditions the Euler characteristic can vanish; effectivity requires additional geometry. Delete this implication and every cost conclusion relying on it. The random-stabilizer probability also depends on whether vector or projective stabilization and multiplier `δ` are intended; the report conflates these. None of these repairs would create an attack.

### Card 25 — no finite-field target bridge

The abstract concerns absolute convergence for complex characters and mock Jacobi forms. The report correctly identifies that evaluating the infinite series at a finite-field multiplicative character is undefined without a new truncation theorem, and that the Tate reduction regime does not encode a good-reduction prime-field target. No executable arbitrary-target input or verification stage exists. The scattering-series computation would confirm at most a known formal identity and is not a discriminating ECDLP experiment.

### Card 26 — special-case rejection only

On a prime cyclic rational subgroup, every rational endomorphism acts by multiplication by a scalar; on `E²`, the exhibited rational matrix action is therefore only Möbius self-reduction. Dynamical degree on the Néron–Severi group does not change this finite subgroup action. The supersingular case must be separated as a pairing-reducible exceptional instance rather than treated as the hard ordinary regime.

The single `ζ₃` toy check is only an arithmetic control for one curve. It does not certify a universal no-go for all positive-characteristic automorphism constructions, although no such construction is supplied here. This card belongs to the existing endomorphism/isogeny dedup family.

### Card 27 — reject the symbol analogy, correct the rigidity claims

`K₂^M` of a finite field vanishes, which is enough to defeat the proposed finite-field mixed-Milnor-symbol discrepancy. The wider assertions are not valid consequences of `A¹`-rigidity: rigidity does not imply that all higher `A¹`-homotopy sheaves vanish, that every motivic invariant of `E` is either trivial or the representable sheaf, or that nontrivial `A¹`-invariants on rigid schemes are contradictory. Elliptic curves retain nontrivial arithmetic and cohomological invariants.

Restrict the no-go to the paper’s commutator-discrepancy/Milnor-symbol mechanism. Do not use this card as a blanket obstruction to motivic cohomology, `K`-theory, or other invariants.

## Independent structure-first priorities

1. **No attack implementation should advance from AG3.** There is no coordinate-only relation finder or target descent with a plausible charged advantage.
2. **If a negative atlas update is desired, consolidate Cards 20, 22, and 24 under the existing relation/oracle obstruction.** First remove the unsupported higher-Ext, ribbon-integrability, and root-effectivity assertions. This is a proof/literature cleanup, not an experiment or a new lead.
3. **Keep Card 23 attached to the open same-field-genus atlas lead**, with this particular unirational-cover route marked dominated, rather than creating a duplicate or declaring the whole lead closed.

## Mandatory advancement gate for any future survivor

A revived mechanism must first provide all of the following on public toy prime-order curves:

- an evaluator accepting arbitrary `E,P,Q` solely by curve/generator/target coordinates, with no scalar or secret lift supplied;
- explicit setup and online algorithms, including relation collection, failed trials, memory, final linear algebra, target descent, and scalar verification;
- a same-point rho comparison and the best relevant prime-field IC comparator, with December 2026 claims described by their actual validation status;
- matched random-target and planted-relation controls, with fixture construction outside the online interval and every recovered scalar independently replayed;
- a frozen resource cap and a quantitative kill rule based on **end-to-end arbitrary-target success and total cost**, not a tautological identity or a stage-only speed ratio.

Until such a construction exists, the appropriate action is rejection or scoped proof cleanup, not the toy experiments proposed in the report.
