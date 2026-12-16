# CM19 formal coverage plan

1. **Structure above.** Init.Grind.Ring.Basic supplies Lean.Grind.CommRing and IsCharP for the universal polynomial laws, with Fin 7 from Init.GrindInstances.Ring.Fin. Init.Grind.Module.Basic supplies Lean.Grind.IntModule on each of the two additive groups. Use ordinary functions with explicit additivity and subtraction equations. No replacement group or geometric structure.
2. **Law.** Use ring normalization in characteristic seven, then additive normalization and rewriting of the given projections. No ready CM19 composite theorem in the local core files inspected. The shared crypto-lean checkout pin 74f8e91395ec7dddc457f858b7aca9b34fe1a7a4 uses 4.35.0 with Mathlib cfc55fc58714a59dc06e6e79edc6d1d95140d3c2. This self-contained cryptanalysis project uses its repository pin 4.34.1 and imports no shared-library declarations.
3. **Object.** F,G,N,R are the exact polynomials of DERIVATION.md evaluated in any characteristic-seven commutative ring, including polynomial rings. The group component concerns d,c,p1 push,p2 push,H3 push,w,b on points. It is conditional on the prior push–pull equations, the norm and additivity. Do not assume the new retraction or kernel.
4. **Assembly.** Check Fin 7 instances and the universal equations first. Then derive the retraction and two cross projections by expansion. Read off the exact graph on arbitrary points by applying p1, p2 and H3 pushes to the zero equality and cancelling. Conversely substitute the graph and map the triple through c.
5. **Unresolved bridge.** No formal smooth model, divisors, duality, geometric point instance, degree, ramification or finite flat kernel identification is supplied. Ring identities alone do not certify these. The written and native checks are separate.
6. **Order and fidelity.** Audit every declaration. The additive implications must hold without assuming coprimality, divisibility or absence of torsion. Only the coefficient equations use characteristic seven. No change to any existing source disposition.

## Declaration scope

| Lean declaration | Coverage | Missing bridge |
|---|---|---|
| CM19.sextic, target | Multiplication and target polynomial equations for every x in every characteristic-seven commutative ring | Local charts and smooth proper models |
| CM19.differentialNumerator, doubleFibre | Explicit derivative expression and factorization at x-coordinate four | Differential and ramification interpretation |
| CM19.mapTriple, projection | Additive maps and expansion of the complementary image | Geometric pushforwards |
| CM19.retraction, annihilation, firstProjection | Consequences of prior pairings, additivity and b composed with w being multiplication by five | Prior geometric pairings |
| CM19.graph | Exact equivalence on points for arbitrary groups satisfying the displayed laws | Identification of the group schemes |
| CM19.scalarRelation | Both directions of scalar equality for every natural scalar and every pair of inputs | Realization of c, d, w, b and r on the given models |

The group variables are E and J with additive module structure. The names l, r, h denote the first, second and H3 pushes. No evaluator, smooth model or computational advantage is formalized. The four coordinate equations are unconditional in their stated ring class. The remaining declarations are conditional algebraic implications. [pcc:unverified]

From the repository root use the pinned Lean 4.34.1 release and run

```sh
bash tools/lean/proof-gate.sh --out /tmp/cm19-audit research/cm19_complement_20261215/formal
python3 -m unittest tools.lean.test_current_corpus_gate.CoreLeanProjectControls
```

The native [audit](../lean-evidence/audit.log) includes eleven explicit declarations and the generated equation for delta. The [focused corpus gate](../lean-evidence/cm19-core.log) rebuilt the project and checked each explicit axiom listing. The twelve core-project checker controls passed. The only project registration change adds the library and its exact toolchain to CORE_LEAN_PROJECTS. No full historical corpus rerun is claimed. [pcc:unverified]

## Affine chart extension

CM19.poleUnits gives explicit multiplicative inverses of N, R (called V in Lean) and G when F vanishes. CM19.affineImage evaluates the exact target cubic for any point of the affine source and inverse t of F. Both live in the same characteristic-seven ring class as the first four identities. Neither result asserts the existence of a local parameter, a proper extension of the map or the group-scheme bridge. The first receipt above concerns the earlier module in d43ec6f3. See the [expanded audit](../lean-evidence-2/audit.log) and [expanded registration check](../lean-evidence-2/core.log). [pcc:unverified]

## H certificate reduction

The same characteristic-seven ring interface handles the conjugation of two base digits, the seventh-power twist, its squared multiplier, the norm scaling and the vanishing fixed component. The general module argument derives the sign of the solution from injectivity, equivariance and the sign of the data. Rank and equivariance for the particular fibre matrices still require the written argument and the finite controls. No field construction or geometric torsion instance is imported.

## J generic kernel certificate

[Generic.lean](CM19/Generic.lean) works uniformly in any commutative ring of characteristic seven. In particular take the polynomial ring in W over F7[X]/m. The displayed equations hold as polynomial identities including repeated factors, because the variable W is unrestricted in every such ring. The tangent calculation uses a unit 2Y. Results still require the conventional geometric interpretation of the elliptic group law and of the principal divisor.

| Declaration | Polynomial content |
|---|---|
| tangentCriterion, simpleDivisorRoots | The doubling abscissa test is equivalent to m(X)=0 under the slope and curve laws. The derivative of m is a unit on its zero scheme. |
| graphUnits | Inverses of f, the secant denominator, both leading coefficients, the norm multiplier and the ordinate factor |
| graphSecant, graphOnCurve | The secant through πQ and −Q gives these coordinates, which satisfy the target equation |
| firstCongruence, secondCongruence | Explicit cubic quotients before monic normalization |
| normCertificate | The full norm after clearing the two unit leading coefficients |

The [second Rust receipt](../generic-j2/tests.stdout) prints the quotient polynomials and inverses. Lean checks the values directly with ring normalization. No native Rust arithmetic is trusted by the proof.

## K mixed product

CM19.mixedInverse derives the left inverse from the original pairing data, additivity and bw = 5. CM19.triangularChange factors the two-cubic map into a shear, a triple and the mixed map. CM19.mixedRecompose derives the opposite inverse conditional on surjectivity. The equal-dimension geometric argument for surjectivity and the pullback polarization remain written mathematics.

## L iterates

[Chain.lean](CM19/Chain.lean) gives the geometric sum identity, the exact power of the triangular map, the kernel equivalence for every depth, the conserved linear combination and the fifth return on groups of exponent dividing eleven. The identification with the conjugated Jacobian map uses the pairing and surjectivity arguments in K. Degree and separability rely on the geometric interpretation.

## M kernel fields

[CM19/Lift.lean](CM19/Lift.lean) proves the fourth-power factorization and norm, the exact cubing formula, its iteration, invertibility of the normalized factor in characteristic three and the residual exponent expansion. The argument that a lifted endomorphism is invertible on E[3ⁿ] by its reduction, the rank-two description, and counting the kernel are external. [pcc:unverified]

## N primitive lines

[Lines.lean](CM19/Lines.lean) checks anisotropy for every pair in Fin 3 by kernel reduction, the norm identity and the integral decoder identity in a commutative ring. The existence of the two integer Bézout pairs and the specialization to the endomorphism ring are justified separately in the text.

## O endomorphism slopes

The slopeIdeal lemma checks both ideal inclusions by explicit linear combinations. exceptionalResidue characterizes the vanishing class in characteristic three. slopeDecoder converts the two Bézout identities into a left inverse. Neither local chart enumeration nor the rank-two torsion identification is assumed to be formalized.

## P quartic projection

Trace.lean derives the trace scalar from the characteristic equation. On imposing the quartic fixed-point relation it derives an annihilator and checks both complementary idempotents, their orders as annihilation bounds and the Frobenius-fixed image. The counts and eigenspace identification are external.

## Q alternating chain

Alternate.lean checks the iterated matrix coefficients using formal ring elements for both inputs, the determinant recurrence, the modulo-three coefficient pair and the elimination identity. To read off the matrix columns one may take the two basis vectors. The passage to geometric torsion and the inverse second projection relies on the written argument.

## R kernel histories

History.lean verifies the two graph preimage rules, the next second coordinate, first common digit, separating digit and exact difference identities. The induction with valuations, identification of geometric kernels and surjectivity cancellation use the written argument. [pcc:unverified]

## T collision

Collision.lean expands both words in the original coordinates, proves the scaled difference and square of its factor, checks the graph criterion under annihilation by nine and factors the characteristic polynomial modulo eleven. The companion identification and coprime torsion decomposition are written arguments. [pcc:unverified]

## U and V first collisions

Boundary.lean verifies the adjugate step, the complementary letter law and its generalization to an arbitrary list. It checks all four final products, handles coordinate subtraction and derives equality of the two boundary words in every ring satisfying the displayed modulus. The argument that no earlier collision exists and the necessity of the prefix rule remain external. [pcc:unverified]

## W joint action

Boundary.lean proves both length-five differences and propagates their factors through an arbitrary prefix, its mirrored complement and two last letters. Classifying all possible middle blocks uses S. The precision bound and the valuation comparison use the written argument. [pcc:unverified]

## X original coordinates

Boundary.lean proves the complementary-pair identity, the four terminal factorizations and their explicit inverses using only wb=5. Applying the ring identities in the commutative Frobenius subring, iterating the pair identity and identifying the geometric kernel are written steps. [pcc:unverified]

## Z retraction

Trace.lean formalizes preservation of repeated addition and the obstruction from a nonzero divisible input for arbitrary zero-preserving additive maps. It also checks the scaled trace identity in a commutative ring. Irreducibility, point arithmetic, field inclusions and the Frobenius interpretation remain computational or written. [pcc:unverified]

## AA valuation step

Trace.lean checks the exact binomial factorization for a single lift and the correction factor modulo eleven. Hensel lifting, point counts, cyclicity, the subgroup argument and the relative trace construction remain written. [pcc:unverified]

## AC and AD

Trace.lean proves the five-addition identity, the exact quotient and norm, the normalized action on fixed eleven-torsion and the equivalent acceptance conditions. Applying these ring facts to elliptic points and the primary decomposition remains written. Attempt 20 failed during direct normalization. Concatenating its ordered build.log.part files recovers the original log. Attempt 21 separates a cancellation lemma and passes. [pcc:unverified]

## AF

Trace.lean proves sumExpansion, quotientFactor, quotientResidue and quotientLift. These are the one-step geometric sum, exact division, reduction and recurrence. The base case, iteration, residue ring identification and group consequences are written arguments. Attempts 22 and 23 preserve syntax and term conversion failures. Attempt 24 passed. [pcc:unverified]

## AG

Trace.lean proves the completed square identity and the lower bound four over all integer pairs with residue two. The isogeny factorization, maximal order and degree interpretation are written steps. Other residues use a bounded enumeration justified by the square identity. [pcc:unverified]

## AH

Trace.lean proves the exact determinant, reduction to a scalar matrix and normalized action on both inputs. Passing to the residue ring, factoring isogenies, identifying their degrees and the lower bound use the written proof. [pcc:unverified]

## AI

Boundary.lean proves commutation with a common factor for arbitrary lists, reflection of zero on elements killed by eleven and equivalent admission. The proof uses 4·3−11=1. Applying the ring calculation to Frobenius operators on points is a written step. Attempt 28 failed to infer cancellation. Attempt 29 passed. [pcc:unverified]

## AJ

Collision.lean proves degreeElevenAgreement in a commutative ring under explicit annihilation and norm hypotheses. It uses the square of the difference factor and a Bézout identity to remove nine. The order calculation and identification of the rational points with the eleven-torsion inside the degree-eleven group use Z. [pcc:unverified]

## AK through AM

Boundary.lean verifies the exact integer difference for chronological words 87 and 258 and its criterion on inputs killed by 23. The Smith and lattice formulas, order verification, count of matrices at fixed determinant and block argument remain external. [pcc:unverified]

## AN and AO

Boundary.lean proves fillLastGap for two surjections whose images of the last missing input differ. The two window lemmas check the residue arithmetic for lengths 32 through 86. Instantiating the permutations, the determinant periods and the exact frontier uses the written argument and finite enumeration. [pcc:unverified]

## AP through AR

Boundary.lean proves the upper and lower conjugation identities and the three- and four-shear formulas under explicit unit and determinant hypotheses. The field orders, eigenvalue search, isolation and positive word lengths are computational or written arguments. [pcc:unverified]

AS in Boundary.lean uses returnColumn for the constrained column and exchangeLetter and exchangeShear for the direction swap. The finite coverage check remains computational. [pcc:unverified]

AT adds tailChoice in Boundary.lean. A unit cross determinant rules out simultaneous vanishing of both transverse coordinates on a nonzero vector. The numerical determinant is checked in Rust. [pcc:unverified]

AV–AW in Boundary.lean use rowDivision for the necessary congruence, rowExtension for the lifted expression, liftSeparation on the transverse generator and liftOnOffsets for its rational restriction. The cyclic decomposition, count of extensions and word coverage remain written or computational. Audit 36 passed 166 declarations. [pcc:unverified]

Attempt 36 passed the proof audit, then the separate source gate rejected the binder name in rowExtension as a forbidden token. The [failure](../lean-evidence-36/core.log) is preserved. Renamed the hypothesis to membership and reran both checks without changing the statement or tactics.

AZ uses exactDet for the column congruence, determinantDisk for the norm identity and exactBasisDisk for the implication from norm at most 121 and the trace congruence to (11,0). The intermediate exactBasisBox needs the edge condition derived in exactBasisDisk. The endomorphism ring, degree formula and other nine residues are outside these formal statements. [pcc:unverified]

BB uses jointDeterminant, jointOutputs and traceDeterminant in Boundary.lean for the mixed matrix, its reduction on torsion and the simpler k=1 determinant. The factorization through U and the point calculations are separate. [pcc:unverified]

BG–BI use mixedSquares for both completions and secondColumn for integral Cramer identities in Boundary.lean. Audit 40 passed 175 declarations. Enumeration, the polarization interpretation and integrality checks remain separate. [pcc:unverified]

BL–BM use columnAmbiguity and killedAmbiguity over a commutative ring, and kernelPullback for cancellation of the scalar on the free coefficient module. This cancellation is on matrices over the order, where three is injective. The local finite coverage, construction of the integral quotient and geometric interpretation remain separate. Audit 41 passed 178 declarations. [pcc:unverified]

BP–BR use factorThroughLine to propagate vanishing along a line, mixedReflection for the Hermitian form and signReflection for the rational output change. Enumeration of maps, the isometry group and use of the isogeny quotient remain computational or written. Audit 42 passed 181 declarations. [pcc:unverified]

BS–BU use perpendicularBasis and perpendicularAction for the direct generator argument and prefixMinor for the common right factor in mixed minors. Audit 43 passed 184 declarations. The torsion module identification, local valuation arguments and finite tests are separate. [pcc:unverified]

BV–BX use normQuotient under a cancellation hypothesis, stableRows on an input killed by eleven, and sharedAdjustment modulo 121. Audit 44 passed 187 declarations. The geometric quotient criterion, exhaustive action counts and coordinate replay remain separate. The first source check was interrupted by the executor. The retry completed. [pcc:unverified]

BY–CA use divideRight for inverse-column cancellation, padFive for scalar padding on the primary group and exactFirst for uniqueness with a unit input coefficient. Audit 45 passed 190 declarations. Enumeration, adjoint existence and coordinate costs remain separate. [pcc:unverified]

CB–CD use orderDiskIdentity for the norm bound, originalRow and complementaryRow for the finite filters on the displayed list and quadraticCoordinates for the split parametrization. Audit 46 passed 194 declarations. The finite filters use kernel reduction. Completeness of the disk, the geometric facts and the coordinate calculations are separate. [pcc:unverified]

CE–CG use oppositeDual for the determinant-one identity on the conjugate column, rotatedNorm for preservation of degree, rankOneSquare for composition and coverShearDet and coverLiftDet for the two determinants. Audit 47 passed 199 declarations. Ideal primitivity, shell coverage and graph distances remain separate. [pcc:unverified]

CH–CJ use mixedSplitRows, signedAddition and sharedFive for the split inverse, signed row algebra and explicit five-sum witness. Audit 48 passed 202 declarations. The finite minimality search, coordinate model and counters remain separate. [pcc:unverified]

CK–CM use signedCache for operand orientation, independentCoordinates for the adjugate identity and missingCost for the pruning inequality. Audit 49 passed 205 declarations. Measured point costs, completeness of the graph search and the model restriction remain separate. [pcc:unverified]

CN–CP use rotateProjection and sameAdmission for the lift orbit, carryCap for the coefficient bound at a positive extremum after possible sign reversal and doubledWeight for one depth step. Audit 50 passed 209 declarations. Order reduction, carry enumeration and addition graph coverage remain separate. [pcc:unverified]

CQ–CS use shiftReassociate and signedSwap for the search normalization, sevenPolynomial for the word and sevenReduction for the exact order identity. Audit 51 passed 213 declarations. The first local expression needed parentheses around the leading negation after a let binding. Its parser output is retained. Finite search coverage, correspondence with endomorphisms and point costs remain separate. [pcc:unverified]

CU–CW use sharedTwelve for the trace relation, traceDifference for equality testing and shiftedPrimary for the action of the lifted scalar modulo 121. The first local check needed the natural number cast instance from the semiring. The diagnostic is retained. Audit 52 passed 216 declarations. Exhaustive kernel counts and shift bounds remain separate. [pcc:unverified]

CX–CZ use sharedEleven for the trace identity, reuseComparison for substituting a compared value and signedCancellation for sign correction. Audit 53 passed 219 declarations. The two components of the scalar computation use separate rings, so apply the two conclusions separately with the unused hypotheses instantiated trivially. Finite coverage and measured costs remain external. [pcc:unverified]

DA–DD use treeSplit for regrouping leaves and treeExpansion for the projection formula. The closed integer propositions treeComplement and treeRational verify the two endpoint scalars by kernel computation without axioms. Audit 54 passed 223 declarations. The identification of the input classes, the excluded shorter schedules and the coordinate replay are independent of those propositions. [pcc:unverified]

DF uses thirdRotation, unitIdempotent and orthogonalComponents for identities in the endomorphism ring or the primary residue ring as appropriate. jointScalarLaw expresses the two-component criterion in cyclic coordinates. Audit 55 passed 227 declarations. Identification of the cyclic components, scheduling and cost comparisons remain separate. [pcc:unverified]

DI–DL use mixtureDifference for the cost identity at orders eleven and 253, pairPrimary and pairOther for the closed scalar congruences, and pairWeights for the power-of-two comparisons. Audit 56 passed 231 declarations. The affine branch argument, centered search and point checks are external. [pcc:unverified]

DM–DP use complementaryRecovery for subtraction, matrixSetupSaving for the source count inequality, normBlocks for regrouping conjugates and normInverse for the inversion formula. Audit 57 passed 235 declarations. Finite search coverage, field construction, implementation and benchmarks are checked separately. [pcc:unverified]

DR–DV use traceThree for the short trace multiple, bridgeFormula in the scalar ring for the composition, bridgeDeterminant and bridgeRecovery for the two rational rows. Audit 58 passed 239 declarations. The polarized paths, residue enumeration and mixed-coordinate costs are separate checks. [pcc:unverified]

DW–DZ use traceFactorization for extracting the trace, residualMultiplier for integrality using diagonal entries, recoverSecondColumn for the Cramer identities and multiplierValues for the closed arithmetic. Audit 59 passed 243 declarations. Shell coverage, geometric interpretation and point costs remain external. [pcc:unverified]

EA–EF use residualDetProduct for composition, residualRightDivision and residualLeftDivision for the adjoint identities, cubicResidueCycle for the numerical period, centralizerNorm for the quadratic algebra and centralizerBound for its completed square. Audit 60 passed 249 declarations. The integral centralizer argument, shell completeness, graph and coordinate replay remain external. [pcc:unverified]

EG–EL use relationTransport for the change of relation coefficients, twoIdeals for combining divisibility, scalarProductReturn for the inverse entries and scalarThreshold for excluding nonzero small integer multiples. Audit 61 passed 253 declarations. The order norm, geometric interpretation, enumeration and finite group action remain external. The rejected preliminary tactic is retained separately in lean-preview-61. [pcc:unverified]

EM–ES use primitiveDivision for the Bézout argument, contentReturn for the first product row, reverseColumn for opposite column reconstruction and nearestRadius for the squared Euclidean bound, applicable after clearing the denominator of the norm and weighting the second coordinate by 19 in the same sum-of-squares argument. Audit 62 passed 257 declarations. The weighted adaptation, ideal interpretation, enumeration and coordinate replay remain external. [pcc:unverified]

ET–FC use scalarRelations for cancellation, fusedForward and fusedRound for the two coordinate identities, shiftCongruence for cancellation in the two off-diagonal equations, diagonalKernel for the diagonal torsion equation, tameEleven for the Riemann–Hurwitz arithmetic, fourBranches for the orbit obstruction and tangentOrbit for incompatibility of ten equal multiplicities with four fixed points. Audit 63 passed 265 declarations. The geometry is a written argument. External dependencies include the Weil restriction and Tate module descriptions, polarization descent by maximal isotropic quotients, strong Torelli for smooth curves over an algebraically closed field, tame Riemann–Hurwitz and the Frobenius action on derivatives. No formal verification of these results, the enumeration or the cost model is claimed. [pcc:unverified]

FD–FI use fourBlockBound for the isotropic dimension inequality, graphArea for multiplication on the two-dimensional extension, normFiber for the discriminant equation and planeNumerics for the explicit solution and degree. Audit 64 passed 269 declarations. The pairing model, positivity criterion for polarizations, reciprocity, maximal order and lattice arguments remain written proofs. All searches and determinant checks are external. [pcc:unverified]

FJ–FT use orbitSets for geometric descent arithmetic, cosetSigns for excluding small powers of two, eigenlineRatio for the simultaneous sign commutation argument, dualUnit and imaginaryInverse for the explicit units, rationalCorrection for congruences, polarizationDivision for clearing the denominator and planeCorrection for the direct pairing witness. Audit 65 passed 277 declarations. The representation theory, polarization and ideal-class arguments remain written proofs. Coordinate benchmarks and all searches are external. [pcc:unverified]

FU–FZ use biquadraticPrime and biquadraticReal for the two relative norm identities, classDivisibility for small residues, normTransitions for the five norm updates, orbitPeriods for numerical cycle identities and planeLift for a determinant-one identity. Audit 66 passed 283 declarations. These lemmas do not formalize the ideal theory, polarized descent, orbit classifications, lifting theorem or computational searches. [pcc:unverified]

GA–GH use mixedCyclotomicInverse for the final inverse composition, correctionCount for box sizes, returnDegree and matchedSavings for integer checks, liftDifference for the retraction implication, fiveTerms for the two scalar residues, momentIdentity for the second-moment obstruction and scalarExtent for degree conversions. The initial full import failed on a duplicate theorem name. Audit 67 passed 291 declarations after renaming. The ideal-theoretic lower bound, group interpretations, searches and operation counts remain outside Lean. [pcc:unverified]

GI–GP use towerTwist, rotatePowers and towerReturns for tower arithmetic, towerPanel and towerCounts for selected cost identities, slotNumerator for the cleared affine formula, towerLine for collinearity and coefficientCheck for a linear rearrangement. Audit 68 passed 299 declarations. The tower construction, curve and membership arguments, implementation and cost measurements remain external. [pcc:unverified]

GQ–HB use defectSplit, residueDeterminant, linearKernelCount and signatureKernelSize for finite checks, relativeNormCount and deviationPair for class-number arithmetic and the lift bound, classCounts, normProduct, compositeDegree, unitRatioCancellation, cycleParity and smallerSteps for selected return identities and counts. Audit 69 passed 311 declarations. This does not certify the analytic class number formula, reciprocity, the ordinary ideal correspondence, polarization descent, point retention, searches or transitivity itself. [pcc:unverified]
