# Complementary cubic cover over F7

Fixed deterministic suite correctness test for crypto #3904, cryptanalysis #2933. No randomized inputs, solver, timing campaign, PCC claim or performance admission. Source reference is isogeny-labs/crypto at dbe5280f038e00574179594cfd299f105bd84492, research/chained_cubic_coordinate_20261127, especially ACTUAL_CUBIC_MAP_PROOF_E.md and the queue. The suite port uses that study's rational.rs, cubic.rs balanced_pair, inputs/crypto5114 field and polynomial routines and inputs/cryptanalysis1964 divisor, elliptic and quadratic field routines with module-relative imports. The inert infinity divisor requires different arithmetic from the suite's split balanced model.

Test K = 3p2 + Frobenius(H3) + H3 by function-field addition. Reject the prediction on any denominator other than F and F squared, target polynomial residual, common pole factor, vanishing differential or acceptance of either unit constant mutation. Use existing FpPoly as an independent polynomial backend for the target equation. Keep the first failure. Require the actual images at infinity to be on E. The fixed curve is EC1P3Ccm19hf49aa6b9d975.

For every coordinate Q including O, compare the direct fibre with 3 times the second pullback minus Gamma(3Q). Require p2 to return Q, p1 to return minus 3Q, H3 to annihilate the new image and K to annihilate the prior image. Require all 121 ordered pairs to produce distinct reduced classes, both cubic pushes to return the corresponding triples, the two degree-two projections to recompose to twice the class, and pullback to commute with addition. Reject invalid input controls. This does not qualify geometric torsion, descent or cost.

From suite, after scripts/checkpoint.sh gate at the repository root, use the locked release build for ca-icx, the cm19 library filter, the cm19 integration filter in icx and release Clippy for lib, ca-icx and icx with warnings denied. Run ca-icx cm19-complement --json only after checks. Keep raw status and diagnostics. Limit the fixed CLI to one worker, 120 seconds and 2 GiB. No paid infrastructure.

## Additional independent controls before the first CLI call

Predict ascending N = (5,0,0,6), R = (1,6,1,2), differential numerator (6,3), from the pole and interpolation argument, independently of the Rust normalization. Require these exact values and require the old #1964 classes.csv to agree on each reduced class, both elliptic pushes and root type. Compare sets with multiplicity by consuming every independent row.

Exhaust E[3] over F7[i,z] with i² = −1 and z² = 2+i. Enumerate all 2401 abscissas against the 3-division polynomial, all ordinates at its roots and check tripling and squared Frobenius. Test all 81 ordered pairs including O. Determine principality without using the predicted graph as input. Solve the two fibre congruences for a cubic A by elimination, require rank four and distinct monic fibre polynomials. For a solution require A²−H to equal a nonzero constant times the product of the two monic cubics. Save every witness or negative and compare against P = πQ+2Q. Reject any discrepancy, or agreement of the π=1 shortcut at a nonzero Q. This test uses the actual split field and no inert class reduction. Keep the rational and extension outputs separate. No timing or attack claim.

## Follow-up H after inspecting the recorded quartic witnesses

This is a post hoc certificate check. The recorded ordinates and each witness coefficient have zero components on 1 and i. Use only the nine input points for the solve. Strip z from ordinates, and rebuild the two congruences from the published map coefficients. Over F7 solve twelve equations for eight digits, with full column rank required. Test (2+i)A₀²−H = λ U_B U_C with λ nonzero. Recover A = zA₀.

Act on the input pair by seventh powers simultaneously. Expect one fixed pair and twenty length-four orbits. Solve once per orbit, propagate every positive and negative and require exact equality with all 81 ordered prior outputs. Reject a changed coefficient, failure to scale by z² and conjugation without the z multiplier. Count systems separately from field operations. This is a correctness check of compressed certificates. No scalar descent or cost claim. [pcc:unverified]

## I. Source operation counts for the certificate table

Compare the same H systems exhaustively and by orbits. Evaluate both from the same fixed coordinate list using a fresh cache of 18 normalized fibres per arm. Include input equation checks, both congruence matrices for each point, elimination, norm tests and any Frobenius transport including closure. Charge the orbit lookup arithmetic only to the orbit arm. Cache one leading inverse per fibre. Compare all 81 output slots against each other and the archived record. No witness is an input.

Count calls to the shared F7 arithmetic at source level with one counter per thread. Subtraction uses one multiply by six and one addition. Inversion uses five multiplications. Separately report inversion calls for information only. Verify these costs against the dependency code and a small known-operation control. Validate identical counts and outputs for a second exhaustive run. Require the expected system count in each arm and retain regressions. Record setup and total counts separately. Constants and zero operands count even if compiled away.

This fixed diagnostic starts with the kernel point list. It excludes quartic point enumeration, general field implementation self-tests, I/O, indexing, memory, comparisons, negative-control mutations and post-run record checks. No timing, stochastic inference, solver ranking, new benchmark admission or comparison with the quartic solver. The paired baseline is exhaustive H with identical arithmetic and shared-fibre optimization.

## J. A polynomial certificate over F7

Construct a certificate in the coordinate algebra of nonzero three-torsion. Use the monic 3-division polynomial m and B = F7[X]/m. Require m squarefree. Work with the generic point (X,Y), Y² = X³+2X+6. Use πQ−Q to obtain P = (L(X),Y M(X)). Require all inversions to be units in B, including X⁷−X. Use A = Y T(X,W) and both fibre congruences divided by Y. Find the four coefficients in B by linear elimination using only unit pivots, check both full congruences and the exact scaled norm, and check that the scale is a unit. Reject a changed T constant and a changed graph ordinate. Record any failed unit or pivot. No interpolation from the observed witness rows.

Only after constructing this certificate, specialize at the eight nonzero recorded points and check every output digit. Check the origin separately. The symbolic certificate treats the predicted graph, so preserve the independent negative evidence. No new timing or cost claim.

## K. Mixed degree-three and degree-two basis

Let l,r,h,k denote the p1,p2,H3,K pushes. Test the prediction that D(P,Q)=dP+cQ has inverse (l,k) over F7 with no scalar division. For each of 121 pairs form reduced divisors by Cantor composition of the older gamma and p2 pullbacks, match the recorded divisor by u,v, then check all four stored pushes. Predict (P,bP+2Q,3P+wQ,Q) with b=−2 and w=3 on rational points. Compare the independent degree-two recomposition with twice the divisor. Require all recorded classes to be consumed once. Check the group law on every ordered pair of the resulting classes. A projection swap must fail outside the diagonal. Test the triangular transition for the earlier cubic pair on each recorded input. Preserve any mismatch.

Prove the left inverse from the established pairings before using equal dimension for the geometric conclusion. Separate the unpolarized product from its polarization. This change of coordinates is an obstruction to claiming a cost improvement from a change of presentation alone. [pcc:unverified]

## L. Iterate the actual two-cubic map in mixed coordinates

Use T = R S where S(P,Q) = dP + δQ. Build the finite transition by reading exactly the archived input, p₁ push and K push columns. Require all 121 keys and unique outputs. For every input iterate five steps with the archived rows and compare after each step to (P−aₙwQ,3ⁿQ), with a₀=0 and aₙ₊₁=1+3aₙ. Check the invariant 2P+wQ. Predict 11 fixed rational pairs, 110 of exact period five and no shorter nontrivial cycles. Test every scalar 0 through 10 against each recorded transition. Report the number of times a nonzero pair loses its first coordinate at each depth and on how many distinct inputs. Distinguish a vanishing first coordinate from loss of the whole pair.

On geometric points derive the full kernel for every depth without division by two. Geometric degree and rational cycle lengths answer different questions. Do not treat an order-eleven cycle as a complexity advantage.

## M. When do the iterated kernels become rational?

For level n and extension degree e the candidate rational kernel consists of the fixed points of πᵉ on E[3ⁿ], by the graph formula. Work independently with the companion matrix of π²+3π+7. Predict only the identity when four does not divide e and exactly 9^min(n,1+v₃(e/4)) points otherwise. For levels one through four and e from one through 108 enumerate every vector modulo 3ⁿ and count fixed vectors by repeated application of the matrix. Compare all 432 cells, including the first degree at which each entire level is fixed. Check the archived level-one coordinates by explicit Frobenius permutation. Reject replacing π by 1 on the prime field. No search for a scalar, timing comparison or new parameter admission.

## N. Primitive integer lines through every depth

For coprime integers a,c encode Q as (aQ,cQ). Predict an integral left inverse after every depth n over any extension field. For output (X,Y), the invariant 2X+wY is (2a+cw)Q. Compose with 2a+cb to get NQ for N=4a²+2ac+5c². Also reconstruct 3ⁿQ via a Bézout pair for a,c and triangular elimination. Require gcd(N,3ⁿ)=1. Prove the inverse before testing. Compare with the endomorphism slope (wQ,Q) which dies on nonzero three-torsion after one step. [pcc:unverified]

Test all coprime ordered pairs in [−3,3]² at depths 1 through 4 on every vector modulo 81 in the companion model, and on the actual rational transition table at depths 1 through 5. Require integral recovery, including negative coefficients and axes. Check the contrasting slope on all nine geometric level-one points using the recorded permutation. No operation or solver comparison.

## O. Primitive endomorphism slopes

Let A = Z[π]. For an A-primitive pair α,γ predict an integral left inverse iff 2α+wγ is nonzero modulo 3, at every positive depth. Predict the geometric kernel on the line is E[3ʰ], h=min(n,v₃(2α+wγ)), taking infinite valuation at zero. This predicts exactly one exceptional slope on the ten-element projective line over A/3.

At precision 81 exhaust the two disjoint charts (α,1) for all α and (1,γ) for γ divisible by three. At depths 1 through 4 enumerate the 6561 input vectors independently of the valuation and record the histogram of kernel sizes. Verify each kernel vector is in the predicted subgroup and compare cardinalities. Require 7290 lines, including the chart at infinity. Retain the full residue-slope classification and the histograms. Check that the fixed level-one graph slope does not keep losing higher torsion at every step. Derive the exception before running. No solver timing.

## P. Quartic trace projection on actual points

The relation π²+3π+7=0 predicts Tr₄=1+π+π²+π³=15. Thus π⁴−1=15(π−1), so E[15] is rational over F2401. Since 4 is inverted by 3 modulo 11, 3Tr₄=[45] should project onto the original rational curve with kernel E[15].

Enumerate both eigenspaces of π² using F49 points of E and its twist (2+i)y²=x³+2x+6. Expect 55 and 45 points, trivial intersection and 2475 unique sums. Compare with the extension point count from the trace equation. Use chord and tangent coordinates on both components. Check the predicted action and projector, all fibres of the projection and the complement, and recover every input by recomposition. Compare the nine actual three-torsion coordinates with the archived list. Check each of ten projective residue lines on these coordinates, including the single collapsing line. Confirm that the unscaled trace is not a retraction on nonzero prime-field inputs. This is a trace calculation, no timing or smaller scalar problem.

## Q. Alternate the two mixed projections

Keep the two-cubic pullback S. The second mixed pair R′=(h,r) should invert the pullback (p1*,δ) by the same dimension argument. On product points T′=R′S=(3P,bP+Q). Form the actual alternating step B=T′T from archived columns. Predict trace one, determinant nine and B²−B+9I=0. Check every rational input through ten steps, including scalar compatibility and the periods predicted by eigenvalues 2 and −1 modulo eleven. Reject replacing this ordered product with the reverse one if any noncommutation is found.

On E[81]² compare the kernel of Bⁿ with the graph obtained from its second row for n=1,2. Exhaust every input pair for both depths by companion action. Require both diagonal projections of that row used as divisors to be invertible modulo three, or record the failure. Compare with S followed by its own adjoint, which is tripling in both coordinates. Equal degree need not give equal kernel exponent. No timing or complexity claim.

## R. When do two projection histories have the same kernel?

On 3-power torsion write P=wZ. As w has norm five this is a coordinate change. In (Z,Q), T₀=(Z−Q,3Q) and T₁=(3Z,5Z+Q). Read words in chronological order, with the first step acting first. For every word of length n≥1 predict a graph Z=sQ over E[3ⁿ]. The last two choices should be invisible to the kernel for n≥2. Predict 2^max(n−2,0) distinct kernels. Predict the intersection of two graphs to have size 9^min(n,j+2) if the first differing choice is after j shared steps. Equal words have the full graph.

Before execution derive the two slope recursions. Multiply exact signed integer matrices in forward order independently of that recursion at every depth 1 through 12. Check determinant, primitive row, graph slope and both equations for all words. Compare every unordered pair at each level using divisibility of graph differences. Through depth five exhaust the full scalar module (Z/3ⁿ)² to check the graph in one coordinate of the torsion basis. Use both original push tables over F7 to count distinct actual maps and kernel counts separately through depth 12. Preserve the first disagreement, including a word-order error. No operation comparison.

## S. Exhaust the rational action and isolate the first collision

From the archived columns generate the semigroup of permutations on all 121 rational pairs. Compare independently with 2 by 2 matrices modulo eleven. Each step has determinant 3, of order five. Thus each fixed depth has at most 1320 distinct maps and the entire image has at most 6600. Test whether both bounds are achieved. Explore exact-length frontiers through the first full determinant slice or a repeated frontier, with a limit of 100 levels. Retain each count and the first two distinct words of equal length with identical permutation. Check that they differ geometrically by exact signed integer matrices and compare their kernel residues. No exhaustive word expansion after collisions. Verify each represented matrix on every input. No solver claim.

## T. Agreement locus for the first collision

Predict that 01010 minus 10101 is [11] times N=((2,w),(b,−2)), with N²=[9]I in original elliptic coordinates. Check the formula and agreement counts on all pairs in each quartic eigenspace by direct addition-table replay. Their product gives the quartic locus because the maps respect the eigenspace split. Predict exactly 121 agreeing pairs over F49 and 1089 over F2401. Require a concrete disagreement over F49. Check injectivity of N on eleven-torsion in the companion representation and the fixed-vector count over all extension degrees through 60. Derive the full geometric kernel before execution. No solver comparison.

## U. Sharp detection by full 3-power torsion

At precision 3ᵐ compare matrices on the entire torsion module. Predict first same-length collisions at depth two for m=1 and at depth 2m−1 for m≥2. Prove separation using the prefix from R and cancellation of the last step modulo three. For sharpness use C=A₀−A₁, A₀ C A₁=3C, and A₀² C divisible by nine. Check exact-length matrix counts and the constructed colliding words at m=1 through 9. Require the candidate pair to separate at the next precision. Use a literal matrix product and a separate action on the two basis inputs. Compare an actual level-one collision with all archived three-torsion points. No randomized sampling, wall-clock or solver comparison. [pcc:unverified]

## V. Classify every pair at the first collision depth

Post hoc model suggested by U. At m≥2 let k=m−2. Predict every collision at length 2m−1 has the form prefix, one differing bit, reversed complemented prefix, two identical terminal bits. The last two bits mean a common two-bit word, allowing 00,01,10,11. There should be 2ᵐ unordered pairs and no larger classes. At m=1 both one-bit suffixes should collide on changing the first bit.

Group two-column actions by their full modular matrix independently of the predicted label. Require equality of the actual and predicted sets of unordered pairs. Use m=1 through 10, with level ten held out from U. Check a one-bit perturbation for every matched interior when m≥3. Test direct divisibility and separation at the next precision. Preserve every mismatch.

## W. Distinguish histories on both rational and torsion inputs

Combine S and V. Predict the first simultaneous collision at length six for m=1 and 2m+3 otherwise. The two possible central blocks are 00000 versus 11111 and 01010 versus 10101. Predict four pairs at m=1 and 2^(m+1) otherwise. Each should separate at the next ternary level. Raising the eleven-adic precision by one should separate exactly the alternating half. [pcc:unverified]

Enumerate all words at the boundary for m=1 through 8. Compare the product modulus against separate evaluations on the two basis vectors. Require every equal pair to agree with the predicted labels and no larger classes. Check the preceding level by testing for a common last bit of a colliding pair with equal prefixes after deletion. Any earlier equality would persist by appending identical steps. Preserve mismatches.

## X. Full agreement kernels without division by w

For W with m≥2 predict the difference is [c·3ᵐ] times an integral automorphism in original coordinates, where c is 121 or −11. Hence the agreement kernel should be exactly E[|c|·3ᵐ]², including away from the normalized chart. Exclude m=1 because a single terminal letter gives a different determinant. [pcc:unverified]

Test both families at m=2,3,4 over both quartic summands. Check the entire difference vector on every ordered input for every predicted word pair, with all four terminal words. Require determinant −1, 121 agreements in the plus part and 81 in the minus part, hence 9,801 quartic agreements per pair. Test both directions of the kernel criterion and preserve failures. [pcc:unverified]

## Y. One terminal letter

For the four W pairs with m=1, predict the residual determinant is −3 and its kernel is P=wQ on E[3]. On each of the two quartic summands require equality of the actual difference with the proposed integral formula on all inputs. Independently check the enlarged three-primary kernel on scalar pairs modulo nine by direct word action. Expect 27 scalar pairs and 729 geometric pairs there. [pcc:unverified]

## Z. Does any homomorphic retraction exist?

For E(F7) inside E(F7ᵉ), predict a homomorphic retraction exists exactly when eleven does not divide e. Positive controls use scaled trace. Negative control at degree eleven must exhibit a point of exact order 121 with nonzero rational elevenfold multiple. Verify the field modulus by Frobenius, the curve equation at each operation, the order by repeated addition and the trace independently of the scalar formula. Check all 121 points of that cyclic subgroup. No large field search. Try the first 128 polynomial-basis abscissas in increasing base-seven order, applying the prime-to-eleven cofactor after lifting. Fail if none gives a witness. [pcc:unverified]

## AA. Minimum exponent of a faithful target

For e=11ᵛu with u prime to eleven, predict every full-domain homomorphism faithful on E(F7) needs a target containing an element of order 11^(v+1). Predict equality is possible by tracing to degree 11ᵛ then projecting onto the eleven-primary part. For the elliptic product expect two independent copies. [pcc:unverified]

Check the companion matrix for v=0 through 6 and u=1,2,5,10,13. At one extra digit, require the determinant of π^(11ᵛ)−1 to have valuation exactly v+1. Verify on a primitive lifted eigenvector that the stated power fixes it at the predicted precision but fails one higher. Check relative trace and its scaling on that vector even when a second eigenspace becomes rational. Retain the actual degree-eleven witness as the coordinate control. [pcc:unverified]

## AB. Retractions on intermediate domains

At degree 110 test every subgroup of E[121] containing the rational line R. In the two lifted eigenbasis coordinates R is generated by (11,0). Predict 26 domains, 13 admitting a retraction. Six should be stable under Frobenius, three of them admitting a retraction. Of the 11 retractable domains of maximum size 1,331 only one should be stable. [pcc:unverified]

Enumerate quotient subgroups independently from cyclic spans and adjoining the first factor. For each preimage, test divisibility of the rational generator by eleven within that domain. Separately require an explicit additive formula fixing the rational line for each positive and a division witness for each negative. Verify stability directly. These are module controls only. [pcc:unverified]

## AC. Coordinate cost of admitting and projecting degree-eleven inputs

Work in the degree-eleven field of Z. Here the eleven-primary component is cyclic of order 121. For a=16341293 use k=a·(a⁻¹ mod 11), taking the least positive inverse. Compare computing [k]P and checking that its coordinates are rational against summing all eleven conjugates first and computing [k]P only on zero trace. Predict identical answers and fewer extension multiplications for trace first on the fixed rejection-heavy panel. A failure of the cost prediction is a valid result. [pcc:unverified]

Take the abscissa X+2 and square root from Z. Split this point into S=[a]P and T=[121]P. Require T nonzero of order prime to eleven. Use all 121 multiples of S, both alone and translated by T. Accept exactly the multiples indexed by 0 modulo eleven in each block. Check against repeated addition, retaining separate setup, positive and negative operation counts. Run project, trace, project with fresh field verification and coefficient setup. Include fixture construction separately each time. Count actual extension multiplications, field additions, scalar field scalings and curve-add calls including formula checks, Frobenius and inversion work. Exclude fixture labels from evaluator input. No timing or solver comparison. Use one release test thread on the local shared CPU, with the isolated evaluation bounded by 120 seconds and 2 GiB. Save raw outputs under ac.

## AD. Short trace and a quotient in the Frobenius ring

Use the AC panel and instrumentation. Form sums of 2,4,5,10 and 11 consecutive conjugates by shifting partial sums. In the ring with π²=−3π−7 compute U=Tr/(π−1) by exact coefficient division. Check its norm a, certify (π−1)U=Tr and require U to act by a unit on rational points. Use signed simultaneous binary multiplication on P and πP and rescale the rational result. Test short trace with the original scalar and with U, plus U before membership. For U first, check rational coordinates before rescaling. Repeat the first arm. Require all 242 outputs to match the same repeated-addition oracle. Predict fewer rejected multiplications for short trace than AC trace. Compare accepted costs separately. Use the same limits as AC. [pcc:unverified]

## AE. Independent translations and matched scalar arithmetic

Use three new translations [2]T, [3]T, [5]T from the AC point, verifying they are distinct and nonzero. Use all 121 offsets in each block. Test a leading-bit scalar ladder without a discarded final doubling. Apply the same leading-bit convention to U and double the admitted result once. Compare both with and without short trace on this new panel, repeating the first arm. Include all table preparation per query. Record setup and generation separately and report the accepted and rejected strata, without fitting a workload mix. Require identical outputs to repeated addition for every query. If a translation is zero or repeated, retain the failure. Predict direct U still has the lowest accepted multiplication count and the two short filters tie on rejected work. Same limits as AC. [pcc:unverified]

## AF. A projector across extension degrees

Write δ=π−1, e=11ᵛu with eleven not dividing u. Predict that πᵉ−1 is divisible in Z[π] by precisely δ^(v+1). Let Uₑ be this quotient. Predict the largest stable domain equals the set where UₑP is rational. On it normalizing Uₑ by the inverse of its rational scalar should retract to E(F7). [pcc:unverified]

Use v=0 through 6 and u=1,2,5,10,13. Compute in Z[π] modulo 11^(2v+3) so division loses at most v+1 digits. Compare Uₑ on both lifted eigenlines at precision 11^(v+1). For the second line check all fixed orders allowed by the valuation of μᵉ−1, capped at this precision. Check nondivisibility by one more δ. Require agreement with U at e=11 and test the case v=2 where the single trace quotient cannot recover a rational generator. Use the same isolated limits as AC. No full group enumeration at high degrees. [pcc:unverified]

## AG. Minimum degree among endomorphisms inducing the stable projection

Compare endomorphism degrees, independently of evaluation costs. In Z[π] minimize the norm of a+bπ at each nonzero residue a+b modulo eleven. Predict minimum four at residue two and hence minimum degree 4·16,341,293 for normalized projection in degree eleven. Test all ten classes twice, once with the quadratic form and once by multiplication matrices in a wider box. Check the degree-eleven quotient and all strictly cheaper postfactors on rational coordinates. No conclusion about computational optimality. Same limits as AC. [pcc:unverified]

## AH. Mixing two copies

For the product of two stable domains, require the normalized map to fix every rational pair and land in the rational product throughout the domain. Predict that the minimum isogeny degree is B²·m(r²) and compare with B²·m(r)² from two independent optimal factors. At e=11 predict multiplier seven instead of sixteen. This is a geometric degree test, with no timing or solver conclusion. [pcc:unverified]

Construct matrices in Z[π] reducing to rI modulo δ and with a minimum-norm determinant in residue r². For all ten residues check exact determinants, the action after the unnormalized quotient on all 121 rational pairs and failure of an off-diagonal perturbation. At e=11 additionally test both quotient images on all pairs of the 22 admitted coordinates from AC, requiring the original rational projections in both slots. Record the extra operations of the mixing step separately. Use the AC limits.

## AI. Project before or after the two cubic steps

Use all 121 rational pairs (P,Q) in four degree-eleven panels from AC. Translate by (O,O), (T,2T), (S+T,2T) and (S+T,S+2T). Expect the first two panels admitted and the other two rejected. Test chronological words 0, 1, 01, 10, 01010 and 10101. Compare projection before the chain, projection after, and projection before with a rational fast path. Apply the same direct quotient admission to both slots even on rejection, except that the fast path returns rational points immediately. Use original coordinates for the chain, with π evaluated by seventh powers in both orders. For projected inputs on the fast path replace π by identity. Check both slots against independent F7 group operations for every admitted pair. No scalar labels enter evaluation. [pcc:unverified]

Use fresh field and panel setup per arm. Charge all four field and curve counters, recording each panel separately. Repeat the first arm exactly. Predict lower rejection costs for early projection, no guarantee of savings on accepted translations and identical rational results for the alternating length-five words. Keep the AC time and memory bounds. [pcc:unverified]

## AJ. Where projection creates an equality

Use the two alternating length-five histories and the same four panels as AI. Compare unprojected coordinate outputs to each other before testing admission. Require raw equality exactly on the rational panel, check the difference vector against the T formula and require equality after admission on both positive panels. Never count two rejected evaluations as an agreement. Verify the 121 translated inputs have nonzero output difference erased by the projection. Require the formula on all 484 inputs and preserve failures. Same limits as AC. [pcc:unverified]

## AK. Agreement on the complementary subgroup

Let K be the prime-to-eleven summand of E(F7¹¹), of order a=16,341,293. Test that K is cyclic by trial division and explicit point orders. Try T first, then the first 128 base-seven abscissas of Z after multiplication by 121 if needed. Stop the coordinate claim if a generator is unavailable. Use the normalization P=wZ since wb=5 is invertible on K. [pcc:unverified]

Enumerate all binary histories of equal length through 13. Group by the entire rational action modulo eleven. For each unordered pair within each group compare the number of agreements on K² by two formulas, Smith invariants and the gcd of the two-row minors after adjoining a times the identity. Retain the first nontrivial agreement and a histogram at each length. Predict no identical actions on K² in this range. Treat nonzero agreements as an open question. Through depth nine independently propagate the actual columns (wT,O) and (O,T) in original coordinates, replacing T with the verified generator if necessary. Require the full equality partition to match the matrices. No random sampling, no timing or solver claim. Same isolated limits as AC. [pcc:unverified]

## AL. Resolve the order-23 agreement lines on coordinates

Use the order-23 generator V=[710491]T. Construct each one-step action as a permutation of the 529 actual ordered pairs of multiples of V using original coordinates and group operations. Compose permutations for every history through length thirteen, grouping independently by the 121 rational pair actions. For each colliding pair require its equality count on those 529 inputs to match the full K² count from AK. Check that the first partial agreement, chronological depth-nine indices 87 and 258, is the line P=−2wQ. Preserve both complete depth-ten pairs if confirmed. Test the full 710491 component via both coordinate basis columns for those two pairs. Same limits as AC. [pcc:unverified]

## AM. Independent actions on the two small components

Modulo eleven each letter has order five. Modulo 23 predict order eleven. Compute the exact-depth images of the eleventh powers on the rational group and fifth powers on the order-23 group. Require every such block to be identity on the other component. Predict saturation at a single depth of all 1,320 and 12,144 matrices of the given determinant respectively. Stop at depth 40 per component and retain a failure to reach saturation. Check the bound obtained by concatenating the two kinds of blocks. Distinguish a sufficient bound from an exact minimum for the joint problem. Verify block action directly on all 121 and 529 group inputs. Same isolated limits as AC. [pcc:unverified]

## AN. First full joint determinant slice

Test the exact set of joint matrices reachable at every length from zero through the first full slice, capped at 40. Reserve two dense arrays indexed by a determinant-three-power matrix over each prime field. Check every step by growing words on the left and on the right, requiring identical sets. Enumerate the local slices independently of the words, require each transition to be a bijection and verify the original basis matrices against the coordinate permutations. Stop if 16,030,080 is reached and record the first missing pair of the preceding length. Predict saturation strictly earlier than the sufficient bound 327. Same isolated limits as AC. [pcc:unverified]

## AO. Independent last-hole check

Use the normalized integer letters directly modulo 253. Split depth 31 into 15 and 16 and enumerate every half word without frontier deduplication. Test the four possible scalar pairs with determinant prescribed by depth 31. Predict exactly (5I,15I) is absent. Independently require witnesses for both one-letter continuations of that missing pair at 32. Test the recovered words on both actual basis columns on the two small subgroups. Verify the period 55 and check that no smaller nonnegative length through 85 except 31 has the required determinant. Same isolated limits as AC. [pcc:unverified]

## AP. Isolate the last prime component

Work on the largest stable domain D=R⊕K of the degree-eleven extension. For p=710491 verify primality by trial division and the order of three by direct iteration and powering. Predict the joint image on D² consists of every matrix triple on the order-11, order-23 and order-p components with determinant triple equal to the same power of three. Distinguish this union from any fixed-length result. [pcc:unverified]

Use the normalized A and B. Search BʲAⁱ in increasing i then j, both from 1 through 4096, for a nonscalar with a repeated eigenvalue modulo p. Raise it to an exponent annihilating both small components and its repeated eigenvalue, prime to p. Require the resulting matrix I+N to have nonzero N with N²=0. Conjugate by A or B and require distinct fixed lines. Verify both powers and their actions on the actual coordinate basis generated by [23]T, with direct original-coordinate iteration for the short search word. Stop direct iteration above 10000 letters. Retain failure if the search exhausts the box. No enumeration of the large matrix group. Same isolated limits as AC.

## AQ. Shorter isolated shears by conjugation

Start from M in AP before powering. Use the primitive order of three to move its fixed line onto the first axis by Bᵏ, and onto the second axis by Aˡ. Search at most one period per axis. Conjugate the resulting matrices by A⁵⁵ and B⁵⁵ respectively, then multiply by the inverse of the corresponding matrix. Predict two nonzero elementary shears, acting trivially on both smaller components regardless of the original small actions. Verify expanded positive run lengths, simultaneous reduction on all three primes, nilpotent directions, and arbitrary coefficients via further conjugation. Test coefficients 0,1,2,−1 and 17. Retain the isolated limits of AC. This is a word-length experiment only. [pcc:unverified]

## AR. Fixed-length coverage for three components

Reduce consecutive runs of the same letter modulo L. Predict each AQ base reduces to 4L and every scaled shear to at most 5L. Exhaust all scaling exponents, counting lengths and comparing the coefficient orbit to all nonzero elements. Verify matrix agreement before and after reduction on the two extremes, zero, and a deterministic stride of 997. Decompose determinant-one targets into at most four shears using both pivot cases. Test a fixed grid of products U(x)L(y)U(z) with x,y,z in 0,1,2,−1,17, plus upper triangular targets with diagonals 1,2,−1,17 and upper entries from the same grid. Pad to 20L, checking identity on both small fields, the large target and exact length. Retain the sufficient bound separately from the minimum. Same limits as AC. [pcc:unverified]

## AS. Single-period isolated shears

Search for length-L upper shear words by fixing the first column. Use chronological runs Bˣ Aʸ Bᶻ Aʷ Bᵛ Aᵗ with positive x,y,z in the first 512 multiples of 55. Determine w,v modulo L to return the first column to (1,0), require multiples of 55 and x+y+z+w+v<L, then take t as the remainder. Skip singular or scalar cases. Inspect at most 5,000,000 triples in lexicographic order. Preserve partial coverage if the cap binds. [pcc:unverified]

Moving k copies from the final A run to the start preserves length and small-group identity while multiplying the upper shear coefficient by 3ᵏ. Test whether such intervals cover all nonzero coefficients. Verify every accepted seed on all three primes, every coefficient by recurrence and regularly sampled rotations by direct matrix powers. Exchange A and B to test lower shears by conjugation. Same limits as AC, no timing claim.

## AT. Independent interval check and three-period correction

Rebuild the six recorded seeds without the AS search. Sort their starting exponents by walking the powers of three once. Verify that the circular intervals of rotations cover the period and check the endpoint witnesses by direct powers. Use the first length-ten collision pair from AL as alternative tails after a correction. Test that their first columns are independent on the large component. For each AR grid matrix M and both tails T use target T M A³². Choose a tail S so that S⁻¹ T M has nonzero lower left entry. Realize the correction between the prefix and S in exactly three periods. Check the resulting length and all three matrices, counting fallback cases. Same limits as AC. [pcc:unverified]

## AU. Matched normalized coordinate costs

Keep the two covering AS seeds identified in AT. Recheck their interval endpoints and coverage. For each direction and coefficient in 1, 2, −1, 17 and 355245, compare the rotated word evaluated by nonempty triangular runs with the single shear lifted by CRT to modulus N=11·23·710491. Use normalized (Z,Q) inputs from all ordered pairs of G, 2G, 7G where G is the verified complement generator plus a nonzero rational point. Verify its order by removing each prime. For each run compute m=(3ⁿ−1)/2 modulo N, using one leading-bit scalar multiplication and small additions. Use the same unsigned ladder for the lifted shear. Check against a separate binary point evaluation of the full matrix and repeat the first arm. [pcc:unverified]

Record field operation vectors for common setup, panel generation, each arm and oracle separately. Exclude integer coefficient preparation, history discovery, membership for unknown inputs and conversions outside normalized coordinates. Predict direct evaluation costs fewer field multiplications in both directions. A collapsed full word may simply use the same lift. No end-to-end or timing claim. Same limits as AC.

## AV. One rational output from two normalized coordinates

Fix E over the degree-eleven field and D the admitted subgroup. Enumerate nonzero rows modulo eleven up to scale. For each row (a,b) consider the domain of pairs (Z,Q) with aZ+bQ in D. Predict twelve distinct index-eleven domains containing D², pairwise intersection D², each admitting the specified rational row via the stable projection. Check maximality by testing division witnesses on the full group and identify exactly which rational encoding lines remain faithful. Use all 121 quotient pairs and all 121 rational offsets in the cyclic 121-primary model. Cross-check on actual points with nonzero complement translations. Require one representative chain for each row direction. Preserve negative cases including loss of the kernel line. This does not assert recovery of both coordinates. Same limits as AC. [pcc:unverified]

## AW. Lifts of a fixed rational readout

For a fixed normalized row modulo eleven predict exactly eleven homomorphic extensions on its AV domain. Normalize the unit pivot modulo 121. Search projective row transitions by right multiplication from (1,0) and record shortest depths for every normalized lift. Confirm with a separate chronological enumeration of actual words through that maximum, capped at depth 17. Preserve missing lifts if the cap binds. For each direction evaluate all lifted representatives on the transverse quotient generator in the domain and verify distinct outputs, both in the primary module and by actual translated point chains with post-normalization. Check the same rational row on both basis vectors. Same AC limits. [pcc:unverified]

## AX. Two readouts and one trace

With coordinates swapped for the vertical row let W=Z+bQ, where b ranges from 0 through 10. Compare independent stable projections of W and W+11Q to one projection of W followed by addition of Tr(Q). Both arms share W and return immediately if W fails. Use the direct quotient admission with leading bit, a leading-bit eleven multiplication and the short trace from AD. For each of the twelve directions take all 121 quotient inputs (x,y) with primary coefficients x+11y and y+11x and translations T and 2T before swapping. Repeat the independent arm, record setup and generation, and split accepted and rejected vectors by direction. Require identical outputs against the primary table and exact equality of rejected costs. Predict fewer accepted multiplications for the shared projection. Compare the two-output kernel against 11M in the full primary module on each domain M. Same AC bounds. [pcc:unverified]

## AY. Degree of a simultaneous geometric readout

Test the proposed preprocessor (Z,Q) ↦ (W,W+(π−1)Q) against the integer version (W,W+11Q) on the AX panel. Predict a degree-eleven separable isogeny, minimal among isogenies with the same rank-one rational restriction. Under the two stable projections predict second minus first equal to twice trace for the Frobenius version and trace for the integer version. Check equality of the resulting kernels, the rational line killed before projection, all accepted outputs and matching rejection without assuming full-pair rational retraction. Compare literal Frobenius, literal integer and shared trace on the same output basis by normalizing the second difference for the Frobenius arm. Charge that normalization. Repeat the first arm. Separate arithmetic from geometric degree. Same limits as AC. [pcc:unverified]

## AZ. Exact output basis and the determinant norm

In input coordinates (W,Q) require a geometric isogeny of E² whose outputs on D × H lie in D² and project exactly to (ρW,ρW+Tr Q), with no rational output change. Predict that the determinant acts as 11 modulo 121 on S, forcing minimal degree 121. More generally replace the difference by k Tr Q for k from 1 through 10. Derive a norm bound and enumerate all a+bπ with norm at most 121 using 4N=(2a−3b)²+19b². Retain every minimizing determinant for each k, check achievability by triangular matrices and verify each on all 121 primary multiples with a nonzero complement translation. Compare separately to the bound allowing rational postcomposition. Same limits as AC. [pcc:unverified]

## BA. Higher powers in the degree formula

For e=11ᵛ, v positive, use the cyclic primary model of order 11e. Take D to be the rational subgroup plus the prime-to-eleven part. Predict minimum geometric degree e times the smallest norm of α in Z[π] reducing to k·2⁻ᵛ at π=1 modulo eleven for the prescribed outputs (ρW,ρW+k Tr Q). Allowing a rational output change should reduce this minimum to e. Test v=1 through 10 and every nonzero k with Hensel lifting, a geometric sum by doubling and explicit determinant construction. Independently enumerate the unfactored norm disk through 11e for v up to four. Preserve the distinction between the primary model and actual point evaluation. Same local bounds as AC. [pcc:unverified]

## BB. Joint descent without a prescribed last projection

Now require the entire isogeny to realize the paired output on D × H. With e=11ᵛu, h=11ᵛ and U from AF of norm B, predict minimum B²h·m(k·2ᵛ/u) rather than multiplying the separate optimal geometric degrees. Use the largest stable domain D including the nonrational eigenline if present. Test v=1 through 6 and u=1,2,5,10,13 at each nonzero k. Independently divide the Frobenius numerator by δ repeatedly, check the residual scalar, construct a matrix with the required determinant and verify both basis columns in the cyclic module. Compare the degree ratio to separate preprocessing followed by AH. At e=11 and k=1 test the entire joint map on AX points from all twelve domains, including full admission and rejection, and compare operations against shared trace. Same local limits as AC. [pcc:unverified]

## BC. Distinguishing equal-degree minimizers

For e=11 and k=1 compare the two BB geometric maps in (W,Q) coordinates before any domain check. Predict equal determinants, distinct geometric kernels with intersection order 11B², and coincidence on the degree-eleven group precisely for W in D. Enumerate all 55² quadratic pairs on the curve, predicting equality exactly on the rational square. Check the degree-eleven coincidence criterion on 121² primary pairs with nonzero complement translations, using precomputed coordinate images. Independently test the two-torsion over the cubic field by the Frobenius permutation of roots of the cubic. Record kernel sizes, equality counts and separating examples. Same limits as AC. [pcc:unverified]

BC correction after e10530913. The quadratic and primary checks passed before the cubic equality assertion failed. The initial assertion required both maps to vanish. On two-torsion the two outputs in the difference basis are (0,Y) and (0,X) where X=UW and Y=TQ. Hence equality requires X=Y, which gives four pairs. Simultaneous vanishing still requires X=Y=0. Retain the original failure, change only the cubic equality oracle and its expected count, and replay all three panels. [pcc:unverified]

## BD. Classify kernels of the joint minimizers

After passing to (UW,TQ) and the output difference basis, predict that minimum-degree residual matrices reduce to diag(r,k) modulo δ and have unique determinant α of minimal norm m(kr). Check all 100 nonzero residue pairs. For m=1 predict a single kernel. Otherwise predict a field of size m modulo α and exactly m+1 kernels. Check separability including norm seven. Starting with the BB matrix, use right elementary shears trivial modulo δ, verifying determinants over the quadratic order and counting distinct lines and pairwise intersections in the residual field. Compare the case (2,1) to BC. Distinguish kernels from maps. Same limits as AC. [pcc:unverified]

BD correction after 7bd21ff5f. The lower-then-upper right product reached four instead of five lines over the field of four elements. The base second column vanishes modulo α, so the first lower shear has no effect there. Reverse the order. The residual row is now proportional to (1+xy,x), covering (1,0) and every (z,1). Repeat without changing expected counts. [pcc:unverified]

## BE. Splitting fields of minimum kernels

For e=11ᵛu with v positive, determine the least extension degree over F7 making every point in a minimum kernel rational. Distinguish individual point rationality from Frobenius stability of the subgroup. Predict degree e when m=1. For m>1 write t for the order of π modulo α and ℓ for the characteristic of the residue field. Predict lcm(e,t) if t does not divide e and eℓ otherwise. Derive a criterion using the Frobenius sum on the residual line. Test e=11,22,33,44,55,66,110,121 and all ten residues, checking the first vanishing sum directly against the closed formula. Independently verify divisibility of πⁿ−1 by Uα and Tα using modular quadratic-order arithmetic at multiples n of e, with negatives below the claimed minimum. Include the cubic two-torsion from BC. Same limits as AC. [pcc:unverified]

## BF. Isomorphism type versus embedded kernels

Predict all BD kernels at fixed e and residue are isomorphic over F7 despite their different embeddings, with Smith factors U and αT over Z[π]. Prove the unit ideal criterion and check it for representatives of every residual line at e=11 for every nonzero k. Independently compare counts of fixed points via the integer presentation of the two-dimensional map and via the two Smith factors. Use extension degrees 1 through 12 and 22,33,44,55,110. Include agreement of the first full counts with BE and distinct embedding witnesses from BC. Same AC limits. [pcc:unverified]

## BG. Polarization at the minimum degree

At e=11 fix the input pair (W,Q) and the output pair (ρW,ρW+kTQ) in those bases. Test both product and mixed Jacobian polarizations on each side. Predict the square-degree obstruction leaves only k=3,8. With U removed, enumerate all matrices M with M† Hout M=11 Hin and the BB restrictions modulo δ on the first column and modulo δ² on the second. Require exact determinant and off-diagonal equality. Use 3H(x,y)=N(3x+w y)+N(y) for the mixed form, w=π+2. Keep empty cases and compare with counts before imposing the descent conditions. Findings involving the Jacobian are conditional on the geometric pairings. Same AC limits. [pcc:unverified]

## BH. First higher polarized multipliers

Test all four fixed form pairs for the ten nonzero differences at e=11. The determinant is divisible by δ, so the residual multiplier is divisible by eleven. Enumerate multiples eleven through 1,210 inclusive, stopping a form pair early if all ten first occurrences are established. For each column shell use separate norm buckets and complete the square, filtering the first column modulo δ and the second modulo δ² before testing the cross pairing. Verify every witness by determinant norm and residue, retain a first matrix, record all unresolved cases and check BG counts of passing first columns with valid cross pairing at eleven. Same AC time and memory limits. [pcc:unverified]

## BI. Determinant reconstruction

Independently recover the 38 BH first occurrences and extend the two missing cases to h≤5,500. Use 2G instead of 3G for the first mixed column and enumerate all determinants of norm h² via the integer square test. For first column (a,c) and its Hermitian dual row (f,g) let L=fa+gc and t be the required cross term. Reconstruct b=(ta−g det)/L and d=(tc+f det)/L by exact division. Verify both columns, determinant and residues. Compare each first occurrence against BH and retain explicit witnesses. Keep the two unresolved cases if the cap binds. Same limits as AC. [pcc:unverified]

## BJ. Separable polarized minima and the mixed trace pair

Repeat BI through residual multiplier 5,500 with nonzero determinant differential. Compare every first occurrence and retain unresolved entries. Independently replay the completed-square method through the largest newly required h, capped at 2,200. For k=1 mixed-to-mixed evaluate the displayed BI matrix and the first separable witness on the AX panel. Charge both against the shared trace control including all rejections, recording verification separately. Verify the displayed matrix by direct Gram, differential and primary checks. Require both to realize the same prescribed rational pair on admission. Same AC limits. [pcc:unverified]

## BK. Polarized chains with a single multiplier-eleven step

Search mixed-to-mixed descent realizations assembled from one residual similitude of multiplier eleven and otherwise multiplier-three steps. Use both intermediate forms. Enumerate the exact step sets by Gram conditions including the known cubic matrix ((1,−w),(0,3)) from product to mixed. Starting with all multiplier-eleven steps, grow chains by one compatible cubic step at either end, deduplicating by the two forms and full matrix evaluated at π=23 modulo 121. Scan up to six cubic steps with a cap of 200,000 states per layer. Stop before using an incomplete layer to assert minimality. Check all ten output differences at each complete layer. Save first words, verifying their complete Gram equations and primary congruences over the order. If incomplete, retain the partial result. Same AC limits. [pcc:unverified]

## BL. Shortest polarized chains by one-sided extension

Search chronological paths from the mixed form through at most sixteen cubic steps and exactly one multiplier-eleven step. Before that step retain the current form, the second column modulo 121 and determinant modulo eleven. After it discard states whose second column is nonzero modulo eleven. Retain the form, first column modulo eleven and second column modulo 121. Prove sufficiency, compare all depths through six to BK and test the determinant constraint 4k=±3ⁿ modulo eleven. Stop if every k has a first witness. Verify each selected full product and Gram identity. Same limits as AC. [pcc:unverified]

## BM. Does the cubic alphabet suffice?

For each source form enumerate isotropic lines over O/(3) and compare them with kernels of the exact cubic transitions. Test that the scaled polarized adjoint of each transition is integral with image modulo three exactly its kernel. Enumerate all two-by-two matrices over the field of nine elements for both source and target forms with both Gram and reversed adjoint products zero. Each must right-divide by some cubic transition in the sense that its product with that scaled inverse vanishes modulo three. If coverage holds, prove that any integral similitude of multiplier 11·3ⁿ factors through n cubic steps and a final multiplier-eleven step. Independently recover all first depths using this fixed position. Same limits as AC. [pcc:unverified]

## BN. Eventual exact depth for projected actions

For the fixed-last search at depths zero through twelve, count the invertible projected actions by endpoint and determinant. Use the first column modulo eleven and the second divided by eleven modulo eleven. Compare each of the four slices with 1,320 matrices. Check full-rank results against the unrestricted bridge position for depths through eight. Predict both signs and forms saturate from depth eight. If full, prove persistence by extending with compatible cubic steps into each endpoint. Keep singular counts separate. Verify whether the determinant condition alone suffices for the ten mixed targets from depth six onward. Same limits as AC. [pcc:unverified]

## BO. Literal polarized chains on points

Replay the first BM mixed k=1 witness, indices 21,5,30,13,33,23,0,17,7,167, on the AX panel. Verify the exact product. After W admission evaluate UQ and compare literal chronological steps, the collapsed geometric matrix, and reduction to the known Frobenius eigenvalue on the primary group. All three must match the shared trace control. Apply signed leading-bit ladders, share Frobenius images within each matrix, avoid multiplying zero and repeat the first arm. Check each prefix against direct action of the cumulative matrix in the primary module outside the arithmetic counters. Record separate rejection and admission vectors, common setup and verification. Same AC limits. [pcc:unverified]

## BP. Primitive polarized chains at three

The BO2 matrix has all entries divisible by three. Repeat the multiplier-eleven-last search for all ten targets, requiring the composite matrix nonzero modulo three. Track the image line of the cubic prefix over the nine-element field, discarding a transition precisely when it kills that line. Show why this extra state suffices and why the final step does not affect primitivity. Check all first witnesses over the order and compare to BL, through at most twelve cubic steps. Retain any delays or missing cases. Count the common powers of three in all BM witnesses as a separate control. Same limits as AC. [pcc:unverified]

## BQ. Counting geometric maps instead of words

Select the first outgoing cubic transition per source and kernel line. Enumerate primitive prefixes by never killing the previous image line. Pair each with every compatible multiplier-eleven final step into the mixed form. Check the predicted 4·3ⁿ⁻¹ prefixes at every positive depth through ten, with no repeated full matrices. Recover nonprimitive maps at depth n by adding multiples 3ʲ of the primitive maps at depths n−2j. Tabulate distinct geometric matrices per target and content, verify Gram and determinant constraints for each accepted matrix, compare the resulting primitive minima with BP and ensure the earlier BM witnesses occur. Same limits as AC. [pcc:unverified]

## BR. Kernel coincidences in the shortest polarized families

Classify the 260 BQ matrices by embedded kernel. Predict equality for opposite signs via the mixed reflection ((1,0),(−conjugate(w),−1)). Check that it is integral, isometric and gives a bijection on the two lists for each depth. Enumerate mixed isometries and test whether any nonidentity fixes the rational square. Independently test every same-depth pair via integrality of the second matrix times the polarized adjoint of the first divided by the multiplier. Verify predicted Smith factors after removing U using integer lattice index and the determinant. Preserve a failure if the proposed equivalence misses any pair. Same limits as AC. [pcc:unverified]

## BS. Kernel intersections and shared cubic prefixes

For the primitive shortest matrices take one representative of each reflected pair, selecting k=1 through 5. Recover canonical cubic paths. At equal depths predict that the residual kernels intersect in exactly 121·9ˡ points, where l is the length of the common initial cubic path. Test independently by stacking the two matrices over the quadratic order and computing the index of the row span with integer minors. Verify the common eleven-primary kernel and whether distinct pairs always have distinct cubic paths. Report per-depth histograms including empty strata. Restoring U multiplies all intersection sizes by B². Same limits as AC. [pcc:unverified]

## BT. Arbitrary content and field separation

Take all 130 sign representatives at possibly different depths n and m. Let i,j be the common powers of three in the two matrices and l the common length of the canonical primitive prefixes after removing those powers. Predict residual intersection order 121·9^min(n,m,i+j+l). Check all 8,385 pairs by stacked minors. Independently compute the first level s where their embedded kernels on E[3ˢ]² differ by reducing the stacked and individual Smith data. Check the least extension degree 4·3^(s−1) from the Frobenius recurrence. Record any pair not distinguished by level ten. Same limits as AC. [pcc:unverified]

## BU. Direct torsion witnesses

In the free module over O/(3ˢ) construct generators for each residual kernel at levels one through eight using a primitive row and its perpendicular vector. Account for scalar content and include the second generator needed after the determinant vanishes to insufficient order. Verify generator images directly. Compare pairwise inclusion in both directions with BT without using canonical paths or Smith data to decide the inclusion. Record the number of equivalence classes at each level, the two latest separating inputs and the earliest level where the full matrix actions are all distinct for the 130 chosen signs. State distinctions between actions, kernels and geometric points. Same AC limits. [pcc:unverified]

## BV. First fields distinguishing complete actions

For the same 130 sign representatives, compare both the residual matrix and the complete isogeny with common scalar U over every extension degree one through twelve. Two entries agree as maps on the whole finite curve group exactly if their difference is divisible by πⁿ−1 in O. Use conjugate multiplication and norm reduction for canonical classes. Check the first field distinguishing all maps and record the number of pairs first distinguished at each degree. Validate the quadratic case on the full set of elliptic curve points with both coordinate axes. Preserve any collisions and separate action equality from kernel equality. Same limits as AC. [pcc:unverified]

## BW. Which degree-eleven differences are observable?

For the BV sign representatives restore U and evaluate on H² and D × H using π=23 on the cyclic component of order 121. Classify action counts per k and jointly. Count equalities of pairs by the rank of the two difference rows modulo eleven after removing the common rational residue. Independently enumerate all 121 residue input pairs and check their coincidence counts. Determine the maximum number of different outputs attainable on one input and exhibit a smallest input set distinguishing all distinct actions on each domain. Use (W,Q) coordinates, no change to required outputs. Same limits as AC. [pcc:unverified]

## BX. Full action evaluation on coordinates

Take all 130 representatives and four coefficient pairs (1,0), (0,1), (1,4), (11,1), with nonzero complementary offsets t,2t as in BO. Verify every output against the primary coordinate table. Compare residual matrix evaluation after U on each input, direct residue scalars after both U evaluations, and the BW formula using ρW, TW=(π−1)UW and the short sum TQ. Charge setup and generation separately. Use independent fresh calls, replay costs and report totals per pair in the existing field counters. This evaluates unrestricted maps with no membership test or rejection by design. No extrapolation to the earlier admission comparison. Same limits as AC. [pcc:unverified]

## BY. Full lifts of the prescribed actions

Require exact equality with (ρW,ρW+kTQ) on H² for each nonzero k modulo eleven. This fixes the entire residual matrix modulo 121, including the previously free first-column digits. Test all mixed-to-mixed depths zero through fifteen using a split cubic word and one final multiplier-eleven step by BM. Deduplicate partial products by endpoint form and full residue. Invert the early product modulo 121 to match the later product. Recompose every positive match from integral steps, verify both forms and residues, and compare the first depths with BL. If a depth is missing retain the lower bound. Same limits as AC. [pcc:unverified]

## BZ. Independent lower bound and higher depths

Rule out equality at the earlier BL minima by checking the complete BR set against both first-column digits. Independently try to construct witnesses for N at depths 11 through 20. Use cubic inverses via polarized adjoints and grow possible residual targets from the input side by right division. Compare to products built from the last step, with a split differing from BY where feasible. Recheck each integral witness and determine whether scalar padding by 3⁵, of cubic depth ten, proves the full depth criterion. Use the period of three modulo 121. Same limits as AC. [pcc:unverified]

## CA. Cost of the first unrestricted words

Use the ten shortest BY words, fixed before timing, and the same four pairs and offsets as BX. Replay all prefixes in coordinates against the primary table after both U applications. Compare literal execution with evaluation of the composed matrix, the reduced scalars 2 and 22k after U, and 2UW with kTQ by short trace. Charge setup, generation and verification separately. Repeat fresh calls to check counters. No rejection applies. Same limits as AC. [pcc:unverified]

## CB. Recover the mixed polarization independently

Avoid gamma, saved class tables and prior cross-pairing hypotheses. Check the original cubic H₃ and both quadratic maps as rational functions on the smooth sextic over F7. Compute pullbacks of dx/y and use the two quotient involutions to recover the differentials of h p₁* and h p₂*. Bound the sum of their degrees by the polarized splitting identity. Enumerate every order element allowed by that bound and retain all pairs compatible with the differentials and exact degree sum. If unique, deduce the mixed Gram matrix and universal inverse as homomorphisms. Identify external geometric facts used and any unresolved relation for K. Same limits as AC. [pcc:unverified]

## CC. Identify the second row from the complementary cover

Repeat the CB calculation for the complementary cubic using only its displayed numerator, denominator and ordinate. Record every differential-compatible pair. To distinguish them compute the first push on the p₁ fibre of (1,3), including the infinity subtraction. Confirm the resulting two columns after the quadratic splitting against 3r−conj(w)h. Prove equality of induced morphisms by cancellation on the splitting isogeny. Distinguish this from equality up to translation on the curve. Same limits as AC. [pcc:unverified]

## CD. Exhaust the smallest elliptic covers

Enumerate pullback vectors of mixed lengths one through three, both by shell and by the two quadratic push coordinates whose norm sum is twice the length. Retain precisely the split pairs yielding integral coordinates in the proven mixed basis. Identify the four known covers up to sign, any additional vectors, and every pair attaining a basis. For each degree group compare pullback and push directions on rational eleven-torsion and count orthogonal pairs. Distinguish maps up to translation and sign from multiple representations. Same limits as AC. [pcc:unverified]

## CE. Minimum cover degrees for every rational direction

For the twelve lines of the rational plane in the mixed coordinates, determine the first degree of a pullback and of a push separately. Require primitive columns, checked by ideal index. Record the first occurrence without that constraint too. Check all shells in increasing order through degree 30 or full coverage on both sides. Report minimum degrees, multiplicities up to sign and representatives. Compare with the split enumeration and test whether each minimum can be paired with a second primitive column of degree at most 30 giving a basis. No optimality claim beyond the search where coverage fails. Same limits as AC. [pcc:unverified]

## CF. Prescribe both directions on the same cover

Use the oriented primitive columns and the mixed adjoint row. Classify all 144 ordered pairs of rational pullback and push directions by their minimum common degree through 66. Check the reciprocal column obtained by rotating the adjoint row by ninety degrees. Verify its degree, integrality, double application, and induced symmetry of the minima. Test whether the twelve incidence pairs, where the row kills the column, occur precisely in degrees divisible by eleven among the representatives. Preserve any unreachable cases. Same limits as AC. [pcc:unverified]

## CG. Chaining the incident covers on the rational plane

For each primitive degree-eleven cover let A=I+vR(v) on the Jacobian. Prove the integral determinant formula and distinguish the degree of A from that of the cover. On rational eleven-torsion check that A is a nonidentity transvection. Enumerate the subgroup generated by one forward application per letter, identifying duplicate actions. Compare minimum word lengths, diameter and distinct line reach with the corresponding alphabet including inverse letters and then the larger forward alphabets allowing degrees 22 and 33. Require concrete cover witnesses, check every product determinant modulo eleven and verify the minimum-degree threshold for generating the whole group. Compare against direct integral lifts where possible. Word counts do not measure evaluation work. Same limits as AC. [pcc:unverified]

## CH. Evaluate the incident words on actual rational classes

Take the six degree-eleven actions and the first diameter-six word in breadth-first order with lexicographic mixed matrix letters. Use all 121 rational classes, including the identity. Work via the split pushes (l,r) and reconstruct by half of the summed pullbacks on the odd-order plane. Compare three fresh divisor-to-divisor evaluations. The first adds the rank-one correction by Cantor composition at every step. The second retains split elliptic coordinates through all rank-one steps. The third applies the precomposed rational matrix once in split coordinates. Use the same centered scalar routine. Check actual reduced divisors at every prefix against an independent mixed table, and replay counters. Record setup, verification, additions, multiplications and included inversions, separating fixed matrix generation and excluding word discovery from online costs. Same limits as AC. [pcc:unverified]

## CI. Short shared addition programs

Work in the eleven-element coefficient field with two input points. Allow unlimited storage, free negation and one new sum or difference per step, including doubling. Breadth-first enumerate sets of nonzero coefficient vectors up to sign through depth six or full coverage. Deduplicate sets, retain reproducible predecessor programs and test all 1,320 determinant-one targets for simultaneous availability of both rows. Check witnesses by replay. Record minimum lengths or lower bounds, explicitly including the seven CH split matrices. Cap at two million states. The abstract model excludes the cost of signs and exceptional additions. Same limits as AC. [pcc:unverified]

## CJ. Actual costs with shared sums

Use the first CI programs without selecting for exceptional cases. Check all 1,320 matrices on all 121 elliptic pairs against independent centered rows. For the seven CH targets reproduce direct full class costs, compare with a shared-program arm and check output divisor equality. Charge signs explicitly via base subtraction, repeat the seven full costs and count strict multiplication wins, ties and losses across all matrices on elliptic pairs. Separate class generation from arithmetic and exclude integer program search as fixed setup. Same limits as AC. [pcc:unverified]

## CK. Remove avoidable work from the scalar controls

Keep CJ's signed programs unchanged. Compare against two stronger controls on all determinant-one matrices and 121 input pairs. Skip zero coefficients and direct copies without checking unused sums. First use independently centered binary scalars. Then share positive scalar prefixes per input across both rows, cache negatives and use literal copies for unit terms. In the second control include a choice of addition chains for five via doubling twice and adding one or doubling, adding one and adding two. Select a per-matrix minimum by total multiplication count over the full panel, never per input. Check equality and give win, tie and loss counts by CI depth plus all seven CH rows. Verify the corresponding full class totals by adding the common conversion cost only after proving it independent of the invertible matrix. Same limits as AC. [pcc:unverified]

## CL. Exact sign scheduling on fixed programs

On each CI program exhaust both orientations of every sum. Model a sign change by storing the opposite orientation on first demand, at most once per stored nonzero form. Include final output signs. Prove the aggregate negation charge on all 121 inputs and use it to minimize the signed cost for this fixed dependency graph. Compare optimized schedules with the stronger CK control by depth, and verify the predicted costs by actual point replay. Keep repeated matrix setup separate from point evaluation and preserve ties and losses. Same limits as AC. [pcc:unverified]

## CM. Global weighted minima in the fixed point model

Use the fixed point addition and negation primitives and uniform aggregate over the 121 split pairs. No branching on input values outside those primitives. Classify addition cost by independent, double or other proportional arguments. Measure on representatives and prove the aggregate rule. Minimize charged multiplications over all straight-line sum and difference programs for the seven CH targets using exact dependency enumeration, sign scheduling and a lower bound per new class. Check whether the bound excludes seven or more additions. Exclude unused sums and outputs obtainable by removing redundant repeated classes. Recheck every best program by direct coordinate evaluation and compare to CL. Distinguish uniform aggregate from pointwise or general algorithm optimality. Same limits as AC. [pcc:unverified]

## CN. Sparse Frobenius expressions for the degree-eleven projection

Return to H and the stable domain D. Search signed linear combinations of π⁰ through π¹⁰ with minimum total absolute coefficient weight. Compare the exact 2U action on H with every lift 2U+jT, j modulo eleven, agreeing on D. Use reduction in the order modulo π¹¹−1 and meet two signed sums of weight at most six each. Record lower bounds if weight twelve does not suffice. Verify every solution by exact divisibility, and interpret the search limit in terms of sums of conjugates only. Check that all successful lifts give the same rationality test on H. No cost or solver inference from sparsity. Same limits as AC. [pcc:unverified]

## CO. Exact sparsity by cyclic coefficients

Use 2U−11T with ascending coefficients (1,5,5,3,1,−1,−3,−5,−7,−9,−11) as a seed in the cyclic order. Vary all eleven integral carries against the relation 7+3π+π²=0 with cyclic subscripts. Bound the absolute maximum carry by (weight+11)/3. Search budgets up from twelve through at most 30 using partial absolute sums. Enumerate the full minimum layer and check it by order divisibility and transport to the ten other lifts. Count minimizers, support sizes and maximum coefficients. Preserve the lower bound if no solution occurs. Same limits as AC. [pcc:unverified]

## CP. Can five group additions suffice?

Allow free copies, negations and arbitrary powers of π on H. By CO any five-addition solution must have dependency depth five. Enumerate normalized chains of five steps, each adding the latest result to a shifted signed previous value, including itself. Track the induced scalar on K via U and on R via coefficient sum modulo eleven. Require zero on K and ±1 on R. Check all surviving normalized words on H modulo π¹¹−1 and record counts and representatives. Include the known weight-seventeen expression as a positive residue control. Same limits as AC. [pcc:unverified]

## CQ. Test the six-addition boundary

Enumerate four arbitrary normalized additions. By minimality the final addition uses the fifth value. If the fifth addition does not use the fourth, the final one must use it and reassociation can place it in the fifth. Thus normalize the last two steps to consume their immediate predecessors. Index Frobenius orbits on K to find a cancelling final operand, checking the rational coefficient separately, both signs and the self case. Validate positive witnesses by exact order divisibility. Verify counts of all tested prefix levels and the orbit table. Report absence or a six-step construction. Same limits as AC. [pcc:unverified]

## CR. Construct a matching upper bound

Use the normalized full-depth five-step space of CP in a fixed arithmetic progression starting at index 0 with increment 104729 modulo 152193195. For at most three million sampled prefixes try every normalized predecessor-consuming sixth addition. Use signed orbit labels to recover a possible final addition as in CQ. Stop after 32 valid words or the stated cap. Verify each successful word by expanding its cyclic coefficients and checking exact full-group divisibility and rationality. Report the shortest total shift count among sampled words, breaking ties by negative signs and then word order. This is a construction only. A miss gives no stronger lower bound. Same limits as AC. [pcc:unverified]

## CS. Literal seven-addition replay

Use CR's selected word exactly. Check its unreduced order element, the output of every step on actual points by an independent oracle, membership and the final primary coefficient. On the AE fresh panel compare direct word and trace-first word against the earlier direct quotient and trace-first quotient with identical setup, rejection, coordinate check and fixture. Keep Frobenius by seventh powers and charge signs. Do not reuse shifts between the trace and word for this first comparison. Report accepted and rejected field counters separately, repeat for determinism, and account for oracle costs separately. Same limits as AC. [pcc:unverified]

## CT. Minimize the Frobenius work for the fixed word

Retain CR’s seven-step dependency graph. Allow independent cyclic rotations of intermediate points, sign changes and caching of all positive Frobenius iterates. One paid shift maps an available point to its next iterate. All shifts must use forward powers modulo eleven. Determine the minimum number of shifts for an unrestricted final lift, for exact 2U on H, and for the same two objectives when P and πP are already available. Require a certificate of minimality by exact dynamic programming or bounded enumeration and validate every schedule by coefficient expansion. Record the difference between freely rotating the final lift on D and restoring it on H. No arithmetic cost inference until matched replay. Same limits as AC. [pcc:unverified]

## CU. Share the trace test with the projection

Compare on the unchanged AE panel. Use direct cached seven, trace via T₁₁=P+πT₁₀ tested by equality with −P, and a trace test sharing X₁=P+π³P with the projection. Compute T₆=X₁+πX₁+π²X₁ and test T₆+π⁶T₆=P since T₁₂=T₁₁+P. On acceptance retain both πP and X₁ and any intermediate Frobenius shifts already computed. For matched controls use equality-based admission before the quotient and the previous trace-first word. Charge input, setup, accepted and rejected cases and repeat all arms. Record the break-even accepted fraction for the measured class averages, keeping workloads explicit. Same limits as AC. [pcc:unverified]

## CV. Lower bound for one-equality membership

Can a single equality between two computed points test D with fewer than four group additions? Search all normalized circuits through four additions including the final subtraction. A nonzero map with kernel D must be zero on K and a nonzero multiple of eleven modulo 121 on S. Check the trace as a positive control. Retain any counterexample and distinguish this model from coordinate tests or multibranch algorithms. Same limits as AC. [pcc:unverified]

## CW. Minimum forward shifts for a minimal equality test

Enumerate normalized five-step differences with the last two steps consuming the immediately previous result, by the same reassociation as CQ. Reconstruct cyclic coefficients of every successful kernel test. For a schedule with t forward Frobenius applications any retained term has an exponent between zero and t before cyclic reduction. Use the shortest cyclic interval covering the support, invariant under normalization, as a lower bound on t. If a successful word escapes the ten-shift bound, preserve the word and test whether it can be scheduled with fewer than ten shifts. Verify a concrete equality at the best upper bound. Same limits as AC. [pcc:unverified]

## CX. Share an optimal comparison with the first projection step

Form X₁=P+π³P and V=X₁+πX₁+π²X₁. Test V=−π⁵(V−P), using T₁₁=V+π⁵(V−P). Cache πP, X₁ and π²X₁ for the word. Compare with the four cached or equality arms of CU and the direct quotient on the same AE panel. Charge setup, accepted and rejected costs and all signs. Repeat on the earlier panel including zero shift, and keep its conditioning separate. Check every returned point and compute the acceptance thresholds for each fixture. Distinguish optimal work counts from implementation-dependent field costs. Same limits as AC. [pcc:unverified]

## CY. Joint reuse after comparison

Recover all 1,530 CW successes. For each, restrict the input and four computed maps to D. Identify results up to Frobenius shift and global sign by the scalar pair on K and R, and merge identical available sets. Record set sizes, self comparisons and overlap with the seven CR intermediates. Bound additional additions needed after admission using CQ. Preserve any exceptional comparison not permitting removal of its fourth computed value. Same limits as AC. [pcc:unverified]

## CZ. Test four further additions for every minimal comparison

Starting from each of the 140 available sets of CY, allow arbitrary signed Frobenius shifts. Try two arbitrary sums, a third consuming the second and a fourth consuming the third, using the CQ reassociation and the CY lower bound. Index signed scalar orbits to test whether the last K component can cancel while R becomes ±1. Check final arithmetic for every match. Retain one representative per successful set with its comparison and tail. Preserve the lower bound if none succeed. Same limits as AC. [pcc:unverified]

## DA. Search for a five-addition continuation

Take the CY sets in sorted order. For each try the first 16,384 triples of predecessor-consuming sums in fixed pseudorandom order with replacement, using one continuous xorshift64 stream seeded with 19 (shifts 13, 7, 17). Each choice indexes the 22m−11 normalized latest-consuming options modulo their count. Exhaust the fourth latest-consuming sum and test a fifth by signed orbit filtering as in CZ. Stop at the first successful triple and retain its key, comparison and tail with scalar replay. A miss is inconclusive. A hit still requires independent replay on coordinates and accounting for shifts. Same limits as AC. [pcc:unverified]

## DB. Exhaust the last three sums without internal reuse

After two arbitrary additions to a CY key, suppose the last three additions form a tree with four leaves among the six available values. By associativity split it into two pairs. At least one uses the second new value, else CZ applies. Normalize signs and shifts independently on each pair and look for equal signed K orbits with corrected R difference ±1. Treat zero K separately. Use each unordered pair of independent first additions just once, skip redundant equal operations and retain all dependent second sums. Search within each prefix using exact orbit identities. Stop on the first hit with explicit replay or count all second prefixes and latest-consuming pairs. Compare the counts to the syntactic formula. Same limits as AC. Defer reuse of either internal node to DC. [pcc:unverified]

## DC. Recover and schedule the five-addition witness

Recover all comparisons giving the DB key. Enumerate forward rotations as in CW, minimizing admission shifts first. For those attaining the minimum, allow either compared value as a source after admission, retaining all its cached shifts. Enumerate rotations of A, B, both pair sums and the final difference. Minimize further shifts on this graph, with free signs. Verify a winning schedule by expanding cyclic integral coefficients on the original input and evaluating in the quadratic order. Demand a nonzero multiple of trace on the primary generator for the comparison and one of the eleven retraction lifts for the result. Save the oriented schedule for coordinate replay. Same limits as AC. [pcc:unverified]

## DD. Replay the scheduled nine-addition projection

Implement the winning DC wires on the fixed coordinate fixture with cached successive Frobenius images, comparing without an extra point addition. Repeat both original and AE panels twice against CX shared ten, the direct cached word and the quotient. Include setup, fixture and point checks as before. Report both acceptance classes and the full totals even if the saved addition costs more after charging shifts. Same limits as AC. [pcc:unverified]

## DE. Can a five-addition tree follow a ten-shift comparison?

Enumerate the CW comparison rotations, retaining every CY key admitting a four-addition ten-shift test. For each qualifying key rerun DB until its first witness or exhaustion of that key. Record at most one hit per key with explicit last-step replay. Check the exact count of latest pairs for each miss. Reuse the DB loop with the original first-hit control intact. A miss only excludes trees in the final three steps. A hit needs independent scheduling before any cost claim. Same limits as AC. [pcc:unverified]

## DF. Preserve both primary components without rejecting inputs

Use the eleven lifts of ρ on H. Determine exactly which are idempotent and which lift projects H onto the full order-121 subgroup along K. Test the predicted lift ρ+6T=π³ρ modulo π¹¹−1 by quadratic division, all primary residues and the generator of K. Check the complementary map and reconstruction. On explicit coordinate panels include the previously rejected inputs. Compare extracting both components by the seven-sum word followed by three shifts and subtraction, the corresponding scalar CRT projector using a leading bit, and direct multiplication by the existing cofactor followed by normalization. Charge identical setup and fixtures, output verification, all additions and shifts. Report the scope of preservation of scalar relations separately from the rational retraction and solver costs. Same limits as AC. [pcc:unverified]

## DG. Schedule both DE trees after exactly ten shifts

For each DE witness enumerate every comparison with that key, every ten-shift orientation, and every signed source representation including the compared copy. Optimize the tail rotations with caching as in DC. Check each winning lift in the quadratic order. Preserve both schedules for matched coordinate replay. Claim minima only for these exact graphs. Same limits as AC. [pcc:unverified]

## DH. Replay the two ten-shift admissions with five more sums

Compare DG's two oriented programs against CX, DD and the direct cached word on both panels twice. Cache repeated shifts and signed values. Include the same setup, fixtures and verification. Predict equal rejection multiplication totals to CX, and a lower acceptance multiplication cost for the first DG program because two more shifts should cost less than one addition. Compute any updated acceptance threshold from the matched totals. Same limits as AC. [pcc:unverified]

## DI. Explain the fixture reversal by exact order classes

Use a generator of H and verify full order by removing each prime factor. Take a representative of each order 11^i·23^j·710491^k for i from zero to two and j,k from zero to one. Compare CX, both DG trees and the direct cached word on coordinates with operation counts. Check a second generator of each nontrivial subgroup. Justify constancy on generators from the affine branches and the scalar Frobenius action. Reconstruct both observed panels by their order multiplicities and predict uniform group costs weighted by Euler totients. Keep one-time setup and fixture generation separate. Same limits as AC. [pcc:unverified]

## DJ. Independent lower bound for splitting with two conjugates

For each pair of distinct Frobenius powers on a full-order point, bound signed addition counts to compute either primary component eP or (1−e)P. Obtain the unique Frobenius scalar on H by CRT from R's primary lift and K, checking its quadratic and period relations. Divide the scalar congruence by the first power and enumerate the second coefficient in increasing absolute value. For each choose a centered representative for the other coefficient. Stop once the second coefficient alone cannot improve a known witness. Report exact minimum weights, witnesses and addition lower bounds for both outputs separately and for the joint split. Include arbitrary shifts on either initial input, but no further shifts of sums. Verify winners by independent primary substitutions. Compare to DF and reserve coordinate replay for the resulting stronger controls. Same limits as AC. [pcc:unverified]

## DK. Remove the exceptional class by a rational coordinate check

On validated input return the point directly when it is infinity or both coordinates are constant. Test this prefix on all four DI arms and all order classes. Replay both panels and recover totals from order weights. For a fixed scan charge the infinity test and twenty nonconstant coefficient comparisons on every affine input separately from field operations. Include the original unprefixed controls. Check whether the seventeen-shift graph weakly dominates CX on extension multiplications at every order. Keep control-flow and field counts separate. Same limits as AC. [pcc:unverified]

## DL. Stronger split controls on coordinates

Implement both minimum-weight DJ witnesses with cached successive shifts, a joint binary expansion starting at the leading column, and a precomputed sum only when a column needs it. Subtract the first result from P for the other component. Repeat both panels with DF's recomposition, leading-bit scalar baseline and rotated projection. Count all operations as in DF. Treat weight and evaluation cost as separate objectives. Same limits as AC. [pcc:unverified]

## DM. Exact addition count for the full split

DF gives eight sums before verification. CQ excludes six for e and therefore five for 1−e, since one more subtraction would give e. A seven-addition joint word must first compute 1−e in six. Try all normalized CQ six-sum prefixes with the last two sums consuming their predecessors. Use full primary residues modulo 121, filtering final shifts for zero there. Require the K scalar in the signed orbit of one, with explicit shift and sign correction. Check every hit by exact division for e recovered by subtraction, logging only the first witness and total count. Verify prefix counts on exhaustion. Same limits as AC. [pcc:unverified]

## DN. Replace powering by a measured linear Frobenius

In the fixed polynomial basis, build the eleven columns of seventh powering by successive multiplication by X⁷ starting from the basis vectors 1 and X⁷. Count nine setup multiplications. Verify the columns by direct powers and use a dense matrix-vector product, charging eleven squared base products and accumulations per coordinate. Keep point validation unchanged. Test the same panels with a common implementation for all methods. Compare the seventeen-shift and fifteen-shift comparisons, direct cached evaluation and the DF, DJ and scalar splits, once with powering and once with the matrix including setup. Check baseline costs against the recorded rows. Convert every extension multiplication into 141 coefficient products and accumulations including the reduction loop, every field addition into eleven additions and every scaling into eleven products. This counts source operations before compiler simplification, excluding modular reductions, comparisons, allocation and indexing. Report both base counts without assuming equal prices. Same limits as AC. [pcc:unverified]

## DO. Shift costs for the full split among CR's seven-sum words

Recover exactly the 18 CR witnesses by deterministic replay. For each enumerate all 11⁷ rotation assignments under CT caching with no shifts already supplied. Charge any final shifts needed to give lift six and record the first minimum for each word. Check each chosen expansion and lift independently. Choose a global minimum within this sample, reporting ties and avoiding any general shift-optimality claim. Same limits as AC. [pcc:unverified]

## DP. Frobenius-based inversion under matched checks

Reuse DN's matrix and replace affine denominator powering by norm inversion. Compute the product of ten successive conjugates starting at exponent zero via blocks of size 2,4,5,10. Shift once and multiply by the original denominator. Check that the norm is a nonzero base element. Invert there by three base products and scale the shifted product. Keep all existing slope, curve and output checks. Compare with dense Frobenius plus binary inversion, charging the matrix once per arm, all base products and accumulations including the three base inversion products separately. Replay all DN arms on both panels. Validate separate field examples against direct powering. Report any change of ranking. Same limits as AC. [pcc:unverified]

## DQ. Replay the twelve-shift program on both tasks

Use DO's reassociated final sums for the direct rational check and for the primary split. Compare to the prior cached direct word and rotated split on all DI classes and both panels, also in the matched DN and DP arithmetic models. Verify agreement including rejected inputs, the identity and reconstruction. Record any exceptional orders, and recompute the direct crossover on nonrational inputs against the seventeen-shift admission method. Same limits as AC. [pcc:unverified]

## DR. Return to the unrestricted polarized chains with matched arithmetic

Replay the ten fixed CA paths and their exact output law on the four CA inputs. Compare literal paths, their composed matrices, the prior quotient and trace control, direct DQ evaluation of ρW plus k·Tr(Q), and a difference of two orientations of ρQ giving k·Tr(Q) via πρ−ρ=2T. Use the least absolute rotation solving 2r=k modulo eleven, handling negative r by taking the opposite difference for the positive absolute rotation. Verify the same outputs including nonrational first components. Charge the DN matrix, DP inversions, setup and fixture for each method. Retain powering controls. Report matched costs and explain the kernel and restrictions for scalar relation reflection. No assertion of solver savings. Same limits as AC. [pcc:unverified]

## DS. Classify short trace multiples for direct evaluation of the chain outputs

For the five nonzero trace multipliers modulo sign, classify which occur among the 1,530 CW five-addition comparisons by evaluating on S. Independently recover each multiplier by quadratic division by trace. In each realized class give a minimum-shift witness using CW rotations. For missing classes exhaust the CQ normalized six-addition shape, tracking both K and the full primary residue. Filter final sums by K cancellation up to signed shifts, checking the primary residue is a nonzero multiple of eleven. Verify each first witness by quadratic division. Count normalized six-sum successes only as a search statistic. No claim that this covers arbitrary seven-sum graphs. Same isolated limits as AC, separate five- and six-step runs if needed. [pcc:unverified]

## DT. What survives two unrestricted transfers?

On the primary square classify all products FₗAFₖ with A invertible modulo 121 and k,l nonzero modulo eleven. Predict the image is cyclic of order 121 if the first row sum of A is a unit, and the full rational square otherwise. Check every invertible residue matrix modulo eleven, using the dependence on the lift of the first row sum to cover higher digits. For the identity and the map (x,y)↦(y−x,x) enumerate all primary inputs and all hundred multiplier pairs. Confirm kernels, sizes and the rational output formula, including what is lost under plain composition. Seek a mixed polarized realization separately. Same limits as AC. [pcc:unverified]

## DU. Mixed polarization between two transfers

Using the complete shell enumeration from BG, test mixed-to-mixed similitudes with multipliers h from one through ten. Verify the Gram identity and determinant norm and count bridges for which a+b vanishes modulo eleven, separately requiring zero modulo 121. Record the first witnesses, distinguishing separability by determinant in characteristic seven. Independently search paths of cubic transitions starting and ending mixed, carrying only the image of (1,1) modulo 121 and the current form between steps. Find shortest positive depths through six for both conditions and recompose each selected integral path. Retain misses beyond the cap as open. Same limits as AC. [pcc:unverified]

## DV. Coordinate replay of the two polarized transfers with five intermediate cubics

Use the fixed CA words for k=2 and l=5 with the depth-five DU word. Recompose each matrix, check polarization, and verify the two trace outputs on all 121 quotient representatives W=iS+T₀, Q=jS+2T₀ for i,j from zero to ten, where T₀ is the order-B test generator. Replay a second panel translated by rational points. Compare literal matrix steps, three composed matrices, DQ plus trace on either side of the composed bridge and the direct two-trace formula with the same outputs. Include the U factors in geometric execution. Use DP arithmetic with setup and input generation. Check output distinctness and recover both traces. This tests the mixed coordinates on the finite group, with no assertion about a general solver. Same limits as AC. [pcc:unverified]

## DW. Minimum multiplier for the exact two-block construction

For an integral mixed-to-mixed intermediate matrix of multiplier h require s=0 modulo 121 and the output (TQ,TQ+TW). Require bk=1 and tl=1 modulo eleven with DT notation. Test all h through 729 by completed shells, including multiples of eleven if the determinant is a unit on the primary component. Bucket the second columns by first entry modulo 121. Record the first feasible h, first separable h, and the least h·3^(n(k)+n(l)−22) using the BY minimum depths for both outer blocks, with and without separability. Verify each winning matrix by independent Gram and residue evaluation. DV gives a bound 243·3^(11+12−22)=729. This optimization keeps both outer blocks in the fixed family. Same limits as AC. [pcc:unverified]

## DX. Direct mixed polarized realization of the trace pair

Prove the entrywise divisibility condition by T for every integral matrix inducing (TQ,TQ+TW) on H². Reduce the mixed multiplier problem to a residual matrix acting by rows (0,1),(1,1) modulo π−1. Search completed shells through residual multiplier 729 for both unrestricted and separable minima. Check any winner by Gram identity, primary and complementary actions and determinant. Preserve the finite exclusion if none qualify. Compare geometric multipliers with DW separately from evaluation costs. Same limits as AC. [pcc:unverified]

## DY. Independent reconstruction of both minimum problems

Use the other completion of the mixed norm and determine the second column from the first and the determinant as in BI. Through h=67 inclusive test direct residual and exact intermediate conditions independently. Recover the unrestricted and separable direct minima and intermediate score and confirm the displayed witnesses occur. The bound 67 includes every feasible improvement to 36, since the score is at least h. Check the arithmetic leading to the full multiplier ratio with arbitrary precision. Same limits as AC. [pcc:unverified]

## DZ. Compare minimum-degree constructions on the trace pair

Use DV's two complete panels with the same DP counter, output oracle and subtraction. Compare the explicit DW matrix between the CA paths with k=5 and l=2, the two DX matrices applied as full endomorphisms, their residual actions on the pair of traces, and the direct two traces plus sum. Replay each arm with shared field setup rules. Distinguish the cost of evaluating an integral presentation from its restricted action. Same limits as AC. [pcc:unverified]

## EA. Factor the minimum residuals

Enumerate all mixed residuals meeting DX at 21 and 67. Compare the complete minimum shell at 21 to products of multiplier three and seven in each order through either principal form. Count paths and distinct products, including signed entries. Verify each product by its Gram identity and test separability by differential. Only nonunit integral polarized factors count, so primality resolves 67. Same limits as AC. [pcc:unverified]

## EB. Cubic paths to the prescribed residue

Search mixed-to-mixed cubic words for the exact residual C modulo π−1. Keep the current form and the four residues, with all signed transitions. Use breadth first search through depth twenty or exhaustion, check any shortest witness over the order with its full Gram identity and determinant, and distinguish a bounded miss from a closed reachable set. Same limits as AC. [pcc:unverified]

## EC. Least separable chain with two proper factors

For each separable DX residual with composite h through 729, test the smaller factor at either end by exact division using its polarized adjoint. Enumerate that factor by transitions_at for every divisor from two through the square root. Confirm the complementary identity and the exact product. Record the first success for each intermediate form or the finite exclusion. Compressing either side of any internal cut to one map gives the same lower bound for longer paths through that form. Same limits as AC. [pcc:unverified]

## ED. Independent exclusion and complete factorizations at 153

Extend DY determinant reconstruction to 153. Enumerate separable composite residuals below and at that level. For each such level directly join every ordered pair of proper multiplier shells through both forms, testing the exact result against the independent reconstruction. Include 21 without the separability filter to check EA. Count signed paths and distinct products by factor order. Same limits as AC. [pcc:unverified]

## EE. Matched evaluations of proper paths

Replay the two EC representatives and the EB cubic chain on the same two trace panels as DZ. Compare literal residual steps after trace, their integral products after trace, and the common direct control with the same output and subtraction checks. Same limits as AC. [pcc:unverified]

## EF. Scalar translations and the centralizer

Derive the minimal polynomial and adjoint of the 21 witness M. Characterize its integral centralizer in the order and which of those matrices are polarized with the exact residue. Compare the full predicted set through 729 with an independent filter of DX by commutation. Count separable and primitive integer translations separately, including negative shifts. Test the action of powers on the rational square and distinguish repeating a residual from repeating the trace. Same limits as AC. [pcc:unverified]

## EG. Which residuals preserve the full input?

For all 85 exact residues through multiplier 729, omit T and test the residual alone as a map on H². Compute its kernel order independently by componentwise rank and integer lattice minors, recovering the full primary exponent at eleven. Separate inseparability from invertibility on H and test whether h coprime to N is necessary. Compare kernels after restoring T and count maps retaining both inputs in a chain of arbitrary length. Interpret transport of linear relations by the matrix inverse separately from preserving the original coefficients. Same limits as AC. [pcc:unverified]

## EH. Reversible rational actions before the trace

For each positive power of C up to its order ten, find the minimum mixed polarized multiplier through 729 inducing the action on rational pairs and invertible on H². Track separable minima separately. Compare with literal powers of M and the direct integer lift on H². Exclude identity maps when searching nontrivial actions and report the identity control explicitly. Verify the matrix identities and both primary actions. Same limits as AC. [pcc:unverified]

## EI. Least reversible lift with noncoprime multiplier

If a prime dividing N also divides h, use invertibility on the chosen component and the polarized adjoint identity to force a common factor over the conjugate prime. Test primes eleven and 23 separately. Exhibit a reversible lift at or below 924 and independently exclude all smaller candidates by direct completed shells. Track separability, the full determinant action and the conjugate component. Same limits as AC. [pcc:unverified]

## EJ. Exact round trips on the full group

For each power in EH enumerate minimum reversible witnesses with and without separability by the independent completed-shell method through 131. Check the signed adjugate and determine its round-trip scalar on H, including whether that scalar is a sign or Frobenius power. Check whether any pair of minimum lifts gives exact identity on H². Bound when congruence to identity on H² forces equality of integral matrices using the annihilator norm and the completed column bounds. Same limits as AC. [pcc:unverified]

## EK. Scalar rigidity and the first exact return

Prove that a mixed similitude P acting identically on H² is scalar modulo the integer N by combining the chosen and conjugate evaluation ideals. Derive a multiplier threshold below which it must be scalar over the order. Find the least proper multiplier giving identity on H², both unrestricted and separable. Independently test every possible column of (P−I)/α through the larger witness by completed shells and the triangle inequality. Same limits as AC. [pcc:unverified]

## EL. Least exact polarized return after a fixed minimum lift

For each nonidentity EH minimum and its separable version, minimize the multiplier of an integral polarized B such that BA is identity on H². Reduce scalar returns to λ equal to one modulo α and divisible by the denominator ideal of the inverse. Search via the order norm and certify coverage. Use EK to exclude all cheaper nonscalar returns or preserve the remaining gap. Verify exact product, both component actions and separability of each return. Same limits as AC. [pcc:unverified]

## EM. Joint product candidates for C

Minimize the total polarized multiplier of a forward lift of C and an exact return, allowing both to vary. Use the EL witness with h=21 as upper bound. Prove scalar rigidity throughout this range. For each λ=1+αz of norm within this bound, take a primitive forward matrix A₀ after removing common content. Show det(A₀) divides λ. Enumerate candidate primitive multipliers u with u² dividing N(λ), and possible determinants of norm u² dividing λ in the order. Preserve every candidate including u=1. Same limits as AC. [pcc:unverified]

## EN. Exact joint product by primitive factorization

For the EM candidates enumerate primitive polarized matrices with the required determinant and projective residue proportional to C. Enumerate divisors of λ/det(A₀) up to units, including the complementary divisors, to restore content with the exact residue. Verify both products, actions, Gram identities and separability. Report least total and a balanced choice among ties, or explicit incomplete coverage if a shell exceeds the AC limits. Separate this objective from the fixed-lift minima. Same limits as AC. [pcc:unverified]

## EO. Independent enumeration of joint winners

Independently enumerate λ in the EM disk from the order coordinates of z. Generate square divisors by an integer sieve or independent factorization and reconstruct the first column from the second using the opposite norm completion. Check primitive content via the ideal index. Enumerate content divisors directly in coordinate bounds, verify full actions and the exact products, compare all eight solutions and retain every pair. Same limits as AC. [pcc:unverified]

## EP. Full input round-trip arithmetic

On both DV panels evaluate every EO pair on explicit points and verify exact recovery, the prescribed rational action by tracing the intermediate pair, and uniqueness on the panel. Include the direct integer C and its inverse and a scalar action control on exactly the same intermediate and return actions using the Frobenius eigenvalue on H. Charge field setup, fixture, traces and verification with the DP model. Report finite coordinate costs separately from geometric multiplier and from offline matrix selection. Same limits as AC. [pcc:unverified]

## EQ. Separable optimum

Extend the joint search to the EL separable bound 67 times 124,982,786,709. Restrict λ to scalars with nonzero differential, equivalently both factors separable. Verify both products, the minimum and the best balance at that total. Check all lower scalar products within the registered AC limits or record the untested region. [pcc:unverified]

## ER. Separable check by reverse reconstruction

Repeat EO with the differential filter and coordinate disk sized to the EQ winner. Recover both pairs, test products, primitivity after content removal and both differential determinants. Retain the lists and compare with the EQ balance and total. Same limits as AC. [pcc:unverified]

## ES. Least norm representatives of the same finite actions

For each entry of the eight EO and two ER loops minimize its order norm modulo α by exhaustive nearest lattice search with a proved radius. Check every action on H² algebraically and on both EP panels. Compare literal loops with these reduced representatives using the same EP oracle, control, arithmetic counter and setup. Count exact agreement at the intermediate points. Separate the restored finite action from its geometric polarization, and preserve any increase in cost. Same limits as AC. [pcc:unverified]

## ET. Full relation classes of the exact loops

Compare the eight EO and two ER forward actions on H² up to common unit scaling. Compute the primitive factor of each by ideal content. Independently test finite proportionality via pairwise minors and inverse products modulo N, also testing the integer C control. Determine whether the prime-field shadow distinguishes these actions. Prove precisely what happens to linear relation rows, including the converse for invertible matrices. Same limits as AC. [pcc:unverified]

## EU. Return of relations versus return of points

For each distinct ET class select a primitive mixed representative with residue C if it exists, or state the normalization needed. Test the signed adjugate as a return preserving the linear relations of the original pair and both rational traces, accounting explicitly for any remaining scalar on H. Compare the direct and fused evaluations of the multiplier-21 representative and its signed adjugate using the two EP panels, including trace verification and charging scalar correction separately for exact recovery. Use an integer C comparison and distinguish mismatched full relation classes. Same limits as AC. [pcc:unverified]

## EV. Rigidity for equality of all relations

Extend EK to a product acting by any unit scalar modulo α. Apply it to A adj(M) and A adj(P) to bound the multiplier below which equality of full relation sets requires actual order proportionality. Use primitivity to remove denominators. Find the least multiplier preserving the specified relation class and exact rational residue C in each case. Independently enumerate mixed similitudes through 540, checking separability and class membership. Give an explicit lower bound for any separable lift of the M class. Same limits as AC. [pcc:unverified]

## EW. Joint minimum for returning relations

Allow a mixed forward and return pair preserving the selected ET classes in the forward direction, with residues C and its inverse, and ending in a unit scalar on H². Prove minimum product, enumerate all ties via primitive contents, and independently confirm the minima from full matrix shells. Distinguish scalar identity, signed Frobenius and ordinary relation recovery. Same limits as AC. [pcc:unverified]

## EX. Cheap exact correction on the same points

On the EU panels compare the unsigned scalar correction for −21 with centered signed and least order norm lifts and a correction moved before the return. Use the same independent oracle and verify all intermediate actions before correction. Charge setup and verification, keep an integer reference and report only comparisons between stated implementations. Same limits as AC. [pcc:unverified]

## EY. Prime-field descent of the trace kernel

Identify the connected kernel A of the sum on the Weil restriction of E from degree eleven to F7. Derive its Frobenius polynomial and prove or refute simplicity over the prime field using the orbit of a twisted root. Check coefficients independently by the integral companion action and by division of the restriction polynomial. Test the rational order, primary kernels and the exact lower dimension for a nonzero transfer on K induced by prime-field abelian variety homomorphisms. Separate arbitrary finite-group maps. Same limits as AC. [pcc:unverified]

## EZ. Natural principal quotients

For the restricted product polarization on A, compute its geometric kernel and the Frobenius action on it. Enumerate stable maximal isotropic subgroups, check rational kernels on A and K, and determine the principal quotients retaining the entire trace kernel on rational points. Verify the permutation action on the polarization and on both quotients. Same limits as AC. [pcc:unverified]

## FA. Genus-ten Jacobian obstruction

Test whether the geometric automorphisms of the two EZ polarized quotients include an order-eleven permutation normalized nontrivially by order five. Check survival on the quotients. Under a Jacobian hypothesis use strong Torelli, tame Riemann–Hurwitz and the induced action on the branch set. Enumerate all numerical ramification possibilities and independently check the permutation relations. Limit any exclusion to the stated polarizations. Same limits as AC. [pcc:unverified]

## FB. Frobenius on fixed-point multipliers

Test the order-eleven symmetry alone over F7. Use strong Torelli for a possible geometric Jacobian and transport the curve symmetry along the Frobenius twist, tracking the possible sign. Determine whether four geometric fixed points can support the required nontrivial tangent multipliers. Verify this independently by finite multiset enumeration. Extend the argument to other rational principal polarizations when the shift is integral, justifying why a rational polarization preserves it. Same limits as AC. [pcc:unverified]

## FC. Where can integrality of the shift fail?

Using the CM relation and σ¹¹=1, express a small integer multiple of the cyclic shift via Frobenius and Verschiebung on A. Compute the least positive such integer inside the order generated by those operators, with independent lattice and polynomial checks. Identify the possible exceptional primes and state the precise exclusion for rational isogenies of coprime degree. Preserve gaps for arbitrary isogenies, especially when only rational endomorphism algebra membership is known. Same limits as AC. [pcc:unverified]

## FD. Is the exceptional degree attained?

At ℓ=19183 reconstruct F=πσ and σ on the twenty-dimensional geometric ℓ-torsion space. Find every rational line kernel by factoring the Frobenius polynomial for linear roots and solving the eigenspaces. Independently check the predicted collisions over the quadratic field. Test σ-stability, exact degree and the action on A(F7) and K. A nonstable line should realize the minimum isogeny degree losing integrality, without implying a principal polarization. Same limits as AC. [pcc:unverified]

## FE. Polarized quotients at the exceptional prime

Start with the EZ principal quotient retaining all rational points. Test whether a rational maximal isotropic subgroup in its ℓ-torsion can lose σ-stability. Use the augmentation Gram form tensored with the alternating elliptic pairing, check Frobenius stability, dimension, isotropy and failure of shift stability on any explicit example. If impossible, give a dimension obstruction. Separate principal polarizability from the Jacobian condition. Same limits as AC. [pcc:unverified]

## FF. Search nonscalar polarization multipliers

In the real subfield of Q(π,ζ₁₁), search for a totally positive integral β of norm ℓ² vanishing at the two embeddings belonging to a single FE block of dimension four. Use the fixed basis ζⁱ+ζ⁻ⁱ and πζⁱ+conj(π)ζ⁻ⁱ for i=1 through 5. Generate proposals from the lattice of two simultaneous congruences using floating point only for basis reduction and a bounded short-vector search. Sweep the four blocks in FE order with squared trace lengths at most 40000 and at most 500000 proposals per block. Verify positivity, norm and exact support using integer arithmetic. A miss is inconclusive. Same limits as AC. [pcc:unverified]

## FG. Principal quotient losing the shift

For any FF success independently verify the multiplier by its geometric augmentation matrix on ten elliptic factors and a second positivity check. Check integrality on the EZ principal quotient. Test existence of a rational maximal isotropic subgroup of its kernel that is not σ-stable. Use the actual polarization pairing or prove a pairing-independent count. Verify rational point retention and state exactly which Jacobian obstructions survive. If no FF success, preserve the bounded miss and investigate a different multiplier. Same limits as AC. [pcc:unverified]

## FH. Parity and the least possible exceptional degree

Analyze the CM extension Q(π,ζ₁₁) over its maximal real subfield, including finite inertia, the exceptional prime and the primes over seven. For a prime-field isogeny from X to a principally polarized target test whether the exponent of ℓ in its degree must be even. Use global reciprocity on a totally positive pullback and justify local parity away from ℓ, including primes where the polarization changes. Independently check the degree-ℓ exclusion by the rational norm modulo 19. Separate the proven bound from any assumptions. Same limits as AC. [pcc:unverified]

## FI. Construct an explicit rational kernel

Compute the alternating form for λ₀β on the kernel by lifting points modulo ℓ², applying the integral matrix and dividing by ℓ. Prove the formula and check independence of representatives. Exhibit an explicit isotropic plane in the augmentation coordinates. Check its full rank, Frobenius stability and shift instability. Verify the graph count independently via the actual norm target. Same limits as AC. [pcc:unverified]

## FJ. Rational polarized isomorphism classes

For two FG quotient maps transport a putative F7 polarized isomorphism back to X. Check whether its denominators and norm force an integral root of unity. Determine the exact roots in the rational CM field, account for all isomorphisms and stabilizers, and enumerate the shift orbits independently on every FI graph. Distinguish classes over F7 from geometric classes. Same limits as AC. [pcc:unverified]

## FK. Geometric decomposition and the elliptic source

Determine the field of definition of all geometric endomorphisms using the eleventh power of Frobenius. Test whether an indecomposable rational principal polarization can split geometrically in dimension ten under this action. For each graph test the elliptic π action on its plane. Relate this to the least denominator for Hom(E,B) pulled back via X and determine whether the Hermitian lattice of elliptic maps changes among the targets. Verify the claimed plane obstruction independently on augmentation coordinates. Same limits as AC. [pcc:unverified]

## FL. Geometric class count and hyperelliptic obstruction

Check whether rational polarized classes can merge geometrically by analyzing Frobenius orbits on the finite isomorphism sets. Independently test a geometric hyperelliptic Jacobian hypothesis via its branch set action on two-torsion, allowing the Torelli sign and any branch cycle type on 22 points. Verify the Frobenius polynomial modulo two, possible eigenvalue orders and degree-twenty quotient characteristic polynomials independently. Same limits as AC. [pcc:unverified]

## FM. Possible curve automorphism groups

Under the remaining smooth Jacobian hypothesis bound the geometric automorphism group via order-eleven Galois action on the quotient by signs. For each possible prime examine invariant Sylow subgroups, orbit congruences, tame Riemann–Hurwitz and the ordinary characteristic-seven case. Compute the prime-power bounds, enumerate exceptional signatures and retain all unresolved possibilities. State implications conditionally. Same limits as AC. [pcc:unverified]

## FN. Unconditional geometric automorphism bound

Remove the smooth curve assumption from FM. Use the faithful characteristic-zero representation on the ten elliptic factors and conjugation by the shift. Examine the characters of invariant Sylow centers and, for a two-group with central signs only, the induced characters of the center modulo signs inside the endomorphism algebra. Check the finite orbit and dimension bounds. Preserve any surviving cases. Same limits as AC. [pcc:unverified]

## FO. Prime-field action of the quotient and dual

For each FI quotient f compute the rational action of its polarized dual composed with f. Establish the identification of X(F7) with D, including the orientation of σ, and compute the multiplier on R and K by two independent reductions. Determine the exact order, whether it fixes R and how to correct it on D. Distinguish the cost of evaluating this composite on source coordinates from processing the intermediate quotient. Same limits as AC. [pcc:unverified]

## FP. Least degree presentations on the elliptic source

Prove the exact kernel ideal of the order acting on D. Find the least norm representatives of the FO composite and inverse using the CM norm. Verify the minima independently by solving congruences one coefficient at a time. Include centered integer representatives and show which claims require the input to lie in D. Same limits as AC. [pcc:unverified]

## FQ. Full source benchmark for the principal quotient composite

Test the FO composite, inverse and exact return on two explicit panels in D including both axes, mixed points, zero and a generator of each complementary prime factor. Compare centered integer scalars with FP least norm representatives, measure the literal FO expression, and use the same field setup, membership and result checks. Include a rejected point outside D. Report the cost of the source action, with no intermediate-coordinate or solver inference. Same limits as AC. [pcc:unverified]

## FR. Can preprocessing by units fix the rational subgroup?

Study replacement of f by f composed with an automorphism of the unpolarized source. Compute the effect of the induced CM norm on R. Compare real units and general CM units, justify any claimed unit-index constraint or construct an exact witness. Preserve any unresolved unit obstruction. Same limits as AC. [pcc:unverified]

## FS. Can the trace kernel itself be principally polarized?

Try multiplying σ−σ⁻¹ by the FR imaginary unit and by signed products of the centered real cyclotomic units of lengths 3,5,7,9. Test all 32 sign choices by exact positivity and norm. For a totally positive norm-eleven witness prove that its kernel equals the diagonal eleven-torsion. Divide the original restricted product polarization by this endomorphism and verify integrality, symmetry, positivity and unimodularity in independent geometric coordinates. Same limits as AC. [pcc:unverified]

## FT. Sharpness from A itself

If FS succeeds, repeat the FG quotient construction from the resulting principal A directly. Recompute the induced form using the new polarization and test every corresponding rational graph. Verify shift loss, kernel size and the rational action on the original D. Determine the exact degree bound from A and compare its principal targets with FI by rational polarized isomorphisms. Otherwise preserve the outstanding degree-eleven factor. Same limits as AC. [pcc:unverified]

## FU. Period of the degree-eleven chain

Let 𝔭 be the prime over eleven in D₀ at which π reduces to seven. Bound the order of its ideal class by norms to Q(π) and total ramification. Decide the remaining case through the biquadratic subfield Q(π,√−11), where the intermediate prime squares to a principal ideal. Test the relative norm equation by an exact disk enumeration, justifying coverage by the FR unit. Check both prime choices and exclude all smaller periods independently. Same limits as AC. [pcc:unverified]

## FV. Longer principal chains with full rational retention

For exponents up to the FU class period construct successive quotients by powers of the chosen prime, using the FS positive generator to define the principal polarizations. Verify rational point retention, the induced polarization on exceptional torsion and stability of the rational graph planes for each source. Count distinct polarized classes with a proof of any disjointness. Distinguish the ideal class period from the polarized period and test for residual unit ambiguity. Same limits as AC. [pcc:unverified]

## FW. Degree-eleven maps between the exceptional quotients

Transport the graphs themselves through the five steps of FV. Compare their two induced norm coefficients in a single fixed basis. Test plain transport and transport after multiplication by a global CM unit. The latter acts on the ratio of the two component lines by an element of the prime field times an eleventh root of unity, by FJ applied to the unit divided by its conjugate. Test whether centered cyclotomic units and u attain the required ratio. Determine the shortest positive step count for a corrected transport, and certify any obstruction for shorter chains. Include the transition across the polarized return. Same limits as AC. [pcc:unverified]

## FX. Orbits of corrected transports

Given a successful FW transport, follow a fixed choice of correction around all five sources. Determine its first return on graph planes, on polarized classes and on rational points using exact residue arithmetic. Check the graph cycles independently by permutation enumeration. Distinguish the maps on exceptional targets from computing composites on the source. Same limits as AC. [pcc:unverified]

## FY. Forget the polarization

Classify isomorphisms after forgetting the principal polarization, first over F7 and then over the algebraic closure. Use saturation by the full CM order at the exceptional prime to constrain rational isomorphisms. Check the orbit size predicted by FW on every graph. For geometric isomorphisms test whether the planes belong to one orbit under elliptic linear changes of basis and whether such changes lift integrally. Same limits as AC. [pcc:unverified]

## FZ. Control the rational action independently

Evaluate the simultaneous image of S₃,S₅,S₇,S₉,u and the sign on the graph ratio and the three rational factors. Use prime-power components to avoid enumerating the entire product. Test whether one can transport with the FW ratio and identity action on D in the first four transitions and after including the fifth-step z. Check any exponent witness by direct modular powers. Any failure bounds this unit subgroup only. Same limits as AC. [pcc:unverified]

## GA. Enlarge the unit basis for compact corrections

Use the nine quadratic residues modulo nineteen to form the norm of 1−ζ₁₉ σⁱ to D₀. Center the shift exponent to make an imaginary unit. Check four such units for i from one to four by exact multiplication with explicit inverses, independently compute their residue actions and verify the prime-field ratio condition. Retain the FZ units. Do not assume independence or generation of the full integral unit group. Same limits as AC. [pcc:unverified]

## GB. Bounded simultaneous corrections

Meet in the middle on signed exponents of the nine non-sign generators in GA and FZ. Allow the free global sign. Search the symmetric box of radius 15 for each of the two FZ targets, certifying least maximum absolute exponent inside the box and breaking ties by exponent one-norm. Preserve a miss. Recheck successful words by component powers and separately via the cyclotomic ring modulo the relevant primes. Distinguish exponent length from coordinate cost. Same limits as AC. [pcc:unverified]

## GC. A shared rational coordinate through every quotient

Seek an F7 homomorphism A→A that factors through every composite quotient A→Yⱼ→B with j from zero to four, and is bijective on D. Use the full CM order and projection of the graph onto both exceptional components to obtain a degree lower bound. Test θβ as witness and bound the extra ideal factor at eleven independently by residue degrees. Check the resulting endomorphism degree by a determinant on the geometric coordinates and verify the rational restriction two ways. Distinguish a faithful coordinate on rational points from a geometric embedding. Same limits as AC. [pcc:unverified]

## GD. Matched cost for the shared rational coordinate

If GC succeeds, compute its forward and inverse actions on the two source-coordinate panels of FQ. Compare centered scalars, the literal forward order element and a reduced inverse, and two reduced elements. Validate against independent scalar multiplication, charge setup and report all panels including regressions. State which evaluations use the source identification and which need a quotient representative. Same limits as AC. [pcc:unverified]

## GE. Canonical rational recovery from an arbitrary lift

For a geometric point of A representing a rational point on any exceptional quotient, recover the unique rational lift by a common integral polynomial in T=F¹¹. Compute the scalar residues of T on the two kernel parts independently. Search signed sums of T powers of degree at most 32 and coefficient sum one, minimizing weight then degree. Include repeated exponents. Check through weight nine or the first successful weight. Verify annihilation and identity independently. This is a group operation model on geometric representatives. Same limits as AC. [pcc:unverified]

## GF. Sparse recovery without restricting to eleventh powers

Search all signed sums in F itself through degree 32, with the same normalization. Model F on 𝔭⁴ by the truncated ring modulo eleven and on the exceptional graph by the quadratic field. Use exact matching through weight nine or first success, and test the winning GE word as a control at its actual degree. Compare weight and Frobenius extent and preserve any negative. Same limits as AC. [pcc:unverified]

## GG. Minimum degree at weight three

For Fᵃ+Fᵇ−Fᶜ show that the repeated root condition modulo eleven forces the exponents congruent modulo eleven. Normalize by the smallest exponent and search the scalar residues of T through a complete period for the least degree. Verify any witness in the full GF model and check minimality in a second enumeration. Determine the field degrees required by nonzero kernel components and distinguish group additions from Frobenius operations. Same limits as AC. [pcc:unverified]

## GH. Recoveries of intermediate extent

Bound the smallest ordinary Frobenius degree at each odd weight from five through thirteen. Search degrees through 242, 100, 64, 42 and 32 respectively. Reuse exact GF residue matching with repeats. Independently check every positive by polynomial division and kernel matrices. Include the cost of sequential Frobenius and direct signed accumulation, with no field implementation claim. Same limits as AC. [pcc:unverified]

## GI. Nonrational primary lifts in affine coordinates

Build the degree-110 compositum as the degree-eleven field of FQ extended by an eleventh root of unity of degree ten. Verify a nonzero point in the elliptic 7-eigenline on eleven-torsion via the quadratic twist over the degree-five subfield. Construct a trace-zero rational tuple and add primary tuples of exact levels one through four using cyclic finite differences. Check trace, exact level and minimal Frobenius extension on the mixed tuples, including a rational control. Use the fixed curve over seven. Same limits as AC. [pcc:unverified]

## GJ. Recover mixed tuples with operation counts

Run GE and GG on the GI tuples by sequential Frobenius and affine addition. Compare a primary-only retraction and include a malformed representative designed to expose insufficient validation. Charge setup separately. Test field-level computation against known rational lifts. Do not extrapolate to a geometric representative carrying a nonzero exceptional component. Same limits as AC. [pcc:unverified]

## GK. Direct tower automorphisms

Evaluate GJ by direct action of T on the cyclotomic basis instead of successive seventh powers, preserving the signed terms and evaluation order. Verify agreement against the original sequential values and compare all cost counters. Determine whether the GE versus GG ordering reverses. Record the role of the particular field representation. Same limits as AC. [pcc:unverified]

## GL. Exact lift admission on the compositum

Test the condition FQ−Q in the required primary subgroup for a trace-zero input on the degree-110 tower. Prove why no exceptional component can occur. Compare admission before recovery against recovery followed by checking the discarded component and rationality. Use the five GI fixtures at each claimed level plus off-eigenline and nonzero-trace controls. Include trace, setup, rejection and output costs. Check actual points and compare every verdict with independent labels. Same limits as AC. [pcc:unverified]

## GM. A single rational slot

Recover the first slot by the direct GG formula and require degree-eleven coordinates. Reconstruct the rational tuple and test trace on the base extension. For the difference tuple check the required primary level by lookup in the eleven-element eigenline and scalar finite differences. Compare against GL on identical fixtures, charging construction of the table separately and including it in totals. Avoid disclosing any assumption of trace-zero input to the evaluator. Same limits as AC. [pcc:unverified]

## GN. Inversion-free membership in the small eigenline

Replace affine tuple subtractions in GM by exact projective numerator and denominator checks against the small table. Preserve exceptional inputs, identity and doubling cases. Cross-check both acceptance and actual recovered outputs on GL fixtures, then add zero, pure torsion, wrong trace and collision cases. Include table setup and all costs or preserve a regression. Same limits as AC. [pcc:unverified]

## GO. Collinearity across disjoint subfields

For finite nonzero P in the degree-eleven field and nonzero K on the degree-ten eigenline, test Q=P+K by collinearity of P,K,−Q. Address repeated intersections and infinity explicitly. Use subfield operations and check the result against the GN comparison for successful and unsuccessful cases. Repeat the GL panel with setup and compare base products and additions after expanding the degree-eleven counters. Same limits as AC. [pcc:unverified]

## GP. Reuse a single coefficient projection

Accelerate GO by first checking a single degree-eleven basis coefficient in the cyclotomic convolution and verifying all surviving candidates. Compare all outputs and include the extra filter work. Use a second panel of valid tuples with all levels, both signs and at least two rational anchors, and retain adverse cases. State whether the product and addition rankings change. Same limits as AC. [pcc:unverified]

## GQ. Exact admission beyond the primary tower

For a general geometric representative derive a kernel test from its Frobenius defect. Separate the eleven-primary and exceptional components by small scalars, including a guard against other orders. Determine whether annihilation by rational CM endomorphisms alone can identify a specified graph. Test the alternative of recognizing the union of admissible graphs via a single alternating pairing with Frobenius. Verify the criterion for all projective directions on each of the five sources, counting zero and the coordinate axes separately. Use the finite torsion model and distinguish it from extension-field evaluation. Same limits as AC. [pcc:unverified]

## GR. Recognition of one specified graph

Given an explicit nonzero generator for a graph as a line over the quadratic Frobenius field, test membership by orthogonality to the generator and its Frobenius translate. Determine the number of independent prime-field linear conditions needed, the effect of an omitted condition and the fields of definition of the inputs and pairing values. Compare with GQ and verify the pairwise tests on the finite torsion model without enumerating the entire four-dimensional space. Same limits as AC. [pcc:unverified]

## GS. Signatures of real units

Test the signature rank in the maximal real subfield using −1, the four centered sums and real products of the imaginary units from FR and GA. Extend the mixed products to the fifth index by the same integral construction. Compute signs with exact parity of sine factors and independently check the rank by positivity of trace forms on a suitable subset. Use Dirichlet's unit theorem and the non-square positive norm of u to determine whether every totally positive real unit is a CM unit norm. Preserve a deficiency if the ranks do not suffice. Same limits as AC. [pcc:unverified]

## GT. Principal polarizability of arbitrary non-axis graphs

For every rational Frobenius graph, without the isotropy constraint, compute the rational endomorphism order by gluing the two exceptional residues. Determine the isomorphism count and whether the family supports a rational principal polarization. Check whether the FZ unit image and GS signatures force the original polarized classes to exhaust the possibilities. Restrict the claim to this quotient construction, and keep any remaining norm ambiguity explicit. Same limits as AC. [pcc:unverified]

## GU. Size of the maximal-order polarization problem

Compute the relative class number of D₀ using the abelian CM relative class number formula with primitive odd characters. Verify the conductor and root-of-unity factors, Hasse unit index and sign of the product. Compute the nontrivial character products in two independent exact representations. Compare with the five classes of FU, preserving any index gap. Same limits as AC. [pcc:unverified]

## GV. Count principal sources with full CM order

Use the norm on ideal classes to the narrow class group and the GS unit signatures to count polarized full-order sources in the ordinary isogeny class. Verify the ramification hypotheses and distinguish rational classes from geometric ones. If the count exceeds five, look for another explicit prime or difference of conjugate primes supporting independent classes and check a rigorously justified lower bound. Do not claim enumeration from the analytic count alone. Same limits as AC. [pcc:unverified]

### GV explicit test fixed after GU

Set Q=(π=9,σ=2) over 23 and let τ send its residue pair to (9,4) while fixing π. Test the norm-one ideal I=Q conj(τQ)/(conj(Q) τQ). Were it principal, GS would allow a generator of relative norm one. Multiplying by 23 gives an integer with all absolute values 23, supported modulo 23 only at the two denominator primes. Enumerate the two inverse Fourier coefficients modulo 23, then all compatible integral lifts in the trace bound with constant coefficient fixed to zero. Check the full relative norm on survivors. If nonprincipal, determine its order by the GU count and Galois action. Verify the support against F=1 and give an explicit route to rational-point-preserving representatives. Same limits as AC. [pcc:unverified]

## GW. A single rational-point-preserving source cycle

Determine the five-component of C by relative norms to the elliptic field. If C generates all 55 source classes, use one fixed degree-23¹⁰ transition to visit them and verify the local polarization and rational retention conditions. Compare with all 1,024 choices of one prime per conjugate pair above 23. Test the family count for non-axis exceptional quotients over all 55 sources, proving any geometric separation at the target level. Same limits as AC. [pcc:unverified]

## GX. Connect the exceptional families across the 23-cycle

Using the GW transition, transport a fixed admissible graph and determine the wraparound ratio modulo unit ratios without assuming an explicit generator of the principal 55th power. Test whether the resulting graph cycles can be joined by the FW degree-eleven maps. Give a constructive transitivity bound or preserve the obstruction. Distinguish polarized class returns from rational actions. Same limits as AC. [pcc:unverified]

### GX construction check

Compute a return generator, if needed, by successive ideal lattice updates at 23, using the ten local conditions selected in GW. Normalize the trace metric after each step. Floating basis reduction may guide the search but admission requires exact ideal membership, norm and residue checks. Retain incomplete searches as such. Use the rational and graph actions only after these checks. Same limits as AC. [pcc:unverified]

## GY. One cycle combining the two maps

Combine one GW transition with n corrected FW steps. Test least n≥0 yielding one cycle on the 95,920 polarized classes. Check the first source return by two independent graph computations, enumerate the parameter permutation and report the exact graph and rational action periods with the chosen return generator. Same limits as AC. [pcc:unverified]

## GZ. A single prime above 23

Search for a totally positive generator of the real prime below Q=(9,2) with norm 23 by a bounded real lattice search and correcting unit signatures as necessary. Certify any positive and its conjugates by exact trace forms. Determine the resulting source class order and whether unit corrections can transport the exceptional slopes across one such transition. Record any nonsquare obstruction. Same limits as AC. [pcc:unverified]

## HA. Class periods for admissible degree-23 maps

For each successful GZ direction use Q²=(δ)C and the GX return, transported by the corresponding field automorphism. Compute the square of the corrected 55-step graph ratio modulo shifts, accounting for the norm-one unit ambiguity and the principal elliptic factor. Determine all possible orders of the ratio itself and check them by enumeration of the norm-one group. Include the conjugate directions and exclude any kernel with a rational fixed point. Test whether a repeated degree-23 step is transitive on polarized classes. Same limits as AC. [pcc:unverified]

## HB. Sharp maximum transition degree

For a chain inside the 95,920 classes, determine whether any rational isogenies of degree less than 23 can suffice for transitivity, allowing arbitrary rational isogenies and no polarization compatibility. Use the common saturated lattices at the exceptional prime to compare the underlying full-order sources. Enumerate residue degrees at every smaller prime and check the resulting connected-component count against FW. Verify an explicit correction word for HA and the cycles at the proposed bound. Distinguish a maximum step bound from total degree or runtime. Same limits as AC. [pcc:unverified]

## HC. Affine kernel of the transitive degree-23 step

Construct the prime (π=11,σ=9) on the augmentation variety over the quadratic extension of the degree-eleven field. Use the quadratic twist to obtain a nonzero point of exact order 23 with the required elliptic eigenvalue. Verify the tuple sum, shift and Frobenius action, the correction unit and nonrational field degree directly in affine coordinates. Confirm that the kernel is disjoint from the rational group and distinguish it from the exceptional vertical graph. Same limits as AC. [pcc:unverified]

## HD. One horizontal step in representatives

For the first degree-23 step in HB, compute the corrected horizontal map on rational source representatives. Add all 23 possible kernel translates and recover the unique rational representative by a low-degree Frobenius expression, verifying the output against an independent elliptic control. Include representative admission and negative controls. Compare literal and reduced evaluation of the unit, charging setup. State what remains implicit in the exceptional target coordinates. Same limits as AC. [pcc:unverified]

## HE. Explicit geometric quotient by the horizontal kernel

Use the first ten slots of a trace-zero tuple as geometric coordinates. Put b=−1−2π. Form a map with first coordinate b times the first slot, and remaining coordinates xᵢ−cᵢx₀ with cᵢ congruent to 18ⁱ modulo (b). Prove that it represents the degree-23 quotient and specify the transported Frobenius. Check invariance on all kernel translates, distinguish rational outputs by a single coordinate and recover without picking a geometric preimage. Record the difference between this full-order source quotient and the exceptional graph quotient. Same limits as AC. [pcc:unverified]

## HF. Compatible coordinates along the horizontal chain

Lift the shift eigenvalue at the chosen prime through 55 levels. Use compatible expansions of its inverse powers in the elliptic order modulo bʲ to implement each horizontal step by a triangular matrix. Verify the transported integral shifts and induced Frobenius, the exact kernel at each step, and the resulting action on a rational coordinate. Include degree and cost bounds. Check that the correction unit still transports the graph directions. Same limits as AC. [pcc:unverified]

## HG. Replay all triangular transitions

Run the 55 corrected transitions on the rational anchor of HD. Test the evolving ten coordinates against a reference reconstructed from the initial input using the accumulated coefficients modulo the rational order. Check a separate scalar recurrence on the first coordinate. Count all output slots and compare with the work of tracking a rational coordinate alone, stating differences in output and excluding offline coefficient generation explicitly. Same limits as AC. [pcc:unverified]

## HH. Determine the normalized return, including its sign and shift conventions

Recover an explicit generator of P⁵⁵ with relative norm δ⁵⁵ for the prime selected in HB. Use the HA square relation, choosing a split auxiliary prime for reconstruction if useful. Validate by exact ideal membership and multiplication. Record the normalization choice, the graph ratio including the correction, orbit orders before and after shifts and the rational action after closing the source. Check the relation to GX and HA independently. Same limits as AC. [pcc:unverified]
