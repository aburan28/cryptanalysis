# A complementary cubic and its geometric kernel

[Prime transitions](reports/run-20261216T0316Z/prime.pdf) · [Affine recovery](reports/run-20261216T0241Z/tower.pdf) · [Rational lifts](reports/run-20261216T0219Z/lift.pdf) · [Quotient cycle](reports/run-20261216T0157Z/cycle.pdf) · [Direct principal source](reports/run-20261216T0138Z/source.pdf) · [Principal quotients](reports/run-20261216T0110Z/planes.pdf) · [Prime-field descent](reports/run-20261216T0049Z/descent.pdf) · [Full relations](reports/run-20261216T0049Z/relations.pdf) · [Joint optimization](reports/run-20261216T0025Z/joint.pdf) · [Exact returns](reports/run-20261216T0004Z/return.pdf) · [Residual chains](reports/run-20261215T2347Z/factors.pdf) · [Direct polarized minima](reports/run-20261215T2332Z/direct.pdf) · [Two transfers](reports/run-20261215T2314Z/bridge.pdf) · [Eight additions](reports/run-20261215T2259Z/norm.pdf) · [Order classes](reports/run-20261215T2246Z/orders.pdf) · [Full split and admission](reports/run-20261215T2235Z/split.pdf) · [Five more additions](reports/run-20261215T2225Z/tree.pdf) · [Joint admission](reports/run-20261215T2214Z/reuse.pdf) · [Admission bounds](reports/run-20261215T2205Z/admission.pdf) · [Seven additions](reports/run-20261215T2153Z/seven.pdf) · [Sparse projection](reports/run-20261215T2145Z/sparse.pdf) · [Weighted programs](reports/run-20261215T2139Z/weights.pdf) · [Divisor costs](reports/run-20261215T2131Z/sums.pdf) · [Joint directions](reports/run-20261215T2125Z/directions.pdf) · [Cover pairings](reports/run-20261215T2119Z/covers.pdf) · [Full lifts](reports/run-20261215T2113Z/lifts.pdf) · [Full actions](reports/run-20261215T2105Z/actions.pdf) · [Kernel intersections](reports/run-20261215T2057Z/overlap.pdf) · [Primitive kernels](reports/run-20261215T2051Z/reflection.pdf) · [Polarized chains](reports/run-20261215T2044Z/chains.pdf) · [Polarized descent](reports/run-20261215T2033Z/polarization.pdf) · [Minimum kernels](reports/run-20261215T2020Z/kernels.pdf) · [Rational outputs](reports/run-20261215T2011Z/readouts.pdf) · [Isolated shears](reports/run-20261215T1958Z/isolated.pdf) · [Small components](reports/run-20261215T1943Z/small-components.pdf) · [Chain order](reports/run-20261215T1933Z/chain-order.pdf) · [Product degree](reports/run-20261215T1926Z/product-degree.pdf) · [Admission costs](reports/run-20261215T1917Z/admission.pdf) · [Intermediate domains](reports/run-20261215T0720Z/domains.pdf) · [Prime-field retractions](reports/run-20261215T0717Z/descent.pdf) · [Joint checks](reports/run-20261215T0717Z/joint-action.pdf)

[First collisions](reports/run-20261215T0700Z/detection.pdf) · [Geometric histories](reports/run-20261215T0700Z/paths.pdf) · [Rational image](reports/run-20261215T0700Z/rational.pdf) · [Quartic trace](reports/run-20261215T0700Z/trace-map.pdf)

[Slope classification](reports/run-20261215T0642Z/classification.pdf) · [Kernel fields](reports/run-20261215T0634Z/extensions.pdf) · [Five-step chain](reports/run-20261215T0630Z/iteration.pdf) · [Operation counts](reports/run-20261215T0620Z/operations.pdf) · [Two-page result](reports/report.pdf) · [Build history](reports/preparation.pdf) · [Qualification](reports/run-20261215T0608Z/qualification.pdf) · [Live queue](https://github.com/isogeny-labs/crypto/issues/3904)

On EC1P3Ccm19hf49aa6b9d975 over F7 the pullback δ along the complementary cubic has left inverse p₂ push. Applying these two maps to an input pair preserves and reflects the scalar relation. Pushing instead along the original cubic kills both images. The direct left inverse also means that this construction alone supplies no reason to expect a cheaper discrete logarithm. [pcc:unverified]

## Guide to the results

The experiments use one small curve and its genus-two Jacobian. A homomorphism carries each scalar relation forward. Recovering the same scalar modulo the full generator order requires injectivity on its cyclic subgroup. The results below keep that question separate from the cost of evaluating a map and the cost of recovering a scalar. [pcc:unverified]

| Question | Where to start | Main limitation |
|---|---|---|
| Why does the mixed basis invert? | [Pairings from the covers](#cb-recovering-the-mixed-gram-matrix-without-the-class-table) and [the inverse row](#cc-the-second-row-and-the-curve-translation) | Jacobian duality and the endomorphism order theorem enter the written proof. |
| Which inputs descend? | [Prime-field projection](#a-prime-field-projection-and-its-exact-cost-in-lost-points) and [stable domains](#smaller-domains-and-the-role-of-frobenius-stability) | Killing a complementary summand loses information outside the retained subgroup. |
| How long must the chain be? | [Stable inputs](#exact-depths-for-the-projected-actions) and [the whole square](#bz-exact-depth-criterion-on-the-full-square) | The prescribed basis, multiplier and common factor matter. |
| Does the chain save arithmetic? | [Coordinate replay](#ca-what-does-the-extra-depth-cost) and [signed programs](#cj-charging-the-signs) | The reported direct controls beat literal chains on the specified panels. No complete scalar recovery speedup is established. |
| How can these claims be checked? | [Reproduction](#reproduction), [formal scope](formal/PROOF_MAP.md) and [controls](PROTOCOL.md) | Each experiment pins its own source and evidence. |

The letter labels follow the research queue. The complementary cubic pullback is denoted by δ in the early geometric sections. Later arithmetic sections use δ for π−1. The two maps have different domains.

The [pre-execution derivation](DERIVATION.md) gives the formulas and the geometric argument. The [fixed controls](PROTOCOL.md) and [suite evaluator](../../suite/src/cryptanalysis/cm19/mod.rs) produced the following evidence.

| Check | Result | Record |
|---|---|---|
| Rational fibres and class sums | 11 inputs and 121 historical rows matched | [Six release tests](test-f/tests.stdout) |
| Split geometric kernel | Nine principal pairs and 72 negatives, including all witness coefficients for positives | [Complete CLI output](qualification/cli.stdout) |
| Existing split-model regression controls | Five passed separately | [Balanced tests](balanced/cm19-balanced.stdout) |
| Merged release | Four library, two CLI and eight earlier certificates passed. All 204 certificates passed together. | [Merged run](merged-release/tests.stdout) · [Identical CLI bytes](merged-cli/output.sha256) · [Expanded suite](combined-hb/tests.stdout) |
| Core Lean | 262 explicit theorems including the mixed inverse, generic certificate, iterates and lifting | [Scope and assumptions](formal/PROOF_MAP.md) |

These are unsigned fixed-instance checks. The proof of properness and the Jacobian interpretation remain written mathematics. The formal statements require explicit hypotheses. No new PCC claim, solver timing, paid storage or independent certification. [pcc:unverified]

## Reproduction

From a hydrated checkout with a current task handoff, gate execution at the repository root. Use Rust 1.99.1 for the recorded release filters and Lean 4.34.1 for the focused proof gate.

```sh
export CHECKPOINT_TRANSPORT=git
scripts/checkpoint.sh gate
cd suite
cargo test --release --locked --lib --test icx --test cm19_certificates cm19 -- --test-threads=1
cargo test --release --locked --lib prime_hyperelliptic::balanced -- --test-threads=1
cargo build --release --locked --bin ca-icx
timeout 120s prlimit --as=2147483648:2147483648 -- "${CARGO_TARGET_DIR:-target}/release/ca-icx" cm19-complement --json
cd ..
d=research/cm19_complement_20261215
bash tools/lean/proof-gate.sh --out "$(mktemp -d)" "$d/formal"
bash "$d/compare-lint.sh"
bash "$d/merged-lint/compare-lint.sh"
```

The [original invocation](qualification/cli.argv) used a separately hashed read-only copy of the release executable. The [digests](qualification/elf.sha256) identify local binaries. The [test](test-f/) and [CLI](qualification/) records retain their own source revisions. The figures use only recorded fields. In reports run `python3 figures.py`, `python3 counts.py`, `python3 cycle.py`, `python3 fields.py`, `python3 slopes.py`, `python3 histories.py`, `python3 admit.py`, `python3 product.py`, `python3 order.py`, `python3 joint-slice.py` and `sh build.sh /tmp/cm19-new` with an unused output path.

## Failures and next checks

Builds [A](build-a/) and [B](build-b/) lacked tracked native dependencies. [C](build-c/) compiled and remained unexecuted. [D](strict-d/) failed strict lint and [E](test-e/) lacked a newly merged fixture. Rust 1.100.1 Clippy with warnings denied exited 101 on [base](stable-base/) and [feature](stable-head/). All 41 diagnostics match from the first error through EOF. Later targets remain unqualified. The comparison script checks this failure without suppressing warnings.

1. Resolve the inherited lint blocker. The [merged comparison](merged-lint/) reproduces the same 41 errors on ee8d0bdfb and f1be30b0e.
2. Instantiate the formal hypotheses for the proper Jacobian maps. Keep the rational table separate from geometric torsion.
3. Evaluate complete same-target costs only with a controlled baseline and full construction charges. The original prime-field scalar problem remains open.

## Descent of the certificate equations

The [follow-up Rust integration test](../../suite/tests/cm19_certificates.rs) reproduced all 81 recorded cells from 21 prime-field systems. Two length-four orbits contain the eight nonzero witnesses. The identity pair gives the zero polynomial. The remaining 18 orbits are negative. This was a post hoc test on the same inputs. [Direct release-mode receipt](certificates-h/tests.stdout) and [source and input hashes](certificates-h/inputs.sha256). The test compiled directly with rustc and the existing release dependency. Its Cargo target is `cargo test --release --locked --test cm19_certificates -- --nocapture`. [pcc:unverified]

Write σ for seventh powers and put t = 2+i. Since i² = −1, t has norm 5, a nonsquare in F7. For z² = t one has σ(z) = t³z and σ²(z) = 5³z = −z. Each nonidentity point has x in F49 and y in z F49 because σ² acts as negation on the three-torsion. These assertions also hold directly in the recorded coordinates. [pcc:unverified]

Apply σ² to both fibre congruences. Their left-hand matrices are fixed and both right sides change sign, including the zero right side at O. Rank four implies uniqueness whenever the system is consistent. Thus σ²(A) = −A. In the decomposition A = B + zC over F49 the fixed part satisfies 2B = 0, so B vanishes. Conversely solve for C using y/z and check t C² − H = λ U₁ U₂ with λ nonzero. Multiplying the congruences by z and substituting A = zC recovers the original certificate. Splitting each coefficient on 1 and i gives twelve scalar equations in eight unknowns over F7. [pcc:unverified]

All map coefficients are in F7. Seventh powers permute the systems, preserve inconsistency and transport C to t³ times its coefficientwise conjugate. Every pair except (O,O) has period four because squared Frobenius negates both entries. The implementation checks disjointness, closure, full rank and every output digit. A changed constant, an omitted t in the norm and plain conjugation of C all failed on both nonzero representative witnesses. [pcc:unverified]

The reduction concerns the auxiliary geometric kernel. It does not move the original scalar problem to a smaller field. The number of systems excludes matrix construction, expansion, normalization, transport and verification. Comparing 21 larger systems with 81 quartic systems by count alone would be misleading.

## Matched source operation counts

The [predeclared comparison](PROTOCOL.md) uses the [same test source](../../suite/tests/cm19_certificates.rs) for both arms at 0614c60e. The input is the nine-point list, including O. Both arms constructed fresh arrays of 18 fibres. The solver works over F7 with two digits per quadratic coefficient. The baseline solves every pair. The second arm includes the permutation, transport and cycle closure. The [raw output](counts-i/tests.stdout) records the repeat and the [manifest](counts-i/inputs.sha256) pins both field dependencies, the test, input and JSON library. [pcc:unverified]

| Work | Systems | F7 adds | F7 multiplies | Inversions included |
|---|---:|---:|---:|---:|
| Setup in each arm | 0 | 23,852 | 43,306 | 18 |
| Exhaustive total | 81 | 69,806 | 143,818 | 666 |
| Orbit total | 21 | 36,510 | 71,222 | 186 |
| Exhaustive repeat | 81 | 69,806 | 143,818 | 666 |

Here is a separate check on the difference. Count pairs of additions and multiplications. The field primitives expand subtraction as (1,1), inversion as (0,5) and quadratic multiplication as (3,8). Eight pivots charge eight inverses and eight scalings of nine entries. Elimination below them touches 60 rows of nine entries at (1,2) per entry. Each system thus costs (540,1192) before back substitution. A consistent system adds 28 substitution steps and a norm check with 46 quadratic products, 32 quadratic additions and eight quadratic subtractions, for (246,440) extra. All nine positives including the origin pass the entire norm check. The exhaustive arm pays for 60 more systems and six more solutions. [pcc:unverified]

One conjugation costs (1,3). Transport of one coefficient costs (13,35), including the three products to construct the multiplier. The eight affine input points each take one conjugation and one transport. Cycle closure transports 36 coefficients including the origin. Thus the orbit overhead is (580,1564). Subtraction gives (33296,72596) fewer operations in this model, agreeing with the two total rows. [pcc:unverified]

Counts are deterministic source calls including trivial operands. The [test command](counts-i/run.sh) used one worker and [Rust 1.99.1](counts-i/rustc.txt) on a [shared CPU](counts-i/cpu.json). The host was also compiling Rust. No elapsed-time comparison or confidence interval applies. Both tables matched each other and every archived slot. The repeated baseline matched in both output and counts. Outside the boundary are field self-tests, point generation, general curve checks beyond the input equations, storage, lookups, allocation, control flow, mutation checks and the final reference comparison. This measures one certificate procedure only. It cannot establish a solver cost or compare against rho.

## One formula over the prime field for all nonzero graph points

[Symbolic Rust test](../../suite/tests/cm19/symbolic.rs) · [Exact coefficients](generic-j/tests.stdout) · [Input digests](generic-j/inputs.sha256) · [Direct build](generic-j/run.sh)

Let m = X⁴+4X²+3X+1 and f = X³+2X+6. Work in the finite algebra B = F7[X]/m. It is reduced because m and its derivative are coprime. The three-division polynomial is 3m. Adjoin Y with Y² = f. The coordinate Y is a unit here. For Q = (X,Y), the graph image is P = πQ−Q since 2Q = −Q. The slope through πQ and −Q equals Y s with s = (f³+1)/(X⁷−X). Elliptic addition gives L = fs²−X⁷−X and M = 1+s(X−L). Reduction gives P = (L,Y M) with [pcc:unverified]

    L = 3 + X + 5X²
    M = 6 + X + 5X² + X³.

Write A = Y T and T = T₀ + T₁ W + T₂ W² + T₃ W³. The two congruences for T are linear over B. For the first use T R_H ≡ M G² modulo N_H−L G. For the other use T R ≡ F² modulo N−X F. Monic normalization and elimination use only units witnessed by polynomial Bézout identities. All six equations hold for [pcc:unverified]

    T₀ =     4X      + 5X³
    T₁ = 3 + 3X + 6X² + 4X³
    T₂ = 5 +  X + 2X²
    T₃ = 2 + 2X + 3X² + 4X³.

With U₁,U₂ the two monic moduli, the exact norm is f T² − H = (3+X+X²+3X³) U₁ U₂. The multiplier is a unit. The earlier multiplicity argument therefore applies in every geometric component. The symbolic construction at 4cfcd345 takes no witness or point list as input. Changing the constant in T or the ordinate multiplier in the first congruence invalidated the equations. Specialization then recovered the eight nonzero witnesses. The origin was supplied separately. The negative cells still rely on the prior complete solve. This is a prime-field description of the kernel certificates. No reduction of the order-eleven scalar problem follows. [pcc:unverified]

The [Lean certificate](formal/CM19/Generic.lean) also gives a check independent of finite enumeration. For the tangent slope a at Q with 2Y a unit, (2Y)²(a²−3X) = −3m(X). The equality of the doubled and original abscissas therefore cuts out m = 0. A finite nonidentity point cannot equal its double, so this means 2Q = −Q. The derivative m′ = 4f is a unit on these roots. The [auxiliary Rust record](generic-j2/tests.stdout) prints the six inverses, slope factor and both quotient polynomials. The formal identities check the corresponding values in every characteristic-seven commutative ring subject to the stated hypotheses. [pcc:unverified]

## A mixed basis with an explicit inverse

There is a useful distinction between the two-cubic map and a mixed map. Write l, r, h, k for the pushes along p₁, p₂, H₃, K, respectively. Use d and c for the pullbacks along H₃ and p₂. Then the morphisms over F7 [pcc:unverified]

    D(P,Q) = dP + cQ                 R(A) = (lA, kA)

are inverse isomorphisms of unpolarized abelian varieties, given the earlier geometric pairing identities. Indeed k = 3r − b h, and [pcc:unverified]

    lD(P,Q) = P
    kD(P,Q) = 3(bP + 2Q) − b(3P + wQ) = Q

by bw = 5. This is an identity of homomorphisms. The kernel of D is therefore trivial as a group scheme. Its image is closed by properness and has dimension two by the fibre dimension theorem. The target is an irreducible surface, so the image is all of it. Consequently D R equals the identity after precomposition by a surjection, hence everywhere since the source is reduced and the target separated. This argument uses the proper maps, independently of the finite table. [pcc:unverified]

The pulled-back principal polarization has matrix D†D = ((3,w),(b,2)) in these coordinates. Its off-diagonal entries preclude treating D as a polarized product identification. The two-cubic map factors as [pcc:unverified]

    dP + δQ = D(P − wQ, 3Q).

Thus the degree-nine step is a triangular change followed by tripling one coordinate and the mixed isomorphism. Its kernel is exactly the graph already checked. In particular the mixed inverse needs no division, even on three-torsion. This also exposes a limitation. For a rational input on any cyclic line, applying the mixed inverse yields two elliptic coordinate problems with the same scalar. Multiple coordinates alone provide no demonstrated reduction in scalar recovery cost. [pcc:unverified]

The [suite control](../../suite/tests/cm19/mixed.rs) used Cantor composition of the older pullbacks, consumed each saved class by its reduced u,v, and compared all four pushes. It also verified the transition above, recomposition through p₁ and p₂, all 121 inverses and all 14,641 ordered additions. Swapping the coordinates failed on every one of the 110 off-diagonal pairs. The historical gamma routine uses a scalar inverse on the odd-order rational subgroup to construct d. The division-free assertion pertains to the inverse R on the actual Jacobian. [First compile failure](mixed-k/compile.stderr) · [Successful receipt](mixed-k2/tests.stdout) · [Formal hypotheses](formal/CM19/Mixed.lean). [pcc:unverified]

## Iterated Jacobian chain

Let S(P,Q) = dP + δQ. The actual Jacobian self-map S R is conjugate by D to T = R S on the elliptic product. Its mixed coordinates satisfy [pcc:unverified]

    T(P,Q) = (P−wQ, 3Q)
    Tⁿ(P,Q) = (P−aₙ wQ, 3ⁿQ),      a₀=0, aₙ₊₁=aₙ+3ⁿ.

Induction gives 2aₙ+1 = 3ⁿ. Equivalently aₙ₊₁=1+3aₙ as used in the replay. No division by two on points is involved. The quantity 2P+wQ is invariant because the change in its first term cancels the change in its second. The kernel of Tⁿ is the graph (aₙ wQ,Q) on E[3ⁿ]. As a geometric isogeny this has degree 9ⁿ and is separable since the characteristic is seven. On any finite subgroup where multiplication by three is bijective, the full pair survives every depth. [pcc:unverified]

On F7 points, w acts by three and the group has order eleven. The first five powers of three modulo eleven are 3,9,5,4,1. Thus Q ≠ O forces exact period five and Q = O gives a fixed point. At depth n, first-coordinate loss for a nonzero pair occurs precisely at P = 3aₙ Q with Q ≠ O. The five residues 3aₙ are 3,1,6,10,0. They are distinct. This predicts ten such inputs per step and fifty in total. [pcc:unverified]

The [replay](../../suite/tests/cm19/mixed.rs) builds its transition table directly from the saved P,Q,p₁,K columns. It checked the formula and invariant at every depth for all 121 inputs. The [raw receipt](chain-l/tests.stdout) confirms 11 fixed pairs and 110 of exact period five, 50 distinct losses of the first coordinate and all 1,331 checks of scalar compatibility. The full step is a permutation here. Repeating it five times returns the input, a negative result for any proposed benefit based solely on accumulating these transitions. [pcc:unverified]

## Field of definition of the iterated kernels

For depth n ≥ 1 over F(7ᵉ), the rational kernel is trivial if 4 does not divide e. Otherwise it has 9^min(n,1+v₃(e/4)) points. In particular the full geometric kernel first becomes rational at degree 4·3^(n−1). This describes when information can disappear from the whole pair, separately from the first-coordinate losses at level L. [pcc:unverified]

Indeed the graph commutes with Frobenius, so its rational points correspond to fixed vectors of πᵉ on E[3ⁿ]. This module is free of rank two over Z/3ⁿ by prime-to-characteristic torsion theory. Modulo three, π satisfies the irreducible polynomial X²+1. A vector nonzero modulo three and its image therefore form a basis modulo three and lift to a basis at every level by the determinant criterion. In this basis the columns of π are (0,1) and (−7,−3). Modulo three this action has order four on every nonzero vector. Thus πᵉ−1 is invertible when 4 does not divide e. [pcc:unverified]

For e = 4·3ʳ·m with 3 not dividing m, work in the commutative subring generated by π. The trace equation gives π⁴ = 1+3U₀ with U₀=5(π−1) and U₀(−4−π)=55. Thus U₀ is invertible modulo three. Cubing 1+3sU gives 1+9s(U+3sU²+3s²U³). By induction π^(4·3ʳ) = 1+3^(r+1)Uᵣ with Uᵣ congruent to U₀ modulo three. Taking the residual m-th power multiplies the leading coefficient by m modulo three, still a unit. The fixed vectors are therefore precisely those killed by 3^(r+1). Counting on the rank-two module gives the formula. [pcc:unverified]

The [native check](../../suite/tests/cm19/mixed.rs) enumerates all vectors separately at levels one through four and applies the companion matrix successively to degree 108. Every one of the [432 recorded counts](fields-m/tests.stdout) agreed. The saved quartic coordinates provided a second first-level check for every degree. Higher levels are matrix checks. They do not construct extension-field divisors. The [Lean proof](formal/CM19/Lift.lean) verifies the factorization and unit calculation in the generated ring. Torsion theory and the identification of this representation remain external. [pcc:unverified]

## Primitive integer inputs survive every depth

Let a,c be coprime integers. Encode Q as (aQ,cQ) and take n steps. Put t=3ⁿ, k=aₙ and write (X,Y) for the two outputs. Then [pcc:unverified]

    X = (a−kcw)Q,   Y = tcQ,   2X+wY = (2a+cw)Q.
    (2a+cb)(2X+wY) = N Q,      N = 4a²+2ac+5c².

Here b is the dual of w, so b+w=1 and bw=5. Modulo three, N is (a+c)²+c². The only way for both squares to sum to zero in F3 is for both to vanish. That would make a and c divisible by three, contrary to coprimality. Choose integers u,v with ua+vc=1 and r,s with rN+st=1. Then [pcc:unverified]

    U = u(tX + kwY) + vY = tQ,
    r(2a+cb)(2X+wY) + sU = Q.

This integral homomorphism is a left inverse on the encoded curve, even when three divides the point order. It recovers the input point without dividing by three or knowing its order. Consequently the full two-coordinate chain preserves and reflects scalar relations on each primitive integer line. The argument also covers the axes, including c=0. It does not apply to arbitrary endomorphism slopes. For (wQ,Q) with Q in E[3], the first step returns (O,O). [pcc:unverified]

[Combined target](lines-n/tests.stdout) at 9cacea6b verified all 32 coprime integer pairs in the box. It recovered 1,760 rational outputs and 839,808 companion-module outputs, including signs and axes. The eight nonidentity geometric graph inputs all died as predicted. Cargo recorded exit zero, but the outer command transport returned 1 after printing the success summary. The cause is unknown. A [bounded replay](lines-n-check/tests.stdout) of the same hashed binary passed all seven tests and matched every stdout line except the timing summary. The [isolated Clippy check](lint-n/command) passed with warnings denied. The inherited suite lint failure remains open. [pcc:unverified]

## One exceptional Frobenius slope

The preceding criterion extends to primitive pairs α,γ in A = Z[π], meaning uα+vγ=1 for some u,v in A. Set z=2α+wγ. For any n≥1 the input line (αQ,γQ) has kernel exactly E[3ʰ] after n steps, where h=min(n,v₃(z)). Here v₃ measures divisibility of both coefficients in the basis 1,π and v₃(0)=∞. [pcc:unverified]

Indeed X=(α−kwγ)Q and Y=tγQ still give zQ=2X+wY and tQ=u(tX+kwY)+vY. Conversely, if zQ=tQ=0, then Y=0 and 2X=0. Also tX=0. Since t is odd this forces X=0. Thus the kernel is the simultaneous kernel of t and z. The algebra A/3 is the field with nine elements. After removing the common power of three from z, its residue is a unit and so is its action on each 3-power level. This gives the stated kernel as a group scheme because t is prime to seven. If h=0 the conjugate norm of z is prime to t. Bézout applied to that norm and t supplies a left inverse just as above. A nontrivial kernel precludes a left inverse. [pcc:unverified]

The unique exceptional projective residue is (w:1), since 2=−1 modulo three. The fixed slope (w,1) has z=3w and loses exactly E[3] at every positive depth. In contrast (−w,2) is primitive since bw=5 and 5−2·2=1. It has z=0 and loses all E[3ⁿ]. The depth-dependent growth therefore depends on the lift of a residue slope. Over the prime field even the exceptional slopes retain the order-eleven input. Over extension fields intersect the displayed geometric kernel with the fixed subgroup computed in M. [pcc:unverified]

There is also a short ideal proof. Use lower-case x,y for the output endomorphisms X=xQ and Y=yQ. The identities z=2x+wy and t=u(tx+kwy)+vy give one inclusion. The reverse follows directly from x=αt−kz and y=γt. Thus (x,y)=(z,t) as ideals even before applying them to points. [pcc:unverified]

The [precision-81 replay](slopes-o/tests.stdout) used all 6,561 affine lines (α,1) and 729 remaining lines (1,γ) with γ divisible by three. A primitive local pair has a unit in one coordinate, so these disjoint charts exhaust the projective line. The code applies the companion action directly at each step and checks containment and cardinality against the valuation. The counts below are numbers of lines. [pcc:unverified]

| Depth | Kernel size 1 | 9 | 81 | 729 | 6,561 |
|---:|---:|---:|---:|---:|---:|
| 1 | 6,561 | 729 | 0 | 0 | 0 |
| 2 | 6,561 | 648 | 81 | 0 | 0 |
| 3 | 6,561 | 648 | 72 | 9 | 0 |
| 4 | 6,561 | 648 | 72 | 8 | 1 |

For a separate count at precision 3ᵐ, the second chart never contributes a loss. In the first chart the condition for height at least j, with 1≤j≤min(m,n), fixes α modulo 3ʲ because 2 is invertible. This leaves 9^(m−j) lifts. Taking adjacent differences gives the exact smaller height counts. In particular exactly one tenth of the lines lose some geometric input at every positive depth. This fraction describes uniform projective residues, with no inference about a distribution of real algorithms or their costs. [pcc:unverified]

## A prime-field projection and its exact cost in lost points

The trace to F7 on E(F2401) simplifies to a scalar. Indeed π²+3π+7=0 gives 1+π+π²+π³=15 in the endomorphism ring. The trace on E(F7) is multiplication by four. Its inverse there is three because 3·4 = 1 modulo eleven. Thus the actual retraction is [45], with complementary projection [−44]. [pcc:unverified]

The equation π⁴−1=15(π−1) makes every geometric 15-torsion point rational over F2401. Since gcd(11,15)=1, the two projections split E(F2401) as E(F7) plus E[15]. The characteristic polynomial gives trace −5 for π² and −73 for π⁴, hence 55 and 2,475 points over the quadratic and quartic fields. The 11·225 sums already account for the quartic group. Every fibre of [45] has 225 elements. In particular this is a descent to the prime field for coordinates, with a precise kernel. On an input already in the prime-field subgroup its effect is the identity. It does not recover the scalar. [pcc:unverified]

The [native test](../../suite/tests/cm19/trace.rs) uses a different decomposition for the check. The π²-fixed points and the π²-negated points are E(F49) and the twist (2+i)y²=x³+2x+6 over F49. They intersect trivially since the first has odd order. The 55 and 45 points found on them therefore give all 2,475 quartic points without duplicates. The code forms group tables in the two components, checks associativity and Frobenius compatibility, and replays the projection on every pair of components. For the twist the chord slope has been divided by z, so its square needs the factor z²=2+i in the addition formula. The twist contains all nine archived three-torsion points. On these coordinates exactly the line (w:1) killed the eight nonzero inputs among the ten residue lines. [Raw receipt](trace-p/tests.stdout) · [Ring identities](formal/CM19/Trace.lean). [pcc:unverified]

## Alternating two different Jacobian projections

The second mixed projection R′=(h,r) inverts the pullbacks (p₁*,δ). Indeed h p₁* = 1 by duality from l d = 1, r p₁* = 0 by the two degree-two factors, and hδ=0, rδ=1. Equal dimension gives the other direction as in K. So T′=R′S takes (P,Q) to (3P,bP+Q). Combining actual maps in the order B=T′T gives [pcc:unverified]

    B = ((3,−3w),(b,−2)),      B² = B−9I.

On rational points the eigenvalues modulo eleven are 2 and −1. They are distinct. The first has order ten, the second order two. Thus the origin is fixed, the ten nonzero vectors in the second eigenspace have period two and all other 110 have period ten. The difference B−TT′ has rows (5,−2w),(−2b,−5) and determinant −45, a unit modulo eleven. Therefore reversing the order changes every nonzero rational output. At depth two the second row (b,−11) erases the second output for every input (O,Q), though the first output retains the input scalar. [pcc:unverified]

Write Bⁿ=uB+vI. Start at (0,1) and update to (u+v,−9u). The determinant 9u²+uv+v² equals 9ⁿ, and after any positive number of steps (u,v) is (1,0) modulo three. The bottom row is (ub,v−2u), with second entry a unit modulo three. The adjugate shows every kernel pair lies in E[9ⁿ]². Conversely, given P in E[9ⁿ], there is a unique Q there satisfying the bottom equation. The determinant identity then annihilates the top row after multiplication by v−2u, which is invertible on that torsion. This proves the kernel is a graph over E[9ⁿ]. All of this torsion is étale. [pcc:unverified]

Compare (S†S)ⁿ=[3ⁿ]I. Its kernel E[3ⁿ]² has the same size 81ⁿ but exponent 3ⁿ, whereas the alternating kernel has exponent 9ⁿ. The latter is fully rational first at extension degree 4·3^(2n−1). Equal degrees conceal a genuine difference in the transferred subgroups. [pcc:unverified]

The [direct test](../../suite/tests/cm19/lines.rs) read the two transitions from the archived pushes and checked all rational periods, scalar relations and both orders. It also compared every pair in the companion model of E[81]² with the graph equations for n=1,2. Of 81 and 6,561 kernel pairs, respectively 72 and 6,480 lay outside the corresponding adjoint kernels. [Native output](alternating-q/tests.stdout) · [Lean identities](formal/CM19/Alternate.lean). This changes the intermediate kernels but still yields a finite rational cycle. [pcc:unverified]

## How much of the history does a kernel remember?

For any nonempty word of n steps from T and T′, the geometric kernel is a graph P=w sQ on E[3ⁿ]. Two length-n words have the same kernel exactly when their first max(n−2,0) choices agree. In particular distinct kernels first appear at depth three. [pcc:unverified]

To see this, the product has determinant 3ⁿ and the adjugate forces any kernel point to be killed by 3ⁿ. On that torsion w is invertible because bw=5. In coordinates P=wZ the two matrices have rows ((1,−1),(0,3)) and ((3,0),(5,1)). Each one-step kernel is the graph Z=Q on E[3]. Prepending a step to a suffix with slope s gives [pcc:unverified]

    f₀(s) = 1+3s,          f₁(s) = s/(3−5s).

For the first step this follows by setting Z−Q=s(3Q). For the other, 3Z=s(5Z+Q). The denominator is a unit at three since s≡1 modulo three. The output second coordinate in the latter case is 3Q/(3−5s), which is killed by the required power of three. In both cases the graph condition is sufficient and necessary. Each recursion raises the precision by one digit. In fact f₀(s)−f₀(t)=3(s−t), and f₁(s)−f₁(t)=3(s−t)/((3−5s)(3−5t)). [pcc:unverified]

At depth two both slopes equal 4 modulo 9. All subsequent slopes stay in that residue class. On this ball f₀ gives 13 modulo 27 and f₁ gives 22 modulo 27. Thus when two histories first differ after j common initial steps and have at least three steps left, their slopes differ at valuation exactly j+2. With fewer steps left the kernels coincide. Their intersection is the graph restricted to E[3^min(n,j+2)], because w remains invertible there. In particular there are 2^max(n−2,0) distinct kernels and every kernel at depth at least two comes from exactly four histories. This identifies redundancy in the kernel description alone. The outputs can differ, as Q demonstrates. [pcc:unverified]

The [Rust test](../../suite/tests/cm19/lines.rs) constructed the normalized products as signed integer matrices in chronological order. It independently evaluated the slope recursion from the end of the word, checked both matrix rows, and compared pairwise overlaps by a gcd. Every word through depth twelve agreed, including 8,386,560 pair comparisons at depth twelve alone. The test also exhausted the two scalar coordinates at each depth through five. At depth twelve there were 4,096 words, 1,024 geometric kernels and 1,059 different actions on the 121 rational inputs. [Full records](history-r/tests.stdout) · [Formal polynomial checks](formal/CM19/History.lean). [pcc:unverified]

**The geometric maps themselves form a free monoid.** Equal maps have equal degrees and hence equal lengths, because both steps have degree nine. Their kernels force their initial n−2 choices to agree for n≥2. Precomposition with this common prefix is cancellable by surjectivity of isogenies. The four suffixes of length two are distinct already on the 121 rational pairs, as are the two of length one. Thus no two different words represent the same geometric map. This applies also on the Jacobian by conjugation with D. The rational action already has collisions at depth five. Therefore rational agreement alone cannot prove equality of these geometric maps. [pcc:unverified]

## Exact rational image and a collision invisible over F7

Every step on the 121 rational inputs has determinant three modulo eleven. Its multiplicative order is five. A fixed nonzero determinant admits 120 possible nonzero first columns and eleven second columns for each first column. Thus at most 1,320 matrices occur at a single depth and at most 6,600 in the union. [pcc:unverified]

The [finite closure](closure-s/tests.stdout) reaches 1,320 for the first time at depth 17. Left multiplication by either invertible generator maps a full determinant slice bijectively to the next one. Thus all later depths are full in their slice. The union has 6,597 elements at depth 20 and reaches 6,600 at depth 21. Consequently the rational image consists exactly of the invertible matrices of square determinant. The search kept one representative per permutation at a fixed depth. Equal permutations have equal continuations, so this loses no reachable action. At each step an independent modulo-eleven matrix was checked on all 121 inputs. The finite label table is local to this control. It does not enter the coordinate evaluator. [pcc:unverified]

One first-depth collision is 01010 versus 10101 in chronological order. In original rational coordinates both actions are ((0,2),(5,0)). In normalized integral coordinates their matrices are ((−11,8),(15,−33)) and ((−33,−3),(−40,−11)). The kernel slopes 67 and 103 modulo 243 differ by 36 and hence agree exactly through the second ternary digit. Their geometric kernels intersect in 81 points. This pair is a concrete obstruction to inferring equality of geometric chains by exhaustive rational tests. [pcc:unverified]

## Where the colliding maps agree

For the two histories in S, multiply the original step matrices using bw=5. Their difference on the elliptic product is [pcc:unverified]

    Δ = [11] N,       N = ((2,w),(b,−2)),       N² = [9] I.

The off-diagonal terms cancel upon squaring N. Thus Δ kills all pairs of eleven-torsion points and its kernel lies in E[99]², since NΔ=[99]I. Decompose this torsion by coprimality of 9 and 11. On E[9]², eleven is a unit and the first row of N forces P=−(w/2)Q, where 2 is invertible modulo nine. This suffices for the second row by bw=5. Hence the full agreement locus is the direct sum of E[11]² and this graph over E[9]. It is étale in characteristic seven. [pcc:unverified]

On E[11] the characteristic polynomial has the distinct roots 1 and 7 modulo eleven. The order of 7 modulo eleven is ten. The rational size of E[11] is thus 121 in degrees divisible by ten and eleven otherwise. Square this quantity and multiply by the level-two fixed count from M to obtain the number of agreeing pairs. Agreement on the full group first fails in extension degree two, where E(F49) has 55 points and only 121 pairs agree. Over the quartic extension the predicted agreement count is 1,089. Full geometric agreement torsion becomes rational first at degree lcm(10,12)=60. [pcc:unverified]

A [quadratic disagreement](collision-t/tests.stdout) is already visible at (O,(0,i)) with i²=−1. The history 01010 gives ((6,2i),(6,5i)), whereas 10101 gives ((6,5i),(0,6i)). The two eigenspaces had 121 and nine agreeing pairs. Their product gives 1,089 over the quartic field. The test also found all 14,641 distinct images of N on the eleven-torsion pair module and verified each of the 60 fixed counts. [Lean factors](formal/CM19/Collision.lean). [pcc:unverified]

## Sharp torsion precision for distinguishing histories

Suppose the length n is given. Viewing the entire chain on E[3ᵐ]² distinguishes all length-n projection histories exactly up to depth one for m=1, and up to depth 2m−2 for m≥2. This concerns full actions at a prescribed torsion level. It is stronger than comparing kernels and different from testing the group of rational points. [pcc:unverified]

Use the integer matrices A₀=((1,−1),(0,3)) and A₁=((3,0),(5,1)) in normalized coordinates. They act on the two scalar components of any torsion basis identically. Equality on the entire module is equivalent to equality of the two matrices modulo 3ᵐ. Modulo three their images are the two distinct coordinate axes and their kernels are the same diagonal. Neither image is contained in this kernel. Thus every nonempty product is nonzero modulo three and its image identifies the last step. If the last steps agree, multiplying on the left by that step's adjugate and cancelling three recovers equality of the shorter matrices modulo 3^(m−1). This identifies the last min(m,n) choices. [pcc:unverified]

If n>m, the kernel on E[3ᵐ]² is the earlier graph reduced to that level. By R it determines the first max(m−2,0) choices. The two intervals cover every choice if n≤2m−2. For m=1 the last choice alone covers n=1. [pcc:unverified]

For sharpness put C=A₀−A₁. Direct multiplication gives A₀ C A₁=3C and A₀² C = 9((2,−1),(−5,2)). For m≥2 take a prefix of m−2 ones, a single differing bit, and a suffix of m zeroes, in chronological order. The matrix difference is [pcc:unverified]

    A₀ᵐ C A₁^(m−2) = 3ᵐ ((2,−1),(−5,2)).

This vanishes at precision m and survives at m+1. At m=1 use 00 versus 10, with difference A₀ C divisible by three but not nine. Appending the same steps gives collisions at every longer length. Thus for n≥2 the least sufficient exponent is ceil((n+2)/2). This shows exactly how much geometric information a prescribed torsion test can certify in this family. It gives no scalar solver. [pcc:unverified]

The [boundary enumeration](precision-u/tests.stdout) tested every word through the first collision for m=1,…,9. At m=9 the first sixteen levels were injective. The 131,072 length-17 words gave 130,560 distinct actions. Both basis columns matched a separate modular recurrence. For m=1 all 81 pairs of archived quartic torsion inputs gave equal results under 00 and 10. These are exact geometric torsion controls. They do not imply any reduction in scalar recovery cost. [pcc:unverified]

## Which words collide at the boundary?

For m≥2 put k=m−2. At length 2m−1, the common prefix of k letters and the common suffix of m letters leave only one possible differing bit. For a prefix p, write p* for its reversal with every bit toggled. Then all boundary collisions are precisely [pcc:unverified]

    p 0 p* h     versus     p 1 p* h,     length(h)=2.

To see sufficiency, write P for the prefix matrix and P* for that of p*. The two identities A₀ C A₁=A₁ C A₀=3C give P* C P = 3ᵏ C by successively removing the innermost complementary pair. Each column of C satisfies Z=4Q modulo nine. By R every two-letter matrix H therefore kills these columns modulo nine. Hence H P* C P vanishes modulo 3ᵐ. [pcc:unverified]

For necessity take an arbitrary suffix matrix S of length m with S C P zero modulo 3ᵐ. The image of C P contains a primitive vector because C modulo three has kernel the diagonal and P modulo three has image an axis, or P is the identity for k=0. A primitive vector belongs to only one graph line Z=sQ at this precision, since its second coordinate must be a unit. The kernel of S therefore coincides with the kernel of H P* for either choice of each final bit. By R this forces its first k letters to be p*. There are 2ᵏ choices of p and four of h. Each collision class has exactly two words and there are 2ᵐ such pairs. For m=1 the last bit alone distinguishes the two actions, again giving two pairs. [pcc:unverified]

The [pair control](boundary-v/tests.stdout) grouped equal matrix actions before generating predicted labels. Every observed pair agreed with the rule at each of ten precisions. At the new precision m=10, all 524,288 histories of length 19 gave 523,264 distinct matrices, with 1,024 doubletons and no larger class. Flipping the same interior suffix bit on both sides broke the collision for each of 8,192 tested positions. Every pair separated at the next precision. The [formal construction](formal/CM19/Boundary.lean) proves the equality for any prefix and any two final bits in every commutative ring annihilated by the indicated power of three. The necessity argument and classification of image lines remain written mathematics. [pcc:unverified]

## Combining rational and torsion tests

For histories of a given length, adding the entire rational action extends the separation threshold by exactly four steps. The first collision moves from two to six for m=1 and from 2m−1 to 2m+3 for m≥2. Here m denotes the precision on E[3ᵐ]². This is a statement about distinguishing maps. It gives no scalar recovery algorithm. [pcc:unverified]

Indeed, two histories that agree on the torsion have a common prefix of length k=max(0,m−2) and a common suffix of length m whenever their length allows a collision, by U. On the rational group the common factors are invertible, so the middle blocks must agree modulo eleven. The [rational enumeration](closure-s/tests.stdout) is injective through length four and gives 30 distinct actions at length five. Direct multiplication gives two disjoint relations, accounting for the entire deficit of two. In the normalized coordinates with C=A₀−A₁, the differences in chronological order are [pcc:unverified]

    00000 − 11111   →   121 C
    01010 − 10101   →   −11 C

Both factors are units modulo three. Therefore replacing the middle bit in V by either block pair preserves the exact ternary condition in both directions. This proves minimality and gives precisely 2^(m+1) pairs, including four at m=1. The common factors and C are invertible modulo eleven, so the two families have exact eleven-adic valuations two and one respectively. At modulus 121 only the constant blocks still collide. [pcc:unverified]

The [joint check](joint-w/tests.stdout) used reverse matrix products modulo 11·3ᵐ and separate forward evaluations modulo eleven and 3ᵐ. All predicted sets matched for m=1 through 8. At m=8, 524,288 histories gave 523,776 actions. All 512 pairs separated at the next ternary precision, and 256 separated modulo 121. The latter is a geometric matrix control, since E(F7) itself has only eleven points. [pcc:unverified]

## Exact agreement in original coordinates

When m≥2, the difference for each joint collision is multiplication by c·3ᵐ followed by an automorphism of E², with c=121 for constant blocks and c=−11 for alternating blocks. In particular the full geometric agreement kernel is E[|c|·3ᵐ]². This conclusion needs no assumption that w acts invertibly. [pcc:unverified]

Use the two original letters and C′=((−2,−w),(−b,2)). Direct multiplication using wb=5 gives the same five-letter differences c C′. Each complementary pair contributes a factor three by the original-coordinate identity. The last two letters h contribute nine times the following matrix U(h), obtained by multiplying their product into C′. [pcc:unverified]

| h | First row | Second row |
|---|---|---|
| 00 | (2,−w) | (−b,2) |
| 01 | (1,−w) | (0,−1) |
| 10 | (1,0) | (−b,−1) |
| 11 | (−2,−w) | (−b,−2) |

All four determinants are −1. Reversing h and toggling both bits gives the inverse. Thus the only kernel is that of the scalar, even on the five-primary part where cancellation by w would be invalid. The case m=1 has only one final letter and is outside this statement. [pcc:unverified]

The [integrated test](combined-x/tests.stdout) checked both components of the actual difference for 56 word pairs across m=2 through 4. Each pair agreed on 121 of 3,025 inputs in the plus summand and 81 of 2,025 in the minus summand. By direct sum this is 9,801 quartic agreements per pair. [pcc:unverified]

## One final letter leaves an extra graph

For m=1 the difference factors as [3c] times V, with rows (1,−w),(−b,2) for a final zero and (−2,−w),(−b,−1) for a final one. Each determinant is −3. Its adjugate forces the kernel of V into E[3]², where either two-row condition reduces to P=wQ. Hence agreement on the three-primary part is the inverse image of this graph under [3]. There are nine graph points and each has 81 preimages. On the eleven-primary part V is invertible and agreement is exactly E[|c|]². No other primes occur. All four word pairs passed the [coordinate and modulus-nine checks](combined-z/tests.stdout), including 27 scalar solutions per torsion basis component. [pcc:unverified]

## When can an extension retract onto the prime field?

**For this curve a group homomorphism from E(F7ᵉ) to E(F7) fixing all rational points exists exactly when 11 does not divide e.** If 11 divides e, every such homomorphism into the rational group is zero on the rational subgroup, even without a Frobenius-equivariance condition. This excludes any composition of homomorphisms defined on the entire extension group and ending in a group of exponent eleven as a faithful transfer of these rational inputs. It leaves open maps defined on smaller domains. [pcc:unverified]

For positive e the sum of the first e Frobenius powers lands in the rational group and acts there as multiplication by e. If e is prime to eleven, multiplying the trace by its inverse scalar modulo eleven gives a retraction. Conversely the [explicit witness](combined-z/tests.stdout) over degree eleven satisfies [11]S=(1,3), which generates the rational group. This field embeds in every extension of degree divisible by eleven. Any homomorphism to a group killed by eleven sends [11]S to zero. The same obstruction applies to both coordinates of the elliptic product and, under the mixed isomorphism, to the Jacobian. [pcc:unverified]

An independent derivation starts from any geometric R with [11]R=Q for a nonzero rational Q. Such a lift exists by surjectivity of multiplication. Put S=9(π−7)R. Then [11]S=−54Q=Q. The characteristic polynomial gives (π−1)(π−7)=−11π, so πS−S=−9Q. Iterating eleven times fixes S, as required. [pcc:unverified]

The [Rust witness](../../suite/tests/cm19/eleven.rs) works modulo X¹¹−X−1. The polynomial divides X^(7¹¹)−X and has no linear factor, which proves irreducibility since eleven is prime. The order recurrence gave 1,977,296,453 points. The first successful abscissa was X+2. Multiplication by 16,341,293 produced S. Repeated addition and binary multiplication agreed throughout its order-121 subgroup. On that subgroup π acted by 23 and the unscaled trace by 11. Thus the trace is onto even in this example where no retraction exists. [pcc:unverified]

## Minimum exponent when the whole extension is the domain

Write e=du with d=11ᵛ and u prime to eleven. For this curve the smallest possible exponent of a finite abelian target admitting a homomorphism from E(F7ᵉ) injective on the rational subgroup is exactly 11d. For two copies, faithfulness on the whole rational product forces a subgroup isomorphic to two copies of the cyclic group of order 11d. These are structural bounds, independent of the cost of evaluating a map. [pcc:unverified]

First consider degree d alone. The two roots of the Frobenius polynomial lift uniquely from 1 and 7 modulo eleven by Hensel's lemma. Call them λ and μ respectively. Since the polynomial takes value 11 at one and 1−μ is a unit, λ−1 has valuation one. For x congruent to one modulo eleven, the binomial expansion gives v₁₁(x¹¹−1)=1+v₁₁(x−1) for x≠1. Thus λᵈ−1 has valuation v+1. Meanwhile μᵈ is still 7 modulo eleven since d is one modulo ten. The point count (1−λᵈ)(1−μᵈ) therefore has eleven-part 11d. The two distinct eigenvalues modulo eleven imply a one-dimensional fixed space on E[11], so the eleven-primary subgroup H at degree d is cyclic. [pcc:unverified]

Every nontrivial subgroup of H contains its order-eleven subgroup, which is E(F7). Hence any map faithful on rational inputs is injective on H. The same kernel argument works on H² since any nonzero subgroup contains a point of order eleven. To attain the bound, take relative trace from degree e to d. It acts by u on H. If the degree-d group has order 11d·a, follow trace by the scalar a·(au)⁻¹, with the inverse taken modulo 11d. This kills the prime-to-eleven part and fixes H. It works coordinatewise and transports across the mixed isomorphism under the earlier hypotheses. The image need not consist of rational points when d>1. [pcc:unverified]

The [35 companion checks](combined-aa/tests.stdout) used v=0 through 6 with u=1,2,5,10,13. All seven determinant valuations matched exactly. The lifted vector separated one digit higher and relative trace scaled by the inverse of u fixed it at the predicted precision. At u=10 the independent order-eleven direction was rational over the extension and mapped to zero. These are module checks. Z supplies the separate degree-eleven point calculation. [pcc:unverified]

## Smaller domains and the role of Frobenius stability

Let R=E(F7) and let D be any subgroup of E(F7ᵉ) containing R. A retraction D→R exists if and only if R intersects [11]D trivially. Necessity follows because every map into R kills [11]D. Conversely R then injects into the vector space D/[11]D over F11. Extend a basis of its image to a basis of the quotient and project onto that line. This proves existence without requiring Frobenius stability or giving a cost bound. [pcc:unverified]

If D is stable under π, the criterion takes a stronger form. Split off the prime-to-eleven part by the primary decomposition. On the eleven-primary part the two lifted eigenvalues differ by a unit, so the projector (π−μ)/(λ−μ) is an integral polynomial modulo the group exponent and preserves D. Its image lies in the cyclic λ-component, whose subgroup of order eleven is R. Therefore D admits a retraction exactly when this projection has image R. The unique largest stable domain is R plus the entire μ-component and the prime-to-eleven part. Projection onto R there commutes with π. This uses only the distinct roots modulo eleven and rank one of each lifted eigenspace. [pcc:unverified]

At degree 110 the two eigenvalues raised to 110 are one modulo 121. Work inside E[121] with coordinates (x,y) in the lifted basis, taking R generated by (11,0). In the quotient by R the first factor has order eleven. A subgroup either contains this factor or projects injectively to the cyclic second factor. The latter case gives a graph into the first factor. This exhausts all domains. Divisibility of (11,0) by eleven requires some representative with x=1 modulo eleven and y=0 modulo eleven. In its absence, x modulo eleven factors through y modulo eleven, hence x−ky lands in 11 times the coefficient ring for some k. This gives the explicit retraction (x,y)↦(x−ky,0). [pcc:unverified]

The [exhaustive module check](combined-ab/tests.stdout) found 26 domains. Of these, 13 retract, including three of the six stable domains. Eleven retractable domains each have 1,331 elements, the maximum size. Their defining congruences are x=ky modulo eleven for the eleven choices of k. Only k=0 is stable, since Frobenius scales the two coordinates differently modulo eleven. Every negative has an explicit division witness. This is a test inside E[121], independent of any assertion about higher torsion in the extension. [pcc:unverified]

## Projection and admission in degree eleven

In Z the subgroup of order 121 generated by S is the entire eleven-primary part. The remaining summand has order a=16,341,293. The trace kills that summand because its image has order dividing eleven. On the cyclic part trace equals multiplication by eleven by the coordinate check in Z. Thus the largest stable domain is exactly the kernel of trace. Multiplication by a kills the other summand, is invertible on the cyclic part and fixes the rational subgroup because a is one modulo eleven. Testing whether [a]P is rational therefore gives the same decision. On admitted inputs both return [a]P. [pcc:unverified]

The [AC run](ac/tests.stdout) charged field verification and the common 242-point panel afresh. Here one multiplication means one call in the degree-eleven field, including squarings, formula checks and operations inside inversion. Group additions include calls with the identity. Integer indexing, comparisons and memory are outside these counts. No timing or solver comparison. [pcc:unverified]

| Multiplications | Setup | Panel | 22 accepted | 220 rejected | Total |
|---|---:|---:|---:|---:|---:|
| Projection first | 51 | 19,169 | 45,108 | 472,560 | 536,888 |
| Trace first | 51 | 19,169 | 59,839 | 167,200 | 246,259 |

The repeated projection arm matched exactly. Trace increased work for admitted inputs. The panel deliberately overrepresents rejection and uses only two translations. The observed savings do not imply savings on a stream of admitted inputs. [pcc:unverified]

## Integral projection from the Frobenius polynomial

In the commutative endomorphism ring generated by π, set U=4535+388π. Reducing powers with π²+3π+7=0 gives (π−1)U=Tr and U times its conjugate equals 16,341,293. Thus UP is rational exactly when P has trace zero. On rational inputs U acts by 4923, which is six modulo eleven. Hence 2U fixes the rational subgroup. On the prime-to-eleven summand U has rational image and so vanishes. This proves 2U agrees with the AC projection throughout the admitted domain. No endomorphism inversion is needed. [pcc:unverified]

Write Tⱼ for the sum of the first j conjugates. Compute T₂, T₄=T₂+π²T₂, T₅=P+πT₄, T₁₀=T₅+π⁵T₅ and T₁₁=P+πT₁₀. This uses five group additions and ten Frobenius applications. The [AD comparison](ad/tests.stdout) counted the same field calls as AC, including common verification and fixture construction. The coefficient recurrence and rational-coordinate comparison use integer work outside the field counts. [pcc:unverified]

| Method | Accepted | Rejected | Total with fixture and setup |
|---|---:|---:|---:|
| Sequential trace then scalar | 59,839 | 167,200 | 246,259 |
| Short trace then scalar | 53,664 | 102,300 | 175,184 |
| Short trace then quotient | 35,939 | 102,300 | 157,459 |
| Quotient with rationality check | 27,740 | 265,980 | 312,940 |

Direct U used the fewest multiplications on accepted inputs. Short trace followed by U had the lowest panel total. Every arm matched the 22 positives and 220 negatives and the short scalar repeat was exact. These costs depend on this evaluator, including its affine inversion and final unused doubling in binary multiplication. No inference about solver cost follows. [pcc:unverified]

## Three new translations with matched doubling

The first [AE compile](ae/compile.stderr) failed at a JSON macro expression. The [corrected comparison](ae2/tests.stdout) grouped the predicate, without changing its meaning. The three input blocks translate by 2T, 3T and 5T, all distinct and nonzero. Scalar and joint evaluation both start with a leading bit. Normalizing the quotient takes one doubling. [pcc:unverified]

| Multiplications | Accepted (33) | Rejected (330) | Total including setup and panel |
|---|---:|---:|---:|
| Scalar | 70,674 | 708,510 | 813,102 |
| Short trace then scalar | 84,072 | 153,450 | 271,440 |
| Short trace then quotient | 54,357 | 153,450 | 241,725 |
| Direct quotient | 41,520 | 398,970 | 474,408 |

Each arm used 51 setup and 33,867 panel multiplications. Direct quotient again cost less on the admitted subset. The filter reduced work on the much larger rejected subset. The rejected totals matched exactly between both short filters. These are deterministic field costs on a selected subgroup and three translations, without any scalar recovery benchmark. [pcc:unverified]

## Exact division by Frobenius minus one

Let δ=π−1 and e=u·11ᵛ with u prime to eleven. In Z[π] write πᵉ−1=δ^(v+1)Uₑ. Then Uₑ is integral and has residue u·6ᵛ modulo δ. For the base case use the u-term geometric sum. The quotient ring modulo δ is F11 because the characteristic polynomial takes value eleven at one. [pcc:unverified]

For the induction put y=πᵉ=1+δt. The sum 1+y+⋯+y¹⁰ starts with 11+55δt and all other terms are multiples of δ². Use 11=δ(−4−π). Dividing this sum by δ therefore gives −5 modulo δ, or six. Multiplication by this quotient advances from e to 11e. This proves exact divisibility since the residue stays nonzero. [pcc:unverified]

On E(F7ᵉ) the image of Uₑ is killed by δ^(v+1). The kernel of δ^(v+1) is the cyclic λ-component H of AA. Indeed δ has degree eleven and is separable, so this kernel has 11^(v+1) points. It contains H since λ−1 has valuation one. The residue calculation shows Uₑ is an automorphism on H. It kills the remaining components because it commutes with Frobenius, preserves each component and takes values in H. Hence UₑP is rational exactly on the largest stable domain of AB. Multiplication by the inverse of u·6ᵛ modulo eleven then gives the retraction on that domain. Relative trace and scalar projection in AA provide a separate existence proof. [pcc:unverified]

The [35 AF checks](af/tests.stdout) divided integer pairs modulo 11^(2v+3), discarding one digit after each exact division. They covered both lifted eigenlines and the relevant orders on each line. At e=121, dividing the trace just once gives zero on rational inputs. The second division restores a nonzero residue. Only degree eleven has the direct coordinates of AC–AE. No evaluation cost for the larger fields follows from this recurrence. [pcc:unverified]

## Minimum degree of a normalized endomorphism

Consider curve endomorphisms over F7 sending the largest stable domain into R and fixing R. Write B for the size of E(F7ᵉ) divided by 11^(v+1). The isogeny Uₑ is separable of degree B since its product with δ^(v+1) is the separable πᵉ−1. Its entire geometric kernel K lies in E(F7ᵉ), and the stable domain is R⊕K. Any competing endomorphism must kill K. Indeed its prime-to-eleven part has no image in R, and on the μ-part δ is invertible whereas δ kills R. Hence the competitor factors through Uₑ by the quotient property of a separable isogeny. The factor descends to F7 by uniqueness. [pcc:unverified]

The curve is ordinary since its trace −3 is prime to seven. The order Z[π] has fundamental discriminant −19, so it is already the maximal endomorphism order. Thus the required factor is a+bπ with a+b congruent modulo eleven to r=(u·6ᵛ)⁻¹. Conversely every such factor works. Its degree is N=a²−3ab+7b². A centered integer representative of r gives N≤25. Since 4N=(2a−3b)²+19b², any minimizer has |b|≤2 and |a|≤8. [pcc:unverified]

The [AG enumeration](ag/tests.stdout) and a wider multiplication-matrix check agree. The minimum m(r) for r=±1,±2,±3,±4,±5 respectively is 1,4,5,7,11. Therefore the exact minimum degree is B·m(r). At e=11 the minimum is 65,365,172 and 2U attains it. The two nonzero lower-degree factors ±1 both failed to fix all ten nonidentity rational inputs after U. Degree alone does not measure evaluation cost. [pcc:unverified]

## Mixing coordinates lowers the degree but the literal evaluation costs more

For F7-defined isogenies on E² that send the square of the largest stable domain into R² and fix R² pointwise, the minimum degree is B²·m(r²). Here m takes the residue modulo eleven. Via the earlier unpolarized isomorphism the result also applies to the corresponding Jacobian and domain, conditional on the mixed pairings. [pcc:unverified]

Apply AG to the restrictions of each output to each axis. All four entries kill K, hence every candidate is M composed with Uₑ on both inputs. Modulo δ the matrix M must reduce to rI, forcing det M to have residue r². Its degree is the norm of its determinant. Indeed on a rational prime-to-seven Tate module the two embeddings of the quadratic field, after extending scalars to a splitting field, give the two conjugate determinants. Their product is the determinant on the full Tate module and equals the isogeny degree. This proves the lower bound. [pcc:unverified]

For attainment choose an integer s inverse to r modulo eleven and a minimum-norm representative t of r². Use the following matrix. [pcc:unverified]

    M = ((r, rs−1), ((1−rs)t, s(2−rs)t)).

The determinant is t because rs(2−rs)+(rs−1)²=1. Both off-diagonal entries vanish modulo δ, and the lower diagonal reduces to sr²=r. Thus the lower bound is sharp. At e=11 use r=2, s=6 and t=3+π. The multiplier is seven instead of sixteen for separate normalization. The corresponding map on rational pairs is exactly the same. [pcc:unverified]

The [AH2 check](ah2/tests.stdout) covered all 121 rational pairs for each of ten residues. Changing the upper right entry by one broke exactly 110 outputs each time. In degree eleven all 484 ordered pairs of admitted AC inputs matched. Preparing the 22 quotient images and checking them took 42,797 extension multiplications in common. The literal mixed postfactor used 1,040,600 more, versus 52,800 more for two doublings. These counts use ordinary binary evaluation for each nonzero matrix coefficient, without common-subexpression optimization. On admitted inputs one can simply use the two doublings because both restrictions agree. This comparison gives no computational advantage. The [first build](ah/compile.stderr) lacked explicit integer types for the enumeration bounds. [pcc:unverified]

## Moving the projection through a chain

In degree eleven, pair admission means both traces vanish. The two step matrices have entries in the commutative Frobenius ring. Thus they commute with coordinatewise trace and 2U. On trace outputs both matrices are invertible since their determinant is three, a unit modulo eleven. Every history therefore preserves and reflects admission, and the two evaluation orders return identical projected pairs on the admitted domain. This says nothing about recovering an input from its projection. [pcc:unverified]

The [AI comparison](ai2/tests.stdout) ran six histories on all 121 inputs per panel in each order. Each arm charged 51 extension multiplications for setup and 42,037 for fixture construction once. Here are the query counts for chronological 01010. For each slot, the shortcut returns rational inputs immediately and uses π=1 after projection. All group operations still run in the extension field. [pcc:unverified]

| Translation | Project first | Project last | First with shortcut |
|---|---:|---:|---:|
| (O,O) | 413,470 | 413,470 | 124,720 |
| (T,2T) | 438,550 | 458,150 | 429,200 |
| (S+T,2T) | 298,529 | 452,199 | 298,529 |
| (S+T,S+2T) | 292,578 | 446,248 | 292,578 |

Projecting first used fewer multiplications on each of the twelve rejection cells. The ordinary ordering tied on the rational panel for this word. The two length-five alternating histories returned identical rational answers. The repeated first arm matched exactly. The [initial compile](ai/compile.stderr) needed an explicit pair type. [pcc:unverified]

## A collision created by projection

Over degree eleven the alternating histories 01010 and 10101 agree before projection exactly on R². Their difference is [11]N with N²=[9]I by T. The group has order 1,977,296,453, prime to nine, so N is invertible on the pair group. Thus agreement means both inputs are killed by eleven. The cyclic primary subgroup in Z implies these are precisely the rational inputs. After projection the two histories agree on every admitted pair by AI. Rejection is outside this comparison. [pcc:unverified]

The [AJ test](aj/tests.stdout) checked both components of the difference on all 484 inputs. For the 121 pairs translated by (T,2T) no raw answers agreed, yet every projected answer agreed. The test separately projected the nonzero difference to zero. The rational panel gave 121 raw and 121 projected agreements. The other 242 inputs were rejected and contributed no agreements. A successful equality check after projection cannot certify equality on the original domain. [pcc:unverified]

## Short rational collisions on the complementary subgroup

The [AK control](ak/tests.stdout) verified that the original T has order a=16,341,293 by trial division and nonvanishing of [a/p]T for both prime factors 23 and 710491. It generates the complementary subgroup K. Since wb=5 and five is invertible here, (wT,O) and (O,T) form a basis of K². The normalized integer matrices also apply on R² because w acts there by three. The original-coordinate columns matched for all histories through depth nine. [pcc:unverified]

For an integer difference matrix M, let g be the gcd of all entries. For nonzero M the Smith invariants are g and |det M|/g, allowing zero second invariant. Multiplying their gcds with a gives the kernel size modulo a. Equivalently the kernel and cokernel of a finite endomorphism have equal size. The latter size is the index of the lattice generated by the columns of M and aI, the gcd of all maximal minors. Both formulas agreed on all rational collisions through depth thirteen. [pcc:unverified]

Until length eight every distinct rationally equal pair agreed only at zero on K². At length nine, eight of 540 colliding pairs agreed on 23 inputs. At length ten two pairs already agreed on 529 inputs. At length thirteen 56,734 pairs agreed only at zero, 2,078 on 23 inputs and 198 on 529 inputs. No pair in this range acts identically on K². The two lattice formulas use the same matrix, so a separate point-level control is useful. [pcc:unverified]

## Agreement lines on the order-23 component

The [AL check](al/tests.stdout) built the two one-step permutations on all 529 pairs generated by V=[710491]T and separately on all 121 rational pairs. Each step used the original field operations and an explicit enumeration of points. Subsequent compositions used permutation indices. For every pair of histories in a common rational class through length thirteen, the number of equal outputs on the small component matched the full K² agreement count. Thus the larger prime component contributed only its zero input to these agreements. [pcc:unverified]

At depth nine the words 001010111 and 100000010 have normalized difference ((−286,946),(15620,5434)). The second row modulo 23 is (3,6), giving Z=−2Q. This also suffices for the first row. Returning to the original input gives P=−2wQ. On the chosen generator the 23 matching coordinate pairs are exactly the diagonal. At depth ten the two pairs below agree on the entire order-23 component as well as on R². Both are separated by the larger prime component. [pcc:unverified]

    0001001110   and   1000110111
    0111001000   and   1110110001

## Independent images at fixed length

On R and on the subgroup generated by V the two letters are triangular with distinct diagonal entries one and three. Their orders are respectively five and eleven. Thus eleven copies of either letter leave the order-23 component fixed, while five copies leave the rational component fixed. The [AM check](am/tests.stdout) recovered the matrices from the coordinate permutations and verified their powers on all 121 and 529 inputs. [pcc:unverified]

At fixed determinant in a prime field of size p, there are (p²−1)p matrices, by first choosing a nonzero column and then a second column satisfying a nonzero linear equation. The rational action of the eleven-letter blocks fills its 1,320-element slice after 17 blocks. The other action of the five-letter blocks fills its 12,144-element slice after 20 blocks. Each later length is also full by multiplication by an invertible block. [pcc:unverified]

Consequently every length n=11i+5j with i≥17 and j≥20 gives the whole joint slice. This includes 327 through 331 by direct witnesses and every later length by increasing j. The two determinant periods are coprime. There are exactly 16,030,080 possible pairs of matrices at each such length and 881,654,400 in the union. Any two allowable component actions can thus be realized together by one chain. The bound 327 is only sufficient. [pcc:unverified]

## Exact joint saturation

The [AN check](an/tests.stdout) found the first full joint slice at length 32. At lengths 28, 29, 30 and 31 the numbers missing were respectively 1,353, 22, 2 and 1. The final missing pair at depth 31 was (5I,15I), in the order eleven then 23. Each slice uses the prescribed determinant in each component. Coordinate permutations supplied both letter matrices. The recurrence compared growing every current action by a letter on the left with growing it on the right. For every depth, the two computed sets agreed entry for entry. [pcc:unverified]

The recurrence is exhaustive by induction on word length. At length 31 the two images under the next letter each miss one element. These elements differ because the two letters differ and the missing pair is invertible. Their union is therefore full. Later slices stay full by one-letter bijectivity. The joint determinant has period 55. All slices have occurred full by depth 86, using lengths 32 through 86. This is sharp for cumulative coverage since the missing pair at 31 cannot occur at any other nonnegative length below 86. [pcc:unverified]

## Independent check of the final missing scalar

On the product of the two small components the normalized ring is Z/253 by the Chinese remainder theorem. The scalar (5,15) corresponds to 38. For each target M at depth 31, the [AO check](ao/tests.stdout) enumerated all prefix matrices P of length 15 and suffix matrices S of length 16. Every word splits uniquely, and SP=M if and only if P=S⁻¹M. The inverse exists since three is a unit. Sorted prefix ranges keep all multiplicities. The same comparison at depth 32 used two halves of length 16. [pcc:unverified]

| Scalar modulo 253 | Length-31 words |
|---:|---:|
| 38 | 0 |
| 61 | 186 |
| 192 | 124 |
| 215 | 248 |

Both one-letter continuations of the missing scalar matrix had 68 representations at length 32. The test checked a witness for each nonempty target on both basis columns of both original coordinate groups. The determinant of the missing pair reappears at 86. The check isolates the last obstruction. The complete frontier in AN supplies uniqueness. This is an action on R and the order-23 subgroup only. It neither classifies the 710491 component at length 32 nor supplies a solver improvement. [pcc:unverified]

## The joint image on the entire stable domain in degree eleven

Put p=710491. The stable domain D is the direct sum of cyclic groups of orders 11, 23 and p. Use the basis (wT,O),(O,T) on each component, taking T to mean a generator of that component. Since wb=5 this normalization is invertible on each. Write A and B for the two normalized letters from U. The [AP check](ap/tests.stdout) found orders 5, 11 and 710490 for the determinant three on these components. In each case both letters have that same order, since their eigenvalues are one and three. [pcc:unverified]

**The union over all lengths consists of every matrix triple with determinants given by one common power of three.** The length constraint matters. Since 710490 is a multiple of 55, the determinant on the large component fixes both smaller determinants. There is no further restriction in this union. [pcc:unverified]

Here is an explicit reason. The normalized matrix M=B¹¹⁹⁶A² modulo p has repeated eigenvalue 130625 and is nonscalar. Raising it to e=130730160 kills both small actions since e is divisible by 1320 and 12144, multiples of the exponents of the two small general linear groups. Indeed a semisimple element has order dividing q²−1 and the unipotent part has order dividing q in these prime fields. The exponent e also kills the repeated eigenvalue and is prime to p. Thus the power on the large component is U=I+N with N nonzero and N²=0. AP checked M on both original coordinate columns using the 1198 letters, and the powered columns via the two-term binomial formula. [pcc:unverified]

The conjugate V=AUA⁻¹ is also identity on both small components. The first columns of U−I and V−I have determinant 262667 modulo p. In the basis of these two columns the unipotents are nontrivial upper and lower shears. Their powers give every shear since the field is prime. These generate SL₂ by elimination. All inverses used here are positive powers since the matrices have finite order. [pcc:unverified]

For a desired compatible triple choose a length at least 32 in the required residue class modulo 710490. AN realizes the two desired small matrices at this length. The large output then has the right determinant, and a correction in SL₂ on the left fixes it without changing the small components. The correction may increase the length. This argument gives no precise minimum for full saturation on D². It concerns only the group action and yields no scalar recovery improvement. [pcc:unverified]

## Positive words for isolated shears

Write L=710490. Move the fixed line of M onto the first axis by B^350575 or the second by A^351174. In each case the conjugated matrix H has equal nonzero diagonal entries and one nonzero off-diagonal entry over the large field. Take G=A for the first axis or B for the second. Form G^55 H G^(−55) H⁻¹. On both small components G^55 is identity. On the large component conjugation by G scales the corresponding shear coefficient by 1/3. Since 3^55 differs from one, the result is nontrivial. The [AQ records](aq/tests.stdout) give coefficients 21860 and 500955. [pcc:unverified]

Conjugating once more by Gᵏ gives every nonzero coefficient because three generates the multiplicative group. Replace inverse powers with positive residues modulo L. The two inverse axis rotations together with their forward copies cost at most 2L, the search word and its inverse together cost 2L, the commutator contributes L, and final scaling costs at most L. This bounds every isolated shear by 6L letters. The recorded paths list chronological runs of identical letters. Only matrix products of powers were evaluated at this scale. No geometric chain of millions of maps was timed. [pcc:unverified]

## A sufficient length on the whole stable domain

Merging adjacent runs modulo L reduces both isolated shear words to 4L. With one extra conjugation every shear has length at most 5L. The [AR test](ar/tests.stdout) verified all 710490 nonzero scalings in each direction. In each case 56 exponents cost 4L and the remaining 710434 cost 5L. [pcc:unverified]

Write U(x) and V(y) for upper and lower elementary shears. A determinant-one matrix with rows (a,b),(c,d) and c nonzero equals U((a−1)/c)V(c)U((d−1)/c). If c=0 multiply first on the left by V(1) to make the lower left entry a nonzero, then undo with V(−1). This needs at most four shears. Their words have lengths divisible by L. Pad by copies of Aᴸ to 20L. The grid check matched 127 distinct targets including 27 with zero lower-left entry. [pcc:unverified]

Every length n≥20L+32=14,209,832 therefore realizes all allowed triples at its determinant. First use n−20L letters to realize the small components by AN. Correct the large matrix on the left by an isolated word of length 20L. This upper bound is a construction, not a claim of minimality or speed. [pcc:unverified]

## One period per elementary shear

Write L = 710490 and p = L+1. After the first three runs in AS let (r,s) be the first column. An A run of scale W sends it to (h,Ws) with 2h=2r+(1−W)s. A B run of scale V then fixes the desired column if Vh=1 and 2Ws=5(h−1). Eliminating h gives 9Ws=5(2r+s−2). The last A run fixes that column, and total length L forces determinant one. Every run length is initially divisible by 55, so both small actions are trivial. [pcc:unverified]

Move k letters from the last run to the beginning. This conjugates the upper shear U(x) to U(3ᵏx), preserving the small identities. Exchanging letters via (r,s) ↦ (s,−5r) gives the lower shear of coefficient −5 times the new coefficient. The [search](as/tests.stdout) inspected 83,314 triples, accepted ten and needed six for coverage. It visited 2,306,325 rotations and directly checked 2,327 positions in each direction on all fields. All 710,490 nonzero coefficients occurred. Length L is minimal for a nonidentity elementary shear since its determinant is one and three has order L. The zero coefficient may use Aᴸ. This does not establish minimality for a product of shears. [pcc:unverified]

## A uniform three-period correction

The independent [interval reconstruction](at/tests.stdout) yields an especially short certificate. One seed covers exponents 326089 through 975804, wrapping to 265314. The other covers 242433 through 667088. These inclusive intervals cover the circle. Six seeds contributed during discovery, but two suffice. [pcc:unverified]

For n ≥ 3L+42, reserve ten final steps for either of the first two AL collision words. On each small field their matrices coincide. Choose a prefix of length n−3L−10 ≥ 32 realizing the desired small matrices after removing that common tail on the left. This is possible by AN since 55 divides L. For desired large matrix G, prefix action P and tail S, the middle correction C=S⁻¹GP⁻¹ has determinant one. Its lower left entry vanishes precisely if the first column of GP⁻¹ lies on the line of the first column of S. The two possible lines are distinct since the cross determinant is 265997 modulo 710491. Thus at least one choice permits three shears. Their small actions are trivial. This proves sufficiency at every length from 2,131,512 for the matching determinant triple. It does not locate the first such length. [pcc:unverified]

At the boundary the fixed prefix grid used the first tail 227 times and the alternative 27 times. All 254 full products agreed on the three fields. This checks concrete examples of the construction. Universality uses the preceding argument and the AN finite enumeration. [pcc:unverified]

## Evaluating the isolated action on normalized points

On D the exponent N is 11·23·710491. Put m=(3ⁿ−1)/2 modulo N. Summing the geometric progression gives Aⁿ(Z,Q)=(Z−mQ,Q+2mQ) and Bⁿ(Z,Q)=(Z+2mZ,Q+5mZ). Thus each nonempty run needs at most one general scalar multiplication. The entire isolated action is already a shear with scalar k=253·(253⁻¹ mod 710491)·x modulo N. Its reductions are zero on both small factors and x on the large one. [pcc:unverified]

The [first build](au/compile.stderr) failed on a mutable reference pattern. The [corrected run](au2/tests.stdout) verified the two arcs and the full order of G=T+(1,3). All 90 normalized evaluations matched the separate binary matrix oracle. The panel reuses nine pairs for each of ten actions. Counts below are extension-field multiplications per nine pairs, including checked affine arithmetic. [pcc:unverified]

| Coefficient | Upper runs | Lower runs | Direct in either direction |
|---:|---:|---:|---:|
| 1 | 154035 | 158832 | 22014 |
| 2 | 157257 | 153522 | 21474 |
| −1 | 154602 | 157266 | 18801 |
| 17 | 156177 | 153531 | 20943 |
| 355245 | 154584 | 155673 | 20943 |

Common setup cost 15,576 multiplications and generating the panel cost 298. The full vectors also count field additions, small scalings and point additions. Every run replay gave identical outputs and counts. Direct lifting won all ten comparisons. Collapsing the word gives access to that same implementation. Integer preprocessing, unknown-point admission, conversion to normalized coordinates and history discovery are outside these counts. No solver advantage follows. [pcc:unverified]

Build the AP–AU report from reports with two passes of pdflatex on run-20261215T1958Z/isolated.tex. The diagram and interval table use the AT reconstruction. The report links the [full release run](combined-au/tests.stdout) and its exact command. The [isolated Clippy check](lint-au/command) covers the certificate target alone.

## A larger domain for one rational output

Let H be the group in degree eleven, with H = ⟨S⟩ ⊕ K, S of order 121, R=⟨11S⟩ and D=R ⊕ K. For a nonzero row (a,b) modulo eleven, the largest subgroup containing R² on which a homomorphism to R can agree with that row on R² is [pcc:unverified]

    M(a,b) = {(Z,Q) in H² | aZ + bQ in D}.

Indeed, write the primary coordinates as xS,yS. A subgroup containing the pair contains its primary component, by a CRT scalar. Multiplying that component by eleven gives a rational pair where the prescribed value is (ax+by)·11S. Every map to R must kill that multiple. Hence ax+by vanishes modulo eleven. Conversely, on M apply the stable retraction to aZ+bQ. This works for any fixed integer lift of the row. Different lifts can give different maps. [pcc:unverified]

Modulo D² the domains are exactly the twelve lines in the quotient plane. Each has index eleven in H², and distinct domains intersect in D². The rational encoding P ↦ (uP,vP) survives precisely when au+bv is nonzero modulo eleven. Thus one readout loses exactly one rational direction. Two independent readouts with the prescribed rational actions force the domain back into D². [pcc:unverified]

The [AV certificate](av/tests.stdout) found representatives through depth five. For each it checked 1,331 admitted primary pairs among 14,641, 110 obstructed quotient classes and all 121 translated quotient representatives on the curve. The point replay applies single letters only, so the triangular coefficient is exactly one even off D. The empty chain represents the first coordinate. For example, letter A admits two points outside D when their quotient classes agree, but kills rational diagonal encodings. [pcc:unverified]

## Eleven extensions of the same row

After possibly swapping coordinates write a normalized row as (1,b). On the primary part of its domain use coordinates (s,y) where x+by=11s modulo 121. These range independently over residues modulo eleven and modulo 121 respectively. Any extension to R kills the complement. It must send (s,0) to s·11S. Its value on (0,1) can be any of the eleven rational points, since (0,11) lies in the prescribed kernel. Thus the extensions are precisely (s+ky)·11S. They are realized by rows (1,b+11k). The same argument with coordinates swapped handles the vertical row. [pcc:unverified]

Multiplying a row on the right by either letter permutes primitive rows modulo 121 up to unit scaling. Starting with the first coordinate enumerates first rows of words in reverse letter order. Normalizing the pivot modulo 121 agrees on admitted outputs with scaling the final rational result by the inverse pivot modulo eleven. The [two enumerations](aw/tests.stdout) found all 132 classes, agreeing on every shortest length. The last new class occurs at twelve. All 396 translated point checks matched, including both rational basis inputs after the translations were killed. These outputs cannot be treated as eleven independent rational coordinates. [pcc:unverified]

## The two coordinates retained by a pair of lifts

In AW coordinates the k=0 and k=1 outputs are s and s+y modulo eleven. Their difference is the trace of Q, since trace acts by eleven on the primary group and kills K. The pair has kernel exactly 11M and image R². Indeed s=0 and y divisible by eleven describe the multiples of eleven in the primary part, and multiplication by eleven is bijective on K. Thus every group homomorphism from M to an exponent-eleven group factors uniquely through the pair. Both outputs still kill the same rational line. [pcc:unverified]

The [AX comparison](ax/tests.stdout) checked the primary image and kernel on all twelve domains. On the curve each direction contributed eleven accepted and 110 rejected cases. Per accepted block the independent projections used 31,607 to 34,885 field multiplications. Sharing the first projection and adding trace used 19,496 to 22,774 and won in each direction. Rejection vectors agreed exactly. Common setup cost 12,200 multiplications and generating the panel cost 14,160. This compares two implementations of the quotient map, including admission. It excludes external conversions and supplies no discrete logarithm cost comparison. [pcc:unverified]

## A degree-eleven geometric preprocessor

Put δ=π−1. The map (Z,Q) ↦ (W,W+δQ) is a product of unimodular changes of coordinates and diag(1,δ). The differential of δ is minus identity, and its geometric kernel is E(F7), so its degree is eleven. Any isogeny with this rational restriction kills the same eleven rational points, giving the matching lower bound. In particular the preprocessor cannot be a word of the two cubic steps alone, which act invertibly on R². [pcc:unverified]

Trace annihilates δH. On the admitted pair the difference of the projected outputs is 2UδQ=2Tr(Q). If the first and second outputs are X,Y then 6(X+Y)=X+Tr(Q) on R. Thus the same exponent-eleven quotient is obtained after a rational change of basis. Before projection the integer version with 11Q has geometric degree 121 and a larger geometric kernel, although the rational restriction agrees. [pcc:unverified]

The [AY replay](ay/tests.stdout) recovered δS=22S and its multiples and verified all rational kernels. With normalization charged, the Frobenius arm used 31,545 to 34,823 field multiplications per accepted block, below the integer arm in all twelve directions. The shared trace still cost less than either literal preprocessor. No timing comparison is implied. [pcc:unverified]

## A fixed output basis changes the minimum degree

Consider geometric group isogenies of E² in coordinates (W,Q) followed by the fixed coordinatewise retraction ρ on D². Require that D × H map into D² and that the two outputs there be exactly ρW and ρW+k Tr Q. No further output transformation is allowed. The preceding coordinate swap or shear is unimodular, so using these input coordinates costs no degree. [pcc:unverified]

The curve is ordinary since seven does not divide its trace −3. By the ordinary elliptic curve endomorphism theorem its geometric endomorphism ring is an order containing Z[π] in the quadratic Frobenius field. Discriminant −19 is fundamental, so equality holds. On E² the degree of a matrix is the absolute norm of its determinant. Indeed its action on the rational ℓ-adic Tate module for ℓ different from seven is the two-dimensional matrix over the quadratic algebra tensored with Qℓ. Restricting scalars takes the determinant to its norm. The determinant on the Tate module equals the isogeny degree, including the inseparable factor. [pcc:unverified]

On ⟨S⟩ the scalar of π is 23 modulo 121 by AY. Test first (11S,0) and then (0,S). The first column must be (1,1) modulo eleven. The second must be (0,11k) modulo 121 because admissibility puts its primary outputs in R and the retraction fixes R. Thus the determinant Δ=a+bπ satisfies a+23b=11k modulo 121. Conversely each such Δ occurs via (W,W+ΔQ), since Δ acts by 11k on the primary part and preserves K. The problem reduces exactly to minimizing N=a²−3ab+7b² in that congruence class. [pcc:unverified]

The [finite norm check](az/tests.stdout) found the following unique minimizers. Negate Δ for 11−k. The displayed candidates justify searching only the disk N≤121. The identity 4N=(2a−3b)²+19b² bounds |b| by five and |a| by eighteen. Each candidate was evaluated on 121 translated points. [pcc:unverified]

| k | Δ | Minimum degree |
|---:|---|---:|
| 1 | 11 | 121 |
| 2 | π−1 | 11 |
| 3 | 10+π | 77 |
| 4 | 2π−2 | 44 |
| 5 | 9+2π | 55 |

For k=1 the rectangular bounds alone permit (17,5). Its norm is 209. At b=5 the disk requires |2a−3b|≤3. The [formal proof](formal/CM19/Boundary.lean) derives this edge condition from the norm and proves uniqueness throughout the disk. The gap between degrees 121 and eleven concerns geometric preprocessing in a fixed basis. It does not lower the arithmetic cost of the shared trace. [pcc:unverified]

Build the AV–AZ report from reports with two passes of pdflatex on run-20261215T2011Z/readouts.tex. The degree table follows the signed pairs in AZ. The [integrated target](combined-az/tests.stdout) and [isolated lint](lint-az/command) use the same source revision.

## Exact preprocessing across the degree tower

For e=11ᵛ with v positive the eleven-primary group is cyclic of order 11e by AA. On its generator the lifted root λ satisfies λ≡23 modulo 121. The trace acts as e modulo 11e. Indeed the sum of powers expands as e plus terms binomial(e,j)(λ−1)^(j−1) for j≥2, of valuation at least v−v₁₁(j)+j−1≥v+1. The determinant test of AZ now requires Δ(λ)≡ke modulo 11e, by the same two columns. Conversely (W,W+ΔQ) realizes the desired output for any such determinant. [pcc:unverified]

In Z[π], an element a+bπ evaluates to zero modulo eleven at λ precisely when a+b is divisible by eleven, equivalently when δ divides it. Since δ(λ) has valuation one this criterion iterates. Write Δ=δᵛα. Dividing the congruence by e leaves α(1)≡k·2⁻ᵛ modulo eleven. Therefore the exact minimum is e·m(k·2⁻ᵛ) with m from AG. A rational output change permits any nonzero k and gives degree e. For the fixed trace output k=1 the ratio to e repeats after five levels, because 2⁵≡−1 and m is even under sign. [pcc:unverified]

The [BA model](ba/tests.stdout) verified the lifted root, trace sum and all ten degree witnesses at each of ten levels. A separate unfactored disk search agreed for v through four. The higher levels use a cyclic module, with no extension-coordinate or timing claim. [pcc:unverified]

## Optimizing the whole descent

Let e=hu, h=11ᵛ, with u prime to eleven. Write H for the full extension group here, U=Uₑ, K=ker U and B=deg U as in AG. The rational scalar of U is s=u·6ᵛ and r=s⁻¹ modulo eleven. Write T=Tr=δᵛU. We now minimize degree among geometric isogenies on E² realizing (ρW,ρW+kTQ) on D × H, with no separate projection. The minimum is B²h·m(kr). [pcc:unverified]

Subtract the first output from the second. Every entry kills K since both axes include K and the required outputs vanish there. Thus each entry factors through U. In the remaining matrix the first column is (r,0) modulo δ. The second column acts as (0,kδᵛ) on U(H)=ker δ^(v+1), hence is that column modulo δ^(v+1) by separability and factorization. The determinant is therefore δᵛ times an element reducing to kr. This proves the bound, including when K contains a second eleven-primary component. [pcc:unverified]

Take positive representatives r,s and a minimizing element α of residue kr. Put t=δᵛα. The following matrix has determinant t and both required columns. After applying it to (UW,UQ), add the first output to the second. [pcc:unverified]

    ((r, (rs−1)t), (1−rs, s(2−rs)t))

For comparison, BA applies to the λ-component with trace scalar hu, while the other components lie in K and are preserved by every entry. Thus a separate optimal preprocessor followed by the AH normalization has degree B²h·m(k/r)m(r²). The [300 module comparisons](bb/tests.stdout) found 184 strict reductions and 116 ties. The factors never increase since m is submultiplicative. [pcc:unverified]

For k=1 there is a simpler minimizer. Take α of residue r and compute X=αUW followed by (X,X+TQ). Its determinant is αδᵛU², so the shared trace method already attains the geometric minimum. At e=11 this gives factor four against the staged factor 77 after removing B²h. The literal mixed matrix used 38,590 to 41,868 field multiplications per accepted block and the shared trace used 19,496 to 22,774. All rejected vectors matched. The two geometric maps agree on the specified domain, which need not determine a geometric isogeny. [pcc:unverified]

## Same determinant, distinct geometric kernels

At e=11,k=1 use the invertible output basis (first, second minus first) and put X=UW, Y=TQ. The simple map is (2X,Y). The literal mixed matrix gives (2X+22Y,−11X−120Y). Both residual determinants are two. Common vanishing forces Y=0 and both 2X=11X=0, hence X=0. The intersection has size deg U · deg T=11B², whereas each kernel has four times this size. All these maps are separable. [pcc:unverified]

Coincidence instead requires 22Y=0 and 11X+121Y=0. On the degree-eleven group Y is rational, so exactly W in D qualifies. On the quadratic group of order 55, U is invertible and δ kills exactly R. The trace polynomial T=δU of length eleven sends the order-five component bijectively to itself. Hence the equations force both inputs rational. The first separating extension therefore has degree two. [pcc:unverified]

On two-torsion U is the identity and δ permutes the nonzero points because the cubic is irreducible. The maps reduce to (0,Y) and (0,X). The [initial failure](bc/tests.stderr) exposed an incorrect equality oracle. Coincidence holds on the graph X=Y, including three nonzero pairs. The [corrected replay](bc2/tests.stdout) found four coincidences and one common zero there, 121 coincidences on the full quadratic square and 1,331 on the translated primary panel. [pcc:unverified]

## Counting geometric kernels of all joint minimizers

Subtract the first output from the second. BB forces the two entries on the second axis, after division by U, to be multiples of δᵛ. Thus every candidate factors as a matrix N after diag(U,T), with N reducing to diag(r,k) modulo δ. Conversely that reduction suffices since UW and TQ are rational on the specified domain. The independent axis inputs cover R² after diag(U,T), so the condition is necessary as well. [pcc:unverified]

At minimum degree det N is the unique element α of norm m=m(kr) in the required residue. The [disk and quotient calculations](bd2/tests.stdout) enumerate the minimizing elements and test the arithmetic of O/(α), where O=Z[π]. For m=1 there is just the trivial residual kernel. Otherwise the quotient is a field of size m. Its size follows from the index of the multiplication lattice. The test reduces by multiplying by the conjugate and checking both resulting coefficients modulo m. The differential of α=a+bπ is a modulo seven, nonzero in every case, including m=7. Thus E[α] has m geometric points and is a one-dimensional vector space over this field. [pcc:unverified]

By the adjugate identity the residual kernel lies in E[α]². Modulo α the matrix has rank one, since rank zero would imply α² divides its determinant. Hence the possible kernels are lines. To obtain them all, start from the BB matrix before adding the outputs and remove the factor δᵛ from its second column. Modulo α the second column vanishes. Right multiplication by upper then lower shears with parameters x,y divisible by δ preserves the prescribed rational reduction and determinant. Modulo α the surviving row direction is (1+xy,x). Since δ is a unit there, x=0 gives one direction and x=1 gives all others. The [lower-first attempt](bd/tests.stderr) missed one direction. [pcc:unverified]

Pullback along the surjective diag(U,T) keeps kernels distinct. Each pair of distinct kernels intersects exactly in the kernel of diag(U,T), of order B²h. For kr equal up to sign to 1,2,3,4,5 the resulting counts are 1,5,6,8,12 respectively. Each count occurred on twenty residue pairs. These are counts of distinct subgroups. Multiple isogenies can have the same kernel. The two kernels in BC arise from the two coordinate axes over the field of four elements. [pcc:unverified]

Build the BA–BD report from reports with two passes of pdflatex on run-20261215T2020Z/kernels.tex. The kernel table follows BD2. The [integrated target](combined-bd/tests.stdout) and [isolated lint](lint-bd/command) use the same revision.

## When every point of a minimum kernel becomes rational

All subgroups here are Frobenius stable. Their points need not be fixed. For e=11ᵛu with v positive, the least field fixing ker U pointwise has degree e. It divides e, and the size B of ker U exceeds the Hasse upper bound for every proper subfield. Indeed B≥7ᵉ/(44e), whereas a proper subfield has at most 4·7^(e/2) points on the curve. The inequality 7^(e/2)>176e holds from e=11 onward by induction. Hence every splitting degree for the joint kernel is a multiple ej. [pcc:unverified]

For m=1 degree e suffices. Otherwise let t be the order of π in the multiplicative group modulo α, and ℓ the characteristic of that field. For a point over a residual line put X=UW,Y=TQ. Applying π^(ej)−1 to the pair gives the geometric sum of j powers of πᵉ times (δ^(v+1)X,δY). Since δ is a unit modulo α, all points are fixed precisely when the sum is zero in the residual field. If t does not divide e the least degree is lcm(t,e). Otherwise the least degree is eℓ. This includes the separable degree-seven case. [pcc:unverified]

The [BE check](be/tests.stdout) verified 80 cases by the geometric sum and separate arbitrary-precision divisions by Uα and Tα for all candidate multiples up to each minimum. At e=11 the five degrees up to sign are 11,33,44,33,110. At e=33 the norm-seven case requires 231. The cubic two-torsion of BC contributes a factor of three to 33 in the norm-four case at e=11. [pcc:unverified]

## Embedded kernels with identical point counts

The order O has class number one. The imaginary quadratic Minkowski bound 2√19/π is below three, and there is no ideal of index two since the Frobenius polynomial is irreducible modulo two. Here π in the bound is the circle constant. Over this principal ideal domain take Smith form after removing U. The remaining matrix N diag(1,δᵛ) has no common prime divisor among its entries. A prime other than δ would divide all entries of N and its square would divide α. The first entry is a unit modulo δ. Thus the Smith factors of the complete map are U and αT up to units. The changes of basis are defined over F7. Every minimum kernel for that residue is therefore isomorphic over F7 to ker U × ker(αT). This is an unpolarized statement. [pcc:unverified]

For z=πⁿ−1 the points simultaneously killed by z and a scalar c form the kernel of a generator of (z,c) by Bézout. Its degree equals the ideal index, and it is separable since it divides z. Multiplying the two indices gives the fixed count. A separate computation forms the integer columns for the full matrix and zI in the basis 1,π. The gcd of the maximal minors is the index of their span. Unimodular Smith operations preserve that index and yield precisely the two scalar indices. [pcc:unverified]

At e=11 the [BF replay](bf/tests.stdout) used every residual line for each of ten targets. Counts agreed in all 1,088 comparisons, in field degrees 1 through 12, then 22,33,44,55,110. At k=1 all five kernels have 44 cubic points despite the distinct two-torsion embeddings in BC. The first full counts match BE. [pcc:unverified]

## The minimum does not preserve either chosen polarization

Fix e=11. Keep the input (W,Q) and output (ρW,ρW+kTQ) bases unchanged. Write I for the product form and G=((3,w),(conjugate(w),2)) for the mixed principal form, w=π+2. The interpretation of G on the Jacobian uses the earlier pairing hypotheses. For each choice of source and target form a polarized similitude of multiplier n has geometric degree n². The minimum B²·11·m(2k) is square only at k=3 or 8. Removing U leaves a matrix M of multiplier eleven. [pcc:unverified]

For target G the identities 3G(x,y)=N(3x+w y)+N(y) and 2G(x,y)=N(2y+conjugate(w)x)+N(x) bound a vector of length L by N(x)≤2L and N(y)≤3L. The [BG search](bg/tests.stdout) enumerated both vector shells and imposed the exact cross pairing. It found 64 product-to-product matrices, 24 in each cross direction and 44 mixed-to-mixed. None had first column (2,2) modulo δ. Thus none implements the required fixed-basis descent. The result leaves higher multipliers and different bases open. [pcc:unverified]

## Higher polarization multipliers

For every residual similitude of multiplier h the determinant has norm h² since both forms are unimodular. Its residue is zero modulo δ, so eleven divides h. The [completed-square search](bh/tests.stdout) checked multiples of eleven through the last first occurrence per pair or 1,210. It reconstructed mixed columns from z=3x+w y by retaining exactly the integral x, and compared both initial shells to BG. The first column must reduce to (2,2) modulo δ. On the primary generator the second must evaluate to (0,22k) modulo 121. These conditions suffice since U kills the complement. [pcc:unverified]

The search found 38 of 40 targets. For mixed source to product target, k=5 and k=6 had no witness through 1,210. For mixed source and target, k=1 first occurs at 77. The full multiplier is Bh and the geometric degree is (Bh)². The bases are fixed throughout. These are geometric statements with the same pairing assumptions as BG. [pcc:unverified]

## First polarized multipliers in the fixed bases

A second enumeration uses the other square completion for the first mixed column. For each possible determinant Δ of norm h² write v=(a,c) and (f,g)=v†Hout. The second column (b,d) must solve fb+gd=t and ad−bc=Δ, where t is the prescribed cross term. With L=fa+gc positive this forces Lb=ta−gΔ and Ld=tc+fΔ. The [BI run](bi/tests.stdout) required integral quotients and checked the full Gram matrix, residues and determinant. Scanning 4h²−19y² for squares covers every possible Δ=x+yπ, with both signs and the parity condition. [pcc:unverified]

| Source to target | ±1 | ±2 | ±3 | ±4 | ±5 |
|---|---:|---:|---:|---:|---:|
| Product to product | 682 | 880 | 858 | 781 | 825 |
| Product to mixed | 770 | 88 | 110 | 550 | 550 |
| Mixed to product | 1012 | 693 | 858 | 1155 | 1551 |
| Mixed to mixed | 77 | 517 | 935 | 176 | 220 |

These are the first residual multipliers for k modulo eleven. Both signs were tested. BI recovered all 38 previous entries and resolved both missing entries at 1,551. One mixed-to-mixed witness for k=1 has rows (−5−4π,0) and (1+π,−7−4π). Its determinant has zero differential in characteristic seven. The table allows inseparable maps. [pcc:unverified]

## Separability in the fixed mixed basis

Since U is separable, the differential test is det M evaluated at π=0 modulo seven. In the [BJ run](bj/tests.stdout), determinant reconstruction and independent shell pairing agreed on every first separable multiplier. Only these entries changed. [pcc:unverified]

| Source to target | k | All | Separable |
|---|---|---:|---:|
| Product to mixed | ±1 | 770 | 803 |
| Mixed to product | ±2 | 693 | 1364 |
| Mixed to product | ±4 | 1155 | 1507 |
| Mixed to mixed | ±1 | 77 | 1100 |

For k=1 in the mixed basis a first separable matrix has rows (−38−4π,0) and (−45−30π,10−10π). Both this and the earlier multiplier-77 matrix were checked by Gram identities and primary congruences, then run on the same AX pairs. Computing W is included as input preparation. The polarized interpretation is in (W,Q), without treating the change from (Z,Q) as an isometry. [pcc:unverified]

The multiplier-77 implementation used 34,410 to 37,688 field multiplications per eleven accepted pairs, the separable one 41,325 to 45,448, and shared trace 19,496 to 22,774. All rejected costs matched. The matrix arms used rationality of UW and evaluated the other column on UQ and its Frobenius image. On this admitted domain the shared evaluation reproduces the same outputs. These comparisons do not estimate a discrete logarithm cost. [pcc:unverified]

Build the BE–BJ report from reports with two passes of pdflatex on run-20261215T2033Z/polarization.tex. The table uses BI and BJ. The [integrated target](combined-bj2/tests.stdout) and [isolated lint](lint-bj/command) use the same source. From BE onward the isolated runner also links the suite’s locked num-bigint 0.4 library.

The first verbose BJ suite output exceeded the Git artifact limit at 70,925 bytes. No artifact remote was configured. The [native digest](combined-bj/native.sha256), invocation, source, guards, stderr and exit code are retained. The original stdout is workspace-local under scratch/cm19-combined-bj. The per-experiment raw outputs above carry the individual measurements. The standard release replay uses default test output capture.

## A chain of actual polarized steps

Consider one multiplier-eleven step and any number of multiplier-three steps between the two principal forms. The exact transition sets contain 156 and 40 matrices respectively, including ((1,−w),(0,3)) from product to mixed. Left and right extension from a single multiplier-eleven step covers all such words by induction. Evaluation at π=23 modulo 121 is a ring map. Retaining both endpoint forms and that full matrix suffices for future extensions and acceptance, though it does not identify geometric maps. [pcc:unverified]

The [BK search](bk/tests.stdout) reached 159,012 states at six cubic steps, below the cap. No mixed-to-mixed target appeared at smaller depth. Both k=2 and k=9 first appeared at six, with total residual multiplier 8,019. The printed paths index the ordered cubic list followed by the multiplier-eleven list, using zero-based indices in chronological order. Full products recovered the required Gram identities. No conclusion about larger depths follows from the cutoff. [pcc:unverified]

## Shortest mixed chains for all ten differences

Read chronological words from a mixed source. Before the multiplier-eleven step keep the endpoint form, the second column modulo 121 and determinant modulo eleven. The second column is nonzero modulo eleven. Equal such data force the first columns to differ modulo eleven by a multiple of the second. Future cubic steps preserve this property. To be accepted the second column must vanish modulo eleven immediately after the multiplier-eleven step, since later cubic matrices are invertible there. This also kills the ambiguity in the first column. Thereafter it suffices to track the first column modulo eleven and the second modulo 121 with the form. [pcc:unverified]

The determinant has norm (11·3ⁿ)² at cubic depth n. A successful determinant evaluates to 44k modulo 121, so its δ valuation is one and its conjugate-prime valuation is one. Three is inert since the Frobenius polynomial is irreducible modulo three. The only units are ±1. Thus the determinant is ±11·3ⁿ, forcing 4k=±3ⁿ modulo eleven. [pcc:unverified]

The [one-sided enumeration](bl/tests.stdout) matched BK through depth six and replayed all ten first witnesses, checking complete Hermitian products. Up to sign the least cubic counts for k=1,2,3,4,5 are respectively 9,6,10,8,7. There is one additional multiplier-eleven step in each word. These minima concern the specified alphabet. [pcc:unverified]

## Why the cubic alphabet is sufficient

Let F be an integral similitude of multiplier 11·3ⁿ between either two forms, n positive. Its polarized adjoint F* is integral because the forms are unimodular, and FF*=F*F=11·3ⁿ times identity since F is invertible over the fraction field. Reduce modulo three, where O/(3) is a field with nine elements. The [local test](bm/tests.stdout) enumerates all 6,561 residue matrices for each choice of forms. Exactly 129 per choice have both products zero. For every such residue there is a multiplier-three transition C out of the source form with FC* zero modulo three. The transition kernels cover all four isotropic lines at each source. Each kernel is exactly the image of C* modulo three. [pcc:unverified]

Hence F′=FC*/3 is integral, has multiplier 11·3ⁿ⁻¹ and F′C=F. Induction places every such F in the enumerated alphabet with the multiplier-eleven transition last. This statement concerns forms in the chosen coordinates. It does not require a classification of other principal polarizations. Repeating the search with that fixed last step reproduced all ten first depths, so BL gives the minima over all integral similitudes with these multipliers. [pcc:unverified]

## Exact depths for the projected actions

Write the accepted columns as v modulo eleven and 11w modulo 121. The pair (v,w) acts on the two retained coordinates. Its determinant, when nonzero, is ±3ⁿ by the determinant argument in BL. The [slice enumeration](bn/tests.stdout) matched the variable-position and fixed-last sets through depth eight. At depth seven there are 1,144 invertible actions per sign into the product and 1,292 into the mixed form. At eight both reach the upper bound of 1,320 per sign, with 120 additional singular actions per form. [pcc:unverified]

At least one cubic transition enters each endpoint. On the projected pair it acts by the same invertible reduced matrix on both columns. Its determinant is ±3, so a pair of full slices maps onto the next pair of full slices. Thus all invertible actions with these determinants occur at every depth from eight onward. For the ten prescribed mixed targets the exact criterion is n≥6 and 4k=±3ⁿ modulo eleven. The two additional depths follow directly from BK and BN. This does not make the two-output map faithful on the entire input, since the rational kernel line remains. [pcc:unverified]

## A ten-step chain on the curve

BO2 used the BM witness for k=1, a sequence of nine cubic steps then one multiplier-eleven step. It yields the matrix with rows (369−147π,330+33π) and (462+123π,513+147π). Each step acts on coordinates after applying U to the admitted W and the companion Q. The [point replay](bo2/tests.stdout) checked all 1,320 intermediate pairs separately against the cumulative matrices acting on the cyclic primary table. The [initial build failure](bo/compile.stderr) required explicit quadratic coefficient types. [pcc:unverified]

The four accepted vectors in each record use this order. Each block has eleven admitted pairs. [pcc:unverified]

| Evaluation | First block multiplications | Range over twelve blocks |
|---|---:|---:|
| Literal steps | 74,230 | 73,957–77,508 |
| Collapsed matrix | 76,370 | 72,042–79,648 |
| Primary reduction | 31,260 | 31,260–34,538 |
| Shared trace | 19,496 | 19,496–22,774 |

The literal steps require fewer multiplications than the collapsed matrix in eleven blocks. The comparison reverses in row two. Primary reduction uses Frobenius scalar 23 on the 121-primary part and rationality on the first coordinate. Shared trace avoids the second quotient and won every block. The four arms agreed on the 110 rejected queries per direction including their arithmetic costs. Setup cost 12,200 and panel generation 14,160 multiplications. Prefix verification is separately charged. These counts apply to the stated signed ladders and affine implementation. No solver advantage follows. [pcc:unverified]

Build the BK–BO report from reports with two passes of pdflatex on run-20261215T2044Z/chains.tex. Its tables use BL and BN. The [integrated target](combined-bo/tests.stdout) and [isolated lint](lint-bo/command) share a source revision.

## Primitive at three

Call a matrix primitive at three when its reduction modulo three is nonzero. Every cubic step has rank one there. A nonzero product through the most recent cubic step has the same image line as that step. A new cubic step kills it precisely when that image equals its kernel, after which no continuation restores primitivity. The final multiplier-eleven matrix is invertible modulo three. Thus augmenting the BL states with the current image line suffices to keep exactly the primitive possibilities, and BM ensures completeness with the final position fixed. [pcc:unverified]

The [BP replay](bp/tests.stdout) found a common factor of three exactly once in the earlier BM witnesses for ±1 and ±5. The other six were already primitive at three. All ten targets still admit primitive witnesses at their original minimum depths. In particular the earlier k=1 example is replaceable at depth nine by a matrix with rows (6−191π,418+187π) and (1265+376π,−378+191π). [pcc:unverified]

## Counting the actual matrices

Choose one outgoing cubic step per kernel line for each source form. A primitive map has rank one modulo three. Its kernel line forces the first choice, which right-divides it by BM. The quotient is still primitive since divisibility by three would survive multiplication. Repeating gives a unique path with a final multiplier-eleven step. Conversely there are four initial choices and exactly three continuing choices, since exactly one kills the current image. All compatible last steps preserve primitivity. For any nonprimitive map with common power 3ʲ, dividing removes exactly 2j from the cubic depth. [pcc:unverified]

The [canonical enumeration](bq/tests.stdout) sorted all primitive products at each depth, with no duplicates. At depth ten it reached 78,732 prefixes and 2,937,088 primitive mixed-to-mixed matrices before imposing the target. Reintroducing scalar powers recovered every earlier BM witness. Counts below are per individual sign at the first depth, in fixed coordinates. [pcc:unverified]

| k up to sign | Depth | Primitive | One factor of three | Two factors | Total |
|---|---:|---:|---:|---:|---:|
| 2 | 6 | 2 | 0 | 0 | 2 |
| 5 | 7 | 4 | 2 | 0 | 6 |
| 4 | 8 | 8 | 0 | 0 | 8 |
| 1 | 9 | 16 | 2 | 0 | 18 |
| 3 | 10 | 86 | 8 | 2 | 96 |

## Opposite output differences share a kernel

In the mixed basis the reflection J with rows (1,0) and (−conjugate(w),−1) preserves G and squares to identity. On rational coordinates its second row reduces to (2,−1), so it interchanges the differences k and −k without changing the kernel. The four integral mixed isometries enumerated at multiplier one include only one acting trivially on the rational square, the identity. [pcc:unverified]

Equal geometric kernels for two equal-degree separable maps give an isomorphism of targets by the quotient property. Its matrix must be a mixed isometry by cancelling the common positive multiplier in the similitude equations. On the specified domain the outputs cover R² since the stable projection and trace vary independently. Within one sign the isometry therefore acts trivially on R². Between signs, composing with J reduces to the first case. Distinct depths have different degrees. [pcc:unverified]

The [BR test](br/tests.stdout) independently checked all 19,158 same-depth pairs by testing integrality of the relative matrix M₂M₁*/h. Here h is the residual multiplier and the star denotes the polarized adjoint. Exactly 130 pairs had integral quotients, all equal to J. There are 130 distinct kernels, respectively 2,6,8,18,96 at depths six through ten. For common scalar exponent j, the Smith factors before restoring U are 3ʲ and 11·3ⁿ⁻ʲ up to units. Indeed the determinant is ±11·3ⁿ, so no prime over eleven can divide every entry, and three is inert. Direct ideal indices agreed. [pcc:unverified]

Build the BP–BR report from reports with two passes of pdflatex on run-20261215T2051Z/reflection.tex. Its counts use BQ and BR. The [integrated target](combined-br/tests.stdout) and [isolated lint](lint-br/command) share a source revision.

## Shared prefixes and intersections

Remove U and consider primitive matrices at the same minimum depth, using one sign per target. The common eleven-primary part has order 121. Indeed each determinant has valuation one at each of δ and its conjugate. Modulo δ each map has kernel the second axis and image the diagonal. The adjoint identity makes the kernel at the conjugate prime the orthogonal complement of that image under the perfect pairing obtained by reducing G at the two primes. It is therefore fixed as well. [pcc:unverified]

After a common prefix of length l the two remaining primitive maps have different first cubic kernel lines, hence their kernels on three-torsion intersect trivially. A nontrivial common three-primary subgroup would have an element of order three. Pulling back gives exactly the kernel of the common prefix on the three-primary part, of order 9ˡ. Identical complete prefixes would force identical geometric kernels. The common residual kernel thus has order 121·9ˡ. Restoring U multiplies this by B². [pcc:unverified]

The [BS test](bs/tests.stdout) compared 3,810 pairs by stacking their four rows over the order and taking the index via maximal integer minors. Smith form of the stack identifies this index with the common kernel order since its factors divide a separable determinant. At depth ten the 86 primitive representatives gave counts 2,773, 558, 214, 66, 34, 10 at common lengths zero through five, with no longer matches. [pcc:unverified]

## All pairwise intersections and field thresholds

For two of the 130 representatives write n,m for the cubic depths and i,j for their common scalar exponents. Divide out 3ⁱ and 3ʲ and let l be the common length of the resulting canonical cubic paths. The order of the intersection before restoring U is [pcc:unverified]

    121 · 9^min(n,m,i+j+l).

Indeed the common eleven-primary argument from BS also works at different depths. At three, stack the rows of the two residual matrices. The two internal determinants have valuations n,m. Each mixed minor has the factor 3^(i+j) and the determinant of the common prefix, of valuation l. After removing these factors some mixed minor is a unit. If both paths continue, the first distinct kernel lines give independent row spaces modulo three. If a path ends, the remaining multiplier-eleven matrix is invertible there. Thus the two Smith valuations of the stack are min(i,j) and the displayed exponent of nine minus min(i,j). [pcc:unverified]

On E[3ˢ]² the kernel length over the residue field is the sum of each Smith valuation truncated at s. The first distinguishing level is min(i,j)+1 for unequal exponents and i+l+1 for equal exponents. In the second case the truncated common kernel first has smaller size than at least one individual kernel at that level. Equal full paths of equal content cannot represent distinct kernels. Since π²≡−1 modulo three and π⁴−1=15δ, the least field degree giving three-primary level s is 4·3^(s−1) by lifting the valuation one step at a time. No other prime distinguishes these kernels. Restoring U preserves the levels because B is coprime to three and the other components agree. [pcc:unverified]

The [BT test](bt/tests.stdout) compared all 8,385 pairs by integer index and local Smith minors, then checked the Frobenius recurrence through level ten. The first differing levels one through eight had counts 6,668, 1,110, 395, 138, 54, 16, 2, 2. The last two pairs require extension degree 8,748. This is a torsion module result. No coordinates were built over that field. [pcc:unverified]

## Explicit witnesses without path data

Over the quotient of O by 3ˢ, remove the common scalar power from a matrix and choose a primitive row (a,b). One coefficient is a unit, so take au+bv=1. Every vector decomposes into multiples of (u,v) and (−b,a). To be killed by the original matrix with scalar content 3ⁱ the first coefficient must vanish modulo 3^max(s−i,0). That entire coordinate multiple of the ambient module lies in the kernel. The remaining condition is a single scalar constraint along the perpendicular vector. Its solution ideal is generated by the first power of three sending that vector into the kernel. [pcc:unverified]

The [BU replay](bu/tests.stdout) multiplied the axes and perpendicular vector by three until each was killed. It tested inclusion on these generators in both directions, reproducing the 8,385 thresholds without using the paths to decide membership. At levels one through eight the numbers of distinct embedded kernels were 5,17,40,74,110,126,128,130. Full actions on the same modules had counts 35,119,130 and then 130 throughout. The two final witnesses and both outputs are included in the raw run. The model uses E[3ˢ] free of rank one over O/(3ˢ), because three is inert and a nonzero vector modulo three and its Frobenius image give a basis which lifts. [pcc:unverified]

These action counts distinguish the chosen signs on three-power torsion only. They give an upper bound on the field degree required for the full action. Other components may distinguish maps sooner. Kernel separation is different because all non-three components of the kernels agree. [pcc:unverified]

Build the BS–BU report from reports with two passes of pdflatex on run-20261215T2057Z/overlap.tex. Its table uses BT and BU. The [integrated target](combined-bu/tests.stdout) and [isolated lint](lint-bu/command) share a source revision.

## BV. Whole curve groups separate actions earlier

For z=πⁿ−1 the geometric kernel is precisely the finite group over the extension of degree n. Since z is separable, an endomorphism killing it factors through z by the quotient property. Conversely every multiple kills it. Thus the two coordinate axes test all four matrix differences independently, and x modulo z is encoded injectively by x·conj(z) modulo N(z), by cancellation. This requires the full endomorphism order O established above. [pcc:unverified]

[Replay](bv/tests.stdout) at ea29b73be gives 1, 103, 127, 128 and 130 actions in degrees one to five with either choice of common factor. Quadratic coordinates on both axes reproduce every pair decision using all 55 points. The quadratic group already separates 8,358 pairs and the cubic group separates the remaining 27. Their combined tests suffice even though neither field alone suffices. Degrees six through twelve distinguish all except that restoring U leaves only 96 actions at eleven. Indeed the kernel of U lies in degree eleven and intersects other groups in this range only in rational points, on which U acts by a unit. These are tests on unrestricted inputs. [pcc:unverified]

## BW. How many actions survive restriction?

Write w,q for the S coefficients of W,Q modulo 121. U annihilates the other summand and acts by 28 on S. The complete matrix therefore gives S coefficients ((1+11a)w,(1+11c)w+11kq), where a,c,k are residues modulo eleven. Two maps agree on H² exactly when these three residues coincide, by testing (S,0) and (0,S). On the stable domain w vanishes modulo eleven and (0,S) distinguishes all k. [pcc:unverified]

Subtracting two maps leaves eleven times a triangular matrix with rows (Δa,0) and (Δc,Δk). Its rank r over the residue field gives coincidence fraction 11⁻ʳ, with the first column removed on the stable domain. [Exhaustive check](bw/tests.stdout) at e415127be gives unrestricted pair counts 42, 5,095 and 3,248 for ranks zero through two. On D × H these become 4,757, 3,628 and zero. The 96 unrestricted classes split as 17, 2, 63, 8 and 6 by increasing k. The maximum on one input is 79 at residues (1,4), so both axis probes are necessary in number. The five stable actions need one probe. All these distinctions use the small primary component alone. [pcc:unverified]

## BX. Evaluating unrestricted maps

Use X=UW, so ρW=2X has coefficient 56w and TW=(π−1)X has coefficient 22·28w=11w modulo 121. Hence the BW output is (2X+(a−5)TW, 2X+(c−5)TW+kTQ). This identity includes off-domain inputs, where the first output need not be rational. The short sum for TQ uses trace lengths 2,4,5,10,11. All multipliers on the traces can use centered representatives. [pcc:unverified]

At 92e2b95ae the [four coordinate cases](bx/tests.stdout) checked all 520 outputs against the primary table and reproduced the counters on a second evaluation. Each case used the same complementary offsets. In every comparison the trace formula used strictly fewer extension multiplications than the other two arms. At (1,4) totals for the 130 maps were 1,087,081 for the residual matrix after both U applications, 486,745 for binary residue scalars after both U applications and 294,130 for the shared formula. The shared setup cost 12,200 and this input cost 118 to generate. The [counters](bx/tests.stdout) also give additions, base scalings and point additions. This compares fresh calls on four inputs, with no rejection or admission and no claim of optimality or discrete logarithm gain. [pcc:unverified]

Build the BV–BX report from reports with two passes of pdflatex on run-20261215T2105Z/actions.tex. The executor interrupted combined-bx and the first core source check. Partial logs are retained. The [integrated retry](combined-bx2/tests.stdout) and [isolated lint](lint-bx2/command) share a source revision.

## BY. Fixing both first-column digits

Since U is a unit on the cyclic primary summand, the unrestricted equality with (ρW,ρW+kTQ) requires the residual matrix N with rows (2,0) and (2,22k) modulo 121. By BM every eligible word can have the eleven step last. Split its cubic steps after the first ceiling of half the depth. The early product A is invertible modulo 121 by the norm of its determinant. A late product L matches exactly when L=N A⁻¹ with the same intermediate form. Equality of residues and endpoint form is respected under the remaining compositions in either direction, so retaining a single word for each key loses no solutions. [pcc:unverified]

[BY](by/tests.stdout) at cb71edc78 found the first depths 14, 11, 15, 13 and 12 for k=1 through 5, with identical depths for their negatives. Each is five steps beyond BL. The search tested through 15, using the necessary determinant congruence from BL and checking all ten witnesses by integral Hermitian products. Only the degree-eleven finite-group action is constrained. This does not imply equality of geometric maps. [pcc:unverified]

## BZ. Exact depth criterion on the full square

The criterion for nonzero k is n≥11 and 4k=±3ⁿ modulo eleven. The BL criterion excludes n below six and forces the stated congruence. Three has order five modulo eleven, with no negative unit in its cyclic subgroup. Thus for n from six through ten any successful word is already a shortest stable-domain word. None of the 260 such matrices has both required first-column digits by the [independent check](bz/tests.stdout). [pcc:unverified]

For sufficiency, divide the required matrix on the right by each possible first cubic C using 81C* modulo 121, since 3·81=243. After division, the new input form is the target form of C. Continue until four cubics and the eleven step remain, then look up the remaining matrix among 9,108 suffix keys. The [run](bz/tests.stdout) at f2f043b06 recomposed twenty integral witnesses for depths eleven through twenty, checking both signs in each eligible class. Every cubic has its adjoint in the transition list, so five repetitions of a compatible cubic followed by its adjoint give scalar 243, the identity modulo 121. This adds ten steps without changing the finite action. Repeated padding covers every later eligible depth. This argument assumes the same mixed forms and terminal factor U as BY. [pcc:unverified]

## CA. What does the extra depth cost?

[Coordinate replay](ca/tests.stdout) at e3964fb88 verified 560 intermediate point pairs for the ten shortest BY words, with fresh inputs at the four BX pairs. Per word, field multiplications for those four inputs ranged from 33,357 to 44,840 for literal execution and 27,033 to 35,307 for the integral product after both U applications. The corresponding primary scalars used 10,746 to 11,640 and the direct formula (2UW,2UW+kTQ) used 6,817 to 7,413. The last arm was strictly cheapest in this counter in all 40 cases. Setup and generation cost 12,200 and 354 per word, equally applicable to all arms. Verification repeated each literal chain with a table check at every step. This negative result uses fixed unrestricted inputs and includes no discrete logarithm computation. [pcc:unverified]

Build the BY–CA report from reports with two passes of pdflatex on run-20261215T2113Z/lifts.tex. Its table uses BL, BY and CA. The [integrated target](combined-ca/tests.stdout) and [isolated lint](lint-ca/command) share a source revision.

## CB. Recovering the mixed Gram matrix without the class table

On C given by Y²=1+2W⁴+6W⁶ let p₁=(3W²+5,Y), p₂=(1/W²,Y/W³). Use H₃=(N/G,YR/G²) with ascending coefficients N=(3,1,5,1), G=(1,4,1,6), R=(2,1,0,2). [Polynomial replay](cb/tests.stdout) at 005fb5b73 checks smooth models by squarefreeness and the exact target equations. These rational maps extend on smooth proper curves. Comparing degrees after composing with the elliptic x map gives 2,2,3 since W and x each have degree two. All are separable. [pcc:unverified]

Write l,r,h for their Jacobian pushes and † for the adjoint in the canonical principal polarizations. We use standard Jacobian functoriality, pullback as dual to pushforward, the push-pull degree formula and pull-push as the sum of deck transformations for a Galois quotient. The two double-cover involutions send (W,Y) to (−W,Y) and (−W,−Y). They differ by the hyperelliptic involution acting as minus identity on the Jacobian, since all conjugate point sums are linearly equivalent. Thus l†l+r†r=2 and lr†=0, the latter by invariance and anti-invariance and torsion-freeness of Hom. For x=hl† and y=hr† this gives [pcc:unverified]

    xx† + yy† = h(l†l+r†r)h† = 2hh† = 6.

On invariant differentials the cotangent map of a push is ordinary pullback of curve differentials, by Abel–Jacobi functoriality. In units of dW/Y the three pullbacks of dx/y are 6W, 5 and 5+3W. To compute the differential of x, precompose it with l. On differentials this sums the third form with its first involution translate, giving 6W. The other sum gives 10. Dividing by the corresponding nonzero quotient pullbacks gives 1 and 2 in F7. No choice of a rational divisor of degree one is needed, since translations preserve invariant forms. [pcc:unverified]

Here E is ordinary with trace −3 and fundamental discriminant −19, so the ordinary elliptic endomorphism order theorem gives End(E)=Z[π]. Duality acts by conjugation and degree by norm. For z=a+bπ the differential is a modulo seven, and 4N(z)=(2a−3b)²+19b². Norm at most six forces |b|≤1 and |a|≤4. Among the nine elements in the disk only (x,y)=(1,2+π) meets both differential tests and the degree sum. This proves ld=1, rd=conj(w) and hc=w for d=h†, c=r† and w=2+π. Hence D†D is exactly G. The mixed inverse proof above now applies with second row 3r−conj(w)h independently of any identification with the named K. Identifying K is a separate check. The geometric results used here remain written mathematics. [pcc:unverified]

## CC. The second row and the curve translation

Take K=(N/F,YR/F²) with N=(5,0,0,6), F=(1,3,1,1), R=(1,6,1,2) in ascending order. [CC](cc/tests.stdout) at 6abb07b22 checks the target equation and degree as in CB. The differential 6+3W gives residues (1,1). This time two ordered pairs survive the degree sum, (1,1+π) and (1+π,1). On the p₁ fibre of P=(1,3), W=±1 and Y=3. The K images (3,2) and (4,6) sum to (2,2)=2P. Above infinity the two points have opposite leading Y coefficients with square six, so their K images have the same abscissa and opposite ordinates. The fibre difference thus gives kl†P=2P, ruling out the first candidate. [pcc:unverified]

Consequently (kl†,kr†)=(1+π,1). The row 3r−conj(w)h has the same composites by CB, since −conj(w)=1+π and N(w)=5. As l†l+r†r=2 their difference is killed by two and therefore zero in Hom. This identifies the mixed inverse with the actual pushes (l,k). On C the difference between K and 3p₂−conj(w)H₃ is constant since its induced map is zero, by the universal property of the Jacobian over the algebraic closure. That constant is rational by descent and negated by the hyperelliptic involution. The group E(F7) has odd order eleven, so it vanishes. This also independently recovers the curve identity. [pcc:unverified]

## CD. All elliptic covers through degree three

Work over F7 with the fixed target E, identifying covers up to translation and target sign. A rational basepoint exists on C. The universal property of its Jacobian therefore identifies nonconstant maps modulo translation with nonzero homomorphisms to E. Taking adjoints identifies these with columns v=(x,z) in O² via D. Their degree is v†Gv by the push-pull degree formula. For the independent split enumeration use X=lv=x and Y=rv=conj(w)x+2z, suppressing D. Then N(X)+N(Y)=2 deg(v). Conversely these split coordinates lift exactly when Y−conj(w)X is even in O, in which case z is uniquely determined. [pcc:unverified]

[Both enumerations](cd/tests.stdout) at 06a469d28 give no degree-one covers, two double covers and four cubics up to sign. Let σ be the first quotient involution. On columns σ=l†l−1 sends (x,z) to (x,−conj(w)x−z), since l†=(2,−conj(w)). Thus the six representatives in index order are p₂, p₁, H₃, H₃∘σ, −K, −K∘σ. Indeed K†=(−w,3). The extra cubics come from precomposition. The orthogonal pairs are the quadratic pair and the two cubic pairs related by σ. The four bases pair p₂ with either H₃ variant or p₁ with either K variant, by the unit determinant test. [pcc:unverified]

Reducing pullbacks and adjoint rows at π=1 modulo eleven gives six distinct directions on each side. With slope second entry divided by first, the pullbacks give ∞,1,0,2,10,3 and the pushes give 10,0,1,7,∞,5 respectively. These are actual rows, not the lines they annihilate. This calculation concerns the rational action on E[π−1], without any claim that different directions reduce scalar recovery cost. [pcc:unverified]

Build the CB–CD report from reports with two passes of pdflatex on run-20261215T2119Z/covers.tex. The tables use CB, CC and CD. The [integrated target](combined-cd/tests.stdout) and [isolated lint](lint-cd/command) share a source revision.

## CE. Every rational direction has a low-degree representative

The [shell test](ce/tests.stdout) at 2324a1b9a compared all mixed and split columns through degree 30. The split disk has norm at most 60, so the CB square identity gives |b|≤3 and |a|≤13. Primitivity means the coordinates generate the unit ideal. The gcd of the two-row minors of their integer generators and π multiples computes its index. This detects exactly the columns extendible to an integral basis by Bézout. [pcc:unverified]

| Slope | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | ∞ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Pullback degree | 3 | 2 | 3 | 3 | 6 | 7 | 4 | 4 | 7 | 6 | 3 | 2 |
| Push degree | 2 | 3 | 7 | 4 | 7 | 3 | 6 | 3 | 6 | 4 | 2 | 3 |

The primitive restriction leaves every minimum unchanged. Indeed any common nonunit in this principal order costs a norm of at least four and the remaining nonzero column has degree at least two. All degree-four and degree-seven minima have two choices up to sign. The rest are unique. The pool contains 382 primitive columns up to sign, and every minimum admits a basis partner of degree at most eight by the recorded unit determinants. [pcc:unverified]

## CF. Joint directions and a reciprocal cover

Write R(v)=v†G for the row and J(a,b)=(−b,a) for rotation. Put w=J R(v), identifying the row with a pair. Then R(w)=Jv since G is Hermitian of determinant one, by expanding the two entries. Consequently R(w)w=R(v)v, R(v)w=0, and the operation squares to negation. Unimodularity and conjugation preserve the unit ideal. Thus for a primitive column both reductions are nonzero, and the degree counts at (i,j) and (j perpendicular,i perpendicular) agree exactly, where perpendicular means rotation of a line. [pcc:unverified]

The [joint run](cf/tests.stdout) at 874e79658 checks 1,824 primitive representatives up to sign through degree 66. Every one of the 144 pairs occurs by degree 33. The minimum 33 is necessary for pull slope 1 and push slope 10. The row kills the column on the rational plane precisely when the degree is divisible by eleven by R(v)v=deg(v). For the twelve such pairs, three directions first occur at 11, eight at 22 and one at 33. Multiplicities count covers up to sign and translation, not distinct reduced matrices. [pcc:unverified]

## CG. A six-letter action on rational divisor classes

For an incident primitive cover of degree h, put B=vR(v) and A=I+B. On the surface det(A)=1+h and hence deg(A)=(1+h)². The rank-one identity B²=hB implies B²=0 on the rational plane while B itself is nonzero by primitivity. Thus A has order eleven there. For the reciprocal w the two rank-one terms sum to hI by expansion and have zero product, so the two A maps compose to (1+h)I. This explains why inverse letters do not enlarge any of the tested rational alphabets. [pcc:unverified]

[CG](cg/tests.stdout) at bb0a61430 found six actions at degree eleven, with image lines of B of slopes 4, 9 and ∞. Breadth-first layers of sizes 1, 6, 30, 142, 483, 590 and 68 reach all 1,320 determinant-one matrices. The first column can reach every line within three steps. Adding degree 22 gives 22 distinct letters and diameter three. Also allowing degree 33 gives 48 letters and still diameter three. Each layer removes all earlier products. Completeness follows from the 120 nonzero first columns and eleven compatible second columns. Among incident covers eleven is minimal because the positive degree must vanish modulo eleven. [pcc:unverified]

On the rational plane R(v) is a nonzero multiple t of Jv since it annihilates v. Replacing the row by the integral t Jv gives an automorphism I+t v(Jv) with determinant one and the same rational action. The [witness list](cg/tests.stdout) gives one column and t per action. The automorphism need not preserve the polarization or the action on other torsion. Small word diameter does not establish low evaluation cost. [pcc:unverified]

Build the CE–CG report from reports with two passes of pdflatex on run-20261215T2125Z/directions.tex. Its tables use CF and CG. The [integrated target](combined-cg/tests.stdout) and [isolated lint](lint-cg/command) share a source revision.

## CH. Class-to-class costs

On the rational plane the split pushes take mixed coordinates to (P,9P+2Q). Their inverse matrix has rows (1,0),(1,6). For reconstruction from split coordinates use p₁* and p₂* on the halved inputs, since l†l+r†r=2. The literal arm adds each rank-one correction by Cantor composition. A second keeps split coordinates until reconstruction. The third uses the entire composed action in the split basis. All start and finish with a reduced divisor and share the same centered binary scalar routine. Fixed matrices are precomputed by integer arithmetic. Discovery and integer bookkeeping are outside the field counters. [pcc:unverified]

[CH](ch/tests.stdout) at 2dac1ae4e checked all 121 inputs at every prefix against a mixed table. Generating that table used 677,882 base-field multiplications. The first word at distance six has split rows (8,6),(7,4). Fresh evaluations across the table used 5,150,886 multiplications with repeated divisor updates, 1,449,347 retaining the factors and 938,827 with the precomposed matrix. Inversions count as five multiplications. Every count repeated. For two single letters with top left split entry nine the factored version used 881,647 and 881,867 versus 921,227 for independent matrix rows. This small local saving calls for a stronger shared-intermediate control. No end-to-end advantage follows. [pcc:unverified]

## CI. Exact shared-addition distances

Represent each nonzero coefficient pair modulo eleven up to negation by the smaller base-eleven integer. A signed integer encodes either orientation. Start with 11 and 1. With free negation and unlimited storage, a step can insert the class of a sum or difference of any two stored values, including equal operands. Zero and repeats can be removed since they add no usable class. Future choices depend only on this set. In a first successful state at least one target must be the latest insertion. Otherwise the predecessor would already succeed. Thus merging equal sets and looking only at pairs involving the latest insertion preserves all minima. [pcc:unverified]

[CI](ci/tests.stdout) at f19f629e5 visited 74,764 sets and replayed one program per target pair of classes. Cumulative coverage at depths zero to six was 4, 20, 52, 132, 308, 1,028 and 1,320 matrices. The seven CH targets need 3, 3, 6, 6, 6, 6 and 5 sums. The final five-sum witness computes P+Q, P+2Q, 2P+3Q, 3P+5Q and 4P+7Q. Negating the final two gives the required rows. This minimum is in a straight-line model for all inputs, without precomputed input multiples. [pcc:unverified]

## CJ. Charging the signs

[Coordinate check](cj/tests.stdout) at 19c82fb0e replayed the first CI programs against independent centered rows on all 159,720 matrix and input combinations. Every matrix used fewer field multiplications in aggregate than those rows. This includes identity, because the row evaluator still invokes point addition with a zero term and the curve primitive validates its arguments. This comparison therefore includes avoidable work on the control side. The programs explicitly negate by field subtraction and normalize the output of each sum. [pcc:unverified]

On reduced divisors all seven independent-row totals reproduce CH. For the two letters where the retained factors beat those rows, the shared program totals were 846,117 and 846,337, below the retained totals of 881,647 and 881,867. For the diameter word the shared control reached 822,397. All arms include split extraction and reconstruction. The apparent single-letter advantage vanishes against the shared control. This is a finite evaluation comparison only. [pcc:unverified]

Build the CH–CJ report from reports with two passes of pdflatex on run-20261215T2131Z/sums.tex. Its table uses CH and CJ. The [integrated target](combined-cj/tests.stdout) and [isolated lint](lint-cj/command) share a source revision.

## CK. Stronger scalar controls overturn universal savings

Split extraction is fixed on each input. Each determinant-one action permutes the 121 split pairs, so the sum of reconstruction costs over all outputs is fixed too. The [identity pass](ck/tests.stdout) at a7c1013eb checks extraction and reconstruction at 743,427 multiplications in total. The same offset recovers all seven full shared-program totals in CJ from their corresponding split costs. [pcc:unverified]

Skipping zero coefficients and using literal copies changes the shared programs' win, tie and loss counts to 1,290, 20 and 10 against independent rows. Caching scalar multiples, with either 4+1 or 3+2 for five chosen per input column but fixed across the point panel, gives 1,144, 88 and 88. The largest loss was 330 multiplications on rows (10,1),(10,0). Universal savings do not survive. On the CH diameter word the best cached scalar control used 883,717 including conversions, still above 822,397. The cached scalar control remains more expensive than the shared program for all seven CH cases. [pcc:unverified]

## CL. All 88 losses disappear under sign scheduling

On one fixed program choose the produced orientation of each sum. The two inputs to that sum then have prescribed signs, up to swapping. Cache each opposite orientation when first requested, including final outputs. For that schedule one negation is necessary and sufficient for each missing sign, since sums in CI never repeat a class. Any nonzero form takes each point eleven times, so a single such operation costs 110 field multiplications over the panel. Simultaneously negating both operands leaves addition costs unchanged by inspection of the point routine. Enumerating at most 64 orientations therefore minimizes this charge on that fixed graph. [pcc:unverified]

The [replay](cl/tests.stdout) at a8957fb5f verified every predicted saving against actual coordinates. Of 88 prior losses, 77 became ties and eleven became wins. Seven earlier ties also became wins, for 1,162 wins and 158 ties against the cached scalar control. This leaves zero losses for these particular controls. The five-sum diameter case still uses two negations. Optimality across different graphs remains open at this stage. [pcc:unverified]

## CM. Exact aggregate costs for seven fixed matrices

Fix straight-line programs with copies, zero, point addition and negation only, unlimited storage, the existing affine routines and the full uniform panel. There is no table depending on the inputs and no branching beyond the point primitives. For two independent coefficient forms the determinant is invertible modulo eleven, so inputs to the next addition run over all 121 pairs once. For proportional nonzero forms they run over (X,tX) eleven times per X. With distinct sign classes t is between two and nine. [Measured weights](cm/tests.stdout) at 33caeb37d are 15,750 for independence, 18,370 for doubling and 17,490 for every other nontrivial ratio. Negating one stored form costs 110. [pcc:unverified]

Remove zero results, additions with zero and unused computations. A repeated nonzero class can be replaced by a copy or cached negation, strictly cheaper than any new sum. Thus every remaining addition introduces a class. Each pair of available classes gives only the sum and difference classes, with signs handled separately by CL. A complete useful program has no generated value left unused except a requested output. The search tracks exactly those unused classes. Once both targets are available, any further sum repeats a class or is unnecessary. For an improvement the accumulated addition cost plus 15,750 per missing target must be below the current witness cost. Seven sums already cost at least 110,250, more than every starting witness. This proves sufficiency of the finite dependency search. [pcc:unverified]

In CH order the exact split costs are 49,870, 49,980, 94,720, 94,500, 94,720, 94,500 and 78,970. Four fixed programs improve. Adding 743,427 gives the corresponding totals with the fixed conversions. The [optimal witnesses](cm/tests.stdout) were evaluated at every point pair. The minimum is specific to the stated primitive set and distribution. It excludes optimization of the conversions and says nothing about scalar recovery complexity. [pcc:unverified]

Build the CK–CM report from reports with two passes of pdflatex on run-20261215T2139Z/weights.tex. Its tables use CK, CL and CM. The [integrated target](combined-cm/tests.stdout) and [isolated lint](lint-cm/command) share a source revision.

## CN. A negative sparsity result for descent

Return to H=E(F₇¹¹), D=ker T and ρ=2U. All extensions of this action from D to H differ by jT, since T induces an isomorphism H/D→E(F₇) of order eleven and H has a unique order-eleven subgroup. On H, (π−1)(ρ+jT)=2T, so every lift is rational exactly on D. Also π(ρ+jT)=ρ+(j+2)T on H. Rotating the eleven coefficients of an expression thus cycles through all lifts, preserving absolute weight. [pcc:unverified]

The [two-half search](cn/tests.stdout) at 9cb18d165 found 227,129 distinct residues reachable with at most six signed conjugates and no two summing to any lift. Residues are exact by BV. Breadth-first insertion gives every such residue since adding a signed conjugate depends only on the residue. Any expression of weight at most twelve splits into two such sums. Hence the minimum is at least thirteen, even allowing repetitions. This is a bound on the number of terms after expansion, not on shared additions. [pcc:unverified]

## CO. Exactly seventeen signed conjugates

The [carry search](co/tests.stdout) at 1a471922c found a unique minimum vector (−2,3,−3,0,0,−1,4,−2,1,1,0) for ρ. Its weight is seventeen, support eight and height four. Rotation gives the unique minimum for each other lift. In particular four point additions cannot suffice even granting free signs, copies and arbitrary Frobenius shifts. Each addition can at most double the expanded term count. [pcc:unverified]

In the ring of integer polynomials modulo X¹¹−1, the kernel of evaluation in O/(π¹¹−1) is the ideal generated by X²+3X+7 by the presentation of O. Thus every coefficient vector for the target differs from the seed by dᵢ=7cᵢ+3cᵢ₋₁+cᵢ₋₂ with cyclic subscripts. The seed evaluates to ρ−11T by direct reduction, equivalent to ρ since T lands on the order-eleven group. For M=max|cᵢ|, an index attaining M gives |dᵢ|≥3M. Therefore the carry representation is unique, and budget L forces M≤(L+11)/3 using the seed height. Fixing the final two carries and stepping through the remaining nine makes each resulting digit final, so pruning by the partial weight is exact. Each rotated vector was checked by exact division in O. [pcc:unverified]

## CP. Five additions are impossible

For any candidate in this model the expanded weight is at most two raised to its addition depth. Since the minimum is seventeen, a five-addition program would have a dependency path using all five additions. At every step normalize the output by a sign and Frobenius shift so its latest operand has coefficient one. Such normalization costs nothing in this model and can be undone wherever the result is used. The other operand is a signed shift of any prior value, including that latest one. For equal operands exchanging them takes a shift k to −k up to a unit, so shifts zero through five suffice. Discard the identically zero self-difference. [pcc:unverified]

On K the scalar for π is 12,424,425 modulo B by U=0 and the invertibility of 388. Its eleventh power is one. On R Frobenius is the identity. The final action must vanish on K and be ±1 on R, which suffices up to a final sign on D=R⊕K. The [normalized search](cp/tests.stdout) at 103a07545 checked 152,193,195 terminal words, exactly 11·33·55·77·99. None passed. The weight-seventeen expression passed the same scalar filters and the exact full-group lift check. Six additions are necessary. This applies to the specified straight-line model without free arbitrary endomorphisms or input-dependent branches. [pcc:unverified]

Build the Sparse projection report from reports with two passes of pdflatex on run-20261215T2145Z/sparse.tex. The [integrated target](combined-cp/tests.stdout) and [isolated lint](lint-cp/command) share a source revision.

## CQ. Six additions also fail

A putative six-addition solution uses every step by CP. Its final sum uses the fifth value. If the fifth value does not use the fourth, the fourth must occur directly in the final sum, since otherwise it is unused. The output is then a signed shifted sum of the fourth value and two earlier ones. Distribute the outer shift and sign, combine the fourth with one of those earlier ones first, then add the other. This preserves the output and puts both final steps in predecessor-consuming form. Any zero step after this change would contradict CP. [pcc:unverified]

With m stored values there are 11m normalized self choices and 22 per unordered distinct pair, giving 11m² in all. [CQ](cq/tests.stdout) at 24054a87d enumerated 8,433,216 four-step prefixes and 834,888,384 extensions using the latest value. The orbit table checked every nonzero complementary scalar under rotation and sign. Two operands can cancel there only when their signed orbit labels agree up to sign, with zero placed in its own orbit. All matches were checked for the rational condition and actual cancellation, including self sums. None succeed. The lower bound is seven in this model. [pcc:unverified]

## CR. Seven additions suffice

The [deterministic sample](cr/tests.stdout) at 0ab47f6407 compares 363,000,000 six-step prefixes with signed shift orbits and records 18 successful words, including repeats of the same expression. The selected word for lift zero starts with X₀=P and computes [pcc:unverified]

    X₁ = X₀ + π³X₀
    X₂ = X₁ − π²X₁
    X₃ = X₂ + X₁
    X₄ = X₃ − πX₀
    X₅ = X₄ − π²X₃
    X₆ = X₅ − πX₄
    X₇ = X₆ − π²X₅.

Return −X₇. The expansion (−2,3,4,−4,−2,5,0,−4,0,1,0) agrees with 2U on H by exact division. This proves the seven-addition upper bound without relying on sampling coverage. CQ gives the matching lower bound. All other lifts can be obtained by a final shift. The word uses eleven applications of π and six signs if evaluated literally. Neither count is proved minimal. The expanded weight is 25, so minimum addition count does not require minimum signed weight. [pcc:unverified]

## CS. A faster projection on the AE panel

The seven-addition identity holds already in O. Subtract 9070+776X from the displayed CR polynomial. The result is (X²+3X+7) times the polynomial with ascending coefficients (−1296,445,−5,−62,27,−2,−3,1). Lean checks both the expansion and this reduction. Thus the word computes the same geometric endomorphism, independently of any finite-group identification. [pcc:unverified]

[Coordinate replay](cs/tests.stdout) at 15fe36f10 used the same 33 accepted and 330 rejected inputs as AE. All 2,541 prefixes were checked by applying the integer coefficients of 1 and π directly to each point. The oracle used 12,678 setup and 3,561,951 checking multiplications, outside the compared arms. All four online counters reproduced on repeat. The table counts extension-field multiplications. Each total includes the same 51 setup and 33,867 fixture multiplications. [pcc:unverified]

| Evaluation | Accepted | Rejected | Total |
|---|---:|---:|---:|
| Direct quotient | 41,520 | 398,970 | 474,408 |
| Trace then quotient | 54,357 | 153,450 | 241,725 |
| Direct seven additions | 19,623 | 198,000 | 251,541 |
| Trace then seven additions | 33,021 | 153,450 | 220,389 |

The direct word is cheapest on accepted points. With this rejection-heavy fixture, the trace-first word saves 21,336 multiplications over trace then quotient. Neither timing nor a scalar recovery advantage is implied. The Frobenius calls still use seventh powers and coordinate verification. [pcc:unverified]

## CT. The fixed seven-step graph needs ten forward shifts

Store each result Xᵢ rotated by rᵢ modulo eleven, with r₀=0. For the step Xᵢ₊₁=Xᵢ±πᵏXⱼ the additional offsets from the stored orientations are rᵢ₊₁−rᵢ and rᵢ₊₁+k−rⱼ, reduced to 0 through 10. For each source the largest offset required among all uses equals the number of forward shifts with caching. It is achievable by keeping the intervening iterates and necessary since the only shift primitive advances one place. An available πP saves one if P needs any shift. Distinct nodes cannot share an orbit up to sign on D, since equality would shorten the seven-addition solution. A nontrivial shortened orbit before the output would have zero component on K and either solve a different scalar projection or vanish. Here the proper prefixes have nonzero K component by their coefficients and norms below B. The enumeration counts formal rotations, with no output shortcuts from knowing that an admitted output is rational. [pcc:unverified]

The [rotation test](ct/tests.stdout) at e165fc4c0 covered 11⁷ assignments and checked representative expansions for each final rotation. The minima for rotations zero through ten are 10, 11, 12, 13, 14, 15, 16, 17, 16, 17 and 17. Zero alone minimizes over freely chosen lifts. Its unique assignment uses no rotations and saves the second computation of πP. With πP already available, every minimum decreases by one. For the exact map, explicitly shifting the result of a nonzero final rotation back to zero cannot improve this minimum, as the uncorrected schedules already require more shifts. [pcc:unverified]

The [first 90-test pass](combined-cs/tests.stdout) was followed by an isolated [parity lint failure](lint-cs/stderr). The correction uses the unsigned integer divisibility method and retains the original CR sample. [pcc:unverified]

Build the Seven additions report from reports with two passes of pdflatex on run-20261215T2153Z/seven.tex. The [integrated target](combined-ct/tests.stdout) and [isolated lint](lint-ct/command) share a source revision.

## CU. Which admission test pays for itself?

A trace-zero test only needs to compare πT₁₀(P) with −P. A second version uses X₁=P+π³P and T₆=X₁+πX₁+π²X₁. The equality T₆+π⁶T₆=P tests the same condition because π¹¹P=P. Retain πP, X₁ and π²X₁ for the seven-addition word. The two extra shared terms save a sum and further shifts on accepted inputs, but computing the test requires an extra Frobenius on every rejection. [pcc:unverified]

[CU](cu/tests.stdout) at 6d2e95cd2 gives the following extension multiplication counts with the same AE fixture. The first version followed by the cached word minimizes the observed total, saving 20,592 over CS trace-first. The savings come from testing equality directly and retaining intermediate values. [pcc:unverified]

| Arm | 33 admitted | 330 rejected | Total including 33,918 common |
|---|---:|---:|---:|
| CS trace-first | 33,021 | 153,450 | 220,389 |
| Direct cached | 19,062 | 192,390 | 245,370 |
| Equality then quotient | 54,357 | 133,980 | 222,255 |
| Equality then cached | 31,899 | 133,980 | 199,797 |
| Shared test and word | 28,269 | 139,590 | 201,777 |

Hold each class average fixed and vary the accepted fraction p. The first equality test with the cached word costs 17 fewer multiplications per rejection than the shared test, but 110 more per acceptance. They tie at p=17/127. The shared test saves 160 per rejection against the direct cached word and loses 279 per acceptance, tying at 160/439. Thus the least-cost choice among these arms passes from equality to shared to direct at those thresholds. This interpolation does not estimate a real acceptance distribution. [pcc:unverified]

## CV. A single equality needs four additions

Assume one comparison of two points computed by signed sums, copies and Frobenius shifts. Its difference is a homomorphism, evaluated with at most one more addition. It has kernel exactly D if and only if its complementary scalar is zero and its primary scalar is nonzero and divisible by eleven modulo 121. Multiplication by eleven kills exactly the order-eleven subgroup of the cyclic component. The [complete enumeration](cv/tests.stdout) at 811ea3e3d found no such difference using at most four additions, testing all 8,433,216 normalized four-step words and every shorter length. Both CU equality tests therefore attain the four-addition minimum before comparison. This excludes neither several comparisons nor direct coordinate predicates. [pcc:unverified]

## CW. Ten shifts before a four-addition equality

The [complete test](cw/tests.stdout) at c007f9f32 allowed every four-step prefix, including those before reassociation. The fifth operation represents the difference of the points being compared. It must use the last computed value by CV. The test tracks π on S by 23ᵏ=1+22k modulo 121 and on K by the CP scalar. It checks every successful expanded vector for exact divisibility by T in O with quotient nonzero modulo π−1. There were 1,530 successful normalized words among 834,888,384. All had nonzero cyclic coefficients in every position. [pcc:unverified]

Normalization multiplies the final cyclic expression by a sign and a monomial. This follows by propagating each local normalization through its uses and reversing it on the incident edges. Consequently full support is preserved. In an unnormalized execution with t forward shifts each formal input term follows a path containing at most t shifts, so all exponents lie in [0,t] before cyclic reduction. Thus t≥10. The equality πT₁₀(P)=−P attains ten shifts with four additions. This result fixes the number of additions first and assumes shifts by a single forward Frobenius as the paid primitive. [pcc:unverified]

Build the Admission bounds report from reports with two passes of pdflatex on run-20261215T2205Z/admission.tex. The [integrated target](combined-cw/tests.stdout) and [isolated lint](lint-cw/command) share a source revision.

## CX. Share a sum at the optimal admission counts

Compute V=T₆ as in CU, then compare V with −π⁵(V−P). Their difference is exactly T₁₁, without reducing exponents. The four additions use ten shifts because π³P and π²X₁ together require five, and the final shift requires five. Retain πP, X₁ and π²X₁ on success. Completing the word then needs six additions and five further shifts. [pcc:unverified]

[Both fixtures](cx/tests.stdout) at 389b19f25 gave the same rejection multiplication cost per point as the earlier ten-shift test. The new comparison uses an extra negation, included in the base scalings. On AE it consumed 27,708 multiplications for 33 acceptances and 133,980 for 330 rejections, total 195,606 with setup and generation versus 199,797 for separate equality. On the original fixture the corresponding numbers were 16,536 for 22 acceptances and 89,320 for 220 rejections, total 125,076 versus 127,763. This latter panel includes the identity and untranslated inputs. [pcc:unverified]

For multiplication counts only, the new test weakly dominates all non-direct alternatives on both class averages. It saves 177 per rejection versus direct cached evaluation. The acceptance penalties are 8,646/33 and 5,512/22, respectively. With each fixture's averages held fixed, direct cached evaluation wins above an accepted fraction of 177/439 on AE and 1,947/4,703 on the original panel. These thresholds supersede the five-arm comparison only when the new arm is available. [pcc:unverified]

## CY. Which intermediate results remain useful?

On D represent a computed point map by its scalars on K and R. Its freely available forms when shifts and signs are free have scalar pairs (±λⁱx,±y) with the same sign, where λ is the complementary Frobenius scalar. Use the lexicographically smallest as representative. Equal sets of such classes give identical continuation options because each input to a further addition may be independently reoriented. [pcc:unverified]

[CY](cy/tests.stdout) at 2c9a7facae3e recovered all 1,530 successful comparisons. None compare the fourth result against a shifted copy of itself. On D each fourth result is equivalent to an earlier value by the equality. The first three sums and the input give four distinct classes in every case, forming 140 distinct sets. Of these, 28 contain one non-input CR intermediate and 112 contain none. In particular CX reuses as many individual intermediates as possible for that fixed graph. After the comparison at least four more additions are needed for a projection, since removing the redundant fourth value leaves just three additions and CQ excludes any total of six. This lower bound does not assume a particular projection graph. [pcc:unverified]

## CZ. Four more additions never suffice

Start in the four classes from CY. With signs and Frobenius shifts free, every further sum can be written using an unchanged operand and a signed shifted operand. Exchanging the two operands changes only the output orientation and inverts the relative shift. Each distinct pair therefore contributes 22 options, each repeated pair 11 after excluding trivial self-subtraction. With m available positions that gives 11m² syntactic choices. Even if some positions coincide this overcounts safely. [pcc:unverified]

By CY all four additions would have to be used. If the third did not consume the second, then the fourth would combine the second and third. As in CQ, distribute the outer orientation across the third sum and associate one term with the second value first. Thus it suffices to try 176 then 275 choices and 121 choices consuming the latest result. The last addition must consume the third. Its two K scalars must belong to the same orbit under sign and shift, including the singleton zero orbit. For each orbit match try both signs and the relative shifts explicitly, requiring K zero and R equal to ±1. This condition is necessary and sufficient up to output sign. [pcc:unverified]

[CZ](cz/tests.stdout) at 7b3f40fb7 reached exactly 140 × 176 × 275 × 121 = 819,896,000 prefixes with no completion. Thus after any minimum-addition single comparison the stable retraction needs five or six more additions. CX attains six. The bound allows any number of free signed shifts and concerns this comparison model only. It does not cover arbitrary branching or a different map on R. [pcc:unverified]

Build the Joint admission report from reports with two passes of pdflatex on run-20261215T2214Z/reuse.tex. The [integrated target](combined-cz/tests.stdout) and [isolated lint](lint-cz/command) share a source revision.

## DA. The sampled chains miss

[DA](da/tests.stdout) at c06df7092 tried 2,293,760 sampled triples with replacement and 328,007,680 fourth steps without a completion. The initial sum always involved the last element of the sorted key. This misses entire graph shapes and is no lower bound. [pcc:unverified]

## DB. Five additions suffice

After two new sums, a three-addition tree expands to four signed shifted leaves from the six available values. The converse also holds, since two pair sums followed by one addition evaluate it. At least one leaf must involve the second new value by CZ. Independent first sums can be ordered by operation index, omitting identical choices as redundant. For each prefix index all normalized pairs by signed orbit on K and record the R residues after correcting the sign. A pair using the latest value can be combined with any previous pair or itself. For nonzero K, shift to align equal signed orbits and subtract, so the corrected residues must differ by ±1. For zero K record both signs. A trivial self-subtraction would waste an addition and CZ excludes it. [pcc:unverified]

[DB](db/tests.stdout) at c2e9b51a0 stopped on prefix 1,102,513 and latest pair 133,404,066. Use the four CY classes in the recorded order V₀,…,V₃. Write A=V₂+π⁸V₁ and B=A+π⁷V₃. Return (B+π²B)−π⁹(B+π²V₁). On K this is zero by substituting the logged B scalar 9006213 and V₁ scalar 38899 with π=12424425 modulo 16341293. On R it is 2·6−(6+5)=1 modulo eleven. The explicit last shift and sign were replayed without the orbit lookup. Hence five is exact after a four-addition comparison when shifts and signs are free. This positive witness makes the deferred internal reuse search unnecessary for the addition minimum. It leaves actual shift and coordinate costs open. [pcc:unverified]

## DC. Scheduling the first witness

[The first build](dc/compile.stderr) left three references to a local variable after extracting comparison enumeration. [The corrected run](dc2/tests.stdout) at 981cf3c9e recovered three comparisons for the DB key. Enumerating all five rotations (including the comparison orientation) gives 121 assignments at the minimum of thirteen admission shifts. A wire (i,k,s) denotes sπᵏ applied to stored value i. For each use of a key value enumerate its signed representations among the stored values, including the compared pair. As in CT, a source costs the largest offset over its uses. Taking each use separately allows either cached copy and any continuation of it. [pcc:unverified]

Across 51,375,269 assignments with these admission counts the minimum further cost on this fixed graph is seven shifts. The stored comparison adds to the exact trace in cyclic digits. The oriented result has digits (2,3,2,0,−2,−4,1,2,1,−1,−3) and equals ρ+8T modulo π¹¹−1 using exact quadratic division. Thus the group calculation also validates the result independently of the pair search. The minimum concerns this graph and key, with distinct formal stored nodes and fixed incoming edges. It need not hold for other five-addition witnesses. [pcc:unverified]

## DD. The ninth addition saves a sum but loses on both fixtures

[DD](dd/tests.stdout) at de23e7984 replayed the oriented wires on both panels twice with every oracle check passing. On AE the nine-sum graph used 297 point-add calls for 33 accepted points versus 330 for CX. Yet extension multiplications increased from 27,708 to 28,566 on accepts and from 133,980 to 150,810 on rejects. The total including setup and generation was 213,294 versus 195,606. On the original panel the corresponding increases were 16,536 to 17,072 and 89,320 to 100,540 with totals 125,076 and 136,832. Holding each panel's class averages fixed, no acceptance mixture reverses the multiplication loss to CX. [pcc:unverified]

On AE each rejection costs 51 more multiplications, exactly three extra affine Frobenius calls at 17 each (two powering loops of six multiplications each plus five in the curve check). Each acceptance costs 26 more on average, so the extra shifts consume the savings from the addition. This comparison depends on explicit seventh powering and the chosen point checks. It leaves other graphs and linear Frobenius evaluation open. [pcc:unverified]

Build the Five more additions report from reports with two passes of pdflatex on run-20261215T2225Z/tree.tex. The [integrated target](combined-dd/tests.stdout) and [isolated lint](lint-dd/command) share a source revision.

## DE. Two ten-shift keys have tree completions

[DE](de/tests.stdout) at bf531454a found 4,142 schedules for 626 comparisons meeting the ten-shift bound. They give 78 distinct keys. Two keys have tree completions, with explicit scalar witnesses. The search stopped at the first per successful key after 304,678,190 latest-pair tests in total. Each of the remaining 76 exhausted (176·175/2+176·99)·121 latest pairs. This excludes only the four-leaf case on those keys. The two positives resolve simultaneous attainability of the minimum admission counts and a five-addition tail. The cost of their additional shifts remains open. [pcc:unverified]

## DF. Preserving all inputs by keeping both components

The eleven extensions act by 56+11j on S and zero on K. These residues are units modulo 121. A unit is idempotent precisely when it equals one, giving j=6 alone. Set e=ρ+6T=π³ρ on H, using πρ=ρ+2T and πT=T. Thus e projects onto ⟨S⟩ along K and 1−e onto K along ⟨S⟩. They are orthogonal idempotents and sum to the identity. A relation Y=nX holds if and only if both projected relations hold with that same n, by linearity and addition. The split keeps both values even when Tr(X) is nonzero. In that case eX lies outside R, so the construction does not retract all H to the prime field. [pcc:unverified]

[DF](df/tests.stdout) at 8c573e1ea checked all eleven lifts by quadratic division and primary actions, and both output coordinates for every input. Rotating the cached seven-addition word three times then subtracting and verifying recomposition used 306,210 extension multiplications on AE including setup and panel, versus 855,582 for the leading-bit scalar. On the original fixture the totals were 184,904 and 519,208. The intended cofactor control coincides with the scalar because 16,341,293 is already one modulo 121. There is only one distinct baseline here. The counts include recomposition, exclude integer coefficient selection and do not measure a discrete-log algorithm. [pcc:unverified]

## DG. Scheduling after ten shifts

[DG](dg/tests.stdout) at ea0f87097 expanded each DE program into oriented wires using every available source representation independently. For the first key there are 16 ten-shift assignments and 4,509,428 tail schedules. The best adds seven shifts and gives lift 10. The second has 11 assignments and 4,026,275 schedules. The best adds nine shifts and gives lift 8. Both comparisons are exactly the eleven-term trace. These are minima within the specified graphs and source convention of DC. [pcc:unverified]

## DH. The ordering changes with the translation

[DH](dh/tests.stdout) at 6e2a7e03a repeated both point panels with identical outputs and costs. On AE both new schedules tie CX at 133,980 rejection multiplications. For 33 admissions the seventeen-shift graph uses 26,883 versus 27,708 for CX and 28,005 for nineteen shifts. Totals with setup and fixture are 194,781, 195,606 and 195,903. Thus the first graph saves 25 per acceptance on average. Against direct cached evaluation it saves 177 per rejection but spends (26,883−19,062)/33=237 more per acceptance. With these averages fixed its break-even fraction is 177/414=59/138. [pcc:unverified]

On the original fixture the three totals are 125,711, 125,076 and 126,445. Rejections again tie at 89,320, but the first graph costs 635 more for the 22 acceptances than CX. Thus CX retains its earlier threshold there. Admission frequency alone cannot predict the ranking if the conditional input distribution also changes. Neither comparison includes log recovery. [pcc:unverified]

Build the Full split and admission report from reports with two passes of pdflatex on run-20261215T2235Z/split.tex. The [integrated target](combined-dh/tests.stdout) and [isolated lint](lint-dh/command) share a source revision.

## DI. One exceptional order reverses the ranking

[DI](di/tests.stdout) at 7c40a7df9 verified a generator by testing its order and all prime removals. For each divisor d of the group order the points of order d generate the same subgroup. Multiplication by a unit modulo d takes one generator to another, commutes with addition and Frobenius and preserves equality, opposition, identity and rationality. Equal affine abscissas mean equality or opposition. Thus the branch sequence determining the counters is constant at fixed order. The check replayed a generator and its double for all twelve orders and exactly reconstructed all counters on both panels. [pcc:unverified]

Rejections cost 406 multiplications on both CX and the seventeen-shift graph. On admitted points with nonzero K component the latter saves exactly 25, regardless of order. At the identity both cost zero. Order eleven alone reverses the ranking, with 821 versus 730. The ten nonzero rational points cost an extra 910, offset by 275 saved on the eleven translated admits, giving the observed excess 635. Weighting by totients gives acceptance totals 146,434,325,844 versus 150,928,180,234 across H. Both have rejection total 729,802,145,380. These are exact evaluation sums under the specified formulas, excluding setup and input construction. [pcc:unverified]

## DJ. Two conjugates cannot match the split addition count

On a generator of H Frobenius acts by λ=1973379585 modulo N=1977296453 using its two primary actions. To realize t=e or 1−e by aπⁱ+bπʲ multiply by λ⁻ⁱ and solve for a given b. Centering a modulo N minimizes its absolute value. Once |b| reaches the incumbent weight no smaller weight remains. [DJ](dj/tests.stdout) at 51343902c checked all 55 pairs for each output and verified witnesses separately on both primary parts. [pcc:unverified]

The least weight for e is 1310 at 922π³+388π⁶. For 1−e it is 5555 at −1798π⁸−3757π⁹. A signed addition doubles the largest available coefficient weight at most, so the respective bounds are eleven and thirteen additions. The printed joint bound of twelve allows the original P for a final subtraction after computing either output from two conjugates. If every operation including the last must use only those two starting values and their generated sums, the second component alone forces thirteen. Signs and the choice of the initial shifts are free in both statements. DF needs eight additions before verification because it shifts intermediate sums. No lower bound here permits unrestricted shifts of sums. [pcc:unverified]

## DK. A rational prefix removes the exceptional loss

A validated affine input lies in R exactly when both coordinates have zero coefficients in positions one through ten. Since it then belongs to D and projects to itself, it can be returned directly. The identity also returns immediately. [DK](dk/tests.stdout) at 03316e166 checked all orders and reconstructed both prefixed panels. After prefixing all four methods, the seventeen-shift graph never spends more extension multiplications than CX. On the original fixture the totals are 117,501 versus 117,776. On AE neither total changes. [pcc:unverified]

The fixed prefix adds 242 infinity tests and 4,820 coefficient comparisons on the original fixture, or 363 and 7,260 on AE. In particular it adds work without a field saving on AE. Among nonrational inputs the seventeen-shift graph saves 177 multiplications for each rejection versus direct cached evaluation and spends 237 more per admission across all orders. Thus the threshold 59/138 holds on that subpopulation independently of its order mixture. [pcc:unverified]

## DL. Two stronger split controls

[DL](dl/tests.stdout) at d265cff3e compared both DJ witnesses with DF. Form conjugates in increasing order and retain the earlier one. Use a leading joint binary column, precomputing the pair sum only if a column uses both inputs. For the negative witness keep the unsigned sum to recover the first component by adding P and negate once to output the other. All methods verify recomposition. [pcc:unverified]

| Both outputs including setup, fixture and check | Original | AE |
|---|---:|---:|
| Scalar | 519,208 | 855,582 |
| Other component first | 343,083 | 585,687 |
| Primary component first | 287,536 | 459,006 |
| Rotated word | 184,904 | 306,210 |

Both two-conjugate controls improve on the scalar and lose to the rotated word. DJ minimizes coefficient weight. It does not minimize joint binary cost or select the fastest implementation. These are extension multiplication counts on a mathematical fixture. [pcc:unverified]

Build the Order classes report from reports with two passes of pdflatex on run-20261215T2246Z/orders.tex. The [integrated target](combined-dl/tests.stdout) and [isolated lint](lint-dl/command) share a source revision.

## DM. Eight additions are necessary and sufficient for the split

A word for e on H also gives the rational retraction on D, so CQ excludes six additions. A five-addition word for 1−e would give e by one more subtraction. Hence if six suffice for 1−e then every addition matters and CQ's reassociation applies. Normalize as in CQ but retain primary residues modulo 121. For the last addition the primary residue must vanish. The complement scalar must lie in the signed Frobenius orbit of one, a necessary and sufficient condition up to free signs and rotations. [pcc:unverified]

[DM](dm/tests.stdout) at a0539b78a checked 834,888,384 prefixes. For each final operand the mask lists exactly the signed shifts giving primary zero by successive multiplication by 23 modulo 121. The low sixteen bits of each signed power on K flag candidates, followed by exact equality against all powers with both signs. No hit survived. To return both components, different nonzero maps with different kernels cannot be signed shifts of each other. Each therefore requires a distinct output position. Neither can appear before addition seven, so both require at least eight. DF attains eight before recomposition, with signs and shifts free. [pcc:unverified]

## DN. Charge the Frobenius matrix in the polynomial basis

The seventh-power map is F₇-linear and sends Xⁱ to (X⁷)ⁱ. Build columns zero and one directly and the remaining nine by multiplication. [DN](dn/tests.stdout) at 6279c2921 checked each column against powering and tested the eleventh iterate on each basis element. All coordinate oracles and prior multiplication counts matched. Replace each coordinate power by 121 products and accumulations. This saves 6·141−121=725 of each per coordinate. Setup costs 9·141=1269 of each, so one affine point shift already amortizes it. Modular reductions, control costs and memory are outside the model. [pcc:unverified]

On AE the seventeen-shift method goes from 27,656,335 base products and 27,741,530 accumulations to 22,059,154 and 22,144,349 including setup. The rotated split goes from 43,508,107 and 43,616,369 to 36,679,876 and 36,788,138. The matrix improves every tested method using shifts on both panels. The scalar split uses no shifts and should skip matrix setup, as represented by its warm row. Neither panel reverses the CX versus seventeen-shift ranking in this model. [pcc:unverified]

## DO. Twelve shifts for a seven-sum primary output

[DO](do/tests.stdout) at 5bb931767 recovered all eighteen CR words and enumerated all 11⁷ rotation assignments per word. For initial lift j and final rotation r the lift becomes j+2r modulo eleven. Charge the least forward residue taking this to six after storing the final value, in addition to CT's cached offsets. Every winning cyclic expansion matched the rotated input formula and passed the quadratic division check. [pcc:unverified]

Only word 16 in zero-based sorted order attains twelve shifts, with forty assignments. Its first five sums are unchanged. Its oriented sixth and seventh sums are Y=πX₅+X₄ and Z=πY−X₅. By expansion Z=π²X₅+πX₄−X₅, the negative of the old seventh sum. Three more shifts of Z give e. This saves the shift of X₄ and one shift of X₅ at the expense of one shift of Y. It also avoids negating the output. The minimum is for the sample only. [pcc:unverified]

## DP. Use the norm for inverses

For a nonzero denominator x let vⱼ be the product of its first j Frobenius conjugates. Then v₂=xπx, v₄=v₂π²v₂, v₅=xπv₄ and v₁₀=v₅π⁵v₅. For t=πv₁₀ the norm n=xt is fixed by π and nonzero. The inverse of x is n⁵t since n⁶=1 in the base field. This uses ten linear applications, five extension products, three base products and one scaling. Against fifty extension products for the prior binary powering, this saves 45·141−10·121−3−11=5121 base products and 5135 accumulations per inversion with the matrix already available. [pcc:unverified]

[DP](dp/tests.stdout) at 9b06aa976 verified 242 field examples and all coordinate oracles, retaining the slope and curve checks. Both sides charge the matrix including the scalar control, and apply the same inversion method to fixture construction. On AE the seventeen-shift graph fell to 10,864,648 products and 10,919,239 accumulations and the rotated split to 17,066,446 and 17,121,088. The primary-pair control used 25,730,785 and 25,807,612. Both arithmetic counts decreased in every row, with no change to the method ordering within either task and panel. The scalar powering baseline can save 1269 of each by skipping unused setup. [pcc:unverified]

## DQ. Use the reassociated word for both outputs

[DQ](dq/tests.stdout) at 4608cbc5d evaluated DO's Z for direct admission and π³Z for splitting. Modes 0, 1 and 2 are binary powering, DN and DP respectively. For every nonidentity order the reassociated version reduces the recorded multiplication cost for both tasks in all three modes. At order eleven the direct powering count drops from 467 to 314. At order 23 it drops from 525 to 509. Other nonidentity orders save seventeen. On AE the DP split costs 16,710,739 base products and 16,769,341 accumulations, including setup and reconstruction. The direct method consumes 13,322,059 and 13,366,981. [pcc:unverified]

Among nonrational admissions let h be the fraction of order 23. For a positive saving s per rejection and penalty p per admission for testing first versus direct, direct wins above an admission fraction s/(s+p). The table gives s and p separately for each metric. The seventeen-shift schedule still wins for sufficiently rejection-heavy panels. Do not add these columns without specifying arithmetic prices. [pcc:unverified]

| Mode | Extension products (s,p) | Base products (s,p) | Accumulations (s,p) |
|---|---|---|---|
| 0 | 160, 254−h | 22780, 36045−141h | 22802, 36166−141h |
| 1 | 172, 158−h | 24230, 24445−141h | 24252, 24566−141h |
| 2 | 37, 68−h | 8867, 14203−141h | 8847, 14296−141h |

Build the Eight additions report from reports with two passes of pdflatex on run-20261215T2259Z/norm.tex. The [integrated target](combined-dq/tests.stdout) and [isolated lint](lint-dq/command) share a source revision.

## DR. A direct control beats the unrestricted polarized paths

Write Fₖ(W,Q)=(ρW,ρW+kTQ) for the unrestricted action. On ⟨S⟩, ρ acts by 56 and T by eleven. Both kill K. Thus the kernel is K×D and the image consists of primary pairs differing by a rational point, of order 1331. The map reflects a common scalar relation on a subgroup precisely when that subgroup intersects the kernel trivially. Equivalently for arbitrary inputs a passing output relation puts the input discrepancy in K×D. [pcc:unverified]

[DR](dr/tests.stdout) at 4240f21ba reproduced the ten CA paths on all four input pairs under both field models. In order the arms are literal, composed, primary scalar after U, quotient plus trace, DQ plus trace, and DQ plus rotation difference. The last uses (πʳ−1)ρ=2rT and chooses the shorter direction with sign correction. Totals include identical fixture construction within each mode, and nine extra setup products in the matrix mode. [pcc:unverified]

On all ten paths the DQ plus trace control had the smallest aggregate base product count of the six. In mode 2 its four-input totals ranged from 936,280 to 969,766. The rotation difference used 974,666 to 986,303, literal execution 2,582,441 to 3,226,462 and the product 2,231,788 to 2,695,777. These counts cover evaluation of the induced finite-group actions and exclude construction of the geometric maps. [pcc:unverified]

## DS. Exact signed addition counts for all trace multiples

[Five additions](ds/tests.stdout) at 24608d69c give only T up to sign, confirmed on S and by quadratic division on all 1,530 comparisons. The minimum ten shifts follows from CW. A shorter nonzero trace multiple would contradict CV. For each class missing at five, all six operations must be used. The CQ reassociation therefore applies. [Six additions](ds6/tests.stdout) at b1e487299 gave only T, 2T and 3T up to sign among 834,888,384 prefixes, checking cancellation on K and the residue on the order-121 factor. Counts for ±T here need not enumerate all redundant graphs. [pcc:unverified]

For 3T start with P and successively add the current value to its shifts by 1,2,3,4. Call the result V. Return (V+π²P)+π⁵V. The expanded cyclic coefficients are all three. The 2T and 4T witnesses double T once and twice. Finally −2·3T=5T since T lands in the order-eleven group. This gives exact minima 5,6,6,7,7 in order of absolute multipliers one through five, allowing arbitrary signed shifts of intermediate sums. [pcc:unverified]

## DT. The intermediate coordinates decide which quotient survives

Write A with rows (a,b),(c,d), invertible modulo eleven. Let s=a+b, t=c+d and u=56. On the order-121 square FₗAFₖ sends (x,y) to (z,z+11ltx) with z=u²sx+11bky modulo 121. This follows by multiplication using 11u=11 and 11²=0 modulo 121. Only s needs its higher digit. If s is a unit, z ranges over all residues and determines x modulo eleven. The image is cyclic of order 121. With A the identity the second input disappears completely. The kernel on H² in this example is K×H. [pcc:unverified]

If s=11w then b and t are units by the determinant condition sd−bt. Dividing both outputs by eleven gives rows (w,bk) and (w+lt,bk) modulo eleven, with determinant −bklt nonzero. Thus the image is R² and the kernel is D². Taking A(x,y)=(y−x,x) gives (kTQ,kTQ+lTW). Both traces are recoverable, so a common scalar relation is preserved and reflected on the quotient by D². On H² the kernel remains essential, including all rational inputs. [pcc:unverified]

[DT](dt/tests.stdout) at 94122ba93 covered 14,520,000 products by ranging over all invertible residue matrices, the additional digit of s and both nonzero multipliers. Of 13,200 residue matrices, 1,100 give the rational square. For unit s all 110·11² choices of s,bk,lt occur since d can avoid the single bad determinant. Otherwise all 11·10² choices occur. These give 14,410 distinct products, matching enumeration. All 2,928,200 primary inputs with multiplier and bridge choices in the two named examples matched the kernel and image predictions. [pcc:unverified]

## DU. Polarized intermediate maps on the mixed Jacobian

[DU](du/tests.stdout) at 8f5588717 used the complete norm shells of BG. There are no mixed similitudes with first row sum zero modulo eleven for multipliers one through three. At multiplier four exactly four of sixteen qualify, all separable. One has rows (−2−2π,4) and (5+π,2+2π). Separability follows from the constant term of the determinant being nonzero modulo seven, since dπ=0. Through multiplier ten no first row sum vanishes modulo 121. The stricter condition is open above that range for general multipliers. [pcc:unverified]

For purely cubic intermediate paths, the current form and the image of (1,1) modulo 121 suffice to determine every next state. Retaining one representative at each exact depth preserves reachability, since both tests depend only on the terminal form and first coordinate. The first depths are four for vanishing modulo eleven and five modulo 121. Recomposing the selected words gave multipliers 81 and 243 and verified the mixed Gram identity. The five-step word has residues (49,72,103,60) in row order. It has s=0 modulo 121, b=6 and t=9 modulo eleven. Taking k=2 and l=5 therefore gives (TQ,TQ+TW) exactly. [pcc:unverified]

## DV. Thirty polarized transitions recover both traces

Compose the twelve CA steps at k=2, the five DU steps and the thirteen CA steps at l=5 in that order. Each CA block also includes U on both inputs. The two scalar applications are separate from the thirty counted transitions. The intermediate residues and DT give the output (TQ,TQ+TW). Subtraction returns TW. This preserves and reflects relations on H²/D². The full input has kernel D². [pcc:unverified]

[DV](dv/tests.stdout) at a62f29dbd406 covers every trace pair on each of two panels. The baseline uses W=iS+T₀ and Q=jS+2T₀ with i,j from zero through ten and T₀ of order B. The second adds 11S and 22S respectively. Both added points have zero trace. Each method returned 121 distinct answers per panel and recovered both traces. All methods use DP and include matrix setup, fixture and the final subtraction check. Literal means the induced matrix action of every step in mixed coordinates. The counts exclude construction and evaluation of curve correspondences in divisor coordinates. [pcc:unverified]

| Coefficient products | Baseline | Translated |
|---|---:|---:|
| Literal steps | 129,976,668 | 131,477,600 |
| Three matrix products applied separately | 128,005,628 | 132,377,465 |
| DQ plus trace around the middle matrix | 30,571,447 | 31,355,569 |
| Two direct traces and a sum | 8,195,893 | 8,267,701 |

The direct control dominates on both panels. Precomposing each block reverses its ranking relative to literal steps under translation. The geometric construction establishes realizability but gives no measured solver advantage. [pcc:unverified]

Build the Two transfers report from reports with two passes of pdflatex on run-20261215T2314Z/bridge.tex. The [integrated target](combined-dv/tests.stdout) and [isolated lint](lint-dv/command) share a source revision.

## DW. A smaller polarized intermediate matrix

For the exact target the first output forces s=0 modulo 121 and bk=1 modulo eleven. The difference forces tl=1 modulo eleven. These imply the residue matrix is invertible since its determinant reduces to −bt. Each outer block contributes multiplier 11·N(U)·3ⁿ with n at least eleven. Factoring out (11·N(U))²·3²² leaves score h·3^(n(k)+n(l)−22). DV has score 729, so no h above 729 can improve or tie it. [pcc:unverified]

[DW](dw/tests.stdout) at GitHub 1c743bfcae15 checked 42,188,204 column pairs after the row-sum and unit filters. Completing the norm square as in BG covers each shell. The off-diagonal product and a second full matrix multiplication verify the polarized identity. There are 8,668 eligible matrices through 729, including 7,060 separable ones. The first multiplier is twelve and the minimum score is 36 in both cases. One minimizer has integral rows (2,−2) and (3,3) with k=5 and l=2. Its determinant is twelve, s=0, bk=−10 and tl=12. Thus both required products equal one modulo eleven. This result keeps the prescribed outer family and bases. [pcc:unverified]

## DX. One polarized matrix realizes the trace pair

Let C have rows (0,1),(1,1). On H the kernel of the order action is exactly the ideal (π¹¹−1). Indeed H is cyclic of order N by DI. The scalar action homomorphism from O to Z/N is onto by the integers, and π¹¹−1 lies in the kernel with norm N, so the two indices coincide. Subtract TC from any desired matrix and test one input axis at a time. Every entry of the difference is divisible by (π¹¹−1)=(π−1)T. Conversely every matrix TM with M=C modulo π−1 works. [pcc:unverified]

Factoring out T divides the polarization multiplier by N(T)=11B, where B=16,341,293. The remaining multiplier is integral because the two diagonal entries of the mixed Gram matrix are coprime. The differential of T is one in characteristic seven. Thus separability of the full matrix is equivalent to that of M. Each DV or DW outer block contributes an entire factor N(T) before counting its cubic steps. The single-matrix objective allows unrestricted mixed similitudes. [pcc:unverified]

[DX](dx/tests.stdout) at GitHub 580239e2d7f9 tested 383,340 pairs after both column residue filters. Through residual multiplier 729 there are 85 qualifying matrices including 67 separable ones. The minima are 21 overall and 67 for separability. A first matrix has rows (1−π,π) and (10+2π,π). A separable winner has rows (−12+π,−16−5π) and (−15−6π,6−5π). Both the full and residual Gram identities and the two component actions were checked. The minimum full multipliers are therefore 21N(T) and 67N(T), versus 36·3²²·N(T)² for DW. On a polarized surface the geometric degrees are the squares of these multipliers. [pcc:unverified]

## DY. Independent reconstruction through multiplier 67

Instead of joining the two shells, take the first column (a,c) by the completion 2H=N(a)+N(2c+conj(2+π)a). For fixed determinant Δ and first-column inner-product row (f,g), the equations fb+gd=(2+π)h and ad−bc=Δ determine b,d uniquely since fa+gc=3h. Test exact divisibility by 3h and the full Gram identity. Norm Δ=h² gives a finite shell independent of the second-column search. [pcc:unverified]

[DY](dy/tests.stdout) at 5a32d9f6d reconstructed 10,904 mixed matrices through h=67 and recovered the three displayed witnesses, the minima 21 and 67, and the two scores 36. In absolute terms the direct multipliers are 3,774,838,683 and 12,043,532,941. The constrained two-block multiplier is 36,502,979,024,838,667,730,985,070,596. The printed big integers refer to multipliers before squaring for degrees. [pcc:unverified]

## DZ. Evaluation costs at the geometric minima

[DZ](dz/tests.stdout) at a44e7b492 covers all 121 trace pairs in each DV panel. The two-block minimum takes 118,596,062 and 120,177,562 base products literally or 116,431,363 and 120,058,871 with blocks composed. The full direct matrices for h=21 and 67 take respectively 68,414,341 and 77,798,496 on the first panel. Extracting both traces first lowers these to 10,624,143 and 19,056,893. Direct traces and addition repeat DV exactly at 8,195,893 and 8,267,701 including setup and verification. Every residual acts by C on rational pairs, so reducing its coefficients there recovers that same control. No evaluation advantage follows from the geometric minima. [pcc:unverified]

Build the Direct polarized minima report from reports with two passes of pdflatex on run-20261215T2332Z/direct.tex. The [integrated target](combined-dz/tests.stdout) and [isolated lint](lint-dz/command) share a source revision.

## EA. Factor order changes the intermediate surface

[EA](ea/tests.stdout) at df3863ea4 found one eligible residual at 21 and one at 67. The only proper integral multiplier factors of 21 are three and seven. Applying three first gives eight signed pairs through the product and none through the mixed surface. Applying seven first gives four through the mixed surface and none through the product. Every pair gives the same integral matrix. Counts include changes of intermediate basis. The 21 map is inseparable and 67 is prime, excluding proper polarized factorizations of the separable minimum in these forms. These restrictions concern the residual after extracting T. [pcc:unverified]

## EB. Five cubic transitions suffice

[EB](eb/tests.stdout) at cfb270e44 found transition indices 16,4,16,1,36 in transitions_at(3). Their product has rows (21+12π,−16+6π) and (−48−6π,−27−16π), determinant −243 and multiplier 243. Reduction gives exactly C. It suffices to keep the current form and matrix modulo π−1 since every continuation acts by left multiplication there. [pcc:unverified]

Independently, both Gram determinants are one, so each step determinant has norm nine. Three is inert since the order polynomial reduces to X²+1 modulo three. Dividing by three leaves a unit, necessarily ±1 by the norm form. To reach determinant −1 modulo eleven, the signed power of three must have positive exponent divisible by five, as the unsigned cycle is 3,9,5,4,1. The identity fails the prescribed residue. Thus length five is minimal. [pcc:unverified]

## EC. Least separable residual chain

For a cut with product M=LR let k be the smaller multiplier. When R is smaller the only possible L is M times the polarized adjoint of R divided by k. When L is smaller use its adjoint on the left. Integrality is tested entrywise in the order basis. The search includes equal multipliers once by choosing R. Compressing longer chains at any internal cut yields exactly this case since multipliers multiply and each side has multiplier greater than one. [pcc:unverified]

[EC](ec/tests.stdout) at f3e3bbceb tested 184 divisions and found 153 through both forms. One product through the split form applies 51 then 3. One through the mixed form applies 3 then 51. The test checks both differential determinants and reconstructs M. EA excludes any proper chain at 67 and DX excludes smaller separable maps. The conclusion assumes all intermediate forms are among the two tested and the trace has already been extracted. [pcc:unverified]

## ED. Reconstruct the separable minimum without division

[ED](ed/tests.stdout) at a7f66ced0 extended DY to 56,464 matrices through 153. The only eligible separable composite level is 153 and the unique matrix there is M+11I for M the 21 witness. Direct joins recover EA and give 24 signed pairs at 153. Starting with 3 or 17 gives four each through the mixed form. Starting with 9 or 51 gives eight each through the split form. Every other cut count is zero. [pcc:unverified]

## EE. Fewer steps can still cost more

[EE](ee/tests.stdout) at ce466dabd replayed both EC chains after extracting traces. On the first panel the split route takes 18,528,433 base products and the mixed route 22,887,663. Their integral compositions coincide and cost 13,589,523 each. The five cubic steps take 18,970,723 literally and 23,175,733 composed. All six cost more than 8,195,893 for direct traces and addition. Every count increases by 71,808 on the translated panel, leaving both orderings unchanged. These are costs for specific representatives only. [pcc:unverified]

## EF. A whole family of commuting residuals

Write M for the 21 witness. Its adjoint is I−M, so M²=M−21I. Over the fraction field a commuting matrix is αI+βM since the first coordinate vector and its image are a basis. If the matrix is integral, βπ and β(10+2π) are integral. Thus 10β and 7β are integral using the conjugate of π, which gives integral β by Bézout and then integral α. [pcc:unverified]

Multiplying by the adjoint gives coefficient conj(α)β−conj(β)α on M. It vanishes precisely when α/β is rational for β nonzero, and the required residue excludes β zero. Write the ratio as a/b in lowest terms with b positive. Then α=γa and β=γb for γ in the order by Bézout. Reduction forces 11 to divide a and the residue of γ times b to equal one. Conversely these conditions suffice, giving multiplier N(γ)Q for Q=a²+ab+21b² and determinant γ²Q. Separability requires the constant coefficient of γ and Q both nonzero modulo seven. [pcc:unverified]

Completing the square gives 4Q=(2a+b)²+83b². Up to 729 this forces b≤5 and |2a+b|≤54, hence a can only be −22,−11,0,11,22. For pure translations M+11tI the multiplier is 121t²+11t+21, vanishing modulo seven precisely for t=0 or 5 modulo seven. [pcc:unverified]

[EF](ef/tests.stdout) at 10a9d9c81 matched all seven commuting residuals among 85. Five are the primitive integer translations with t from −2 to 2. Three are separable at multipliers 131,153,527. The other two commuting residuals are πM and (2−π)M. The residual C on rational pairs has exact order ten, as the ten successive powers show. The full map (TM)² kills H² since T maps to rational points and acts there by eleven. A chain preserving the quotient must account for where the trace occurs. [pcc:unverified]

Build the Residual chains report from reports with two passes of pdflatex on run-20261215T2347Z/factors.tex. The [integrated target](combined-ef/tests.stdout) and [isolated lint](lint-ef/command) share a source revision.

## EG. Full input retention before extracting traces

On cyclic H the order acts by π=1,973,379,585 modulo N. Evaluate the four entries to obtain an ordinary matrix A. The kernel size on H² equals the cokernel size by finiteness. The latter is the index of the lattice generated by both columns together with N times the standard basis, hence the gcd of det A, N times each entry and N². Independently, C is invertible modulo eleven so A is invertible modulo 121. At 23 and 710491 the contribution is the prime raised to the nullity. [pcc:unverified]

[EG](eg/tests.stdout) at 8008a9471 matched both methods on all 85 residuals. Of 79 bijections, 63 are separable and 16 inseparable. The remaining six, at multipliers 230,483,483,529,690,690, each have kernel size 23. Four are separable. Restoring T yields kernel size (11B)² throughout. Any word in the 79 bijections is reversible on H² and a word containing any of the six others cannot be. For a relation row v on inputs, vA⁻¹ is the corresponding row on outputs. Keeping v unchanged would need a separate invariance argument. [pcc:unverified]

Coprimality of h and N suffices by the polarized adjoint. It characterizes these 85 instances only. At a split prime a factor can vanish on the conjugate component while preserving the component of H. [pcc:unverified]

## EH. Reversible lifts of all ten powers

[EH](eh/tests.stdout) at 2b278a38c tested 1,287,920 mixed matrices. For exponents one through ten the minimum reversible multipliers are 21,111,78,131,56,131,78,111,21,1. Requiring separability raises the first and ninth to 67 and the fifth to 87. Every displayed minimum lies within the exhaustive bound. Literal powers of M have multipliers 21ⁿ. The integer matrix C itself has determinant −1 and preserves H² without a polarization requirement. Both controls were checked at every exponent. They need only agree with the minima on rational pairs. [pcc:unverified]

The symmetry follows by replacing A with (−1)ⁿ adj(A), where adj denotes the ordinary adjugate. This has residue C to power −n, the same determinant and the same multiplier since it is the polarized adjoint times det(A)/h of norm one. Applying the correspondence twice restores A. The round trip scales by (−1)ⁿ det(A), which need not act as one on H. [pcc:unverified]

## EI. The first noncoprime bijection

Suppose a prime p divides h and N. Modulo the chosen factor of p the matrix is invertible. The identity A*GA=hG then implies that the conjugate transpose vanishes there since det G=1. Equivalently every entry vanishes at the conjugate root. Up to 924 only p=11 or 23 can occur. For these primes take g=−4−π or 1+2π respectively. Each has norm p and vanishes at the conjugate root alone, so the ideal it generates is exactly that evaluation kernel by index. Thus A=gR with R integral of multiplier h/p. [pcc:unverified]

[EI](ei/tests.stdout) at 5c29c375d compares this reduced determinant search with completed shells at every multiple of either prime through 924. The unique match is 2(−4−π)M at 924. Its determinant acts by 332,212,649 on H. This is an inseparable bijection on the finite square. There is no separable example within the bound. [pcc:unverified]

## EJ. A nontrivial minimum pair always leaves a scalar

[EJ](ej/tests.stdout) at a446f1928 reproduced all minima by joining completed shells. Each minimum has one witness. For powers one to five the signed adjugate returns the scalars −21,111,78,−131,56 respectively. Requiring separability changes −21 to 67 and 56 to −87. Inverse exponents give the same values. None occur among the 22 signed Frobenius actions. Only the identity control returns exactly. [pcc:unverified]

For a mixed similitude P of multiplier h the two completions bound every entry norm by 9h. If P acts as identity on H² then P−I has entries divisible by α=π¹¹−1. Every nonzero entry therefore has norm at least N. Thus 3√h+1 below √N forces equality P=I, excluding a proper return at all tested minimum products. [pcc:unverified]

## EK. A sharper scalar constraint for exact returns

Let P act as identity on H² and have multiplier L. Write α=π¹¹−1. Then P=I modulo α, and the polarized adjoint satisfies P†P=LI, so P†=LI modulo α. Applying the adjoint gives P=LI modulo conj(α), since the Gram matrix and its inverse are integral. These two ideals are coprime by the index check. Their product is (N), so the off-diagonal entries and the diagonal difference vanish modulo N. Each has complex absolute value at most 6√L by the column bounds in EJ. Thus **36L<N² forces P to be scalar**. [pcc:unverified]

For scalar P the entry is 1+αz. If L≤2,000,000,000 then |z|≤(√L+1)/√N, whose square is below two. Thus z is zero or a unit ±1. [EK](ek/tests.stdout) at 7ddf3db72 independently checked the columns of (P−I)/α. A column whose standard vector has mixed squared length d has squared length at most d(√L+1)²/N by the triangle inequality, strictly below d+1 for d=2,3. This gives 13 and 5 candidate columns. Among proper returns only (2−π¹¹)I at 1,977,266,165 and π¹¹I at 1,977,326,743 survive. The first is separable and wins both minima. This is a bound on a polarized presentation. Doing nothing still realizes identity at multiplier one. [pcc:unverified]

## EL. Least integral polarized inverse of a fixed forward map

Fix an EH minimum A at multiplier h. Its determinant is ±h in each case, checked directly. If BA=λI then B=λ adj(A)/det(A). Conversely entrywise divisibility is sufficient, and the resulting multiplier of B is N(λ)/h. For identity on H² write λ=1+αz. [EL](el/tests.stdout) at a4147a1aa enumerated N(z)≤4h² and checked both products, both primary actions, the Gram identity and differential. Each winning total L=N(λ) satisfies L<(2h−1)²N. Outside the shell |λ|≥√N |z|−1 exceeds this winning radius. Since 36L<N², EK rules out any cheaper nonscalar return. [pcc:unverified]

For exponents 1 to 5 the least return multipliers are 49,338,331,035, 21,144,575,259, 66,746,376,762, 165,247,711,865 and 24,186,531,208. Choosing the separable forward minima changes the first to 124,982,786,709 and the fifth to 13,477,423,605. All five returns for those separable forward minima are separable. The inverse exponents give the same costs. This optimizes the geometric return for fixed A. The finite group inverse and the direct integer lift have no such presentation requirement. [pcc:unverified]

Build the Exact returns report from reports with two passes of pdflatex on run-20261216T0004Z/return.tex. The [integrated target](combined-el/tests.stdout) and [isolated lint](lint-el/command) share a source revision.

## EM. Primitive determinants in the joint problem

For variable forward A with residue C and exact return B the EL example gives L≤21·49,338,331,035. By EK every competitor within the bound has BA=λI with λ=1+αz. Thus |z|≤(√L+1)/√N. The order is principal by the earlier Minkowski argument. Remove the common entry ideal to write A=γA₀ with A₀ primitive. The latter has integral multiplier u by the coprime diagonals argument of DX. Its determinant d has norm u². [pcc:unverified]

Now B=λ adj(A₀)/(γd). The adjugate entries generate the unit ideal, so B is integral precisely when γd divides λ. This also proves the converse construction. For each scalar enumerate u by square divisibility of N(λ), enumerate the determinant shell and require actual division in the order. The primitive projective condition is A₀ equal to a nonzero scalar times C modulo π−1. Exact residue is restored by checking γ. [pcc:unverified]

[EM](em/tests.stdout) at 1b7ed8252 gives 2,842 scalar and signed determinant combinations through L=1,036,104,951,735. For u=1 both unit determinants occur for each scalar, so 1,516 such combinations give 758 possible scalars including one. The maximum candidate u is 16,807. These conditions alone do not ensure a compatible matrix. [pcc:unverified]

## EN. Joint exact optimum

[EN](en/tests.stdout) at 10ce65190 reconstructs the second column by DY from a first column generated using the other norm completion. The entry ideal must have index one. To factor r=λ/d enumerate nonzero γ of norm at most √N(r) and include the complementary divisor for every exact division. Each pair is checked on both sides. Sorting λ by norm permits stopping at the first strict increase after a solution. [pcc:unverified]

The search covered 228 distinct primitive multiplier and determinant combinations and 96 content trials. Eight distinct forward and return pairs attain the EL bound of 1,036,104,951,735. None is separable in both directions. Minimizing the larger multiplier among those ties gives 13,965 forward and 74,192,979 back, compared with 21 and 49,338,331,035 for EL. This does not establish the least possible maximum without fixing the total. [pcc:unverified]

## EO. Independent reconstruction from the second column

[EO](eo/tests.stdout) at 8ddc25c9e enumerated z in the coordinate disk of squared radius 525. Since 526N exceeds (√L+1)² for the EL bound this covers every possibility. For each norm the test scans every integer up to its square root for square divisibility. It retains the determinant norm routine of EM but reverses the column order, so the target inner product is u times the conjugate of 2+π and the determinant changes sign. The second column uses the completion 2H. The content divisors are recovered directly in coordinates. All 2,842 determinant candidates and eight optimal pairs were recovered. Up to swapping the multiplier order the forward values are 21,147,1995,13965. [pcc:unverified]

## EP. Coordinate costs of exact returns

[EP](ep/tests.stdout) at 86a15f6f0 tests all 121 quotient pairs twice using the DV translations. Arm zero sends (W,Q) to (Q,W+Q) and recovers by subtraction. Odd arms follow EO in increasing forward multiplier order. Each following even arm evaluates the same two finite-group actions by centered integer representatives at the full Frobenius eigenvalue. The intermediate points match exactly between those arms. All arms recover the inputs, trace the intermediate points, test the prescribed result and verify the subtraction. Counts include fixtures, linear setup, norm inversion and verification. They exclude offline map selection and scalar reduction, and do not measure wall time. [pcc:unverified]

On panel one, forward multipliers 1,995 and 519,350,853 tie for least polarized cost at 84,740,079 base products versus 140,206,479 for their scalar representations. The most balanced pair takes 97,808,684. Every polarized arm beats its corresponding scalar expansion but the integer control takes only 8,691,942. The latter is free to change intermediate points while preserving the rational action and exact return. Translating the inputs adds 71,808 to every count. These results compare specific presentations of these finite maps, with no solver inference. [pcc:unverified]

## EQ. Requiring separability changes the winner

A scalar λI has invertible differential exactly when the constant coefficient of λ is nonzero modulo seven. Since the differential of a composition is a product of square matrices, this condition is equivalent to both maps having invertible differential. [EQ](eq/tests.stdout) at d7a704e3b uses the larger EL upper bound for the separable forward lift and excludes only scalars that fail this test. It gives two pairs at L=2,525,004,763,200. A balanced winner has multipliers 11,280 and 223,847,940 with primitive multiplier 60. Both differentials were also checked on the witnesses. [pcc:unverified]

## ER. Separability verified in reverse

[ER](er/tests.stdout) at 19cad137c retained 5,734 signed determinant candidates through the EQ optimum after the differential test. The reversed reconstruction recovered both pairs. They exchange multiplier order. Both preserve the chosen input group, have the required rational action and return exactly. [pcc:unverified]

## ES. Entry norms and exact intermediate points

Any representative of x on H has form x+αz. For its norm to improve or tie N(x), the triangle inequality forces N(z)≤4N(x)/N. Enumerate this disk and break ties lexicographically. The transformed matrices need only represent the finite actions. Their integral polarization is not assumed. [pcc:unverified]

[ES](es/tests.stdout) at c9c7857da reproduces EP with the eight EO pairs then the two ER pairs. Odd arms are literal and even arms use least norms. Exact intermediate points and returns matched on each panel. The last EO pair improves from 86,386,768 to 73,680,195 on panel one. For forward multiplier 1,995 or 519,350,853, reducing one entry worsens the count from 84,740,079 to 85,477,453. Neither separable pair changes. The integer control still takes only 8,691,942. The second panel adds 71,808 throughout. These are finite action comparisons only. [pcc:unverified]

The workspace interrupted the initial ES compilation before any result. The [partial capture](es-interrupted/guards) records the inputs. The same script passed after a fresh hash check.

Build the Joint optimization report from reports with two passes of pdflatex on run-20261216T0025Z/joint.tex. The [integrated target](combined-es/tests.stdout) and [isolated lint](lint-es/command) share a source revision.

## ET. Full linear relations distinguish three classes

Two bijections A,B on H² give identical annihilating rows on every output pair precisely when AB⁻¹ is scalar by a unit modulo N. Sufficiency follows from cancellation. For necessity use surjectivity of B. Testing the two coordinate axes with a generator forces the off-diagonals to vanish, and testing the diagonal with row (1,−1) forces equal diagonal entries. Invertibility forces a unit. This concerns equality of the entire relation set for every input. A particular pair can have additional coincidences. [pcc:unverified]

[ET](et/tests.stdout) at 0a90bbf8e compares all entry minors with the scalar test using A adj(B). For an invertible B its entries generate the unit ideal modulo N by the determinant formula. Thus zero minors imply proportionality by taking a linear combination of B entries equal to one. The eight unrestricted winners reduce up to sign to M of multiplier 21. The two separable winners reduce up to sign to P with rows (7+4π,2+2π),(−5−2π,2+2π) of multiplier 60. These are distinct classes and the integer C is a third. All ten original winners and the control induce C on rational pairs. [pcc:unverified]

## EU. The scalar left after recovering all relations

M has the required residue. P reduces to 4C, so 3P is an integral normalization since 12=1 modulo eleven. The signed adjugate returns −21I for M and 540I for 3P. These scalars are units on H and one modulo eleven. Thus every relation and both traces are recovered even without recovering the input points. Multiplying by a unit preserves every relation in both directions. This does not require knowing any point coefficient. [pcc:unverified]

To evaluate M on (x,y), let z=x+π(y−x). Its other output is z+3(3x+πx). Since tr M=1 the signed adjugate is M−I. [EU](eu/tests.stdout) at 7d8e95067 compares literal with fused formulas, verifying every intermediate point. All arms include the common independent −21 oracle, trace extraction and subtraction. On panel one the integer reference takes 13,570,420 products, literal relation recovery 20,492,346 and fused recovery 20,425,433. Multiplication of both outputs by the inverse 1,883,139,479 adds 38,148,396 to either route. The translated panel adds 71,808. The inverse uses an unsigned binary implementation, with no optimality claim. [pcc:unverified]

## EV. Rigidity for a prescribed relation class

Let A be in the full relation class of a primitive mixed similitude X of multiplier u. If A has multiplier h, then Q=A adj(X) has multiplier hu and acts by a unit scalar s on H². Modulo α the polarized adjoint Q† equals hu/s times I. Conjugating shows Q is scalar modulo conj(α), though its two residues need not agree. As in EK the off-diagonal entries and diagonal difference are divisible by N. If 36hu<N² this forces Q scalar, so A is proportional to X over the fraction field. Since the entries of X generate the unit ideal, the scalar belongs to the order. This does not require h to be coprime to N. [pcc:unverified]

[EV](ev/tests.stdout) at effc3259f agrees with an independent enumeration through h=540, finding three representatives in the M class and two in the P class with residue C. The minima are M at 21 and (2+π)P at 300, since 2+π has norm five and residue three. Every order multiple of M is inseparable. Hence a separable mixed representative of that same full relation class would require h at least 5,171,562,517,257,119. For P the threshold for leaving its order multiples is 1,810,046,881,039,992. These bounds apply within the integral mixed similitude model. [pcc:unverified]

## EW. Least product for returning every relation

Write J(A)=−adj(A) for the signed ordinary adjugate. This involution preserves the multiplier and acts on invertible finite matrices as inversion up to a unit. It exchanges residues C and C⁻¹ since det C=−1. For a forward lift A and a return B, the product BA preserves all relation rows on every pair precisely when it acts by a unit scalar. Hence J(B) must belong to A’s full relation class and have residue C. Conversely any two such forward lifts A and J(B) give a valid loop. Each multiplier is therefore separately bounded below by EV. [pcc:unverified]

[EW](ew/tests.stdout) at 7b530f899 recovered the two minima from completed shells. Both are unique, so the least products are 441 and 90,000. The returns leave the scalars −21 and −180+60π respectively, acting on H by 1,977,296,432 and 1,742,284,193. Neither is a signed Frobenius power. Both fix rational points and preserve every relation on H². [pcc:unverified]

## EX. Centering beats least norm in this correction

[EX](ex/tests.stdout) at 2e89b3e7c repeats EU's oracle, layout and setup. The unsigned inverse, centered −94,156,974 and least norm −58,751−13,606π represent the same action. Applying them after the fused return costs 58,573,829, 52,910,787 and 57,952,857 products on panel one. Moving them to the intermediate pair before the return gives the same counts. Each second panel adds 71,808. The direct integer comparison remains at 13,570,420 with the common oracle. These are three scalar implementations only. [pcc:unverified]

## EY. Descent of the trace kernel to the prime field

Let W be the Weil restriction of E from F_(7^11) to F7 and A the kernel of its trace to E. Over an algebraic closure this trace is addition on eleven copies of E. Projection to ten coordinates identifies the kernel with E¹⁰, proving connectedness. Thus A(F7)=D=R⊕K of order 179,754,223. The rational map of groups induced by the cyclic shift minus identity has kernel R and image D by counting. On K it is an automorphism, giving an explicit prime-field transfer to A without losing any K relations. On H it loses R. [pcc:unverified]

In the augmentation basis eᵢ−e₁₀, Frobenius acts by an eleven-cycle or its inverse tensored with elliptic Frobenius. Equivalently the roots are πζʲ and conj(π)ζʲ for a primitive eleventh root ζ and j from 1 to 10. [EY](ey/tests.stdout) at 3ed0a107f checked the degree-twenty characteristic polynomial by Newton identities on this tensor action and by dividing X²²−30291 X¹¹+7¹¹ by X²+3X+7. At one it gives 11B. [pcc:unverified]

The unique quadratic subfield of the eleventh cyclotomic field is Q(√−11), distinct from Q(√−19). Thus the two Galois actions are independent. No two listed roots coincide across the factors because π/conj(π) would then be an eleventh root in a quadratic field and hence one. The twenty roots form one orbit, proving irreducibility. A proper nonzero abelian subvariety defined over F7 would give a proper rational Frobenius factor via its Tate module. Therefore A is simple over F7, though it splits geometrically. [pcc:unverified]

Any F7 homomorphism from W or A nonzero on K restricts to a nonzero homomorphism on A. The reduced identity component of its kernel is trivial by simplicity, forcing image dimension ten on A. The shift difference achieves this bound. The conclusion concerns algebraic group homomorphisms from these sources. It leaves arbitrary finite group maps and other polarizations open. [pcc:unverified]

## EZ. Two natural principal quotients

Restrict the principal product polarization from W to A. Over the algebraic closure the basis eᵢ−e₁₀ gives matrix I+J, where J has all entries one. Its inverse is I−J/11. A point killed by I+J has all coordinates equal to the negative of their sum, hence is diagonal eleven-torsion, including the eleventh coordinate. The polarization has degree 121. Since eleven is prime to the characteristic, its kernel is an étale symplectic plane over F11. Each line is maximal isotropic. By the polarization descent criterion, quotienting by such a line gives a principal polarization with the stated pullback. A Frobenius-stable line gives a quotient and polarization over F7. [pcc:unverified]

Frobenius acts on the diagonal plane by the elliptic polynomial X²+3X+7, with distinct roots 1 and 7 modulo eleven. [EZ](ez/tests.stdout) at 96c74ab15 checks the twelve lines covering 120 nonzero vectors. Exactly the two eigenlines are stable. The 1-line kills R on rational points. The 7-line has no nonzero fixed point, giving a bijection on rational points since isogenous varieties have the same count. Both preserve K since its order is coprime to eleven. [pcc:unverified]

Every coordinate permutation preserves the restricted polarization and fixes the diagonal plane pointwise. EZ verifies this on the ten adjacent transpositions. Thus all permutations descend geometrically to both quotients as polarized automorphisms. Faithfulness follows because an automorphism acting trivially after the isogeny differs from identity by a homomorphism from a connected variety into a finite étale group, hence by zero. Only the cyclic shift is needed as a prime-field symmetry here. [pcc:unverified]

## FA. A geometric obstruction to a genus-ten Jacobian

In the geometric permutation group label the eleven factors by F11. The permutations s(i)=i+1 and t(i)=3i have orders eleven and five with tst⁻¹=s³. [FA](fa/tests.stdout) at 8c115d40d checks this group of order 55 on the augmentation lattice. If either EZ polarized variety were a Jacobian of a smooth curve, strong Torelli would realize each polarized automorphism on its curve up to the central sign. The odd-order subgroup maps trivially to the possible quotient of order two, so it acts faithfully on the curve, also in the hyperelliptic case. [pcc:unverified]

The action of s is tame in characteristic seven. If the quotient has genus g and s has r fixed points then 18=11(2g−2)+10r. Thus g=0 and r=4. The normalizer element t descends to the projective line and has order five there, because the deck group is precisely the order-eleven group. It preserves the four distinct branch points. Every orbit has size one or five, forcing four fixed points, impossible for a nonidentity projective linear transformation. This excludes both natural principal polarizations geometrically. The argument alone does not exclude unrelated principal polarizations. [pcc:unverified]

## FB. Frobenius alone obstructs the four fixed points

Suppose a principally polarized tenfold over F7 admits a rational polarized automorphism of order eleven. If it is geometrically a smooth Jacobian then strong Torelli gives an order-eleven curve automorphism s over the algebraic closure, as in FA. The seventh-power twist of the Jacobian is identified with it by the descent datum. Strong Torelli realizes this identification by a curve isomorphism up to central sign. Because the polarized automorphism is rational, the identification conjugates the twist of s to s, with the sign cancelling in conjugation. Faithfulness of the curve action gives this statement on the curve itself. No descent of a chosen curve model is required. [pcc:unverified]

At each of the four tame fixed points the derivative is a nontrivial eleventh root. Indeed averaging a uniformizer over the cyclic group would give an invariant uniformizer if the derivative were one, forcing trivial action on the completed local ring. The multiset of four derivatives must be stable under seventh powers by the twist isomorphism. Seven has order ten modulo eleven. [FB](fb/tests.stdout) at 0c06471dd enumerates all 715 multisets, none stable. This contradiction only uses the rational cyclic symmetry. [pcc:unverified]

On A, rational endomorphisms commute since the degree-twenty irreducible Frobenius polynomial gives a commutative centralizer on a Tate module and the endomorphism action is faithful. This persists under rational isogeny. The transported shift σ preserves the transported rational polarization in the isogeny category. Any other F7 polarization differs by composing with an invertible rational endomorphism, which commutes with σ. Hence σ preserves every such polarization. Where σ is an integral endomorphism it is an automorphism since σ¹¹=1. FB therefore excludes geometric smooth Jacobians for every F7 principal polarization on these targets, including A and both EZ quotients. [pcc:unverified]

## FC. Only one prime can obstruct integrality of the shift

Write F=πσ and V=conj(π)σ⁻¹ in the geometric product coordinates on A, choosing the orientation of σ accordingly. Since conj(π)¹⁰=−19183−1947π and σ¹¹=1, we have 19183σ=−V¹⁰−1947F. The prime 19183 differs from the characteristic. The identity transports through every F7 isogeny. It puts 19183 times the transported shift in the integral endomorphism ring of every target. [pcc:unverified]

The order generated by F,V has integer basis 1,F through F¹⁰,V through V⁹. Indeed FV=7 reduces mixed powers. Divide the EY polynomial identity by F¹⁰, pairing reciprocal terms, to express V¹⁰ as −F¹⁰ plus a combination of lower powers of F,V with integer coefficients. The span is now closed under both multiplications, including F¹¹ by multiplying the same identity by F. It has rank twenty by irreducibility. The coefficient of F¹⁰ in 19183σ is one, so this is the least denominator. [pcc:unverified]

[FC](fc/tests.stdout) at 3ac0a1572 independently embeds these twenty generators in the basis σʲ,πσʲ for j from zero through nine. The relation 1+σ+⋯+σ¹⁰=0 holds on the trace kernel. Fraction-free determinants compare the original lattice volume with the gcd of full minors after adjoining σ. Their ratio is 19183. Trial division verified primality. [pcc:unverified]

For an isogeny f from A of degree d the endomorphism d f⁻¹ is integral because the kernel is killed by d. Thus d times the transported shift is integral as well. When d is prime to 19183, Bézout gives integrality and FB applies to every F7 principal polarization on the target. Membership in the rational endomorphism algebra alone cannot replace this argument. Divisibility of d by 19183 is a necessary condition for a smooth Jacobian here, with no sufficiency claim. [pcc:unverified]

Build the Prime-field descent report from reports with two passes of pdflatex on run-20261216T0049Z/descent.tex. The [integrated target](combined-fc/tests.stdout) and [isolated lint](lint-fc/command) share a source revision.

## FD. The exceptional degree is attained

At ℓ=19183, X²+3X+7 is irreducible, so the elliptic torsion is a two-dimensional space with Frobenius in companion form. Tensor with the augmentation module from EY. In the quadratic field z=π/conj(π) has order eleven. The eigenvalues are πzʲ and conj(π)zʲ for nonzero exponents. The independent linear root check and the actual matrix kernel agree in [FD](fd/tests.stdout) at 745be4b9f. There is one rational eigenvalue 16258 with two-dimensional eigenspace. All 19,184 lines are defined over F7 as subgroup schemes. Their generators need not be rational points. [pcc:unverified]

None of these lines is shift-stable. Indeed ℓ=−1 modulo eleven and the shift on the augmentation space has no eigenvalue one. FD also checked every line explicitly. For the quotient f by a line the transported shift is integral precisely when σ preserves the kernel, by the quotient property and the equality fσ=(fσf⁻¹)f. Thus 19183 is the least degree losing this integral symmetry. All the quotients preserve A(F7) by coprimality and equality of point counts. No principal polarization follows from this calculation. [pcc:unverified]

## FE. No stable maximal isotropic subgroup for the scalar polarization

Transport A[ℓ] to the EZ quotient retaining all rational points by the degree-eleven isogeny. Its alternating pairing in augmentation coordinates is the tensor of I+J with the elliptic pairing, up to a common unit. [FE](fe/tests.stdout) at 20e8c0747 computes the rational blocks indexed by F+7/F, checks their direct sum and nondegenerate orthogonality, and verifies F scales the pairing by seven while σ preserves it. [pcc:unverified]

Every rational subgroup splits across these blocks since F is invertible and polynomial projectors in F+7/F separate the six distinct trace values. The real eigenvalue block has dimension two and isotropic capacity one. Four irreducible quadratic blocks of dimension four contribute at most two each. The remaining irreducible block at trace −3 is two-dimensional with no stable line. It contributes zero. Thus a stable isotropic space has dimension at most nine, below the ten required for a principal quotient of the scalar multiple ℓ of this polarization. The obstruction does not address nonscalar polarizations. [pcc:unverified]

## FF. Looking for a different polarization at ℓ

Work first on the EZ quotient with kernel the 7-line. The ring generated by the elliptic π and the cyclic shift acts there because both preserve that line. The shift preserves the original polarization and π has adjoint conj(π) by the elliptic pairing. These identities descend since pullback is the restricted product polarization. Consequently the real subfield has self-adjoint action. Write ζ for the abstract shift in Q(π,ζ). Use the ten real elements ζⁱ+ζ⁻ⁱ and πζⁱ+conj(π)ζ⁻ⁱ for i=1 through 5. They are independent since one may use exponents 1 through 10 as a cyclotomic basis over Q(π). Convolution reduces to these coordinates by subtracting the constant coefficient times the cyclotomic relation. [pcc:unverified]

The traces of the two groups of five elements are −2 and 3 respectively. To certify a candidate β compare the trace form Tr(βxy) with Tr(xy) on this basis. The determinant ratio is the field norm of β and positivity of all leading minors certifies positivity in all ten real embeddings by the real embedding isomorphism. Floating point reduction and short vector enumeration only generate proposals. A positive multiplier of norm ℓ² would yield a polarization of degree ℓ⁴, supported on four torsion dimensions if the two targeted places have valuation exactly one. [pcc:unverified]

[FF](ff/tests.stdout) at 59f2a5c67 found β with coefficients (−15,−15,−13,−13,−19,0,−1,0,2,−2) at trace 10230 after 146,547 proposals. All ten leading minors of the weighted trace form are positive and its determinant ratio is 19183². The evaluation test vanishes precisely at the two places over this trace. The searches at 5486,13051,12527 reached their caps without a witness. They do not exclude alternatives. [pcc:unverified]

## FG. A principal quotient with no integral transported shift

Write X for the EZ principal quotient retaining all rational points and λ₀ for its principal polarization. The operator β is integral on X since the defining kernel is stable under π and σ. The self-adjoint totally positive endomorphism criterion gives a polarization λ₀β over F7. Independently, [FG](fg/tests.stdout) at b26f0a751 constructs its geometric pullback on the augmentation module of ten elliptic factors. The rational trace metric of the original Hermitian matrix is (I+J) tensored with the matrix of rows (2,−3),(−3,14) in the basis 1,π. Multiplication by β gives a symmetric positive-definite matrix with determinant ratio ℓ⁴ by exact elimination. This ratio is the norm of the elliptic determinant and thus the isogeny degree of β. The rank check gives nullity four on ℓ-torsion. As the initial quotient degree is eleven, this calculation transports unchanged at ℓ. The whole polarization kernel is therefore killed by ℓ. [pcc:unverified]

On this kernel F satisfies the irreducible quadratic X²−10230X+7. Thus it is a two-dimensional space over L=F_(ℓ²), using F to act by a root. The two L-lines on which σ acts by 1365+1461F and 17818+1279F span the kernel. FG checks the equations and both dimensions. For the polarization pairing, the adjoint of F is 7/F, hence conjugation on L. The adjoint of σ is its inverse. Both displayed scalars have norm one because their eleventh powers are one and ℓ=−1 modulo eleven. Therefore the distinct lines are orthogonal. In detail, moving the action across the pairing gives zero pairing with the difference of the two inverse scalars on the other line. That difference is invertible. Both restrictions are nondegenerate. [pcc:unverified]

In arbitrary L-bases on these two planes the two alternating forms equal c₁ and c₂ times the same coordinate area form over Fℓ, with both constants nonzero. A rational maximal isotropic subgroup must be an L-line. Neither axis works. A graph of multiplication by w works exactly when c₁+c₂ Norm(w)=0, since multiplication has determinant Norm(w). Every nonzero norm fiber has ℓ+1 elements by cyclicity. FG checked the norm-one count separately. Thus there are 19,184 rational kernels and none is σ-stable. This counts subgroups, without asserting that the resulting varieties are distinct up to isomorphism. [pcc:unverified]

Polarization descent gives principal quotients of degree ℓ²=367,987,489 from X. Each is bijective on rational points by coprimality. None admits the transported shift as an integral endomorphism. This removes the FB obstruction in its stated form. It provides no proof that any of these principal polarizations is a smooth Jacobian. [pcc:unverified]

## FH. Parity makes the exceptional degree sharp

Let D₀=Q(π,ζ), L₀ its maximal real subfield and X the EZ principal quotient with polarization λ₀. The ring of integers of D₀ is Z[π,ζ] by coprime discriminants. It acts integrally on X. Frobenius generates D₀ by EY and its Tate-module centralizer has dimension twenty. Thus the rational endomorphism algebra over F7 equals D₀ and the integral ring equals its maximal order. The Rosati involution is complex conjugation as in FF. For any F7 isogeny f from X of degree d to a principally polarized target, the pullback relative to λ₀ is a totally positive integer b in L₀. Its degree is d², the square of its real field norm, since the Tate module has rank one over the CM algebra. Hence Norm(b)=d. [pcc:unverified]

The CM extension D₀/L₀ is unramified at all finite places. Only 11 and 19 ramify over Q. Their inertia groups lie in separate factors of the Galois group of order 2 times 10, so neither contains simultaneous conjugation. At ℓ the Frobenius element is simultaneous conjugation, since ℓ=−1 modulo eleven and ℓ is inert in Q(π). Thus ℓ splits completely in L₀ and every prime above it is inert in D₀. At seven the quadratic factor splits, so no prime over seven is inert in the CM extension. [pcc:unverified]

Away from ℓ the order generated by F,V contains the full local integer ring, by FC and π=(−13629−F¹¹)/19183. The kernel of f is stable under F,V by functoriality. At an inert real prime away from ℓ with residue field of size q, its primary part is therefore a module over the unramified quadratic integer ring. Its size is an even power of q. The kernel of b at this prime has size q to the power twice the valuation of b by the rank-one Tate lattice. The kernel of f has half this exponent because it is maximal isotropic in the pullback polarization, and different real primes are orthogonal by self-adjoint idempotents. Thus each such valuation is even. Global Artin reciprocity on the totally positive principal ideal (b) gives even total inert valuation, forcing the exponent of ℓ in d to be even. [pcc:unverified]

Here is an independent elementary check. At 19 the cyclotomic order has residue degree ten because 19 has order ten modulo eleven. Hence the 19-part of the kernel has size a power of 19¹⁰. In L₀ there is one prime above 19 with ramification two and residue degree five. Consequently the valuation of b there is even. Dividing b by a suitable power of the integer 19 gives an integral element prime to 19. Its rational norm is a square modulo 19 since the ten conjugates pair under inertia. For p other than 19 and ℓ that is nonsquare modulo 19, quadratic reciprocity makes p inert in Q(π), including the supplementary rule at two. Such p occurs to even exponent in d by stability under the quadratic integer ring. Since ℓ is nonsquare modulo 19 its exponent is even too. For d=ℓ the norm alone already contradicts the square condition. [pcc:unverified]

[FH](fh/tests.stdout) at 887ced76c checks the inertia images, the order at 19, the residue 12 modulo 19 and the quadratic criterion on 167 test primes. Thus the FD line quotients of X cannot have an F7 principal polarization. The smallest degree from X to a principally polarized target losing the shift is exactly 19183², attained by FG. For source A the same parity follows by precomposing with an isogeny X to A of degree a power of eleven. The construction from A includes the initial degree-eleven step. [pcc:unverified]

## FI. Explicit planes with the actual pairing

Use the alternating form G from FE on the integral ℓ-adic lattice. Coordinates x modulo ℓ represent x/ℓ in the rational lattice modulo its integral lattice. On the kernel of β the polarization commutator pairing is given up to common unit by G(βx/ℓ,y) modulo ℓ. Indeed the pulled-back rational alternating form on x/ℓ,y/ℓ is G(βx,y)/ℓ² modulo integers at ℓ. The numerator is divisible by ℓ, and changing x by ℓz contributes G(z,βy), zero modulo ℓ by self-adjointness. The second lift is independent by integrality. The companion basis lifts over the quadratic unramified order because the elliptic polynomial stays irreducible. [pcc:unverified]

[FI](fi/tests.stdout) at 02c3e602b checks both lift changes on all coordinate directions, alternating symmetry, orthogonality, the Frobenius multiplier and shift invariance. In bases x,Fx and y,Fy on the FG components the restricted forms have coefficients 8117 and 8485. Thus the required norm is 13946, with one solution w=3744 in the prime subfield. The printed vectors v=x+3744y and Fv give an explicit kernel in augmentation coordinates. Pairing σv with them gives 18980 and 3045. The program checks rank two, Frobenius stability, isotropy and nonzero obstruction for every one of the 19,184 solutions using the actual form. [pcc:unverified]

Build the Principal quotients report from reports with two passes of pdflatex on run-20261216T0110Z/planes.tex. The [integrated target](combined-fi/tests.stdout) and [isolated lint](lint-fi/command) share a source revision.

## FJ. Rational polarized isomorphisms

Write f and g for two quotient maps from X and let u be a rational polarized isomorphism of targets. Then h=g⁻¹uf belongs to D₀ and preserves λ₀β. Thus h conj(h)=1. Only ℓ can occur in its denominator since the quotient degrees are powers of ℓ. Every prime of D₀ over ℓ is fixed by conjugation, so the norm identity forces its valuation to vanish there too. Consequently h is an algebraic integer with all complex absolute values one. By Kronecker it is a root of unity. [pcc:unverified]

The roots in D₀ are exactly the signed powers of ζ. Indeed D₀ lies in the cyclotomic field of odd conductor 209, whose roots have order dividing 418. A primitive nineteenth root would require degree 18 dividing 20. All remaining orders divide 22. Conversely every signed shift preserves λ₀β. Hence a rational polarized isomorphism exists precisely when the kernels lie in the same shift orbit. No nonidentity shift fixes a graph, so each rational polarized automorphism group consists of the two signs. [pcc:unverified]

[FJ](fj/tests.stdout) at f6050b228 lists the graph orbits by multiplying w by the ratio of the shift eigenvalues, 14799+18598F. There are exactly 1,744 orbits of size eleven. [pcc:unverified]

## FK. Geometric factors and maps from the elliptic curve

All geometric homomorphisms between the targets are defined over the degree-eleven extension. Indeed F¹¹ acts there by the same central elliptic π¹¹ on every factor under the given rational isogenies. Geometrically the endomorphism algebra is a matrix algebra over Q(π) since E is ordinary. Thus every geometric homomorphism intertwines these eleventh powers, which is the Frobenius descent criterion. The canonical decomposition of a principally polarized variety into indecomposable polarized factors is permuted by Galois. The projectors have orbits of size one or eleven. There are at most ten factors. Every projector is therefore rational, so simplicity over F7 forces a single factor. This proves geometric indecomposability as a polarized product, allowing the known unpolarized geometric isogeny to a power. [pcc:unverified]

[FK](fk/tests.stdout) at 30f191445 checks that each graph L together with πL spans dimension four. If f:X→B is the quotient and j:E→B is geometric, let g=ℓ f⁻¹j. This map to X is integral since the quotient kernel is killed by ℓ. Then g(E[ℓ]) is contained in L and is π-stable because every geometric map from E to X intertwines the elliptic CM action. The intersection of L and πL is zero, hence g kills E[ℓ] and factors through multiplication by ℓ. It follows that j factors uniquely through f. Thus Hom(E,B) is identified with Hom(E,X) equipped with the form from λ₀β, identical across these targets. This controls the lattice of elliptic maps without producing a curve. [pcc:unverified]

## FL. Geometric isomorphisms and branch cycles

By FK the eleventh power of Frobenius fixes every geometric homomorphism between the targets. The finite group of geometric polarized automorphisms thus has size congruent to two modulo eleven, since only the two signs are fixed over F7. For two geometrically isomorphic polarized targets the isomorphism set has this same cardinality. As its Frobenius orbits have sizes one and eleven it must have a fixed isomorphism. Hence all 1,744 rational classes remain distinct geometrically. [pcc:unverified]

If one target were a geometric hyperelliptic Jacobian, strong Torelli applied to its seventh-power twist would induce a permutation of the 22 branch points. On two-torsion the sign disappears. The two-torsion is the even-subset space modulo the full set, so multiplying its characteristic polynomial by (X+1)² must give the product of Xᵏ+1 for the cycle lengths k. This holds even for even cycles with nonsemisimple permutation action. [pcc:unverified]

[FL](fl/tests.stdout) at 852689c16 found zero matches in all 1,002 partitions. Independently, modulo two the two elliptic roots have order three, and EY multiplies them by nontrivial roots of order eleven. Their products all have order 33, as also checked by division and gcd tests. A permutation on 22 letters cannot have an eigenvalue of order 33 since an individual cycle must contribute it. This excludes geometric hyperelliptic Jacobians throughout the isogeny class. [pcc:unverified]

## FM. What automorphisms could a curve have?

By FL a putative curve is nonhyperelliptic. Strong Torelli identifies its automorphism group with the polarized geometric automorphism group modulo signs. Frobenius acts on this quotient with order dividing eleven. Any fixed coset has two lifts, both fixed since the action has odd order. Thus only the identity is fixed by FJ. The group order is one modulo eleven. The number of Sylow subgroups for a given prime divides that order. At least one Sylow subgroup is therefore Frobenius-stable, and its order is also one modulo eleven. [pcc:unverified]

A tame Sylow subgroup has order at most 84(10−1)=756 by tame Riemann–Hurwitz. For a cyclic subgroup of prime order p, the same formula gives 18=p(2g−2)+(p−1)r. [FM](fm/tests.stdout) at 7dd919e46 leaves 2,3,5,19 as possible tame primes other than eleven. Of their powers up to 756 only 243 is one modulo eleven. Enumerating tame ramification indices dividing 243 gives no signature, since a positive normalized contribution would need to be 18/243. The enumeration sorts the branch indices and ranges over all quotient genera through ten. [pcc:unverified]

The curve would be ordinary because the Jacobian is geometrically isogenous to a power of an ordinary elliptic curve. For a nontrivial 7-group of order m, Deuring–Shafarevich gives 9/m equal to the quotient p-rank minus one plus the sum of 1−1/e over short orbits with stabilizer order e. Each summand is at least 6/7. If the quotient p-rank is zero at least two terms are needed. In all cases a positive value is at least 5/7. Thus m≤12 and no eligible power is one modulo eleven. Consequently any smooth curve model has trivial geometric automorphism group. This is conditional on existence. [pcc:unverified]

## FN. Only the two signs survive geometrically

This argument needs no curve. Let G be the finite polarized geometric automorphism group of any FI target. G embeds in GL₁₀(Q(π)) by the geometric isogeny to E¹⁰. The Frobenius action on G is conjugation by σ since the remaining elliptic scalar is central. It has order dividing eleven and fixed subgroup precisely the signs. Thus eleven does not divide the order of G, and as in FM there is a stable Sylow subgroup S for each prime divisor. [pcc:unverified]

Over characteristic zero the restriction of the ten-dimensional representation to the center of S splits over an algebraic closure into at most ten distinct characters. Conjugating by σ permutes these characters. Each is fixed by the orbit length bound. They separate center elements by faithfulness. Thus the center of S consists only of signs. This excludes all odd primes, since a nontrivial prime-power group has nontrivial center. [pcc:unverified]

Now G is a two-group with center precisely the signs. If G modulo its center is nontrivial, its center H is nontrivial too. Each element of H lifts to a matrix U whose conjugates under G are ±U. This yields a character of G on the line spanned by U. Distinct cosets yield distinct characters since the ratio of two lifts with the same character centralizes G and belongs to G. The eigenvectors for these distinct characters are independent in the 100-dimensional matrix algebra. Thus |H|≤100. But a fixed coset lifts to a fixed element as in FM, so |H| is one modulo eleven. [FN](fn/tests.stdout) at 01f528e19 checks that the smallest nontrivial power of two satisfying this is 1,024. This contradiction proves G consists exactly of the two signs. [pcc:unverified]

## FO. A relation-preserving prime-field quotient and dual

For each graph quotient f:X→B write f† for the adjoint using the two principal polarizations. The pullback formula gives f†f=β. Identify X(F7) with D via EZ. Since F=πσ is one on rational points, the shift acts there by π⁻¹. The order description of β therefore reduces on D by ζ=π¹⁰. The inverse is well defined because π¹¹=1 on H. [pcc:unverified]

[FO](fo/tests.stdout) at 06d522d71 reduced β to 115878−51279π and independently applied the geometric matrix to the ten conjugate coordinates of a generator of D. On the cyclic group of order 179,754,223 it acts by 67,722,959, with inverse 176,311,374 and order 710,490. On the factors of orders 11,23,710491 the scalars are 7,11,226314. In particular the composite preserves every linear relation and does not fix R pointwise. The quotient f already gives a bijection on rational points by coprimality. This identifies a rational action without evaluating any intermediate B coordinates. [pcc:unverified]

## FP. Least norm representatives on D

The order action on the cyclic group D is onto Z/(11B) by the integers. The trace T kills D and has norm 11B, giving its entire annihilator ideal by index. For each centered integer lift subtract a multiple of T by truncating the two basis coordinates of the fraction. Then apply the ES radius with T in place of α. Independently, for bound h solve x+λy equal to the intended scalar modulo 11B with 19y²≤4h and |2x−3y|≤√(4h−19y²). The permitted x range lies strictly within one modulus of zero for these bounds. [pcc:unverified]

[FP](fp/tests.stdout) at a8c0d1770 finds unique minima −7389−568π of norm 44,264,833 and −4822−1330π of norm 16,394,204 for the dual composite and its inverse. Their product minus one is (−1538−919π)T. Its action before subtracting one on all of H is 1,258,279,562, so the domain restriction is essential. [pcc:unverified]

## FQ. Coordinate replay on the elliptic source

[FQ](fq/tests.stdout) at de80cc0c6 uses two panels with complementary strides one and thirteen. In each, the 121 pairs of digits give points i(11S)+jg. Two further points generate the two prime factors of K. An additional S must fail trace admission. All arms produce identical forward points on the 123 accepted inputs, test uniqueness and recover every input. The DP counters include setup, fixture, admission and rejection. The recorded inverse columns isolate inverse arithmetic. The comparisons exclude offline parameter selection. [pcc:unverified]

On the first panel the centered integer pair costs 32,574,356 base products. The FO order expression with the FP inverse costs 25,650,266. Both FP minima together cost 23,744,442 including 8,988,781 for the inverse. The second panel costs 32,591,099, 25,667,009 and 23,761,185 respectively. These timings in field operations apply to the composite on elliptic coordinates alone. They do not measure evaluation at intermediate quotient points, an end-to-end reduction or a solver. [pcc:unverified]

## FR. A CM unit fixes the prime-field action

Changing f to f composed with a unit a of End(X) replaces β by βa conj(a). A real unit contributes a square modulo eleven, which cannot cancel the nonsquare seven. Let G be the quadratic Gauss sum of the eleventh roots of unity. Then G²=−11 and conjugation negates it. The element u=35(2π+3)+46G is imaginary and has inverse 35(2π+3)−46G since 11·46²−19·35²=1. Its relative norm on R is −1 since G evaluates to zero there and 2π+3 to five. [pcc:unverified]

Multiply u by the centered sum of five consecutive powers of σ, from −2 to 2. This real unit has inverse the centered sum of nine powers of σ⁵, since their product sums 45 consecutive powers and complete periods vanish. The extra norm factor is 25 on R. Thus 7 times the norm of a is one modulo eleven. [FR](fr/tests.stdout) at 27a7cf93b checks the integral inverses and gives adjusted action 65,369,734 with period 710,490, inverse 116,656,486 and lift −9043−1164π. This retains all relations on D and now fixes R pointwise. The unpolarized unit changes the pullback polarization. [pcc:unverified]

## FS. Principal polarization directly on the trace kernel

Let Sₙ be the centered sum of n consecutive shift powers for odd n. Set δ₀=−(σ−σ⁻¹)u S₃ S₅ S₇ using the imaginary FR unit u. Both imaginary factors change sign under conjugation, hence δ₀ is real. Every Sₙ used here is a unit because a centered sum in σⁿ of odd length k with kn=1 modulo eleven gives its inverse. The [first run](fs-failed/tests.stderr) at 9ec51b30e failed this identity because the routine overwrote repeated exponents for k above eleven. FR used only shorter lengths. The corrected implementation accumulates multiplicities. [pcc:unverified]

[FS](fs2/tests.stdout) at c029b0fe8 found precisely this choice, mask 23, among the 32 signed products tested. The trace form is positive definite with norm eleven. The program constructs q=11/δ₀ using (1−t)∑ j tʲ=−11 at t=σ⁻², summing from zero to ten. The kernel of δ₀ equals that of σ−1 since σ is a unit and 1+σ is a unit by the cyclotomic polynomial at −1. On the trace kernel it is the diagonal eleven-torsion, also the kernel of the restricted product polarization λ. [pcc:unverified]

Thus λ factors through δ₀, giving an integral morphism λₐ=λδ₀⁻¹. It is symmetric positive by self-adjointness and total positivity. Both λ and δ₀ have degree 121 so λₐ is principal. Independently the augmentation calculation divides (I+J)q entrywise by eleven, verifies multiplication back by δ₀, checks symmetry and positivity against the CM trace metric and gives determinant 19¹⁰ there, precisely the underlying trace metric determinant. The rational shift is still an automorphism of this polarization, so FB still excludes a smooth Jacobian on A itself. [pcc:unverified]

## FT. Sharpness from A and a second family

Use λₐβ directly on A. The induced form on its ℓ-primary kernel can be computed using λqβ, which is eleven times that polarization. This common unit does not affect isotropy. [FT](ft/tests.stdout) at ba51f56de obtains coefficients 17523 and 11118 with target norm 4745. One solution is w=10541. All 19,184 rational graph planes pass the same checks as FI. The pullback relative to λₐ is β, hence FO applies on D itself. This gives rational point retention and degree 367,987,489 from A, attaining the FH lower bound without a preliminary quotient. [pcc:unverified]

These principally polarized targets cannot be rationally isomorphic to any FI target. Otherwise the two degree-ℓ² quotient maps would transport the isomorphism to a rational quasi-isomorphism h:A→X preserving the two polarizations weighted by β. Both h and its inverse are integral away from ℓ. Compare with the EZ map j:A→X of degree eleven and write h=jt with t in the CM field. At ℓ, j is invertible on the Tate lattice and t conj(t)=1/δ₀ by the two pullbacks. Each prime over ℓ is fixed by conjugation and δ₀ is a unit there. Thus t and its inverse are units at every such prime. It follows that h and its inverse are integral everywhere by the lattice criterion for homomorphisms, giving an isomorphism A→X. [pcc:unverified]

Such an isomorphism would turn j into an endomorphism of A of degree eleven, hence a CM integer of absolute norm eleven. Its norm to Q(π) would have to be an associate of π−1 or its conjugate by splitting of eleven and the unit group. At the other prime over eleven this gives residue 5 or 6. Yet that prime is totally ramified of degree ten in the cyclotomic extension, so the norm of a local unit reduces to a tenth power, necessarily one. This is impossible. The residue check in FT verifies both alternatives. The same FJ and FL arguments apply within the new family and to cross-family geometric isomorphisms. Thus there are 3,488 distinct geometric polarized classes from the two sources. None is known here to be a smooth Jacobian. [pcc:unverified]

Build the Direct principal source report from reports with two passes of pdflatex on run-20261216T0138Z/source.tex. The [integrated target](combined-ft/tests.stdout) and [isolated lint](lint-ft/command) share a source revision.

## FU. The ideal class has order five

Let 𝔭 be the prime of D₀ over g=−4−π with residue π=7. Its tenth power is (g). If 𝔭ᵏ is principal, the relative norm of its generator to Q(π) is ±gᵏ. At the other prime over eleven total ramification requires this to reduce to one, as in FT. Since g reduces to six there, k is divisible by five. [pcc:unverified]

In N=Q(π,G), set t=5+2π and θ=g conj(t)+tG. The norm to Q(π) is −g by direct multiplication. Therefore θ generates the unique prime above g in N. The remaining extension of degree five is totally ramified there, giving (θ)=𝔭⁵. Independently θ conj(θ)=506−35(2π+3)G=−uG. [pcc:unverified]

[FU](fu/tests.stdout) at fd0bb0c6f checked both prime choices. Coprime discriminants give the full ring in the form (a+bG)/2 for a,b in the elliptic order congruent modulo two. For a solution of relative norm ±g, the product of the two complex absolute values over a fixed embedding is √11. The FR unit has relative norm one, with larger absolute value M between one and 306. Multiplication by an integral power balances the absolute values to at most √(M√11)<33 by rounding the log ratio to the nearest multiple of twice log M. Thus |a|≤66 and |b|≤20 suffice for existence. Two disk counts agree. For each prime, four of 920,069 parity-compatible pairs in the box solve the equation, all with negative sign. This count concerns the box only. [pcc:unverified]

## FV. The polarized period is also five

Set e=u S₃ S₅ S₇ S₉ and z=θe². [FV](fv/tests.stdout) at 7e99f4336 multiplies in the cyclotomic order and verifies z conj(z)=δ₀⁵. Since e is a unit, z generates 𝔭⁵. Its action on D is 168,333,059, a unit modulo the group order. The conjugate action vanishes modulo eleven. [pcc:unverified]

Let Yⱼ be A modulo its 𝔭ʲ-torsion, for j≥0. At eleven the Tate module is free of rank one over the completed CM order by the degree and faithful CM action. Thus the subgroup has size 11ʲ. It is isotropic for λₐδ₀ʲ since the Rosati involution exchanges the two primes and their idempotents, pairing each summand only with the other. Their product is the kernel since δ₀ differs from σ−1 by a unit. Descent gives a principal polarization with the stated pullback. Frobenius reduces to seven on every successive factor, so the quotient maps preserve the entire rational group by injectivity and equality of point counts. Y₁ recovers X. The map z identifies Y₅ with Y₀ as polarized varieties and carries the subsequent tower back five steps. [pcc:unverified]

FV transports the exceptional torsion from A, multiplying the FT operator by δ₀ at each step modulo ℓ² and checking the first update against eleven times the FI operator. For j from zero to five it checks all 19,184 graph planes each time. The norm targets in order are 4745, 13946, 11165, 1160, 18307 and 13362. The last is before applying the return identification. [pcc:unverified]

For i<j a rational polarized identification of exceptional targets would induce an isomorphism Yᵢ→Yⱼ by the FT argument, now comparing with the degree 11^(j−i) transition. The unit norm condition at ℓ uses δ₀^(i−j). Composing the transition with the inverse gives an endomorphism of Yᵢ generating 𝔭^(j−i), by its kernel and the local Tate description. The full CM order acts on every Yᵢ since the kernels are stable. FU excludes gaps one through four. FJ and FL apply unchanged because the shift action on the exceptional lines is unchanged and the eleventh power of Frobenius remains central. Thus five sources yield 8,720 distinct geometric polarized classes. This does not settle the existence of smooth curve models or the cost of quotient coordinates. [pcc:unverified]

## FW. A chain between exceptional targets

Use the FV basis transported from A through each source, before the identification at step five. The graph parameter w is multiplied under a CM map by its component value on the second line divided by its value on the first. [FW](fw/tests.stdout) at cedcc2723 computes these values by Horner evaluation at σ on each line and π=F/σ. The required norm changes by 13946/4745 each step, the inverse ratio of δ₀. Hence the natural transition alone does not send a graph to a permitted graph. [pcc:unverified]

For a global unit v the quotient v/conj(v) is a signed shift by FJ. Its two-line ratio therefore lies in the order-eleven group. Removing a suitable shift from v makes the component ratio invariant under residue conjugation, hence prime-field valued. FW searches products of S₃,S₅,S₇,S₉,u. Their ratios generate all 19,182 nonzero field elements. Choose c=S₃² S₇ S₉ giving ratio 12732, whose square equals the required norm change. At wraparound apply z as well. The test verifies bijections on all five sets of graphs. [pcc:unverified]

The corrected transition descends by the quotient universal property to a degree-eleven isogeny on exceptional targets. This does not require c to be an automorphism of an exceptional target. The isogeny preserves rational relations because the vertical graph quotients induce rational bijections and the top transition and unit also do. Using the source identifications, c acts by 33,478,319 before the return correction. These computations do not supply intermediate coordinates. [pcc:unverified]

## FX. One cycle on all polarized classes

[FX](fx/tests.stdout) at 7f7c7c654 computes the five-step ratio as 12732⁵ times the ratio of z, giving 14149+10122F. This has order 19,184, checked by powering and independently by deleting the resulting orbit from the first norm fibre. The five disjoint graph sets therefore form one cycle of length 95,920. Modulo shifts it has length 8,720, also exhausting the polarized classes. The first class return rotates the graph by σ⁴. [pcc:unverified]

With the D identifications the five-step action is 121,680,071 of order 710,490. The first exact graph return acts by 112,069,433 of order 32,295. At the first polarized return, composing with the inverse fourth shift gives 104,192,465 of order 355,245, fixing the sign convention by choosing the positive shift lift. Its eleventh power equals the graph return action. Both conventions give 3,097,736,400 transitions for simultaneous return with identity action under these choices. These are exact periods for the selected maps. No claim about minimum chain cost follows. [pcc:unverified]

## FY. Underlying varieties

At ℓ identify each target lattice with the source lattice enlarged by the graph divided by ℓ. Saturating under the maximal local CM order enlarges precisely the two exceptional components by a factor 1/ℓ, since the graph projects onto both and the order contains their idempotents. A rational isomorphism commutes with this action. Hence in the common coordinates it preserves the same saturated lattice, so its valuations at ℓ are zero. It therefore induces a source isomorphism, since the original source lattices are also equal there and outside ℓ the graph quotients are invertible locally. FU excludes different sources among the five. [pcc:unverified]

On one source, FW shows that unit ratios lie in the product of the shift group and prime-field scalars. Respecting a common norm target restricts scalars to the two signs. Both occur by FW surjectivity. This sign on the ratio differs from the global sign, which acts trivially on graphs. [FY](fy/tests.stdout) at 00a353907 verifies orbits of size 22 in all five families, giving 4,360 rational isomorphism classes after forgetting polarization. [pcc:unverified]

Geometrically each Yⱼ is E¹⁰. Indeed A is E¹⁰ by the augmentation coordinates. Each degree-eleven step kills a line stable under the elliptic order, hence a line in the ten-dimensional eigenspace at g. Elementary matrices over the elliptic order reduce onto generators of SL₁₀ over the residue field, so a geometric change of coordinates moves the line to one factor. Division by the corresponding principal elliptic prime on this factor gives E¹⁰ again, compatibly with the elliptic action. [pcc:unverified]

At ℓ the elliptic residue field has degree two. FY checks that the two graph vectors together with their elliptic π multiples have rank four for all 95,920 planes. Thus each ordered graph basis is independent over the elliptic residue field. Extend any two such bases and adjust a spare column for determinant one. The resulting change lifts by elementary matrices as above and identifies the quotients geometrically. The field-ratio check to a fixed base in FY is supplemental. The lifting proof only needs the rank check. This gives one geometric isomorphism class of underlying varieties, leaving the polarized distinctions intact. [pcc:unverified]

## FZ. Fixing the rational action along the full graph cycle

Map each of S₃,S₅,S₇,S₉,u,−1 to its two-line ratio and the three components of its action on D. The codomain is the product of the multiplicative groups modulo 19183, 11, 23 and 710491. [FZ](fz/tests.stdout) at 3bf94a8ee finds full image of order 2,998,296,219,600. For each maximal prime power q in the exponent N=2,271,436,530, raise to the power (N/q) times its inverse modulo q, meaning the inverse of N/q. This projects onto the corresponding primary subgroup. The test generates each image by closure and multiplies their orders. Coprime idempotents let the witnesses be combined independently. [pcc:unverified]

In generator order the exponents (435530370,1481371650,958451010,1748515890,0,0) give ratio 12732 and identity on D. The exponents (1495639585,1545119830,1412738316,514739241,0,0) give that ratio and the inverse of z on D. Both are rechecked directly. Use the first correction on the first four transitions and the second on the fifth, including z there. This preserves the FW graph cycle, now with identity rational action in the chosen coordinates. The exact graph returns after 95,920 transitions with identity action. Closing earlier by an inverse shift can still change that action. [pcc:unverified]

Taking ratio one also gives arbitrary invertible actions on D by rational automorphisms of each underlying exceptional target. Indeed the corresponding unit stabilizes its graph, as does the inverse. This does not assert polarization preservation. The quotient action on rational points is identified via the rational bijections of FW. These large exponents give existence without a practical evaluation bound. [pcc:unverified]

Build the Quotient cycle report from reports with two passes of pdflatex on run-20261216T0157Z/cycle.tex. The [integrated target](combined-fz/tests.stdout) and [isolated lint](lint-fz/command) share a source revision.

## GA. Mixed cyclotomic units

Choose a primitive nineteenth root ξ such that its sum over nonzero quadratic residue exponents equals π+1. The other sum is −π−2 by the quadratic Gauss sum identity. For i from one to four put s=σⁱ and vᵢ=s⁻¹⁰∏(1−ξʳs), over the nine residues. This belongs to D₀ by invariance. Complex conjugation gives −vᵢ because the residues sum to zero modulo nineteen and 20−9=11. Changing only ξ to its inverse gives a companion whose product with vᵢ is the centered sum of length nineteen in s. Since 19·7=133 is one modulo eleven, multiplying the companion by the centered sum of length seven in s¹⁹ gives an integral inverse. [pcc:unverified]

[GA](ga/tests.stdout) at 7c1af125f expands all 512 subsets, checks both identities in the order and verifies the actions and inverses in all four components. It independently evaluates each rational component by Horner substitution. The ordered list for GB consists of the first five FZ units followed by v₁ through v₄. No assertion of linear independence is needed. [pcc:unverified]

## GB. Smaller simultaneous corrections

[GB](gb/tests.stdout) at 862f2190a splits the signed box at four generators. It stores all 923,521 left products including any collisions, then probes the inverse products of 28,629,151 right words against each target. The global sign flips all three rational residues and preserves the graph ratio. Canonicalization picks the sign with residue at most five modulo eleven. This loses no solution, since all components are units and the index uses exact mixed radices. For each match the program checks the action by component powers, then independently multiplies the word in the cyclotomic order modulo each prime. [pcc:unverified]

For the ordinary transition the optimum is the negative of the word with exponents (−1,9,4,−2,−4,5,−10,14,0), of radius 14 and length 49. For the return correction before applying z it is the negative of (−12,−9,−13,−10,−7,5,−9,−6,9), of radius 13 and length 80. The radius-15 box proves minimum radius in these generators, then minimum sum of absolute exponents at that radius, since all tying or improving words lie inside it. This measures neither coefficient height nor point-evaluation cost. [pcc:unverified]

## GC. A common return coordinate

Write hⱼ,w:A→Bⱼ,w for the graph quotient after the source transition. The same endomorphism P=θβ of A factors as rⱼ,w hⱼ,w for every j from zero to four and every admissible w. Indeed θ kills the 𝔭⁴ subgroup and β kills all the transported graph kernels. The unique factor is defined over F7. [GC](gc/tests.stdout) at d57565877 confirms the four-dimensional exceptional kernel and the absolute determinant 21,808,687,676,139,631,262,171=11⁵ℓ⁴ on the geometric augmentation coordinates. [pcc:unverified]

This degree is minimal for a common nonzero endomorphism of A factoring as above. Its principal ideal must contain the factors 𝔭⁴ and (β) in its prime factorization. The first is required by the fourth source kernel. The second follows already from one graph on A since its projections onto the two exceptional components are surjective and the order acts diagonally. The two prime ideals there have norm ℓ² and exhaust (β). The remaining integral ideal cannot be trivial by FU. Its norm is at least eleven since a prime over 2, 3, 5 or 7 has residue degree at least 10, 5, 5 or 10 respectively from the cyclotomic subfield. This proves the lower bound, including for inseparable candidates by the CM degree formula. [pcc:unverified]

P acts by 144,232,842 on D with inverse 24,748,583 and order 710,490. Both the substitution σ=π⁻¹=π¹⁰ on D and the product of the separate actions agree. Hence the restrictions of rⱼ,w to rational points are bijective. They supply a common D-valued coordinate for arithmetic on these groups. The geometric return maps have degree 11^(5−j)ℓ² and do not embed the varieties. Obtaining this coordinate from other representations of a quotient point is a separate cost. [pcc:unverified]

## GD. Matched rational coordinate costs

[GD](gd/tests.stdout) at 98672dda2 uses the FQ panels, checking identical forward outputs against the centered scalar control, injectivity, rejection and inverse recovery. The literal forward element is −4161699−1125731π. The reduced pair is −12021−6783π and −10489−3127π. With setup and admission, round trips on stride one cost 33,923,066 base products for centered scalars, 30,403,419 for literal forward and reduced inverse, and 25,884,105 for two reductions. The corresponding stride-thirteen figures are 33,939,809, 30,420,162 and 25,900,848. [pcc:unverified]

The literal forward path alone regresses, including common costs, from 19,282,583 to 20,499,011 on stride one and from 19,299,326 to 20,515,754 on stride thirteen. Only the inverse saving rescues that mixed round trip. These comparisons use source coordinates and the return coordinate of GC. They exclude conversion from arbitrary quotient representatives, offline reduction and any discrete logarithm computation. [pcc:unverified]

## GE. Rational recovery from an arbitrary lift

Given a geometric point Q of A representing a rational point on Bⱼ,w, there is a unique P in D representing that point, by FW. Thus Q−P is in the kernel. Its eleven-primary part belongs to A[𝔭ʲ], killed by eleven. Its exceptional part belongs to A[β]. On the former T=F¹¹=π¹¹ acts by seven since π reduces to seven on this entire primary module by total ramification. On the latter π¹¹=−13629−19183π acts by 5554. These assertions cover all five sources. [pcc:unverified]

[GE](ge/tests.stdout) at f7aead9d9 gives H(T)=1+T¹⁰+T¹¹−T¹⁶−T²². Its value at one is one and its two residues vanish. Hence H(T)Q=P. In particular this particular retraction works without knowing j or the graph, assuming a valid representative. Validity for a specified quotient does not follow merely from obtaining a rational output. The geometric polynomial factors through every quotient, but the retraction identity only holds above rational points. [pcc:unverified]

A word of weight 2n+1 and coefficient sum one is a difference of sums of n+1 and n powers, allowing repetition. GE enumerates nondecreasing negative tuples retaining the least maximum index per residue and compares all positive tuples. This suffices since the objective at fixed weight is the maximum over both sides. Through degree 32 in T there are no weights one or three and the smallest degree at weight five is 22. The result uses four group additions with direct signed accumulation and maximum Frobenius exponent 242, excluding field representation, lifts and validation. [pcc:unverified]

## GF. A short Frobenius range fails

At the chosen prime over eleven, put ε=σ−1. The local order modulo 𝔭⁴ is the truncated polynomial algebra over F₁₁ in ε through degree three by total ramification. Thus F acts as 7(1+ε). The graph representation has F²=10230F−7 over the exceptional field. Both constraints are necessary as well as sufficient for a universal polynomial since the fourth source contains the full primary module and a nonzero graph realizes the irreducible quadratic. [pcc:unverified]

[GF](gf/tests.stdout) at 0185b14bd finds no signed recovery of coefficient sum one through weight nine and degree 32 in F. The GE control passes independently by four synthetic divisions at seven modulo eleven and direct evaluation on the matrix bases of both exceptional components. This is a bounded negative and does not bound general addition circuits. [pcc:unverified]

## GG. Two additions at large extent

Consider Fᵃ+Fᵇ−Fᶜ. Set x=7ᵃ, y=7ᵇ modulo eleven. The value and first two derivatives at seven, multiplying by seven and its square and adding the first moment to the second factorial moment, give x+y=7ᶜ, ax+by=c(x+y) and a²x+b²y=c²(x+y). Subtracting the square of the first moment from the second times x+y gives xy(a−b)²=0. Thus a=b=c modulo eleven. Removing the common minimum exponent preserves both vanishing conditions and the sum at one. This leaves a polynomial in T with a constant term. [pcc:unverified]

[GG](gg/tests.stdout) at 55e0a0e83 tabulates all 31,970 powers of the scalar pair. For each it tests the complement to one and the sum with one, covering either sign of the constant. Reducing indices modulo this period never increases extent. The minimum is T³²²+T³⁵¹−1, confirmed independently by tuple matching and the GF kernel checks. This uses two signed additions with sequential extent 3,861 in F. A single monomial is impossible because F is invertible on both kernel parts. [pcc:unverified]

Every nonzero exceptional graph component requires extension degree 35,167 since F acts as multiplication in the quadratic residue field by an element of that order. On the chosen primary subgroup elements of exact level one have degree ten, and levels two through four have degree 110 by the truncated-ring orders. A rational lift translated by both parts requires the least common multiple. These degrees limit any interpretation of short group words as practical evaluations. [pcc:unverified]

## GH. Intermediate weights

[GH](gh/tests.stdout) at 1937579f6 repeats the GF matching at larger extents. The minimum degree at weight five in F is exactly 242. The sole matching positive tuple within that extent gives the GE formula, checked by synthetic division and matrix evaluation. At weights seven, nine, eleven and thirteen there are no solutions through degrees 100, 64, 42 and 32 respectively. Because adding a cancelling pair preserves a polynomial, each negative also excludes all smaller odd weights in the same degree range. These tests do not exclude improvements between the reported bounds. [pcc:unverified]

Build the Rational lifts report from reports with two passes of pdflatex on run-20261216T0219Z/lift.tex. The [integrated target](combined-gh/tests.stdout) and [isolated lint](lint-gh/command) share a source revision.

## GI. Mixed affine representatives

[GI](gi/tests.stdout) at 6e60a407e extends the degree-eleven field defined by X¹¹=X+1 by an eleventh root of unity t. Its cyclotomic polynomial stays irreducible since seven has order ten modulo eleven and the base degree is coprime to ten. Inversion uses the product of the nine other conjugates above the degree-eleven field. The code checks inverse products and affine curve equations. [pcc:unverified]

For x=t+t⁻¹+2 the quadratic twist construction takes the square root of the right side divided by (t−t⁻¹)² in the degree-five field and multiplies back by t−t⁻¹. The resulting point is negated by the fifth Frobenius power. The twist order from the trace recurrence is 16,775. Multiplication by 1,525 gives a nonzero point e killed by eleven, with πe=7e verified in coordinates. [pcc:unverified]

Take the tuple of successive conjugates of the FQ point 11S+g. Add tuples with coefficients binomial(i,j−1) on e for j from one through four and i from zero through ten, built by prefix summation. The cyclic backward difference lowers the degree by one and gives a nonzero constant at the last nonzero step. The trace vanishes by the binomial sum identity. GI checks the trace, the exact number of differences to zero and the first return under F by actual point arithmetic. The control and four perturbed tuples have degrees 1, 10, 110, 110 and 110. They do not include a nonzero exceptional component. [pcc:unverified]

## GJ. Affine recovery and a false positive

[GJ](gj/tests.stdout) at 893fa4eeb recovers the known rational tuple in all fifteen trials. The counters record degree-eleven multiplications, additions, scalings and point-add calls including identity inputs. Setup is separate at (338786,378980,16147,427). With sequential seventh powers, GE costs 397,540 degree-eleven multiplications per tuple. GG costs 5,096,520 to 5,135,020 despite using fewer group additions. In this field 2−T³ suffices because 7³=2 modulo eleven. It costs 83,160, but acts by 4381 on the exceptional component, so cannot replace the universal formulas in general. [pcc:unverified]

The level-two fixture presented at level one still gives rational output under GE. Its difference from that output is not shift-fixed, so the original input is invalid for level one. A rational output test alone is insufficient. No cost above includes representative validation. [pcc:unverified]

## GK. The tower reverses the ranking

On this compositum T fixes the degree-eleven coefficients and sends t to t⁷ since 7¹¹=7 modulo eleven. Thus each T power is a permutation of the eleven coefficient slots before subtracting the last slot to restore the ten-term basis. [GK](gk/tests.stdout) at 7058516fd preserves the signed order and compares outputs and costs directly with sequential evaluation. [pcc:unverified]

The three-term formula uses between zero and 38,500 degree-eleven products and the five-term formula uses 78,100. The ordering reverses on every fixture. The primary-only control uses 39,600. At level zero the first two GG terms cancel, so the zero product count still includes 770 additions, 396 scalings and 33 point-add calls. This depends on the basis, exceptional branches and input distribution. No extrapolation to a tower containing nonzero exceptional components follows. [pcc:unverified]

## GL. Exact admission on the degree-110 field

Assume affine curve inputs or infinity. Check the tuple sum is zero. Its quotient is rational precisely when E=FQ−Q lies in the kernel. E is defined over the tower, so its exceptional part vanishes since 35,167 does not divide 110. For level j test (σ−1)ʲE=0 and T⁵E=−E. The first condition on the trace kernel implies eleven-torsion since (11)=(σ−1)¹⁰. On this torsion T⁵ acts by one on the π=1 part and by minus one on the π=7 part. Hence the two tests specify the required primary subgroup exactly. The same test applies to Q−P after recovery provided FP=P. [pcc:unverified]

[GL](gl/tests.stdout) at 4c0dc72c3 compares both orders on five claimed levels and seven inputs each. Along with the five valid-level fixtures the controls include the linear tuple iR added to the rational lift, for nonzero rational eleven-torsion R, and a perturbation by R at a single slot. The first has nonzero defect on the wrong eigenline, the second fails the sum. Both orders agree with all 15 accepted and 20 rejected labels and all accepted outputs. [pcc:unverified]

Setup consumes 458,506 degree-eleven multiplications per arm. Admission first costs 916,400 on positives and 713,100 on negatives, compared with 930,500 and 956,650 for recovery first. The difference is 257,650 over the whole panel. This assumes curve points as inputs and excludes byte decoding. [pcc:unverified]

## GM. Recover one rational slot

On this tower the GG return is T²+T−1. Recover just the first slot, require its two affine coordinates to lie in the degree-eleven field if finite, reconstruct its successive conjugates and check their sum. A valid input necessarily yields this rational tuple. Conversely, if each difference from it is a multiple of e and j cyclic differences kill the coefficient vector, then the difference lies in the required primary subgroup. Indeed the eleven-term shift sum is (σ−1)¹⁰ modulo eleven. Thus the input sum vanishes automatically. No prior trace-zero promise is used. [pcc:unverified]

[GM](gm/tests.stdout) at 4b0af4e4f matches all 35 GL outputs. With fixture 458,506 and independent table generation 85,731, accepted cases cost another 199,845 and rejections 192,960 degree-eleven multiplications. The total 937,042 compares with 2,088,006 for admission first in GL including the same fixture. Lookup and scalar differences on eleven-element indices are outside the field counters. Timing and arbitrary extension inputs remain unmeasured. [pcc:unverified]

## GN. Inversion-free checking of the discarded slots

Let Q=(x,y), P=(a,b) in one slot. First handle equality and infinity. Otherwise use slope numerator n=y+b and denominator d=x−a, switching to n=3x²+2, d=2y if x=a. Then Q−P has coordinates U/d² and V/d³ where U=n²−(x+a)d² and V=n(xd²−U)−yd³. Equality to each table entry can be tested by cross-products. This removes inversions from the slot comparison only. [pcc:unverified]

[GN](gn/tests.stdout) at e8612c572 measures 839,542 degree-eleven multiplications on the 35-case panel including setup and fixture. On 196 ordered point pairs the comparison matches affine subtraction and costs 238,800 versus 274,200. On 55 cases including infinity, pure torsion, a negated rational tuple and a single-slot perturbation, costs excluding setup are 1,973,950 for GL, 405,170 for GM and 307,670 for GN. Outputs agree exactly. [pcc:unverified]

## GO. Collinearity in two subfields

In GM, P=(a,b) is rational over the degree-eleven field. Each nonzero table point K=(h,r) has degree ten. Thus P cannot be ±K. For finite Q=(x,y), the condition that P,K,−Q lie on one line is a y+b x=h(y+b)+r(x−a). Exclude −Q=P and −Q=K since collinearity with a repeated point would otherwise be vacuous. Neither is a true nonzero-table solution since −2P is rational over the smaller base extension and −2K still has degree ten. With distinct intersections the chord rule gives Q=P+K exactly. Infinity, the zero table entry and a zero rational slot are handled first. [pcc:unverified]

Multiplication by a or b is coefficientwise. Multiplication by h or r uses only prime-field scalings and additions of degree-eleven coefficients. [GO](go/tests.stdout) at d7bf27f27 checks the 35 labels and 144 additional pairs. In the dense base-counter convention each degree-eleven multiplication charges 141 products and 141 additions, a scaling charges eleven products and an addition eleven additions. Including the identical setup and fixture, GN costs (118818513,128622747) and GO (85641378,92664097). The totals exclude control flow, lookup comparisons and test assertions. [pcc:unverified]

## GP. A one-coefficient filter

[GP](gp/tests.stdout) at 09e9ac13d first computes the coefficient of one in the GO test, subtracting the cyclic coefficient at index ten from that at zero. A mismatch rules out equality. Every survivor still gets the full convolution, including recomputation of this coefficient. The full 35-case total falls to 84,474,938 products and 91,297,787 additions with all outputs unchanged. [pcc:unverified]

For a second panel take the original rational anchor and its multiple by thirteen. At each, add both signs of the four primary perturbations and include the rational control in each sign block. Excluding the separately recorded common construction, GN, GO and GP cost 34,137,956, 6,362,540 and 5,173,748 products respectively, with 36,908,680, 6,822,560 and 5,432,292 additions. At both anchors the positive level-one case regresses from 656,339 to 660,695 products because the first table candidate succeeds. Both aggregate rankings agree. All counts here concern primary representatives on this tower. [pcc:unverified]

Build the Affine recovery report from reports with two passes of pdflatex on run-20261216T0241Z/tower.tex. The [integrated target](combined-gp/tests.stdout) and [isolated lint](lint-gp/command) share a source revision.

## GQ. Admission over arbitrary extensions

For Q on A set E=FQ−Q. A rational image at level j requires E in the direct sum of the chosen primary kernel and the admissible graph transported back to A. Test ℓE for primary membership as in GL, then require V=11E in A[β]. With these guards no separate torsion promise is needed since 1744·11−ℓ=1. Conversely these conditions and membership of V in the desired graph suffice by the same identity. GL's primary test uses T⁵ on the eleven-torsion after the shift check, which works independently of the original extension. [pcc:unverified]

In the FV basis write V=(x,y) over the quadratic Frobenius field. Up to a common nonzero scale the pairing is B((x,y),(a,b))=det(y,b)−m det(x,a), where m is the norm target and each determinant is in the basis 1,F. Hence B(V,FV)=N(y)−mN(x). Its vanishing puts zero in every graph, excludes both nonzero axes and otherwise determines the unique admissible parameter y/x. This is a union test. [GQ](gq/tests.stdout) at 1e367c267 checks all 367,987,489 finite directions by an exact norm histogram shared by the five targets, tests infinity separately and verifies 19,184 accepted directions per source. [pcc:unverified]

Any rational CM endomorphism of A killing a particular graph must vanish on both components since each component projection is onto. Thus even a conjunction of such annihilator tests cannot identify the individual graph. This obstruction concerns tests on A and allows the use of extra data such as a specified generator and a pairing. These checks use finite torsion arithmetic, without constructing exceptional affine representatives. [pcc:unverified]

## GR. Recognition of one graph

For a supplied graph generator U=(1,w), the two prime-field vectors U and FU span the graph. It is its own orthogonal complement under B by isotropy and dimension. Thus B(V,U)=B(V,FU)=0 selects the specified graph exactly on the guarded input space of GQ. Restricting the two functionals to the first axis gives determinant m², proving rank two. One linear condition alone would admit ℓ³−ℓ²=7,058,736,013,998 additional vectors. This is a linear rank statement and makes no lower bound for nonlinear tests. [pcc:unverified]

[GR](gr/tests.stdout) at 971674d9c checks every one of the 95,920 choices, including witnesses on and off the graph. Against one fixed normalized vector per source, the first equation alone admits two parameters and the pair admits one. The value group of the pairing has field degree 3,197 by the order of seven modulo ℓ. Nonzero generators require degree 35,167 by GG. Equality to the pairing identity needs no discrete logarithm, but supplying the generator and actually computing the pairing in those fields remain outside this model. [pcc:unverified]

## GS. Every totally positive unit is a norm

For the maximal real field L₀, use −1, S₃,S₅,S₇,S₉ and the five successive products wᵢ conj(wᵢ₊₁) along u,v₁,…,v₅ of GA. Fix ξ at the standard nineteenth root, choosing the corresponding embedding of π. Vary σ over the ten primitive eleventh roots indexed by j. The sign of Sₙ is given by the parity of floor(nj/11). The imaginary sign of u is that of the eleventh Gauss sum since 11·46² exceeds 19·35². For vᵢ the imaginary sign parity is 1+∑r/19+ij+∑floor(r/19+ij/11) over the nine residues. This follows by expanding each factor via 1−exp(2πix)=−2i exp(πix) sin(πx), here using the conventional circle constant. [pcc:unverified]

[GS](gs/tests.stdout) at ad956c4fd gives 512 sign vectors in 1,024 subset products. Independently testing exact positivity of the trace forms gives precisely the two predicted totally positive masks, 0 and 693. Repeated imaginary factors may be cancelled in pairs up to a positive norm, with consecutive retained factors paired with conjugates, since only the sign is needed. The identity-sign kernel count independently confirms image size by the homomorphism theorem. [pcc:unverified]

By Dirichlet the real unit group modulo squares has size 1,024. The positive unit u conj(u)=−u² is not a square in L₀ since that would put a square root of minus one in D₀, contrary to FJ. Thus the positive kernel has size at least two and the exhibited sign image forces equality. Both positive square classes are norms, since real squares are norms already. This concerns the maximal order and need not hold for a smaller order. [pcc:unverified]

## GT. Which graph quotients admit a principal polarization?

Allow any nonzero graph slope w on one source. The rational endomorphism ring of its quotient consists of the CM integers whose two exceptional residues agree in the common F basis. Indeed rational endomorphisms are integral over the integers, and a CM integer descends exactly when it preserves the graph. This gives index ℓ² by independence of the two residues. In an isomorphism comparison the saturated lattice argument of FY is independent of isotropy and excludes distinct sources. [pcc:unverified]

Rational isomorphism on a source uses the entire group of unit ratios, exactly the product of prime-field scalars and the order-eleven shift group by FW. Its cosets are distinguished by w raised to 11(ℓ−1), by cyclicity. [GT](gt/tests.stdout) at cad310140 enumerates all 19,184 scalar directions and gives 1,744 classes per source. The square class of the norm is constant within a class. Each FV norm is square, and each norm fibre meets all 872 eligible classes in 22 slopes each. [pcc:unverified]

For necessity, a rational principal polarization pulls back to the given source polarization composed with a positive real CM integer γ of absolute norm ℓ⁴. It kills the quotient graph. Both projections being onto, (γ) is divisible by (β) and equality follows from the norms. Thus γ/β is a totally positive unit. By GS it equals v conj(v) for a CM unit v. Transport by v now gives a graph isotropic for the original β polarization, and uniqueness of descent identifies the polarized quotient with that graph target. Conversely every such graph gives a principal polarization. [pcc:unverified]

Consequently the other 872 classes on each source have no rational principal polarization. On each eligible class the 22 slopes split into exactly two shift orbits by FJ. The 8,720 polarized classes already found are exhaustive within the five-source non-axis construction. This does not classify principal polarizations over extension fields or assume the five sources are exhaustive in the isogeny class. [pcc:unverified]

## GU. The relative class number is 55

Use the abelian CM relative class number formula h⁻=Q w ∏χ(−B₁,χ/2) over primitive odd characters attached to D₀. Here w=22 by FJ and the Hasse unit index Q is two. Indeed division by conjugation embeds the units modulo roots and real units into the roots modulo squares, and u maps to minus one. The odd characters are the five odd powers of the character sending two modulo eleven to −ζ₅, and its five even powers times the quadratic character modulo nineteen. Their primitive conductors are eleven for the first five, nineteen for the quadratic alone, and 209 otherwise. [pcc:unverified]

[GU](gu/tests.stdout) at 71c3c5e3a evaluates B₁,χ as the sum of aχ(a) over a reduced residue system with 1≤a≤f divided by the primitive conductor f. The two quadratic numerators are −11 and −19. Direct multiplication in the fifth-root ring gives h⁻=55. Independently, each nonquadratic orbit is the norm of one numerator. Multiply first by conjugation, then take the quadratic norm using t=ζ₅+ζ₅⁻¹ with t²+t=1. The numerator norms are 21,296 and 1,679,066,189,680. The former cancels the remaining elementary factors and the latter divided by 418⁴ gives 55. Both methods use the same character convention. This exceeds the order-five subgroup of FU by a factor of eleven. [pcc:unverified]

## GV. All 55 rational principal sources with maximal order

Use the ordinary Deligne lattice equivalence in this fixed F7 isogeny class. Relative to A, full-order lattices are fractional ideals times the reference lattice, since the rational space has rank one over D₀ and the maximal order is Dedekind. They are stable under F and V, and are locally free at every prime including seven, so the ordinary local conditions persist. Two are rationally isomorphic exactly for the same ideal class. The principal form of FS pairs the reference lattice perfectly and its adjoint on the CM field is conjugation. Thus for a lattice changed by J, a principal polarization requires a totally positive multiplier γ with γ J conj(J) the unit ideal. This is equivalent to triviality of the ideal norm in the narrow real class group by extension of ideals. GS shows that each eligible class gives exactly one rational polarized class. [pcc:unverified]

The relative quadratic extension D₀/L₀ is unramified at finite primes. At eleven and nineteen the inertia is contained in the respective cyclotomic factor, excluding simultaneous conjugation, and elsewhere both fields are unramified. Thus D₀ lies in the narrow Hilbert class field of L₀. The norm image in the narrow class group is the index-two subgroup restricting trivially to D₀. Inert prime norms are squares, split primes have trivial restriction, and each class of trivial restriction contains a split prime by Chebotarev in the narrow Hilbert class field. By GS the narrow class number is twice the ordinary real class number. The norm kernel therefore has size h⁻=55. These are rational classes. Geometric separation of the sources does not follow from this count. [pcc:unverified]

For explicit independence use Q, τ and I of the protocol. At 23 the twenty residue pairs split completely. If I=(α), then α conj(α) is a totally positive unit. GS allows adjustment to α conj(α)=1. Thus x=23α is integral with x conj(x)=529. Only the two denominator primes (9,4) and (11,12) have nonzero residues for x. Write x=∑cᵢσⁱ with c₀=0 by subtracting a multiple of the full sum. Inverting the length-eleven Fourier transform at each elliptic residue root gives cᵢ modulo 23 as the two amplitudes times 4⁻ⁱ−1 and 12⁻ⁱ−1 respectively, absorbing the inverse of eleven into each amplitude. [pcc:unverified]

Parseval over the ten nontrivial complex embeddings fixing π gives ∑ᵢ<ⱼ N(cᵢ−cⱼ)=5290. The centered squared deviations sum to 5290/11, so each squared pair distance is at most twice that by the triangle and square inequalities. For k selected coefficients the partial pair sum divided by k is the minimum sum of squared deviations from a common center, at most 5290/11. [GV](gv/tests.stdout) at 5af2c43cf tests all 484 amplitude pairs, checking evaluation back at every prime, and enumerates all lifts subject to these bounds. No full tuple survives after 4,186 recursion nodes. Thus I is nonprincipal. [pcc:unverified]

Write C=Q/conj(Q). Its class belongs to the norm kernel and I=C/τC. The subgroup of order five is generated by 𝔭 and fixed by τ. Consequently I has trivial five-component and order eleven. Together with 𝔭 it generates the entire kernel. To realize C integrally, multiply by the principal ideal of conj(t) from FU. This replaces the prime conj(Q) among the ten primes with π=11 by Q. The resulting ideal times its conjugate is (23). None of its factors has F=1 since the unique fixed pair is (9,18). Quotienting by this ideal therefore retains rational points and descends 23 times the principal form. Its powers together with the FV steps realize all 55 classes up to inversion of the lattice convention. [pcc:unverified]

## GW. A cycle through all maximal-order sources

On the norm kernel use the residue of the elliptic ideal norm at π=1 modulo signs, on ideals prime to that place. The elliptic order has class number one by the imaginary quadratic Minkowski bound and inertness of two. Changing a representative by a principal ideal contributes a tenth power at the chosen place by total ramification, hence one. This residue detects the order-five component since 𝔭 has residue six, a generator modulo signs. For C the norm is generated by t/conj(t), with residue 7/8=5, equal to minus six. Thus C has the same five-component as 𝔭. Its eleven-component is nontrivial by GV. It has order 55 with C¹¹ equal to 𝔭 in the class group. [pcc:unverified]

[GW](gw/tests.stdout) at 1c06b9d6b checks all 1,024 ways to choose one prime per conjugate pair over 23. The associated subgroups are maximal isotropic for 23 times the principal polarization by Rosati exchange of the idempotents. Exactly 512 avoid the fixed prime. Nine of the ten single replacements from the principal choice retain all rational points, including the chosen replacement at (9,2). Repeating this fixed ideal J=(conj(t))C gives a degree 41,426,511,213,649 transition preserving the rational group at every step. The lattice convention may reverse the cycle. [pcc:unverified]

Transporting the exceptional data along these transitions merely scales both pairing coefficients by the same power of 23. Thus there are 1,744 polarized target classes per source. Saturation as in FY rules out identifications across rationally distinct sources. The FJ and FL arguments use the same shift roots and central eleventh Frobenius power, so geometric identifications between targets already occur rationally. This gives 95,920 distinct geometric polarized classes using all 55 full-order sources and this exceptional pair of primes. It does not assert that all isogenous principally polarized varieties arise this way. [pcc:unverified]

## GX. Exact generator for the return after 55 steps

[GX](gx/tests.stdout) at e3145eec1 gives the twenty coefficients of α in ascending shift powers starting at zero, with each elliptic coefficient in the basis 1,π. The search Hensel-lifts the ten selected pairs of roots through 23⁵⁵. Starting on the full order it imposes ten independent linear conditions modulo 23 at each step after dividing evaluations by the previous power. The new lattice therefore has the required incremental index 23¹⁰. The normalized trace Gram matrix is recomputed exactly. Floating Gram reduction guides the choice of vector only. [pcc:unverified]

For verification, α vanishes at all ten lifted pairs modulo 23⁵⁵ and direct cyclotomic multiplication gives α conj(α)=23⁵⁵. Thus (α) is contained in J⁵⁵ and has equal absolute norm. It identifies the last source with the first preserving the polarization. Its action on D is 26,725,772 of order 710,490 for this chosen generator. The graph ratio is 10428+4484F of order 2,398, with order 218 modulo shifts. Since each step scales both pairing coefficients equally, graph parameters are unchanged until the return. There are eight polarized cycles of length 55·218. [pcc:unverified]

The degree-eleven FW step on each new source has the same correction because the new pullback differs by a scalar. Its fifth power still traverses all 1,744 polarized parameters by FX. The two operations commute on quotients up to the canonical identification since the two ideals are coprime and every correcting element commutes in the CM field. Thus at most 54 GW steps followed by at most 1,743 blocks of five FW steps suffice to reach any polarized target from a chosen one. This gives transitivity of the pair of operations without solving for an intermediate isomorphism in coordinates. [pcc:unverified]

## GY. One composite visits every polarized class

The source action of one GW transition and n FW steps is C^(1+11n), using the quotient convention. For order 55 its first return has graph ratio equal to the GX ratio times the FX ratio to the power 11n. [GY](gy/tests.stdout) at 634325c95 also computes this directly by multiplying the cyclotomic elements modulo ℓ. At n=0 the polarized period is 11,990. At n=1 the ratio 15490+11762F has one orbit on the full norm fibre. Thus the least n is one and a single repeated degree 455,691,623,350,139 operation visits all 95,920 polarized classes. [pcc:unverified]

The exact graph period is 1,055,120 steps with the chosen GX generator. The action after 55 steps in the fixed coordinates is 163,562,888 of order 236,830. The first exact graph return acts by 173,810,932 of order 10,765. These values describe composites in the isogeny category and the induced finite group maps. No implementation of high-degree quotient coordinates is assumed. [pcc:unverified]

## GZ. Single degree-23 steps

[GZ](gz/tests.stdout) at a25c92fd4 searches small combinations in the real lattice vanishing at Q. After correction with GS units, the generator has real coordinates (−5,−37,−46,−30,−20,10,5,−5,−6,−2). It and all nine conjugates pass exact positive trace forms with determinant 23 times the reference and evaluation at the specified prime. The floating search is used for discovery only. If Qₛ=(9,s) and δₛ denotes this generator at s, then (δₛ)=Qₛ conj(Qₛ). Hence Qₛ lies in the norm kernel and its square class in the ideal class group is the corresponding conjugate of C, meaning [Qₛ]²=[Qₛ/conj(Qₛ)]. Since the kernel has odd order 55, each Qₛ and its conjugate generates it. [pcc:unverified]

Quotient by either prime above δₛ descends the principal form multiplied by δₛ. For corrected graph transport the ratio r of the two component values of δₛ must satisfy r h²=1 for a prime-field unit ratio h after removing a shift. FW gives every h. Changing the positive generator only changes r by a square by GS and FW. For s=2 the test fails. Precisely s=18 and s=3 succeed, with correction roots ±4175 and ±2860 respectively. Q₁₈ is the fixed prime, leaving its conjugate and both primes over s=3 as full-retention choices. The other directions still give principally polarized sources. [pcc:unverified]

## HA. A transitive transition of degree 23

Let P be a retained prime from GZ, with positive generator δ below it. Write P/conj(P)=J′/(b) using the corresponding Galois conjugate of J and b=conj(t) or its conjugate. The ideal P⁵⁵ has a generator z with z conj(z)=δ⁵⁵ by GS and the order computation. Since P²=(δ)J′/(b), the element z² divided by δ⁵⁵α′/b⁵⁵ is a unit of relative norm one, hence a signed shift. Here α′ is the corresponding conjugate of GX. [pcc:unverified]

At every step use a source unit with prime-field ratio h satisfying h² times the ratio of δ equal to one. This transports all graphs since pulling back along each prime transition multiplies the form by δ. At return, the ratio is h⁵⁵ times that of z. Its square modulo shifts is therefore just the ratio of α′/b⁵⁵. The root ambiguity from the signed shift disappears modulo shifts. [pcc:unverified]

[HA](ha/tests.stdout) at 6a4bbfa51 enumerates the 22 norm-one possibilities per prime satisfying this squared relation. For (π,σ)=(11,9) the squared class order is 872. All lifts have order 1,744 modulo shifts. For (9,3) and (11,8) the values are 436 and 872 respectively. Thus the first retained direction gives one cycle of length 55·1744=95,920 on the geometric polarized classes. The other two give two cycles each. These are rational degree-23 isogenies between the targets, not required to preserve their principal polarizations. This calculation fixes neither exact graph return nor the rational scalar on returning. [pcc:unverified]

## HB. Sharp maximum step degree in this family

Consider any rational isogeny of degree below 23 between two of the polarized targets, without requiring compatibility of polarizations. It identifies their ℓ-adic lattices. As in FY, saturation under the maximal CM order enlarges just the two exceptional components by 1/ℓ on both sides. This description is intrinsic since the factors are indexed by the common rational Frobenius algebra. Undo that enlargement to identify the original source lattices at ℓ. Away from ℓ the quotient maps are invertible locally. Hence transport through the graph maps gives an integral isogeny of the full-order sources of the same degree. [pcc:unverified]

The corresponding integral ideal has that norm by the ordinary lattice description. [HB](hb/tests.stdout) at 1f729b848 checks the orders modulo eleven at all smaller primes other than eleven. Every norm there is at least 23. The only possibilities below 23 are the unit ideal and the two primes over eleven. Their classes lie in the subgroup generated by 𝔭. This leaves at least eleven components distinguished by source class modulo that subgroup. FW and FX run unchanged from any principal full-order source, with the same corrected ratios on returning after five steps, giving one cycle of 8,720 classes per component. In particular the bound holds even for chains allowed to ignore polarizations. [pcc:unverified]

Conversely the (11,9) prime of HA with correcting unit S₃⁵S₅⁵ realizes the degree-23 cycle. HB verifies the ratio 4175 by direct multiplication, transports the first full fibre and rechecks the period for all return choices modulo shifts. Thus 23 is the minimum possible maximum step degree for transitivity within this family. This measures neither total degree nor coordinate effort. [pcc:unverified]

Build the Prime transitions report from reports with two passes of pdflatex on run-20261216T0316Z/prime.tex. The [integrated target](combined-hb/tests.stdout) and [isolated lint](lint-hb/command) share a source revision.

## HC. Explicit kernel of the transitive step

[HC](hc/tests.stdout) at 9963d2df3 uses the degree-eleven field of FQ and adjoins a square root of minus one since 7¹¹ is three modulo four. The twist order is 1,977,357,035. At abscissa X+1 the twist point multiplied by 85,972,045 gives e of order 23 with πe=11e, checked directly. Put vᵢ=18ⁱe. Since 9·18=1 modulo 23, the cyclic shift acts by nine. The sum is zero, F acts by seven and the first return has degree 22. No nonzero multiple is fixed. The correction S₃⁵S₅⁵ acts on this line by thirteen, checked by literal repeated tuple additions. [pcc:unverified]

This is the horizontal kernel on A before descending through the exceptional graph. Its image on the target has the same order and Frobenius action since the vertical degree is prime to 23. This construction does not give affine coordinates on that exceptional target. [pcc:unverified]

## HD. Corrected horizontal map on representatives

[HD](hd/tests.stdout) at 8f370b316 takes the generator fixture 11S+g. The HB unit acts on D by 148,064,445, with reduced elliptic expression 2484+1752π. The literal tuple sum, scalar control and reduced expression agree. Their degree-eleven product counts are 27,060, 2,634 and 1,454 respectively, including output expansion where necessary. Setup including table generation costs 43,976. Offline coefficient selection is excluded. [pcc:unverified]

For a representative Q check the sum and require FQ−Q in the HC line by an exact table comparison. On acceptance, F²Q+F³Q−Q recovers the unique rational representative because 7²+7³−1=17·23 and the polynomial takes value one at one. This returns the corrected input for every one of its 23 translates. Combined admission and recovery cost 96,570 degree-eleven products excluding separately logged fixture translations. A swapped kernel vector and a one-slot error are both rejected, costing 2,724 products. This tests the step on A before the vertical quotient. [pcc:unverified]

## HE. Geometric coordinates for the first horizontal quotient

Use x₀ through x₉ on A, with the last slot determined by trace zero. Set b=−1−2π and choose cᵢ the centered residues of 18ⁱ modulo 23. Send x to y₀=bx₀ and yᵢ=xᵢ−cᵢx₀ for 1≤i≤9. The triangular map has degree 23 since b conj(b)=23. Its kernel is exactly HC. For s=∑cᵢ and t=∑ᵢ₌₁⁹ yᵢ the transported shift has slot zero −s y₀−bt and other slots yᵢ₋₁+cᵢt+(cᵢ₋₁+cᵢs)y₀/b, omitting the first term when i=1. Each coefficient is integral since s=−9 modulo 23. Composing with elliptic Frobenius gives the descent action on the geometric product. [pcc:unverified]

The [initial inverse](he-failed/tests.stderr) at 05f7c0865 tried to invert 23 on the entire degree-eleven group. That order is divisible by 23. Instead b has nonrational kernel and divides π¹¹+1 in the elliptic order. Evaluate (π¹¹+1)/b and then halve in the odd-order group. On rational outputs this recovers x₀ and thus all conjugates. [HE](he2/tests.stdout) at e244cd1a7 verifies all 23 translates, the transported action, a nonkernel perturbation and the inverse on additional controls including the identity. The forward map costs 4,166 degree-eleven products on the main tuple, inverse to the first rational slot 4,077 and setup 24,252. These are genuine coordinates of the horizontal source quotient. The vertical graph quotient is still implicit. [pcc:unverified]

## HF. Compatible triangular maps through all 55 sources

Lift π=11 and σ=9 at the chosen prime modulo 23⁵⁵. Put c₀=1, and for each i from one to nine expand σ⁻ⁱ locally in powers of b using centered integer digits. At level j truncate before bʲ. Use the HE map with first coordinate bʲx₀ and these truncated cᵢ. Its kernel is the prime-power subgroup. Indeed x₀ ranges over E[bʲ], the remaining slots are the prescribed multiples, the implied last slot agrees by the cyclotomic sum, and the shift acts by the lifted σ. The group has size 23ʲ as required. [pcc:unverified]

Between successive levels the map multiplies the first coordinate by b and subtracts the next digit times the previous first coordinate from each other slot. HE's transported shift formula holds replacing b by bʲ. [HF](hf/tests.stdout) at 6a7964f60 verifies integrality of each numerator by local evaluation, equivalent to divisibility since (b) is split of norm 23. Thus the induced Frobenius is integral at every step. Each triangular step alone needs at most 57 group additions by binary evaluation with leading digit copied, including a conservative allowance of five for b, and at most 2,608 in total. These bounds exclude Frobenius, graph correction and admission. [pcc:unverified]

On the rational first coordinate b acts by 7,833,735. After the HB correction each step acts by 66,859,097 with period 710,490. The last coordinate multiplier is 168,920,971 before identifying the last source with the first. The norm targets in transported coordinates update by division by 1327, matching multiplication by 4175² at each step. The last target is 14164. [pcc:unverified]

## HG. Full replay of the 55 affine transitions

Start on HD's rational tuple. The slots stay in D under elliptic order combinations. Thus the corrected horizontal step can evaluate 2484+1752π separately on each slot, then apply the triangular update. This uses commutation of the source unit and the quotient maps and is asserted only on the rational subgroup. [HG](hg/tests.stdout) at cf9950293 compares all ten slots after each of the 55 transitions with scalar multiplication on the initial point, using the accumulated truncated coefficients evaluated modulo the group order. A separate multiplication by 66,859,097 per step agrees with the first slot, and those 55 points are distinct. [pcc:unverified]

Setup costs 12,318 degree-eleven products. The unit evaluations cost 696,850, the triangular maps 148,620 and the independent ten-slot reference 1,287,537. Tracking only the first coordinate costs 127,985 by direct scalar evaluation. This last arm produces fewer outputs. Offline digit and coefficient generation and final source identification are excluded. [pcc:unverified]
