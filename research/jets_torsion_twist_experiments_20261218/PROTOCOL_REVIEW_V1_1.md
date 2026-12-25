# Adjudication of protocol v1.1

**Decision: acceptable for freeze after integration corrections.** `PROTOCOL.md` is the complete integrated protocol, not a verbatim concatenation of the draft and amendments. This review records the mathematical adjudication and the remaining v1.1 errors corrected there.

No benchmarks or experiments were run.

## 1. F1: the v1.1 revision is correct; the earlier F1 objection is withdrawn

The recursive polynomials must be interpreted as **binary forms of fixed formal degree**, not merely as affine polynomials whose dropped leading terms are discarded. Homogenize

`S3(x1,x2;X:Z)=A*X^2-2*B*X*Z+C*Z^2`.

The affine resultant formulas in the draft are the Sylvester resultants of these binary forms of formal degrees 2, 2, and 2, 4. A dropped leading coefficient represents the projective root `(1:0)`, which is exactly `x(O)`. Neither form is identically zero on a nonsingular curve.

The earlier example `S4(x1,x1,x3,x3)=0` does not show an extraneous zero. Independent sign choices on the coordinates give

`P1-P1+P3-P3=O`.

More generally, the projective root set of `S3(x1,x2;X:Z)` is the pair `x(P1+P2), x(P1-P2)`, including infinity and multiplicity. This also covers `x1=x2` and 2-torsion. The binary-resultant induction then gives the stated semantic equivalence: a common projective root means that two signed partial sums have equal `x` in `P^1`, hence differ by sign, so some signed total sum is zero.

Accordingly:

- there is no `resultant_artifact` class;
- `S_k(z)=0 iff is_rel(z)` remains a T-check over the complete sign oracle;
- the exhaustive micro-instance check A2.0 is an appropriate implementation test, including all degree-drop patterns;
- degenerate zeros remain in correctness checks and are excluded only from natural-yield statistics.

The earlier review's contrary recommendation is superseded.

## 2. C-2′: the replacement is the correct local criterion

Both the original draft's single-2-torsion assertion and the earlier review's proposed “second K-point iff singular” equivalence were incomplete. The correct statement over the algebraic closure is:

`singular iff r>=2 or |J|>=2`,

where `r` is the number of K-points over the coordinate point modulo global negation, and `J` is the set of coordinates that are 2-torsion.

The two cases are geometrically distinct:

- `r>=2` gives at least two distinct smooth local branches of the projected hypersurface through the point.
- With `r=1`, the x-projection is locally described by ordinary coordinates away from `J` and quadratic coordinates at 2-torsion. Zero or one quadratic coordinate still gives a smooth image; at least two quadratic coordinates kill every possible linear term and give a singular image.

The equivalent computational test is the nontrivial residual-2-torsion subset test **or** `|J|>=2`. In particular:

- one 2-torsion coordinate alone does not imply singularity;
- all-2-torsion `S3` points are singular because `|J|=3`;
- the displayed p=7 micro-check is appropriate;
- homogeneous mixed-T with rational side exactly `{T}` can be smooth because Frobenius gives only the global-negative K-point and `|J|=1`;
- target mixed zeros are singular only when the target is not 2-torsion. The integrated protocol therefore rejects both `O` and `T` as planted targets and uses only non-2-torsion sampled targets.

L9 remains only the discriminant/one-partial-derivative identity, not a singularity proof.

## 3. Other accepted adjudications

The following v1.1 positions are mathematically sound and are integrated:

- relation-preserving ribbon K-lifts using the complete group law;
- exact dual/symbolic/interpolated derivatives, with no forward-difference identity;
- the split-augmented-algebra existence no-go, with tangent-fibre language restricted to first order;
- complete projective jet arithmetic, including infinity and vertical cases;
- `phi^*omega'=-omega` for the displayed isogeny normalization;
- `d=-1` and explicit conversion to the Rust short-twist model;
- inclusion of the target, and rational 2-torsion coordinates, on the Frobenius-plus side in A2;
- short-form isogeny coordinate `X'=x+(3*x0^2+a)/(x-x0)`;
- sign-folded B5 unknowns indexed by `V_E`, hence rank target `|V_E|+1`;
- rank-cap `INCONCLUSIVE`, not implementation failure;
- subgroup projection by `q+1` on the order-`2q` I2 group;
- the known subgroup-confinement prediction in H_B2 and the R0+ control;
- removal of scalar-parity matching and use of I2 coset matching via `qR`;
- coordinate-first arbitrary targets and a TOST equivalence test;
- `o(z)=0` predicted at singular zeros only, while the obstruction class modulo the gradient image vanishes at every zero;
- the corrected informational zero heuristic `2^m*C(|V_E|+m-1,m)/n`;
- the non-degenerate mixed-yield minimum-weight observations, with the I2 qualification below.

## 4. Remaining v1.1 errors corrected in `PROTOCOL.md`

### 4.1 A3′ exponent and weight were inconsistent

The amendment specifies homogeneous `S_{m+1}` on `(m+1)`-tuples but predicts shared cost `2^(m-1)` times the summed filtered baselines. Two half-size filtered boxes in weight `w=m+1` give a shared/summed-baseline ratio of `2^(w-1)`, hence `2^m`, not `2^(m-1)`.

The frozen protocol avoids the mismatch by retaining the draft's homogeneous weight `m`: `S_m` over `V^m`, versus the two filtered weight-`m` baselines. The expected shared/summed-baseline ratio is then `2^(m-1)`. This is informational; measured counts determine the H-check.

### 4.2 Mixed lower-weight decomposition needs an I1/I2 distinction

“All mixed zeros contribute no relation not already present in lower-weight pure runs” is valid for I1 mixed-decomposable zeros. It is false verbatim for I2 mixed-T zeros in the full group, whose two sides sum to `T`, not `O`. They become lower-weight pure relations only after quotienting by `<T>` (or after separately accounting for doubled points).

The frozen statement is therefore restricted to I1 in the full group and to I2 in the order-`q` quotient. The full-group I2 mixed-T records remain separately classified.

### 4.3 Non-2-torsion targets are required for the target-mixed singularity prediction

V1.1 resamples planted infinity only, but its C1 consequence says the rational side contains `R not in E[2]`. A planted target could otherwise be `T`. The frozen target rule rejects `O` and every 2-torsion target for planted generation; the random and arbitrary-x rules already exclude them. CLI case studies may include 2-torsion but must not use the non-2-torsion target-mixed prediction.

### 4.4 Medium-instance exhaustive `F_{p^2}` counting is infeasible

The inherited A1 wording can be read as requiring exhaustive `F_{p^2}` enumeration even when `p` is near `2^17`. The frozen protocol limits exhaustive `F_{p^2}` counting to I*s. For I*m it uses the trace identity `#E(F_{p^2})=n*n'`, derived from `n+n'=2p+2`, together with sampled scalar-order and projection checks. It does not claim an exhaustive medium-field enumeration.

### 4.5 The two-lift comparison applies at smooth zeros

At a smooth zero, the one-coordinate L8 lift and the K-lift differ by an element of `ker(grad S)`. At a singular zero, v1.1 supplies only the K-lift and the condition `o=0`; there is no second one-coordinate construction to compare. The frozen C2 wording makes that distinction.

### 4.6 Relation rows and sign witnesses must be explicit

The rank correction `|V_E|+1` is valid only when each point coefficient is folded into its `x`-column with its sign. The frozen B5 defines this convention and requires every sign witness modulo global negation to be recorded. A sum equal to `-R` is normalized by multiplying the entire target relation by `-1`.

### 4.7 The usefulness gate must use the corrected C2 prediction

H_C no longer asks for `o=0` at smooth zeros. It requires the smooth lift checks, `o=0` at singular zeros, the K-lift checks, and the C4 congruences.

## 5. Implementability status

The frozen document now supplies the missing sampling appendix, stream contexts, deterministic orderings, projective-resultant convention, sign-folded matrix rows, and resource/status rules. The m=4 common-root pipeline is a pre-registered optimization, not a new mathematical test: it must implement the same binary-form resultant zero predicate and pass A2.0.

The Rust file remains a low-level harness rather than an implementation of the full protocol. In particular, its affine `add_jets` exceptional cases must be handled by the required complete projective layer, and its `SplitMix64::field_element` modulo reduction must not be used for official statistical samples.

With these integrations, no remaining mathematical blocker to freezing the experimental protocol was identified. This is a protocol-correctness judgment, not a claim that the implementation or Lean obligations have already been completed.
