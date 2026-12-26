# Independent review — SEF-IC/v1

## Verdict

**Do not freeze or execute the protocol in its current form.** The central algebraic formulas for the j=0 semi-invariance, both transport maps, and the `F_p^3` order quotient are correct. The draft also correctly rejects the erroneous identity `x(ιP)=x(-P)`. However, there are blocking errors in the Rust j=1728 proof text, the operation-count table, the common-rank certificate, the RNG/sealing specification, and the direction of an upper-bound statistical gate. The exact C pair-table count also needs a Frobenius-fixed-point correction.

The Rust file is a useful primitive/orbit test module, not an implementation of the panel: it has no `F_p^3` curve arithmetic, pair tables, relation walks, linear algebra, descent, rho, GLV, BLAKE3/ChaCha20 streams, or experiment certificates. Consequently, none of the panel-level predictions or `10^4`-input counter claims is evidenced by this file.

## Blocking errors and exact corrections

### 1. The draft is right about j=1728; the Rust proof is wrong

For `P=(x,y)`,

```
-P = (x,-y),       ι(P)=(-x,iy),
x(-P)=x,           x(ιP)=-x.
```

Thus `x(ιP)=x(-P)` is false whenever `x≠0`. The full generic orbit is `{P,-P,ιP,-ιP}` of size four, while the x-only orbit is `{x,-x}` of size two. The latter gives a genuine further halving relative to a negation-folded x base, even though the induced x-action is just `x↦-x`.

- `PROTOCOL_DRAFT.md:7,19` has the correct formulas and the correct 2-x-only/4-full-point distinction.
- `special_endomorphism_ic.rs:1074-1079` asserts `-x(P)=x(-P)`, which is false. The name `prove_j1728_x_only_collapse` and the documentation at lines 15-18 and 1074 are therefore misleading, despite the actual orbit implementation and tests being correct.

**Correction:** replace the proof identity by

```
x(ιP) = -x(P),  x(-P) = x(P),  hence orbit_x(ι,x)={x,-x}.
```

Describe this as the **x-orbit**, not as `ι` equalling point negation. Keep the explicit counterexample obligation B2. No change to the draft's B predictions is implied by this documentation fix.

### 2. The advertised operation counts do not match the Rust arithmetic

#### Affine doubling

The draft (`:28`) states `1I+1M+2S`. The implemented formula at Rust `:457-485` computes both `numerator*inverse` and `slope*(x-x3)`, in addition to squaring `x` and `slope`.

**Correction:** affine doubling is **`1I+2M+2S`** in this implementation. Affine addition is correctly `1I+2M+1S`.

#### Semaev evaluation versus coefficient generation

The draft's S3 **coefficient-triple** counts are consistent with the Rust helper: general and a=0 use `3M+2S`; b=0 uses `2M+2S`. But a complete `semaev_s3` evaluation additionally computes `x3^2`, `c2*x3^2`, and `c1*x3`:

- general/a=0 full evaluation: **`5M+3S`**;
- b=0 full evaluation: **`4M+3S`**.

The report must label coefficient generation and full evaluation separately; H_D3 must say which one is gated.

#### S4

The claimed `13M+5S` / `11M+5S` counts are not the counts of `semaev_s4` at Rust `:595-750`. For nondegenerate inputs (the zero-skipping loops can reduce counts on special inputs), the present full-evaluation routine uses:

| case | current full `semaev_s4` |
|---|---:|
| general | **43M+9S** |
| a=0 | **41M+8S** |
| b=0 | **41M+9S** |

These counts include coefficient construction, three six-multiplication linear combinations, the polynomial square and product, and four Horner multiplications. They are not merely a discrepancy in a test annotation: using the draft values would materially falsify W and H_D3.

**Correction:** either implement and independently verify the claimed optimized straight-line program, with explicit precomputation and whether Horner evaluation is included, or replace the table with counts from the actual routine. Do not call the present counts exact constants without specifying treatment of zero-skipping. The Jacobian counts have no corresponding implementation in this file and cannot be described as counter-verified `[pcc:unverified]` here.

#### Square roots are omitted from W

Rust tracks `square_roots`, but the draft's stage counters and W omit them even though S0 performs square roots. **Correction:** add a square-root counter to every stage and freeze a nonzero, justified W coefficient (or an explicitly equivalent inversion cost) before the pilot. Otherwise S0 comparisons are not complete arithmetic accounting.

### 3. The common-certified-rank rule is not well-defined across the listed arms

`PROTOCOL_DRAFT.md:54` cannot require every finishing arm's logs to coincide on one `r*`:

- A/B `Rnd3`/`Rnd2` use different, non-orbit-closed bases and cannot be transported to the OI quotient.
- C `Raw`, `Orb`, `Fix`, and `RndC` use different spaces (`W_raw`, `W_orb`, `W_fix`, and a random closed set). There is no identification of their unknowns via `λ_π`.
- Raw and folded arms have different native ranks; only logs on the **same base** can be pushed to a common quotient.

**Correction:** define `E*_arm` using that arm's own `U_arm`. Define common-log equality only within a explicitly listed compatibility class sharing the identical ordered base and representatives (for example A/B NF, OC, OI, T, and a suitably folded R0). Give C per-arm certificates unless a common base is introduced. Other arms receive independent rank/cost results, not `r*` agreement.

A disagreement must **invalidate and quarantine the affected run as an implementation failure**, not merely void a replicate and continue; dropping disagreeing replicates after seeing the results biases the gates.

### 4. The RNG and planted-target sealing are not reproducible as specified

The protocol freezes BLAKE3 child keys and ChaCha20 for every phase (`:95-102`), while Rust `:1231-1303` uses SplitMix64 with a single u64 seed for generic controls. These are different experiments. SplitMix64 `below` itself is unbiased and correct, but it does not satisfy the manifest.

Also, the comment that every generic-curve attempt consumes exactly two RNG draws is false in general: rejection sampling consumes two accepted field values but a variable number of u64 draws. Log actual draws/bytes, not `2*attempts`.

More seriously, the master key and the `planted` derivation context are public in the draft. A solver with the manifest can reproduce the planted stream, so the scalar is not cryptographically sealed. A bare `BLAKE3(s||salt)` also does not hide a toy-size scalar unless a high-entropy salt is withheld.

**Correction:** implement the specified BLAKE3/ChaCha20 streams everywhere in the experiment and record actual consumed bytes. Generate planted scalars from a separate secret key not available to the solver, publish only a commitment, and reveal the scalar and a withheld 256-bit random blinding value after all solver outputs are frozen; alternatively generate planted targets only after output freeze. The public experiment master must not determine planted secrets.

### 5. H_A5 applies the lower-bound gate in the wrong direction

For H_A5 the prediction is `OI recovery W / OI S1 W ≤ 0.02`. The global rule “support if CI_lo ≥ prediction·(1−δ)” would declare sufficiently **large** recovery cost supportive. Likewise, a kill condition `CI_hi < 0.10` would kill the hypothesis when the entire interval is small.

**Correction:** use an upper-sided gate:

```
support H_A5 iff CI_hi ≤ 0.02   (or a predeclared tolerance 0.02*(1+δ)),
kill H_A5     iff CI_lo > 0.10.
```

Apply the same upper-sided treatment to the “per-iteration W overhead ≤5%” component of H_D1. Split H_D2 into a doubling-ratio band gate and a lower-sided W gate (`support if CI_lo≥1.6`, `kill if CI_hi<1.3`). Give E_A/E_C numerical negative/support thresholds; `≪1` is not a testable prediction.

### 6. C's exact pair-table formula needs the fixed-point case

For a base of N negation-folded x classes and a free diagonal order-3 action, the canonical pair table has `N^2/3` entries. This is valid for A with h=1 and generic nonzero x, and for C only when Frobenius-fixed x classes are excluded.

On C, `x=0` belongs to the line and lifts whenever B is a square. It is Frobenius fixed. If f is the number of fixed x classes retained, Burnside's lemma gives

```
pair entries = (N^2 + 2 f^2)/3,
folded base unknowns = (N + 2 f)/3,
```

not `N^2/3` and `N/3`. Normally f is 0 or 1 here.

**Correction:** preferably exclude x=0 from every C factor base (its subgroup log is zero and it adds no useful unknown), state that the remaining action is free, and then retain `N^2/3`. Otherwise implement and certify the Burnside formulas above. The draft's fixed-point discussion at `:21` must be connected to the exact table construction at `:56`.

## Formula checks that pass

### j=0

`φ(x,y)=(ζx,y)` and the generic full/x orbit sizes 6/3 are correct on the stated prime-order subgroup. The exceptional x=0 orbit has size one in x and two in full points when it exists; the h=1 instance condition excludes it from G.

The Semaev transformation at draft `:24` is correct:

```
S3(ζx1,ζx2,ζx3) = ζ S3(x1,x2,x3)       (a=0, ζ^3=1).
```

Every monomial has x-degree congruent to 1 modulo 3. This is weight-one semi-invariance and hence diagonal zero-set invariance; the Rust S3 formula is the correct general Semaev polynomial.

The transport formula at draft `:17` is also correct. Since `-φP=(ζx,-y)`, the chord slope satisfies `m=-2y/((ζ-1)x)` and `(ζ-1)^2=-3ζ`, yielding

```
x(P-φP) = -ζ^2 (x^3+4b)/(3x^2).
```

Its geometric kernel is `{O,(0,±√b)}`, its degree is 3, and on G it is multiplication by `1-λ`. The identities `1+λ=-λ^2` and `(1-ζ)^2=-3ζ` are correct.

### j=1728

The transport formula at draft `:19` is correct:

```
x(P+ιP) = -i (x^2+a)/(2x),
```

with kernel `{O,(0,0)}`, degree 2, and `(1+ι)(1-ι)=[2]`. The S3 polynomial is even under negating all three x coordinates when b=0.

### `F_p^3` and Frobenius

With `θ^3=c`, c a noncube and p≡1 mod 3, `ω=c^((p-1)/3)` is a primitive cube root and `θ^p=ωθ`. The displayed Frobenius action, stability of `F_p θ`, instability of `F_p(θ+1)`, and fixed space `F_p` are correct.

If `N1=p+1-t`, then

```
N3 = p^3+1-(t^3-3pt),
N3/N1 = p^2+p(t-1)+t^2+t+1.
```

This quotient formula is correct. With n equal to that prime quotient, h=N1, and a nonidentity n-torsion generator, the characteristic equation and `λ_π^3=1`, `λ_π≠1` are correct. Add an explicit `gcd(N1,n)=1` assertion to the implementation even though for these sizes it follows from n being prime greater than 3 (in general `gcd(N1,N3/N1)|3`).

The odd-k proof that x(P)∈F_p implies P∈E(F_p) is correct: otherwise y generates a quadratic subfield inside an odd-degree extension. Together with coprimality to n, this proves `[pcc:unverified]` the structural rank-zero result for W_fix. The draft's exclusion of prime-field Frobenius arms is necessary and correct.

### Pair-table counts for A and B

Using the stated convention—two signed sums for each distinct unordered pair and one doubling per class—NF has

```
2 * N(N-1)/2 + N = N^2
```

entries. A's free diagonal order-3 action therefore gives exactly `N^2/3` entries. B's diagonal order-2 action has N fixed entries, represented by antipodal pairs `{x,-x}`, so its count is correctly

```
(N^2+N)/2.
```

The corresponding deterministic NF/OI table ratio for B is **`2N/(N+1)`**, not exactly 2; add this as an explicit deterministic B gate. The one-unknown stabilised rows `(1+λ)e` and `(1+μ)e` are valid and should be kept.

The C m=3 enumeration—fix a base point `P_k`, probe the three Frobenius images of `R-P_k`, and use a canonical pair table—is structurally consistent, subject to the fixed-point correction above.

## Statistical and endpoint corrections beyond the fatal gate reversal

1. The power formula says σ is the standard deviation of the **paired log-ratio** but includes an extra factor of 2. With that definition, use
   `R=ceil((1.96+1.28)^2 σ^2/ln(1.1)^2)` before the clamp. Retain the factor 2 only if σ is redefined as a single-arm standard deviation with independent paired components.
2. State that all gate CIs are per-hypothesis 95% intervals, or apply a multiplicity rule for panel-wide claims. Do not describe simultaneous support across the table as 95% familywise without adjustment.
3. Do not compute supportive complete-case ratios after discarding censored/failed replicates. Predeclare a paired censoring rule; a censored required arm fails that replicate's positive/end-to-end gate rather than silently improving its apparent distribution.
4. Separate deterministic equalities (table counts and algebraic counts) from t-interval gates. Zero-variance log ratios do not need a t test.
5. The E_A/E_C table predicts `W(rho)/W(IC)≪1`, whereas `:115` declares positive evidence when `CI_lo>1`. These can coexist as negative expectation versus surprise-positive criterion, but label them explicitly as such and freeze numeric thresholds for both outcomes.
6. Full native rank alone is not a common endpoint across arms. Keep the requirements of verified `[pcc:unverified]` logs and all six independently verified holdouts, but compare only costs/ranks whose definitions are compatible.

## Instance and implementation completeness issues

- A/B candidate traces must be deduplicated before “exactly one candidate” tests. Reject infinity among test points and do not rely on three random points as a proof of curve order; the final accepted order must be certified by the selected generator/subgroup checks. Prefer deterministic full order verification at these toy sizes.
- A-unavailable and B-null are supersingular with composite `#E(F_p)=p+1`; the draft does not specify their prime subgroup n, cofactor, generator, or size matching to A-generic. Add those choices before N_B can be reproduced.
- At draft `:49`, “two square roots” should read “the two roots of the relevant characteristic polynomial” (`λ^2+λ+1`, `μ^2+1`, or `λ_π^2-tλ_π+p`) followed by the scalar-multiplication check.
- The public unit examples are correct: `y^2=x^3+1/F_7` has 12 points and `y^2=x^3+x/F_5` has 4 points. The Rust Tonelli–Shanks, deterministic u64 Miller–Rabin witnesses, S3/S4 resultant formulas, quadratic-extension arithmetic/Frobenius, and unbiased `SplitMix64::below` are consistent with their formulas.
- `find_endomorphism_eigenvalue` only checks that the claimed order kills the generator. The experiment must additionally reject infinity and certify the exact prime order n, or the zero/subgroup generator can invalidate the eigenvalue certificate.

## Minimum revision list before a pilot

1. Fix the Rust j=1728 proof text; preserve the draft's correct B formulas.
2. Reconcile affine/S4/square-root costs with the actual implementations and rerun static counter tests (without treating tests as benchmarks).
3. Replace the global common-rank rule with same-base compatibility classes and per-arm C certificates.
4. Implement one frozen RNG specification and genuinely secret planted-target generation.
5. Correct all upper/lower statistical gates and the paired-variance power formula.
6. Exclude or correctly count Frobenius-fixed C base elements.
7. Specify null-arm subgroup construction and exact deterministic B/C table gates.

Until these changes are made, a passing implementation would not establish the stated component hypotheses, and its W ratios and replay certificates would not be comparable under the frozen protocol.
