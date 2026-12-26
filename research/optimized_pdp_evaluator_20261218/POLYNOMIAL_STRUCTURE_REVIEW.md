# Review of `POLYNOMIAL_STRUCTURE_DRAFT.md`

## Verdict: REVISE

The core Semaev-polynomial formulas are sound: the displayed `S₃`, the degree recursion, the discriminant identity, the diagonal degree drop, and the stated CM scaling for `a = 0` are correct. The design is not yet a mathematically consistent, implementable pre-registration. The following are blocking issues.

## Blockers

### 1. C2 confuses projection size with decomposition count

**Lines 65, 71, and 159.** The claim

> `deg E₁ = number of decompositions`

is false. Since `f` is squarefree and `E₁` generates the elimination ideal, `E₁` is the factor of `f` whose roots are the **distinct participating `x₁`-coordinates**. Several decompositions can have the same `x₁`, and one decomposition can also contribute with multiplicity. Thus, in general,

`deg E₁ = # {x₁ : ∃ x₂,…,x_m solving the system}`,

not the number of decompositions (with or without multiplicity). The identity `E₁ | f` and recovery by `gcd(R₁,f)` are plausible under the stated split/squarefree membership setup, but the degree assertion and every yield/cost use of it must be corrected.

### 2. The headline exponent prediction uses the wrong baseline

**Lines 13, 39, and 164.** B1 costs `Θ(|F|^{m−1})`, so with `|F| ≈ p^{1/m}` its reference exponent is

`e_B1 = (m−1)/m`.

Consequently, a rho/B1 cost ratio has generic scale `p^{1/2 − 1/m}`, not `p^{1/2}`. For `m = 2`, B1 and rho both have exponent `1/2`; for `m = 3`, the ratio exponent is `1/6`, not `1/2`. The statement that rho beats every IC variant by a factor growing like `p^{1/2}` `[pcc:unverified]` therefore contradicts the draft's own B1 model. State all reference exponents explicitly and correct the overall prediction and any exponent-gate interpretation that used this ratio.

### 3. The `f_bin` factor-base sampler almost always produces an empty base

**Line 23.** For `d | p−1` and uniformly random nonzero `c`, `x^d−c` splits with probability only `d/(p−1)`; otherwise it has no roots in `F_p`. This is especially fatal at the intended sizes `d ≈ p^{1/m}`. Sampling must instead choose `r ∈ F_p^*` and set `c = r^d` (or explicitly rejection-sample and charge/log the rejections), yielding the root coset `r·μ_d`. The actual number of curve points, not merely the polynomial degree, must remain the recorded factor-base size.

### 4. C6's degeneracy-rate and repeated-root claims are false

**Lines 121 and 163.** Repeated-variable decompositions are not confined to special targets, and their natural-target frequency is generally not `O(1/p)`. For example, decompositions containing a repeated pair have roughly `|F|^{m−1}/n` incidence scale, hence probability on the order of `p^{−1/m}` at the chosen factor-base size, up to constants depending on `m`, signs, and permutations. For `m = 2`, `R = ±2P` with `P ∈ F` already has probability `Θ(|F|/n) = Θ(p^{−1/2})`, not `O(1/p)`. Planted targets can also be degenerate unless sampling explicitly forbids it. Replace the `≤10/p` prediction and “repeated roots only on S targets” with separate formulas for 2-torsion/singular-locus hits and repeated-summand decompositions, stratified by target class.

### 5. C3 overstates what mixed volume sizes, and G2 counts the wrong solution set unless qualified

**Lines 77–83.** Mixed volume bounds/counts isolated solutions in the algebraic torus `(F_p^*)^m` for generic coefficients with fixed support. It does not by itself count affine solutions on coordinate hyperplanes, nor does it imply that sparse-resultant or Macaulay **matrix dimensions** are “sized by MV.” Sparse-resultant degree is governed by mixed volume; matrix row/column counts still depend on the chosen resultant construction or Macaulay polytopes and degree.

The mechanism and verification must therefore be split into: (a) a torus solution-count prediction, including multiplicity and degenerate-support handling; (b) a separate accounting of coordinate-hyperplane solutions if affine quotient dimensions are used; and (c) explicit matrix dimension formulas. G2 must specify torus versus affine counts and generic coefficients over an algebraic closure (or a sufficiently large field), rather than comparing unqualified finite-field counts with MV.

### 6. The C1 regularity/rank observables are not pinned down sufficiently for a pre-registered gate

**Lines 53–55.** `rank_semireg(M_D)` is undefined for these zero-dimensional Boolean/membership systems. A naive Fröberg prediction for the non-field equations alone is not applicable once `b²−b` or `f(x_i)` and their syzygies are included. Specify the exact Hilbert-series/reference-rank construction, whether field equations are included, coefficient truncation degrees, and treatment of rows beyond the predicted rank.

Likewise, “XL returns a Gröbner basis” needs an operational termination certificate, not merely a stopping heuristic. Finally, dense XL arithmetic is not generally determined by `(#columns)^ω` alone: row count and matrix dimensions enter the multiplication/rank cost. Replace the cost expression with the actual dense-matrix cost formula (and a separately identified sparse solver model if used). Without these definitions, `D_reg`, `ρ_D`, and the C1 cost comparison are not reproducible observables.

### 7. The certified-rank target is inconsistent with the symmetry/torsion constructions

**Lines 45, 103–107, 135, and 152.** `r* = |C|` counts only factor-base orbit columns, while C5 explicitly introduces torsion bookkeeping columns. It is then unclear whether full rank means `|C|`, `|C|` plus bookkeeping columns, or rank after known torsion logs have been eliminated. Also, variants using different `H` have different `|C|`, so `r*` is not numerically “common” across variants.

Define one column space per variant, state exactly how torsion logs are handled, and define certified rank as full rank of that stated column space. If exact rank rather than full-column-rank success is certified, L6's pivot lower bound must be supplemented by a spanning/nullspace upper-bound certificate. This is required before S3 can certify the claimed comparison.

### 8. The exponent and holdout gates do not currently support their statistical claims

**Lines 129, 133, 137, and 143.** Four details must be fixed before implementation:

1. Define the exponent contrast as `δ = e_B1 − e_struct`; the claimed `0.05` improvement `[pcc:unverified]` requires the confidence interval for `δ` to lie at or above `0.05`, not merely to exclude zero.
2. Specify the bootstrap resampling unit and fitting model (target, curve instance, rung, and treatment of multiple curve families). A bootstrap over targets alone cannot certify variation across curves or rungs.
3. Extrapolated `EXT` totals cannot be treated as measured rung costs in an exponent fit. Either exclude them from confirmatory fits or pre-register a separate, explicitly model-dependent extrapolation analysis.
4. B cannot remain a holdout if unregistered exploratory probes are repeatedly selected and then “replicated on B with fresh seeds.” Fresh seeds do not remove adaptive selection on B. Use an untouched final holdout for every exploratory confirmation, or include the full adaptive search in the multiplicity accounting.

## Additional required corrections

- **Lines 103 and 162:** the listed symmetry sizes `{2,4,6,12}` omit the possible order-8 group generated by the order-4 CM automorphisms and a rational 2-torsion translation on a `j = 1728` curve. Use the actual generated group and its orbit sizes rather than this list.
- **Lines 59 and 135:** state whether yield counts ordered point tuples, unordered point decompositions, or `x`-only solutions. The displayed asymptotic `N_F^m/(m! n)` is generic for unordered point decompositions and, after sign lifting, generic `x`-only solutions, but collisions, stabilizers, 2-torsion, and repeated variables require lower-order corrections; the planted sampler must use the same convention.

No benchmark results are assumed or required by this review.
