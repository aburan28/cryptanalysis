# Protocol review: optimized PDP₃ evaluator

**Verdict: BLOCKED — do not freeze the protocol or reveal holdouts yet.** The core resultant algebra is mostly right, and the witness-sign formula in §2 is right, but the declared stream is not exhaustive, the diagonal/target-coincident tables are unspecified and the projective diagonal formula is invalid, A3 can overwrite collisions, and “certified rank” is not a rank definition. Several operation counts also mix M and M-equivalent units. The Rust file is a useful `u64` reference screen, not an implementation of the advertised arms or cost model.

## B1. The G/D/T stream and toy oracle omit valid relations

**Locations:** draft §0 line 11, §1 line 55, §2 lines 63 and 71, §5 line 109, L8; Rust lines 795–850 and 1052–1066.

The draft first promises every `(index multiset, signs)` but then enumerates only

- `8*C(n,3)` distinct-index sign vectors;
- `4*n*(n-1)` doubled-index vectors in which the two repeated signs are equal;
- `2*n` one-term targets.

This omits (1) repeated pairs with opposite signs, which give cancellation relations `R = ±P_k`, and (2) all-equal triples. In particular, `R = ±3P_i` is covered by neither G, the stated D, nor the `x_R in x(F)` probe. A single T hash probe identifies `k` but does not reconstruct all sign/index representations. L8 is therefore false as written. The toy oracle has the same omission, so it cannot catch it. Rust `solve_three_projective`, in contrast, tries all eight signs for every multiset, including exactly-two-equal and all-equal triples.

**Exact correction (preserving the Rust semantics):** define three exhaustive index streams:

```text
G: i < j < k, all 8 signs                    count 8*C(n,3)
E: multiset {i,i,k}, i != k, all 8 signs     count 8*n*(n-1)
H: multiset {i,i,i}, all 8 signs             count 8*n
```

Split E into four nondegenerate D vectors (`2*eps*P_i + delta*P_k`) and four cancellation vectors. Split H into two `±3P_i` vectors and six `±P_i` vectors. A T probe may accelerate target recognition, but emission must include every matching G/E/H representation. Replace the toy-oracle count by

```text
8*C(n,3) + 8*n*(n-1) + 8*n.
```

Keep `mu_D = 4*n*(n-1)/N` for the nondegenerate D class, but separately account for the cancellation and H classes in completeness/yield reports. Add planted `R = ±3P_i`, repeated-opposite-sign cancellations, and all-equal `±P_i` cases. Alternatively, explicitly define a reduced relation set and remove the extra representations from Rust as well; the present hybrid is not byte-comparable.

## B2. Pair/target tables fail precisely on required singular classes

**Locations:** draft §1 lines 25 and 53, §2 lines 67 and 71.

The shared-denominator formula `lambda_s = (s*y2-y1)/(x2-x1)` is invalid for `x1=x2`. The target-table formula is likewise invalid when `x_k=x_R`. These are not optional corner cases: D pairs, `2P_k`, target-coincident relations, and planted T targets are explicitly required.

For projective pairs, setting `V=2*a2` on a diagonal gives `V=0`; for the doubling sign it also gives `U=-a1-4*f(x_i)=0`, hence the invalid projective point `(0:0)`. The test `U = tau*V` then becomes `0=0` for every target entry. The other sign is infinity and must not be treated as an affine root.

**Exact correction:** for `s in {+1,-1}`, use the generic formula only when abscissae differ, and add

```text
rho_-(i,i) = bottom
lambda_i   = (3*x_i^2 + A)/(2*y_i)
rho_+(i,i) = lambda_i^2 - 2*x_i = x(2P_i).
```

For the target table, when `x_k=x_R`, first determine `P_k = eta*R` with `eta in {±1}` from `y`. Then `tau_t(k)=x((eta+t)R)`: emit bottom when `eta+t=0`, and the doubling formula above when `eta=t`. Use the same rules for affine and projective tables. A2-proj must use a valid projective representation of `x(2P_i)` (or a separately marked affine diagonal entry), never `(0:0)`, and must skip infinity before multiplying by a sentinel.

Add explicit planted tests for diagonal pair doubling, `P_k=±R`, `2R=±P_i±P_j`, and a simultaneous projective/affine degeneracy.

## B3. A3's map and probe count do not cover cross-sign collisions

**Locations:** draft Table 1 line 52 and §2 line 68.

`tau_+(k)=tau_-(l)` is possible exactly in target-coincident cases, which the protocol says must be emitted. A single open-addressing `tau -> k` map overwrites one of them. Two probes per pair suffice only if each lookup returns *all* `(k,t)` values; two single-entry maps require four `(s,t)` probes.

**Exact correction:** choose and state one of:

1. one full-value multimap `tau -> list(k,t)`, with two lookups per pair and enumeration of every list entry; or
2. separate `+` and `-` maps, with four lookups per pair and the Table-1 probe cost changed accordingly.

Resolve low-bit bitset hits by full `tau` equality and emit all matching witnesses. “Early exit” in A2/A3 may prune a failed comparison, but must not stop after the first match when another `(s,t)` match remains.

## B4. The algebraic root labels have the opposite sign

**Location:** draft §1 line 24.

With the draft's later convention `lambda_s=(s*y2-y1)/(x2-x1)`, the correct formula is

```text
rho_s = x(P1 + s*P2) = (-a1 - 4*s*y1*y2)/(2*a2).
```

Thus the numerator with `-4*y1*y2` is `rho_+`, not `rho_-`. The displayed `(-a1 ± 4*y1*y2)/(2*a2) = x(P1 ± P2)` reverses the labels. This matters because A2/A3 attach `s` to witnesses.

**Exact correction:** replace the formula by the boxed `rho_s` equation above and use it consistently in pair tables, projective `U_s`, fuzz vectors, and replay certificates. The witness formula itself is correct: if `U=P_i+sP_j`, `W=P_k+tR`, and `U=sigma*W`, then

```text
R = sigma*t*P_i + sigma*t*s*P_j - t*P_k,
```

with coefficient `2*sigma*t` on a D pair. Independent verification must still be retained.

## B5. Correct the operation ledger and its units

**Locations:** draft §1 lines 23–25, 28, 32, 39–42, Table 1.

Under the draft's own convention that A includes negation and S is separate from M:

- S3 setup is **3M+2S+8A**, not `7A`.
- The formal resultant is **7M+1S+4A**, not `3A` (the final subtraction was omitted).
- `R_lin(a,b)` is **4M+2S+2A** from unfactored inputs, not simply `4M`.
- The generic shared-inversion pair/target table cost **5M+2S** is correct: 3M amortized batch inversion, 2M for the two slopes, and 2S. A diagonal/singular branch that constructs only one finite root instead costs **4M+2S** and must be accounted separately under B2.
- Generic quartic setup is **30M+3S** schoolbook, or **27M+3S** with 6M Karatsuba multiplication. Only after pricing `S=M` are these `33M` and `30M` M-equivalent. State which unit Table 1 uses.
- Case-(ii) quadratic setup is **10M+2S+6A** (`a0^2`, `a1*a0`, `a1^2`, then nine coefficient products), i.e. 12M only in M-equivalent units. Evaluation remains **2M+2A**.
- Consequently raw A0 is **13M+5S+20A** when both S3 triples and the resultant are charged.

Do not mix M-equivalent setup figures with separate M/S per-triple figures in support gates. Record setup additions as well as multiplies if the baseline-floor rule includes A.

## B6. Degree-drop algebra needs explicit hypotheses; L9 is misstated

**Locations:** draft §1 lines 30–36 and §8 L2/L3/L9.

The identities `R_f=b2*R_lin(a,b)` and `R_f=a2*R_lin(b,a)` are correct. The both-leading-coefficients-zero affine test is correct only when both linear polynomials are nonconstant; in scope this follows from `a1=-4*f(x1)` and `b1=-4*f(x3)` being nonzero. “Common root” for the generic resultant should mean over the algebraic closure unless `D != 0`, in which case the displayed root is in `F_p`.

L2's “roots are exactly `x(P1±P2)`” additionally needs `x1 != x2`; otherwise the polynomial is linear, with one affine root and one projective root at infinity. L9 currently concludes only `x_a=x_c or x_R=x_a`, omitting the second pair element.

**Exact correction:** state the nonzero-linear hypotheses in L3(iv), the `a2 != 0` hypothesis in L2's two-affine-root corollary, and replace L9's conclusion by

```text
x3 in {x1,x2} OR x_R in {x1,x2}.
```

The proof uses equality of the two root sets, odd group order (so division by 2 is valid), and distinct factor-base abscissae. Update L8 together with B1.

## B7. “Certified rank” is not the number of verified coordinates

**Location:** draft §2 line 75.

`#{i : ell_i*P=P_i}` counts correct coordinates, not matrix rank. Partial correct coordinates do not certify any particular rank, although a full verified solution vector does certify solvability.

**Exact correction:** define

```text
r = rank_{F_N}(A)
```

for the independently group-law-verified relation matrix `A`, and retain a pivot/RREF or elimination certificate. The common gate is `r=n` **and** verification of the complete recovered vector `ell`. Keep adaptive target collection when `r<n`; `T ≈ (n+20)/(mu_G+mu_D)` is an expectation heuristic, not a rank guarantee.

## B8. The natural-yield “exact” test needs an independent target model

**Locations:** draft §2 line 75 and §5 line 105.

The incremental walk `R_(t+1)=R_t+P` does not produce independent uniform targets, so Poisson counts are not an exact sampling consequence. This does not affect relation soundness, but it invalidates the stated exact statistical calibration.

**Exact correction:** for the natural-yield control, draw independent uniform target scalars from the frozen target stream (all arms receive the same points), or replace the exact Poisson test with the appropriate finite-population/permutation procedure for a randomized nonreplacement design. The incremental walk may remain a separately reported timed collector, with Poisson used only as a heuristic there.

## B9. Rust/protocol coverage and counted costs are not yet aligned

**Locations:** Rust lines 27–49, 389–465, 467–538, 723–852; draft §§1–4.

The Rust module has sound useful reference pieces, but it does not implement the advertised comparison:

- arithmetic is canonical `u64` `% p`, not `Fp<const L>` Montgomery CIOS; L=2/4 ladders are absent;
- `Ops` has no square or equality columns and charges squaring as multiplication, so it cannot check the draft's M/S/E ledger;
- `TargetTable`/`PairTable` store S3 coefficients, not the A2/A3 root tables;
- `quotient_horner` divides an S3 quadratic for the two-summand solver, not the S4 quartic quotient used by A1;
- `s4_coefficients_from_precomputed` performs the naive 18M P/Q/W construction plus 18M convolution (36M total), not the stated 30M+3S or 27M+3S setup;
- A2-aff, A2-proj, A3, rank/descent, and the optimized witness-recovery path are absent; three-summand recovery currently brute-checks eight signs after resultant zeros.

**Exact correction:** designate this module explicitly as a toy/reference oracle, and make implementation of the production arms and counted M/S/I/E instrumentation a pre-freeze feasibility gate. Add Rust tests mirroring B1–B4 rather than relying only on the current four-point, single-target fixture. The existing exact-root fallback on resultant zeros is sound and should remain the reference oracle.

## Checks that are otherwise consistent

The S3 coefficient formulas and discriminant identity are correct. The displayed formal resultant and one-sided degree-drop factorizations are correct. Generic quartic Horner evaluation is correctly charged at 4M+4A, and quadratic evaluation at 2M+2A. The D-yield asymptotics and `3N/8` / `nN/8` leading-order visit counts follow from the stated nondegenerate G/D model, but they do not repair the missing exhaustive classes. No benchmark or experimental validation was performed for this review.
