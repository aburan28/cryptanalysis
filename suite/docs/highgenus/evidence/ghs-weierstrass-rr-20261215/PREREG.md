# Pre-registration: explicit descended Weierstrass model `Y² = f(t)` for the GHS `F_{p^6}` cover (study `ghs-weierstrass-rr-20261215`)

Frozen 2026-12-15, **before any run that could become evidence**. Successor to
the merged cover study [`../ghs-cover-fq6-20261208/`](../ghs-cover-fq6-20261208/README.md)
(PR #2940, merge commit `70e80c94b`), which established the cover as feasible
and left exactly this piece open in
[`problems/ghs-fq6-explicit-genus3-model.md`](../../../../../problems/ghs-fq6-explicit-genus3-model.md).
Nothing below may be edited after the first evidential run; a change needs a
dated amendment stating what it replaces and why, made before the outcome it
affects. Everything is `[pcc:unverified]`.

**This study reports no ratio, speedup, distance-to-rho or A/B number.** It is a [pcc:unverified]
correctness and feasibility deliverable. A working model plus a verified
round-trip makes a measurement *possible*; it is not one. Any comparison is a
separate pre-registered study and, if it reports distance-to-rho, must pin the
planted subgroup order `N` across its ladder (owner-approved 2026-12-15).

## The obstruction being cleared

For `E/F_{p^6} : y² = x(x−α)(x−α^{p²})` the cover `H/F_{p²}` is the `(Z/2)³`
fibre product of the three Frobenius conjugates. Its ι-fixed (Weierstrass)
points need `e₁ = e₃ = 0`, forcing `e₂ = −G₂(x)/2` (R1), `x³N(x)² = 0` (R3) and
`e₂² = G₂b(x)` (R2). At `x = αᵢ`, `G₂b(αᵢ) = 0` while `G₂(αᵢ) ≠ 0` — a
contradiction. So **only `x = 0` is an affine ι-fixed point and 7 of the 8
Weierstrass points lie at infinity** in that chart, which is why `f(t)` cannot
be read off the affine symmetric model.

## What the scratch feasibility step established (disclosed, excluded from every result)

Scratch, never a study seed, Python, no repo imports
(`/tmp/.../ghs-rr/probe_q.py`), on the committed `p=5` fixture instance:

1. `G₂ = Σgᵢ`, `G₂b = Σ_{i<j}gᵢgⱼ`, `N = ∏(x−αᵢ)` have every coefficient in
   `F_{p²}` — an independent re-derivation of what the merged Rust reports.
2. The quotient curve `Q : ((e₂²−G₂b)/2)² = (G₂+2e₂)·x³N²` has **affine
   `#Q(F_{25}) = 25`**, i.e. `25 + 1 = 26 = p²+1`: genus-0-consistent, so the
   `Q` equation is correct.
3. `(x,e₂) = (0,0)` lies on `Q`, so `Q` has a `k`-rational point and
   `Q ≅ P¹` over `F_{p²}`. **A rational parametrisation therefore exists.**

So the predictions below are **not blind** for the existence of a
parametrisation at `p=5`. They are blind for its construction, for `f(t)`, for
the round-trip, and for every other prime.

## Construction under test (the method, fixed now)

`Q → P¹_x` has degree 4 (`[Q:k(x)] = 4`), is unramified outside
`{α₀,α₁,α₂}` and has ramification `2+2` over each. Riemann–Hurwitz confirms
this and nothing else: `2·0−2 = 4(2·0−2) + R` gives `R = 6 = 3 × 2 × (2−1)`.
With `Q ≅ P¹_t`, the degree-4 map `t ↦ x` is `x(t) = A(t)/B(t)`,
`A,B ∈ F_{p²}[t]` of degree `≤ 4`, and the `2+2` pattern forces the

> **three-squares condition:** `A(t) − αᵢ·B(t) = cᵢ·qᵢ(t)²` for `i = 0,1,2`,
> with `qᵢ` quadratic and `σ` permuting the `qᵢ` cyclically (`q₁ = σ(q₀)`,
> `q₂ = σ²(q₀)`), so `q₀ ∈ F_{p^6}[t]` determines all three.

Given `(A,B)`, `e₂(t)` follows from `Q`, and then
`f(t) = ` the numerator of `G₂(x(t)) + 2e₂(t)` with square factors cleared,
because **the Weierstrass points are exactly the zeros of `G₂+2e₂` on `Q`**
(the hyperelliptic map is `Y² = G₂ + 2e₂`). The Möbius freedom in `t` is fixed
by a stated normalisation before solving.

## Gates (the pass conditions, frozen)

* **W0 Three-squares.** For the produced `(A,B)`: `A − αᵢB = cᵢqᵢ²` exactly, for [pcc:unverified]
  all three `i`, with `deg qᵢ = 2`, and `q₁ = σ(q₀)`, `q₂ = σ²(q₀)`.
* **W1 Degree.** `deg f ∈ {7,8}` and `f` squarefree, so the model is genus 3.
* **W2 Field.** Every coefficient of `f` lies in `F_{p²}` (not merely in `F_{p^6}`).
* **W3 Point count — the construction-independent gate.** Counted from `f`
  alone and **not** from `E`: `#H_f(F_{p²}) = Σ_{t∈F_{p²}}(1+χ(f(t))) + ∞-points`
  (by `deg f` parity and the leading coefficient's quadratic character) must
  equal **`p²+1`**, equivalently Frobenius trace `a₁ = 0`. This is the analogue
  of the merged study's E-independent `#H(F_{p²}) = p²` check: a wrong `f`
  fails it.
* **W4 Jacobian order.** `#Jac(H_f)(F_{p²})` from the genus-3 L-polynomial
  (counts over `F_{p²}`, `F_{p⁴}`, `F_{p^6}`) equals `#E(F_{p^6})` as computed
  independently on `E`. This is the first genuinely independent recomputation of
  the divisibility, which the merged study could only assert via the
  decomposition identity.
* **W5 Round-trip.** A planted `(P, Q = dP)` on `E(F_{p^6})` transfers to
  `Jac(H_f)(F_{p²})` and `d` is recovered by Mumford/Cantor arithmetic on the
  explicit model, verified against the planted `d`.

## Predictions (ranges, frozen)

* **P1** W0–W3 hold for every non-degenerate instance at `p ∈ {5,7}`.
* **P2** `deg f = 8` (the `x`-line's `∞` is not a Weierstrass point here, since
  all three `gᵢ` have odd degree 3 and the all-equal sign pattern gives one
  `F_{p²}`-point above `x=∞`), with `deg f = 7` the admissible alternative.
* **P3** W4 holds at `p = 5` and `p = 7`.
* **P4** W5 holds wherever W1–W4 hold.

## Kill criteria

* **K1** Any of W0–W5 fails for a non-degenerate instance → report the failure
  as measured, do not retune the method to fit.
* **K2** If no `(A,B)` satisfying W0 can be produced, state the blockage
  precisely (which step, which obstruction) and report it as a **null result**
  with its evidence. Do **not** substitute a different curve, a different field,
  or a weaker gate.

## Scope and method constraints

* Toy / synthetic public parameters only; `p` a small odd prime.
* Rust in `suite/src/highgenus/`, through the repository's tested native
  tooling rather than scratch arithmetic, with unit tests and no new clippy
  warnings in touched files.
* Anything load-bearing gets an independent Python re-derivation, as
  `#E(F_{5^6})` did in the merged study.
* research-kb queried before any novelty claim; if unreachable, **no novelty
  claim is made**.
* No asymptotic, speed or comparison claim of any kind.
