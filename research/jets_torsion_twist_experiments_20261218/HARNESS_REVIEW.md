# Adversarial review: prime-field short-Weierstrass harness

Scope: static reading only; every numeric claim below was derived by hand and is tagged [pcc:unverified] where it depends on arithmetic I did not execute. Categories: **[defect]** = wrong output; **[accounting]** = correct but cost model is ambiguous or inflated; **[claim]** = documentation asserts something the code does not establish.

## Severity-ranked findings

### F1 — Critical [defect]: `add_jets` diagonal branch is wrong by a factor 2

The comment says the differential of the group law at (P,P) "adds the two input directions". The sum is right; the scale is not. For a commutative group law μ and translation τ, dμ₍P,P₎(v,w) = dτ_P(v)+dτ_P(w) = dτ_P(v+w), and since [2] = μ∘Δ, d[2]_P(u) = 2·dτ_P(u). Hence dμ₍P,P₎(v,w) = ½·d[2]_P(v+w). Equivalently: the secant slope between P and P+εv is λ_t + (ε/2)·dλ_t(v) (midpoint rule), so the slope jet at the diagonal must carry **½·dλ_t(v+w)**. The code's `combined` jet carries the full dλ_t(v+w), then subtracts the original `lhs.x + rhs.x` — matching neither d[2](v+w) nor ½·d[2](v+w).

Independent oracle: the invariant differential ω = dx/y is translation-invariant, so for tangent inputs, at and off the diagonal,
  x₃′·y₁·y₂ = y₃·(v_x·y₂ + w_x·y₁).

Counterexample on the test curve y² = x³+2x+3 over F₉₇, P=(3,6) [pcc:unverified]:
- λ_t = 29·12⁻¹ = 29·89 ≡ 59; 2P = (80,10); tangent direction u = (1,59) (check 2·6·59 ≡ 29 = 3·9+2). dλ_t(u) = (18·12 − 29·118)/144 ≡ 92·47⁻¹ = 92·64 ≡ 68.
- `add_jets((P;u),(P;0))`: truth x′ = (y₃/y)·1 = 10·6⁻¹ = 10·81 ≡ **34**, y′ = **32**. Code: x′ = 2·59·68 − 1 ≡ **69**, y′ = 68·(3−80) + 59·(1−69) − 59 ≡ **5**. The code's output is not even on the curve to first order: 2·10·5 ≡ 3 but (3·80²+2)·69 ≡ 93·69 ≡ 15, i.e. `equation_jet(out.x,out.y).derivative ≠ 0`.
- `add_jets((P;u),(P;u))` must equal the doubling jet d[2](u) = (x′=68, y′=64). Code gives x′ = 2·59·(2·68) − 2 ≡ **41**, y′ ≡ **10**, again non-tangent (6 ≠ 30).

Why the tests miss it: `diagonal_addition_jet_is_the_differential_of_doubling` compares two calls whose combined direction is 3 in both cases; the code is linear in v+w and the y-formula's asymmetry cancels for tangent inputs, so the test is a tautology. `doubling_jets_include_slope_derivative…` checks values only.

Fix (no counted op needed for ½):
```rust
let mut slope = numerator.div(&self.fp, denominator)?;
if same_x {
    let half = (self.fp.modulus() >> 1) + 1; // 2^{-1} mod p
    slope.derivative = self.fp.mul(slope.derivative, half);
}
```
Also: the chord map does not extend to A⁴ at the diagonal, so the diagonal branch is only meaningful for inputs tangent to E (2y·y′ = (3x²+a)·x′). Either check both inputs and return `None`/a new error, or document that non-tangent diagonal inputs are undefined (with the current y-formula the answer would also depend on which argument is `lhs`). The doc sentence "this is not a value-only tangent approximation" is currently false at the diagonal.

### F2 — High [defect for experiments]: `SplitMix64::point` is not uniform on E(F_p)

`points_with_x(x).first()` always returns the Tonelli–Shanks principal root; the sign of y is never randomized. The sampler covers at most ~half of the affine points, and the covered half is an implementation-dependent set (it changes if the nonresidue search or sqrt algorithm changes). Any experiment that samples factor bases, walk starts, or targets this way is systematically biased, and "random-matched" comparisons would be matched against a non-uniform distribution.

Fix (exactly uniform on E(F_p)∖{O}, each point probability 1/(2p)):
```rust
pub fn point(&mut self, curve: &ShortWeierstrass) -> AffinePoint {
    let fp = curve.field();
    loop {
        let x = self.below(fp.modulus()).unwrap();
        let sign = self.next_u64() & 1;
        if let Some(y) = fp.sqrt(curve.rhs(x)) {
            if y == 0 { if sign == 1 { continue; } return AffinePoint { x, y }; }
            return AffinePoint { x, y: if sign == 1 { fp.neg(y) } else { y } };
        }
    }
}
```
Additionally make `points_with_x` return roots in ascending order so the stream of sampled points does not depend on sqrt internals.

### F3 — High [defect: verification soundness]: `RelationWitness::verify` accepts forgeries

`verify` only folds `curve.add` over `summands` and compares with `sum`. It never checks that summands or `sum` are on the curve or canonically reduced. Forgery: `RelationWitness { summands: vec![AffinePoint{x:1,y:1}], sum: Point::Affine(AffinePoint{x:1,y:1}) }` verifies `[pcc:unverified]` on the test curve although (1,1) is off-curve (1 ≠ 6). The empty witness `summands: []`, `sum: Infinity` also verifies. Fix: require every summand and the claimed sum to pass `contains` with `x,y < p`, require `summands.len() ≥ 1` (or make the protocol state the minimum), then fold. The same validation belongs at the entry of `enumerate_two_summand_witnesses`.

### F4 — Medium [defect: representation]: non-canonical values break equality-driven control flow

`AffinePoint`, `Jet::variable`, `Jet::constant`, `Polynomial::new`, and `ShortWeierstrass::{a,b}` all accept unreduced `u64`s, but branching uses raw `==`:
- `add`: P = (3,6), Q = (100,6) over F₉₇ are the same point; `p.x == q.x` is false, `slope_den = 0`, `inverse` returns `None`, and the code **panics** at `expect("distinct abscissae")`.
- `add_jets`: same inputs return `None` ("vertical"), which is wrong (it is a doubling).
- `Polynomial::new(vec![1, 97])` over F₉₇ reports degree 1 for a constant; `div_rem` with such a divisor returns `None`.
- `Point`'s derived `Eq/Hash` and `enumerate_two_summand_witnesses`' `sum == target` silently miss matches.
- `pub a, pub b` can be mutated after the discriminant check.

Fix: make `AffinePoint`/`Jet`/`Polynomial` coefficients private with constructors that take `&Fp` and reduce; make `a,b` private with getters; or at minimum canonicalize at the top of `add`, `add_jets`, `verify`.

### F5 — Medium [accounting]: cost-model boundaries are undefined

None of these are wrong outputs, but a frozen protocol must fix them before counts are reported:
1. **Construction and validation are counted**: `ShortWeierstrass::new` performs 2M+2S+1A; `point()`/`contains()` perform 2M+1S+2A per check. Either `reset_counts()` at the end of `new` or document that validation is in scope.
2. **Inversion double-representation**: `inverse` ticks `inversions` *and* ~1.5·log₂p M/S inside `pow`. Summing the struct fields double-counts. Fermat inversion also charges I ≈ 96 M/S at 64 bits, versus ~15–30 for EEA, which skews any affine-vs-projective or I/M-ratio comparison. Decide: atomic I (uncounted internals, with a stated I/M ratio) or counted internals with `inversions` as a tally only.
3. **Small-constant multiplications** (·2, ·3, ·4, ·27) are charged as M: doubling is 4M+2S+1I here vs. the conventional 2M+2S+1I.
4. **`sqrt` overcharges**: an unconditional Legendre exponentiation precedes the root computation (for p ≡ 3 mod 4 the second exponentiation could be replaced by one squaring check), and for p ≡ 1 mod 4 the quadratic nonresidue is re-searched on every call, each probe a full exponentiation. Expect 2–5× the reference cost; cache the nonresidue in `Fp` (a `Cell<Option<u64>>`) and replace the pre-check with a post-check. Add `legendre`/`sqrt` tallies; today they are indistinguishable from point arithmetic.
5. **Jet derivative arithmetic** lands in the same counters as value arithmetic; "field ops per group op" measured through jets is inflated ~3×. Use a dedicated `Fp` for jets or a mode flag.
6. **Separate counters**: the twist's `Fp` is a new instance; sampler costs (`rng.point` → Legendre/sqrt) land in the curve's counter. State which counters an experiment reports.
7. `enumerate_two_summand_witnesses` is Θ(n²) inversions; any claimed relation-finding advantage must be priced against this baseline *and* against a Pollard-rho/BSGS run through the same counter on the same instances. The harness makes no cryptanalytic claim, which is correct; forthcoming protocols must not inherit an implicit one from "S3 vanishes" (see F8).

### F6 — Low [claim]: "independent" child streams

`child(stream)` yields distinct seeds (both maps are bijections), but SplitMix64 with a fixed gamma is a single 2⁶⁴-cycle: every child is the parent stream at some offset, and `child(0)`'s seed equals the parent's most recent output. Determinism holds; independence is not established. Reword to "distinct, deterministic", or split with a fresh odd gamma per child. `field_element` has bias p/2¹²⁸ (fine, but `below(p)` is exact and cheaper). The draw count of `below` is variable — do not claim "exactly N draws".

### F7 — Low [defect, edge]: u64 scalars/orders near 2⁶⁴

`Fp` admits p up to 2⁶⁴−59 (used in a test), where Hasse allows #E up to p+1+2√p > u64::MAX. `point_order` and `scalar_mul` cannot represent such scalars. Document p < 2⁶² or use u128 scalars.

### F8 — Low [claim]: S3 vanishing is only necessary over F_p

`semaev_s3_values(x1,x2,x3) == 0` does not imply an F_p-rational relation: if some xᵢ has non-square rhs, the roots correspond to twist points. The code correctly separates S3 from `verify`; protocols must never treat a root as a relation without `verify`.

### Test-design weaknesses (Low)
- `addition_jets_match_an_explicit_directional_derivative` re-derives the implemented formula (regression value only).
- `doubling_jets…` uses `if let Some(two_torsion)` — passes vacuously if none exists; assert existence (#E = 100 is even, so one should exist [pcc:unverified]) or use b = 0 so (0,0) is 2-torsion.
- No test asserts exact operation counts, so accounting regressions are invisible.

## Checked and found correct

- `Fp::{add,sub,neg,mul,square,pow}`: u128 intermediates, unreduced inputs handled; `inverse(0) = None`.
- Tonelli–Shanks: invariant ord(t) | 2^{m−1} holds, so `assert!(i < m)` and `m−i−1` never underflow; p ≡ 3 mod 4 shortcut correct given the Legendre pre-check.
- `is_prime`: trial division to 37 plus the 7-base deterministic Miller–Rabin set for n < 2⁶⁴ with the standard skip-on-zero convention.
- Group law: infinity, vertical (P + (−P)), 2-torsion doubling, chord/tangent formulas, `scalar_mul`, `point_order`.
- Twist: a·d², b·d³ is the model y² = x³ + a d²x + b d³, isomorphic over F_p(√d) via (x,y) ↦ (dx, d^{3/2}y); discriminant scales by d⁶.
- S3: with s = x₁+x₂, π = x₁x₂, expanding (π−a+s·x₃)² − 4(πx₃+b)(s+x₃) gives c₂ = s²−4π = (x₁−x₂)², c₁ = 2(π−a)s − 4πs − 4b = −2[(x₁+x₂)(x₁x₂+a)+2b], c₀ = (π−a)² − 4bs — matching the code and the standard form. Degenerations: x₁ = x₂ gives the linear polynomial with root x(2P); 2-torsion x gives a nonzero constant (no affine 2P). Both are correct behavior.
- `Polynomial::{evaluate, derivative_mod, mul, div_rem}`: leading coefficient is cancelled exactly each round, so degree strictly decreases; zero/short-dividend cases right.
- `below`: threshold 2⁶⁴ mod u, unbiased.

## Additional tests required before freezing a protocol

**Planted (known-answer) tests**
1. Jet KATs from F1 on (97,2,3), P=(3,6): `add_jets((P;1,59),(P;0,0)) = ((80;34),(10;32))`; `add_jets((P;1,59),(P;1,59)) = ((80;68),(10;64))` [pcc:unverified]. Independently code the doubling jet (λ, x₃ = λ²−2x, y₃ = λ(x−x₃)−y over dual numbers) and assert `add_jets(u,u)` equals it for every affine non-2-torsion point of the curve.
2. Tangency oracle: for every pair of affine points with tangent directions (x′ = 1, y′ = λ_t·x′; x′ = 0 at 2-torsion), `equation_jet(out.x,out.y).derivative == 0` whenever `add_jets` returns `Some`.
3. Invariant-differential oracle: x₃′·y₁·y₂ ≡ y₃·(v_x·y₂ + w_x·y₁) for all pairs, including the diagonal and sums landing on 2-torsion (then x₃′ = 0).
4. Point-count KATs: y² = x³+x over p ≡ 3 mod 4 and y² = x³+1 over p ≡ 2 mod 3 have exactly p+1 points; #E + #E^twist = 2p+2 for several (p,a,b); twist fibers: rhs_E(x) = 0 ⇔ rhs_{E′}(dx) = 0, otherwise Legendre symbols are opposite.
5. Op-count KATs after `reset_counts`: one generic add on F₉₇ = 8M, 7S, 1I, 6Sub, 0A (2M+1S plus 6M+6S from 95 = 0b1011111); one doubling = 4M+2S+1I+1A+4Sub; one sqrt for p ≡ 3 mod 4 [pcc:unverified]. Assert `Fp::new` leaves counts at zero and decide whether `ShortWeierstrass::new` does.
6. Forgery tests for F3: off-curve single summand, non-canonical `sum`, empty witness — all must fail.
7. Non-canonical inputs after F4: `point(100,6) == point(3,6)`; `add` never panics on equal-mod-p abscissae.
8. Tonelli over p with large 2-adic valuation: 257, 7681, 12289, 40961, 65537 — all squares round-trip; verify `sqrt` on a nonresidue returns `None` without panicking.
9. Sampler coverage: 20 000 draws with a fixed seed on the 100-point curve hit every affine point and both signs of every x-fiber, with per-point counts within a stated tolerance of 200 [pcc:unverified]. The current code fails this by construction.
10. SplitMix64 KAT: seed 0 first output 0xE220A8397B1DCDAF [pcc:unverified]; fixed-seed snapshots of the first 8 sampled points so that sqrt changes are caught.

**Random-matched (seeded, property) tests**
11. Group axioms on random triples: associativity, commutativity, (m+n)P = mP+nP, (mn)P = m(nP), ord(P) | #E (small p, exhaustive #E).
12. S3 converse: for random rational P₁,P₂, the roots of S3(x₁,x₂,·) are exactly {x(P₁+P₂), x(P₁−P₂)} (double root iff 2P₁ = O or 2P₂ = O); check via exact `div_rem` by (X − r). Also: for random x₁ with non-square rhs, verify that S3 roots do *not* yield `verify`-able relations.
13. Jet associativity/chain rule with tangent inputs: `add_jets(add_jets(P,P),P) == add_jets(P,add_jets(P,P))`, and `add_jets(P,Q) == add_jets(Q,P)`.
14. Polynomial identity q·d + r = f with deg r < deg d on random f,d; `derivative_mod` Leibniz rule.
15. Baseline anchoring: on the same seeded instances, record BSGS/Pollard-rho op counts through the same `Fp` counters, with sampling and validation either excluded or included consistently, before any protocol result is interpreted.
16. Determinism across runs: identical seeds → identical op counts and outputs; forbid `HashMap`/`HashSet` default `RandomState` iteration in forthcoming experiment code.

## Verdict

**Acceptable for frozen experiments after listed fixes.** In its current state the harness is acceptable only for unit-tested value-level arithmetic (field, group law, S3, polynomials, Tonelli–Shanks, primality). The first-order jet layer is wrong at the diagonal (F1), the random point sampler is biased (F2), and witness verification is unsound against forgeries (F3); these are correctness defects, not pricing issues, and must be fixed. F4 (canonicalization) and F5 (an explicitly chosen and documented cost model, including inversion and sqrt treatment and counter scope) must be settled before any operation count is reported. F6–F8 are documentation or claim corrections. No cryptanalytic conclusion of any kind is supported by this module as written, and none should be drawn until tests 1–16 pass with a frozen seed set.
