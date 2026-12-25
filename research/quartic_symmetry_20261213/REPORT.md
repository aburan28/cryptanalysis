# Exact Frobenius polynomial of the stored P-256 quartic

[pcc:unverified] PR #2761. This producer certificate uses only the
pinned equation and two rational points in PROTOCOL.md, standard
P-256 parameters and finite-field arithmetic. The point coordinates
are checked by substitution. The argument does not depend on the
theta marking, the rank screen, or the uniqueness of the bitangent.

For the exact field and equation in PROTOCOL.md the result is

    L(T) = (1 − tT + pT²)³
    t = 89188191154553853111372247798585809583
    p = 0xFFFFFFFF00000001000000000000000000000000FFFFFFFFFFFFFFFFFFFFFFFF
    n = 0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551

Here n is the standard prime subgroup order in NIST SP 800-186,
P-256 domain parameters, and t = p + 1 − n. The last line of
expected.txt gives all seven integer coefficients in increasing degree.
The comparison is against 1, −3t, 3(t²+p), −t³−6pt, 3p(t²+p),
−3p²t, p³. The proof below explains why the computed factors are
the actual factors. The proposed order is tested as a candidate,
never assumed to be the order of a quotient.

## Contact coordinates and smoothness

On X = 1 write Y = q₁u + q₂v and Z = u + v for the two distinct
ordinates on X = 0. The top homogeneous term becomes C u²v².
Translate u and v to eliminate the coefficients of uv² and u²v,
respectively, dividing their negatives by 2C. Direct substitution
leaves exactly

    F = A u³ + B v³ + Q(r),   r = uv,   Q(r) = C r² + D r + E.

The five nonzero coefficients are printed in expected.txt. In
particular the two points at infinity are smooth by the pure cubics.
On either affine axis the other variable is nonzero and its pure
cubic has nonzero derivative. Elsewhere a singularity would give
A u³ = B v³ = −Q/2 and r Q′ = 3Q/2 by the two partial derivatives.
Then Q² − 4AB r³ and its derivative vanish together. The replay
computes their gcd and checks it is constant. This proves smoothness
over the algebraic closure. The genus is three by the plane formula.

Every projectivity preserving X = 0 and the contact pair acts on
the affine coordinates by diagonal scaling or interchange with
scaling, followed by translation. The missing mixed cubics force
translation zero. Comparing the product of the two pure cubics with
the top coefficient gives (ab)³ = (ab)⁴ for the two scales, hence
ab = 1. Thus rotations are (u,v) ↦ (a u,v/a) for a³=1, and reflections
are (u,v) ↦ (a v,u/a) for a³=B/A. All six preserve F exactly. The
code enumerates roots by inverting 3 modulo (p−1)/3 and multiplying
by a nontrivial cube root of unity. This suffices because the cube
subgroup has order coprime to three. Conditional on #2742's uniqueness
of the rational bitangent these exhaust the rational automorphisms
by the canonical embedding. Exhaustiveness is unnecessary below.

## Quotient equations

For the order-three rotation take r and y = A u³ − B v³. They satisfy

    y² = Q(r)² − 4AB r³.

Adjoining u requires at most degree three since 2A u³ = y − Q(r),
and v = r/u. The rotation fixes both invariants and has order three,
so this is the quotient field. Put x = (y+Q)/r². Then

    (x²−2Cx)r² + 2(2AB−Dx)r − 2Ex = 0.

With w = (x²−2Cx)r + 2AB−Dx this gives the cubic

    w² = (2AB−Dx)² + 2Ex(x²−2Cx).

The transformation is birational by solving for r and then y.
The function x is nonconstant since a constant would force all three
coefficients of the quadratic in the nonconstant r to vanish, impossible
for ABE ≠ 0.

For each reflection set s = u + a v. The invariant pair s,r satisfies

    C r² + (D−3Aa s)r + A s³ + E = 0.

The roots of U²−sU+a r are u and a v, proving degree two by the
same fixed-field argument. Completing the square gives

    w² = (D−3Aa s)² − 4C(A s³ + E).

All four cubics have nonzero leading coefficient and discriminant.
The smooth projective models are elliptic with infinity as origin.
The rational maps extend to morphisms of smooth projective curves.

## Why three factors suffice

Use the canonical basis (1,u,v) times ω = du/F_v. Under a linear
symmetry preserving F the residue differential ω transforms by its
determinant, as follows by pulling back du∧dv/F. The rotation fixes
only the line spanned by ω. The reflection with parameter a fixes
only the line spanned by (u−a v)ω because its determinant is −1.
The three lines for the rotation and two distinct reflections span
the entire space. The quotient maps have degrees prime to p, so each
pullback of a nonzero differential is nonzero and lies on the indicated
line. Thus the homomorphism from the Jacobian to the product of these
three elliptic quotients induced by pushforward has invertible cotangent
map. It is an isogeny over the base field. The third reflection is a
redundant control. Isogeny gives equality of rational Tate modules away
from the characteristic and hence equality of Frobenius polynomials.

## Order witnesses and replay

For each cubic w² = c₃x³+c₂x²+c₁x+c₀ set (X,Y)=(c₃x,c₃w), yielding
Y² = X³+c₂X²+c₃c₁X+c₃²c₀. The output contains these three coefficients
and one affine point per cubic. The code takes the first square value
in ascending X, verifies the root by squaring and checks nP = O by
the chord and tangent rule. It also checks (n+1)P=P and
(2p+2−n)P ≠ O. Since n is prime and P is affine, n divides the
order. Hasse gives #E ≤ p+1+2√p < 2n, so the order is exactly n.
No probabilistic independence assumption is needed.

From suite run

    cargo test --release --lib quartic_symmetry
    cargo run --release --example quartic_symmetry > /tmp/symmetry.txt
    diff -u ../research/quartic_symmetry_20261213/expected.txt /tmp/symmetry.txt

Controls include a symmetric model over F₇ with a symmetry-breaking
mutation, a singular cubic, the F₅ trace-two example of #2754 and
an F₁₃ quartic with A=B=C=D=E=1. The last checks smoothness,
the invariant equations on affine points and the direct count
identity #C + 2(p+1) = #E_rotation + 2 #E_reflection.

This determines an isogeny class only. It does not identify a selected
kernel or establish any signed correspondence. It does not apply to
the other equation in #2758.

## Replay status

At 82778e13b the release example matched expected.txt byte for byte,
SHA-256 e4410be35d0a8360b95096cf97a23b6dafde948e8d53071765f4090f21e5a082.
Four targeted suite tests and the release ca-icx build passed. Strict
standalone module Clippy passed. Suite-wide lint stopped with 37
diagnostics outside the new files. The hosted custody, research and
PCC checks passed. Cppcheck flagged the unrelated wolfSSL field and
CodeQL reported a missing Java class on this revision. This is a
producer certificate pending independent review.
