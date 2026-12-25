# Frobenius on the two descended quartics modulo two

[pcc:unverified] At input revision 007ee6bd2, both curves have one
fixed bitangent and nine triples. All nine triples on **each** curve
form conic tetrads with the fixed line. Thus the coefficients of
det(1 − TF) from degree zero to six reduce as follows.

| Curve | Conic tetrads | Geometry mod 2 | Elliptic cube mod 2 |
| --- | --- | --- | --- |
| P-224 | 9/9 | 1 1 0 1 0 1 1 | 1 1 0 1 0 1 1 |
| P-256 | 9/9 | 1 1 0 1 0 1 1 | 1 1 0 1 0 1 1 |

## Why the conic check matters

Work over the algebraic closure. Write D for the degree-two contact
divisor of the fixed bitangent and K for the canonical class.
Each bitangent contact divisor A satisfies 2A ~ K because the plane
embedding is canonical. The 28 classes A − D are distinct in J[2].
Indeed two distinct equivalent effective degree-two divisors would
give a pencil, impossible on a smooth plane quartic. The contact
divisor determines its line. These classes span J[2] over F₂.
To see this, recall the Riemann–Mumford parity theorem for theta
characteristics. The function

    q(x) = h⁰(D + x) − h⁰(D) mod 2

has nondegenerate polar form given by the Weil pairing, and its zeros
are precisely the 28 displayed classes. A degree-two effective class
has exactly one section up to scale and its doubled divisor cuts out
a line when it is a theta characteristic. If all zeros belonged to
a hyperplane, q would be constant one on its complementary affine
coset. Second differences there would make the five-dimensional
hyperplane totally isotropic, exceeding the maximum dimension three.

For each triple A, FA, F²A the verifier finds a conic containing
D + A + FA + F²A with multiplicity. Distinct bitangents cannot share
a contact point because the tangent is unique. Bézout gives equality
with the conic section of degree eight. Its class is 2K ~ 4D.
Subtracting 4D therefore gives

    (1 + F + F²)(A − D) = 0.

This holds on a spanning set, including zero. Since X² + X + 1 is
irreducible over F₂, the six-dimensional space is three-dimensional
over F₄, with F acting by its generating root. Consequently the
polynomial reduces to (1 + T + T²)³. On the prediction side both
standard curves have odd group order and odd p, hence odd trace.
This compares all residues without assuming a quotient or a marking.

## Replay and scope

From the suite directory run

    cargo run --release --example quartic_parity
    cargo test --release --lib quartic_parity

Local replay on e77e13d38 with Rust 1.100.1 produced both rows above.
The targeted controls passed (one test, 4,175 filtered out), and the
release ca-icx build completed. Suite-wide strict Clippy stopped on 33
diagnostics outside the parity files. The later merge and module
registration move left the example, verifier and artifact bytes unchanged.
The F5 custody self-test rejected all 12 mutations after that move.

Use the fixtures under experiments/nist-333-transfer-20261120/artifacts
at the revision above. The P-224 coordinates come from
p224_descended_quartic.json and p224_unlabelled_bitangents.json.
For P-256 use the base_field_quartic in p256_full_bitangents.json and
multiply each candidate line row by the Hilbert 90 matrix there.
The cubic bases use the standard P-224 cubic and the P-256 coefficients
g_low_to_high in evidence.json. The supplied lines are witnesses.
The verifier ignores labels, correspondence claims and pass flags.

For a monic cubic, the generator returning after three Frobenius
steps but moving after one implies irreducibility. Its minimal
polynomial divides X^(p³) − X and can have only factors of degree
one or three. Full rank of the degree-seven multiples of the three
partial derivatives rules out any common projective zero. Each
restricted binary quartic is checked as a nonzero scalar times a
quadratic square. Two linear constraints per line require a conic's
restriction to be divisible by that quadratic, including double
roots. Rank below six gives the required conic. Controls reverse
row order, test a nonconic quartet and reject duplicate lines and
a changed quartic coefficient on each curve.

This excludes fixed nonzero rational two-torsion. It cannot distinguish
a polynomial from its quadratic twist or supply any integer point
counts. No claim about a specific isogeny or its composition follows.

## Two independent counts suffice to test this cube

[pcc:unverified] Write N₁ and N₂ for the quartic point counts over
the prime field and its quadratic extension. Neither count is supplied
here. Unlike reconstruction of a general genus-three polynomial, testing
this particular cube does not require a count over the cubic extension.

Pair the six Weil roots as αᵢ and p/αᵢ. Their sums xᵢ are real since
the paired roots are complex conjugates. For the proposed elliptic
trace t the point-count identities give

    s = p + 1 − N₁ = Σ xᵢ
    u = p² + 1 − N₂ + 6p = Σ xᵢ²
    u − 2ts + 3t² = Σ (xᵢ − t)².

Thus the cube holds exactly when this last integer is zero. Equivalently,
the two predicted counts are p + 1 − 3t and p² + 1 + 6p − 3t².
Either independently established mismatch refutes the cube. A negative
sum of squares or 3u < s² signals inconsistent input. For a positive
sum of squares with 3u = s² the three xᵢ still coincide, at s/3,
yielding a different cube. For 3u > s² these tests alone do not
in general determine the third symmetric function. Retain the
three-count requirement for general reconstruction.

For example, changing t to −t preserves N₂ and the parity vector but
changes N₁ by 6t. Conversely the formal real roots t − 1, t, t + 1
preserve N₁ and decrease N₂ by two. These are algebraic checks on
the signs in the identities, not measured counts. Evaluating the
identities on counts expanded from a predicted polynomial is circular.

## What would suffice for the integer coefficients

[pcc:unverified] The following is a conditional criterion for both
fields. Its premise is **open** for both quartics. Let n be the standard
prime elliptic group order, t = p + 1 − n, and J the quartic Jacobian.
It would suffice to certify three independent classes of order n in
J(F_p), using only evidence on the destination. The group order alone
does not provide this rank information.

Indeed, put M = T_n(J), the rank-six integral Tate module, and write
F for Frobenius. The three classes would give a three-dimensional
subspace U in M/nM fixed by F. Since n does not divide p − 1 for
either field, the Weil pairing makes U isotropic and thus Lagrangian.
On the quotient by U, F acts as p by the perfect pairing with U.
The two eigenvalues are distinct modulo n, so (F − 1)(F − p) vanishes
on M/nM. As F is invertible over the n-adics, this gives

    B = F + p F⁻¹ − t I ∈ n End(M).

Write the characteristic polynomial of F as X³ H(X + p/X), where H
is the monic integral real Weil cubic. This follows by pairing roots
α and p/α and using the reciprocal coefficient identities. The
characteristic polynomial of B is H(X + t)². Consequently, writing

    H(X + t) = X³ + a X² + b X + c,

the first three coefficients after the leading one in the square are
2a, a² + 2b, 2c + 2ab. The size-k minors of B are divisible by nᵏ,
so successively n divides a, n² divides b and n³ divides c, as n is odd.
Each root of the translated cubic has absolute value at most 4√p by
the Weil and Hasse bounds. Thus

    |a| ≤ 12√p < n,   |b| ≤ 48p < n²,   |c| ≤ 64p^(3/2) < n³.

All strict inequalities follow already from n ≥ (√p − 1)² and
√p > 16. Hence a = b = c = 0, forcing L(T) = (1 − tT + pT²)³.
In increasing degree this would give the seven integers

    1, −3t, 3(t² + p), −t³ − 6pt, 3p(t² + p), −3p²t, p³.

This is a sufficiency argument only. Three nonzero classes, or even
three pairwise nonproportional classes, need not be independent.
For example, u, v, u + v span at most two dimensions. The bitangent
test above concerns 2-torsion and supplies none of the rank-three
premise at n. The source curve order and a predicted Jacobian order
cannot be substituted for independent destination evidence.
