# When do two counts identify an elliptic cube?

[pcc:unverified] PR #2754. The 12 smooth quartics in the frozen panel
gave nine cube rows and three noncube rows. The two-count decision
agreed with comparison of all seven coefficients for every candidate
trace (2 × 7 + 4 × 9 + 6 × 11 = 116 comparisons). Rows are equations,
not distinct isomorphism classes. See counts.tsv for the complete panel.

## A pair with identical first counts

Over F₅ consider X⁴ + Y⁴ + aZ⁴ = 0. Both examples below have no
rational point. The quadratic extension separates them.

| a | N₁ | N₂ | N₃ | L coefficients, constant first | Result |
|---|---:|---:|---:|---|---|
| 1 | 0 | 44 | 192 | 1, −6, 27, −68, 135, −150, 125 | (1 − 2T + 5T²)³ |
| 2 | 0 | 20 | 96 | 1, −6, 15, −28, 75, −150, 125 | no cube |

The trace 2 in the first row occurs on y² = x³ + x over F₅.
The three affine points have x = 0, 2, 3 and y = 0. Including infinity
gives order four. For the trace-zero rows over F₃ and F₇, y² = x³ − x
has trace zero by pairing x with −x since −1 is a nonsquare.

## Why this comparison works

Pair the six Frobenius eigenvalues of a smooth genus-three curve into
three conjugate pairs of product p. Their sums xᵢ are real. From the
point-count formula, s = p + 1 − N₁ is their sum and
u = p² + 1 − N₂ + 6p is the sum of their squares. Therefore

    u − 2ts + 3t² = Σ (xᵢ − t)².

Zero is equivalent to all xᵢ equaling t, hence to L(T) = (1 − tT + pT²)³.
For the two rows above, at t = 2 the respective values are 0 and 24.
The code rejects violations of the field panel, trace and projective
bounds, extension containment and parity, u ≤ 12p and 3u ≥ s².
These necessary conditions cannot authenticate arbitrary counts.

For comparison the program enumerates N₃ separately. It computes
Sₖ = pᵏ + 1 − Nₖ and applies k cₖ = −Σ Sᵢ cₖ₋ᵢ for k = 1, 2, 3,
with c₀ = 1. Reciprocity supplies p c₂, p² c₁ and p³. A separate
polynomial multiplication expands each proposed cube. This comparison
shares N₁ and N₂ with the decision rule. It is a consistency test.
An additional implementation cross-checks all 36 counts.

## Reproduce from the repository root

    cd suite
    cargo test --release --lib quartic_two_count
    cargo run --release --example quartic_two_count > /tmp/quartic-counts.tsv
    diff -u ../research/quartic_two_count_20261213/counts.tsv /tmp/quartic-counts.tsv

For a dependency-free check of the same module from the suite directory

    rustc --edition 2021 -O --test src/cryptanalysis/quartic_two_count.rs -o /tmp/quartic-check
    /tmp/quartic-check

The primary enumerator uses the affine chart Z = 1 and the infinity
chart [X:1:0]. The remaining point [1:0:0] never satisfies the equation.
All three derivatives cannot vanish together because 4a is nonzero.
For degrees two and three, a monic polynomial with no base-field root is
irreducible. The first implementation selects the first such polynomial
and squares twice by convolution. The post hoc test uses the last such
polynomial, Horner multiplication and cyclic group membership. With
q = pᵈ and g = gcd(4,q − 1), the number r(v) of fourth roots is one
at zero and otherwise g or zero according as v^((q−1)/g) equals one
or not. The check evaluates r(−1) + Σ r(v)r(−a−v).

The controls include coefficient zero, impossible inputs, a wrong trace
and an N₃ shift by three that preserves integrality but changes c₃.
Neither enumeration uses proposed coefficients as input. This small
panel supplies no counts for the descended NIST quartics in #2742.

## Replay record

The protocol was committed at e0bc08357, the panel at dc87b16a4 and
the additional controls at ef4f0ced5. The suite release example reproduced
counts.tsv byte for byte (SHA-256
4e4890c88be4277eb09ccbcb17bda6da037690a69876571d9cc01699727bd839).
All six targeted tests passed in the suite and standalone. The release
ca-icx build passed. Strict standalone Clippy passed for the module.
Suite-wide strict Clippy stopped with 34 diagnostics outside this module.
The hosted Cppcheck job on ef4f0ced5 flagged the existing unused ct_len
field in tools/pqbias/generators/wolfssl/gen.c, tracked in #2719 and #2724.
