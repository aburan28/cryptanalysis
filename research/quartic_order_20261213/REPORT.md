# A sign obstruction for the stored P-224 descent

[pcc:unverified] PR #2758. This is a reproducible computational
counterexample to the predicted P-224 **base-field** order for the
specific equation hashed in PROTOCOL.md. The same check on the stored
P-256 equation excludes the opposite sign but leaves its predicted
cube open. No full L-polynomial is determined here.

Let p denote the field prime, n the standard elliptic group order,
t = p + 1 − n and m = p + 1 + t. Let D = P1 − P2 for the rational
contact points. The entries below answer whether the multiple is
principal, equivalently whether it vanishes in Pic⁰. The reversed
pair uses a different residual section at every flip.

| Equation | Pair | nD | mD | n³D |
|---|---|---|---|---|
| P-224 | forward | no | yes | no |
| P-224 | reversed | no | yes | no |
| P-256 | forward | yes | no | yes |
| P-256 | reversed | yes | no | yes |

## Consequences

For P-224, the seven stored coefficients in p224_frobenius_certificate.json
sum to n³. If this were the Jacobian order, every rational class would
vanish when multiplied by n³, by Lagrange. The last column contradicts
this directly. Separately, the nonzero class has order dividing m and
gcd(n,m) = 1. Thus gcd(L(1),m) > 1 for this odd m, whereas gcd(n³,m) = 1.
This does not prove the opposite cube or the exact order of the class.

For P-256 the nonzero class has order n because the standard subgroup
order is prime. Hence L(1) ≡ 0 modulo n, whereas the sign twist has
L(1) = m³ coprime to n. Even without primality, the coprimality test
excludes m³. One such class does not establish three independent
classes, n³, or the seven predicted coefficients.

The P-224 contradiction precludes an F_p-isogeny from the claimed
elliptic cube to this particular Jacobian, since isogenous varieties
over a finite field have equal Frobenius polynomials. A map or
composition claim for this pair must first check its field of
definition and descent. This does not contradict geometric equivalence
over an extension, nor identify where a reconstruction could have
chosen a different sign. The mod-two comparisons of #2742 are
insensitive to the sign. The interrupted solve and regression fixtures
are not evidence for either order.

## Replay

From the repository root use

    cd suite
    cargo test --release --lib quartic_order
    cargo run --release --example quartic_order > /tmp/order-replay.txt
    diff -u ../research/quartic_order_20261213/expected.txt /tmp/order-replay.txt

The example checks input SHA-256 digests, the standard p and n,
coprimality with the opposite order, smoothness, point incidence,
nontriviality and the section-space ranks described in METHOD.md.
It binds the P-224 prediction separately to SHA-256
14079b86d9ca33af19ea7ff6d58e87406dcb53c234d0494be659c1ab964c45ec.
The order and coefficient sum are checked against n³. The prediction
is never used to construct the curve, points or section spaces.

Controls use the direct counts in PR #2754 at ef4f0ced5. For the
diagonal quartics (p,a) = (3,2), (5,4), the orders 64 and 256 kill
the test classes and their successors do not. For (5,3) the coefficients
(1,10,47,132,235,250,125) give L(1)=800 and L(−1)=16. After the
coordinate substitution X ↦ X+Z the first order kills the class and
the second does not. Mutating either the equation or a point breaks
incidence. These tests exercise the same logic without large-field
predictions. The reversed runs are internal robustness checks, not an
independent second implementation.

## Validation record

The frozen arithmetic run and the subsequent prediction-bound replay
both reproduced expected.txt. The release suite example also matched
all 14 lines. All four targeted suite tests passed, as did the release
ca-icx build and standalone strict Clippy. Suite-wide strict Clippy
stopped on 34 diagnostics outside this module. Hosted research, PCC
and custody-and-rust checks passed on eb132aa22. Hosted Cppcheck
flagged the unrelated wolfSSL generator field tracked by #2719 and
#2724. These are producer results pending independent review.
