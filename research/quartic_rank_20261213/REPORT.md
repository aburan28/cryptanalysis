# One-sided P-256 order screen

[pcc:unverified] The frozen tape from dd544e470 gave first valid
tickets 4, 4 and 10 (zero-based). The three points were noncollinear.
The class A of their sum minus 3Q was nonzero, nA was zero and
(n+1)A was nonzero. See expected.txt for the full coordinates.
This is a statistical test, not a deterministic rank certificate.
No point counts or exact integer L-polynomial are reported.

## Sampling and soundness

Use the smooth P-256 quartic pinned in #2758. Write M for the number
of affine rational points with y different from the ordinate of Q.
Each excluded line meets the curve in at most four geometric points.
Consequently M ≥ B = p + 1 − 6·2¹²⁸ − 8 by Hasse–Weil since p < 2²⁵⁶.

A ticket gives an integer y in [0,2²⁵⁶) and an independent slot in
[0,4). Reject y outside the field or on the excluded line. The
monic quartic in X has at most four distinct roots. Compute the gcd
with Xᵖ − X, then split into linear factors and sort the roots.
Every eligible point has exactly one (y,slot) pair. Empty slots are
rejected. Under independent uniform bytes the first valid ticket
in each stream is therefore uniform conditional on finding one.
If splitting fails the program aborts. Such aborts cannot enlarge the
unconditional probability of acceptance, since they delete outcomes
from the ideal complete-root algorithm. No abort was observed.

Suppose the rational n-torsion has rank at most two over F_n, where
n is the standard prime order. It contains at most n² classes.
On a smooth plane quartic every noncollinear triple D has h⁰(D)=1
by Riemann–Roch, since no canonical line contains D. Each class of
D − 3Q therefore receives at most six ordered noncollinear triples.
The probability that the procedure accepts under this hypothesis is
at most 6n²/M³ ≤ 6n²/B³ < 2⁻²⁵³. The last strict inequality is
checked with integers. Duplicate or collinear triples fail without
resampling. Testing the successor and requiring nonzero can only
decrease acceptance. This is an unconditional bound over the original
sampling procedure, not a posterior probability or a statement about
the quality of the operating system generator. It relies on correct
arithmetic and unselected independent bytes. The tape permits replay,
not independent replication. Its provenance cannot be proved from its
digest. The three streams constitute one trial, not three trials.

## Why rank three would suffice

Put t = p+1−n. If rank is at least three, the Weil pairing makes the
fixed subspace of Frobenius F on J[n] isotropic since p ≠ 1 mod n.
It is then Lagrangian and on the quotient F acts by p. Thus
(F−1)(F−p) vanishes modulo n and F+pF⁻¹−t is divisible by n on the
n-adic Tate module. Its characteristic polynomial is H(X+t)² where
H is the real Weil cubic. Writing H(X+t)=X³+aX²+bX+c, the first three
nonleading coefficients of the square are 2a, a²+2b, 2c+2ab.
The size-k minors are divisible by nᵏ, so n divides a, n² divides b
and n³ divides c. The roots have size at most 4√p. Hence the bounds
12√p, 48p and 64p^(3/2) force a=b=c=0. This is the conditional
criterion of #2742. The screen supplies no three certified independent
classes. In particular it cannot show that the new class is independent
of the fixed contact class of #2758.

## Reproduce

From suite run

    cargo test --release --lib quartic_order
    cargo run --release --example quartic_rank > /tmp/rank.txt
    diff -u ../research/quartic_rank_20261213/expected.txt /tmp/rank.txt

The F5 controls compare every affine fiber against direct enumeration
on two #2754 equations. Those curves have no points at infinity because
−1 is not a fourth power in F5. The controls check the six permutations
per noncollinear unordered triple. The scalar checks use the same
section-space code as #2758. No timing claims or selected reruns.

At 93e3a934b the release example reproduced the four output lines
byte for byte. The five targeted tests, release ca-icx build and
standalone strict module lint passed. Suite-wide strict Clippy stopped
with 34 diagnostics outside the changed files. The hosted checks for
this stacked branch cover research and evidence gates. They do not
replace the local arithmetic replay.
