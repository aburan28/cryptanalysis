# Exact quotient follow-up, 2026-12-13

All six transformations passed at e2dd8152b. Before evaluating quotient
orders, freeze the order-three invariant r=uv with second coordinate
A u³−B v³, and reflection invariants r=uv, s=u+a v for a³=B/A.
Reduce their equations to genus-one cubics and check nonsingularity.
Use an affine point found by ascending x, test the two candidate orders
n and 2p+2−n with an exact point multiple, and apply Hasse uniqueness
for prime n. Require a nonidentity point, wrong-sign rejection and
a successor control. Record any failure without retrying another point.
Use the two distinct reflection differential lines and the rotation
line to test the full splitting. Compare all seven coefficients by
multiplication against the proposed cube only after order checks.

Controls: compare counts of the projected models on a small smooth
example by direct enumeration, include a singular cubic rejection and
check the #2754 F5 trace-2 cubic with a nonzero affine point.
Do not infer a P-224 result from the P-256 symmetries.
