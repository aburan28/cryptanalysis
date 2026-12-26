# Order falsification follow-up, 2026-12-13

The first frozen run gave false for P-224 and true for P-256.
The P-224 result alone is inconclusive. Before further target runs,
freeze checks of the full predicted order n³ and the opposite-sign
elliptic order m = 2p+2−n for both curves. A nonprincipal n³ multiple
refutes the predicted cube by Lagrange. A principal m multiple can
supply a stronger contradiction when gcd(m,n)=1. Repeat with a
different section choice, interchanging P and Q, to test robustness.
For an additional sign control use #2754 F5 a=3 with orders 800 and
16. Shift X by 1 so the second point has first coordinate zero.
The original changed-point test used identical y coordinates and hit
a distinctness guard. It was corrected to test incidence directly.
