# Frobenius parity protocol, 2026-12-13

[pcc:unverified] PR #2742. Freeze before computation on main 007ee6bd2.
Inputs are the P-224 descended quartic and unlabelled lines and the
P-256 base field quartic, line coordinates and change of coordinates in
p256_full_bitangents.json. Use the cubic moduli from the P-224 curve
equation and P-256 evidence.json. Ignore theta labels and status flags.

Check cubic irreducibility, degree-seven Jacobian ideal saturation,
28 distinct square restrictions, and the projective Frobenius permutation.
For cycle type 1 + 9*3 test each orbit together with the fixed line for
a conic through all four contact divisors. All nine imply fixed dimension
zero on J[2]. Otherwise investigate before drawing conclusions.
Compare all seven residues with the odd-order elliptic cube. Retain
mismatches. Reject duplicate lines and changed quartics, exercise a
nonconic control, and require independence of label and row order.
No integer polynomial, isogeny or complexity conclusion follows.
