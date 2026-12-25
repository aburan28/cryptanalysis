# Matched archived rho distance

Frozen after the three-arm IC panel and before rho outcomes. Use the archived
C++ `snapshot/comparison/compare_rho.cpp` compiled with `FIELD_BITS=31`,
source hashes pinned in `rho.py`, on the same five public Q and three walk
seeds in `MANIFEST.json`. Each rho arm starts a fresh process with a freshly
written public input; time wall and child CPU from before input writing through
process exit. Retain all failures and timeouts. Verify every reported scalar
by independent public affine multiplication and compare it to the three IC
arms' checked scalar. Report paired batch8/rho wall and CPU ratios separately.
This is a local archived rho comparator, not a claimed lower bound.
