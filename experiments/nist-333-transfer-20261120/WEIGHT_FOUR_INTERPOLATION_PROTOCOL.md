# P-224 weight-four interpolation protocol

Standing: producer-unverified.

This is the next weighted-degree row required by the rejection/escalation rule
in `artifacts/p224_interpolation_status.json`.  It is frozen after the
weight-three rational rung was rejected, and before evaluating any weight-four
model on the held-out fixtures.

## Frozen model and samples

- Use the same thirteen training names and four held-out names in
  `artifacts/p224_interpolation_source_fixtures.json`.
- Use the destination signs already fixed without interpolation in
  `artifacts/p224_interpolation_destination_orientation.json`.
- For each of `s1,s2,s3,v0,v1,v2`, fit one polynomial in the thirteen source
  monomials of elliptic weight at most four.  The source coordinate-ring basis
  and weights are exactly those in `src/p224_interpolation_status.py`.
- Do not use any held-out coordinate while computing a coefficient.

## Acceptance and rejection

Accept only if the 13-by-13 training evaluation matrix has rank thirteen, all
six coefficient vectors reproduce every training coordinate exactly, and all
six vectors reproduce all four held-out divisor coordinates exactly.  Any
rank loss or any held-out mismatch rejects this rung.  Do not add terms,
change signs, replace fixtures, or move a held-out fixture into training.

This finite-fixture test cannot establish a symbolic global map, exceptional
chart coverage, a transpose, `pi^dagger*pi=[3]`, a DLP reduction, or a speedup.
If it rejects, preserve the certificate and preregister a new-fixture test for
the weight-four rational row; do not reinterpret the rejected held-out data.
