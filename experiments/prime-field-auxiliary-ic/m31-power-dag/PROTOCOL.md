# M31 power-anchor DAG comparison

The source and this protocol are committed before the paired panel. The inputs
are the five frozen public M31 targets from `m31-integrated-local-screen` at
main commit `d366bbe10d1da3c9b745eeca6f4afd5de9618892`. The candidate
factor bases begin with x-lifted unknown-log roots. Each power anchor adds a
checked `P + P + P - 3P = 0` row; subsequent points come from the existing
sparse three-parent DAG. No generator multiple or target point is used to
construct the basis.

Run `python3 experiments/prime-field-auxiliary-ic/m31-power-dag/run.py` from
the repository root after a clean source/protocol commit. It builds the IC and
batched BSGS executables once before timing. For each of five targets and three
SHA-256-derived seeds, it runs four fresh-process arms in rotated order:
`graph4dag` B384 eight roots; `graph4powerdag` B256 four roots;
`graph4powerdag-signed` B320 five roots; and batched BSGS. The IC collector
uses m4, 64 lanes, chunk 256, 22-bit bitmap, 100,000-query and five-second
online caps. Every process has a 12-second wall cap. There are no retries or
replacement arms. Failures and censored observations remain in the raw data.

Wall starts before launching each child and stops after JSON parsing and an
independent Python generator-multiplication check. Child CPU covers the child
only. IC workers charge basis generation, pair-index build, seeded relations,
target collection, elimination and certificate replay. BSGS charges baby and
giant construction and scalar verification. Compilation, frozen fixture
loading, and independent replay of all seeded equations occur outside arm
clocks. OS caches and background scheduling are uncontrolled.

For each solved IC arm, independently replay all target-independent seed rows
with Python affine addition, check their count and group identity, and verify
the returned scalar. Record source and binary hashes and all raw JSON records.
The candidate advances to an independent confirmation only if every arm solves,
all seed rows verify, and at least 12/15 matched blocks beat batched BSGS on
both wall and child CPU with median paired BSGS/candidate ratios >= 1.20 on
both clocks. This empirical gate does not prove mathematical novelty or a
Lean performance theorem.
