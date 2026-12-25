# Cold x-coordinate BSGS hash comparison on public M31

The fixed curve is `y²=x³+2x+14` over `p=2147483647`, generator
`G=(1,814455902)`, prime subgroup order `n=2147505293`, and the five public
coordinates in `../m31-knownlog-mitm/run.py`. Neither executable receives a
target scalar. The control is the byte-identical
`../m31-knownlog-mitm/bsgs.rs` from merged PR #2050. The candidate changes
only the baby-table key to x, folds opposite points, checks the full point at
the first matching key, and reconstructs `i*m+j` or `i*m-j` modulo n.

Run four repetitions for each of the five targets, in target order. For
repetitions 0 and 2 run control then candidate; for 1 and 3 reverse the order.
There is no PRNG or selection seed. Repeated calls on one target measure host
variation, not independent target instances. Every arm is a fresh process.
Compile both with the same `rustc -O --edition 2021` and the same locally
compiled `prime_field_auxiliary_ic` library. Compilation precedes timing.
Start wall and parent-observed child CPU clocks before each process launch and
stop after exit; include table generation, lookup, scalar verification and
exit. Preserve all failures and timeout at 12 seconds without replacement.

Before timing, compare exact recovered scalars and point equations on one
admission target and compile the candidate. After timing, independently check
all public answers with Python affine group arithmetic and replay the signed
`i*m±j` witness. Report every raw arm, table-build time, total wall and child
CPU, paired ratios and wins. A local selection requires at least 1.20 median
control/candidate wall and CPU and at least 16/20 wins on both. The comparison
is a classical BSGS optimization and does not measure an index-calculus gain.
