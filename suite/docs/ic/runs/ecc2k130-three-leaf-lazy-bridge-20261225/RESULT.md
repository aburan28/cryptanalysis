# Exact three-leaf group-root bridge control

The [prospective protocol](PROTOCOL.md) was committed at `7948ba006`
before code or outcomes. The native Rust encoding, exact finite-root
clause test and constructed five-point control were committed at
`309c9ebab` and `7cf18809f` before the build. The first two variable S3
circuits were removed; an exact group theory constrains the x-coordinate
of the first three chosen projected points' sum. The remaining variable
S3 and fixed-target S3 stay in the circuit. A model is accepted only by
independent group, S6 and signed Frobenius row replay. [pcc:unverified]

The Rust 1.88 release [test build](build.receipt.json) passed with cached
dependencies in 459.842 s wall, 1,155.483 s aggregate child user and
44.125 s child system, at 5,319,260 KB peak RSS. Test binary SHA-256:
`51bb7cc98df4b4ce2625b5198bf643c6fd5d3899d3e879d15a55e911c7cf037d`.
The build receipt SHA-256 is
`d7a8259c9e6c7ec35ff98dfda29b827146d9b99082cad8235cafdb4dbde3b184`.

The [finite-root unit](finite_roots.receipt.json) passed in 0.342 s wall
and 8,192 KB peak RSS under 120 s/4 GiB. It accepted all four allowed
roots, rejected four bitwise mixtures, and rejected an empty root set.
Its receipt SHA-256 is
`0cde7dba7daf4834c9b22a931762e5d49fc81c7f4ef1ad0518982a5fd1bd2ec6`.
This tests the clause encoding, not every curve triple. [pcc:unverified]

The one fresh [constructed curve control](two_arm_fixed.receipt.json)
**passed** in 15.822 s wall, 8.906 s child user, 6.758 s child system,
1,792,796 KB peak RSS under 120 s/4 GiB. The positive passed exact
group/S6/signed-row replay. One three-leaf theory activation found four
distinct x roots, with 16 guard literals and 516 guarded clauses; its
group work took 1.152 ms. The altered target returned UNSAT with zero
theory activations. Its receipt SHA-256 is
`ac63ef7b84b46a2b2367dc67c76986e75681792251df2738d9bd0a706ef8e07b`.
The circuit had 228,178 variables, 647,955 stored CNF clauses and
12,599 XOR rows; 4,287 short XOR rows became 18,846 CNF clauses in
0.090 s. Construction/conversion took 4.429 s. [pcc:unverified]

All three processes cost 476.006 s sequential wall, 1,164.405 s child
user and 50.916 s child system. Seven receipts and raw streams in this
directory occupy 3,854 bytes; the two nonempty raw stdout streams remain
in `.resume/three-leaf-bridge/` with hashes in their committed receipts.
All nine original files occupy 4,315 bytes, excluding the cached Cargo
target and binary. Relative to the prior
first-bridge constructed circuit (269,713 variables, 768,258 clauses,
14,507 XOR rows), this exact circuit is smaller and the constructed
control is faster (15.822 versus 21.515 s wall), though build/cache
conditions differ. Constructed witnesses do not measure ordinary-target
relation yield. At the constructed-control stage no ordinary query had
been run with this candidate. The subsequent
[frozen ordinary panel](../ecc2k130-three-leaf-ordinary-20261225/RESULT.md)
timed out all four targets and yielded zero verified rows and rank zero;
there is no matched rho speedup, public-target scalar or `p^{o(1)}` oracle.
[pcc:unverified]
