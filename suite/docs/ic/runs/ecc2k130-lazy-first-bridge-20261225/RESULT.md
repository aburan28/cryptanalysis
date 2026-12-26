# Exact group-root lazy first-bridge control

The [prospective protocol](PROTOCOL.md) was committed at `32ed76cd6`
before code or outcomes. Commit `8a544cae5` implemented the first-bridge
group-root theory and exact tests before the first build. The encoder
removed the first variable S3 multiplier circuit. The remaining two
variable S3 links, fixed-target S3, threshold-128 products, short-XOR
cutoff four, projected normal-weight-five base, adjacent mask, and
independent group/S6/signed-row verifier stayed in place. [pcc:unverified]

The [initial release test build](build-initial.receipt.json) passed in
495.981 s wall, 1,202.208 s aggregate child user, 46.165 s child system
and 5,322,504 KB peak child RSS, with cached dependencies. Binary SHA-256
was `3308184a715e850a1df55ebd5ae27844c74adac43164646ef09df128d2db0652`.
The [guarded-root control](root_clauses.receipt.json) passed in 0.274 s
wall and 7,348 KB peak: it accepted each allowed root and rejected an
altered one-root value, a two-root bitwise mixture and a rootless case.
These tests cover the clause encoding, not every possible curve pair.
[pcc:unverified]

The [first constructed attempt](two_arm_fixed_initial.receipt.json)
exited 101 after 24.826 s wall, 14.359 s child user, 10.332 s child
system and 2,395,496 KB peak. Its constructed positive returned a SAT
witness that passed exact group/S6/signed-row replay. The theory fired
once, found two roots and inserted 191 clauses guarded by 11 literals.
The test then failed on an extra assertion requiring theory activation
on the altered-target negative **before recording that negative's
verdict**. Its verdict is unknown in this first attempt. The
[pre-recheck amendment](AMENDMENT-01.md), committed at `244bce156`,
removed only that extra assertion and required the negative to report
and satisfy UNSAT. The first failure and costs remain in the record.
[pcc:unverified]

The [amended release build](build-amended.receipt.json) passed in
460.181 s wall, 1,188.780 s child user, 43.841 s child system and
5,332,188 KB peak. Its binary SHA-256 was
`13f9e023a773a11e9141a5a77ac68c0d371b9fead5e403c70c04893a59a118ec`.
The one fresh [amended constructed control](two_arm_fixed_amended.receipt.json)
**passed** in 21.515 s wall, 12.420 s child user, 8.964 s child system
and 2,395,028 KB peak under the frozen 120 s/4 GiB caps. The positive
again replayed exact group/S6/signed row, with one two-root theory
activation, 11 guard literals and 191 guarded clauses. The same fixed
wires with an altered target returned UNSAT without needing a theory
activation. [pcc:unverified]

Short-XOR lowering moved 5,234 rows to 22,716 CNF clauses in 0.140 s.
The constructed system had 269,713 variables, 768,258 stored CNF clauses
and 14,507 native XOR rows, with 7.187 s construction/conversion time.
The prior full-S3 mixed-XOR constructed circuit had 311,248 variables,
888,561 clauses and 16,415 XOR rows; it also passed its positive and
negative. This shows a smaller exact constructed circuit, not an
ordinary-target solve-time improvement. [pcc:unverified]

All two builds and three capped controls together cost 1,002.778 s
sequential wall, 2,417.778 s child user and 109.331 s child system.
The five receipts have SHA-256 values, in chronological order:
`f4114f70433c9963ee625b0965a9af3c887a6b352d3f7d6464c5be148f793038`,
`84653e33023ed21b98a251a598b86fe1713dac09b3bedbec6ead2cfde0497518`,
`f4e4f100d9becc3fb43c064fb9ad337ee74d6e7ed6aeb8ed01c3784a24f2af87`,
`0487e03582da69c1eec990d756de9829c0a79c8788fa5cb061ee9ce0b9abee16`,
and `bd784fbcfcdaadebad6b898043051ecfe2f4eb8138a65ebda46f73815a9b18db`.
The retained five receipts and ten raw streams occupy 7,970 bytes;
the test binary and Cargo cache are excluded. Raw streams remain under
`.resume/lazy-first-bridge/`, with hashes in each receipt.

This section validates a constructed exact-parameter control only.
At this stage no ordinary blinded target had been queried with the lazy
bridge; it had no independent ordinary relation rank, matched
signed-Frobenius rho result, public-target scalar or `p^{o(1)}` oracle.
[pcc:unverified]

Subsequent ordinary-target measurements are in the
[frozen four-target result](../ecc2k130-lazy-first-bridge-ordinary-20261225/RESULT.md).
All four timed out without a witness under 35 s/4 GiB.
