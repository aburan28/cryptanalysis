# Pre-recheck control assertion correction

The first constructed-control attempt on binary SHA-256
`3308184a715e850a1df55ebd5ae27844c74adac43164646ef09df128d2db0652`
passed the guarded-root unit control and the constructed positive,
including one theory activation and exact group/S6/signed-row replay.
The whole test then exited 101 because the **test harness** asserted
that the altered-target negative must also invoke the theory. The
prospective [protocol](PROTOCOL.md) required theory activation only on
the positive and required the negative to return UNSAT. The assertion
ran before recording or checking the negative verdict, so that verdict
is unobserved in the initial attempt. Keep its receipt and streams.
[pcc:unverified]

Remove only that extra negative activation assertion, log the negative
activation count and whether the verdict is UNSAT, and retain its UNSAT
assertion. Do not change the encoder, lazy root clauses, curve, fixed
seeds, mask, target mutation, memory/time caps or positive assertions.
Commit this amendment and code before a new Rust1.88 release test build.
Run the amended constructed control exactly once in a fresh 120-second,
4-GiB process with create-new streams and receipt. Preserve both attempts
and all build costs. Do not run ordinary targets unless the amended
positive and altered-target negative both pass. [pcc:unverified]
