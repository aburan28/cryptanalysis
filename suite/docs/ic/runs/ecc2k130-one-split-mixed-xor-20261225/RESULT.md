# One-split short-XOR constructed control

The [prospective protocol](PROTOCOL.md) was committed at `7ba04bccb`
before implementation or outcome. Commit `278d92de8` added a named Rust
control and create-new capped runner before the test. The one-split
threshold-128 field multiplier, factor-base family, adjacent mask,
fixed-target S3 and exact group/S6/signed-row verifier were unchanged.
Only XOR rows of arity at most four were converted to equivalent CNF
before search. [pcc:unverified]

The Rust1.88 release test [build](build.receipt.json) passed in 496.655 s
wall, 1,241.688 s aggregate child user, 45.859 s child system, and
5,334,348 KB peak child RSS with cached dependencies. The test binary
SHA-256 was
`285c4189e5be2c7d29e20ec98b98f69d0c458bb6de97cc113ef74f5628afc555`.
Build receipt SHA-256:
`1a25ae8e2594bf35dc79b68871d539c5779bf4f311eed951a4c4d06e098421ae`.

In one fresh [capped control](two_arm_fixed.receipt.json), the solver
lowered **6,181 short XOR rows** to **26,586 CNF clauses** in 0.128 s.
The complete constructed circuit contained 311,248 variables, 888,561
stored CNF clauses and 16,415 native XOR rows, with 8.355 s total
construction and conversion time. The exact fixed positive returned a
witness that passed group/S6 and signed-row replay in the Rust control;
the same fixed wires with the altered target returned UNSAT. The test
passed in 25.584 s whole wall, 13.924 s child user, 11.510 s child system
and 3,082,400 KB peak child RSS under the declared 120 s and 4 GiB caps.
Receipt SHA-256:
`22388abf3753da3c5af4b1595f39c0ea3b68c5f6f0373d957fa3c9a4f0b01419`.
[pcc:unverified]

The prior native-XOR one-split control used the same logical circuit but
had 861,975 CNF clauses and 22,596 XOR rows. It aborted during solving
under the same 4-GiB cap after 35.019 s, with 3,579,324 KB peak RSS and
no verdict. The present encoding passed the constructed positive and
negative. This comparison shows a bounded resource improvement for
these controls; an OOM run has no measured solve time to use for a speed
ratio. The complete cached-dependency build plus control cost 522.238 s
sequential wall. The six raw streams and receipts occupy 3,064 bytes,
excluding the compiled binary and Cargo cache. Raw stdout/stderr remain
under `.resume/one-split-mixed-xor/`, with hashes in the receipts.
[pcc:unverified]

This is a **constructed witness control**, not ordinary-target relation
yield. No blinded ordinary target has been queried with this encoding,
and it has no independent relation rank, matched rho speedup, public
scalar or `p^{o(1)}` oracle result. A separate prospective ordinary
panel and independent native replay are required before such claims.
[pcc:unverified]
