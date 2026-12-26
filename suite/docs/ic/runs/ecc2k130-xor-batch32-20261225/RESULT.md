# Exact batch-32 parity propagation controls

The [prospective protocol](PROTOCOL.md) was committed at `44c945919`,
and its [pre-outcome prediction correction](AMENDMENT-01.md) at
`1a723c236`, before the native Rust implementation or outcomes. Commit
`bd279384d` adds an opt-in 32-decision XOR schedule. The initial root
pass, level-zero states and every prospective SAT return retain a full
CNF/XOR fixpoint. The existing eager behavior remains the default.
The separate-process controls were committed before build. No ordinary
target was queried at this stage. [pcc:unverified]

The Rust 1.88 release [test build](build.receipt.json) passed with cached
dependencies in 489.871 s wall, 1,231.091 s child user, 44.995 s child
system and 5,341,780 KB peak RSS. Binary SHA-256:
`062561add25503b27cab44643fcbaf08cc051a0af90aa275e620b6e099875db5`;
size 58,768,672 bytes. The build receipt SHA-256 is
`a09d59c90f15c9bd8630e642203e40ea6a8c60b68a3b7eb69a56d4b91a3f6b6e`.

The [small CNF/XOR equivalence unit](small_equivalence.receipt.json)
passed in 0.168 s wall and 7,448 KB peak RSS under 120 s/4 GiB. It
matched eager SAT/UNSAT answers on four deterministic parity/unit cases,
checked every returned model against its CNF and XOR, and observed a
batched parity conflict found only at the forced pre-SAT pass. This
tests a correctness safeguard, not general solver completeness.
[pcc:unverified]

The [constructed positive](constructed_positive.receipt.json) passed
exact group/S6/signed Frobenius row replay in a fresh process under
120 s/4 GiB: 8.159 s wall, 4.809 s child user, 3.208 s child system,
904,776 KB peak. The circuit had 228,178 variables, 647,955 CNF
clauses and 12,599 XOR rows; short-XOR conversion moved 4,287 rows to
18,846 clauses. One three-leaf theory activation found four roots and
inserted 516 guarded clauses. Solver counters were zero decisions and
conflicts, four XOR passes and 9,641 XOR row scans. [pcc:unverified]

The [altered-target negative](altered_negative.receipt.json) ran in a
separate fresh process under the same caps and returned UNSAT: 11.404 s
wall, 7.051 s child user, 4.145 s child system, 1,428,612 KB peak.
It used zero decisions, one XOR pass and one XOR conflict; theory did
not activate. The fixed wires are decided at level zero, so neither
control can measure the benefit of decision batching. The positive and
negative receipts have SHA-256s
`a62e6389ea9f1cae34cf2bbf244458b94f20c4baa163b9b4415b24fb8e57b42a`
and `22802fc3482bfa57223cfc941a92e9ed886bf1bb1ed7aa57649f43e932fe091a`.
[pcc:unverified]

Build plus three controls cost 509.602 s sequential wall, 1,242.956 s
child user and 52.353 s child system. The original twelve receipts and
streams occupy 6,501 bytes; nine files totaling 5,803 bytes are
committed here. The three nonempty raw stdout streams remain under
`.resume/xor-batch32-controls/` with hashes in the committed receipts.
There is no ordinary relation yield or rank for this candidate yet, no
matched signed-Frobenius rho result and no ECC2K-130 scalar or
`p^{o(1)}` oracle. [pcc:unverified]

The subsequent [frozen ordinary panel](../ecc2k130-xor-batch32-ordinary-20261225/RESULT.md)
reached the 100-conflict budget on all four coordinate-only targets
without a witness; its verified relation yield and rank are zero. [pcc:unverified]
