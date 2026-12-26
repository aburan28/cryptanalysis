# Reduced register-condition search for a 27-step SHA-256 SFS pair

Adaptive exploratory protocol frozen before production CNF generation and solving. Standing `[pcc:unverified]`. The earlier full-prefix and prefix-free `{4,12,13}` searches reached their conflict caps without witnesses. This input eliminates two more rounds by expressing their correction requirement as one modular equation. It makes no runtime or success-rate claim.

## Derived local condition

The pair starts from a free shared state before step 4, with common `W0..W3=0`, first-block `W4=0`, `d4=delta=0x27f42515`, and `d12=d13=-delta` modulo `2^32`. Steps 4..11 are encoded. Require A equality after each step except 4,5 and E equality after steps 10,11. These conditions force `dE9=delta` (A9 equality absorbs the A5 difference). At step 12, A and E can both become equal only when `dT1_12=0`. Since E11 and E10 are equal, this is exactly

`E8' + Ch(E11',E10',E9') = E8 + Ch(E11,E10,E9) + delta (mod 2^32)`.

At step 13, `dE9=delta` and `d13=-delta` make `dT1_13=0`; E12, E11 and E10 are already equal. Thus the two omitted steps yield full-state equality after step 13. Common `W14..W15=0` and equal expanded words `W16..W26` extend the collision through 27 steps; the first differing expanded word is `W27`, so the pair must diverge at 28. This is a conditional derivation, not an observed witness.

## Frozen instrument and limits

- Exporter `suite/examples/sha2_sfs_register27.rs`, copied byte-for-byte into the `b1de2d6d3b8c82b835af6dd78cef1a0d6bc2246d` study checkout, uses `CnfBuilder` for SHA-256 steps 4..11 and the modular E8/Ch condition. It fixes `W12..W15` of the first block to zero, `W12,W13` of the second to `-delta`, and common `W14,W15=0`. This is valid because only the differences in W12/13 matter for the omitted-round equalities. Its constant-input eight-round control passed against the independent standard-IV/all-zero-block SHA-256 state after step 12. A temporary control export exercised that self-test before the production input was frozen.
- A separate direct arithmetic control started from equal state words except `E9'=E9+delta`, `E8'=E8+delta`, chose `E11=0xffffffff` so Ch ignores E9, and confirmed that `W12'=W13'=-delta` makes the states equal after step 13. This checks the sign and indices of the omitted-round equation; it is not a collision witness.
- Solver/checker `solve_register27.py` uses Python-SAT `1.9.dev27` with default `cadical195`, one worker, 5,000,000 conflicts, external 600-second wall cap, and 4 GiB virtual-memory cap. No random seed. The checker reconstructs the shared chaining value by reversing steps 0..3 with zero words, then uses the separately written SHA-256 to check the full pair. Pin all source, binary, CNF, map, and checker hashes in a committed manifest before solving.

Retain the complete model, decoded pair, result and raw logs. A SAT model is a candidate until exact support and differences, equality at 14 and 27, and inequality at 28 pass standalone Python and crate IR/direct Rust checks. Any record claim remains subject to the lab's proof-carrying claim gate. `Unknown` at the conflict cap or `Timeout` at the wall cap does not imply infeasibility.
