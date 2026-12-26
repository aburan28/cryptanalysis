# Local-suffix CNF for a conditional 27-step SHA-256 SFS pair

Adaptive exploratory protocol, frozen before the production CNF and solver run. Standing `[pcc:unverified]`. The 12-trial panel and two full-prefix schedule-pinned CNFs all produced no witness at their bounds. This method removes four shared prefix rounds from the `{4,12,13}` path; it is not an independent rate replicate and makes no runtime speedup claim.

## Equivalence and claim under test

SHA-256 step inversion is exact when its message word is fixed: recover old `a,b,c` from new `b,c,d`, old `e,f,g` from new `f,g,h`, compute `T2`, then `T1 = new_a - T2`, `old_d = new_e - T1`, and `old_h = T1 - Sigma1(old_e) - Ch(old_e,old_f,old_g) - K_t - W_t` modulo `2^32`. Therefore any shared state before step 4 has a unique shared predecessor chaining value for chosen common `W0..W3=0`. A SAT model of steps 4..13 can be lifted to a full 14-step pair without guessing a prefix.

Pin first-block `W4=0`, `d4=0x27f42515`, and `d12=d13=-d4`. Set `W0..W3=0` in both blocks. The 10-round local CNF starts from a free shared eight-word state before step 4. It constrains A equality after local rounds 1..10 except 1,2; E equality except 1..6; and final full-state equality. Any model must be reconstructed to a chaining value and checked against the standalone SHA-256 at 14 and 27 steps, with divergence at 28. The schedule mechanism is the same as [AMENDMENT.md](AMENDMENT.md).

## Frozen instrument and limits

- Exporter `suite/examples/sha2_sfs_suffix27.rs`, copied byte-for-byte into the `b1de2d6d3b8c82b835af6dd78cef1a0d6bc2246d` study checkout, uses `CnfBuilder` and its own explicitly indexed SHA-256 rounds 4..13. An embedded constant-input control compares all ten rounds with the independently computed standard-IV/all-zero-block state after step 14. A temporary control export was used to exercise that self-test before freezing the production input.
- Solver/checker `solve_suffix27.py` uses Python-SAT `1.9.dev27` with `cadical195`, default deterministic configuration, one worker, 5,000,000 conflicts, external 600-second wall cap, and 4 GiB virtual-memory cap. No random seed. It checks K constants against the separate Python SHA-256, and its four inverse-round controls passed on the standard IV/all-zero block. Pin source, binary, production CNF, map, and checker hashes in a committed manifest before solving.
- Existing positive controls: the crate's pinned 25-step pair and the separately written Python SHA-256 check. Retain every model, result, log, and exact replay command.

`Unknown` at the conflict cap and `Timeout` at the wall cap are bounded outcomes. No witness means no new record. A model is only a candidate until the reconstructed full pair passes the independent Python checks at 14/27/28 and the crate IR and direct Rust checks at 27/28. Any record claim still requires the lab's proof-carrying claim gate.
