# Adaptive shifted schedule search for a 26-step SHA-256 SFS pair

Frozen before CNF generation and solving. Standing `[pcc:unverified]`. The preceding 12-trial screen and 5M-conflict `{4,12,13}` CNF both produced no witness. This is a separate exploratory input, selected after those outcomes. It makes no success-rate or comparative runtime claim.

## Conditional mechanism

The pair has a shared free chaining value. Its message difference support is `{3,11,12}`. Pin `W3=0` in the first block, `d3=delta=0x27f42515`, and `d11=d12=-delta` modulo `2^32`. Since `sigma0(delta)=delta`, the differences at `W18` and `W19` cancel; `W16..W25` are equal. The first expanded difference is at `W26`. A synthetic all-zero first head gives differing indices `{3,11,12,26,27,28}` through `W28`; this checks the arithmetic only.

If full state is equal after 13 steps, equal words `W13..W25` extend the collision through 26 steps. The differing `W26` makes the 27-step states unequal. A 26-step pair would improve the lab's verified 25-step count.

## Frozen instrument and budget

- Use `suite/examples/sha2_sfs_schedule_pin26.rs` copied byte-for-byte into the `b1de2d6d3b8c82b835af6dd78cef1a0d6bc2246d` study checkout. The core SHA-2 modules were checked byte-identical to the branch's starting main. The exporter creates a 13-step CNF with A equality at completed steps 1..13 except 4 and 5, E equality except 4..9, and full equality after step 13. It pins the message words and differences above. Its output map names the literal vectors for the chaining value and both blocks.
- Use `solve_schedule_pin26.py`, Python-SAT `1.9.dev27`, `cadical195` default configuration, one worker, 5,000,000 conflicts, external 600-second wall cap, and 4 GiB virtual-memory cap. This input uses no random seed. Record source, binary, CNF, map, and independent checker hashes in a committed run manifest before solving.
- Controls: the previously passed Rust and standalone Python 25-step checks; explicit `sigma0(delta)=delta` and synthetic schedule expansion through `W28`.

## Outcome rules

`Sat` requires an exact-support witness with a shared chaining value, two distinct 64-byte blocks, collision at 13 and 26 steps, and divergence at 27 using the separately written Python SHA-256. Then independently check 26 and 27 using the crate IR and direct Rust reference. Only a witness passing all checks can support a record claim, subject to the lab's proof-carrying claim gate. Preserve the complete model, witness, hashes, and replay command. If the solver reaches its conflict cap, report `Unknown`; if the wall cap fires, report `Timeout`. Neither implies infeasibility.
