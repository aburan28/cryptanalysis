# SHA-256 SFS two-perturbation local feasibility, frozen protocol

Study `sha2-sfs-local27-20261226`, preregistered 2026-12-26. Goal: find a local state assignment for the open `{4,12,13}` path in `problems/sha256-sfs-beyond-25-steps.md`, then attempt a 26- or 27-step semi-free-start collision. This study does not seek an attack on full SHA-256. The lab's 25-step result is the baseline; published SFS pairs reach 39 steps. All new results are `[pcc:unverified]` until separately adjudicated.

## Frozen inputs and randomness

- Instrument source: `isogeny-labs/cryptanalysis` `b1de2d6d3` (the previously pinned SHA-2 instrument) plus this branch's committed `suite/examples/sha2_sfs_local27.rs` copied byte-for-byte into that checkout. The `semi_free_start.rs`, `dense_lc.rs`, and `local_collision.rs` files have the same SHA-256 at `b1de2d6d3` and the task branch from `fc5630fb1`. The newer `main` suite fails compilation in unrelated modules. Preserve exact full commit, driver SHA-256, and binary SHA-256 in the run manifest before the first trial.
- `seed_manifest.json` SHA-256: `8367628c5ca3ed4e722cf0784d1dd85fcdba56d77b08161b3bf4076b98ae8477`. Four independent HMAC-derived 64-bit seeds. The same four numeric seeds are intentionally reused across arms; the CNFs differ, so this is a feasibility screen, not a matched runtime comparison. SAT phase randomization is the only random source. The 25-step pinned pair is a fixed control.
- No challenge secret or production target. Chaining value and message words are synthetic solver variables.

## Controls and arms

First run the existing `pinned_dense_pair_collides_at_25_not_26` test. Run `sat_path_pinned_25` as a solver positive control with its existing fixed register values and 1,000,000-conflict cap; if it cannot solve, report the control failure before interpreting any null trial.

All new arms use `sfs_by_sat_path` at `n=14`, message support `{4,12,13}`, and `A` equality at every step `1..14` except `5,6`. They require equal final state. The number `t` below is the *number of completed steps* in `PathSatOptions`. Arm A repeats the previous narrow path: `E` may differ only at `t={5,9,10}`. Arm B lets `E` differ at `t={5,6,7,9,10}`. Arm C lets `E` differ at `t={5,6,7,8,9,10}`. All arms pin modular message differences `d4=0x27f42515`, `d13=-d4`. These variants test whether nonzero intermediate `E` differences relieve the previously observed bottleneck.

Run each arm on all four manifest seeds in arm-major, replicate-ascending order. One worker at a time, 1,000,000 SAT conflicts per trial, external wall cap 180 seconds, virtual memory cap 4 GiB. Save one raw JSON row per trial, including `Sat`, `Unsat`, `Unknown`, timeout, or process failure; never drop failures or reroll a seed. A `Sat` pair is checked through the crate IR at 14 steps and a separate Python SHA-256 implementation. A local 14-step pair is only a feasibility witness, not a record.

If any arm yields a verified 14-step witness, attempt the documented `W4` message-schedule post-processing and then a bounded 26/27-step SAT/path search. Before that second stage, commit a protocol amendment with exact candidate, parameters, seeds, and budget. A record claim requires distinct messages, shared chaining value, equality at `n`, inequality at `n+1`, and agreement among IR, direct Rust, and standalone Python implementations. Preserve the full witness and exact replay command. A timeout or `Unknown` proves nothing about existence.

## Interpretation and stop

Primary outcome is the number of independently checked local witnesses by arm. No speed or probability claim will be made from four seeds. Stop the initial screen after all 12 trials or after a failed positive control; keep the raw results. If every arm is `Unknown`, the specific missing result is a 14-step local assignment under this support and these budgets. Do not extrapolate that the full path is impossible.
