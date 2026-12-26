# Adaptive follow-up: schedule-pinned 27-step route

Frozen before this follow-up's CNF generation and solve. The first [panel](REPORT.md) found no 14-step local witness at its budgets (4 `Unknown` in A; 4 timeouts in B; 3 `Unknown` and 1 timeout in C). This follow-up is adaptive to that negative panel and makes no confirmatory rate or speed claim. Standing `[pcc:unverified]`.

## Exact claim under test

The two messages share a free SHA-256 chaining value and differ in head words `{4,12,13}` only. Set `W4=0` in message 1, `d4=delta=0x27f42515`, and `d12=d13=-delta` modulo `2^32`. The SHA-256 small `sigma0(delta)=delta`. The schedule recurrence then gives equal `W16..W18`; at `W19`, `d12` cancels the `sigma0(W4)` difference; at `W20`, `d13` cancels `d4`; `W21..W26` remain equal. Because small `sigma0` is bijective, `W27` differs through `W12`.

If a pair has equal full state after 14 steps under these message constraints, equal `W14..W26` extends the equality through 27 steps. Its distinct `W27` makes the 28-step state unequal. A SAT witness satisfying the local state condition would therefore be a 27-step SFS pair, improving the lab's 25-step baseline. This is a conditional mechanism, not an observed collision.

## Instrument and fixed input

- Exporter: `suite/examples/sha2_sfs_schedule_pin.rs` from this PR, copied byte-for-byte into the previously pinned `b1de2d6d3` checkout. It uses the shared `CnfBuilder` and `encode_sha256_trace` for 14 steps. The core SHA-2 modules are byte-identical between that checkout and the branch's starting `main`. Record the exact exporter source commit, source hash, binary hash, CNF hash, and input-map hash before solving.
- A register equality at completed-step indices `1..14` except `5,6`; E equality except `5,6,7,8,9,10`; all state equal after step 14. `W4=0` and the three modular differences above. No randomized instance generation or seed selection.
- Solver: Python-SAT `1.9.dev27`, CaDiCaL 1.9.5 backend (`cadical195`), default deterministic configuration, one worker. `solve_schedule_pin.py` checks the DIMACS and variable map counts, applies a 5,000,000-conflict budget, and writes the complete solver model if SAT. External wall cap 600 seconds, process virtual-memory cap 4 GiB. A timeout is `Timeout`, a conflict cap is `Unknown`, and an `Unsat` without a proof certificate is only a solver verdict.
- Controls: the first panel's three positive 25-step checks, plus explicit arithmetic `sigma0(delta)=delta` and a standalone expansion check showing the chosen head differences yield equal `W16..W26` and differing `W27` on a synthetic all-zero head. The latter validates the mechanism but does not prove the state path exists.

## Acceptance and next action

Any SAT model must decode to a shared chaining value and two distinct 64-byte blocks. Check support and modular differences from the decoded bytes. Check equality at 14 and 27 steps and inequality at 28 using the separately written Python SHA-256. Independently run the crate IR evaluator and direct Rust reference at 27 and 28. Keep CNF, input map, raw solver status, model, witness and checks, with digests and an exact replay command. Only after all checks pass may a 27-step lab record be reported; the lab's proof-carrying claim gate still applies.

If no SAT witness appears at this bounded attempt, report the exact status and leave the record at 25. The next discriminating action would be a different state template or a different delta, preregistered separately; repeating this same bounded run is only a replay check.
