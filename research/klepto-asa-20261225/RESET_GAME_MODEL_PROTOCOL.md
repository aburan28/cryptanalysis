# Saved-state carrier-bit transition: exact model protocol

Freeze this protocol and `reset_game_model.py` before its first execution.
The source is Hodges and Stebila, *Algorithm Substitution Attacks: State
Reset Detection and Asymmetric Modifications* (2021), Figures 2, 8, 15–17
and Theorems 2 and 5:
<https://d-nb.info/1240924720/34>. This is an independent finite-state
check of one stated game transition, not an implementation or a finding
about a deployed signer `[pcc:unverified]`.

Model a saved state immediately after output 1 with a fixed next carrier
bit `B`. The first continuation and a continuation after `Reset(1)` both
request `B`. For each continuation, draw a fresh length-`s` sequence of
independent fair oracle bits, return the first bit matching the requested
target or the final bit if no match occurs. The comparison game instead
draws an independent fair target bit for each continuation. Assume no
repeated candidate ciphertext and no prior oracle query; this deliberately
excludes the paper's min-entropy collision correction. The detector reads
the two returned oracle bits and tests equality. Enumerate all `2^s`
candidate sequences for each target bit, combine independent continuations
exactly as rational probabilities, and report the event-rate gap and the
paper's equal-prior detection advantage (half the gap) for `s=1,2,4,8`.

Before observing output, the expected conditional formulas are
`q_s=1-2^-s`, saved-state agreement `q_s^2+(1-q_s)^2`, fresh-target
agreement `1/2`, and advantage `(q_s^2+(1-q_s)^2-1/2)/2`. The script must
assert these formulas and the saved-index fork property; a mismatch is a
failure, not a reason to revise the model after execution. Exact fractions
are primary. No statistical test or curve-security inference is planned.

Run from the repository root:

```sh
python3 research/klepto-asa-20261225/reset_game_model.py
```

Record the command, UTC time, source commit, output, and limitations in
`RESET_GAME_MODEL_RESULT.md`. Classification: a model-level proof-transition
check only. It does not establish the theorem's full counterexample until
the game parsing and finite-entropy correction are independently reviewed
`[pcc:unverified]`.
