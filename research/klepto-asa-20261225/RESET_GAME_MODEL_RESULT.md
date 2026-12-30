# Exact saved-state carrier-bit transition check

The [pre-outcome protocol](RESET_GAME_MODEL_PROTOCOL.md) and
[`reset_game_model.py`](reset_game_model.py) were pushed at source commit
`1495b296aae26186ca4adb2655704c1a5936d3fc` before execution. The
script SHA-256 is
`78904168ca9bce06523a87d7e6e461bf3edb0f96bafe247f71ceb3780baeb526`.
The first `python3 research/klepto-asa-20261225/reset_game_model.py` run
exited zero; the UTC result record was taken at 2026-12-25T18:08:09Z.

| Trial cap `s` | Target match | Saved-bit agreement | Fresh-target agreement | Event-rate gap | Equal-prior guessing advantage |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | `1/2` | `1/2` | `1/2` | `0` | `0` |
| 2 | `3/4` | `5/8` | `1/2` | `1/8` | `1/16` |
| 4 | `15/16` | `113/128` | `1/2` | `49/128` | `49/256` |
| 8 | `255/256` | `32513/32768` | `1/2` | `16129/32768` | `16129/65536` |

The script enumerated every length-`s` fair candidate-bit stream for each
target bit and asserted the frozen formulas. For `s>=2`, the same saved bit
requested on two forked continuations has a different joint output law
from independently refreshed target bits. This independently reproduces
the conditional figures in [RESULT.md](RESULT.md) and pinpoints the
`G1 -> G2` and `L1 -> L2` state-reset transitions in Hodges and
Stebila's [Figures 2, 8, 15–17 and Theorems 2 and 5](https://d-nb.info/1240924720/34).

This is **model-level evidence** under collision-free fresh candidate
outputs and readable ideal oracle bits. It does not simulate the paper's
full encryption scheme, bound finite min-entropy collisions, resolve every
possible interpretation of the game pseudocode, or prove a practical
attack. Independent review is needed before calling the published theorem
false; the claim remains a provisional proof-transition gap
`[pcc:unverified]`.
