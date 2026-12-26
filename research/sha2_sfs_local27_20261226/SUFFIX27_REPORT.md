# Prefix-free local suffix: bounded Unknown

Status: exploratory, `[pcc:unverified]`. No SHA-256 SFS witness or new lab record was found. The verified lab count remains 25 steps.

The adaptive [protocol](SUFFIX27_PROTOCOL.md) and source were committed at `826010af5`; the [manifest](SUFFIX27_MANIFEST.json) and production CNF were committed at `eefc3189f`, before solving. Round invertibility permits the shared state before step 4 to be free, then a full chaining value to be reconstructed by reversing four zero-message rounds. The exporter encoded only steps 4..13 of the `{4,12,13}` path. Its standard-IV/all-zero-block ten-round self-test passed, as did the four independent Python inverse-round controls. The production CNF has 17,724 variables and 75,484 clauses, compared with 21,398 variables and 90,883 clauses for the earlier full-prefix input. This is an encoding-size observation, not a runtime speed claim.

One Python-SAT 1.9.dev27 `cadical195` run used one worker, a 5,000,000-conflict cap, a 600-second wall cap, and a 4 GiB virtual-memory cap. It returned `Unknown` at the conflict cap after 423.798 seconds, with 21,747,214 decisions, 299,343,782 propagations and 196,444 restarts. It returned no model. The witness reconstruction and independent 14/27/28-step checks therefore had no candidate to evaluate. The process exited zero with empty stderr.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/suffix27/result.json` | `2ca1d59b38c877c0be8c195491c101974e5f9ebef7a45ce05ee16cb7fc95fe40` |
| `runs/suffix27/solver.stdout` | `64042cb17bccd63c82166e14f9574ddd6efcbc40e44d2a759f17a0275e52dca5` |
| `runs/suffix27/solver.stderr` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/suffix27/solver.exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |

This removes one source of CNF overhead but leaves the hard two-perturbation register conditions unresolved. A next attempt should supply a feasible register-difference characteristic and pin its values before a residual SAT solve. The `Unknown` verdict does not prove this path infeasible.
