# Shifted 26-step SHA-256 SFS attempt: bounded Unknown

Status: exploratory, `[pcc:unverified]`. No witness was found, so the lab's verified count remains 25 steps. The result does not establish infeasibility.

The protocol and source were frozen in [SHIFT26_PROTOCOL.md](SHIFT26_PROTOCOL.md) at commit `ebb05c73a`; the generated input and exact replay command were frozen in [SHIFT26_MANIFEST.json](SHIFT26_MANIFEST.json) at commit `dd1a2650e`, before solving. This shifted `{3,11,12}` local-path CNF had 20,514 variables and 87,042 clauses. Its synthetic schedule control showed equal `W16..W25` and a difference at `W26`, so a 13-step full-state equality would extend to a 26-step SFS collision.

One Python-SAT 1.9.dev27 `cadical195` run used one worker, a 5,000,000-conflict cap, a 600-second wall cap, and a 4 GiB virtual-memory cap. It returned `Unknown` at the conflict limit after 389.772 seconds: 20,219,779 decisions, 328,413,679 propagations, and 194,082 restarts. No model was returned. The witness checker and Rust IR/direct checks therefore had no candidate to evaluate. The solver process exited zero and stderr was empty.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/shift26/result.json` | `b2a94cff9e99ca19091e476ae53fc859af447f0c6c5479229ea37127abf760f4` |
| `runs/shift26/solver.stdout` | `e78c34139e1e44b67d83a4401140aa3f0ae167eb2c08c05f5322d36ba7f7052c` |
| `runs/shift26/solver.stderr` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/shift26/solver.exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |

This is a second hard input in the same construction family, not an independent success-rate replicate. The next useful task remains finding and checking a feasible two-perturbation register-difference assignment, then pinning it before a residual solve. Repeating the same unpinned CNFs at nearby budgets is not a new path construction.
