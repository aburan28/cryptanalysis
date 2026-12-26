# Schedule-pinned SHA-256 SFS follow-up: no witness at 5M conflicts

Status: exploratory, `[pcc:unverified]`. The lab's verified step count remains 25. This result is a bounded `Unknown`, not evidence that the 27-step path is impossible.

The adaptive protocol and exact acceptance test were frozen in [AMENDMENT.md](AMENDMENT.md) at commit `997088b74`. The generated input and replay details were frozen in [SCHEDULE_PIN_MANIFEST.json](SCHEDULE_PIN_MANIFEST.json) at commit `9984b35f2`, before the solver ran. The instance has 21,398 variables and 90,883 clauses. It pins `W4=0`, differences at head words `{4,12,13}`, and a 14-step local state template that would extend to a 27-step collision if satisfied. The standalone arithmetic control found differing schedule indices `{4,12,13,27}` through `W27` for an all-zero first head.

One Python-SAT 1.9.dev27 `cadical195` run used one worker, a 5,000,000-conflict budget, a 600-second wall cap, and a 4 GiB virtual-memory cap. It returned `Unknown` at the conflict limit after 458.345 seconds, with 36,846,586 decisions, 433,164,218 propagations, and 212,813 restarts. No model was returned. Consequently the Python 27/28-step witness checks and Rust IR/direct checks were not applicable. The process exited zero; stderr was empty.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/schedule_pin/result.json` | `153559a7f321f5fc99b3678bc909ecfc5d1c880016b88a9a2ccf4ead7eb8cce1` |
| `runs/schedule_pin/solver.stdout` | `6f636a80a53e17365baa65ce6900ae73181ff60db55837cb91908ea2d6956793` |
| `runs/schedule_pin/solver.stderr` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/schedule_pin/solver.exit` | `9a271f2a916b0b6ee6cecb2426f0b3206ef074578be55d9bc94f6f3fe3ab86aa` |

The prior [first panel](REPORT.md) also yielded no witness in 12 bounded trials. This schedule-pinned run reproduces the earlier known hard `{4,12,13}` route with a stronger fixed schedule constraint and a larger conflict budget; it is not an independent new path family. Further repetitions of this CNF at nearby budgets have little diagnostic value. The next useful work is to construct a feasible local register-difference assignment for a two-perturbation path, then pin those register values and solve the residual SAT instance. A different support or delta should be registered as a separate experiment.
