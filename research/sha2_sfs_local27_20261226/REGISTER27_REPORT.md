# Reduced register-condition attempt: wall timeout

Status: exploratory, `[pcc:unverified]`. No SHA-256 SFS witness or new lab record was found. The verified lab count remains 25 steps.

The adaptive [protocol](REGISTER27_PROTOCOL.md) and source were committed at `b701e70d6`; the [manifest](REGISTER27_MANIFEST.json) and production CNF were committed at `2dd8fe483`, before solving. By replacing steps 12 and 13 with the exact E8/Ch modular condition, this input isolates the unresolved register assignment in 14,376 variables and 61,027 clauses. The exporter eight-round standard-IV control and a separate synthetic tail-cancellation control passed. This reduces encoding size compared with the prior suffix input (17,724 variables, 75,484 clauses), without establishing a solve speedup.

One Python-SAT 1.9.dev27 `cadical195` process ran with one worker, a 5,000,000-conflict cap, a 600-second external wall cap, and a 4 GiB virtual-memory cap. The external wall cap fired: process exit `124`. The solver returned no verdict, conflict statistics, or model; its stdout and stderr were empty. The checker did not create `result.json`. The retained `timeout.json` is a post-run classification from exit `124`, not solver output. The witness reconstruction and independent SHA-256/Rust checks had no candidate to evaluate. This timeout does not imply the path is unsatisfiable.

| Retained artifact | SHA-256 |
| --- | --- |
| `runs/register27/timeout.json` | `56dab6b7033618e7995fef349c62d252a7dfb4b325d610f8dd89ba67a22dc5bf` |
| `runs/register27/solver.stdout` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/register27/solver.stderr` | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `runs/register27/solver.exit` | `ca2ebdf97d7469496b1f4b78958f9dc8447efdcb623953fee7b6996b762f6fff` |

The next useful step is to select or derive register differences with bit-level characteristic propagation, then pin those values for a residual solve. Merely shrinking the full-value CNF and repeating CaDiCaL has not produced a path at the declared limits.
