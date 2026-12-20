# Hashed-tensor F67 all-target scaling protocol

Protocol `EXP-HASHED-TENSOR-E2E-P67-20261220-V1`, frozen before outcomes. This is the larger-prime successor
to `TENSOR-E2E-PROTOCOL.md`, whose six-target F5 control completed with byte-identical reports and separate
replay. `[pcc:unverified]`

Use the unchanged original `reduction::solve` tensor path and coordinate evaluator at source
`dbd2758439140232403ea1c4568c4fdbf13000d7`. The public curve is
`E: y^2=x^3+3x+5` over `F_67`, prime subgroup order 53, cofactor 1 and generator `(1,3)`. Frozen input
`tensor_e2e_p67.json` uses two slots, 16 fresh-seed trials, 4096 columns, two billion charged steps per
call, 2,000,000 vector entries, one million integer bits, target limit 52 and fixture seed 20261222.
The input target is the generator as an ignored placeholder.

The evaluator visits every `d=1,...,52`, generates `[d]G` itself and passes only target coordinates to the
solver. Expected scalars remain evaluator metadata. Every target uses the same frozen solver seed; recorded
replay uses the separately derived seed. Retain all certificates, errors, actual backends, relation counts
and solve/replay/fixture-generation work. No target or failure is dropped.

Resource ceiling: 52 original-tensor calls and at most 832 fresh-seed trials per report, two reports, one
separate replay per report, local CPU only. No wall-time comparison, paid job or external pod is used.
A timeout, partial report or resource error remains unresolved and is not a negative algorithm result.

Acceptance requires 52 distinct targets, 52 independently replayed expected recoveries, zero solver/replay
errors, `all_verified=true`, `work_complete=true`, two byte-identical reports and successful
`verify-coordinate` on both. `[pcc:unverified]` A partial panel preserves every row and leads to a concrete
machinery diagnosis without relaxing these criteria.

The F5 control used Functional finite-size fallback with zero recursive calls. `[pcc:unverified]` Inspect
the F67 backend and recursive counters directly. Neither panel establishes the ePrint2026/3187 asymptotic
runtime, a practical speedup or an independent novelty claim. Growing-size performance requires a separate
same-target rho protocol with charged setup and query intervals.

Raw evidence goes to `raw/tensor-e2e-p67/` with protocol/input/source/binary hashes and replay logs on NAS.
Update the study's combined report and figure after inspecting all rows.
