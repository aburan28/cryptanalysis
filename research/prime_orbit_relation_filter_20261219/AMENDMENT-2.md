# Amendment 2 — fresh replication of cyclic-index direction

Frozen after development and before any held-out cyclic-index outcome: 2026-12-19.

Development completed 216/216 invocations with exact semantic and target parity. Candidate/baseline
is 0.9264266481 (95% CI 0.9132393364–0.9398043866), 17/18 cell medians below one. Amendment 1's
required pooled geometric mean ≤0.90 was not met, so its decision remains **inconclusive** and is
not relabeled by this amendment.

The remaining discriminating question is narrower: does the direction candidate < baseline repeat
on instances not used for filter or cyclic-index development? Run the unchanged baseline and cyclic
candidate binaries on full-decomposition cells for generic/j0/j1728, 20/24 bits, fresh seeds
53/71/89, ABBA ×3. `SEEDS-V2-HELDOUT.json` binds these inputs. No source, arithmetic, base sizing,
target, timing, or analyzer change is permitted between development and held-out execution.

Held-out correctness requires the same exact parity and target checks. Direction replicates if the
pooled upper two-sided 95% confidence bound is below 1.0 and every curve-kind subgroup geometric
mean is below 1.0. Report the measured effect and its interval without imposing a new minimum
effect threshold. Failure of either condition is inconclusive. This direction-only result does not
satisfy or replace Amendment 1's missed 10% gate and remains shared-host exploratory evidence.

Retain separate raw rows, manifest, analysis, replay, benchmark record, and report. Do not pool
development and held-out cells for a headline estimate. Large-prime replay controls remain exact
non-timing checks on all three curve kinds.
