# Special-endomorphism implementation diagnostics

**Status:** small non-confirmatory diagnostics. All measurements are `[pcc:unverified]` pending Mythos outcome review. These runs are not the frozen 32-bit, Frobenius, rho/GLV, statistical-gate, or six-target confirmatory panel.

## Artifacts and replay

- Corrected driver commit: `364aefd61`.
- `run-a-corrected.jsonl`: replay root `3ad0e395ab648842112b13ca3a89e02c28289cb0c60ef23551d7cd7214d94a87`; verifier `verified=true` `[pcc:unverified]`, 5 pair certificates and 1 rank certificate.
- `run-b-corrected.jsonl`: replay root `3495a0ff95473aa4da1615aafc415f5ed211e07b4e9087a23932c4291a1e84e5`; verifier `verified=true` `[pcc:unverified]`, 5 pair certificates and 5 rank certificates.
- `run-b-invalid-old-table.jsonl` is retained only as the rejected 10-entry implementation record and is not evidence.

## A / j=0 diagnostic

At six negation-folded x classes, NF has 36 entries and OI has exactly 12, the required `N²/3` reduction. NF, OC, OI, and T did not reach full native rank at the deterministic cap. The two-unknown Rnd arm reached rank 2 with reversed-pivot replay and verified its base logs. Three distinct natural targets verified `[pcc:unverified]`, but the complete four-natural-plus-two-planted endpoint was not run.

## B / j=1728 diagnostic

At four x classes:

- NF has 16 entries; OI and T have exactly 8, the accepted `N²/2` reduction.
- `f_B=0`; there are two antipodal one-unknown rows.
- NF/OC have full native rank 4; OI/T have full native rank 2, all with reversed-pivot replay and verified base logs.
- Transport rank increment is exactly 0.
- Three distinct natural targets verified `[pcc:unverified]`, but the complete six-target endpoint remains blocked.

This is positive implementation evidence for the corrected x-entry orbit construction and relation/rank certificates. It is not evidence for H_B1, an end-to-end advantage, or a scaling law. The small instance and complete natural rank make it unsuitable for a speedup ratio claim `[pcc:unverified]`.

## Blocked evidence

C/Fp3, R0, frozen 32-bit instances, null/generic panels, rho/GLV, combined W, statistical gates, full geometric replay, and the complete six-target endpoint are not implemented. Censored/rank-capped arms cannot win, and no panel-level hypothesis is promoted.
