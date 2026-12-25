# LSM lead review

This directory contains the generated LSM candidate note and an independent source review.

- [`MYTHOS_REPORT.md`](MYTHOS_REPORT.md) — original candidate report, retained unchanged.
- [`SOURCE_REVIEW.md`](SOURCE_REVIEW.md) — novelty, correctness, accounting, baseline, workload, and experiment review.

**Status:** design review only. No benchmarks or simulator runs were performed, and no PCC claims are made.

## Review outcome

No candidate is accepted unchanged. The actionable order after revision is:

1. **C1 ROM** — test the rent-based compaction law in a closed-loop Rust simulator; do not extend its isolated ski-rental bound to the coupled LSM without proof.
2. **C6 LIN** — test globally bounded filter covers; charge deferred rebuilds and total pinned memory.
3. **C7 ISB** — replace the continuous debt argument with a discrete, burst-aware controller and account for shared queues and offered load.
4. **C2 RES** — fix snapshot deletion-gap correctness before any performance experiment.

**C3 XSR** is downgraded to a trace-only engineering screen. **C5 FLL** is rejected as a standalone novelty claim because it primarily recombines per-range LSMs and known geometry tuning. **C4 PDV** is rejected as written because row identity, delete serialization, snapshots, and crash recovery are not yet sound.

Any later experiment must use random/overwrite/delete steady-state compaction rather than a sequential load, strong matched baselines, exact WAL/blob/device-WA definitions, peak temporary space, p99/p99.9 with offered load, and explicit hardware-versus-emulation labels. See the full review for support and kill gates.
