# B-tree lead review

This directory contains the generated B-tree design note and an independent review against the supplied database source pack and task prompts.

- [`MYTHOS_REPORT.md`](MYTHOS_REPORT.md) — original unexecuted candidate designs, unchanged.
- [`SOURCE_REVIEW.md`](SOURCE_REVIEW.md) — source-fidelity findings, correctness/model issues, comparability requirements, and ranked support/kill gates.

## Review outcome

The review retains five leads for gated falsification (C5, C3, C6, C1, C2), keeps C7 as a narrow scheduling experiment, and rejects C4 **as currently specified** because its mode-transition protocol permits a lost update and its chain bound is not established. None of the candidates has an independently established novelty or performance claim.

Recommended order:

1. **C5 LCS-split** — repair exact routing and duplicate/mutation semantics.
2. **C3 DBC-tree** — repair drift/recovery proofs and add current augmentation baselines.
3. **C6 GAD** — isolate speculation from CSB+ placement and ordinary prefetch.
4. **C1 Bδ-tree** — close range-delete/insert, crash, and MVCC races before timing.
5. **C2 XC-tree** — begin with allocation/crash models and command/byte/tail accounting.
6. **C7 SAL** — generalize the append separator and compare strong preemptive splits.
7. **C4 CDN** — require a corrected, model-checked protocol before implementation.

The detailed review requires matched dynamic semantics, separate static/layout references, path/I/O/cache metrics, tail and adversarial workloads, crash/mutation tests, and explicit SIMD, allocator, NUMA, code-layout, and background-work controls. No benchmarks were run for this review.
