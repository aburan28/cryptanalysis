# Novel structures lane

## Files

- [`MYTHOS_REPORT.md`](MYTHOS_REPORT.md) — original candidate report, left unmodified.
- [`SOURCE_REVIEW.md`](SOURCE_REVIEW.md) — independent adversarial review against the supplied database source pack and the common/novel-structure prompts.

## Review outcome

No candidate is cleared for a public novelty, performance, benchmark, or PCC claim. The review recommends:

- **Small analytical simulators first:** C1 SVL-Map, C3 RSRF, C6 RPDA, C7 EEDC, and C8 BOFI, each only after the specified semantic/model repairs and gates.
- **Small Rust microprototype after invariant repair:** C9 H2B. C7 and C1 may advance to Rust only after simulator support; C6 and C8 need stronger simulator evidence first.
- **Rejected in the submitted form:** C2 SRMS as a novel competitively guaranteed scheduler, C4 SIHC for unsafe GC, C5 TFHL for incorrect old-snapshot lookup and an unsupported head bound, and C10 DVL as principally an application of Myers' known construction.

The revised information-gain order is **C7 → C1 → C8 → C6 → C3 → C9**. See the review for prior-art boundaries, correctness failures, strong baselines, best/worst workloads, support/kill gates, and resource limits.

This was a documentary/analytical review only: no code, simulator, benchmark, literature search, Lean proof, commit, or pull request was produced.
