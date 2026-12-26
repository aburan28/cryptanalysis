# RBTREE Research Notes

- [`MYTHOS_REPORT.md`](MYTHOS_REPORT.md) — original proposal report, preserved unchanged.
- [`SOURCE_REVIEW.md`](SOURCE_REVIEW.md) — independent review against the database-structures source pack and COMMON/RBTREE prompts.

## Review outcome

No candidate is approved as written. The actionable ranking is **repair-first**, not a performance or novelty endorsement:

1. **C7 LedgerRank:** repair rotation/ledger semantics; begin single-threaded; add the 2026 concurrent augmented-tree baseline before concurrency claims. [pcc:unverified]
2. **C4 FrostRB:** define balance-preserving subtree replacement and prove complete freeze/thaw amortization for cold-scan/hot-write workloads.
3. **C2 DL-WAVL:** restrict to insert-only until shallowest-first repair has a progress proof; the current deletion mode invalidates the height certificate.
4. **C1 RotCoW-RB:** model-check lookup/deletion/iteration semantics and specify atomics and EBR before implementation.

**Rejected as written:** C3 TopCache (invalid seqlock/cache law and no new worst-case advantage), C5 ERB (contradictory reshape bounds and incomplete dynamic layout), and C6 MassScape (unrepresentable mass trigger and unspecified aging/concurrency semantics).

All surviving work requires adversarial model-based differential tests, explicit allocator/reclamation controls, and matched standard RB, WAVL/AVL, and optimized B-tree baselines. No benchmarks were run and no PCC claims are made by the review.
