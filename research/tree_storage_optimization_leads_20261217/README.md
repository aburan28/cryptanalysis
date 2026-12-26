# Novel database structures and tree optimization leads

**Coordination status:** active; no benchmark or novelty claim is verified. All candidate structures and unexecuted predictions are `[pcc:unverified]`.

This batch seeks genuinely novel database data structures, with LSM-tree, red-black-tree, and B-tree research as both optimization lanes and strong baseline families. A new name, a learned-model wrapper, or an undifferentiated composition of known techniques does not qualify as a novel structure.

## Method

- Four independent requests use `claude-mythos-5-1` with `effort=max` and 64,000 output tokens through the Anthropic Batch API via Delphi workload-identity federation.
- Frozen prompts are in [`prompts/`](prompts/). Request IDs are `database-structures-20261217-{lsm,rbtree,btree,novel}`.
- Independent primary-literature retrieval checks LSM, ordered in-memory, B-tree, learned-index, concurrency, and storage-engine claims through 2026-12-17.
- Each candidate must define its representation, invariants, operations, asymptotic and physical costs, correctness semantics, strong baselines, best and worst workloads, and a smallest discriminating experiment with support and kill gates.

## PR layout

Tracking PR: **isogeny-labs/cryptanalysis#2997**. Separate reviewed PRs cover LSM-derived structures, RB-tree-derived and ordered in-memory structures, B-tree-derived structures, and blue-sky cross-workload database structures. No implementation benchmark was executed by this lead-generation batch.

| Lane | Reviewed research PR |
|---|---|
| Ordered in-memory and RB-tree-derived structures | [#3006](https://github.com/isogeny-labs/cryptanalysis/pull/3006) |
| LSM-derived structures | [#3007](https://github.com/isogeny-labs/cryptanalysis/pull/3007) |
| B-tree-derived structures | [#3008](https://github.com/isogeny-labs/cryptanalysis/pull/3008) |
| Blue-sky novel database structures | [#3009](https://github.com/isogeny-labs/cryptanalysis/pull/3009) |

## Evaluation rule

A candidate advances only if its novelty boundary is defensible and its predicted advantage follows from an explicit invariant, decomposition, routing rule, layout, or scheduling law. Measured improvement, if later claimed, requires a frozen workload and seed manifest, matched strong baselines, correctness/model checks, complete memory and I/O accounting, tail-latency results, adversarial workloads, and retained negative results.
