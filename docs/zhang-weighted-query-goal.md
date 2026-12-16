# Goal for Zhang's weighted net queries

Build a certified evaluator for weighted elliptic-net sphere queries and use
its results to recover the least discrete logarithm from curve coordinates.
First validate against exhaustive CPU queries on small prime and binary
curves. Then check bounded queries on ECC2K-130, ECC2-130 and ECCp-130.
Measure solver throughput on the RTX PRO 4500 after the GPU execution path
passes the same checks. [pcc:unverified]

## Acceptance checks

- Check signed net values and regularized weights at zeros and away from
  zeros. Use independent curve-group arithmetic for the expected support.
- Convert the weighted query to finite constraints and quadratic phases.
  Certify the Gaussian error bounds, then round and reconstruct each scalar
  node. Compare complete query answers with the exhaustive evaluator,
  including zero sums and cancellation.
- Route every search and digit-recovery query through the certified evaluator.
  Check the returned scalar by computing [k]P and check at least one
  no-solution case in a noncyclic group.
- Keep kernel, query and full-solver throughput separate. Report measured
  workload sizes and include setup, transfers and recovery.
  [pcc:unverified]

Draft PR #2968 builds on PR #2963. The existing Rust reference and the separate
Lean replay provide test oracles. The published Lean policy takes its
finite-scan branch at all three Certicom field sizes. [pcc:unverified]

## First integration checkpoint

The `zhang_query` example lowers products of nonzero auxiliary-field bases
with signed quadratic exponents to one quadratic phase. A request passes
along the inclusive box, windows and coefficient tables. The fixture checks
the lowered sum against independently evaluated field products. The rounding
interface checks that a backend's reported enclosure admits the required
nonnegative integer. The connected fixture still obtains its result through
exact enumeration. [pcc:unverified]

From `suite/`:

```sh
exp build -- cargo test --locked --release --example zhang_query
exp build -- cargo build --locked --release --example zhang_query
target/release/examples/zhang_query
target/release/examples/zhang_query --request
```
