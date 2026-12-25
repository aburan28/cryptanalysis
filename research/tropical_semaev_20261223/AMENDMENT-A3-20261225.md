# Amendment A3: fresh r5 execution and immutable r4 disposition

Date: 2026-12-25, before r5. R1/r2/r3/r4 records and raw objects remain immutable.

## Evidence issue

R3's record wall interval is 434.738 seconds and includes compilation. R4's record wall interval is 0.758 seconds and its bytes equal r3. File equality and the Rust comparator establish identical contents, not independent execution. The existing evidence does not resolve how r4's subsecond output was produced. Consequently, r4 is no longer used as replay evidence even if r5 later produces identical bytes.

## Frozen r5 execution

Initialize a new r5 record after committing this amendment. Before launch, require a new authorized Git checkpoint. The output path `research/tropical_semaev_20261223/results-all-r5.json` must not exist. Use a new, initially nonexistent Cargo target directory `suite/target-r5-full-replay`, so dependency and evaluator compilation occur afresh without deleting the existing build tree.

From the repository root, run under `RAYON_NUM_THREADS=1`:

```sh
python3 tools/benchrec.py run RECORD_R5 -- bash -c \
  'test ! -e research/tropical_semaev_20261223/results-all-r5.json && test ! -e suite/target-r5-full-replay && cd suite && CARGO_PROFILE_RELEASE_LTO=false CARGO_TARGET_DIR=target-r5-full-replay cargo run --release --example tropical_semaev -- --panel all > ../research/tropical_semaev_20261223/results-all-r5.json'
```

The target path is intentionally relative to `suite/` after `cd`, resolving to `suite/target-r5-full-replay`. The new target and absent-output guards must succeed. Retain the complete command and record wall interval as execution provenance only; no performance or cold-timing claim is made. Remove the temporary target directory after collecting the output.

Analyze r5 with the Rust analysis CLI. Compare r3 and r5 using `compare_replay_bytes`, which must check all 21 instances, arms, exactness values, matrix gates, non-timing counters, and replay-error fields. Byte equality is acceptable but is not itself the execution evidence; the fresh target, absent-output guards, new process, command log, record interval, and checkpoint collectively establish the run. A mismatch invalidates the replay and requires investigation.

## Reporting and custody

R5 receives a new raw hash/manifest entry, Rust analysis, and `replay-summary-r5.json` comparing r3/r5. Archive them in a new artifacts PR and close only r5's new record. Update `PROVENANCE-ERRATUM.md` to preserve r4's unresolved execution provenance and identify r5 as the replacement replay. Report claims must cite r3/r5, not r3/r4, after r5 passes. If r5 cannot run, relabel r4 as a byte-copy of unestablished provenance and remove all measured-replay claims rather than inferring execution from equal bytes.

No cells, seeds, evaluator arithmetic, arms, matrix thresholds, or scientific gates change. The corrected result remains input/preprocessing-only, with zero realized matrices and no escalation.
