# Power-anchor DAG: paired public M31 result

The code and protocol were frozen at `96e55a4a5ceae5ae63d4edb2bb61fbcd917b205a` before the run. `MANIFEST.json` identifies the five public targets, source and binary hashes, host and raw-data hashes. The deterministic gzip `RAW.jsonl.gz` contains all 60 fresh-process records (uncompressed SHA-256 `8ecc9545f6fe5f61fca270e0e1239094ab67508ed3381118601b4eb74e768762`; compressed SHA-256 `ff9e01ff4ee2234c952e17e61897441aaa205c97d289ded8514dc3f23470331c`). Every arm completed within its caps. Every scalar passed independent Python generator multiplication and all 45 IC arms had every target-independent seed row independently replayed in Python affine arithmetic.

Medians across five public targets and three deterministic seeds per target,
in milliseconds. Wall charges fresh-process startup, complete IC or BSGS work,
JSON parsing and independent answer verification. Child CPU covers the worker.
Compilation and fixture loading are outside both clocks.

| Arm | Wall | Child CPU | Median queries | Median pair lookups |
| --- | ---: | ---: | ---: | ---: |
| Prior sparse DAG B384, eight roots | 11.268 | 8.365 | 9 | 237,007 |
| Power DAG B256, four roots | 10.391 | 7.885 | 7 | 380,285 |
| Signed power DAG B320, five roots | 9.243 | 7.090 | 6 | 218,963 |
| Batched BSGS | 5.186 | 3.418 | — | — |

Paired ratios compare the control time to candidate time within the same target
and seed. A ratio above one favors the candidate.

| Candidate | Control | Wall ratio / wins | CPU ratio / wins |
| --- | --- | ---: | ---: |
| Power B256 | Sparse DAG B384 | 1.0997 / 11 of 15 | 1.1513 / 10 of 15 |
| Signed power B320 | Sparse DAG B384 | 1.1949 / 12 of 15 | 1.1551 / 9 of 15 |
| Power B256 | Batched BSGS | 0.5413 / 1 of 15 | 0.4443 / 0 of 15 |
| Signed power B320 | Batched BSGS | 0.5856 / 1 of 15 | 0.4916 / 0 of 15 |

The signed power DAG improves this sparse-DAG control's median wall time, but
does not meet the preregistered BSGS gate on either clock. Its median charged
worker time from entry to report preparation was 5.138 ms, including 0.167 ms
base construction, 2.143 ms pair-index construction and 2.585 ms online work
(phase medians are not additive). Batched BSGS reported 1.588 ms median inside
its worker, so its algorithmic work was faster before process and Python
overhead. The extra repeated-root identities are
exact target-group relations, but this panel establishes neither a new
asymptotic algorithm nor a whole-solve performance crossover. No timing
inequality is presented as a Lean theorem.
