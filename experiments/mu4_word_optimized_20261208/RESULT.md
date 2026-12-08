# Local word-sized μ4 diagnostic

The user authorized local diagnostics without the unavailable S3 checkpoint
and approved an isolated PR record rather than the reserved shared registry
and unavailable S3 bucket. The run used a shared AMD Ryzen Threadripper PRO
9975WX host without isolation, a debug-build executable, one fixed public toy
target over GF(2^9), one warmup and five measured rounds. It does not measure
NIST-sized curves or a constant-time implementation.

All four arms used executable SHA-256
`f1d8a867d077a91a8f52d83384e0b33dd5b21b100c82768d384c58d2070ec640`, built
from cryptanalysis `f64d153bf7b6a67e0a02b8ab03ddf48f599bfbaa`. The protocol
and harness were frozen at `96b00ecdeff84a872248ca8c64ead89ca166b983`.
Native A and B are identical A/A controls; reference μ4 is the checked
big-integer implementation; word μ4 is the new native-word selector.

| Median over five rounds | Native A | Native B | Reference μ4 | Word μ4 |
| --- | ---: | ---: | ---: | ---: |
| Relation collection, ms | 0.201 | 0.192 | 0.885 | 0.257 |
| Whole process, ms | 86.320 | 82.951 | 88.361 | 88.919 |
| Process CPU, ms | 44.355 | 43.053 | 45.960 | 45.780 |

[pcc:unverified] The reference-to-word ratio for relation medians was 3.44;
word μ4 was 1.28–1.34 times the native controls. Whole-process times were
dominated by other work and do not establish an end-to-end difference in this
small uncontrolled sample. All 24 processes, including warmups, returned
the expected scalar and point with three trials, three relations, 55
factor-base points, three columns, and zero inconsistent relations or
verification failures. The harness checked the answers and a separate `jq`
pass checked these fields in every raw report.

The fast selector falls back to the reference or affine path if conversion
fails; the CLI does not expose a per-run fallback counter. Separate tests call
the word implementation directly on the same curve, compare it with the
checked implementation and exercise complete log recovery, but those tests
are not per-run backend telemetry.

The [record](records/20261208T0603Z-mu4-word-paired.json) contains the host,
commands, medians and hashes for all 73 raw files. The [raw output](results/)
and [report PDF](results/report.pdf) are retained in this PR; uploads remain
marked unavailable. The isolated record check passed. The repository-wide
record gate reports inherited historical failures.
