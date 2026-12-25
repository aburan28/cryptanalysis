# Local exact-key μ4 diagnostic

This is a second, separately recorded local diagnostic after the word-sized
μ4 run. The user authorized local diagnostics without the unavailable S3
checkpoint and approved isolated PR storage rather than the reserved shared
registry and unavailable S3 bucket. The host was a shared AMD Ryzen
Threadripper PRO 9975WX without isolation. The executable was a debug build;
the workload used one fixed public GF(2^9) target, not a NIST-sized curve.

All arms used executable SHA-256
`f9c4fe92354c3f42792e469b52b8161432c0af6848ef4bae77338d6c9af867c1`, built
from cryptanalysis commit `1c98f7bd353815ffe10e1854c1a22a1533a5aa95`. The
protocol and harness were frozen at `11f35dbbe`. One warmup and five measured
rounds each ran native A, reference μ4, exact-key word μ4 and native B, with
alternate order. Native A and B are identical A/A controls.

| Median over five rounds | Native A | Native B | Reference μ4 | Word μ4 |
| --- | ---: | ---: | ---: | ---: |
| Relation collection, ms | 0.187 | 0.192 | 0.903 | 0.236 |
| Whole process, ms | 87.374 | 90.648 | 89.451 | 86.960 |
| Process CPU, ms | 45.865 | 45.872 | 46.358 | 45.110 |

[pcc:unverified] The reference-to-word ratio for relation medians was 3.83;
word μ4 was 1.23–1.26 times the native controls. The whole-process medians do
not establish an end-to-end difference in this small uncontrolled sample.
All 24 processes, including warmups, returned the expected scalar and point
with three trials, three relations, 55 factor-base points, three columns and
zero inconsistent relations or verification failures. The harness checked the
answers and a separate `jq` pass checked the same fields in every raw report.

The selector can fall back to the checked or affine path on conversion errors;
the CLI does not expose a per-run fallback counter. Separate direct tests call
the word implementation on the same curve and compare it with the checked
implementation; they are not per-run backend telemetry. This run and the
earlier word-sized run use different executable revisions and were not
interleaved, so their difference is not an isolated measurement of the
exact-key change.

The [record](records/20261208T0613Z-mu4-exact-paired.json) contains the host,
commands, medians and hashes for all 73 raw files. [Raw output](results/) and
the [report PDF](results/report.pdf) are retained in this PR; uploads remain
marked unavailable. The report renderer is maintained in the preceding
`mu4_word_optimized_20261208` experiment. The isolated record check passed;
the repository-wide record gate reports inherited historical failures.
