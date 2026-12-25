# Paired local μ4 diagnostic

The user authorized this local diagnostic without the unavailable S3 checkpoint
and approved keeping its record and raw data in this PR rather than in the
reserved shared registry or unavailable S3 bucket. This is an uncontrolled L0
measurement on a shared AMD Ryzen Threadripper PRO 9975WX host. It uses a debug
build and one fixed public toy target over GF(2^9); it does not characterize
NIST-sized curves, constant-time implementations, or the newer ecbench adapter.

The tested `ca-ic` binary SHA-256 is
`91eec5390c342a9dac477b3754dae00549764b3f2203ddf7332d3acf1a5e5813`, built from
cryptanalysis `35c8194fd56d42261051881f22c1aff5176220b7`. The harness and
protocol were frozen at `e5b6a7c3ff26ddf68c871dd630f878c8970bf205`.
One warmup round and five measured rounds each ran native A, μ4 and native B;
the native arms are identical A/A controls. The native order alternated.

| Median over five rounds | Native A | Native B | μ4 |
| --- | ---: | ---: | ---: |
| Whole process, ms | 84.866 | 81.082 | 82.182 |
| Process CPU, ms | 43.396 | 40.404 | 39.524 |
| Relation collection, ms | 0.187 | 0.190 | 0.876 |

[pcc:unverified] The μ4 relation-collection median was 4.67 times native A and
4.61 times native B. Whole-process median μ4 time was 3.3% below native A,
while the two identical native controls differed by 4.7%; these five samples
do not establish an end-to-end speed difference. Every one of the 18 raw
reports, including warmup, reported the expected point and scalar, three
trials, three relations, 55 factor-base points, three columns and zero
inconsistent relations or verification failures. The harness checked each
response; a separate `jq` pass checked the same fields in all raw JSON files.

The [record](records/20261208T0542Z-mu4-local-paired.json) lists the command,
host, medians, and hashes for all 55 raw files. [Raw output](results/) and the
[one-page report](results/report.pdf) are retained here; the record correctly
marks every S3 upload as unavailable. An S3 bucket access check returned 403,
and the earlier checkpoint upload returned `AllAccessDisabled`. The isolated
`benchrec` check passed; the unrelated repository-wide gate reports historical
record failures. The summary JSON SHA-256 is
`75a18c2109e0cadd69891a6e02fb857f96795ab0a9c527cd8e883bbfa28fa0d3`.
